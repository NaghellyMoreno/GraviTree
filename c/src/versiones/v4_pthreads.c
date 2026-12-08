/*
 * v4_pthreads.c: Motor pthreads de GraviTree (v4).
 *
 * Capa 4 (versiones). Hace exactamente lo mismo que v3 (v3_openmp.c), con
 * los mismos trozos, el mismo orden y las mismas barreras, pero con hilos
 * POSIX creados y sincronizados a mano. Así la comparación OpenMP contra
 * pthreads solo cambia la herramienta. El algoritmo está en c/src/dominio/.
 *
 * Los hilos: iniciar crea p − 1 trabajadores, que viven toda la simulación;
 * el hilo principal es el número 0 y también trabaja. Cada fase paralela es
 * una tarea: el principal la publica en el estado, todos cruzan la barrera,
 * cada uno hace su parte (pth_ejecutar) y todos cruzan la barrera otra vez.
 * Es lo que hace OpenMP al entrar y salir de un `#pragma omp parallel`. La
 * tarea TAREA_TERMINAR saca a los trabajadores del bucle en cerrar.
 *
 * El Motor no tiene parámetro de contexto, así que todo vive en un único
 * estado privado static de este archivo (ver CLAUDE.md). Las funciones llevan
 * el prefijo pth_; solo se exporta motor_pthreads.
 */
#include "gravitree/arbol.h"
#include "gravitree/dominio.h"
#include "gravitree/medicion.h"
#include "gravitree/motor.h"
#include "gravitree/versiones.h"

#include "barrera.h"
#include "cola.h"

#include <limits.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Columnas de Particulas que se reordenan: posición, velocidad, acc y masa. */
#define N_COLUMNAS 10

/* Opción inválida: termina con el código de MAIN_ERR_PARAMETROS (cli.h). */
#define SALIDA_PARAMETROS 2

/* El radix termina en los arreglos de entrada solo si hace pasadas pares. */
_Static_assert(RADIX_PASADAS % 2 == 0, "el radix debe hacer pasadas pares");

/* Las fases paralelas, una por cada `#pragma omp parallel` de v3. */
typedef enum {
  TAREA_TERMINAR,      /* cerrar: los trabajadores salen del bucle */
  TAREA_CLAVES,        /* ordenar 1: claves Morton y orden identidad */
  TAREA_RADIX,         /* ordenar 2: las pasadas del radix */
  TAREA_PERMUTAR,      /* ordenar 3: columnas y perm */
  TAREA_PREFIJAS,      /* construir_arbol: prefijas por bloques */
  TAREA_CONTAR,        /* construir_arbol: arbol_contar_hijos del nivel */
  TAREA_ESCRIBIR,      /* construir_arbol: arbol_escribir_hijos del nivel */
  TAREA_ACELERACIONES, /* acc_rango por trozos de la cola */
  TAREA_KICK,
  TAREA_DRIFT,
} TipoTarea;

/* Lo que el principal publica antes de cada fase. Cada tarea usa solo sus
 * campos; construir_arbol y aceleraciones reciben punteros const. */
typedef struct {
  TipoTarea tipo;
  Particulas *ps;               /* ordenar, aceleraciones, kick y drift */
  const Particulas *ps_lectura; /* construir_arbol */
  Arbol *a;                     /* construir_arbol */
  const Arbol *a_lectura;       /* aceleraciones */
  double dt;                    /* kick: dt_medio; drift: dt */
} Tarea;

typedef struct {
  double theta, eps;
  int hilos;               /* par->p, el principal incluido */
  pthread_t *trabajadores; /* hilos − 1; el principal no está aquí */
  Barrera barrera;         /* de `hilos`: la cruzan todos en cada fase */
  Tarea tarea;             /* la escribe el principal antes de la barrera */
  ColaTrozos cola;         /* trozos de aceleraciones */
  int chunk;               /* --chunk: partículas por trozo de la cola */
  int *hist;               /* hilos × RADIX_DIGITOS: un histograma por hilo */
  double *totales;         /* hilos × 4: totales de m, mx, my, mz por bloque */
  /* Buffers de ordenar para `capacidad` partículas: se reservan en el
   * primer uso y solo crecen, para no hacer malloc en cada paso. */
  int capacidad;
  uint64_t *claves_aux; /* destino de las pasadas pares del radix */
  int *orden;           /* orden de este paso, sobre el orden de entrada */
  int *orden_aux;       /* destino del radix; luego, perm compuesta */
  double *aux;          /* destino de permutar, antes de copiar de vuelta */
  /* --medir-reserva: segundos acumulados de arbol_reservar_nivel y de todo
   * construir_arbol, que cerrar imprime en stderr. */
  int medir_reserva;
  double t_reserva, t_construccion;
} Estado;

static Estado estado;

static void *reservar(size_t bytes) {
  void *p = malloc(bytes);
  if (p == NULL) {
    abort(); /* sin memoria: no hay cómo seguir */
  }
  return p;
}

/* Libera los buffers de ordenar; sirve dos veces seguidas. */
static void liberar_buffers(void) {
  free(estado.claves_aux);
  free(estado.orden);
  free(estado.orden_aux);
  free(estado.aux);
  estado.claves_aux = NULL;
  estado.orden = NULL;
  estado.orden_aux = NULL;
  estado.aux = NULL;
  estado.capacidad = 0;
}

/* Asegura buffers para n partículas (no hace falta conservar nada). */
static void asegurar_buffers(int n) {
  if (n <= estado.capacidad) {
    return;
  }
  liberar_buffers();
  size_t k = (size_t)n;
  estado.claves_aux = reservar(k * sizeof(uint64_t));
  estado.orden = reservar(k * sizeof(int));
  estado.orden_aux = reservar(k * sizeof(int));
  estado.aux = reservar(k * sizeof(double));
  estado.capacidad = n;
}

/*
 * Trozo [desde, hasta) del hilo t entre nt hilos: el mismo reparto de v3,
 * partes casi iguales y contiguas en el orden de los hilos. Con el mismo
 * reparto, las sumas prefijas por bloques dan lo mismo que en v3.
 */
static void trozo(int n, int t, int nt, int *desde, int *hasta) {
  *desde = (int)((long long)n * t / nt);
  *hasta = (int)((long long)n * (t + 1) / nt);
}

/* Barrera de todos los hilos, dentro de una tarea (los `#pragma omp barrier`
 * de v3) o entre tareas. */
static void pth_barrera(void) { barrera_esperar(&estado.barrera); }

/* ---- las tareas: lo que hace el hilo t en cada fase ---- */

/* ordenar 1: claves Morton de su trozo; orden empieza en la identidad. */
static void pth_tarea_claves(int t) {
  Particulas *ps = estado.tarea.ps;
  int desde, hasta;
  trozo(ps->n, t, estado.hilos, &desde, &hasta);
  claves_morton(ps, ps->caja, desde, hasta, ps->claves);
  for (int k = desde; k < hasta; k++) {
    estado.orden[k] = k;
  }
}

/*
 * ordenar 2: radix sort LSD de (claves, orden), 8 pasadas de 8 bits, como
 * radix_paralelo de v3. En cada pasada:
 *  1. cada hilo cuenta los dígitos de su trozo (radix_histograma);
 *  2. el hilo 0 hace el scan en orden (dígito, hilo): hist[t][d] pasa a ser
 *     cuántas claves van antes que las del hilo t con dígito d (en v3 lo hace
 *     un `omp single`, cualquier hilo);
 *  3. cada hilo copia su trozo a esas posiciones (radix_dispersar).
 * El orden (dígito, hilo) y el recorrido en orden de cada trozo hacen la
 * pasada estable. Como las pasadas son pares, el resultado queda en claves y
 * orden.
 */
static void pth_tarea_radix(int t) {
  int n = estado.tarea.ps->n;
  int nt = estado.hilos;
  uint64_t *claves = estado.tarea.ps->claves;
  int *orden = estado.orden;
  int *hist = estado.hist;
  int *mi_hist = hist + (size_t)t * RADIX_DIGITOS;
  int desde, hasta;
  trozo(n, t, nt, &desde, &hasta);

  for (int pasada = 0; pasada < RADIX_PASADAS; pasada++) {
    int desplazamiento = pasada * RADIX_BITS;
    /* Pasada par: de los originales a aux; impar: de aux a los originales. */
    int par = pasada % 2 == 0;
    const uint64_t *c_origen = par ? claves : estado.claves_aux;
    const int *o_origen = par ? orden : estado.orden_aux;
    uint64_t *c_destino = par ? estado.claves_aux : claves;
    int *o_destino = par ? estado.orden_aux : orden;

    radix_histograma(c_origen, desplazamiento, desde, hasta, mi_hist);
    /* El scan necesita los histogramas de todos los hilos. */
    pth_barrera();
    if (t == 0) {
      int base = 0;
      for (int d = 0; d < RADIX_DIGITOS; d++) {
        for (int u = 0; u < nt; u++) {
          int cuenta = hist[(size_t)u * RADIX_DIGITOS + d];
          hist[(size_t)u * RADIX_DIGITOS + d] = base;
          base += cuenta;
        }
      }
    }
    /* La barrera implícita del `omp single` de v3: nadie dispersa antes de
     * que el scan termine. */
    pth_barrera();
    radix_dispersar(c_origen, o_origen, desplazamiento, desde, hasta, mi_hist,
                    c_destino, o_destino);
    /* La pasada siguiente lee lo que escribieron todos los hilos. */
    pth_barrera();
  }
}

/* ordenar 3: reordenar las columnas y componer perm, como v3. */
static void pth_tarea_permutar(int t) {
  Particulas *ps = estado.tarea.ps;
  int *orden = estado.orden;
  int *orden_aux = estado.orden_aux;
  double *aux = estado.aux;
  int desde, hasta;
  trozo(ps->n, t, estado.hilos, &desde, &hasta);

  double *columnas[N_COLUMNAS] = {ps->x,  ps->y,  ps->z,  ps->vx, ps->vy,
                                  ps->vz, ps->ax, ps->ay, ps->az, ps->m};
  for (int c = 0; c < N_COLUMNAS; c++) {
    /* permutar lee cualquier posición de la columna: hay que esperar a que
     * todos terminen de leer antes de sobrescribirla. */
    permutar(columnas[c], orden, desde, hasta, aux);
    pth_barrera();
    memcpy(columnas[c] + desde, aux + desde,
           (size_t)(hasta - desde) * sizeof(double));
    /* Sin barrera aquí: en la columna siguiente cada hilo vuelve a escribir
     * solo aux[desde, hasta), que es suyo. */
  }

  /* perm nueva = perm anterior seguida del orden de este paso: sigue
   * apuntando a la fila del archivo. Misma idea: leer, esperar, escribir. */
  for (int k = desde; k < hasta; k++) {
    orden_aux[k] = ps->perm[orden[k]];
  }
  pth_barrera();
  for (int k = desde; k < hasta; k++) {
    ps->perm[k] = orden_aux[k];
  }
}

/*
 * construir_arbol: sumas prefijas por bloques, un bloque por hilo, como
 * prefijas_paralelas de v3 (términos y scan local, barrera, base = totales
 * de los bloques anteriores, desplazar).
 */
static void pth_tarea_prefijas(int t) {
  const Particulas *ps = estado.tarea.ps_lectura;
  Prefijas *pre = &estado.tarea.a->pre;
  double *totales = estado.totales;
  int desde, hasta;
  trozo(ps->n, t, estado.hilos, &desde, &hasta);
  prefijas_terminos(pre, ps, desde, hasta);
  prefijas_scan_bloque(pre, desde, hasta, totales + 4 * t);
  /* La base necesita los totales de todos los bloques anteriores. */
  pth_barrera();
  double base[4] = {0.0, 0.0, 0.0, 0.0};
  for (int u = 0; u < t; u++) {
    for (int c = 0; c < 4; c++) {
      base[c] += totales[4 * u + c];
    }
  }
  prefijas_desplazar(pre, desde, hasta, base);
}

/* construir_arbol: contar o escribir los hijos de un trozo de la frontera.
 * Lee a->… en cada nivel: reservar_nivel pudo mover los arreglos. */
static void pth_tarea_nivel(int t, int escribir) {
  Arbol *a = estado.tarea.a;
  int j0, j1;
  trozo(a->n_frontera, t, estado.hilos, &j0, &j1);
  if (escribir) {
    arbol_escribir_hijos(a, estado.tarea.ps_lectura, j0, j1);
  } else {
    arbol_contar_hijos(a, estado.tarea.ps_lectura, j0, j1);
  }
}

/*
 * aceleraciones: cada hilo toma trozos de --chunk partículas de la cola
 * hasta agotarla, como schedule(dynamic, chunk) en v3. El costo depende de
 * cuántas celdas abre cada partícula; con la cola, el hilo que termina antes
 * pide más. Cada i escribe solo ps->ax/ay/az[i]: no hay carreras.
 */
static void pth_tarea_aceleraciones(void) {
  int desde, hasta;
  while (cola_tomar(&estado.cola, &desde, &hasta)) {
    acc_rango(estado.tarea.a_lectura, estado.tarea.ps, desde, hasta,
              estado.theta, estado.eps, NULL);
  }
}

/* kick y drift cuestan lo mismo en cada partícula: un trozo fijo por hilo. */
static void pth_tarea_integrar(int t, int es_kick) {
  Particulas *ps = estado.tarea.ps;
  int desde, hasta;
  trozo(ps->n, t, estado.hilos, &desde, &hasta);
  if (es_kick) {
    kick(ps, estado.tarea.dt, desde, hasta);
  } else {
    drift(ps, estado.tarea.dt, desde, hasta);
  }
}

/* La parte del hilo t en la tarea publicada. */
static void pth_ejecutar(int t) {
  switch (estado.tarea.tipo) {
  case TAREA_CLAVES:
    pth_tarea_claves(t);
    break;
  case TAREA_RADIX:
    pth_tarea_radix(t);
    break;
  case TAREA_PERMUTAR:
    pth_tarea_permutar(t);
    break;
  case TAREA_PREFIJAS:
    pth_tarea_prefijas(t);
    break;
  case TAREA_CONTAR:
    pth_tarea_nivel(t, 0);
    break;
  case TAREA_ESCRIBIR:
    pth_tarea_nivel(t, 1);
    break;
  case TAREA_ACELERACIONES:
    pth_tarea_aceleraciones();
    break;
  case TAREA_KICK:
    pth_tarea_integrar(t, 1);
    break;
  case TAREA_DRIFT:
    pth_tarea_integrar(t, 0);
    break;
  case TAREA_TERMINAR:
    break; /* la atienden pth_trabajador y pth_cerrar */
  }
}

/* ---- los hilos ---- */

/*
 * Bucle de un trabajador: espera una tarea, hace su parte y espera a que
 * todos terminen. La primera barrera es la que publica la tarea: lo que el
 * principal escribió en estado.tarea antes de cruzarla, el trabajador lo ve
 * después (la barrera usa un mutex). La segunda es la barrera implícita al
 * final de un `omp parallel`: el principal no sigue hasta que todos
 * terminaron, y tampoco cambia estado.tarea mientras alguien la lee.
 */
static void *pth_trabajador(void *arg) {
  int t = (int)(intptr_t)arg;
  for (;;) {
    pth_barrera();
    if (estado.tarea.tipo == TAREA_TERMINAR) {
      return NULL;
    }
    pth_ejecutar(t);
    pth_barrera();
  }
}

/* El principal (hilo 0) reparte una fase: publica, trabaja y espera. */
static void pth_repartir(Tarea tarea) {
  estado.tarea = tarea;
  pth_barrera();
  pth_ejecutar(0);
  pth_barrera();
}

/* --chunk (entero > 0) y --medir-reserva (sin valor), de docs/ALGORITMO.md.
 * v4 no tiene --schedule: la cola siempre es dinámica. */
static void leer_opciones(const Parametros *par) {
  const char *texto = param_extra(par, "chunk", "64");
  char *fin;
  long chunk = strtol(texto, &fin, 10);
  if (fin == texto || *fin != '\0' || chunk <= 0 || chunk > INT_MAX) {
    fprintf(stderr, "pthreads: --chunk debe ser un entero > 0: \"%s\"\n",
            texto);
    exit(SALIDA_PARAMETROS);
  }
  estado.chunk = (int)chunk;

  /* Opción sin valor: cli la guarda como "1"; si no se pasó, NULL. */
  const char *medir = param_extra(par, "medir-reserva", NULL);
  if (medir != NULL && strcmp(medir, "1") != 0) {
    fprintf(stderr, "pthreads: --medir-reserva no lleva valor: \"%s\"\n",
            medir);
    exit(SALIDA_PARAMETROS);
  }
  estado.medir_reserva = medir != NULL;
}

static void pth_iniciar(const Parametros *par) {
  /* Primero las opciones: si alguna es inválida se sale sin crear hilos. */
  leer_opciones(par);
  estado.theta = par->theta;
  estado.eps = par->eps;
  estado.hilos = par->p;
  estado.hist = reservar((size_t)par->p * RADIX_DIGITOS * sizeof(int));
  estado.totales = reservar((size_t)par->p * 4 * sizeof(double));
  estado.t_reserva = 0.0;
  estado.t_construccion = 0.0;

  barrera_iniciar(&estado.barrera, par->p);
  /* Con p = 1 no hay trabajadores: el principal hace todo. */
  estado.trabajadores =
      par->p > 1 ? reservar((size_t)(par->p - 1) * sizeof(pthread_t)) : NULL;
  for (int t = 1; t < par->p; t++) {
    /* El índice va en el propio puntero: no hace falta un arreglo de ids. */
    if (pthread_create(&estado.trabajadores[t - 1], NULL, pth_trabajador,
                       (void *)(intptr_t)t) != 0) {
      abort(); /* sin recursos del sistema: no hay cómo seguir */
    }
  }
}

static void pth_ordenar(Particulas *ps) {
  asegurar_buffers(ps->n);
  /* Secuencial, O(N): mínimo y máximo de cada eje. */
  ps->caja = caja_raiz(ps);
  Tarea tarea = {.ps = ps};
  tarea.tipo = TAREA_CLAVES;
  pth_repartir(tarea);
  tarea.tipo = TAREA_RADIX;
  pth_repartir(tarea);
  tarea.tipo = TAREA_PERMUTAR;
  pth_repartir(tarea);
}

/*
 * Las fases de arbol_construir, como en v3: prefijas por bloques, y por cada
 * nivel contar y escribir hijos por trozos de la frontera (cada nodo j
 * escribe solo sus posiciones, así que los trozos no se pisan).
 * arbol_reservar_nivel y arbol_avanzar_nivel quedan en el principal, entre
 * las dos tareas: la reserva es la suma de n_hijos de todo el nivel (la parte
 * serial de la construcción) y puede mover los arreglos con realloc. Con
 * --medir-reserva se cronometra esa fracción serial y la construcción
 * entera; sin la opción no se lee el reloj.
 */
static void pth_construir_arbol(const Particulas *ps, Arbol *a) {
  int medir = estado.medir_reserva;
  double t0 = medir ? medicion_reloj() : 0.0;
  arbol_preparar(a, ps); /* secuencial: precondición y memoria */
  Tarea tarea = {.ps_lectura = ps, .a = a};
  tarea.tipo = TAREA_PREFIJAS;
  pth_repartir(tarea);
  arbol_escribir_raiz(a, ps); /* O(1); usa las prefijas ya completas */
  for (;;) {
    tarea.tipo = TAREA_CONTAR;
    pth_repartir(tarea); /* reservar necesita n_hijos de todo el nivel */
    double r0 = medir ? medicion_reloj() : 0.0;
    int hijos = arbol_reservar_nivel(a);
    if (medir) {
      estado.t_reserva += medicion_reloj() - r0;
    }
    if (hijos == 0) {
      break; /* el nivel siguiente queda vacío: todo son hojas */
    }
    tarea.tipo = TAREA_ESCRIBIR;
    pth_repartir(tarea); /* el nivel siguiente lee los hijos ya escritos */
    arbol_avanzar_nivel(a);
  }
  if (medir) {
    estado.t_construccion += medicion_reloj() - t0;
  }
}

static void pth_aceleraciones(const Arbol *a, Particulas *ps) {
  /* La cola se reinicia antes de publicar la tarea: la barrera hace que
   * todos la vean en cero. */
  cola_reiniciar(&estado.cola, ps->n, estado.chunk);
  pth_repartir((Tarea){.tipo = TAREA_ACELERACIONES, .ps = ps, .a_lectura = a});
}

static void pth_kick(Particulas *ps, double dt_medio) {
  pth_repartir((Tarea){.tipo = TAREA_KICK, .ps = ps, .dt = dt_medio});
}

static void pth_drift(Particulas *ps, double dt) {
  pth_repartir((Tarea){.tipo = TAREA_DRIFT, .ps = ps, .dt = dt});
}

/*
 * --medir-reserva: una línea en stderr con lo acumulado en todos los pasos,
 * igual que v3. No va al CSV de tiempos, cuyas 5 fases son del contrato.
 */
static void imprimir_reserva(void) {
  double t_r = estado.t_reserva, t_c = estado.t_construccion;
  fprintf(stderr, "reserva_nivel,%.17g,construccion,%.17g,fraccion,%.17g\n",
          t_r, t_c, t_c > 0.0 ? t_r / t_c : 0.0);
}

static void pth_cerrar(void) {
  if (estado.medir_reserva) {
    imprimir_reserva();
    estado.medir_reserva = 0;
  }
  /* Avisa a los trabajadores (cruzan la barrera, ven TERMINAR y salen) y los
   * espera: después de pthread_join no queda ningún hilo del Motor. */
  estado.tarea.tipo = TAREA_TERMINAR;
  pth_barrera();
  for (int t = 1; t < estado.hilos; t++) {
    pthread_join(estado.trabajadores[t - 1], NULL);
  }
  barrera_destruir(&estado.barrera);
  free(estado.trabajadores);
  estado.trabajadores = NULL;
  estado.hilos = 0;
  liberar_buffers();
  free(estado.hist);
  free(estado.totales);
  estado.hist = NULL;
  estado.totales = NULL;
}

const Motor motor_pthreads = {
    .nombre = "pthreads",
    .iniciar = pth_iniciar,
    .ordenar = pth_ordenar,
    .construir_arbol = pth_construir_arbol,
    .aceleraciones = pth_aceleraciones,
    .kick = pth_kick,
    .drift = pth_drift,
    .reunir = NULL, /* solo MPI y CUDA */
    .cerrar = pth_cerrar,
};
