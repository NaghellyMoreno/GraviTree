/*
 * v3_openmp.c: Motor OpenMP de GraviTree (v3).
 *
 * Capa 4 (versiones). Tiene la misma forma que el Motor secuencial, pero
 * reparte los rangos [desde, hasta) del dominio entre hilos de OpenMP; el
 * algoritmo está en c/src/dominio/. Se compila con $(OMPCC) -fopenmp.
 *
 * El Motor no tiene parámetro de contexto, así que theta, eps y los buffers
 * de ordenar viven en un único estado privado static de este archivo (ver
 * CLAUDE.md). El número de hilos y el schedule de aceleraciones los guarda
 * OpenMP (omp_set_num_threads, omp_set_schedule). Las funciones llevan el
 * prefijo v3_ (los nombres omp_ son de OpenMP); solo se exporta motor_openmp.
 *
 * Todo el Motor reparte trabajo entre hilos. Lo que sigue secuencial son
 * partes O(1) u O(p) entre fases (el scan de los histogramas y de los totales
 * de bloque), caja_raiz, y arbol_reservar_nivel, la suma de n_hijos de cada
 * nivel, que es la fracción serial de la construcción.
 */
#include "gravitree/arbol.h"
#include "gravitree/dominio.h"
#include "gravitree/medicion.h"
#include "gravitree/motor.h"
#include "gravitree/versiones.h"

#include <limits.h>
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Columnas de Particulas que se reordenan: posición, velocidad, acc y masa. */
#define N_COLUMNAS 10

/* Opción inválida: termina con el código de MAIN_ERR_PARAMETROS (cli.h). */
#define SALIDA_PARAMETROS 2

/* El radix termina en los arreglos de entrada solo si hace pasadas pares. */
_Static_assert(RADIX_PASADAS % 2 == 0, "el radix debe hacer pasadas pares");

typedef struct {
  double theta, eps;
  int hilos;       /* par->p: tamaño de los equipos de OpenMP */
  int *hist;       /* hilos × RADIX_DIGITOS: un histograma por hilo */
  double *totales; /* hilos × 4: totales de m, mx, my, mz de cada bloque */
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
 * Trozo [desde, hasta) del hilo t entre nt hilos: partes casi iguales y
 * contiguas, en el orden de los hilos. Con n < nt, algunos trozos quedan
 * vacíos. Dentro de una región se usa siempre el mismo reparto, así cada
 * hilo trabaja sobre las mismas posiciones en todas las fases.
 */
static void trozo(int n, int t, int nt, int *desde, int *hasta) {
  *desde = (int)((long long)n * t / nt);
  *hasta = (int)((long long)n * (t + 1) / nt);
}

/* --schedule (static o dynamic) y --chunk (entero > 0), de docs/ALGORITMO.md.
 */
static void fijar_schedule(const Parametros *par) {
  const char *tipo = param_extra(par, "schedule", "dynamic");
  const char *texto = param_extra(par, "chunk", "64");

  omp_sched_t sched;
  if (strcmp(tipo, "static") == 0) {
    sched = omp_sched_static;
  } else if (strcmp(tipo, "dynamic") == 0) {
    sched = omp_sched_dynamic;
  } else {
    fprintf(stderr, "openmp: --schedule debe ser static o dynamic: \"%s\"\n",
            tipo);
    exit(SALIDA_PARAMETROS);
  }

  char *fin;
  long chunk = strtol(texto, &fin, 10);
  if (fin == texto || *fin != '\0' || chunk <= 0 || chunk > INT_MAX) {
    fprintf(stderr, "openmp: --chunk debe ser un entero > 0: \"%s\"\n", texto);
    exit(SALIDA_PARAMETROS);
  }
  omp_set_schedule(sched, (int)chunk);
}

/*
 * --medir-reserva (docs/ALGORITMO.md) es una opción sin valor: cli la guarda
 * como "1" y, si no se pasó, param_extra da NULL. Cualquier otro valor
 * ("0", "no"…) es inválido y termina como un --schedule desconocido, para
 * que --medir-reserva 0 no mida en silencio.
 */
static int leer_medir_reserva(const Parametros *par) {
  const char *valor = param_extra(par, "medir-reserva", NULL);
  if (valor == NULL) {
    return 0;
  }
  if (strcmp(valor, "1") != 0) {
    fprintf(stderr, "openmp: --medir-reserva no lleva valor: \"%s\"\n", valor);
    exit(SALIDA_PARAMETROS);
  }
  return 1;
}

static void v3_iniciar(const Parametros *par) {
  estado.theta = par->theta;
  estado.eps = par->eps;
  estado.hilos = par->p;
  omp_set_dynamic(0); /* exactamente p hilos: OpenMP no los puede reducir */
  omp_set_num_threads(par->p);
  fijar_schedule(par);
  estado.medir_reserva = leer_medir_reserva(par);
  estado.hist = reservar((size_t)par->p * RADIX_DIGITOS * sizeof(int));
  estado.totales = reservar((size_t)par->p * 4 * sizeof(double));
  estado.t_reserva = 0.0;
  estado.t_construccion = 0.0;
}

/*
 * Radix sort LSD en paralelo de (claves, orden), 8 pasadas de 8 bits, con
 * claves_aux y orden_aux de destino. Como las pasadas son pares, el resultado
 * queda en claves y orden.
 *
 * En cada pasada:
 *  1. cada hilo cuenta los dígitos de su trozo (radix_histograma);
 *  2. un solo hilo hace el scan en orden (dígito, hilo): hist[t][d] pasa a
 *     ser cuántas claves van antes que las del hilo t con dígito d;
 *  3. cada hilo copia su trozo a esas posiciones (radix_dispersar).
 * El orden (dígito, hilo) y el recorrido en orden de cada trozo hacen la
 * pasada estable: con claves iguales gana el índice menor, como en qsort.
 */
static void radix_paralelo(uint64_t *claves, int *orden, int n) {
  uint64_t *claves_aux = estado.claves_aux;
  int *orden_aux = estado.orden_aux;
  int *hist = estado.hist;

#pragma omp parallel
  {
    int nt = omp_get_num_threads();
    int t = omp_get_thread_num();
    int desde, hasta;
    trozo(n, t, nt, &desde, &hasta);
    int *mi_hist = hist + (size_t)t * RADIX_DIGITOS;

    for (int pasada = 0; pasada < RADIX_PASADAS; pasada++) {
      int desplazamiento = pasada * RADIX_BITS;
      /* Pasada par: de los originales a aux; impar: de aux a los originales. */
      int par = pasada % 2 == 0;
      const uint64_t *c_origen = par ? claves : claves_aux;
      const int *o_origen = par ? orden : orden_aux;
      uint64_t *c_destino = par ? claves_aux : claves;
      int *o_destino = par ? orden_aux : orden;

      radix_histograma(c_origen, desplazamiento, desde, hasta, mi_hist);
#pragma omp barrier
#pragma omp single
      {
        int base = 0;
        for (int d = 0; d < RADIX_DIGITOS; d++) {
          for (int u = 0; u < nt; u++) {
            int cuenta = hist[(size_t)u * RADIX_DIGITOS + d];
            hist[(size_t)u * RADIX_DIGITOS + d] = base;
            base += cuenta;
          }
        }
      } /* barrera implícita: nadie dispersa antes de que el scan termine */
      radix_dispersar(c_origen, o_origen, desplazamiento, desde, hasta, mi_hist,
                      c_destino, o_destino);
      /* La pasada siguiente lee lo que escribieron todos los hilos. */
#pragma omp barrier
    }
  }
}

static void v3_ordenar(Particulas *ps) {
  int n = ps->n;
  asegurar_buffers(n);
  int *orden = estado.orden;
  int *orden_aux = estado.orden_aux;
  double *aux = estado.aux;

  /* Secuencial, O(N): mínimo y máximo de cada eje. */
  ps->caja = caja_raiz(ps);

  /* 1. Claves Morton: cada hilo, su trozo; orden empieza en la identidad. */
#pragma omp parallel
  {
    int desde, hasta;
    trozo(n, omp_get_thread_num(), omp_get_num_threads(), &desde, &hasta);
    claves_morton(ps, ps->caja, desde, hasta, ps->claves);
    for (int k = desde; k < hasta; k++) {
      orden[k] = k;
    }
  } /* barrera implícita al final de la región */

  /* 2. Radix: ps->claves queda ordenada y orden[k] = posición anterior. */
  radix_paralelo(ps->claves, orden, n);

  /* 3. Reordenar las columnas y componer perm. */
  double *columnas[N_COLUMNAS] = {ps->x,  ps->y,  ps->z,  ps->vx, ps->vy,
                                  ps->vz, ps->ax, ps->ay, ps->az, ps->m};
#pragma omp parallel
  {
    int desde, hasta;
    trozo(n, omp_get_thread_num(), omp_get_num_threads(), &desde, &hasta);
    for (int c = 0; c < N_COLUMNAS; c++) {
      /* permutar lee cualquier posición de la columna: hay que esperar a que
       * todos terminen de leer antes de sobrescribirla. */
      permutar(columnas[c], orden, desde, hasta, aux);
#pragma omp barrier
      memcpy(columnas[c] + desde, aux + desde,
             (size_t)(hasta - desde) * sizeof(double));
      /* Sin barrera aquí: en la columna siguiente cada hilo vuelve a
       * escribir solo aux[desde, hasta), que es suyo. */
    }

    /* perm nueva = perm anterior seguida del orden de este paso: sigue
     * apuntando a la fila del archivo. Misma idea: leer, esperar, escribir. */
    for (int k = desde; k < hasta; k++) {
      orden_aux[k] = ps->perm[orden[k]];
    }
#pragma omp barrier
    for (int k = desde; k < hasta; k++) {
      ps->perm[k] = orden_aux[k];
    }
  }
}

/*
 * Sumas prefijas de masa y momentos por bloques, un bloque por hilo
 * (docs/ALGORITMO.md, módulos `scan` y `prefijas`):
 *  1. cada hilo escribe los términos de su trozo y hace su scan local;
 *  2. cada hilo suma los totales de los bloques anteriores al suyo, que son
 *     a lo sumo p − 1: esa es la base de su bloque;
 *  3. cada hilo le suma su base a su bloque.
 * Con un solo hilo la base es 0 y el resultado es el de prefijas_calcular,
 * bit a bit. Con más, las sumas van en otro orden y cambian los últimos
 * dígitos (la suma en coma flotante no es asociativa).
 */
static void prefijas_paralelas(Prefijas *pre, const Particulas *ps) {
  int n = ps->n;
  double *totales = estado.totales;
#pragma omp parallel
  {
    int t = omp_get_thread_num();
    int desde, hasta;
    trozo(n, t, omp_get_num_threads(), &desde, &hasta);
    prefijas_terminos(pre, ps, desde, hasta);
    prefijas_scan_bloque(pre, desde, hasta, totales + 4 * t);
    /* La base necesita los totales de todos los bloques anteriores. */
#pragma omp barrier
    double base[4] = {0.0, 0.0, 0.0, 0.0};
    for (int u = 0; u < t; u++) {
      for (int c = 0; c < 4; c++) {
        base[c] += totales[4 * u + c];
      }
    }
    prefijas_desplazar(pre, desde, hasta, base);
  }
}

/*
 * Las fases de arbol_construir, con las que van por rango repartidas en
 * trozos de la frontera: cada nodo j de la frontera escribe solo sus
 * posiciones (n_hijos[j], sus 9 cortes, su primer_hijo y sus hijos, que
 * ocupan [desplazamiento[j], desplazamiento[j] + n_hijos[j]) del nivel
 * siguiente), así que los trozos no se pisan.
 *
 * arbol_reservar_nivel queda secuencial entre las dos regiones: es la suma
 * de n_hijos de todo el nivel (la parte serial de la construcción) y puede
 * mover los arreglos con realloc. Por eso cada región vuelve a leer a->…
 * y no se guardan punteros a los arreglos del árbol de un nivel a otro.
 *
 * Con --medir-reserva se cronometra esa fracción serial y la construcción
 * entera (docs/ALGORITMO.md). Sin la opción no se lee el reloj.
 */
static void v3_construir_arbol(const Particulas *ps, Arbol *a) {
  int medir = estado.medir_reserva;
  double t0 = medir ? medicion_reloj() : 0.0;
  arbol_preparar(a, ps); /* secuencial: precondición y memoria */
  prefijas_paralelas(&a->pre, ps);
  arbol_escribir_raiz(a, ps); /* O(1); usa las prefijas ya completas */
  for (;;) {
#pragma omp parallel
    {
      int j0, j1;
      trozo(a->n_frontera, omp_get_thread_num(), omp_get_num_threads(), &j0,
            &j1);
      arbol_contar_hijos(a, ps, j0, j1);
    } /* barrera implícita: reservar necesita n_hijos de todo el nivel */
    double r0 = medir ? medicion_reloj() : 0.0;
    int hijos = arbol_reservar_nivel(a);
    if (medir) {
      estado.t_reserva += medicion_reloj() - r0;
    }
    if (hijos == 0) {
      break; /* el nivel siguiente queda vacío: todo son hojas */
    }
#pragma omp parallel
    {
      int j0, j1;
      trozo(a->n_frontera, omp_get_thread_num(), omp_get_num_threads(), &j0,
            &j1);
      arbol_escribir_hijos(a, ps, j0, j1);
    } /* barrera implícita: el nivel siguiente lee los hijos ya escritos */
    arbol_avanzar_nivel(a);
  }
  if (medir) {
    estado.t_construccion += medicion_reloj() - t0;
  }
}

/*
 * El costo de cada partícula depende de cuántas celdas abre: las de zonas
 * densas cuestan más. schedule(runtime) usa el que fijó iniciar con --schedule
 * y --chunk (dynamic, 64 por defecto) para repartir ese desbalance. Cada i
 * escribe solo ps->ax/ay/az[i]: no hay carreras.
 */
static void v3_aceleraciones(const Arbol *a, Particulas *ps) {
  int n = ps->n;
#pragma omp parallel for schedule(runtime)
  for (int i = 0; i < n; i++) {
    acc_rango(a, ps, i, i + 1, estado.theta, estado.eps, NULL);
  }
}

/* kick y drift cuestan lo mismo en cada partícula: un trozo fijo por hilo. */
static void v3_kick(Particulas *ps, double dt_medio) {
#pragma omp parallel
  {
    int desde, hasta;
    trozo(ps->n, omp_get_thread_num(), omp_get_num_threads(), &desde, &hasta);
    kick(ps, dt_medio, desde, hasta);
  }
}

static void v3_drift(Particulas *ps, double dt) {
#pragma omp parallel
  {
    int desde, hasta;
    trozo(ps->n, omp_get_thread_num(), omp_get_num_threads(), &desde, &hasta);
    drift(ps, dt, desde, hasta);
  }
}

/*
 * --medir-reserva: una línea en stderr con lo acumulado en todos los pasos.
 * No va al CSV de tiempos, cuyas 5 fases son del contrato común.
 */
static void imprimir_reserva(void) {
  double t_r = estado.t_reserva, t_c = estado.t_construccion;
  fprintf(stderr, "reserva_nivel,%.17g,construccion,%.17g,fraccion,%.17g\n",
          t_r, t_c, t_c > 0.0 ? t_r / t_c : 0.0);
}

static void v3_cerrar(void) {
  if (estado.medir_reserva) {
    imprimir_reserva();
    estado.medir_reserva = 0;
  }
  liberar_buffers();
  free(estado.hist);
  free(estado.totales);
  estado.hist = NULL;
  estado.totales = NULL;
}

const Motor motor_openmp = {
    .nombre = "openmp",
    .iniciar = v3_iniciar,
    .ordenar = v3_ordenar,
    .construir_arbol = v3_construir_arbol,
    .aceleraciones = v3_aceleraciones,
    .kick = v3_kick,
    .drift = v3_drift,
    .reunir = NULL, /* solo MPI y CUDA */
    .cerrar = v3_cerrar,
};
