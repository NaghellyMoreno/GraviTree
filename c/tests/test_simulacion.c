/*
 * test_simulacion.c: pruebas de simulacion y del puerto Salidas (S1 a S5 y
 * S8).
 *
 * Las salidas son falsas: guardan en memoria lo que main escribiría en
 * archivos. Los motores falsos copian motor_secuencial y cambian una o dos
 * funciones, así el cálculo sigue siendo el de verdad.
 */
#include "gravitree/arbol.h"
#include "gravitree/dominio.h"
#include "gravitree/io.h"
#include "gravitree/medicion.h"
#include "gravitree/motor.h"
#include "gravitree/simulacion.h"
#include "gravitree/versiones.h"

#include "apoyo/generadores.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define RUTA_GOLDEN "tests/golden/ic_2000.txt"

static int fallas = 0;

static void revisar(const char *nombre, int condicion) {
  if (condicion) {
    printf("  ok    %s\n", nombre);
  } else {
    printf("  FALLA %s\n", nombre);
    fallas++;
  }
}

/* ---- salidas en memoria ---- */

typedef struct {
  int paso;
  double cinetica, potencial;
  int reunidas; /* llamadas a reunir hasta esta fila */
} FilaEnergia;

typedef struct {
  int paso;
  char fase[16];
  double segundos;
} FilaTiempo;

typedef struct {
  double *acc; /* 3 por fila, en el orden del archivo */
  int n, llamadas_acc, reunidas_en_acc, error_acc;
  FilaEnergia *energia;
  int n_energia, cap_energia;
  FilaTiempo *tiempos;
  int n_tiempos, cap_tiempos;
} Memoria;

/* Llamadas a reunir de los motores falsos; lo leen las salidas. */
static int reunidas = 0;

static int mem_guardar_acc(void *ctx, const Particulas *ps) {
  Memoria *mem = ctx;
  mem->llamadas_acc++;
  mem->reunidas_en_acc = reunidas;
  /* Como guardar_acc de io: la fila perm[k] recibe la aceleración k. */
  for (int k = 0; k < ps->n; k++) {
    double *fila = mem->acc + 3 * (size_t)ps->perm[k];
    fila[0] = ps->ax[k];
    fila[1] = ps->ay[k];
    fila[2] = ps->az[k];
  }
  return mem->error_acc;
}

static int mem_escribir_energia(void *ctx, int paso, double cinetica,
                                double potencial) {
  Memoria *mem = ctx;
  if (mem->n_energia == mem->cap_energia)
    return -100; /* más filas de las esperadas */
  mem->energia[mem->n_energia++] =
      (FilaEnergia){paso, cinetica, potencial, reunidas};
  return 0;
}

static int mem_escribir_tiempo(void *ctx, int paso, const char *fase,
                               double segundos) {
  Memoria *mem = ctx;
  if (mem->n_tiempos == mem->cap_tiempos)
    return -100;
  FilaTiempo *f = &mem->tiempos[mem->n_tiempos++];
  f->paso = paso;
  snprintf(f->fase, sizeof f->fase, "%s", fase);
  f->segundos = segundos;
  return 0;
}

/* Memoria para n partículas y steps pasos, con holgura para ver si sobran
 * filas. */
static Memoria memoria_crear(int n, int steps) {
  Memoria mem = {0};
  mem.n = n;
  mem.acc = calloc(3 * (size_t)n, sizeof(double));
  mem.cap_energia = steps + 3;
  mem.energia = calloc((size_t)mem.cap_energia, sizeof(FilaEnergia));
  mem.cap_tiempos = (steps + 3) * FASE_CANTIDAD;
  mem.tiempos = calloc((size_t)mem.cap_tiempos, sizeof(FilaTiempo));
  return mem;
}

static void memoria_destruir(Memoria *mem) {
  free(mem->acc);
  free(mem->energia);
  free(mem->tiempos);
  *mem = (Memoria){0}; /* destruir dos veces no libera dos veces */
}

/* Salidas que guardan en mem; cada una solo si se pide. */
static Salidas salidas(Memoria *mem, int acc, int energia, int tiempo) {
  Salidas sal = {mem, NULL, NULL, NULL};
  if (acc)
    sal.guardar_acc = mem_guardar_acc;
  if (energia)
    sal.escribir_energia = mem_escribir_energia;
  if (tiempo)
    sal.escribir_tiempo = mem_escribir_tiempo;
  return sal;
}

/* ---- utilidades ---- */

static Parametros parametros(int steps, double theta) {
  Parametros par;
  memset(&par, 0, sizeof par);
  par.input = RUTA_GOLDEN;
  par.steps = steps;
  par.dt = 0.001;
  par.eps = 0.01;
  par.theta = theta;
  par.p = 1;
  return par;
}

static int leer_golden(Particulas *ps) {
  if (leer_particulas(RUTA_GOLDEN, ps) != IO_OK) {
    revisar("leer el golden", 0);
    return 0;
  }
  return 1;
}

/* ---- S1: dump del paso 0 contra acc_directa ---- */

static void test_s1(void) {
  printf("S1: θ = 0, steps = 0, dump en el orden del archivo\n");
  Particulas ps, ref;
  if (!leer_golden(&ps) || !leer_golden(&ref))
    return;
  Parametros par = parametros(0, 0.0);
  /* La referencia se suma en el orden del archivo, sin árbol. */
  acc_directa(&ref, 0, ref.n, par.eps);

  Memoria mem = memoria_crear(ps.n, 0);
  Salidas sal = salidas(&mem, 1, 0, 0);
  int r = simulacion_ejecutar(&motor_secuencial, &par, &ps, &sal);
  revisar("devuelve 0", r == 0);
  revisar("guardar_acc se llama una vez", mem.llamadas_acc == 1);

  double peor = 0.0;
  for (int i = 0; i < ref.n; i++) {
    double d[3] = {mem.acc[3 * i] - ref.ax[i], mem.acc[3 * i + 1] - ref.ay[i],
                   mem.acc[3 * i + 2] - ref.az[i]};
    double e = sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]) /
               sqrt(ref.ax[i] * ref.ax[i] + ref.ay[i] * ref.ay[i] +
                    ref.az[i] * ref.az[i]);
    if (!(e <= peor)) /* un NaN también entra */
      peor = e;
  }
  printf("        máximo error relativo: %.3e\n", peor);
  revisar("error relativo <= 1e-12 en todas las filas", peor <= 1e-12);
  memoria_destruir(&mem);
  particulas_destruir(&ref);
  particulas_destruir(&ps);
}

/* ---- S2: conservación de la energía en el golden ---- */

static void test_s2(void) {
  printf("S2: θ = 0,5, dt = 0,001, ε = 0,01, 100 pasos\n");
  Particulas ps;
  if (!leer_golden(&ps))
    return;
  Parametros par = parametros(100, 0.5);
  Memoria mem = memoria_crear(ps.n, par.steps);
  Salidas sal = salidas(&mem, 0, 1, 0);
  int r = simulacion_ejecutar(&motor_secuencial, &par, &ps, &sal);
  revisar("devuelve 0", r == 0);

  int bien = mem.n_energia == par.steps + 1;
  for (int k = 0; k < mem.n_energia && bien; k++)
    bien = mem.energia[k].paso == k;
  revisar("101 filas de energía, pasos 0..100", bien);

  double e0 = mem.energia[0].cinetica + mem.energia[0].potencial;
  double peor = 0.0;
  for (int k = 0; k < mem.n_energia; k++) {
    double e = mem.energia[k].cinetica + mem.energia[k].potencial;
    double d = fabs((e - e0) / e0);
    if (!(d <= peor))
      peor = d;
  }
  printf("        E0 = %.10f, E100 = %.10f, máx |ΔE/E0| = %.3e\n", e0,
         mem.energia[mem.n_energia - 1].cinetica +
             mem.energia[mem.n_energia - 1].potencial,
         peor);
  revisar("el paso 0 está en reposo (cinética 0)",
          bien && mem.energia[0].cinetica == 0.0);
  revisar("máx |ΔE/E0| < 1e-3", bien && peor < 1e-3);
  /* Sin esto, un motor que no calcula aceleraciones pasaría: nada se mueve y
   * la energía queda constante. A t = 0,1 las partículas ya cayeron un poco. */
  const FilaEnergia *ultima = &mem.energia[mem.n_energia - 1];
  revisar("la simulación se mueve: cinética > 0 y potencial más bajo al final",
          bien && ultima->cinetica > 0.0 &&
              ultima->potencial < mem.energia[0].potencial);
  memoria_destruir(&mem);
  particulas_destruir(&ps);
}

/* ---- S3: filas de tiempos ---- */

static void test_s3(void) {
  printf("S3: filas de --timing con el Motor secuencial\n");
  Particulas ps;
  if (!leer_golden(&ps))
    return;
  Parametros par = parametros(3, 0.5);
  Memoria mem = memoria_crear(ps.n, par.steps);
  Salidas sal = salidas(&mem, 0, 0, 1);
  int r = simulacion_ejecutar(&motor_secuencial, &par, &ps, &sal);
  revisar("devuelve 0", r == 0);
  revisar("(steps + 1) · 5 filas",
          mem.n_tiempos == (par.steps + 1) * FASE_CANTIDAD);
  int hay = mem.n_tiempos > 0; /* sin filas, los «todos» no prueban nada */
  int orden = hay, comunicacion = hay, positivos = hay;
  for (int k = 0; k < mem.n_tiempos; k++) {
    FilaTiempo *f = &mem.tiempos[k];
    Fase fase = (Fase)(k % FASE_CANTIDAD);
    orden &= f->paso == k / FASE_CANTIDAD &&
             strcmp(f->fase, medicion_nombre(fase)) == 0;
    if (fase == FASE_COMUNICACION)
      comunicacion &= f->segundos == 0.0;
    positivos &= f->segundos >= 0.0;
  }
  revisar("paso = fila / 5 y fases en el orden de medicion_nombre", orden);
  revisar("comunicacion = 0 en la secuencial", comunicacion);
  revisar("todos los segundos >= 0", positivos);
  revisar("paso 0: integracion = 0 (no hay kick)",
          mem.n_tiempos > FASE_INTEGRACION &&
              mem.tiempos[FASE_INTEGRACION].segundos == 0.0);
  revisar("paso 1: recorrido > 0",
          mem.n_tiempos > FASE_CANTIDAD + FASE_RECORRIDO &&
              mem.tiempos[FASE_CANTIDAD + FASE_RECORRIDO].segundos > 0.0);
  memoria_destruir(&mem);
  particulas_destruir(&ps);
}

/* ---- S4: comunicación interna restada de su fase ---- */

#define COMUNICACION_FALSA 0.25
#define ESPERA 0.3

/* Duración de cada llamada a aceleraciones_lenta, medida por dentro. */
static double duraciones[8];
static int n_duraciones = 0;

/* Calcula de verdad, espera ESPERA segundos y declara 0,25 s de
 * comunicación interna, como haría un Alltoallv en MPI. */
static void aceleraciones_lenta(const Arbol *a, Particulas *ps) {
  double t0 = medicion_reloj();
  motor_secuencial.aceleraciones(a, ps);
  while (medicion_reloj() - t0 < ESPERA) {
  }
  medicion_sumar(FASE_COMUNICACION, COMUNICACION_FALSA);
  if (n_duraciones < 8)
    duraciones[n_duraciones++] = medicion_reloj() - t0;
}

static void test_s4(void) {
  printf("S4: aceleraciones con 0,25 s de comunicación interna\n");
  Particulas ps;
  if (!leer_golden(&ps))
    return;
  Motor m = motor_secuencial;
  m.nombre = "falso";
  m.aceleraciones = aceleraciones_lenta;
  Parametros par = parametros(2, 0.5);
  Memoria mem = memoria_crear(ps.n, par.steps);
  Salidas sal = salidas(&mem, 0, 0, 1);
  n_duraciones = 0;
  int r = simulacion_ejecutar(&m, &par, &ps, &sal);
  revisar("devuelve 0", r == 0);
  int filas = mem.n_tiempos == (par.steps + 1) * FASE_CANTIDAD &&
              n_duraciones == par.steps + 1;
  revisar("una llamada a aceleraciones por paso y 5 filas por paso", filas);
  if (!filas) {
    memoria_destruir(&mem);
    particulas_destruir(&ps);
    return;
  }
  for (int paso = 0; paso <= par.steps; paso++) {
    const FilaTiempo *f = &mem.tiempos[paso * FASE_CANTIDAD];
    double com = f[FASE_COMUNICACION].segundos;
    double rec = f[FASE_RECORRIDO].segundos;
    /* simulacion mide desde afuera: su tiempo es la duración de adentro más
     * la llamada en sí, unos microsegundos. */
    double esperado = duraciones[paso] - COMUNICACION_FALSA;
    char texto[120];
    snprintf(texto, sizeof texto, "paso %d: comunicacion = 0,25 (%.6f)", paso,
             com);
    revisar(texto, fabs(com - COMUNICACION_FALSA) <= 1e-12);
    snprintf(texto, sizeof texto,
             "paso %d: recorrido = medido − 0,25 (%.6f, por dentro %.6f)", paso,
             rec, esperado);
    revisar(texto, rec >= esperado && rec <= esperado + 0.01);
  }
  memoria_destruir(&mem);
  particulas_destruir(&ps);
}

/* ---- S5: reunir y la secuencia de llamadas ---- */

/* Bitácora de llamadas del motor que registra: una letra por llamada. */
static char bitacora[256];
static int n_bitacora = 0;

static void anotar(char letra) {
  if (n_bitacora < (int)sizeof bitacora - 1) {
    bitacora[n_bitacora++] = letra;
    bitacora[n_bitacora] = '\0';
  }
}

static void reunir_contando(Particulas *ps) {
  (void)ps;
  reunidas++;
  anotar('r');
}

static void reg_iniciar(const Parametros *par) {
  anotar('i');
  motor_secuencial.iniciar(par);
}
static void reg_ordenar(Particulas *ps) {
  anotar('o');
  motor_secuencial.ordenar(ps);
}
static void reg_construir(const Particulas *ps, Arbol *a) {
  anotar('c');
  motor_secuencial.construir_arbol(ps, a);
}
static void reg_aceleraciones(const Arbol *a, Particulas *ps) {
  anotar('a');
  motor_secuencial.aceleraciones(a, ps);
}
static void reg_kick(Particulas *ps, double dt_medio) {
  anotar('k');
  motor_secuencial.kick(ps, dt_medio);
}
static void reg_drift(Particulas *ps, double dt) {
  anotar('d');
  motor_secuencial.drift(ps, dt);
}
static void reg_cerrar(void) {
  anotar('x');
  motor_secuencial.cerrar();
}

static const Motor motor_registro = {
    .nombre = "registro",
    .iniciar = reg_iniciar,
    .ordenar = reg_ordenar,
    .construir_arbol = reg_construir,
    .aceleraciones = reg_aceleraciones,
    .kick = reg_kick,
    .drift = reg_drift,
    .reunir = reunir_contando,
    .cerrar = reg_cerrar,
};

/* Corre 3 pasos con las salidas pedidas; devuelve lo que devuelve
 * simulacion y deja la bitácora y el conteo de reunir. */
static int correr_registro(const Motor *m, int acc, int energia, int tiempo,
                           int error_acc, Memoria *mem) {
  *mem = (Memoria){0}; /* si falla antes de crearla, mem queda en cero */
  Particulas ps;
  if (!leer_golden(&ps))
    return -1000;
  Parametros par = parametros(3, 0.5);
  *mem = memoria_crear(ps.n, par.steps);
  mem->error_acc = error_acc;
  Salidas sal = salidas(mem, acc, energia, tiempo);
  reunidas = 0;
  n_bitacora = 0;
  bitacora[0] = '\0';
  int r = simulacion_ejecutar(m, &par, &ps, &sal);
  particulas_destruir(&ps);
  return r;
}

static void test_s5(void) {
  printf("S5: reunir y orden de las llamadas al Motor (3 pasos)\n");
  Memoria mem;

  int r = correr_registro(&motor_registro, 1, 1, 1, 0, &mem);
  revisar("con dump, energía y tiempos: devuelve 0", r == 0);
  revisar("reunir: 1 (dump) + 4 (energía) + 1 (final) = 6", reunidas == 6);
  revisar("el dump ve 1 reunir antes", mem.reunidas_en_acc == 1);
  int bien = mem.n_energia == 4;
  for (int k = 0; k < mem.n_energia && bien; k++)
    bien = mem.energia[k].reunidas == 2 + k;
  revisar("cada fila de energía tiene su reunir justo antes", bien);
  /* i, fuerzas del paso 0, r del dump, r de la energía 0; luego cada paso
   * k d o c a k r; reunir final y cerrar. */
  const char *esperada = "iocarr"
                         "kdocakr"
                         "kdocakr"
                         "kdocakr"
                         "rx";
  printf("        bitácora: %s\n", bitacora);
  revisar("secuencia iniciar, ordenar, ..., reunir, cerrar del pseudocódigo",
          strcmp(bitacora, esperada) == 0);
  memoria_destruir(&mem);

  r = correr_registro(&motor_registro, 1, 0, 0, 0, &mem);
  revisar("solo dump: reunir 2 veces", r == 0 && reunidas == 2);
  memoria_destruir(&mem);
  r = correr_registro(&motor_registro, 0, 1, 0, 0, &mem);
  revisar("solo energía: reunir 5 veces", r == 0 && reunidas == 5);
  memoria_destruir(&mem);
  r = correr_registro(&motor_registro, 0, 0, 1, 0, &mem);
  revisar("solo tiempos: reunir 1 vez (la final)", r == 0 && reunidas == 1);
  revisar("solo tiempos: secuencia sin reunir extra",
          strcmp(bitacora, "ioca"
                           "kdocak"
                           "kdocak"
                           "kdocak"
                           "rx") == 0);
  memoria_destruir(&mem);

  Motor sin_reunir = motor_registro;
  sin_reunir.reunir = NULL;
  r = correr_registro(&sin_reunir, 1, 1, 1, 0, &mem);
  revisar("reunir = NULL: corre, devuelve 0 y no hay ninguna 'r'",
          r == 0 && reunidas == 0 && strchr(bitacora, 'r') == NULL);
  revisar("reunir = NULL: igual escribe dump, energía y tiempos",
          mem.llamadas_acc == 1 && mem.n_energia == 4 &&
              mem.n_tiempos == 4 * FASE_CANTIDAD);
  memoria_destruir(&mem);

  r = correr_registro(&motor_registro, 1, 1, 1, IO_ERR_ESCRIBIR, &mem);
  revisar("si guardar_acc falla: devuelve su código", r == IO_ERR_ESCRIBIR);
  revisar("si guardar_acc falla: no sigue y cierra el Motor",
          strcmp(bitacora, "iocarx") == 0);
  memoria_destruir(&mem);
}

/* ---- S8: la energía después de un reunir que cambia n ---- */

#define N_S8 6000  /* > ENERGIA_N_DIRECTA: el potencial va con árbol */
#define N0_S8 1500 /* las del proceso 0 */

/* Cuenta de la raíz del árbol que devolvió construir_arbol del motor parcial.
 */
static int cuenta_raiz_s8 = -1;

/*
 * Motor parcial: imita al proceso 0 de v2 sin MPI. ordenar ordena las N con
 * la caja global (con motor_secuencial) y deja ps->n = N0_S8, que es la
 * vista [0, N0_S8) de los mismos arreglos; construir_arbol construye el
 * árbol de esas N0_S8 (el árbol local); reunir vuelve a poner ps->n = N_S8.
 */
static void parcial_ordenar(Particulas *ps) {
  ps->n = N_S8;
  motor_secuencial.ordenar(ps);
  ps->n = N0_S8;
}
static void parcial_construir(const Particulas *ps, Arbol *a) {
  motor_secuencial.construir_arbol(ps, a);
  cuenta_raiz_s8 = a->cuenta[0];
}
static void parcial_reunir(Particulas *ps) { ps->n = N_S8; }

/* N_S8 uniformes con velocidad (la cinética no es 0), semilla fija. */
static Particulas particulas_s8(void) {
  Particulas ps = generar_uniforme(N_S8, 8);
  uint64_t estado = 88;
  for (int i = 0; i < ps.n; i++) {
    ps.vx[i] = uniforme01(&estado) - 0.5;
    ps.vy[i] = uniforme01(&estado) - 0.5;
    ps.vz[i] = uniforme01(&estado) - 0.5;
  }
  return ps;
}

static void test_s8(void) {
  printf("S8: energía con N = 6000 después de un reunir que cambia n\n");
  revisar("N_S8 > ENERGIA_N_DIRECTA", N_S8 > ENERGIA_N_DIRECTA);
  Parametros par = parametros(0, 0.5);

  Particulas ref = particulas_s8();
  Memoria mem_ref = memoria_crear(ref.n, par.steps);
  Salidas sal_ref = salidas(&mem_ref, 0, 1, 0);
  int r = simulacion_ejecutar(&motor_secuencial, &par, &ref, &sal_ref);
  revisar("secuencial: devuelve 0", r == 0);

  Motor m = motor_secuencial;
  m.nombre = "parcial";
  m.ordenar = parcial_ordenar;
  m.construir_arbol = parcial_construir;
  m.reunir = parcial_reunir;
  Particulas ps = particulas_s8();
  Memoria mem = memoria_crear(ps.n, par.steps);
  Salidas sal = salidas(&mem, 0, 1, 0);
  r = simulacion_ejecutar(&m, &par, &ps, &sal);
  revisar("parcial: devuelve 0", r == 0);
  revisar("el árbol del paso es solo de las del proceso 0",
          cuenta_raiz_s8 == N0_S8);
  revisar("reunir dejó las N en ps", ps.n == N_S8);

  int filas = mem.n_energia == 1 && mem_ref.n_energia == 1;
  revisar("una fila de energía en cada corrida", filas);
  if (filas) {
    FilaEnergia e = mem.energia[0], e_ref = mem_ref.energia[0];
    printf("        cinética %.17g / %.17g, potencial %.17g / %.17g\n",
           e.cinetica, e_ref.cinetica, e.potencial, e_ref.potencial);
    revisar("cinética bit a bit con la secuencial",
            memcmp(&e.cinetica, &e_ref.cinetica, sizeof(double)) == 0);
    revisar("potencial_bh con el árbol de las N reunidas, bit a bit",
            memcmp(&e.potencial, &e_ref.potencial, sizeof(double)) == 0);
  }
  memoria_destruir(&mem);
  memoria_destruir(&mem_ref);
  particulas_destruir(&ps);
  particulas_destruir(&ref);
}

int main(void) {
  test_s1();
  test_s2();
  test_s3();
  test_s4();
  test_s5();
  test_s8();
  if (fallas > 0) {
    printf("test_simulacion: %d fallas\n", fallas);
    return 1;
  }
  printf("test_simulacion: todo bien\n");
  return 0;
}
