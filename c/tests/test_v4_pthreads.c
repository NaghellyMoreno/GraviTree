/*
 * test_v4_pthreads.c: pruebas de v4 pthreads.
 *
 * Las P son las de v3 (O1 a O6 de test_v3_openmp.c), con motor_pthreads en
 * lugar de motor_openmp y la misma referencia: motor_secuencial, con 1, 2, 3
 * y 4 hilos. v4 reparte igual que v3 (los mismos trozos, el mismo scan por
 * bloques), así que vale lo mismo: todo bit a bit salvo las sumas prefijas
 * con p > 1 y θ > 0, que van dentro de TOL_SUMAS.
 *
 *  P1. ordenar: caja, claves, perm y las 10 columnas (uniforme, pares
 *      repetidos, y N = 3 y N = 1, con más hilos que partículas).
 *  P2. dos pasos con la nube reflejada entre ellos: perm se compone.
 *  P3. un paso completo con θ = 0 (bit a bit) y θ = 0,5, en uniforme, pares
 *      repetidos y Plummer.
 *  P4. iniciar con --chunk válido corre igual que la secuencial; --chunk 0,
 *      x, -3 o 2.5 y --medir-reserva con un valor terminan con código 2.
 *  P5. construir_arbol contra arbol_construir: estructura bit a bit, masa y
 *      cm dentro de TOL_SUMAS (bit a bit con p = 1), con crecimiento forzado.
 *  P6. el ejecutable con --medir-reserva imprime en stderr la línea
 *      reserva_nivel,…,construccion,…,fraccion,… con la fracción en (0, 1);
 *      sin la opción no la imprime, y con --medir-reserva 0 termina con 2.
 *
 * Propias de v4:
 *
 *  T1. barrera: con 2, 3 y 8 hilos, 10 000 cruces seguidos. Un contador por
 *      generación comprueba que nadie cruza antes de que lleguen todos y que
 *      nadie llega dos generaciones adelante.
 *  T2. cola de trozos: con 8 hilos y chunk ∈ {1, 7, 64, N}, cada índice se
 *      toma exactamente una vez (un arreglo de conteo da 1 en todos). Además,
 *      aceleraciones del Motor con p = 8 y esos chunks, bit a bit contra
 *      acc_rango sobre todo el rango.
 *  T3. iniciar → paso → cerrar varias veces con p distinto: mientras el Motor
 *      vive hay p − 1 hilos más, y después de cerrar no queda ninguno.
 *
 * Se compila con $(CC) -pthread (objetivo test-v4 del Makefile).
 */
#include "gravitree/arbol.h"
#include "gravitree/dominio.h"
#include "gravitree/motor.h"
#include "gravitree/versiones.h"

#include "../src/versiones/barrera.h"
#include "../src/versiones/cola.h"
#include "apoyo/generadores.h"

#include <math.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>
#include <unistd.h>

#if defined(__APPLE__)
#include <mach/mach.h>
#endif

/* Si una barrera o un join se cuelga, SIGALRM termina la prueba con error en
 * vez de dejarla esperando para siempre. */
#define SEGUNDOS_MAX 300

#define N_COLUMNAS 10
#define EPS 0.01
#define DT 0.001
/* La misma de test_v3_openmp.c: ver allí por qué 1e-12. */
#define TOL_SUMAS 1e-12

static int fallas = 0;

static void revisar(const char *nombre, int condicion) {
  if (condicion) {
    printf("  ok    %s\n", nombre);
  } else {
    printf("  FALLA %s\n", nombre);
    fallas++;
  }
}

/* ---- partículas de prueba (las mismas de test_v3_openmp.c) ---- */

static void columnas(const Particulas *ps, double *col[N_COLUMNAS]) {
  double *c[N_COLUMNAS] = {ps->x,  ps->y,  ps->z,  ps->vx, ps->vy,
                           ps->vz, ps->ax, ps->ay, ps->az, ps->m};
  memcpy(col, c, sizeof c);
}

static Particulas particulas_copiar(const Particulas *origen) {
  Particulas ps;
  particulas_reservar(&ps, origen->n);
  double *dest[N_COLUMNAS], *orig[N_COLUMNAS];
  columnas(&ps, dest);
  columnas(origen, orig);
  for (int c = 0; c < N_COLUMNAS; c++) {
    memcpy(dest[c], orig[c], origen->n * sizeof(double));
  }
  memcpy(ps.claves, origen->claves, origen->n * sizeof(uint64_t));
  memcpy(ps.perm, origen->perm, origen->n * sizeof(int));
  ps.caja = origen->caja;
  return ps;
}

/* n partículas en [0, 1)³ en el orden del archivo (perm identidad); con
 * `pares`, las filas 2j y 2j+1 son iguales. */
static Particulas generar(int n, uint64_t semilla, int pares) {
  Particulas ps;
  particulas_reservar(&ps, n);
  double *col[N_COLUMNAS];
  columnas(&ps, col);
  for (int i = 0; i < n; i++) {
    int fuente = pares ? i - i % 2 : i;
    for (int c = 0; c < N_COLUMNAS; c++) {
      col[c][i] = fuente != i ? col[c][fuente] : uniforme01(&semilla);
    }
    if (fuente == i) {
      ps.m[i] = (0.5 + ps.m[i]) / n;
    }
    ps.perm[i] = i;
  }
  return ps;
}

static Particulas generar_plummer_con_v(int n, uint64_t semilla) {
  Particulas ps = generar_plummer(n, semilla, 0.1, 0.0);
  for (int i = 0; i < n; i++) {
    ps.vx[i] = uniforme01(&semilla) - 0.5;
    ps.vy[i] = uniforme01(&semilla) - 0.5;
    ps.vz[i] = uniforme01(&semilla) - 0.5;
  }
  return ps;
}

static int iguales(const Particulas *a, const Particulas *b) {
  int n = a->n;
  if (n != b->n || memcmp(&a->caja, &b->caja, sizeof(Caja)) != 0 ||
      memcmp(a->claves, b->claves, n * sizeof(uint64_t)) != 0 ||
      memcmp(a->perm, b->perm, n * sizeof(int)) != 0) {
    return 0;
  }
  double *ca[N_COLUMNAS], *cb[N_COLUMNAS];
  columnas(a, ca);
  columnas(b, cb);
  for (int c = 0; c < N_COLUMNAS; c++) {
    if (memcmp(ca[c], cb[c], n * sizeof(double)) != 0) {
      return 0;
    }
  }
  return 1;
}

static double error_columna(const double *a, const double *b, int n) {
  double dif = 0.0, escala = 0.0;
  for (int i = 0; i < n; i++) {
    dif = fmax(dif, fabs(a[i] - b[i]));
    escala = fmax(escala, fabs(b[i]));
  }
  return escala > 0.0 ? dif / escala : dif;
}

static int cercanos(const Particulas *a, const Particulas *b) {
  int n = a->n;
  if (n != b->n || memcmp(&a->caja, &b->caja, sizeof(Caja)) != 0 ||
      memcmp(a->claves, b->claves, n * sizeof(uint64_t)) != 0 ||
      memcmp(a->perm, b->perm, n * sizeof(int)) != 0 ||
      memcmp(a->m, b->m, n * sizeof(double)) != 0) {
    return 0;
  }
  double *ca[N_COLUMNAS], *cb[N_COLUMNAS];
  columnas(a, ca);
  columnas(b, cb);
  for (int c = 0; c < N_COLUMNAS; c++) {
    if (!(error_columna(ca[c], cb[c], n) <= TOL_SUMAS)) {
      return 0;
    }
  }
  return 1;
}

/* ---- motores ---- */

static Parametros parametros(int p, double theta) {
  Parametros par = {0};
  par.input = "prueba";
  par.steps = 1;
  par.dt = DT;
  par.eps = EPS;
  par.theta = theta;
  par.p = p;
  return par;
}

static void paso(const Motor *mo, Particulas *ps, Arbol *a) {
  mo->ordenar(ps);
  mo->construir_arbol(ps, a);
  mo->aceleraciones(a, ps);
  mo->kick(ps, DT / 2);
  mo->drift(ps, DT);
}

static Particulas correr(const Motor *mo, const Parametros *par,
                         const Particulas *archivo, int solo_ordenar) {
  Particulas ps = particulas_copiar(archivo);
  mo->iniciar(par);
  if (solo_ordenar) {
    mo->ordenar(&ps);
  } else {
    Arbol *a = arbol_crear(ps.n);
    paso(mo, &ps, a);
    arbol_destruir(a);
  }
  mo->cerrar();
  return ps;
}

/* ---- P1 a P3: igual a la secuencial ---- */

static void prueba_igual_a_secuencial(const char *nombre,
                                      const Particulas *archivo, double theta,
                                      int solo_ordenar) {
  Parametros par_sec = parametros(1, theta);
  Particulas ref = correr(&motor_secuencial, &par_sec, archivo, solo_ordenar);
  for (int p = 1; p <= 4; p++) {
    Parametros par = parametros(p, theta);
    Particulas ps = correr(&motor_pthreads, &par, archivo, solo_ordenar);
    int exacto = solo_ordenar || theta == 0.0 || p == 1;
    char texto[160];
    snprintf(texto, sizeof texto, "%s, p = %d: %s", nombre, p,
             exacto ? "igual a la secuencial" : "secuencial ± TOL_SUMAS");
    revisar(texto, exacto ? iguales(&ps, &ref) : cercanos(&ps, &ref));
    particulas_destruir(&ps);
  }
  particulas_destruir(&ref);
}

static void prueba_ordenar(void) {
  struct {
    const char *nombre;
    int n, pares;
  } casos[] = {{"P1 ordenar, uniforme N = 2000", 2000, 0},
               {"P1 ordenar, pares repetidos N = 2000", 2000, 1},
               {"P1 ordenar, N = 3 (menos partículas que hilos)", 3, 0},
               {"P1 ordenar, N = 1", 1, 0}};
  for (size_t k = 0; k < sizeof casos / sizeof casos[0]; k++) {
    Particulas archivo = generar(casos[k].n, 42, casos[k].pares);
    prueba_igual_a_secuencial(casos[k].nombre, &archivo, 0.5, 1);
    particulas_destruir(&archivo);
  }
}

static void prueba_dos_pasos(int pares) {
  Particulas archivo = generar(2000, 7, pares);
  Particulas res[5];
  for (int p = 0; p <= 4; p++) { /* p = 0: la secuencial */
    const Motor *mo = p == 0 ? &motor_secuencial : &motor_pthreads;
    Parametros par = parametros(p == 0 ? 1 : p, 0.5);
    res[p] = particulas_copiar(&archivo);
    mo->iniciar(&par);
    mo->ordenar(&res[p]);
    for (int k = 0; k < res[p].n; k++) {
      res[p].x[k] = 1.0 - res[p].x[k];
      res[p].y[k] = 1.0 - res[p].y[k];
      res[p].z[k] = 1.0 - res[p].z[k];
    }
    mo->ordenar(&res[p]);
    mo->cerrar();
  }
  for (int p = 1; p <= 4; p++) {
    char texto[128];
    snprintf(texto, sizeof texto,
             "P2 dos pasos%s, p = %d: perm sigue apuntando al archivo",
             pares ? " con pares" : "", p);
    revisar(texto, iguales(&res[p], &res[0]));
  }
  for (int p = 0; p <= 4; p++) {
    particulas_destruir(&res[p]);
  }
  particulas_destruir(&archivo);
}

static void prueba_paso_completo(void) {
  Particulas uniforme = generar(2000, 42, 0);
  Particulas pares = generar(2000, 42, 1);
  Particulas plummer = generar_plummer_con_v(2000, 5);
  double thetas[] = {0.0, 0.5};
  for (int k = 0; k < 2; k++) {
    char nombre[96];
    snprintf(nombre, sizeof nombre, "P3 paso, uniforme, θ = %.1f", thetas[k]);
    prueba_igual_a_secuencial(nombre, &uniforme, thetas[k], 0);
    snprintf(nombre, sizeof nombre, "P3 paso, pares, θ = %.1f", thetas[k]);
    prueba_igual_a_secuencial(nombre, &pares, thetas[k], 0);
    snprintf(nombre, sizeof nombre, "P3 paso, Plummer, θ = %.1f", thetas[k]);
    prueba_igual_a_secuencial(nombre, &plummer, thetas[k], 0);
  }
  particulas_destruir(&plummer);
  particulas_destruir(&pares);
  particulas_destruir(&uniforme);
}

/* ---- P4: opciones de iniciar ---- */

/* Un paso con θ = 0 (bit a bit) y las opciones `extra`, contra la
 * secuencial. */
static void revisar_chunk_valido(const char *nombre, int p, const char *chunk) {
  Particulas archivo = generar(2000, 11, 0);
  Parametros par_sec = parametros(1, 0.0);
  Particulas ref = correr(&motor_secuencial, &par_sec, &archivo, 0);
  Parametros par = parametros(p, 0.0);
  if (chunk != NULL) {
    par.n_extra = 1;
    par.extra[0] = (ParamExtra){"chunk", chunk};
  }
  Particulas ps = correr(&motor_pthreads, &par, &archivo, 0);
  char texto[128];
  snprintf(texto, sizeof texto, "P4 %s, p = %d: paso igual a la secuencial",
           nombre, p);
  revisar(texto, iguales(&ps, &ref));
  particulas_destruir(&ps);
  particulas_destruir(&ref);
  particulas_destruir(&archivo);
}

/*
 * iniciar con una opción inválida termina el proceso (no devuelve error), así
 * que se prueba en un hijo. Devuelve su código de salida: 2 es el esperado;
 * 0 si iniciar la aceptó. El hijo no crea hilos si rechaza la opción.
 */
static int codigo_iniciar(const char *clave, const char *valor) {
  fflush(stdout);
  pid_t pid = fork();
  if (pid == 0) {
    if (freopen("/dev/null", "w", stderr) == NULL) {
      _exit(99);
    }
    Parametros par = parametros(2, 0.5);
    par.n_extra = 1;
    par.extra[0] = (ParamExtra){clave, valor};
    motor_pthreads.iniciar(&par);
    motor_pthreads.cerrar();
    _exit(0);
  }
  int s;
  if (pid < 0 || waitpid(pid, &s, 0) != pid) {
    return -1;
  }
  return WIFEXITED(s) ? WEXITSTATUS(s) : -1;
}

static void prueba_iniciar(void) {
  revisar_chunk_valido("sin --chunk (64)", 3, NULL);
  revisar_chunk_valido("--chunk 1", 4, "1");
  revisar_chunk_valido("--chunk 10", 2, "10");
  revisar_chunk_valido("--chunk 5000 (más que N)", 4, "5000");

  const char *invalidos[][2] = {
      {"chunk", "0"},   {"chunk", "x"},         {"chunk", "-3"},
      {"chunk", "2.5"}, {"medir-reserva", "0"}, {"medir-reserva", "si"}};
  for (size_t k = 0; k < sizeof invalidos / sizeof invalidos[0]; k++) {
    int codigo = codigo_iniciar(invalidos[k][0], invalidos[k][1]);
    char texto[128];
    snprintf(texto, sizeof texto, "P4 --%s %s: termina con código 2 (dio %d)",
             invalidos[k][0], invalidos[k][1], codigo);
    revisar(texto, codigo == 2);
  }
  int codigo = codigo_iniciar("medir-reserva", "1");
  char texto[128];
  snprintf(texto, sizeof texto,
           "P4 --medir-reserva sin valor (\"1\"): se acepta (dio %d)", codigo);
  revisar(texto, codigo == 0);
}

/* ---- P5: árbol contra arbol_construir ---- */

static int misma_estructura(const Arbol *a, const Arbol *b) {
  size_t k = (size_t)a->n_nodos;
  return a->n_nodos == b->n_nodos &&
         memcmp(a->inicio, b->inicio, k * sizeof(int)) == 0 &&
         memcmp(a->cuenta, b->cuenta, k * sizeof(int)) == 0 &&
         memcmp(a->primer_hijo, b->primer_hijo, k * sizeof(int)) == 0 &&
         memcmp(a->siguiente, b->siguiente, k * sizeof(int)) == 0 &&
         memcmp(a->lado, b->lado, k * sizeof(double)) == 0;
}

static double error_masa_cm(const Arbol *a, const Arbol *b) {
  double err = 0.0;
  for (int k = 0; k < a->n_nodos; k++) {
    err = fmax(err, fabs(a->masa[k] - b->masa[k]) / b->masa[k]);
    err = fmax(err, fabs(a->cm_x[k] - b->cm_x[k]) / b->lado[0]);
    err = fmax(err, fabs(a->cm_y[k] - b->cm_y[k]) / b->lado[0]);
    err = fmax(err, fabs(a->cm_z[k] - b->cm_z[k]) / b->lado[0]);
  }
  return err;
}

static void prueba_arbol(const char *nombre, const Particulas *archivo) {
  Parametros par_sec = parametros(1, 0.5);
  Particulas ps = correr(&motor_secuencial, &par_sec, archivo, 1);
  Arbol *ref = arbol_crear(ps.n);
  arbol_construir(ref, &ps);
  for (int p = 1; p <= 4; p++) {
    Parametros par = parametros(p, 0.5);
    /* Capacidad para 1 partícula: obliga a crecer la memoria. */
    Arbol *a = arbol_crear(1);
    motor_pthreads.iniciar(&par);
    motor_pthreads.construir_arbol(&ps, a);
    motor_pthreads.cerrar();
    int estructura = misma_estructura(a, ref);
    double err = estructura ? error_masa_cm(a, ref) : INFINITY;
    char texto[160];
    snprintf(texto, sizeof texto,
             "P5 árbol, %s, p = %d: %d nodos, estructura igual, masa y cm "
             "%s (error %.1e)",
             nombre, p, ref->n_nodos, p == 1 ? "bit a bit" : "± TOL_SUMAS",
             err);
    revisar(texto, estructura && (p == 1 ? err == 0.0 : err <= TOL_SUMAS));
    arbol_destruir(a);
  }
  arbol_destruir(ref);
  particulas_destruir(&ps);
}

static void prueba_arboles(void) {
  Particulas uniforme = generar(2000, 42, 0);
  Particulas pares = generar(2000, 42, 1);
  Particulas plummer = generar_plummer_con_v(2000, 5);
  Particulas repetidas = generar_repetidas(500, 100, 5, 9);
  Particulas tres = generar(3, 42, 0);
  Particulas una = generar(1, 42, 0);
  prueba_arbol("uniforme N = 2000", &uniforme);
  prueba_arbol("pares repetidos", &pares);
  prueba_arbol("Plummer", &plummer);
  prueba_arbol("grupos de 5 repetidas", &repetidas);
  prueba_arbol("N = 3", &tres);
  prueba_arbol("N = 1", &una);
  particulas_destruir(&una);
  particulas_destruir(&tres);
  particulas_destruir(&repetidas);
  particulas_destruir(&plummer);
  particulas_destruir(&pares);
  particulas_destruir(&uniforme);
}

/* ---- P6: --medir-reserva en el ejecutable ---- */

/* tsan-v4 la cambia por el ejecutable compilado con -fsanitize=thread. */
#ifndef BINARIO_V4
#define BINARIO_V4 "build/pthreads/gravitree_pthreads"
#endif
#define RUTA_GOLDEN "tests/golden/ic_2000.txt"
#define PREFIJO_RESERVA "reserva_nivel,"

/*
 * Corre el ejecutable con el golden y las opciones `extra`. Lee su stderr
 * (stdout va a /dev/null), cuenta en *veces las líneas que empiezan con
 * PREFIJO_RESERVA y guarda la última en `linea` ("" si no hay). Devuelve el
 * código de salida, o -1 si no se pudo correr.
 */
static int correr_v4(const char *extra, char *linea, size_t tam, int *veces) {
  char orden[512];
  snprintf(orden, sizeof orden,
           "%s --input %s --steps 2 -p 2 %s 2>&1 >/dev/null", BINARIO_V4,
           RUTA_GOLDEN, extra);
  linea[0] = '\0';
  *veces = 0;
  fflush(stdout);
  FILE *f = popen(orden, "r");
  if (f == NULL) {
    return -1;
  }
  char buf[512];
  while (fgets(buf, sizeof buf, f) != NULL) {
    if (strncmp(buf, PREFIJO_RESERVA, strlen(PREFIJO_RESERVA)) == 0) {
      snprintf(linea, tam, "%s", buf);
      (*veces)++;
    }
  }
  int s = pclose(f);
  return WIFEXITED(s) ? WEXITSTATUS(s) : -1;
}

static void prueba_medir_reserva(void) {
  char linea[512];
  int veces;
  int codigo = correr_v4("--medir-reserva", linea, sizeof linea, &veces);
  revisar("P6 --medir-reserva: termina con código 0", codigo == 0);
  revisar("P6 --medir-reserva: una línea reserva_nivel en stderr", veces == 1);

  double reserva = 0.0, construccion = 0.0, fraccion = 0.0;
  int leidos = sscanf(linea, "reserva_nivel,%lf,construccion,%lf,fraccion,%lf",
                      &reserva, &construccion, &fraccion);
  revisar("P6 formato reserva_nivel,<s>,construccion,<s>,fraccion,<f>",
          leidos == 3);
  printf("        reserva %.3e s, construcción %.3e s, fracción %.3f\n",
         reserva, construccion, fraccion);
  revisar("P6 reserva > 0 y fracción en (0, 1)",
          leidos == 3 && reserva > 0.0 && fraccion > 0.0 && fraccion < 1.0);
  revisar("P6 fracción = reserva / construccion",
          leidos == 3 && construccion > 0.0 &&
              fabs(fraccion - reserva / construccion) <= 1e-12);

  codigo = correr_v4("", linea, sizeof linea, &veces);
  revisar("P6 sin la opción: código 0 y ninguna línea reserva_nivel",
          codigo == 0 && veces == 0);

  codigo = correr_v4("--medir-reserva 0", linea, sizeof linea, &veces);
  char texto[128];
  snprintf(texto, sizeof texto,
           "P6 --medir-reserva 0: termina con código 2 (dio %d)", codigo);
  revisar(texto, codigo == 2);
}

/* ---- T1: barrera ---- */

#define CRUCES 10000

typedef struct {
  Barrera *b;
  int hilos;
  atomic_int *llegados; /* llegados[g]: cuántos llegaron a la generación g */
  atomic_int *errores;
} DatosT1;

/*
 * Cada hilo anota su llegada a la generación g y cruza la barrera. Al salir,
 * todos tienen que haber llegado a g (si no, alguien cruzó antes de tiempo) y
 * nadie puede haber llegado a g + 2 (para eso haría falta cruzar g + 1, que
 * todavía espera a este hilo).
 */
static void *cruzar(void *arg) {
  DatosT1 *d = arg;
  for (int g = 0; g < CRUCES; g++) {
    atomic_fetch_add(&d->llegados[g], 1);
    barrera_esperar(d->b);
    if (atomic_load(&d->llegados[g]) != d->hilos ||
        (g + 2 < CRUCES && atomic_load(&d->llegados[g + 2]) != 0)) {
      atomic_fetch_add(d->errores, 1);
    }
  }
  return NULL;
}

static void prueba_barrera(int hilos) {
  Barrera b;
  barrera_iniciar(&b, hilos);
  atomic_int *llegados = calloc(CRUCES, sizeof(atomic_int));
  atomic_int errores = 0;
  DatosT1 d = {&b, hilos, llegados, &errores};
  pthread_t *t = malloc((size_t)hilos * sizeof(pthread_t));
  for (int k = 0; k < hilos; k++) {
    pthread_create(&t[k], NULL, cruzar, &d);
  }
  for (int k = 0; k < hilos; k++) {
    pthread_join(t[k], NULL);
  }
  int cuentas_bien = 1;
  for (int g = 0; g < CRUCES; g++) {
    cuentas_bien = cuentas_bien && atomic_load(&llegados[g]) == hilos;
  }
  char texto[128];
  snprintf(texto, sizeof texto,
           "T1 barrera, %d hilos, %d cruces: nadie se adelanta (%d errores)",
           hilos, CRUCES, atomic_load(&errores));
  revisar(texto, atomic_load(&errores) == 0 && cuentas_bien);
  free(t);
  free(llegados);
  barrera_destruir(&b);
}

/* ---- T2: cola de trozos ---- */

#define HILOS_T2 8
#define N_T2 10007 /* primo: ningún chunk lo divide */

typedef struct {
  ColaTrozos *cola;
  atomic_int *conteo; /* conteo[i]: cuántas veces se tomó i */
  atomic_int *malos;  /* trozos vacíos, fuera de [0, n) o de más de chunk */
} DatosT2;

static void *tomar_trozos(void *arg) {
  DatosT2 *d = arg;
  int desde, hasta;
  while (cola_tomar(d->cola, &desde, &hasta)) {
    if (!(0 <= desde && desde < hasta && hasta <= d->cola->n &&
          hasta - desde <= d->cola->chunk)) {
      atomic_fetch_add(d->malos, 1);
      continue;
    }
    for (int i = desde; i < hasta; i++) {
      atomic_fetch_add(&d->conteo[i], 1);
    }
  }
  return NULL;
}

static void prueba_cola(int chunk) {
  ColaTrozos cola;
  cola_reiniciar(&cola, N_T2, chunk);
  atomic_int *conteo = calloc(N_T2, sizeof(atomic_int));
  atomic_int malos = 0;
  DatosT2 d = {&cola, conteo, &malos};
  /* pthread_create ordena la memoria: los hilos ven la cola reiniciada. */
  pthread_t t[HILOS_T2];
  for (int k = 0; k < HILOS_T2; k++) {
    pthread_create(&t[k], NULL, tomar_trozos, &d);
  }
  for (int k = 0; k < HILOS_T2; k++) {
    pthread_join(t[k], NULL);
  }
  int unos = 0;
  for (int i = 0; i < N_T2; i++) {
    unos += atomic_load(&conteo[i]) == 1;
  }
  char texto[160];
  snprintf(texto, sizeof texto,
           "T2 cola, %d hilos, N = %d, chunk = %d: %d de %d índices tomados "
           "una sola vez, %d trozos malos",
           HILOS_T2, N_T2, chunk, unos, N_T2, atomic_load(&malos));
  revisar(texto, unos == N_T2 && atomic_load(&malos) == 0);
  free(conteo);
}

/* aceleraciones del Motor con p = 8 contra acc_rango sobre [0, n): cada
 * partícula escribe solo su i, así que tiene que dar lo mismo bit a bit. */
static void prueba_acc_chunk(const char *chunk, int n) {
  Particulas archivo = generar_plummer_con_v(n, 3);
  Parametros par_sec = parametros(1, 0.5);
  Particulas ref = correr(&motor_secuencial, &par_sec, &archivo, 1);
  Parametros par = parametros(HILOS_T2, 0.5);
  Arbol *a = arbol_crear(n);
  arbol_construir(a, &ref);
  Particulas ps = particulas_copiar(&ref);
  acc_rango(a, &ref, 0, n, 0.5, EPS, NULL);

  par.n_extra = 1;
  par.extra[0] = (ParamExtra){"chunk", chunk};
  motor_pthreads.iniciar(&par);
  motor_pthreads.aceleraciones(a, &ps);
  motor_pthreads.cerrar();
  char texto[128];
  snprintf(texto, sizeof texto,
           "T2 aceleraciones, p = %d, chunk = %s: bit a bit contra acc_rango",
           HILOS_T2, chunk);
  revisar(texto, iguales(&ps, &ref));
  particulas_destruir(&ps);
  particulas_destruir(&ref);
  particulas_destruir(&archivo);
  arbol_destruir(a);
}

static void prueba_colas(void) {
  int chunks[] = {1, 7, 64, N_T2};
  for (size_t k = 0; k < sizeof chunks / sizeof chunks[0]; k++) {
    prueba_cola(chunks[k]);
  }
  prueba_acc_chunk("1", 3001);
  prueba_acc_chunk("7", 3001);
  prueba_acc_chunk("64", 3001);
  prueba_acc_chunk("3001", 3001);
}

/* ---- T3: iniciar y cerrar varias veces ---- */

/* Hilos vivos del proceso, o -1 si la plataforma no deja contarlos. */
static int contar_hilos(void) {
#if defined(__APPLE__)
  thread_act_array_t lista;
  mach_msg_type_number_t n;
  if (task_threads(mach_task_self(), &lista, &n) != KERN_SUCCESS) {
    return -1;
  }
  for (mach_msg_type_number_t k = 0; k < n; k++) {
    mach_port_deallocate(mach_task_self(), lista[k]);
  }
  vm_deallocate(mach_task_self(), (vm_address_t)lista,
                n * sizeof(thread_act_t));
  return (int)n;
#elif defined(__linux__)
  FILE *f = fopen("/proc/self/status", "r");
  if (f == NULL) {
    return -1;
  }
  char linea[256];
  int n = -1;
  while (fgets(linea, sizeof linea, f) != NULL) {
    if (sscanf(linea, "Threads: %d", &n) == 1) {
      break;
    }
  }
  fclose(f);
  return n;
#else
  return -1;
#endif
}

/* Después de pthread_join el sistema puede tardar un poco en borrar el hilo
 * de la lista: se espera hasta 1 s a que la cuenta llegue a `esperado`. */
static int hilos_al_final(int esperado) {
  int n = contar_hilos();
  for (int k = 0; k < 100 && n != esperado; k++) {
    usleep(10000);
    n = contar_hilos();
  }
  return n;
}

static void *no_hace_nada(void *arg) { return arg; }

/*
 * Cuenta de hilos de base. Antes se crea y se une un hilo: con
 * -fsanitize=thread, el runtime de TSan arranca su propio hilo en el primer
 * pthread_create y se queda vivo; así ya está contado en la base. Después se
 * espera a que la cuenta no cambie en 5 lecturas seguidas.
 */
static int hilos_de_base(void) {
  pthread_t t;
  pthread_create(&t, NULL, no_hace_nada, NULL);
  pthread_join(t, NULL);
  int n = contar_hilos(), iguales_seguidas = 0;
  for (int k = 0; k < 100 && iguales_seguidas < 5; k++) {
    usleep(10000);
    int m = contar_hilos();
    iguales_seguidas = m == n ? iguales_seguidas + 1 : 0;
    n = m;
  }
  return n;
}

static void prueba_reiniciar(void) {
  int base = hilos_de_base();
  if (base < 0) {
    printf("  --    T3 sin forma de contar hilos en esta plataforma\n");
  }
  Particulas archivo = generar(2000, 21, 0);
  Parametros par_sec = parametros(1, 0.0);
  Particulas ref = correr(&motor_secuencial, &par_sec, &archivo, 0);
  int ps_hilos[] = {3, 1, 8, 2, 4};
  for (size_t k = 0; k < sizeof ps_hilos / sizeof ps_hilos[0]; k++) {
    int p = ps_hilos[k];
    Parametros par = parametros(p, 0.0);
    Particulas ps = particulas_copiar(&archivo);
    Arbol *a = arbol_crear(ps.n);
    motor_pthreads.iniciar(&par);
    int durante = contar_hilos();
    paso(&motor_pthreads, &ps, a);
    motor_pthreads.cerrar();
    int despues = hilos_al_final(base);
    char texto[160];
    snprintf(texto, sizeof texto,
             "T3 iniciar/cerrar #%zu, p = %d: paso igual, hilos %d → %d → %d",
             k + 1, p, base, durante, despues);
    int cuentas = base < 0 || (durante == base + p - 1 && despues == base);
    revisar(texto, iguales(&ps, &ref) && cuentas);
    arbol_destruir(a);
    particulas_destruir(&ps);
  }
  particulas_destruir(&ref);
  particulas_destruir(&archivo);
}

int main(void) {
  alarm(SEGUNDOS_MAX);
  printf("test_v4_pthreads\n");
  /* T3 primero: cuenta los hilos del proceso, y todavía no hay hilos de
   * otras pruebas que el sistema esté por borrar. */
  prueba_reiniciar();
  prueba_barrera(2);
  prueba_barrera(3);
  prueba_barrera(8);
  prueba_colas();
  prueba_ordenar();
  prueba_dos_pasos(0);
  prueba_dos_pasos(1);
  prueba_paso_completo();
  prueba_iniciar();
  prueba_arboles();
  prueba_medir_reserva();
  if (fallas > 0) {
    printf("test_v4_pthreads: %d fallas\n", fallas);
    return 1;
  }
  printf("test_v4_pthreads: todo bien\n");
  return 0;
}
