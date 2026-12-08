/*
 * test_v3_openmp.c: pruebas del Motor OpenMP (v3) contra el Motor secuencial.
 *
 * motor_secuencial es la referencia. Con 1, 2, 3 y 4 hilos, motor_openmp debe
 * dar exactamente lo mismo, bit a bit: cada partícula hace las mismas cuentas
 * en el mismo orden y solo cambia qué hilo las hace.
 *
 *  O1. ordenar: caja, claves, perm y las 10 columnas (uniforme, pares
 *      repetidos, y N = 3 y N = 1, con más hilos que partículas).
 *  O2. dos pasos con la nube reflejada entre ellos: perm se compone y sigue
 *      apuntando a la fila del archivo.
 *  O3. un paso completo (ordenar, árbol, aceleraciones, kick y drift) con
 *      θ = 0 y θ = 0,5, en uniforme, pares repetidos y Plummer.
 *  O4. iniciar fija p hilos y lee --schedule y --chunk con param_extra.
 *
 * Las partículas se generan con semilla fija (sin io), con splitmix64 y
 * uniforme01 de apoyo/generadores, en el orden del archivo (perm identidad).
 * Se compila con $(OMPCC) -fopenmp (objetivo test-v3 del Makefile).
 */
#include "gravitree/arbol.h"
#include "gravitree/dominio.h"
#include "gravitree/motor.h"
#include "gravitree/versiones.h"

#include "apoyo/generadores.h"

#include <omp.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#define N_COLUMNAS 10
#define EPS 0.01
#define DT 0.001

static int fallas = 0;

static void revisar(const char *nombre, int condicion) {
  if (condicion) {
    printf("  ok    %s\n", nombre);
  } else {
    printf("  FALLA %s\n", nombre);
    fallas++;
  }
}

/* ---- partículas de prueba ---- */

/* Las 10 columnas de ps en un orden fijo, para recorrerlas con un for. */
static void columnas(const Particulas *ps, double *col[N_COLUMNAS]) {
  double *c[N_COLUMNAS] = {ps->x,  ps->y,  ps->z,  ps->vx, ps->vy,
                           ps->vz, ps->ax, ps->ay, ps->az, ps->m};
  memcpy(col, c, sizeof c);
}

/* Copia profunda: cada motor trabaja sobre su copia. */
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

/*
 * n partículas en [0, 1)³ en el orden del archivo: perm es la identidad, como
 * la deja io. Cada columna tiene valores distintos para que un error en
 * cualquiera se note; las masas, entre 0,5/n y 1,5/n. Con `pares`, las filas
 * 2j y 2j+1 son iguales: claves repetidas, para probar el desempate.
 */
static Particulas generar(int n, uint64_t semilla, int pares) {
  Particulas ps; /* reservar deja todo en cero, claves incluidas */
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

/* Plummer de apoyo/generadores, con velocidades para que kick y drift
 * tengan trabajo (los generadores las dejan en cero). */
static Particulas generar_plummer_con_v(int n, uint64_t semilla) {
  Particulas ps = generar_plummer(n, semilla, 0.1, 0.0);
  for (int i = 0; i < n; i++) {
    ps.vx[i] = uniforme01(&semilla) - 0.5;
    ps.vy[i] = uniforme01(&semilla) - 0.5;
    ps.vz[i] = uniforme01(&semilla) - 0.5;
  }
  return ps;
}

/* 1 si a y b son idénticos: caja, claves, perm y las 10 columnas. */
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

/* Lo que hace simulacion en un paso, sin el primer medio kick. */
static void paso(const Motor *mo, Particulas *ps, Arbol *a) {
  mo->ordenar(ps);
  mo->construir_arbol(ps, a);
  mo->aceleraciones(a, ps);
  mo->kick(ps, DT / 2);
  mo->drift(ps, DT);
}

/* Copia de `archivo` con un paso de `mo` (o solo ordenar). */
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

/* ---- pruebas ---- */

/* O1 y O3: motor_openmp con p = 1..4 igual a motor_secuencial. */
static void prueba_igual_a_secuencial(const char *nombre,
                                      const Particulas *archivo, double theta,
                                      int solo_ordenar) {
  Parametros par_sec = parametros(1, theta);
  Particulas ref = correr(&motor_secuencial, &par_sec, archivo, solo_ordenar);
  for (int p = 1; p <= 4; p++) {
    Parametros par = parametros(p, theta);
    Particulas ps = correr(&motor_openmp, &par, archivo, solo_ordenar);
    char texto[160];
    snprintf(texto, sizeof texto, "%s, p = %d: igual a la secuencial", nombre,
             p);
    revisar(texto, iguales(&ps, &ref));
    particulas_destruir(&ps);
  }
  particulas_destruir(&ref);
}

static void prueba_ordenar(void) {
  struct {
    const char *nombre;
    int n, pares;
  } casos[] = {{"O1 ordenar, uniforme N = 2000", 2000, 0},
               {"O1 ordenar, pares repetidos N = 2000", 2000, 1},
               {"O1 ordenar, N = 3 (menos partículas que hilos)", 3, 0},
               {"O1 ordenar, N = 1", 1, 0}};
  for (size_t k = 0; k < sizeof casos / sizeof casos[0]; k++) {
    Particulas archivo = generar(casos[k].n, 42, casos[k].pares);
    prueba_igual_a_secuencial(casos[k].nombre, &archivo, 0.5, 1);
    particulas_destruir(&archivo);
  }
}

/*
 * O2: entre dos llamadas a ordenar la nube se refleja (x -> 1 - x, igual en
 * y y z), así que el orden Morton cambia por completo. Con 1 a 4 hilos, perm
 * tiene que quedar igual que en la secuencial después de los dos pasos.
 */
static void prueba_dos_pasos(int pares) {
  Particulas archivo = generar(2000, 7, pares);
  Particulas res[5];
  for (int p = 0; p <= 4; p++) { /* p = 0: la secuencial */
    const Motor *mo = p == 0 ? &motor_secuencial : &motor_openmp;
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
             "O2 dos pasos%s, p = %d: perm sigue apuntando al archivo",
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
    snprintf(nombre, sizeof nombre, "O3 paso, uniforme, θ = %.1f", thetas[k]);
    prueba_igual_a_secuencial(nombre, &uniforme, thetas[k], 0);
    snprintf(nombre, sizeof nombre, "O3 paso, pares, θ = %.1f", thetas[k]);
    prueba_igual_a_secuencial(nombre, &pares, thetas[k], 0);
    snprintf(nombre, sizeof nombre, "O3 paso, Plummer, θ = %.1f", thetas[k]);
    prueba_igual_a_secuencial(nombre, &plummer, thetas[k], 0);
  }
  particulas_destruir(&plummer);
  particulas_destruir(&pares);
  particulas_destruir(&uniforme);
}

/* O4: lo que iniciar deja fijado en OpenMP. */
static void revisar_iniciar(const char *nombre, Parametros *par,
                            omp_sched_t tipo, int chunk) {
  motor_openmp.iniciar(par);
  omp_sched_t tipo_leido;
  int chunk_leido;
  omp_get_schedule(&tipo_leido, &chunk_leido);
  char texto[128];
  snprintf(texto, sizeof texto, "O4 %s: %d hilos, schedule y chunk", nombre,
           par->p);
  revisar(texto, omp_get_max_threads() == par->p && tipo_leido == tipo &&
                     chunk_leido == chunk);
  motor_openmp.cerrar();
}

static void prueba_iniciar(void) {
  Parametros par = parametros(3, 0.5);
  revisar_iniciar("por defecto (dynamic, 64)", &par, omp_sched_dynamic, 64);

  par.p = 2;
  par.n_extra = 2;
  par.extra[0] = (ParamExtra){"schedule", "static"};
  par.extra[1] = (ParamExtra){"chunk", "10"};
  revisar_iniciar("--schedule static --chunk 10", &par, omp_sched_static, 10);

  par.n_extra = 3; /* si una opción se repite, gana la última */
  par.extra[2] = (ParamExtra){"schedule", "dynamic"};
  revisar_iniciar("--schedule repetido", &par, omp_sched_dynamic, 10);
}

int main(void) {
  printf("test_v3_openmp\n");
  prueba_ordenar();
  prueba_dos_pasos(0);
  prueba_dos_pasos(1);
  prueba_paso_completo();
  prueba_iniciar();
  if (fallas > 0) {
    printf("test_v3_openmp: %d fallas\n", fallas);
    return 1;
  }
  printf("test_v3_openmp: todo bien\n");
  return 0;
}
