/*
 * test_versiones.c: pruebas del Motor secuencial (M1 a M5).
 *
 * Las partículas de los generadores salen ya ordenadas por Morton; aquí se
 * desordenan con una permutación fija y se les ponen velocidades y
 * aceleraciones distintas de cero, para que ordenar tenga trabajo de verdad
 * en todos los campos. perm empieza en la identidad, como la deja io.
 */
#include "gravitree/arbol.h"
#include "gravitree/dominio.h"
#include "gravitree/io.h"
#include "gravitree/motor.h"
#include "gravitree/versiones.h"

#include "apoyo/estadistica.h"
#include "apoyo/generadores.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define N 2000
#define EPS 0.01
#define RUTA_GOLDEN "tests/golden/ic_2000.txt"
#define N_CAMPOS 10

static int fallas = 0;

static void revisar(const char *nombre, int condicion) {
  if (condicion) {
    printf("  ok    %s\n", nombre);
  } else {
    printf("  FALLA %s\n", nombre);
    fallas++;
  }
}

/* ---- utilidades ---- */

/* Los 10 campos double de ps, en un orden fijo. */
static void campos(Particulas *ps, double *c[N_CAMPOS]) {
  double *todos[N_CAMPOS] = {ps->x,  ps->y,  ps->z,  ps->vx, ps->vy,
                             ps->vz, ps->ax, ps->ay, ps->az, ps->m};
  memcpy(c, todos, sizeof todos);
}

static Parametros parametros(double theta) {
  Parametros par;
  memset(&par, 0, sizeof par);
  par.steps = 100;
  par.dt = 0.001;
  par.eps = EPS;
  par.theta = theta;
  par.p = 1;
  return par;
}

/*
 * Copia desordenada de g, reservada con particulas_reservar: la posición k
 * recibe la partícula s[k] de g, con s una permutación de Fisher-Yates.
 * Velocidades y aceleraciones al azar en [-1, 1); perm es la identidad.
 */
static Particulas desordenar(const Particulas *g, uint64_t semilla) {
  int n = g->n;
  int *s = malloc((size_t)n * sizeof(int));
  for (int k = 0; k < n; k++)
    s[k] = k;
  uint64_t estado = semilla;
  for (int k = n - 1; k > 0; k--) {
    int j = (int)(splitmix64(&estado) % (uint64_t)(k + 1));
    int t = s[k];
    s[k] = s[j];
    s[j] = t;
  }
  Particulas ps;
  particulas_reservar(&ps, n);
  for (int k = 0; k < n; k++) {
    ps.x[k] = g->x[s[k]];
    ps.y[k] = g->y[s[k]];
    ps.z[k] = g->z[s[k]];
    ps.m[k] = g->m[s[k]];
    ps.vx[k] = 2.0 * uniforme01(&estado) - 1.0;
    ps.vy[k] = 2.0 * uniforme01(&estado) - 1.0;
    ps.vz[k] = 2.0 * uniforme01(&estado) - 1.0;
    ps.ax[k] = 2.0 * uniforme01(&estado) - 1.0;
    ps.ay[k] = 2.0 * uniforme01(&estado) - 1.0;
    ps.az[k] = 2.0 * uniforme01(&estado) - 1.0;
    ps.perm[k] = k;
  }
  free(s);
  return ps;
}

/* Copia de los 10 campos de ps, campo por campo: 10·n doubles. */
static double *copiar_campos(Particulas *ps) {
  double *c[N_CAMPOS];
  campos(ps, c);
  double *copia = malloc((size_t)N_CAMPOS * ps->n * sizeof(double));
  for (int f = 0; f < N_CAMPOS; f++)
    memcpy(copia + (size_t)f * ps->n, c[f], ps->n * sizeof(double));
  return copia;
}

/* Iguales bit a bit (memcmp, no ==: distingue 0 de -0). */
static int mismos_bits(double a, double b) {
  return memcmp(&a, &b, sizeof a) == 0;
}

/*
 * Claves no decrecientes y, además, cada claves[k] es la clave Morton de la
 * partícula k con ps->caja. Sin lo segundo, unas claves en cero pasarían.
 */
static int claves_no_decrecientes(const Particulas *ps) {
  uint64_t *ref = malloc((size_t)ps->n * sizeof(uint64_t));
  claves_morton(ps, ps->caja, 0, ps->n, ref);
  int bien = memcmp(ref, ps->claves, ps->n * sizeof(uint64_t)) == 0;
  for (int k = 1; k < ps->n && bien; k++)
    bien = ps->claves[k - 1] <= ps->claves[k];
  free(ref);
  return bien;
}

static int es_permutacion(const int *perm, int n) {
  char *visto = calloc((size_t)n, 1);
  int bien = 1;
  for (int k = 0; k < n && bien; k++) {
    if (perm[k] < 0 || perm[k] >= n || visto[perm[k]])
      bien = 0;
    else
      visto[perm[k]] = 1;
  }
  free(visto);
  return bien;
}

/* campo[k] == original[perm[k]] bit a bit, para todo k y todo campo. */
static int campos_siguen_a_perm(Particulas *ps, const double *original) {
  double *c[N_CAMPOS];
  campos(ps, c);
  for (int f = 0; f < N_CAMPOS; f++) {
    const double *orig = original + (size_t)f * ps->n;
    for (int k = 0; k < ps->n; k++)
      if (!mismos_bits(c[f][k], orig[ps->perm[k]]))
        return 0;
  }
  return 1;
}

/* ---- M1: ordenar ---- */

static void test_m1(void) {
  printf("M1: ordenar sobre uniforme y Plummer\n");
  const Motor *mo = &motor_secuencial;
  Parametros par = parametros(0.5);
  for (int caso = 0; caso < 2; caso++) {
    Particulas g =
        caso == 0 ? generar_uniforme(N, 42) : generar_plummer(N, 42, 0.05, 0.5);
    const char *nombre = caso == 0 ? "uniforme" : "plummer";
    Particulas ps = desordenar(&g, 7);
    particulas_destruir(&g);
    double *original = copiar_campos(&ps);

    mo->iniciar(&par);
    mo->ordenar(&ps);
    char texto[96];
    snprintf(texto, sizeof texto,
             "%s: claves Morton correctas y no decrecientes", nombre);
    revisar(texto, claves_no_decrecientes(&ps));
    snprintf(texto, sizeof texto, "%s: perm es permutación de [0, N)", nombre);
    int perm_bien = es_permutacion(ps.perm, ps.n);
    revisar(texto, perm_bien);
    snprintf(texto, sizeof texto, "%s: campo[k] == original[perm[k]] (bits)",
             nombre);
    revisar(texto, perm_bien && campos_siguen_a_perm(&ps, original));
    /* La caja que deja ordenar es la de caja_raiz. */
    Caja c = caja_raiz(&ps);
    snprintf(texto, sizeof texto, "%s: ps->caja es caja_raiz", nombre);
    revisar(texto, memcmp(&c, &ps.caja, sizeof c) == 0);
    mo->cerrar();

    free(original);
    particulas_destruir(&ps);
  }
}

/* ---- M2: composición de perm ---- */

static void test_m2(void) {
  printf("M2: composición de perm\n");
  const Motor *mo = &motor_secuencial;
  Parametros par = parametros(0.5);
  Particulas g = generar_uniforme(N, 42);
  Particulas ps = desordenar(&g, 11);
  particulas_destruir(&g);
  double *original = copiar_campos(&ps);
  const double *m_orig = original + (size_t)9 * ps.n;
  const double *vx_orig = original + (size_t)3 * ps.n;

  mo->iniciar(&par);
  mo->ordenar(&ps);
  int *perm1 = malloc((size_t)ps.n * sizeof(int));
  memcpy(perm1, ps.perm, ps.n * sizeof(int));
  mo->ordenar(&ps);
  revisar("ordenar dos veces deja perm igual",
          memcmp(perm1, ps.perm, ps.n * sizeof(int)) == 0);

  mo->drift(&ps, 0.01);
  mo->ordenar(&ps);
  int cambios = 0;
  for (int k = 0; k < ps.n; k++)
    cambios += perm1[k] != ps.perm[k];
  /* Si el drift no cambiara el orden, la composición no se probaría. */
  revisar("después del drift el orden cambió", cambios > 0);
  int bien = es_permutacion(ps.perm, ps.n);
  for (int k = 0; k < ps.n && bien; k++)
    bien = mismos_bits(ps.m[k], m_orig[ps.perm[k]]) &&
           mismos_bits(ps.vx[k], vx_orig[ps.perm[k]]);
  revisar("m[k] y vx[k] == originales[perm[k]] tras drift y ordenar", bien);
  revisar("claves correctas y no decrecientes tras drift y ordenar",
          claves_no_decrecientes(&ps));
  mo->cerrar();

  free(perm1);
  free(original);
  particulas_destruir(&ps);
}

/* ---- M3 y M4: cadena completa contra acc_directa ---- */

/* ordenar → construir_arbol → aceleraciones con el Motor secuencial. */
static void cadena(Particulas *ps, double theta) {
  const Motor *mo = &motor_secuencial;
  Parametros par = parametros(theta);
  mo->iniciar(&par);
  mo->ordenar(ps);
  Arbol *a = arbol_crear(ps->n);
  mo->construir_arbol(ps, a);
  mo->aceleraciones(a, ps);
  arbol_destruir(a);
  mo->cerrar();
}

static void test_m3(void) {
  printf("M3: θ = 0 igual a acc_directa bit a bit\n");
  Particulas g = generar_uniforme(N, 42);
  Particulas ps = desordenar(&g, 13);
  particulas_destruir(&g);
  cadena(&ps, 0.0);
  double *bh = copiar_acc(&ps);
  acc_directa(&ps, 0, ps.n, EPS);
  int bien = 1;
  for (int i = 0; i < ps.n && bien; i++)
    bien = mismos_bits(ps.ax[i], bh[i]) &&
           mismos_bits(ps.ay[i], bh[ps.n + i]) &&
           mismos_bits(ps.az[i], bh[2 * ps.n + i]);
  revisar("aceleraciones == acc_directa (bits)", bien);
  free(bh);
  particulas_destruir(&ps);
}

static void test_m4(void) {
  printf("M4: θ = 0,5 en el golden\n");
  Particulas ps;
  if (leer_particulas(RUTA_GOLDEN, &ps) != IO_OK) {
    revisar("leer el golden", 0);
    return;
  }
  cadena(&ps, 0.5);
  double *bh = copiar_acc(&ps);
  acc_directa(&ps, 0, ps.n, EPS);
  /* errores mide ps contra una referencia: la referencia es la directa y
   * en ps se vuelve a poner lo del árbol. */
  double *dir = copiar_acc(&ps);
  for (int i = 0; i < ps.n; i++) {
    ps.ax[i] = bh[i];
    ps.ay[i] = bh[ps.n + i];
    ps.az[i] = bh[2 * ps.n + i];
  }
  double *error = malloc((size_t)ps.n * sizeof(double));
  errores(&ps, dir, error);
  double mediana = cuantil(error, ps.n, 0.5);
  printf("        mediana del error relativo: %.3e\n", mediana);
  revisar("mediana < 1e-2", mediana < 1e-2);
  free(error);
  free(dir);
  free(bh);
  particulas_destruir(&ps);
}

/* ---- M5: forma del Motor y ciclo de vida ---- */

static void test_m5(void) {
  printf("M5: reunir, nombre e iniciar/cerrar dos veces\n");
  const Motor *mo = &motor_secuencial;
  revisar("reunir == NULL", mo->reunir == NULL);
  revisar("nombre == \"secuencial\"",
          mo->nombre != NULL && strcmp(mo->nombre, "secuencial") == 0);

  /*
   * Dos ciclos iniciar → cerrar. En cada uno se ordenan 500 partículas y
   * luego 2000, sin cerrar entre medio, para que los buffers crezcan dentro
   * del ciclo. Las fugas las detecta ASan (en macOS, leaks --atExit). Un
   * cerrar que no libera no es fuga para ellos: el static sigue apuntando
   * a los buffers.
   */
  Parametros par = parametros(0.5);
  int bien = 1;
  for (int ciclo = 0; ciclo < 2; ciclo++) {
    mo->iniciar(&par);
    for (int t = 0; t < 2; t++) {
      Particulas g = generar_uniforme(t == 0 ? 500 : N, 42);
      Particulas ps = desordenar(&g, 17);
      particulas_destruir(&g);
      mo->ordenar(&ps);
      mo->ordenar(&ps);
      bien &= claves_no_decrecientes(&ps) && es_permutacion(ps.perm, ps.n);
      particulas_destruir(&ps);
    }
    mo->cerrar();
  }
  revisar("iniciar → cerrar → iniciar → cerrar, creciendo, ordena bien", bien);
}

int main(void) {
  test_m1();
  test_m2();
  test_m3();
  test_m4();
  test_m5();
  if (fallas > 0) {
    printf("test_versiones: %d fallas\n", fallas);
    return 1;
  }
  printf("test_versiones: todo bien\n");
  return 0;
}
