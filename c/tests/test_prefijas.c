/*
 * test_prefijas.c: pruebas de las sumas prefijas de masa y momentos.
 *
 * Las partículas se generan aquí con semilla fija (sin io). prefijas no
 * necesita el orden Morton: solo suma en el orden del arreglo.
 */
#include "gravitree/dominio.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

/* Tamaño de bloque con el que la prueba imita una versión paralela. scan
 * acepta bloques de cualquier tamaño; este solo fija los casos borde. */
#define B 64

static int fallas = 0;

static void revisar(const char *nombre, int condicion) {
  if (condicion) {
    printf("  ok    %s\n", nombre);
  } else {
    printf("  FALLA %s\n", nombre);
    fallas++;
  }
}

/* splitmix64: generador pseudoaleatorio determinista para las pruebas. */
static uint64_t splitmix64(uint64_t *estado) {
  uint64_t z = (*estado += 0x9E3779B97F4A7C15ULL);
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

/* Número uniforme en [0, 1) con 53 bits. */
static double uniforme01(uint64_t *estado) {
  return (double)(splitmix64(estado) >> 11) * 0x1.0p-53;
}

static Particulas particulas_crear(int n) {
  Particulas ps = {0};
  ps.n = n;
  ps.x = malloc(n * sizeof(double));
  ps.y = malloc(n * sizeof(double));
  ps.z = malloc(n * sizeof(double));
  ps.m = malloc(n * sizeof(double));
  return ps;
}

static void particulas_liberar(Particulas *ps) {
  free(ps->x);
  free(ps->y);
  free(ps->z);
  free(ps->m);
}

/* Posiciones en [0, 1)^3 y masas en (0,5; 1,5], con su caja raíz. */
static Particulas particulas_azar(int n, uint64_t semilla) {
  Particulas ps = particulas_crear(n);
  for (int i = 0; i < n; i++) {
    ps.x[i] = uniforme01(&semilla);
    ps.y[i] = uniforme01(&semilla);
    ps.z[i] = uniforme01(&semilla);
    ps.m[i] = 1.5 - uniforme01(&semilla);
  }
  ps.caja = caja_raiz(&ps);
  return ps;
}

/* ---- P1: valores a mano ---- */

static void test_p1_n1(void) {
  Particulas ps = particulas_crear(1);
  ps.x[0] = 1.0;
  ps.y[0] = 2.0;
  ps.z[0] = 3.0;
  ps.m[0] = 2.0;
  ps.caja = caja_raiz(&ps); /* un punto: esquina en él y lado 1 */
  Prefijas pre;
  prefijas_crear(&pre, 1);
  prefijas_calcular(&pre, &ps);
  /* centro (1,5; 2,5; 3,5): cada momento es 2 · (−0,5) = −1 */
  revisar("P1: N = 1, P[0] = 0 y P[1] = términos",
          pre.m[0] == 0.0 && pre.mx[0] == 0.0 && pre.my[0] == 0.0 &&
              pre.mz[0] == 0.0 && pre.m[1] == 2.0 && pre.mx[1] == -1.0 &&
              pre.my[1] == -1.0 && pre.mz[1] == -1.0);
  prefijas_destruir(&pre);
  particulas_liberar(&ps);
}

static void test_p1_n5(void) {
  Particulas ps = particulas_crear(5);
  for (int i = 0; i < 5; i++) {
    ps.x[i] = i;
    ps.y[i] = 4 - i;
    ps.z[i] = 2.0;
    ps.m[i] = i + 1;
  }
  /* caja fija, centro (2, 2, 2): los valores son enteros y exactos */
  Caja c = {0.0, 0.0, 0.0, 4.0};
  ps.caja = c;
  Prefijas pre;
  prefijas_crear(&pre, 5);
  prefijas_calcular(&pre, &ps);
  /* términos m·(x−2): −2 −2 0 4 10; m·(y−2): 2 2 0 −4 −10; m·(z−2): 0 */
  const double m[] = {0, 1, 3, 6, 10, 15};
  const double mx[] = {0, -2, -4, -4, 0, 10};
  const double my[] = {0, 2, 4, 4, 0, -10};
  int ok = 1;
  for (int k = 0; k <= 5; k++) {
    ok &= pre.m[k] == m[k] && pre.mx[k] == mx[k] && pre.my[k] == my[k] &&
          pre.mz[k] == 0.0;
  }
  revisar("P1: N = 5, los 6 valores de cada prefija calculados a mano", ok);
  prefijas_destruir(&pre);
  particulas_liberar(&ps);
}

/* ---- P2: por bloques contra un bucle secuencial ---- */

/* Lo que haría una versión paralela, en secuencia: términos y scan por
 * bloques de B, suma exclusiva de los totales y desplazamiento. */
static void prefijas_por_bloques(Prefijas *pre, const Particulas *ps) {
  int n = ps->n;
  int nb = (n + B - 1) / B;
  double (*totales)[4] = malloc(nb * sizeof *totales);
  prefijas_preparar(pre, ps);
  for (int b = 0; b < nb; b++) {
    int hasta = (b + 1) * B < n ? (b + 1) * B : n;
    prefijas_terminos(pre, ps, b * B, hasta);
    prefijas_scan_bloque(pre, b * B, hasta, totales[b]);
  }
  double base[4] = {0, 0, 0, 0};
  for (int b = 0; b < nb; b++) {
    int hasta = (b + 1) * B < n ? (b + 1) * B : n;
    prefijas_desplazar(pre, b * B, hasta, base);
    for (int c = 0; c < 4; c++) {
      base[c] += totales[b][c];
    }
  }
  free(totales);
}

/* Máximo de |P[k] − ref[k]| / Σ|términos|, sobre los 4 arreglos. */
static double error_relativo(const Prefijas *pre, const Particulas *ps) {
  int n = ps->n;
  double *arr[4] = {pre->m, pre->mx, pre->my, pre->mz};
  double peor = 0.0;
  for (int c = 0; c < 4; c++) {
    double acum = 0.0, abs_total = 0.0, err = 0.0;
    if (arr[c][0] != 0.0) {
      return INFINITY;
    }
    for (int k = 0; k < n; k++) {
      double rel = c == 1   ? ps->x[k] - pre->cx
                   : c == 2 ? ps->y[k] - pre->cy
                   : c == 3 ? ps->z[k] - pre->cz
                            : 1.0;
      double t = ps->m[k] * rel;
      acum += t;
      abs_total += fabs(t);
      double d = fabs(arr[c][k + 1] - acum);
      err = d > err ? d : err;
    }
    double r = abs_total > 0.0 ? err / abs_total : err;
    peor = r > peor ? r : peor;
  }
  return peor;
}

static void test_p2(void) {
  const int tamanos[] = {1, B - 1, B, B + 1, 3 * B + 7};
  int ok_bloques = 1, ok_calcular = 1, ok_centro = 1;
  Prefijas pre;
  prefijas_crear(&pre, 1); /* pequeño a propósito: debe crecer */
  for (int t = 0; t < 5; t++) {
    Particulas ps = particulas_azar(tamanos[t], 42 + t);
    prefijas_por_bloques(&pre, &ps);
    if (pre.capacidad < ps.n) { /* no creció: no se puede leer P[n] */
      ok_bloques = ok_calcular = ok_centro = 0;
      particulas_liberar(&ps);
      continue;
    }
    ok_bloques &= error_relativo(&pre, &ps) <= 1e-14;
    ok_centro &= pre.cx == ps.caja.min_x + ps.caja.lado / 2 &&
                 pre.cy == ps.caja.min_y + ps.caja.lado / 2 &&
                 pre.cz == ps.caja.min_z + ps.caja.lado / 2;
    prefijas_calcular(&pre, &ps);
    ok_calcular &= error_relativo(&pre, &ps) <= 1e-14;
    particulas_liberar(&ps);
  }
  revisar("P2: centro = centro de la caja raíz", ok_centro);
  revisar("P2: por bloques = bucle secuencial (N = 1, B−1, B, B+1, 3B+7)",
          ok_bloques);
  revisar("P2: prefijas_calcular = bucle secuencial", ok_calcular);
  prefijas_destruir(&pre);
}

/* ---- P3: consulta por rango contra suma directa ---- */

static void test_p3(void) {
  enum { N = 5000, RANGOS = 1000 };
  Particulas ps = particulas_azar(N, 7);
  double masa_total = 0.0;
  for (int i = 0; i < N; i++) {
    masa_total += ps.m[i];
  }
  Prefijas pre;
  prefijas_crear(&pre, N);
  prefijas_calcular(&pre, &ps);
  uint64_t estado = 123;
  double peor_masa = 0.0, peor_cm = 0.0;
  for (int r = 0; r < RANGOS; r++) {
    int a = (int)(splitmix64(&estado) % N);
    int b = (int)(splitmix64(&estado) % N);
    int i0 = a < b ? a : b;
    int i1 = (a < b ? b : a) + 1; /* al menos una partícula */
    double m = 0.0, sx = 0.0, sy = 0.0, sz = 0.0;
    for (int i = i0; i < i1; i++) {
      m += ps.m[i];
      sx += ps.m[i] * ps.x[i];
      sy += ps.m[i] * ps.y[i];
      sz += ps.m[i] * ps.z[i];
    }
    double masa, cm[3];
    prefijas_rango(&pre, i0, i1, &masa, cm);
    double dm = fabs(masa - m);
    double dc = fmax(fabs(cm[0] - sx / m),
                     fmax(fabs(cm[1] - sy / m), fabs(cm[2] - sz / m)));
    peor_masa = dm > peor_masa ? dm : peor_masa;
    peor_cm = dc > peor_cm ? dc : peor_cm;
  }
  printf("        P3: máx |Δmasa|/Σm = %.2e, máx |Δcm|/lado_raiz = %.2e\n",
         peor_masa / masa_total, peor_cm / ps.caja.lado);
  revisar("P3: masa de 1000 rangos = suma directa (1e-12·Σm)",
          peor_masa <= 1e-12 * masa_total);
  revisar("P3: cm de 1000 rangos = suma directa (1e-10·lado_raiz)",
          peor_cm <= 1e-10 * ps.caja.lado);
  prefijas_destruir(&pre);
  particulas_liberar(&ps);
}

int main(void) {
  printf("test_prefijas\n");
  test_p1_n1();
  test_p1_n5();
  test_p2();
  test_p3();
  if (fallas > 0) {
    printf("test_prefijas: %d fallas\n", fallas);
    return 1;
  }
  printf("test_prefijas: todo bien\n");
  return 0;
}
