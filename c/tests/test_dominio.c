/*
 * test_dominio.c: pruebas del dominio (caja, morton, scan y orden).
 *
 * Se corre desde la raíz del repositorio (make test), porque lee el
 * archivo golden tests/golden/ic_2000.txt.
 */
#include "gravitree/arbol.h"
#include "gravitree/dominio.h"

#include <stdint.h>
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

/* ---- utilidades de la prueba ---- */

/* splitmix64: generador pseudoaleatorio determinista para las pruebas. */
static uint64_t splitmix64(uint64_t *estado) {
  uint64_t z = (*estado += 0x9E3779B97F4A7C15ULL);
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

/* Particulas con solo x, y, z y m reservados; el resto en NULL. */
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

/* Lee x y z y m del golden (ignora velocidades). Devuelve n, o 0 si falla. */
static int leer_golden(Particulas *ps) {
  FILE *f = fopen(RUTA_GOLDEN, "r");
  if (f == NULL) {
    return 0;
  }
  *ps = particulas_crear(2000);
  char linea[512];
  int n = 0;
  while (fgets(linea, sizeof linea, f) != NULL && n < 2000) {
    double vx, vy, vz;
    if (linea[0] == '#') {
      continue;
    }
    if (sscanf(linea, "%lf %lf %lf %lf %lf %lf %lf", &ps->x[n], &ps->y[n],
               &ps->z[n], &vx, &vy, &vz, &ps->m[n]) == 7) {
      n++;
    }
  }
  fclose(f);
  ps->n = n;
  if (n == 0) { /* nada leído: no deja memoria para liberar */
    particulas_liberar(ps);
  }
  return n;
}

/* ---- caja ---- */

static void test_caja_golden(void) {
  Particulas ps;
  int n = leer_golden(&ps);
  revisar("caja: se leyeron las 2000 partículas del golden", n == 2000);
  if (n == 0) {
    return;
  }
  Caja c = caja_raiz(&ps);
  int adentro = 1;
  double ext = 0.0; /* mayor extensión de los datos */
  double max_x = ps.x[0], max_y = ps.y[0], max_z = ps.z[0];
  for (int i = 0; i < n; i++) {
    adentro &= ps.x[i] >= c.min_x && ps.x[i] <= c.min_x + c.lado;
    adentro &= ps.y[i] >= c.min_y && ps.y[i] <= c.min_y + c.lado;
    adentro &= ps.z[i] >= c.min_z && ps.z[i] <= c.min_z + c.lado;
    max_x = ps.x[i] > max_x ? ps.x[i] : max_x;
    max_y = ps.y[i] > max_y ? ps.y[i] : max_y;
    max_z = ps.z[i] > max_z ? ps.z[i] : max_z;
  }
  ext = max_x - c.min_x;
  ext = max_y - c.min_y > ext ? max_y - c.min_y : ext;
  ext = max_z - c.min_z > ext ? max_z - c.min_z : ext;
  revisar("caja: contiene todas las partículas del golden", adentro);
  revisar("caja: es mínima (lado = mayor extensión, salvo el margen)",
          c.lado >= ext && c.lado <= ext * (1.0 + 1e-9));
  particulas_liberar(&ps);
}

static void test_caja_un_punto(void) {
  Particulas ps = particulas_crear(1);
  ps.x[0] = 2.0;
  ps.y[0] = -3.0;
  ps.z[0] = 0.5;
  Caja c = caja_raiz(&ps);
  revisar("caja: una sola partícula da lado 1 y esquina en el punto",
          c.lado == 1.0 && c.min_x == 2.0 && c.min_y == -3.0 && c.min_z == 0.5);
  particulas_liberar(&ps);
}

/* ---- morton ---- */

static void test_expandir_bits(void) {
  revisar("expandir_bits(1) = 1", expandir_bits(1) == 1);
  revisar("expandir_bits(2) = 8", expandir_bits(2) == 8);
  revisar("expandir_bits(3) = 9", expandir_bits(3) == 9);
  revisar("expandir_bits(2^21 - 1) = 0x1249249249249249",
          expandir_bits(0x1FFFFF) == 0x1249249249249249ULL);
  revisar("expandir_bits ignora los bits por encima del 21",
          expandir_bits(1u << 21) == 0);
}

/* Cubo [0, 1]^3 */
static const Caja CUBO_UNIDAD = {0.0, 0.0, 0.0, 1.0};

static void test_morton_curva_z(void) {
  /* Centros de los 8 octantes en el orden de la curva Z: x cambia más
   * rápido, luego y, luego z. */
  Particulas ps = particulas_crear(8);
  for (int k = 0; k < 8; k++) {
    ps.x[k] = (k & 1) ? 0.75 : 0.25;
    ps.y[k] = (k & 2) ? 0.75 : 0.25;
    ps.z[k] = (k & 4) ? 0.75 : 0.25;
  }
  uint64_t claves[8];
  claves_morton(&ps, CUBO_UNIDAD, 0, 8, claves);
  int crecientes = 1;
  for (int k = 1; k < 8; k++) {
    crecientes &= claves[k] > claves[k - 1];
  }
  revisar("morton: claves crecientes en la curva Z (8 octantes)", crecientes);
  /* Los 3 bits más altos (60..62) son el octante. */
  int octante_ok = 1;
  for (int k = 0; k < 8; k++) {
    octante_ok &= (int)(claves[k] >> 60) == k;
  }
  revisar("morton: los 3 bits altos dicen el octante", octante_ok);
  particulas_liberar(&ps);
}

static void test_morton_jerarquia_y_borde(void) {
  /* a: esquina más alta del octante 0; b: esquina más baja del octante 1. */
  Particulas ps = particulas_crear(3);
  ps.x[0] = 0.4999;
  ps.y[0] = 0.4999;
  ps.z[0] = 0.4999;
  ps.x[1] = 0.5;
  ps.y[1] = 0.0;
  ps.z[1] = 0.0;
  ps.x[2] = 1.0; /* el borde superior de la caja */
  ps.y[2] = 1.0;
  ps.z[2] = 1.0;
  uint64_t claves[3];
  claves_morton(&ps, CUBO_UNIDAD, 0, 3, claves);
  revisar("morton: todo el octante 0 va antes que el octante 1",
          claves[0] < claves[1]);
  revisar("morton: el borde superior da la clave máxima de 63 bits",
          claves[2] == (1ULL << 63) - 1);
  particulas_liberar(&ps);
}

static void test_morton_por_rangos(void) {
  Particulas ps;
  if (leer_golden(&ps) == 0) {
    revisar("morton: golden disponible", 0);
    return;
  }
  Caja c = caja_raiz(&ps);
  uint64_t *todo = malloc(ps.n * sizeof(uint64_t));
  uint64_t *trozos = malloc(ps.n * sizeof(uint64_t));
  claves_morton(&ps, c, 0, ps.n, todo);
  int p = 3;
  for (int t = 0; t < p; t++) {
    claves_morton(&ps, c, t * ps.n / p, (t + 1) * ps.n / p, trozos);
  }
  int iguales = memcmp(todo, trozos, ps.n * sizeof(uint64_t)) == 0;
  int en_63_bits = 1;
  for (int i = 0; i < ps.n; i++) {
    en_63_bits &= todo[i] < (1ULL << 63);
  }
  revisar("morton: por 3 rangos igual que de una vez (golden)", iguales);
  revisar("morton: todas las claves del golden caben en 63 bits", en_63_bits);
  free(todo);
  free(trozos);
  particulas_liberar(&ps);
}

/* ---- scan ---- */

/* Scan por p bloques como lo hará una versión paralela, en secuencia. */
static void scan_por_bloques(const double *entrada, double *salida, int n,
                             int p) {
  double totales[16];
  for (int b = 0; b < p; b++) {
    totales[b] = scan_bloque(entrada, salida, b * n / p, (b + 1) * n / p);
  }
  double base = 0.0; /* suma prefija exclusiva de los totales */
  for (int b = 0; b < p; b++) {
    scan_desplazar(salida, b * n / p, (b + 1) * n / p, base);
    base += totales[b];
  }
}

static void test_scan(void) {
  enum { N = 1000 };
  double entrada[N], secuencial[N], bloques[N];
  /* Enteros: las sumas son exactas en double, así que se puede comparar
   * bit a bit aunque cambie el orden de las sumas. */
  for (int k = 0; k < N; k++) {
    entrada[k] = (double)(k % 7 + 1);
  }
  double total = scan_bloque(entrada, secuencial, 0, N);
  int esperado_ok = 1;
  double acum = 0.0;
  for (int k = 0; k < N; k++) {
    acum += entrada[k];
    esperado_ok &= secuencial[k] == acum;
  }
  revisar("scan: scan_bloque(0, N) es la suma prefija inclusiva",
          esperado_ok && total == acum);

  int iguales = 1;
  for (int p = 1; p <= 16; p++) { /* incluye bloques de tamaños distintos */
    scan_por_bloques(entrada, bloques, N, p);
    iguales &= memcmp(bloques, secuencial, sizeof secuencial) == 0;
  }
  revisar("scan: por bloques (p = 1..16) igual al secuencial", iguales);

  revisar("scan: bloque vacío devuelve 0",
          scan_bloque(entrada, bloques, 5, 5) == 0.0);

  double en_sitio[N];
  memcpy(en_sitio, entrada, sizeof entrada);
  scan_bloque(en_sitio, en_sitio, 0, N);
  revisar("scan: funciona con entrada y salida en el mismo arreglo",
          memcmp(en_sitio, secuencial, sizeof secuencial) == 0);
}

/* ---- orden ---- */

static void test_ordenar_por_clave(void) {
  uint64_t claves[] = {5, 3, 5, 1};
  int perm[4];
  ordenar_por_clave(claves, 4, perm);
  revisar("ordenar_por_clave: {5,3,5,1} da perm {3,1,0,2} (estable)",
          perm[0] == 3 && perm[1] == 1 && perm[2] == 0 && perm[3] == 2);
}

static void test_permutar(void) {
  double origen[] = {10, 20, 30};
  int perm[] = {2, 0, 1};
  double destino[3];
  permutar(origen, perm, 0, 3, destino);
  revisar("permutar: destino[k] = origen[perm[k]]",
          destino[0] == 30 && destino[1] == 10 && destino[2] == 20);
}

/*
 * Radix sort completo por p trozos, como lo hará una versión paralela, en
 * secuencia: por cada pasada, histograma por trozo, scan en orden
 * (dígito, trozo) y dispersión por trozo. Deja el resultado en claves/perm.
 */
static void radix_por_trozos(uint64_t *claves, int *perm, int n, int p) {
  uint64_t *claves_aux = malloc(n * sizeof(uint64_t));
  int *perm_aux = malloc(n * sizeof(int));
  int (*hist)[RADIX_DIGITOS] = malloc(p * sizeof *hist);
  int (*inicio)[RADIX_DIGITOS] = malloc(p * sizeof *inicio);
  uint64_t *c_ori = claves, *c_des = claves_aux;
  int *p_ori = perm, *p_des = perm_aux;

  for (int pasada = 0; pasada < RADIX_PASADAS; pasada++) {
    int desp = pasada * RADIX_BITS;
    for (int t = 0; t < p; t++) {
      radix_histograma(c_ori, desp, t * n / p, (t + 1) * n / p, hist[t]);
    }
    int pos = 0;
    for (int d = 0; d < RADIX_DIGITOS; d++) {
      for (int t = 0; t < p; t++) {
        inicio[t][d] = pos;
        pos += hist[t][d];
      }
    }
    for (int t = 0; t < p; t++) {
      radix_dispersar(c_ori, p_ori, desp, t * n / p, (t + 1) * n / p, inicio[t],
                      c_des, p_des);
    }
    uint64_t *tc = c_ori; /* el destino pasa a ser el origen */
    c_ori = c_des;
    c_des = tc;
    int *tp = p_ori;
    p_ori = p_des;
    p_des = tp;
  }
  /* 8 pasadas (número par): el resultado ya está en claves y perm. */
  free(claves_aux);
  free(perm_aux);
  free(hist);
  free(inicio);
}

static void test_radix_igual_a_qsort(void) {
  enum { N = 10000 };
  static uint64_t claves[N], copia[N];
  static int perm_qsort[N], perm_radix[N];
  uint64_t estado = 42; /* semilla fija */
  for (int i = 0; i < N; i++) {
    claves[i] = splitmix64(&estado) >> 1; /* 63 bits, como Morton */
  }
  for (int i = 0; i < N; i += 10) { /* claves repetidas: prueba estabilidad */
    claves[i] = claves[i / 2];
  }
  ordenar_por_clave(claves, N, perm_qsort);

  int iguales = 1, ordenadas = 1;
  int ps_a_probar[] = {1, 3, 8};
  for (int j = 0; j < 3; j++) {
    memcpy(copia, claves, sizeof claves);
    for (int i = 0; i < N; i++) {
      perm_radix[i] = i;
    }
    radix_por_trozos(copia, perm_radix, N, ps_a_probar[j]);
    iguales &= memcmp(perm_radix, perm_qsort, sizeof perm_qsort) == 0;
    for (int i = 1; i < N; i++) {
      ordenadas &= copia[i - 1] <= copia[i];
    }
    for (int i = 0; i < N; i++) {
      ordenadas &= copia[i] == claves[perm_radix[i]];
    }
  }
  revisar("radix: perm igual a qsort en 10 000 claves (p = 1, 3, 8)", iguales);
  revisar("radix: claves ordenadas y coherentes con perm", ordenadas);
}

static void test_radix_histograma(void) {
  uint64_t claves[] = {0x0102, 0x0201, 0x0302, 0x0402};
  int hist[RADIX_DIGITOS];
  memset(hist, 7, sizeof hist); /* basura: la función debe ponerlo en 0 */
  radix_histograma(claves, 0, 0, 4, hist);
  revisar("radix_histograma: dígito bajo (2 tres veces, 1 una vez)",
          hist[2] == 3 && hist[1] == 1 && hist[0] == 0);
  radix_histograma(claves, 8, 1, 3, hist);
  revisar("radix_histograma: segundo dígito en el rango [1, 3)",
          hist[2] == 1 && hist[3] == 1 && hist[1] == 0 && hist[4] == 0);
}

int main(void) {
  printf("test_dominio\n");
  test_caja_golden();
  test_caja_un_punto();
  test_expandir_bits();
  test_morton_curva_z();
  test_morton_jerarquia_y_borde();
  test_morton_por_rangos();
  test_scan();
  test_ordenar_por_clave();
  test_permutar();
  test_radix_histograma();
  test_radix_igual_a_qsort();
  if (fallas > 0) {
    printf("test_dominio: %d fallas\n", fallas);
    return 1;
  }
  printf("test_dominio: todo bien\n");
  return 0;
}
