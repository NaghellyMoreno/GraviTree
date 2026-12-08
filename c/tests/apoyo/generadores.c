/*
 * generadores.c: partículas de prueba con semilla fija (ver generadores.h).
 */
#include "generadores.h"

#include <math.h>
#include <stdlib.h>

uint64_t splitmix64(uint64_t *estado) {
  uint64_t z = (*estado += 0x9E3779B97F4A7C15ULL);
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

double uniforme01(uint64_t *estado) {
  return (double)(splitmix64(estado) >> 11) * 0x1.0p-53;
}

Particulas particulas_crear(int n) {
  Particulas ps = {0};
  ps.n = n;
  ps.x = malloc(n * sizeof(double));
  ps.y = malloc(n * sizeof(double));
  ps.z = malloc(n * sizeof(double));
  ps.vx = calloc(n, sizeof(double));
  ps.vy = calloc(n, sizeof(double));
  ps.vz = calloc(n, sizeof(double));
  ps.ax = calloc(n, sizeof(double));
  ps.ay = calloc(n, sizeof(double));
  ps.az = calloc(n, sizeof(double));
  ps.m = malloc(n * sizeof(double));
  ps.claves = malloc(n * sizeof(uint64_t));
  ps.perm = malloc(n * sizeof(int));
  return ps;
}

void particulas_liberar(Particulas *ps) {
  free(ps->x);
  free(ps->y);
  free(ps->z);
  free(ps->vx);
  free(ps->vy);
  free(ps->vz);
  free(ps->ax);
  free(ps->ay);
  free(ps->az);
  free(ps->m);
  free(ps->claves);
  free(ps->perm);
}

/* Reemplaza *arreglo por su versión permutada. */
static void permutar_en(double **arreglo, const int *perm, int n) {
  double *nuevo = malloc(n * sizeof(double));
  permutar(*arreglo, perm, 0, n, nuevo);
  free(*arreglo);
  *arreglo = nuevo;
}

void ordenar_particulas(Particulas *ps) {
  int n = ps->n;
  ps->caja = caja_raiz(ps);
  uint64_t *claves = malloc(n * sizeof(uint64_t));
  claves_morton(ps, ps->caja, 0, n, claves);
  ordenar_por_clave(claves, n, ps->perm);
  for (int k = 0; k < n; k++) {
    ps->claves[k] = claves[ps->perm[k]];
  }
  free(claves);
  permutar_en(&ps->x, ps->perm, n);
  permutar_en(&ps->y, ps->perm, n);
  permutar_en(&ps->z, ps->perm, n);
  permutar_en(&ps->m, ps->perm, n);
}

Particulas generar_uniforme(int n, uint64_t semilla) {
  Particulas ps = particulas_crear(n);
  for (int i = 0; i < n; i++) {
    ps.x[i] = uniforme01(&semilla);
    ps.y[i] = uniforme01(&semilla);
    ps.z[i] = uniforme01(&semilla);
    ps.m[i] = 1.0 / n;
  }
  ordenar_particulas(&ps);
  return ps;
}

/* Por inversión de la masa acumulada; se descarta u > 0,99. */
Particulas generar_plummer(int n, uint64_t semilla, double a, double c) {
  const double PI = 3.14159265358979323846;
  Particulas ps = particulas_crear(n);
  for (int i = 0; i < n; i++) {
    double u;
    do {
      u = uniforme01(&semilla);
    } while (u > 0.99 || u == 0.0);
    double r = a / sqrt(pow(u, -2.0 / 3.0) - 1.0);
    double cos_t = 2.0 * uniforme01(&semilla) - 1.0;
    double sin_t = sqrt(1.0 - cos_t * cos_t);
    double phi = 2.0 * PI * uniforme01(&semilla);
    ps.x[i] = c + r * sin_t * cos(phi);
    ps.y[i] = c + r * sin_t * sin(phi);
    ps.z[i] = c + r * cos_t;
    ps.m[i] = 1.0 / n;
  }
  ordenar_particulas(&ps);
  return ps;
}

Particulas generar_repetidas(int n_unicas, int n_grupos, int tam,
                             uint64_t semilla) {
  int n = n_unicas + n_grupos * tam;
  Particulas ps = particulas_crear(n);
  int i = 0;
  for (int u = 0; u < n_unicas + n_grupos; u++) {
    double x = uniforme01(&semilla);
    double y = uniforme01(&semilla);
    double z = uniforme01(&semilla);
    int copias = u < n_unicas ? 1 : tam;
    for (int c = 0; c < copias; c++, i++) {
      ps.x[i] = x;
      ps.y[i] = y;
      ps.z[i] = z;
      ps.m[i] = 1.0 / n;
    }
  }
  ordenar_particulas(&ps);
  return ps;
}

Particulas desde_puntos(int n, const double (*p)[3], const double *m) {
  Particulas ps = particulas_crear(n);
  for (int i = 0; i < n; i++) {
    ps.x[i] = p[i][0];
    ps.y[i] = p[i][1];
    ps.z[i] = p[i][2];
    ps.m[i] = m != NULL ? m[i] : 1.0;
  }
  ordenar_particulas(&ps);
  return ps;
}
