/*
 * estadistica.c: error de aceleraciones y cuantiles (ver estadistica.h).
 */
#include "estadistica.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

double *copiar_acc(const Particulas *ps) {
  int n = ps->n;
  double *c = malloc(3 * (size_t)n * sizeof(double));
  memcpy(c, ps->ax, n * sizeof(double));
  memcpy(c + n, ps->ay, n * sizeof(double));
  memcpy(c + 2 * n, ps->az, n * sizeof(double));
  return c;
}

void errores(const Particulas *ps, const double *ref, double *error) {
  int n = ps->n;
  for (int i = 0; i < n; i++) {
    double rx = ref[i], ry = ref[n + i], rz = ref[2 * n + i];
    double dx = ps->ax[i] - rx, dy = ps->ay[i] - ry, dz = ps->az[i] - rz;
    error[i] =
        sqrt(dx * dx + dy * dy + dz * dz) / sqrt(rx * rx + ry * ry + rz * rz);
  }
}

static int comparar_double(const void *p, const void *q) {
  double a = *(const double *)p, b = *(const double *)q;
  return (a > b) - (a < b);
}

double cuantil(double *v, int n, double q) {
  for (int i = 0; i < n; i++) {
    if (isnan(v[i]))
      v[i] = INFINITY;
  }
  qsort(v, n, sizeof(double), comparar_double);
  return v[(int)(q * (n - 1))];
}

double maximo(const double *v, int n) {
  double m = 0.0;
  for (int i = 0; i < n; i++) {
    if (!(v[i] <= m)) /* verdadero también con NaN */
      m = isnan(v[i]) ? INFINITY : v[i];
  }
  return m;
}
