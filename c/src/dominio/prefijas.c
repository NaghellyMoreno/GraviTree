/*
 * prefijas.c: sumas prefijas de masa y momentos, en orden Morton.
 *
 * Capa 1 (dominio): sin E/S ni paralelismo. Ver docs/ALGORITMO.md,
 * `prefijas`.
 *
 * Truco de la exclusiva: los términos de la partícula k se escriben en
 * P[k+1], y scan_bloque inclusivo sobre P+1 deja P[k+1] = suma de 0..k, es
 * decir, P exclusiva con P[0] = 0. Así se reutiliza el scan sin reescribirlo.
 *
 * Uso en paralelo (igual que scan): prefijas_preparar; por bloque,
 * prefijas_terminos y prefijas_scan_bloque; en secuencia, la suma exclusiva
 * de los totales; por bloque, prefijas_desplazar.
 */
#include "gravitree/dominio.h"

#include <stdlib.h>
#include <string.h>

/* realloc que no vuelve sin memoria: no hay cómo seguir sin ella. */
static double *crecer(double *viejo, int n) {
  double *nuevo = realloc(viejo, (size_t)n * sizeof(double));
  if (nuevo == NULL)
    abort();
  return nuevo;
}

void prefijas_crear(Prefijas *pre, int n_max) {
  memset(pre, 0, sizeof *pre);
  pre->capacidad = n_max;
  pre->m = crecer(NULL, n_max + 1);
  pre->mx = crecer(NULL, n_max + 1);
  pre->my = crecer(NULL, n_max + 1);
  pre->mz = crecer(NULL, n_max + 1);
}

void prefijas_destruir(Prefijas *pre) {
  free(pre->m);
  free(pre->mx);
  free(pre->my);
  free(pre->mz);
  memset(pre, 0, sizeof *pre);
}

void prefijas_preparar(Prefijas *pre, const Particulas *ps) {
  if (ps->n > pre->capacidad) {
    /* al doble: si N crece poco a poco (MPI), no se reserva en cada paso */
    int cap = 2 * pre->capacidad > ps->n ? 2 * pre->capacidad : ps->n;
    pre->m = crecer(pre->m, cap + 1);
    pre->mx = crecer(pre->mx, cap + 1);
    pre->my = crecer(pre->my, cap + 1);
    pre->mz = crecer(pre->mz, cap + 1);
    pre->capacidad = cap;
  }
  pre->cx = ps->caja.min_x + ps->caja.lado / 2;
  pre->cy = ps->caja.min_y + ps->caja.lado / 2;
  pre->cz = ps->caja.min_z + ps->caja.lado / 2;
  pre->m[0] = pre->mx[0] = pre->my[0] = pre->mz[0] = 0.0;
}

void prefijas_terminos(Prefijas *pre, const Particulas *ps, int desde,
                       int hasta) {
  for (int k = desde; k < hasta; k++) {
    double m = ps->m[k];
    pre->m[k + 1] = m;
    /* relativo al centro: |x − cx| <= lado/2, términos pequeños */
    pre->mx[k + 1] = m * (ps->x[k] - pre->cx);
    pre->my[k + 1] = m * (ps->y[k] - pre->cy);
    pre->mz[k + 1] = m * (ps->z[k] - pre->cz);
  }
}

void prefijas_scan_bloque(Prefijas *pre, int desde, int hasta,
                          double total[4]) {
  /* P+1: el scan inclusivo de los términos es la prefija exclusiva */
  total[0] = scan_bloque(pre->m + 1, pre->m + 1, desde, hasta);
  total[1] = scan_bloque(pre->mx + 1, pre->mx + 1, desde, hasta);
  total[2] = scan_bloque(pre->my + 1, pre->my + 1, desde, hasta);
  total[3] = scan_bloque(pre->mz + 1, pre->mz + 1, desde, hasta);
}

void prefijas_desplazar(Prefijas *pre, int desde, int hasta,
                        const double base[4]) {
  scan_desplazar(pre->m + 1, desde, hasta, base[0]);
  scan_desplazar(pre->mx + 1, desde, hasta, base[1]);
  scan_desplazar(pre->my + 1, desde, hasta, base[2]);
  scan_desplazar(pre->mz + 1, desde, hasta, base[3]);
}

void prefijas_calcular(Prefijas *pre, const Particulas *ps) {
  double total[4];
  prefijas_preparar(pre, ps);
  prefijas_terminos(pre, ps, 0, ps->n);
  prefijas_scan_bloque(pre, 0, ps->n, total); /* un solo bloque: base 0 */
}

void prefijas_rango(const Prefijas *pre, int i0, int i1, double *masa,
                    double cm[3]) {
  double m = pre->m[i1] - pre->m[i0];
  *masa = m;
  /* se vuelve a sumar el centro que se restó en los términos */
  cm[0] = pre->cx + (pre->mx[i1] - pre->mx[i0]) / m;
  cm[1] = pre->cy + (pre->my[i1] - pre->my[i0]) / m;
  cm[2] = pre->cz + (pre->mz[i1] - pre->mz[i0]) / m;
}
