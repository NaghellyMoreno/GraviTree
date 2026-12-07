/*
 * estadistica.h: error de aceleraciones y cuantiles, para las pruebas.
 *
 * Apoyo común de las pruebas (no es dominio ni se mide).
 */
#ifndef GRAVITREE_PRUEBAS_ESTADISTICA_H
#define GRAVITREE_PRUEBAS_ESTADISTICA_H

#include "gravitree/dominio.h"

/* Copia de las aceleraciones de ps: 3n doubles, x luego y luego z. Se
 * libera con free. */
double *copiar_acc(const Particulas *ps);

/* error[i] = |a − ref| / |ref|, con a en ps y ref de copiar_acc. */
void errores(const Particulas *ps, const double *ref, double *error);

/* Cuantil q de v (lo ordena): el elemento en la posición ⌊q·(n−1)⌋. Un NaN
 * se ordena como el mayor, para que no se esconda. */
double cuantil(double *v, int n, double q);

/* Máximo de v; un NaN cuenta como infinito. */
double maximo(const double *v, int n);

#endif /* GRAVITREE_PRUEBAS_ESTADISTICA_H */
