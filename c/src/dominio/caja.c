/*
 * caja.c: cubo raíz del octree.
 *
 * Capa 1 (dominio): sin E/S ni paralelismo. Ver docs/ALGORITMO.md, `caja`.
 */
#include "gravitree/dominio.h"

/* Margen relativo del lado: el máximo de los datos queda dentro del cubo
 * aunque min + lado se redondee un poco hacia abajo. */
#define MARGEN_CAJA 1e-12

Caja caja_raiz(const Particulas *ps) {
  double min_x = ps->x[0], max_x = ps->x[0];
  double min_y = ps->y[0], max_y = ps->y[0];
  double min_z = ps->z[0], max_z = ps->z[0];

  for (int i = 1; i < ps->n; i++) {
    if (ps->x[i] < min_x)
      min_x = ps->x[i];
    if (ps->x[i] > max_x)
      max_x = ps->x[i];
    if (ps->y[i] < min_y)
      min_y = ps->y[i];
    if (ps->y[i] > max_y)
      max_y = ps->y[i];
    if (ps->z[i] < min_z)
      min_z = ps->z[i];
    if (ps->z[i] > max_z)
      max_z = ps->z[i];
  }

  /* Un cubo: el lado es la mayor de las tres extensiones. */
  double lado = max_x - min_x;
  if (max_y - min_y > lado)
    lado = max_y - min_y;
  if (max_z - min_z > lado)
    lado = max_z - min_z;

  if (lado == 0.0) {
    lado = 1.0; /* todas en el mismo punto: cualquier cubo sirve */
  } else {
    lado *= 1.0 + MARGEN_CAJA;
  }

  Caja c = {min_x, min_y, min_z, lado};
  return c;
}
