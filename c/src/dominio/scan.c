/*
 * scan.c: sumas prefijas por bloques.
 *
 * Capa 1 (dominio): sin E/S ni paralelismo. Ver docs/ALGORITMO.md, `scan`.
 *
 * Uso en paralelo: (1) scan_bloque de cada bloque; (2) en secuencia, la
 * suma prefija exclusiva de los totales da la base de cada bloque;
 * (3) scan_desplazar de cada bloque con su base.
 */
#include "gravitree/dominio.h"

double scan_bloque(const double *entrada, double *salida, int desde,
                   int hasta) {
  double acum = 0.0;
  for (int k = desde; k < hasta; k++) {
    /* Se lee entrada[k] antes de escribir salida[k]: sirve en el mismo
     * arreglo. */
    acum += entrada[k];
    salida[k] = acum;
  }
  return acum;
}

void scan_desplazar(double *salida, int desde, int hasta, double base) {
  for (int k = desde; k < hasta; k++) {
    salida[k] += base;
  }
}
