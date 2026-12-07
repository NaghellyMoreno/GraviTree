/*
 * orden.c: ordenamiento por clave Morton.
 *
 * Capa 1 (dominio): sin E/S ni paralelismo. Ver docs/ALGORITMO.md, `orden`.
 *
 *  - ordenar_por_clave: qsort, solo para la versión secuencial.
 *  - radix_histograma y radix_dispersar: una pasada de radix sort (8 bits)
 *    sobre un trozo [desde, hasta). Las versiones paralelas reparten trozos
 *    y hacen, entre las dos, el scan de los histogramas en orden
 *    (dígito, trozo).
 */
#include "gravitree/dominio.h"

#include <stdlib.h>

/* Clave con su índice original: así qsort no necesita variables globales. */
typedef struct {
  uint64_t clave;
  int indice;
} ParClave;

/* Compara por clave y, si son iguales, por índice: el orden es estable. */
static int comparar_pares(const void *a, const void *b) {
  const ParClave *pa = a, *pb = b;
  if (pa->clave != pb->clave)
    return pa->clave < pb->clave ? -1 : 1;
  return pa->indice - pb->indice;
}

void ordenar_por_clave(const uint64_t *claves, int n, int *perm) {
  ParClave *pares = malloc((size_t)n * sizeof(ParClave));
  if (pares == NULL)
    abort(); /* sin memoria: no hay cómo seguir */
  for (int i = 0; i < n; i++) {
    pares[i].clave = claves[i];
    pares[i].indice = i;
  }
  qsort(pares, (size_t)n, sizeof(ParClave), comparar_pares);
  for (int k = 0; k < n; k++) {
    perm[k] = pares[k].indice;
  }
  free(pares);
}

/* Dígito de 8 bits de la clave que empieza en el bit desplazamiento. */
static int digito(uint64_t clave, int desplazamiento) {
  return (int)((clave >> desplazamiento) & (RADIX_DIGITOS - 1));
}

void radix_histograma(const uint64_t *claves, int desplazamiento, int desde,
                      int hasta, int hist[RADIX_DIGITOS]) {
  for (int d = 0; d < RADIX_DIGITOS; d++) {
    hist[d] = 0;
  }
  for (int k = desde; k < hasta; k++) {
    hist[digito(claves[k], desplazamiento)]++;
  }
}

void radix_dispersar(const uint64_t *claves, const int *perm,
                     int desplazamiento, int desde, int hasta,
                     int inicio_dig[RADIX_DIGITOS], uint64_t *claves_dest,
                     int *perm_dest) {
  for (int k = desde; k < hasta; k++) {
    int d = digito(claves[k], desplazamiento);
    int destino = inicio_dig[d]; /* primera posición libre para el dígito d */
    claves_dest[destino] = claves[k];
    perm_dest[destino] = perm[k];
    inicio_dig[d]++; /* la siguiente clave con dígito d va justo después */
  }
}

void permutar(const double *origen, const int *perm, int desde, int hasta,
              double *destino) {
  for (int k = desde; k < hasta; k++) {
    destino[k] = origen[perm[k]];
  }
}
