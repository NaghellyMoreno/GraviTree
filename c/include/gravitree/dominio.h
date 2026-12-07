/*
 * dominio.h: tipos del dominio de GraviTree.
 *
 * Capa 1 (dominio): sin E/S ni paralelismo. Este archivo no incluye nada
 * de aplicacion, adaptadores ni versiones.
 *
 * Índices y punteros:
 *  - Las funciones del dominio reciben las partículas como parámetro
 *    (const Particulas *ps). Arbol NO guarda punteros a las partículas.
 *  - i, inicio y cuenta son índices del arreglo ORDENADO POR MORTON, el
 *    orden que deja ordenar(). perm traduce al orden original del archivo:
 *    la partícula en la posición k es la fila perm[k] del archivo.
 *
 * Ver docs/ARQUITECTURA.md («Qué guarda Particulas») y docs/ALGORITMO.md.
 */
#ifndef GRAVITREE_DOMINIO_H
#define GRAVITREE_DOMINIO_H

#include <stdint.h>

/* Cubo raíz del octree: esquina mínima y lado. */
typedef struct {
  double min_x, min_y, min_z;
  double lado;
} Caja;

/*
 * Partículas como estructura de arreglos: un arreglo de n elementos por
 * componente. Todos los arreglos están en orden Morton después de ordenar().
 */
typedef struct {
  int n;                /* número de partículas (en MPI, las locales) */
  double *x, *y, *z;    /* posición */
  double *vx, *vy, *vz; /* velocidad */
  double *ax, *ay, *az; /* aceleración */
  double *m;            /* masa */
  uint64_t *claves;     /* Morton de 63 bits, ordenadas; las escribe ordenar */
  /* perm[k] = índice original de la posición k; la escribe ordenar */
  int *perm;
  /* cubo raíz de este paso; lo escribe ordenar */
  Caja caja;
} Particulas;

/* Se define en arbol.h; aquí solo se declara para poder usar punteros. */
typedef struct Arbol Arbol;

#endif /* GRAVITREE_DOMINIO_H */
