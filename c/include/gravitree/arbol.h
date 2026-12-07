/*
 * arbol.h: el octree de GraviTree como arreglos planos.
 *
 * Capa 1 (dominio). Ver docs/ALGORITMO.md, módulos `arbol` y `fuerzas`.
 *
 * Cada nodo es un índice 0..n_nodos-1; el nodo 0 es la raíz. Los nodos se
 * escriben nivel por nivel y los hijos de un nodo quedan contiguos.
 *
 *  - inicio, cuenta: el nodo contiene las partículas [inicio, inicio+cuenta)
 *    del arreglo ORDENADO POR MORTON. El árbol no guarda punteros a las
 *    partículas: quien lo recorre recibe también el const Particulas *ps.
 *  - masa, cm_x/y/z: masa total y centro de masa del nodo.
 *  - lado: lado del cubo del nodo (lado_raiz / 2^nivel).
 *  - primer_hijo: índice del primer hijo, o -1 si el nodo es hoja.
 *  - siguiente: nodo que sigue en el recorrido sin recursión cuando la celda
 *    se acepta (o es una hoja ya sumada): el siguiente nodo que no es
 *    descendiente de este. -1 al terminar el recorrido.
 *
 * Hojas: cuenta == 1, o profundidad ARBOL_NIVEL_MAX, donde una hoja puede
 * tener varias partículas con la misma clave Morton.
 */
#ifndef GRAVITREE_ARBOL_H
#define GRAVITREE_ARBOL_H

#include "gravitree/dominio.h"

#define ARBOL_NIVEL_MAX 21 /* 21 bits por eje en la clave Morton */

struct Arbol {
  int n_nodos;   /* nodos en uso */
  int capacidad; /* nodos reservados en cada arreglo */
  int *inicio;
  int *cuenta;
  double *masa;
  double *cm_x, *cm_y, *cm_z;
  double *lado;
  int *primer_hijo;
  int *siguiente;
};

#endif /* GRAVITREE_ARBOL_H */
