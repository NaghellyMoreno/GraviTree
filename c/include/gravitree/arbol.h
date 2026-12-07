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
 *
 * Orden de los nodos: por niveles (BFS). Los hijos de un nodo son contiguos
 * y van en orden de octante, que es el orden Morton. Si n es el último hijo,
 * siguiente[n] = siguiente[padre]. Invariante: si siguiente[n] != -1,
 * inicio[siguiente[n]] == inicio[n] + cuenta[n]; si no, inicio + cuenta == N.
 */
#ifndef GRAVITREE_ARBOL_H
#define GRAVITREE_ARBOL_H

#include "gravitree/dominio.h"

#define ARBOL_NIVEL_MAX 21 /* 21 bits por eje en la clave Morton */

/* Con cuenta <= ARBOL_DIRECTO, masa y cm se suman directo, no con prefijas. */
#define ARBOL_DIRECTO 8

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

  /*
   * Estado de trabajo de la construcción. No son datos de los nodos: se
   * guardan aquí para reservarlos una sola vez y reutilizarlos en cada paso.
   */
  Prefijas pre;   /* sumas prefijas de masa y momentos */
  int n_max;      /* partículas para las que hay espacio en los arreglos de la
                     frontera */
  int nivel;      /* nivel de los nodos de la frontera */
  int frontera;   /* primer nodo de la frontera (el nivel que se expande) */
  int n_frontera; /* nodos en la frontera; son [frontera, frontera+n_frontera)
                   */
  int hijos;      /* primer nodo del nivel siguiente (lo fija reservar) */
  int n_hijos_nivel; /* nodos del nivel siguiente (lo fija reservar) */
  int *cortes;  /* 9 por nodo de la frontera: inicio de cada octante y fin */
  int *n_hijos; /* por nodo de la frontera: cuántos hijos (contar) */
  int *desplazamiento; /* por nodo de la frontera: primer hijo menos hijos
                          (reservar; suma exclusiva de n_hijos) */
};

/* ---- arbol.c ---- */

/*
 * Árbol con espacio para n_max partículas (n_max >= 1). Crece solo si
 * después llegan más partículas o más nodos. Sin memoria, aborta.
 */
Arbol *arbol_crear(int n_max);
void arbol_destruir(Arbol *a);

/*
 * Construye el árbol de ps. Precondición: ps->n >= 1 y ps ya está ordenado
 * por ps->claves (no decrecientes), calculadas con ps->caja. Encadena las
 * fases de abajo en secuencia; las versiones paralelas las llaman con
 * subrangos de la frontera.
 */
void arbol_construir(Arbol *a, const Particulas *ps);

/* Fases de la construcción, en este orden: */

/* 1. Secuencial: revisa la precondición, asegura memoria y prepara prefijas. */
void arbol_preparar(Arbol *a, const Particulas *ps);
/* 2. prefijas_terminos, prefijas_scan_bloque y prefijas_desplazar de dominio.h
 *    sobre &a->pre. */
/* 3. Secuencial: escribe la raíz; la frontera pasa a ser el nivel 0. */
void arbol_escribir_raiz(Arbol *a, const Particulas *ps);
/* 4. Por nivel, mientras n_frontera > 0. j0 y j1 son posiciones en la
 *    frontera, de 0 a a->n_frontera: el nodo es a->frontera + j. */
void arbol_contar_hijos(Arbol *a, const Particulas *ps, int j0, int j1);
/*    Secuencial: suma prefija de n_hijos y espacio para el nivel siguiente.
 *    Puede hacer realloc de los arreglos de los nodos: las versiones
 *    paralelas no deben guardar punteros a ellos de un nivel a otro.
 *    Devuelve cuántos nodos tiene el nivel siguiente (0 = terminar). */
int arbol_reservar_nivel(Arbol *a);
void arbol_escribir_hijos(Arbol *a, const Particulas *ps, int j0, int j1);
/*    Secuencial: el nivel siguiente pasa a ser la frontera. */
void arbol_avanzar_nivel(Arbol *a);

#endif /* GRAVITREE_ARBOL_H */
