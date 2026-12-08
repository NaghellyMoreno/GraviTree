/*
 * v3_openmp.h: Motor OpenMP de GraviTree (v3).
 *
 * Capa 4 (versiones). Reparte los rangos del dominio entre hilos de OpenMP;
 * no copia el algoritmo. Se compila con $(OMPCC) -fopenmp.
 *
 * Por ahora solo ordenar; las demás funciones del Motor se agregan una por
 * prompt, con su prueba primero.
 */
#ifndef GRAVITREE_V3_OPENMP_H
#define GRAVITREE_V3_OPENMP_H

#include "gravitree/dominio.h"

/*
 * ordenar del Motor: caja raíz, claves Morton y radix sort en paralelo, y
 * deja las 10 columnas de ps en orden Morton. Compone perm con la del paso
 * anterior: antes del primer paso perm debe ser la identidad (la deja io).
 * Usa los hilos que fijó omp_set_num_threads (lo hará iniciar con par->p).
 */
void openmp_ordenar(Particulas *ps);

#endif /* GRAVITREE_V3_OPENMP_H */
