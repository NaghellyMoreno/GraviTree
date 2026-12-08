"""orden: ordenamiento por clave Morton. Traducción de c/src/dominio/orden.c.

Capa 1 (dominio): sin E/S ni paralelismo. Ver docs/ALGORITMO.md, `orden`.

- ordenar_por_clave: solo para la versión secuencial.
- radix_histograma y radix_dispersar no se traducen todavía: ALGORITMO.md no
  los pide en Python (solo los usan OpenMP y pthreads).
"""

import numpy as np
from numba import njit


def ordenar_por_clave(claves):
    """perm[k] = índice de la k-ésima clave más pequeña; con claves iguales gana el índice menor.

    NumPy sin Numba: argsort estable (mergesort/radix de NumPy) da el mismo
    desempate que el qsort de C, que compara (clave, índice). Devuelve int64.
    """
    return np.argsort(claves, kind="stable").astype(np.int64, copy=False)


@njit(cache=True)
def permutar(origen, perm, desde, hasta, destino):
    """destino[k] = origen[perm[k]] para k en [desde, hasta).

    origen puede ser un arreglo de N (como en C) o pos N×3: con una matriz se
    copia la fila entera, así no hay que llamar una vez por columna.
    """
    for k in range(desde, hasta):
        destino[k] = origen[perm[k]]
