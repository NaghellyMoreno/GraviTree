"""particulas: el estado de las N partículas que pasa de una llamada del Motor a otra.

Capa 2 (aplicación). Es el `Particulas` de dominio.h, pero en Python vive aquí y no en
el dominio: el dominio no tiene clases y sus funciones reciben los arreglos sueltos
(pos, v, acc, m, claves, caja). Solo usan Particulas el Motor, simulacion, io y las
Salidas. Ver docs/ARQUITECTURA.md («Qué guarda Particulas»).

Campos, con los mismos nombres que los parámetros del dominio:

- pos, v, acc: float64 (N, 3), posición, velocidad y aceleración. Una fila por
  partícula: ps.pos[i] es (x[i], y[i], z[i]) de C.
- m: float64 (N,).
- claves: uint64 (N,), Morton de 63 bits ya ordenadas; las escribe ordenar.
- perm: int64 (N,), perm[k] = fila del archivo original de la partícula k; la escribe
  ordenar (compuesta con la del paso anterior).
- caja: la tupla (min_x, min_y, min_z, lado) de caja_raiz; la escribe ordenar.

Regla para v1 (SharedMemory): los arreglos se reescriben siempre en su lugar
(ps.pos[:] = ...) y nunca se reemplazan por otros. Así pueden ser vistas de NumPy sobre
bloques de SharedMemory, y cada proceso arma su propia Particulas sobre esas vistas. La
caja es una tupla de 4 reales y sí se reemplaza: viaja aparte, no en memoria compartida.

Regla para v2 (MPI): el número de partículas de cada proceso cambia de un paso a otro, así
que los campos de ps son vistas [:n] de buffers con capacidad que guarda el motor, y el
motor las reasigna (ps.pos = buffer[:n]) en ordenar, en reunir y al volver a su tramo
después de reunir. La memoria no se reemplaza: solo la vista. ps.n sigue siendo
m.shape[0]. Nadie guarda una referencia a un campo de ps entre dos llamadas al Motor
(simulacion no lo hace).
"""

from dataclasses import dataclass

import numpy as np


@dataclass(slots=True)
class Particulas:
    pos: np.ndarray
    v: np.ndarray
    acc: np.ndarray
    m: np.ndarray
    claves: np.ndarray
    perm: np.ndarray
    caja: tuple

    @property
    def n(self):
        """Número de partículas (en MPI, las locales)."""
        return self.m.shape[0]


def particulas_crear(n):
    """Particulas de n en cero, con perm = 0..n−1 (ordenar compone sobre ella).

    Es el particulas_reservar de C. Los arreglos son contiguos (orden C), que es lo que
    esperan Numba y np.fromfile/tofile.
    """
    return Particulas(
        pos=np.zeros((n, 3)),
        v=np.zeros((n, 3)),
        acc=np.zeros((n, 3)),
        m=np.zeros(n),
        claves=np.zeros(n, dtype=np.uint64),
        perm=np.arange(n, dtype=np.int64),
        caja=(0.0, 0.0, 0.0, 0.0),
    )
