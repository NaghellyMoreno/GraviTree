"""calentar: compila la caché de Numba con un solo proceso, antes de mpirun.

Capa 4 (versiones), sin MPI. Uso: python -m gravitree.versiones.v2_mpi.calentar. Ver
docs/ALGORITMO.md, «Plan de paralelización de v2», «Calentar la caché de Numba».

Numba compila en la primera llamada y por tipos: si p procesos compilan a la vez, todos
escriben la misma caché. Aquí se llama con datos pequeños, y con los mismos tipos que en
una corrida (arreglos contiguos, vistas [:n] de buffers, uint64 e int64), a toda función
de Numba que corre hoy en un proceso de v2 o en simulacion. Crece con el motor (paso 11).
"""

import numpy as np

from gravitree.dominio.arbol import arbol_construir, arbol_crear
from gravitree.dominio.caja import caja_raiz
from gravitree.dominio.energia import cinetica, potencial_bh, potencial_directa
from gravitree.dominio.esencial import caja_ajustada
from gravitree.dominio.integrador import drift, kick
from gravitree.dominio.morton import claves_morton
from gravitree.dominio.orden import ordenar_por_clave, permutar
from gravitree.versiones.v2_mpi.particulas_locales import buffers_crear

N = 64


def calentar():
    """Llama una vez a cada función con los tipos de v2."""
    rng = np.random.default_rng(0)
    buf = buffers_crear(2 * N)  # como en el motor: vistas [:n] de buffers más grandes
    pos, v, acc, m = buf.pos[:N], buf.v[:N], buf.acc[:N], buf.m[:N]
    claves, perm = buf.claves[:N], buf.perm[:N]
    pos[:] = rng.random((N, 3))
    v[:] = rng.random((N, 3))
    m[:] = 1.0 / N
    perm[:] = np.arange(N)

    # ordenar
    local = caja_ajustada(pos, 0, N)
    caja = caja_raiz(np.array([local[:3], local[3:]]))
    claves_morton(pos, caja, 0, N, claves)
    orden = ordenar_por_clave(claves)
    tmp = buffers_crear(N)
    for campo, destino in ((pos, tmp.pos), (m, tmp.m), (claves, tmp.claves), (perm, tmp.perm)):
        permutar(campo, orden, 0, N, destino)
    claves[:] = tmp.claves

    # kick y drift
    kick(v, acc, 0.5, 0, N)
    drift(pos, v, 0.001, 0, N)

    # energía de simulacion: directa, y con árbol (también el árbol nuevo tras reunir)
    arbol = arbol_construir(arbol_crear(N), pos, m, claves, caja)
    cinetica(v, m, 0, N)
    potencial_directa(pos, m, 0, N, 0.01)
    potencial_bh(arbol, pos, m, 0, N, 0.5, 0.01)


if __name__ == "__main__":
    calentar()
