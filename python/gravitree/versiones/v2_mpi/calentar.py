"""calentar: compila la caché de Numba con un solo proceso, antes de mpirun.

Capa 4 (versiones), sin MPI. Uso: python -m gravitree.versiones.v2_mpi.calentar. Ver
docs/ALGORITMO.md, «Plan de paralelización de v2», «Calentar la caché de Numba».

Numba compila en la primera llamada y por tipos: si p procesos compilan a la vez, todos
escriben la misma caché. Aquí se llama con datos pequeños, y con los mismos tipos que en
una corrida (arreglos contiguos, vistas [:n] de buffers, uint64 e int64), a toda función
de Numba que corre en un proceso de v2 o en simulacion: también celdas_para_caja,
acc_indices (interacciones=None) y arbol_construir del árbol combinado, por el mismo
camino que el motor (esencial_local).
"""

import numpy as np

from gravitree.dominio.arbol import arbol_construir, arbol_crear
from gravitree.dominio.caja import caja_raiz
from gravitree.dominio.energia import cinetica, potencial_bh, potencial_directa
from gravitree.dominio.esencial import caja_ajustada
from gravitree.dominio.fuerzas import acc_indices
from gravitree.dominio.integrador import drift, kick
from gravitree.dominio.morton import claves_morton
from gravitree.dominio.orden import ordenar_por_clave, permutar
from gravitree.versiones.v2_mpi.esencial_local import Esencial, combinado_armar, let_empacar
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

    # construir_arbol y aceleraciones: la LET de la mitad de arriba para la caja de la de
    # abajo, como si fueran dos procesos, y el árbol combinado (caja de floats del Allgather)
    mitad = N // 2
    abajo = buffers_crear(2 * N)
    arbol_local = arbol_construir(arbol_crear(N), pos[mitad:], m[mitad:], claves[mitad:], caja)
    caja_abajo = tuple(float(x) for x in np.array(caja_ajustada(pos, 0, mitad)))
    est = Esencial()
    k = let_empacar(est, arbol_local, pos[mitad:], m[mitad:], caja_abajo, 0.5, 0)
    abajo.pos[:mitad] = pos[:mitad]
    abajo.m[:mitad] = m[:mitad]
    arbol_c, pos_c, m_c, locales = combinado_armar(
        est, abajo.pos[:mitad], abajo.m[:mitad], est.envio[:k], caja
    )
    acc_c = np.zeros((len(m_c), 3))
    acc_indices(arbol_c, pos_c, m_c, locales, 0, mitad, 0.5, 0.01, acc_c, None)


if __name__ == "__main__":
    calentar()
