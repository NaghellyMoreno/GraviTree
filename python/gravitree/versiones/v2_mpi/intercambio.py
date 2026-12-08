"""intercambio: la partición exacta y el Alltoallv de ordenar en v2.

Capa 4 (versiones). Ver docs/ALGORITMO.md, «Plan de paralelización de v2», decisión b y
la fila de ordenar. Sale de motor.py para que cada módulo quede corto; usa la medición
del motor (la función mpi, que cronometra cada llamada como comunicación interna).
"""

import numpy as np
from mpi4py import MPI

from gravitree.versiones.v2_mpi.particion import contar_menores, particion_conteo
from gravitree.versiones.v2_mpi.particulas_locales import buffers_asegurar, crecer, vistas_asignar

COLUMNAS = 7  # lo que viaja por partícula en float64: pos (3), v (3) y m (1)


def desplazamientos(cuentas):
    """Dónde empieza el bloque de cada proceso en un Alltoallv."""
    return np.concatenate([[0], np.cumsum(cuentas)[:-1]])


class Intercambio:
    """Buffers de envío y recepción de ordenar; solo crecen y no conservan datos."""

    def __init__(self):
        self.envio = np.empty((0, COLUMNAS))
        self.recibo = np.empty((0, COLUMNAS))
        self.recibo_perm = np.empty(0, dtype=np.int64)


def intercambiar(inter, comm, mpi, ps, buf, n_total):
    """Partición exacta por conteo de las claves locales (ya ordenadas) y Alltoallv de
    pos, v, m y perm. Deja en ps las vistas [:n_nuevo] de buf con lo recibido, en el
    orden de llegada (todavía sin ordenar). Las claves no viajan: se recalculan.

    Devuelve recibe: recibe[q] = partículas recibidas de q (para --medir-bytes)."""
    rank, size = comm.Get_rank(), comm.Get_size()

    def contar_global(candidatos):
        total = np.empty(len(candidatos), dtype=np.int64)
        mpi(comm.Allreduce, contar_menores(ps.claves, candidatos), total, op=MPI.SUM)
        return total

    def juntar_iguales(iguales):
        todas = np.empty((size, len(iguales)), dtype=np.int64)
        mpi(comm.Allgather, np.ascontiguousarray(iguales), todas)
        return todas

    envia, _ = particion_conteo(ps.claves, n_total, size, rank, contar_global, juntar_iguales)
    recibe = np.empty(size, dtype=np.int64)
    mpi(comm.Alltoall, envia, recibe)

    n, n_nuevo = ps.n, int(recibe.sum())
    inter.envio = crecer(inter.envio, n, False)
    envio = inter.envio[:n]
    envio[:, 0:3] = ps.pos
    envio[:, 3:6] = ps.v
    envio[:, 6] = ps.m
    inter.recibo = crecer(inter.recibo, n_nuevo, False)
    inter.recibo_perm = crecer(inter.recibo_perm, n_nuevo, False)
    recibo, recibo_perm = inter.recibo[:n_nuevo], inter.recibo_perm[:n_nuevo]
    e, r = envia * COLUMNAS, recibe * COLUMNAS
    mpi(
        comm.Alltoallv,
        [envio, (e, desplazamientos(e)), MPI.DOUBLE],
        [recibo, (r, desplazamientos(r)), MPI.DOUBLE],
    )
    mpi(
        comm.Alltoallv,
        [ps.perm, (envia, desplazamientos(envia)), MPI.INT64_T],
        [recibo_perm, (recibe, desplazamientos(recibe)), MPI.INT64_T],
    )

    buffers_asegurar(buf, n_nuevo)
    vistas_asignar(ps, buf, n_nuevo)
    ps.pos[:] = recibo[:, 0:3]
    ps.v[:] = recibo[:, 3:6]
    ps.m[:] = recibo[:, 6]
    ps.perm[:] = recibo_perm
    return recibe
