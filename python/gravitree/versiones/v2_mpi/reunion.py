"""reunion: el reunir de v2, que junta las N partículas en el proceso 0.

Capa 4 (versiones). Ver docs/ALGORITMO.md, «Plan de paralelización de v2», decisión g y
la fila de reunir. Sale de motor.py, como intercambio.py, para que cada módulo quede
corto; el indicador reunido y la vuelta a [:n0] siguen en el motor. Usa la medición del
motor (la función mpi, que cronometra cada llamada como comunicación interna).
"""

import numpy as np
from mpi4py import MPI

from gravitree.versiones.v2_mpi.intercambio import desplazamientos
from gravitree.versiones.v2_mpi.particulas_locales import buffers_asegurar, crecer, vistas_asignar

REUNIR_COLUMNAS = 10  # float64 por partícula en reunir: pos (3), v (3), acc (3) y m (1)


def reunir_en_0(filas_buf, comm, mpi, ps, buf, n_total):
    """Junta las N en el 0, en orden Morton global (su tramo va primero y los tramos son
    contiguos). Los demás procesos no cambian. Gather de n y Gatherv de float64 (n, 10),
    perm y claves; el 0 recibe en el lugar (IN_PLACE) sobre sus propios datos, y sus
    vistas pasan a las N de buf.

    filas_buf es el buffer de las filas (n, 10); devuelve el mismo, o uno más grande.
    """
    n = ps.n
    es_0 = comm.Get_rank() == 0
    cuentas = np.empty(comm.Get_size(), dtype=np.int64)
    mpi(comm.Gather, np.array([n], dtype=np.int64), cuentas if es_0 else None, root=0)
    total = n_total if es_0 else n
    filas_buf = crecer(filas_buf, total, False)
    filas = filas_buf[:total]
    filas[:n, 0:3] = ps.pos
    filas[:n, 3:6] = ps.v
    filas[:n, 6:9] = ps.acc
    filas[:n, 9] = ps.m
    if es_0:
        buffers_asegurar(buf, total)  # conserva las n0 filas propias
        d = desplazamientos(cuentas)
        c10 = cuentas * REUNIR_COLUMNAS
        recibir = [
            [filas, (c10, desplazamientos(c10)), MPI.DOUBLE],
            [buf.perm[:total], (cuentas, d), MPI.INT64_T],
            [buf.claves[:total], (cuentas, d), MPI.UINT64_T],
        ]
        for destino in recibir:
            mpi(comm.Gatherv, MPI.IN_PLACE, destino, root=0)
        vistas_asignar(ps, buf, total)
        ps.pos[:] = filas[:, 0:3]
        ps.v[:] = filas[:, 3:6]
        ps.acc[:] = filas[:, 6:9]
        ps.m[:] = filas[:, 9]
    else:
        for origen in (filas[:n], ps.perm, ps.claves):
            mpi(comm.Gatherv, origen, None, root=0)
    return filas_buf
