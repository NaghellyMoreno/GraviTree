"""Script auxiliar de MPI2 y MPI3: las fuerzas de MotorMPI en k procesos, sin simulacion.

Uso (lo lanza test_v2_mpi.py): python -m mpi4py tests/python/mpi_fuerzas.py SALIDA.npz

Por cada conjunto(0..2) (filas barajadas, como en mpi_ordenar.py) y cada θ de THETAS:
iniciar → ordenar → construir_arbol → aceleraciones → cerrar. El 0 junta acc y perm con
un Gather de n y dos Gatherv (no con reunir, que es del paso 12), deja acc en el orden
de las filas (la fila perm[k] recibe acc[k]) y guarda todo con np.savez.
"""

import sys

import numpy as np
from mpi4py import MPI
from mpi_ordenar import particulas

from gravitree.aplicacion.parametros import Parametros
from gravitree.dominio.arbol import arbol_crear
from gravitree.versiones.v2_mpi.motor import MotorMPI

THETAS = (0.0, 0.5, 0.9)
EPS = 0.01


def juntar_acc(comm, ps, n_total):
    """En el 0: acc N×3 en el orden de las filas; None en los demás."""
    cuentas = np.empty(comm.Get_size(), dtype=np.int64)
    comm.Gather(np.array([ps.n], dtype=np.int64), cuentas, root=0)
    es_0 = comm.Get_rank() == 0
    acc = np.empty((n_total, 3)) if es_0 else None
    perm = np.empty(n_total, dtype=np.int64) if es_0 else None
    desp = np.concatenate([[0], np.cumsum(cuentas)[:-1]])
    filas = [acc, (cuentas * 3, desp * 3), MPI.DOUBLE] if es_0 else None
    comm.Gatherv(np.ascontiguousarray(ps.acc), filas, root=0)
    comm.Gatherv(ps.perm, [perm, (cuentas, desp), MPI.INT64_T] if es_0 else None, root=0)
    if not es_0:
        return None
    archivo = np.empty_like(acc)
    archivo[perm] = acc
    return archivo


def main(salida):
    comm = MPI.COMM_WORLD
    datos = {}
    for k in range(3):
        for theta in THETAS:
            motor = MotorMPI()
            motor.iniciar(Parametros(input="-", p=comm.Get_size(), theta=theta, eps=EPS))
            ps = particulas(k)
            n_total = ps.n
            motor.ordenar(ps)
            arbol = motor.construir_arbol(ps, arbol_crear(n_total))
            motor.aceleraciones(arbol, ps)
            acc = juntar_acc(comm, ps, n_total)
            motor.cerrar()
            if comm.Get_rank() == 0:
                datos[f"{k}_{theta}"] = acc
    if comm.Get_rank() == 0:
        np.savez(salida, **datos)


if __name__ == "__main__":
    main(sys.argv[1])
