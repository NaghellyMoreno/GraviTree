"""Script auxiliar de MPI10: ordenar de MotorMPI en k procesos, sin simulacion.

Uso (lo lanza test_v2_mpi.py): python -m mpi4py tests/python/mpi_ordenar.py SALIDA.npz

Por cada conjunto(0..2) de apoyo, con las filas barajadas y velocidades al azar (semilla
fija): iniciar → ordenar → drift (dt grande, para que haya migración) → ordenar → cerrar.
Después de cada ordenar, el 0 junta (con gather, que usa pickle: esto es una prueba, no
el motor) las claves, perm y n de cada proceso, y la comunicación medida. El 0 guarda
todo con np.savez en SALIDA.npz.
"""

import sys

import numpy as np
from apoyo import conjunto
from mpi4py import MPI

from gravitree.aplicacion.medicion import FASE_COMUNICACION, medicion_leer, medicion_reiniciar
from gravitree.aplicacion.parametros import Parametros
from gravitree.aplicacion.particulas import particulas_crear
from gravitree.versiones.v2_mpi.motor import MotorMPI

DT = 0.5


def particulas(k):
    """conjunto(k) con las filas barajadas y velocidades N(0; 0,3), igual en todos."""
    pos, m = conjunto(k)[1][:2]
    rng = np.random.default_rng(100 + k)
    orden = rng.permutation(len(m))
    ps = particulas_crear(len(m))
    ps.pos[:] = pos[orden]
    ps.v[:] = rng.normal(0.0, 0.3, (len(m), 3))
    ps.m[:] = m[orden]
    return ps


def juntar(comm, ps):
    """En el 0: (claves, perm, n por proceso) concatenadas en orden de proceso."""
    partes = comm.gather((ps.claves.copy(), ps.perm.copy()), root=0)
    if comm.Get_rank() != 0:
        return None
    return (
        np.concatenate([c for c, _ in partes]),
        np.concatenate([p for _, p in partes]),
        np.array([len(c) for c, _ in partes]),
    )


def main(salida):
    comm = MPI.COMM_WORLD
    datos = {}
    for k in range(3):
        motor = MotorMPI()
        motor.iniciar(Parametros(input="-", p=comm.Get_size()))
        ps = particulas(k)
        medicion_reiniciar()
        motor.ordenar(ps)
        primero = juntar(comm, ps)
        com = comm.gather(medicion_leer(FASE_COMUNICACION), root=0)
        motor.drift(ps, DT)
        motor.ordenar(ps)
        segundo = juntar(comm, ps)
        motor.cerrar()
        if comm.Get_rank() == 0:
            for nombre, valor in zip(("claves", "perm", "n"), primero, strict=True):
                datos[f"{k}_{nombre}1"] = valor
            for nombre, valor in zip(("claves", "perm", "n"), segundo, strict=True):
                datos[f"{k}_{nombre}2"] = valor
            datos[f"{k}_com"] = np.array(com)
    if comm.Get_rank() == 0:
        np.savez(salida, **datos)


if __name__ == "__main__":
    main(sys.argv[1])
