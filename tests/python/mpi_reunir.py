"""Script auxiliar de MPI12: reunir y la vuelta a [:n0], en un orden distinto al de
simulacion. Falla con AssertionError (el runner de mpi4py lo convierte en código 1).

Uso (lo lanza test_v2_mpi.py): python -m mpi4py tests/python/mpi_reunir.py

Después de ordenar → construir_arbol → aceleraciones se guarda una foto de ps. Luego,
antes de cada llamada (drift, kick, aceleraciones, construir_arbol y ordenar, en ese
orden, que no es el de simulacion), un reunir: en el 0, ps pasa a las N en orden Morton
global (y un segundo reunir no cambia nada); en los demás, ps no cambia. Cada llamada
tiene que empezar volviendo a [:n0]: ps vuelve a ser la foto, bit a bit (con dt = 0 y
las mismas posiciones, ninguna llamada cambia los datos).
"""

import numpy as np
from mpi4py import MPI
from mpi_ordenar import particulas

from gravitree.aplicacion.parametros import Parametros
from gravitree.dominio.arbol import arbol_crear
from gravitree.versiones.v2_mpi.motor import MotorMPI
from gravitree.versiones.v2_mpi.particulas_locales import CAMPOS


def foto(ps):
    return {c: getattr(ps, c).copy() for c in CAMPOS}


def igual_a_la_foto(ps, f, llamada):
    for c in CAMPOS:
        assert np.array_equal(getattr(ps, c).view(np.uint8), f[c].view(np.uint8)), (llamada, c)


def main():
    comm = MPI.COMM_WORLD
    rank = comm.Get_rank()
    motor = MotorMPI()
    motor.iniciar(Parametros(input="-", p=comm.Get_size()))
    ps = particulas(1)
    n_total = ps.n
    arbol = arbol_crear(n_total)
    motor.ordenar(ps)
    arbol = motor.construir_arbol(ps, arbol)
    motor.aceleraciones(arbol, ps)
    n0, antes = ps.n, foto(ps)
    claves_todas = comm.gather(ps.claves.copy(), root=0)

    def reunir():
        motor.reunir(ps)
        if rank == 0:
            assert ps.n == n_total, "el 0 tiene las N"
            propias = all(np.array_equal(getattr(ps, c)[:n0], antes[c]) for c in CAMPOS)
            assert propias, "el tramo del 0 va primero"
            assert np.array_equal(ps.claves, np.concatenate(claves_todas)), "orden Morton"
            assert np.array_equal(np.sort(ps.perm), np.arange(n_total)), "las N, una vez"
        else:
            igual_a_la_foto(ps, antes, "reunir en los demás")
        pos = ps.pos
        motor.reunir(ps)  # idempotente
        assert ps.pos is pos, "un segundo reunir no hace nada"

    llamadas = [
        ("drift", lambda: motor.drift(ps, 0.0)),
        ("kick", lambda: motor.kick(ps, 0.0)),
        ("aceleraciones", lambda: motor.aceleraciones(arbol, ps)),
        ("construir_arbol", lambda: motor.construir_arbol(ps, arbol)),
        ("ordenar", lambda: motor.ordenar(ps)),
    ]
    for nombre, llamada in llamadas:
        reunir()
        llamada()
        assert ps.n == n0, f"{nombre}: vuelve a [:n0]"
        assert np.shares_memory(ps.pos, motor.buf.pos), f"{nombre}: vistas de los buffers"
        igual_a_la_foto(ps, antes, nombre)
    motor.cerrar()
    print(f"MPI12: proceso {rank} bien, n0 = {n0}", flush=True)


if __name__ == "__main__":
    main()
