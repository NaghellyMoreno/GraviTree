"""Script auxiliar de MPI7: --medir-bytes contra lo que los demás empacaron.

Uso (lo lanza test_v2_bytes.py):
    python -m mpi4py tests/python/mpi_bytes.py SALIDA.npy OPCIONES…

Corre main_gravitree con MotorMPI y OPCIONES (que llevan --medir-bytes), con
let_empacar envuelta para contar las filas que este proceso empaca para cada destino.
construir_arbol la llama una vez por destino, en orden de proceso y saltando el propio,
así que la llamada j de cada paso es para el j-ésimo de los otros procesos. Al final, el
0 guarda empacado[q, r] (filas que q empacó para r, en todos los pasos) en SALIDA.npy.
"""

import sys

import numpy as np
from mpi4py import MPI

from gravitree.adaptadores.cli import main_gravitree
from gravitree.versiones.v2_mpi import motor as modulo


def main(salida, opciones):
    comm = MPI.COMM_WORLD
    rank, size = comm.Get_rank(), comm.Get_size()
    otros = [r for r in range(size) if r != rank]
    empacado = np.zeros(size, dtype=np.int64)
    llamadas = [0]
    original = modulo.let_empacar

    def contar(*args):
        k = original(*args)
        empacado[otros[llamadas[0] % len(otros)]] += k
        llamadas[0] += 1
        return k

    modulo.let_empacar = contar
    r = main_gravitree(modulo.MotorMPI(), ["mpi_bytes", *opciones], escribe=rank == 0)
    todas = comm.gather(empacado, root=0)  # pickle: es una prueba, no el motor
    if rank == 0:
        np.save(salida, np.array(todas))
    return r


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2:]))
