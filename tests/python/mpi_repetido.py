"""Script auxiliar de MPI8: iniciar y cerrar repetidos en un mismo mpirun.

Uso (lo lanza test_v2_mpi.py):
    python -m mpi4py tests/python/mpi_repetido.py CARPETA ENTRADA1 θ1 ENTRADA2 θ2 …

Con un solo MotorMPI, una simulación completa por cada par (ENTRADA, θ), seguidas:
main_gravitree, que llama a simulacion_ejecutar (iniciar → … → cerrar), con 3 pasos,
--dump-acc CARPETA/acc{i}.bin y --energy CARPETA/energia{i}.csv. Solo el 0 escribe.
Termina con el código de la primera que falle.
"""

import sys

from mpi4py import MPI

from gravitree.adaptadores.cli import main_gravitree
from gravitree.versiones.v2_mpi.motor import MotorMPI


def main(carpeta, pares):
    comm = MPI.COMM_WORLD
    motor = MotorMPI()
    for i, (entrada, theta) in enumerate(pares):
        argv = [
            "mpi_repetido",
            *("--input", entrada, "--theta", theta, "--steps", "3"),
            *("-p", str(comm.Get_size())),
            *("--dump-acc", f"{carpeta}/acc{i}.bin", "--energy", f"{carpeta}/energia{i}.csv"),
        ]
        r = main_gravitree(motor, argv, escribe=comm.Get_rank() == 0)
        if r != 0:
            return r
    return 0


if __name__ == "__main__":
    args = sys.argv[2:]
    sys.exit(main(sys.argv[1], list(zip(args[0::2], args[1::2], strict=True))))
