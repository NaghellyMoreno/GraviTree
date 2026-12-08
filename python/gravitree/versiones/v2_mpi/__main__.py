"""Punto de entrada de v2: python -m mpi4py -m gravitree.versiones.v2_mpi, siempre con el
runner de mpi4py (ver docs/ALGORITMO.md, «Salida con error»). Mismos argumentos que la
secuencial más --particion y --medir-bytes. Solo el proceso 0 escribe las salidas."""

import sys

from mpi4py import MPI

from gravitree.adaptadores.cli import main_gravitree
from gravitree.versiones.v2_mpi.motor import MotorMPI

sys.exit(main_gravitree(MotorMPI(), sys.argv, escribe=MPI.COMM_WORLD.Get_rank() == 0))
