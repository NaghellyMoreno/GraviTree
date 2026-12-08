"""Punto de entrada de v1: python -m gravitree.versiones.v1_multiprocessing, con los mismos
argumentos que la secuencial más --estrategia {compartida,local,mensajes}."""

import sys

from gravitree.adaptadores.cli import main_gravitree
from gravitree.versiones.v1_multiprocessing.motor import MotorMultiprocessing


def main():
    return main_gravitree(MotorMultiprocessing(), sys.argv)


if __name__ == "__main__":
    sys.exit(main())
