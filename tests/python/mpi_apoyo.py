"""Apoyo de las pruebas de v2 con mpirun: lanzar k procesos y calentar la caché de Numba.

Las pruebas no importan mpi4py.MPI en el proceso de pytest (eso inicializaría MPI aquí):
todo lo de MPI corre en subprocesos, siempre con el runner de mpi4py (python -m mpi4py),
que convierte un error de un proceso en MPI_Abort en vez de dejar a los demás colgados.
Ver docs/ALGORITMO.md, «Plan de paralelización de v2», «Salida con error».

MPIRUN_OPCIONES viene de la variable de entorno del mismo nombre, con --oversubscribe por
defecto (Open MPI; con MPICH, MPIRUN_OPCIONES= vacía).
"""

import importlib.util
import os
import shutil
import subprocess
import sys

import pytest
from conftest import RAIZ

MPIRUN_OPCIONES = os.environ.get("MPIRUN_OPCIONES", "--oversubscribe").split()


def requerir_mpi():
    """Salta la prueba, con el motivo, si falta mpirun o mpi4py."""
    if shutil.which("mpirun") is None:
        pytest.skip("v2: no hay mpirun")
    if importlib.util.find_spec("mpi4py") is None:
        pytest.skip("v2: no está instalado mpi4py")


def entorno(extra=None):
    """El entorno con python/ en PYTHONPATH (y tests/python, para los scripts auxiliares),
    más las variables de extra."""
    env = dict(os.environ)
    env.update(extra or {})
    env["PYTHONPATH"] = os.pathsep.join([str(RAIZ / "python"), str(RAIZ / "tests" / "python")])
    return env


def lanzar(k, args, timeout=120, extra=None):
    """mpirun -n k python -m mpi4py ARGS desde la raíz; devuelve el CompletedProcess.

    args sigue a `-m mpi4py`: ["-m", "gravitree.versiones.v2_mpi", …] o un script. extra
    agrega variables de entorno (por ejemplo NUMBA_CACHE_DIR).
    """
    requerir_mpi()
    orden = ["mpirun", *MPIRUN_OPCIONES, "-n", str(k), sys.executable, "-m", "mpi4py", *args]
    return subprocess.run(
        orden, cwd=RAIZ, env=entorno(extra), capture_output=True, text=True, timeout=timeout
    )


@pytest.fixture(scope="session")
def calentar_numba():
    """Calienta la caché de Numba con un solo proceso, una vez por sesión."""
    requerir_mpi()
    orden = [sys.executable, "-m", "gravitree.versiones.v2_mpi.calentar"]
    r = subprocess.run(orden, cwd=RAIZ, env=entorno(), capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
