"""Pruebas de v2 MPI con mpirun (docs/ALGORITMO.md, «Plan de paralelización de v2»).

Corren en subprocesos con mpi_apoyo.lanzar; se saltan con el motivo si falta mpirun o
mpi4py. La caché de Numba se calienta una vez por sesión, con un solo proceso.

MPI10: ordenar de MotorMPI con k ∈ {1, 2, 3, 4} procesos sobre conjunto(0..2), contra
el MotorSecuencial (script auxiliar mpi_ordenar.py).
MPI6 y MPI9 (N < p): las salidas con error del ejecutable (python -m mpi4py -m
gravitree.versiones.v2_mpi). Se revisan el código y que el mensaje salga una sola vez, no
el stderr completo: el aviso de Open MPI cambia entre versiones.
"""

import numpy as np
import pytest
from conftest import GOLDEN
from mpi_apoyo import calentar_numba, lanzar  # noqa: F401 (calentar_numba es un fixture)
from mpi_ordenar import DT, particulas

from gravitree.aplicacion.parametros import Parametros
from gravitree.versiones.secuencial import MotorSecuencial

pytestmark = pytest.mark.usefixtures("calentar_numba")


def secuencial(k):
    """(claves, perm) del MotorSecuencial después del primer y del segundo ordenar."""
    motor = MotorSecuencial()
    motor.iniciar(Parametros(input="-"))
    ps = particulas(k)
    motor.ordenar(ps)
    primero = (ps.claves.copy(), ps.perm.copy())
    motor.drift(ps, DT)
    motor.ordenar(ps)
    return primero, (ps.claves.copy(), ps.perm.copy())


def bits_iguales(a, b):
    return a.dtype == b.dtype and np.array_equal(a, b)


@pytest.mark.parametrize("procesos", [1, 2, 3, 4])
def test_mpi10_ordenar_igual_a_la_secuencial(procesos, tmp_path):
    salida = tmp_path / "ordenar.npz"
    r = lanzar(procesos, ["tests/python/mpi_ordenar.py", str(salida)])
    assert r.returncode == 0, r.stderr
    datos = np.load(salida)
    for k in range(3):
        ref = secuencial(k)
        n_total = len(ref[0][0])
        tramos = [n_total * (r + 1) // procesos - n_total * r // procesos for r in range(procesos)]
        for paso, (claves, perm) in zip((1, 2), ref, strict=True):
            assert bits_iguales(datos[f"{k}_claves{paso}"], claves), f"conjunto {k}, {paso}º"
            assert bits_iguales(datos[f"{k}_perm{paso}"], perm), f"conjunto {k}, {paso}º"
            assert datos[f"{k}_n{paso}"].tolist() == tramos, "cuentas exactas"
        com = datos[f"{k}_com"]
        print(f"MPI10: conjunto {k}, {procesos} procesos: comunicacion {com}")
        if procesos > 1:
            assert np.all(com > 0.0), "comunicacion > 0 después de ordenar"
            # Hubo migración: algún proceso cambió de partículas entre los dos ordenar.
            cortes = np.concatenate([[0], np.cumsum(tramos)])
            cambia = [
                set(datos[f"{k}_perm1"][cortes[r] : cortes[r + 1]])
                != set(datos[f"{k}_perm2"][cortes[r] : cortes[r + 1]])
                for r in range(procesos)
            ]
            assert any(cambia), "el drift no movió ninguna partícula de proceso"


# ---- MPI6 y MPI9 (N < p): salidas con error ----

V2 = ["-m", "gravitree.versiones.v2_mpi"]
TIMEOUT_ERROR = 60


@pytest.mark.parametrize(
    "procesos, opciones, codigo, mensaje",
    [
        (2, ["-p", "3"], 2, "mpi: -p 3 no coincide con el número de procesos (2)"),
        (2, [], 2, "mpi: -p 1 no coincide con el número de procesos (2)"),
        (2, ["-p", "2", "--particion", "x"], 2, 'mpi: --particion debe ser conteo: "x"'),
        (2, ["-p", "2", "--particion", "costo"], 2, "mpi: --particion costo no está implementada"),
        (2, ["-p", "2", "--medir-bytes", "0"], 2, 'mpi: --medir-bytes no lleva valor: "0"'),
    ],
)
def test_mpi6_parametros_dan_codigo_2(procesos, opciones, codigo, mensaje):
    r = lanzar(procesos, V2 + ["--input", str(GOLDEN), *opciones], timeout=TIMEOUT_ERROR)
    print(f"MPI6: {opciones}: código {r.returncode}")
    assert r.returncode == codigo, r.stderr
    assert r.stderr.count(mensaje) == 1, r.stderr


def test_mpi9_menos_particulas_que_procesos_da_codigo_1(tmp_path):
    entrada = tmp_path / "tres.txt"
    entrada.write_text("0 0 0 0 0 0 1\n1 0 0 0 0 0 1\n0 1 0 0 0 0 1\n")
    r = lanzar(4, V2 + ["--input", str(entrada), "-p", "4"], timeout=TIMEOUT_ERROR)
    assert r.returncode == 1, r.stderr
    mensaje = "mpi: hay 3 partículas y 4 procesos: se necesita N >= p"
    assert r.stderr.count(mensaje) == 1, r.stderr
