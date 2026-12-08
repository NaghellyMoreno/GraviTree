"""Pruebas de v2 MPI con mpirun (docs/ALGORITMO.md, «Plan de paralelización de v2»).

Corren en subprocesos con mpi_apoyo.lanzar; se saltan con el motivo si falta mpirun o
mpi4py. La caché de Numba se calienta una vez por sesión, con un solo proceso.

MPI10: ordenar de MotorMPI con k ∈ {1, 2, 3, 4} procesos sobre conjunto(0..2), contra
el MotorSecuencial (script auxiliar mpi_ordenar.py).
MPI2 y MPI3: las fuerzas con el árbol combinado contra la suma directa y contra la
secuencial de Python (script auxiliar mpi_fuerzas.py).
MPI6 y MPI9 (N < p): las salidas con error del ejecutable (python -m mpi4py -m
gravitree.versiones.v2_mpi). Se revisan el código y que el mensaje salga una sola vez, no
el stderr completo: el aviso de Open MPI cambia entre versiones.
De punta a punta, con el ejecutable: MPI1 (-p 1 byte a byte con la secuencial de Python),
MPI4 (filas mezcladas), MPI5 (energía), MPI11 (tiempos), MPI12 (reunir y [:n0], script
mpi_reunir.py) y MPI13 (la caché de Numba ya caliente).
"""

import subprocess
import sys

import numpy as np
import pytest
from apoyo import cuantil, errores, maximo
from conftest import GOLDEN, RAIZ
from mpi_apoyo import calentar_numba, entorno, lanzar  # noqa: F401 (calentar_numba: fixture)
from mpi_fuerzas import EPS
from mpi_ordenar import DT, particulas

from gravitree.adaptadores.io_texto import leer_particulas
from gravitree.aplicacion.parametros import Parametros
from gravitree.dominio.arbol import arbol_crear
from gravitree.dominio.fuerzas import acc_directa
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


# ---- MPI2 y MPI3: fuerzas con el árbol combinado ----


def directa(k):
    """acc_directa de conjunto(k) en el orden de las filas barajadas."""
    ps = particulas(k)
    ref = np.zeros((ps.n, 3))
    acc_directa(ps.pos, ps.m, 0, ps.n, EPS, ref)
    return ref


def secuencial_acc(k, theta):
    """acc del MotorSecuencial en el orden de las filas."""
    motor = MotorSecuencial()
    motor.iniciar(Parametros(input="-", theta=theta, eps=EPS))
    ps = particulas(k)
    motor.ordenar(ps)
    arbol = motor.construir_arbol(ps, arbol_crear(ps.n))
    motor.aceleraciones(arbol, ps)
    acc = np.empty_like(ps.acc)
    acc[ps.perm] = ps.acc
    return acc


@pytest.fixture(scope="module")
def fuerzas_mpi(tmp_path_factory):
    """Una corrida de mpi_fuerzas.py por cada k ∈ {1, 2, 4}: {k: npz}."""
    resultados = {}
    for procesos in (1, 2, 4):
        salida = tmp_path_factory.mktemp("fuerzas") / f"k{procesos}.npz"
        r = lanzar(procesos, ["tests/python/mpi_fuerzas.py", str(salida)])
        assert r.returncode == 0, r.stderr
        resultados[procesos] = np.load(salida)
    return resultados


@pytest.mark.parametrize("procesos", [1, 2, 4])
def test_mpi2_theta_0_contra_la_directa(fuerzas_mpi, procesos):
    for k in range(3):
        peor = maximo(errores(fuerzas_mpi[procesos][f"{k}_0.0"], directa(k)))
        print(f"MPI2: conjunto {k}, {procesos} procesos, θ = 0: máximo {peor:.2e}")
        assert peor < 1e-10


@pytest.mark.parametrize("procesos", [2, 4])
def test_mpi3_theta_05_contra_la_secuencial(fuerzas_mpi, procesos):
    for k in range(3):
        ref = directa(k)
        for theta in (0.5, 0.9):
            err = errores(fuerzas_mpi[procesos][f"{k}_{theta}"], ref)
            err_s = errores(secuencial_acc(k, theta), ref)
            med, p99 = cuantil(err, 0.5), cuantil(err, 0.99)
            med_s, p99_s = cuantil(err_s, 0.5), cuantil(err_s, 0.99)
            print(
                f"MPI3: conjunto {k}, {procesos} procesos, θ = {theta}: mediana {med:.3e} "
                f"(secuencial {med_s:.3e}), p99 {p99:.3e} (secuencial {p99_s:.3e})"
            )
            if theta == 0.5:  # θ = 0,9 solo se imprime
                assert med <= 1.1 * med_s and p99 <= 1.1 * p99_s


# ---- De punta a punta: MPI1, MPI4, MPI5, MPI11, MPI12 y MPI13 ----


def correr_v2(procesos, opciones, extra=None):
    """El ejecutable de v2 con -p procesos; falla la prueba si no termina con 0."""
    r = lanzar(procesos, V2 + ["-p", str(procesos), *opciones], extra=extra)
    assert r.returncode == 0, r.stderr
    return r


def correr_secuencial(opciones):
    """La secuencial de Python con las mismas opciones."""
    orden = [sys.executable, "-m", "gravitree.versiones.secuencial", *opciones]
    r = subprocess.run(orden, cwd=RAIZ, env=entorno(), capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r


def salidas(tmp_path, nombre):
    """Rutas de dump y energía en tmp_path, y sus opciones."""
    acc, energia = tmp_path / f"{nombre}.bin", tmp_path / f"{nombre}.csv"
    return acc, energia, ["--dump-acc", str(acc), "--energy", str(energia)]


@pytest.fixture(scope="module")
def entrada_6000(tmp_path_factory):
    """6000 partículas (> ENERGIA_N_DIRECTA) en texto, con velocidad, semilla fija."""
    rng = np.random.default_rng(6000)
    filas = np.hstack(
        [rng.random((6000, 3)), rng.normal(0, 0.1, (6000, 3)), np.full((6000, 1), 1 / 6000)]
    )
    ruta = tmp_path_factory.mktemp("v2") / "n6000.txt"
    np.savetxt(ruta, filas, fmt="%.17g")
    return ruta


@pytest.mark.parametrize("theta", [0.0, 0.5])
def test_mpi1_un_proceso_byte_a_byte(theta, tmp_path):
    comunes = ["--input", str(GOLDEN), "--theta", str(theta), "--steps", "5"]
    acc, energia, salida = salidas(tmp_path, "mpi")
    acc_s, energia_s, salida_s = salidas(tmp_path, "sec")
    correr_v2(1, comunes + salida)
    correr_secuencial(comunes + salida_s)
    assert acc.read_bytes() == acc_s.read_bytes(), "--dump-acc byte a byte"
    assert energia.read_bytes() == energia_s.read_bytes(), "--energy byte a byte"


def test_mpi4_filas_mezcladas(tmp_path):
    lineas = [
        x for x in GOLDEN.read_text().splitlines() if x.strip() and not x.lstrip().startswith("#")
    ]
    orden = np.random.default_rng(4).permutation(len(lineas))
    entrada = tmp_path / "mezcladas.txt"
    entrada.write_text("\n".join(lineas[i] for i in orden) + "\n")
    acc, _, _ = salidas(tmp_path, "mpi")
    correr_v2(4, ["--input", str(entrada), "--theta", "0", "--steps", "0", "--dump-acc", str(acc)])
    n = len(lineas)
    assert acc.stat().st_size == n * 3 * 8
    ps = leer_particulas(str(entrada))
    ref = np.zeros((n, 3))
    acc_directa(ps.pos, ps.m, 0, n, EPS, ref)
    peor = maximo(errores(np.fromfile(acc, dtype=np.float64).reshape(-1, 3), ref))
    print(f"MPI4: máximo {peor:.2e} contra la directa, en el orden del archivo")
    assert peor < 1e-10


def leer_energia(ruta):
    return np.loadtxt(ruta, delimiter=",", skiprows=1)


def test_mpi5_energia(tmp_path, entrada_6000):
    comunes = ["--input", str(GOLDEN), "--theta", "0", "--steps", "10"]
    _, energia, salida = salidas(tmp_path, "mpi")
    _, energia_s, salida_s = salidas(tmp_path, "sec")
    correr_v2(4, comunes + salida)
    correr_secuencial(comunes + salida_s)
    dif = np.max(np.abs(leer_energia(energia) - leer_energia(energia_s)))
    print(f"MPI5: θ = 0, -p 4, 10 pasos: máxima diferencia de energía {dif:.2e}")
    assert dif < 1e-12

    comunes = ["--input", str(entrada_6000), "--theta", "0.5", "--steps", "0"]
    correr_v2(4, comunes + ["--energy", str(energia)])
    correr_secuencial(comunes + ["--energy", str(energia_s)])
    fila, fila_s = energia.read_text().splitlines()[1], energia_s.read_text().splitlines()[1]
    print(f"MPI5: N = 6000, θ = 0,5, paso 0: {fila} / {fila_s}")
    assert fila == fila_s, "paso 0 bit a bit (%.17g)"


def test_mpi11_filas_de_tiempos(tmp_path):
    tiempos = tmp_path / "tiempos.csv"
    correr_v2(2, ["--input", str(GOLDEN), "--steps", "3", "--timing", str(tiempos)])
    lineas = tiempos.read_text().splitlines()
    assert lineas[0] == "version,equipo,N,p,theta,paso,fase,segundos"
    filas = [x.split(",") for x in lineas[1:]]
    assert len(filas) == 4 * 5, "(steps + 1) · 5 filas, una sola vez"
    assert all(f[0] == "mpi" and f[2] == "2000" and f[3] == "2" for f in filas), "N global, p"
    comunicacion = [float(f[7]) for f in filas if f[6] == "comunicacion"]
    print(f"MPI11: comunicacion por paso {comunicacion}")
    assert len(comunicacion) == 4 and all(c > 0.0 for c in comunicacion)


def test_mpi12_reunir_y_vuelta_a_n0():
    r = lanzar(3, ["tests/python/mpi_reunir.py"])
    assert r.returncode == 0, r.stdout + r.stderr
    assert r.stdout.count("bien") == 3


def archivos_de_cache(carpeta):
    return {p.relative_to(carpeta) for p in carpeta.rglob("*") if p.suffix in (".nbi", ".nbc")}


def test_mpi13_cache_caliente_sin_archivos_nuevos(tmp_path, entrada_6000):
    cache = tmp_path / "numba"
    extra = {"NUMBA_CACHE_DIR": str(cache)}
    orden = [sys.executable, "-m", "gravitree.versiones.v2_mpi.calentar"]
    r = subprocess.run(orden, cwd=RAIZ, env=entorno(extra), capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    antes = archivos_de_cache(cache)
    assert antes, "calentar escribió la caché"
    _, _, salida = salidas(tmp_path, "mpi")
    tiempos = ["--timing", str(tmp_path / "t.csv")]
    for procesos, entrada, theta in (
        (1, entrada_6000, "0.5"),
        (2, entrada_6000, "0.5"),
        (2, GOLDEN, "0"),
    ):
        opciones = ["--input", str(entrada), "--theta", theta, "--steps", "1"]
        correr_v2(procesos, opciones + salida + tiempos, extra=extra)
    nuevos = archivos_de_cache(cache) - antes
    print(f"MPI13: {len(antes)} archivos después de calentar; nuevos: {sorted(map(str, nuevos))}")
    assert not nuevos
