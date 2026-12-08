"""Robustez de v2 MPI con mpirun (docs/ALGORITMO.md, «Plan de paralelización de v2»).

MPI8: iniciar y cerrar repetidos: tres simulaciones seguidas con el mismo MotorMPI en un
mismo mpirun (script auxiliar mpi_repetido.py) dan lo mismo, byte a byte, que tres
corridas separadas.
MPI9: partículas repetidas (pares y grupos de 5, hojas de nivel 21) repartidas entre
procesos, con un bloque de claves iguales que cruza el borde entre dos tramos; N = p; y
determinismo (dos corridas iguales dan los mismos archivos).
N chico en todas: make test ya tarda.
"""

import numpy as np
import pytest
from apoyo import cuantil, errores, generar_repetidas, maximo
from conftest import GOLDEN
from mpi_apoyo import calentar_numba, lanzar  # noqa: F401 (calentar_numba: fixture)
from mpi_fuerzas import EPS
from test_v2_mpi import correr_secuencial, correr_v2, salidas

from gravitree.adaptadores.io_texto import leer_particulas
from gravitree.dominio.fuerzas import acc_directa

pytestmark = pytest.mark.usefixtures("calentar_numba")


def escribir(ruta, pos, m, semilla):
    """Las partículas en texto, con las filas barajadas y velocidades al azar."""
    rng = np.random.default_rng(semilla)
    orden = rng.permutation(len(m))
    filas = np.hstack([pos[orden], rng.normal(0, 0.1, (len(m), 3)), m[orden, None]])
    np.savetxt(ruta, filas, fmt="%.17g")
    return ruta


def directa(entrada):
    """acc_directa en el orden del archivo."""
    ps = leer_particulas(str(entrada))
    ref = np.zeros((ps.n, 3))
    acc_directa(ps.pos, ps.m, 0, ps.n, EPS, ref)
    return ref


def leer_acc(ruta):
    return np.fromfile(ruta, dtype=np.float64).reshape(-1, 3)


# ---- MPI8: iniciar y cerrar repetidos ----


def test_mpi8_simulaciones_seguidas_iguales_a_separadas(tmp_path):
    chica = escribir(tmp_path / "n700.txt", *generar_repetidas(500, 40, 5, 8)[:2], 8)
    pares = [(GOLDEN, "0.5"), (chica, "0"), (GOLDEN, "0.9")]
    seguidas = tmp_path / "seguidas"
    seguidas.mkdir()
    args = [str(x) for par in pares for x in par]
    r = lanzar(3, ["tests/python/mpi_repetido.py", str(seguidas), *args])
    assert r.returncode == 0, r.stderr
    for i, (entrada, theta) in enumerate(pares):
        acc, energia, salida = salidas(tmp_path, f"sola{i}")
        correr_v2(3, ["--input", str(entrada), "--theta", theta, "--steps", "3", *salida])
        assert (seguidas / f"acc{i}.bin").read_bytes() == acc.read_bytes(), f"{i}: dump"
        assert (seguidas / f"energia{i}.csv").read_bytes() == energia.read_bytes(), f"{i}"
    print(f"MPI8: {len(pares)} simulaciones seguidas, iguales byte a byte a las separadas")


# ---- MPI9: partículas repetidas repartidas ----

REPETIDAS = {"pares": (0, 1000, 2, 42), "grupos5": (1000, 200, 5, 43)}


@pytest.fixture(scope="module")
def repetidas(tmp_path_factory):
    """{nombre: (ruta, acc de la directa, acc de la secuencial con θ = 0,5)}."""
    carpeta = tmp_path_factory.mktemp("repetidas")
    datos = {}
    for nombre, args in REPETIDAS.items():
        ruta = escribir(carpeta / f"{nombre}.txt", *generar_repetidas(*args)[:2], 9)
        acc_s = carpeta / f"{nombre}_sec.bin"
        correr_secuencial(["--input", str(ruta), "--theta", "0.5", "--steps", "0",
                           "--dump-acc", str(acc_s)])  # fmt: skip
        datos[nombre] = (ruta, directa(ruta), leer_acc(acc_s))
    return datos


def test_mpi9_bloque_de_claves_iguales_cruza_un_borde():
    """El conjunto de pares con -p 3 ya lo tiene: el corte de la posición 1333 del orden
    Morton global cae entre las dos copias de un par (los cortes son N·k/p porque la
    partición es exacta)."""
    pos, m, claves, *_ = generar_repetidas(*REPETIDAS["pares"])
    n = len(m)
    cruzan = [c for c in (n * k // 3 for k in (1, 2)) if claves[c - 1] == claves[c]]
    assert cruzan == [1333]


@pytest.mark.parametrize("procesos", [2, 3, 4])
@pytest.mark.parametrize("nombre", list(REPETIDAS))
def test_mpi9_repetidas_repartidas(repetidas, nombre, procesos, tmp_path):
    ruta, ref, acc_s = repetidas[nombre]
    acc = tmp_path / "acc.bin"
    comunes = ["--input", str(ruta), "--steps", "0", "--dump-acc", str(acc)]
    correr_v2(procesos, comunes + ["--theta", "0"])
    peor = maximo(errores(leer_acc(acc), ref))
    correr_v2(procesos, comunes + ["--theta", "0.5"])
    err, err_s = errores(leer_acc(acc), ref), errores(acc_s, ref)
    med, p99 = cuantil(err, 0.5), cuantil(err, 0.99)
    med_s, p99_s = cuantil(err_s, 0.5), cuantil(err_s, 0.99)
    print(
        f"MPI9: {nombre}, -p {procesos}: θ = 0 máximo {peor:.2e}; θ = 0,5 mediana {med:.3e} "
        f"(secuencial {med_s:.3e}), p99 {p99:.3e} (secuencial {p99_s:.3e})"
    )
    assert peor < 1e-10
    assert med <= 1.1 * med_s and p99 <= 1.1 * p99_s


def test_mpi9_n_igual_a_p(tmp_path):
    entrada = tmp_path / "cuatro.txt"
    entrada.write_text("0 0 0 0 0 0 1\n1 0 0 0 0.1 0 1\n0 1 0 0 0 0 1\n0.2 0.3 1 0 0 0 1\n")
    acc, energia, salida = salidas(tmp_path, "mpi")
    _, energia_s, salida_s = salidas(tmp_path, "sec")
    for theta in ("0", "0.5"):
        comunes = ["--input", str(entrada), "--theta", theta, "--steps", "5"]
        correr_v2(4, comunes + salida)
        correr_secuencial(comunes + salida_s)
        dif = np.max(np.abs(np.loadtxt(energia, delimiter=",", skiprows=1)
                            - np.loadtxt(energia_s, delimiter=",", skiprows=1)))  # fmt: skip
        print(f"MPI9: N = p = 4, θ = {theta}: diferencia de energía con la secuencial {dif:.2e}")
        assert dif < 1e-12
    # --dump-acc es del paso 0: con θ = 0, contra la directa de las posiciones del archivo.
    correr_v2(4, ["--input", str(entrada), "--theta", "0", "--steps", "0", "--dump-acc", str(acc)])
    assert maximo(errores(leer_acc(acc), directa(entrada))) < 1e-10


# ---- MPI9: determinismo ----


def sin_segundos(ruta):
    return [linea.rsplit(",", 1)[0] for linea in ruta.read_text().splitlines()]


def test_mpi9_determinismo(repetidas, tmp_path):
    ruta = repetidas["grupos5"][0]
    corridas = []
    for nombre in ("a", "b"):
        acc, energia, salida = salidas(tmp_path, nombre)
        tiempos = tmp_path / f"{nombre}_t.csv"
        opciones = ["--input", str(ruta), "--theta", "0.5", "--steps", "3"]
        correr_v2(3, opciones + salida + ["--timing", str(tiempos)])
        corridas.append((acc.read_bytes(), energia.read_bytes(), sin_segundos(tiempos)))
    (acc_a, en_a, t_a), (acc_b, en_b, t_b) = corridas
    assert acc_a == acc_b, "--dump-acc byte a byte"
    assert en_a == en_b, "--energy byte a byte"
    assert t_a == t_b and len(t_a) == 1 + 4 * 5, "filas de tiempos sin los segundos"
