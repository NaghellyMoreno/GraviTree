"""X1 a X4: el ejecutable secuencial de Python contra el de C, sobre el golden.

Los dos programas se corren de verdad, con los mismos argumentos, y se comparan sus
archivos de salida. El de C sale siempre de make (fixture secuencial_c de conftest.py),
que solo recompila si algo cambió; sin make, estas pruebas se saltan con el motivo.

Las salidas no son iguales bit a bit: en arm64 clang fusiona sumas en FMA y Numba no
(ver docs/ALGORITMO.md, `fuerzas`), así que la diferencia es de unos ulp por paso.
"""

import os
import subprocess
import sys

import numpy as np
import pytest
from apoyo import errores, maximo
from conftest import GOLDEN, RAIZ

EPS = 0.01


def correr_python(*argumentos):
    entorno = dict(os.environ, PYTHONPATH=str(RAIZ / "python"))
    orden = [sys.executable, "-m", "gravitree.versiones.secuencial"]
    r = subprocess.run(
        orden + [str(a) for a in argumentos], cwd=RAIZ, env=entorno, capture_output=True, text=True
    )
    assert r.returncode == 0, r.stderr


def correr_c(binario, *argumentos):
    r = subprocess.run(
        [str(binario)] + [str(a) for a in argumentos], cwd=RAIZ, capture_output=True, text=True
    )
    assert r.returncode == 0, r.stderr


def correr_los_dos(binario, carpeta, *argumentos, salidas):
    """Corre Python y C con los mismos argumentos; cada salida pedida (--dump-acc,
    --energy, --timing) va a carpeta/py_<nombre> y carpeta/c_<nombre>. Devuelve las rutas."""
    rutas = {}
    for lado, correr in (("py", correr_python), ("c", lambda *a: correr_c(binario, *a))):
        extra = []
        for opcion, nombre in salidas.items():
            rutas[(lado, opcion)] = carpeta / f"{lado}_{nombre}"
            extra += [opcion, rutas[(lado, opcion)]]
        correr("--input", GOLDEN, "--eps", EPS, *argumentos, *extra)
    return rutas


# ---- X1: --dump-acc del paso 0 ----


@pytest.mark.parametrize("theta", [0.0, 0.5])
def test_x1_dump_acc(theta, secuencial_c, tmp_path):
    rutas = correr_los_dos(
        secuencial_c, tmp_path, "--steps", 0, "--theta", theta, salidas={"--dump-acc": "acc.bin"}
    )
    py = np.fromfile(rutas[("py", "--dump-acc")], dtype=np.float64).reshape(-1, 3)
    c = np.fromfile(rutas[("c", "--dump-acc")], dtype=np.float64).reshape(-1, 3)
    assert py.shape == c.shape == (2000, 3)
    err = maximo(errores(py, c))
    iguales = int(np.sum(np.all(py == c, axis=1)))
    print(f"X1: θ = {theta}: error relativo máximo {err:.3e}, {iguales}/2000 filas iguales")
    assert err <= 1e-14


# ---- X2: energía de 100 pasos ----


def diferencia_relativa(a, b):
    """|a − b| / |b| elemento a elemento; 0 si los dos son 0 (la cinética del paso 0)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        d = np.abs(a - b) / np.abs(b)
    return np.where(a == b, 0.0, d)


def test_x2_energia(secuencial_c, tmp_path):
    rutas = correr_los_dos(
        secuencial_c, tmp_path, "--steps", 100, "--theta", 0.5, salidas={"--energy": "e.csv"}
    )
    py = np.loadtxt(rutas[("py", "--energy")], delimiter=",", skiprows=1)
    c = np.loadtxt(rutas[("c", "--energy")], delimiter=",", skiprows=1)
    assert py.shape == c.shape == (101, 4)
    assert np.array_equal(py[:, 0], c[:, 0]), "los mismos pasos"
    d = diferencia_relativa(py[:, 1:], c[:, 1:])
    peor = float(d.max())
    paso, col = np.unravel_index(int(d.argmax()), d.shape)
    nombre = ("cinetica", "potencial", "total")[col]
    print(f"X2: diferencia relativa máxima {peor:.3e} (paso {paso}, {nombre})")
    assert peor <= 1e-10


# ---- X3: CSV de tiempos ----


def test_x3_tiempos(secuencial_c, tmp_path):
    rutas = correr_los_dos(
        secuencial_c, tmp_path, "--steps", 5, "--equipo", "prueba", salidas={"--timing": "t.csv"}
    )
    py = rutas[("py", "--timing")].read_text().splitlines()
    c = rutas[("c", "--timing")].read_text().splitlines()
    print(f"X3: {len(py) - 1} filas en Python y {len(c) - 1} en C")
    assert py[0] == c[0] == "version,equipo,N,p,theta,paso,fase,segundos"
    assert len(py) == len(c) == 1 + 6 * 5
    # Todo menos los segundos es igual, fila por fila.
    assert [f.rsplit(",", 1)[0] for f in py] == [f.rsplit(",", 1)[0] for f in c]


# ---- X4: verifica.py sobre la salida de Python ----


@pytest.mark.parametrize("theta", [0.0, 0.5])
def test_x4_verifica(theta, tmp_path):
    acc, energia = tmp_path / "acc.bin", tmp_path / "energia.csv"
    correr_python(
        "--input", GOLDEN, "--eps", EPS, "--theta", theta, "--dump-acc", acc, "--energy", energia
    )
    r = subprocess.run(
        [sys.executable, "tools/verifica.py", "--input", str(GOLDEN), "--acc", str(acc)]
        + ["--eps", str(EPS), "--theta", str(theta), "--energy", str(energia)],
        cwd=RAIZ,
        capture_output=True,
        text=True,
    )
    print(f"X4: θ = {theta}\n{r.stdout}")
    assert r.returncode == 0, r.stdout + r.stderr
