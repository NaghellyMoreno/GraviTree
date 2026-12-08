"""Datos comunes de las pruebas del dominio: el golden y la referencia de C."""

import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

RAIZ = Path(__file__).resolve().parents[2]
GOLDEN = RAIZ / "tests" / "golden" / "ic_2000.txt"
BINARIO = RAIZ / "build" / "imprimir_claves"


def binario_c(objetivo):
    """Ruta del binario de C `objetivo` (relativo a la raíz), siempre a través de make.

    Se llama a make aunque el binario exista: make solo recompila si cambió una fuente
    o un encabezado, así que no cuesta nada y evita comparar contra un binario viejo.
    Si no hay make o la compilación falla, la prueba se salta con el motivo, en vez de
    fallar en silencio.
    """
    if shutil.which("make") is None:
        pytest.skip(f"contra C: no hay make para compilar {objetivo}")
    r = subprocess.run(["make", objetivo], cwd=RAIZ, capture_output=True, text=True)
    if r.returncode != 0:
        pytest.skip(f"contra C: no se pudo compilar {objetivo}\n{r.stderr}")
    ruta = RAIZ / objetivo
    return ruta


@pytest.fixture(scope="session")
def secuencial_c():
    """build/cc/gravitree_secuencial: el ejecutable de C, para comparar su --dump-acc (C1)."""
    return binario_c("build/cc/gravitree_secuencial")


@pytest.fixture(scope="session")
def contar_arbol_c():
    """build/cc/contar_arbol: nodos e interacciones de C (C2)."""
    return binario_c("build/cc/contar_arbol")


@pytest.fixture(scope="session")
def golden():
    """(pos N×3, m) del golden, en el orden del archivo."""
    datos = np.loadtxt(GOLDEN, comments="#")
    return np.ascontiguousarray(datos[:, :3]), np.ascontiguousarray(datos[:, 6])


@pytest.fixture(scope="session")
def pos_golden():
    """x, y, z del golden como matriz N×3 contigua (io todavía no existe en Python)."""
    return np.ascontiguousarray(np.loadtxt(GOLDEN, comments="#")[:, :3])


@pytest.fixture(scope="session")
def referencia_c():
    """(caja, perm, claves ordenadas) de make claves, con las N filas (--todas).

    Si build/imprimir_claves no existe se compila con make; si no hay make o
    compilador, la prueba se salta con el motivo, en vez de fallar en silencio.
    """
    if not BINARIO.exists():
        if shutil.which("make") is None:
            pytest.skip("contra C: no hay make para compilar build/imprimir_claves")
        r = subprocess.run(
            ["make", "build/imprimir_claves"], cwd=RAIZ, capture_output=True, text=True
        )
        if r.returncode != 0:
            pytest.skip(f"contra C: no se pudo compilar build/imprimir_claves\n{r.stderr}")
    r = subprocess.run(
        [str(BINARIO), "--todas", str(GOLDEN)], cwd=RAIZ, capture_output=True, text=True
    )
    assert r.returncode == 0, r.stdout + r.stderr
    lineas = r.stdout.splitlines()
    # "caja: min = (x, y, z), lado = l", en %.17g: vuelve al mismo double.
    caja_txt = lineas[1].replace("caja: min = (", "").replace("), lado = ", ", ")
    caja = tuple(float(s) for s in caja_txt.split(","))
    assert lineas[2] == "k,perm,clave,clave_hex"
    filas = [linea.split(",") for linea in lineas[3:]]
    perm = np.array([int(f[1]) for f in filas], dtype=np.int64)
    claves = np.array([int(f[2]) for f in filas], dtype=np.uint64)
    return caja, perm, claves
