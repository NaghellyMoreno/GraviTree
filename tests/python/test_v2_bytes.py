"""MPI7: --medir-bytes de v2 MPI (docs/ALGORITMO.md, «Parámetros propios» y «Plan de
paralelización de v2», decisión i).

Con la opción, cada proceso imprime al cerrar una línea en stderr:
<proceso>,medir_bytes,n_local,<n>,bytes_let,<b>,bytes_arboles_remotos,<B>,razon,<b/B>,
bytes_migracion,<m>. Uniforme (N = 20 000, -p 4, 3 pasos), con el script mpi_bytes.py:
4 líneas, razon < 1, bytes_let > 0 e igual a lo que los demás le empacaron. Plummer: solo
se imprime. Sin la opción no sale ninguna línea.
"""

import numpy as np
import pytest
from apoyo import generar_plummer, generar_uniforme
from conftest import GOLDEN
from mpi_apoyo import calentar_numba, lanzar  # noqa: F401 (calentar_numba: fixture)
from test_v2_mpi import V2, correr_v2

pytestmark = pytest.mark.usefixtures("calentar_numba")

N_MPI7 = 20_000
PROCESOS = 4
BYTES_LET = 32  # x, y, z y masa en float64


def lineas_bytes(stderr):
    """{proceso: {campo: valor}} de las líneas de --medir-bytes, y las líneas ordenadas."""
    lineas = sorted(x for x in stderr.splitlines() if ",medir_bytes," in x)
    datos = {}
    for linea in lineas:
        partes = linea.split(",")
        datos[int(partes[0])] = {partes[i]: float(partes[i + 1]) for i in range(2, 12, 2)}
    return datos, lineas


def entrada(ruta, pos, m):
    """En texto, con las filas barajadas (los generadores devuelven el orden Morton, y así
    el primer reparto ya sería el tramo de cada proceso: no migraría nada)."""
    orden = np.random.default_rng(7).permutation(len(m))
    filas = np.hstack([pos[orden], np.zeros((len(m), 3)), m[orden, None]])
    np.savetxt(ruta, filas, fmt="%.17g")
    return ruta


def opciones(ruta):
    return ["--input", str(ruta), "--steps", "3", "-p", str(PROCESOS), "--medir-bytes"]


def test_mpi7_medir_bytes_uniforme(tmp_path):
    ruta = entrada(tmp_path / "uniforme.txt", *generar_uniforme(N_MPI7, 42)[:2])
    empacado = tmp_path / "empacado.npy"
    r = lanzar(PROCESOS, ["tests/python/mpi_bytes.py", str(empacado), *opciones(ruta)])
    assert r.returncode == 0, r.stderr
    datos, lineas = lineas_bytes(r.stderr)
    print("MPI7: uniforme\n" + "\n".join(lineas))
    assert sorted(datos) == list(range(PROCESOS)), "una línea por proceso"
    filas = np.load(empacado)  # filas[q, r]: lo que q empacó para r
    for proceso, d in datos.items():
        assert d["bytes_let"] > 0 and d["razon"] < 1.0
        assert d["razon"] == d["bytes_let"] / d["bytes_arboles_remotos"]
        assert d["bytes_let"] == filas[:, proceso].sum() * BYTES_LET, "lo que le empacaron"
        assert d["bytes_migracion"] > 0, "el primer ordenar migra"
    assert sum(d["n_local"] for d in datos.values()) == N_MPI7


def test_mpi7_medir_bytes_plummer_solo_se_imprime(tmp_path):
    ruta = entrada(tmp_path / "plummer.txt", *generar_plummer(N_MPI7, 42, 0.05, 0.5)[:2])
    r = lanzar(PROCESOS, [*V2, *opciones(ruta)])
    assert r.returncode == 0, r.stderr
    datos, lineas = lineas_bytes(r.stderr)
    print("MPI7: Plummer\n" + "\n".join(lineas))
    assert sorted(datos) == list(range(PROCESOS))


def test_mpi7_sin_la_opcion_no_hay_lineas():
    r = correr_v2(2, ["--input", str(GOLDEN), "--steps", "1"])
    assert ",medir_bytes," not in r.stderr
