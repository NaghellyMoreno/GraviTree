"""T4: cada ejecutable de C sobre el golden pasa tools/verifica.py, de punta a punta.

Una sola prueba para todas las versiones de C (secuencial, v3 OpenMP y v4 pthreads),
parametrizada por binario y θ. Cada binario sale de su objetivo de make (binario_c de
conftest.py), que solo recompila si algo cambió; sin make, o si no compila (por ejemplo,
porque falta OMPCC para v3), la prueba se salta con el motivo.

Cada corrida usa los valores por defecto del contrato (100 pasos, dt = 0,001), --dump-acc
y --energy, con -p 4 en las paralelas y -p 1 en la secuencial. verifica.py revisa las
aceleraciones del paso 0 contra la suma directa y la conservación de la energía.
"""

import subprocess
import sys

import pytest
from conftest import GOLDEN, RAIZ, binario_c

EPS = 0.01

VERSIONES = [
    ("build/cc/gravitree_secuencial", 1),
    ("build/omp/gravitree_openmp", 4),
    ("build/pthreads/gravitree_pthreads", 4),
]


@pytest.mark.parametrize("theta", [0.0, 0.5])
@pytest.mark.parametrize("objetivo,p", VERSIONES, ids=lambda v: str(v).rsplit("_", 1)[-1])
def test_t4_verifica(objetivo, p, theta, tmp_path):
    binario = binario_c(objetivo)
    acc, energia = tmp_path / "acc.bin", tmp_path / "energia.csv"
    r = subprocess.run(
        [str(binario), "--input", str(GOLDEN), "--eps", str(EPS), "--theta", str(theta)]
        + ["-p", str(p), "--dump-acc", str(acc), "--energy", str(energia)],
        cwd=RAIZ,
        capture_output=True,
        text=True,
    )
    assert r.returncode == 0, r.stderr
    r = subprocess.run(
        [sys.executable, "tools/verifica.py", "--input", str(GOLDEN), "--acc", str(acc)]
        + ["--eps", str(EPS), "--theta", str(theta), "--energy", str(energia)],
        cwd=RAIZ,
        capture_output=True,
        text=True,
    )
    print(f"T4: {objetivo}, p = {p}, θ = {theta}\n{r.stdout}")
    assert r.returncode == 0, r.stdout + r.stderr
