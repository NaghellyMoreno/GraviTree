"""Pruebas de tools/verifica.py (verificación de aceleraciones y energía)."""

import importlib.util
from pathlib import Path

import numpy as np
import pytest

RAIZ = Path(__file__).resolve().parents[2]


def _cargar(nombre):
    """tools/ no es un paquete: se carga el archivo directamente."""
    spec = importlib.util.spec_from_file_location(nombre, RAIZ / "tools" / f"{nombre}.py")
    modulo = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(modulo)
    return modulo


genera = _cargar("genera")
verifica = _cargar("verifica")

EPS = 0.01
N = 300


@pytest.fixture
def caso(tmp_path):
    """Condiciones iniciales uniformes y sus aceleraciones de referencia en disco."""
    pos, vel, m = genera.generar("uniforme", N, 42)
    ic = tmp_path / "ic.txt"
    genera.escribir(ic, pos, vel, m, "prueba")
    ref = verifica.acc_referencia(pos, m, EPS)
    acc = tmp_path / "acc.bin"
    ref.tofile(acc)
    return ic, acc, ref


def _correr(ic, acc, theta, *extra):
    argv = ["--input", str(ic), "--acc", str(acc), "--eps", str(EPS), "--theta", str(theta)]
    return verifica.main(argv + list(extra))


def _energia_csv(ruta, deriva, pasos=100, e0=-0.25):
    """CSV paso,cinetica,potencial,total cuya total se aleja de E0 hasta `deriva`."""
    with open(ruta, "w") as f:
        f.write("paso,cinetica,potencial,total\n")
        for paso in range(pasos + 1):
            total = e0 * (1.0 + deriva * paso / pasos)
            cinetica = 0.1
            f.write(f"{paso},{cinetica!r},{total - cinetica!r},{total!r}\n")


def test_v1_referencia_contra_si_misma_pasa(caso):
    ic, acc, _ = caso
    assert _correr(ic, acc, 0) == 0


def test_v2_perturbacion_1e6_falla_con_theta_0_y_pasa_con_theta_05(caso, tmp_path):
    ic, _, ref = caso
    perturbada = ref.copy()
    perturbada[17] *= 1.0 + 1e-6
    acc = tmp_path / "perturbada.bin"
    perturbada.tofile(acc)
    assert _correr(ic, acc, 0) == 1
    assert _correr(ic, acc, 0.5) == 0


def test_v3_filas_permutadas_fallan(caso, tmp_path):
    """Simula olvidar perm: las aceleraciones quedan en otro orden."""
    ic, _, ref = caso
    acc = tmp_path / "permutada.bin"
    ref[::-1].copy().tofile(acc)
    assert _correr(ic, acc, 0) == 1
    assert _correr(ic, acc, 0.5) == 1


def test_v4_tamano_incorrecto_da_error_claro(caso, tmp_path, capsys):
    ic, _, ref = caso
    acc = tmp_path / "corta.bin"
    ref[:-1].tofile(acc)
    assert _correr(ic, acc, 0) == 2
    mensaje = capsys.readouterr().err
    assert str(N * 3 * 8) in mensaje  # bytes esperados
    assert str((N - 1) * 3 * 8) in mensaje  # bytes encontrados


def test_v5_deriva_de_energia(caso, tmp_path):
    ic, acc, _ = caso
    mala = tmp_path / "mala.csv"
    buena = tmp_path / "buena.csv"
    _energia_csv(mala, 2e-3)
    _energia_csv(buena, 5e-4)
    assert _correr(ic, acc, 0, "--energy", str(mala)) == 1
    assert _correr(ic, acc, 0, "--energy", str(buena)) == 0


def test_v6_dos_cuerpos_igual_a_la_formula():
    # m = 1 en el origen y m = 2 en (1, 0, 0): a_0 = +2/(1 + ε²)^(3/2) x̂, a_1 = −1/(1 + ε²)^(3/2) x̂.
    pos = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]])
    m = np.array([1.0, 2.0])
    k = 1.0 / (1.0 + EPS**2) ** 1.5
    esperado = np.array([[2.0 * k, 0.0, 0.0], [-1.0 * k, 0.0, 0.0]])
    np.testing.assert_allclose(verifica.acc_referencia(pos, m, EPS), esperado, rtol=1e-15)


def test_v7_por_bloques_igual_que_de_una_vez():
    """El tamaño de bloque solo cambia la memoria, no el resultado."""
    pos, _, m = genera.generar("cumulos", 257, 3)
    de_una_vez = verifica.acc_referencia(pos, m, EPS, bloque=257)
    for bloque in (1, 7, 64):
        assert np.array_equal(verifica.acc_referencia(pos, m, EPS, bloque=bloque), de_una_vez)
