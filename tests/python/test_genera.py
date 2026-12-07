"""Pruebas de tools/genera.py (condiciones iniciales)."""

import importlib.util
from pathlib import Path

import numpy as np
import pytest

RAIZ = Path(__file__).resolve().parents[2]

# tools/ no es un paquete: se carga el archivo directamente.
_spec = importlib.util.spec_from_file_location("genera", RAIZ / "tools" / "genera.py")
genera = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(genera)

DISTRIBUCIONES = ["uniforme", "cumulos", "concentrado"]


@pytest.mark.parametrize("dist", DISTRIBUCIONES)
def test_formas_y_tipos(dist):
    pos, vel, m = genera.generar(dist, 101, 42)
    assert pos.shape == (101, 3) and vel.shape == (101, 3) and m.shape == (101,)
    assert pos.dtype == vel.dtype == m.dtype == np.float64


@pytest.mark.parametrize("dist", DISTRIBUCIONES)
def test_masas_positivas_y_total_uno(dist):
    _, _, m = genera.generar(dist, 500, 42)
    assert np.all(m > 0)
    assert m.sum() == pytest.approx(1.0, abs=1e-12)


@pytest.mark.parametrize("dist", DISTRIBUCIONES)
def test_misma_semilla_mismo_resultado(dist):
    a = genera.generar(dist, 300, 7)
    b = genera.generar(dist, 300, 7)
    for x, y in zip(a, b, strict=True):
        assert np.array_equal(x, y)


@pytest.mark.parametrize("dist", DISTRIBUCIONES)
def test_otra_semilla_otro_resultado(dist):
    pos_a, _, _ = genera.generar(dist, 300, 7)
    pos_b, _, _ = genera.generar(dist, 300, 8)
    assert not np.array_equal(pos_a, pos_b)


def test_uniforme_en_cubo_unitario_y_en_reposo():
    pos, vel, _ = genera.generar("uniforme", 2000, 42)
    # Cubo unitario [0, 1)^3, como dice el enunciado.
    assert np.all(pos >= 0.0) and np.all(pos < 1.0)
    # Llena el cubo en cada eje (no queda en un trozo de él).
    assert np.all(pos.min(axis=0) < 0.05) and np.all(pos.max(axis=0) > 0.95)
    assert np.all(vel == 0.0)


def test_cumulos_separados_y_acercandose():
    n = 2001  # impar: un cúmulo tiene una partícula más
    pos, vel, _ = genera.generar("cumulos", n, 42)
    izq, der = slice(0, n // 2), slice(n // 2, n)
    assert np.median(pos[izq, 0]) < 0 < np.median(pos[der, 0])
    assert np.mean(vel[izq, 0]) > 0 > np.mean(vel[der, 0])


def test_concentrado_mas_compacto_que_uniforme():
    pos_c, _, _ = genera.generar("concentrado", 2000, 42)
    pos_u, _, _ = genera.generar("uniforme", 2000, 42)
    # Distancia al centro de cada distribución: el cubo uniforme no está centrado en 0.
    r_c = np.median(np.linalg.norm(pos_c - pos_c.mean(axis=0), axis=1))
    r_u = np.median(np.linalg.norm(pos_u - pos_u.mean(axis=0), axis=1))
    assert r_c < r_u / 5


def test_distribucion_desconocida():
    with pytest.raises(ValueError):
        genera.generar("espiral", 10, 42)


def test_escribir_ida_y_vuelta_exacta(tmp_path):
    pos, vel, m = genera.generar("cumulos", 50, 42)
    ruta = tmp_path / "ic.txt"
    genera.escribir(ruta, pos, vel, m, "prueba")
    texto = ruta.read_text().splitlines()
    assert texto[0].startswith("#")
    datos = np.loadtxt(ruta, comments="#")
    assert datos.shape == (50, 7)
    # %.17g reproduce exactamente cada float64.
    assert np.array_equal(datos[:, 0:3], pos)
    assert np.array_equal(datos[:, 3:6], vel)
    assert np.array_equal(datos[:, 6], m)


def test_main_escribe_el_archivo(tmp_path):
    ruta = tmp_path / "ic.txt"
    genera.main(["--dist", "uniforme", "-n", "20", "--seed", "3", "--output", str(ruta)])
    datos = np.loadtxt(ruta, comments="#")
    assert datos.shape == (20, 7)


def test_golden_ic_2000():
    ruta = RAIZ / "tests" / "golden" / "ic_2000.txt"
    datos = np.loadtxt(ruta, comments="#")
    assert datos.shape == (2000, 7)
    assert datos[:, 6].sum() == pytest.approx(1.0, abs=1e-12)
