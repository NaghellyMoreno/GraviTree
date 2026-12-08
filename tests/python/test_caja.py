"""Pruebas de dominio/caja.py: las mismas de test_caja_* en c/tests/test_dominio.c, y MPI0."""

import numpy as np
import pytest
from apoyo import conjunto

from gravitree.dominio.caja import caja_raiz


def test_caja_contiene_al_golden(pos_golden):
    pos = pos_golden
    assert pos.shape == (2000, 3)
    min_x, min_y, min_z, lado = caja_raiz(pos)
    esquina = np.array([min_x, min_y, min_z])
    assert np.all(pos >= esquina) and np.all(pos <= esquina + lado)


def test_caja_es_minima_salvo_el_margen(pos_golden):
    pos = pos_golden
    min_x, min_y, min_z, lado = caja_raiz(pos)
    assert (min_x, min_y, min_z) == tuple(pos.min(axis=0))
    extension = np.max(pos.max(axis=0) - pos.min(axis=0))
    assert extension <= lado <= extension * (1.0 + 1e-9)


def test_caja_una_particula_da_lado_uno():
    pos = np.array([[2.0, -3.0, 0.5]])
    assert caja_raiz(pos) == (2.0, -3.0, 0.5, 1.0)


def test_caja_es_tupla_de_cuatro_float():
    caja = caja_raiz(np.array([[0.0, 0.0, 0.0], [1.0, 2.0, 3.0]]))
    assert isinstance(caja, tuple) and len(caja) == 4
    assert all(isinstance(c, float) for c in caja)


# ---- MPI0: la caja global de v2 sale de los 2 puntos extremos ----


def bits(caja):
    """Los 4 float64 de la caja como enteros: compara bit a bit (distingue 0,0 de −0,0)."""
    return np.array(caja, dtype=np.float64).view(np.int64)


@pytest.mark.parametrize("k", [0, 1, 2])
@pytest.mark.parametrize("desplazar", [0.0, -3.75])
def test_mpi0_caja_de_los_extremos(k, desplazar):
    """caja_raiz del punto mínimo y el máximo de cada eje es igual bit a bit a caja_raiz
    de todas: v2 la arma con un Allreduce(MIN) de esos 6 números (decisión b)."""
    pos = conjunto(k)[1][0] + desplazar  # con −3,75 todas las coordenadas son negativas
    extremos = np.stack([pos.min(axis=0), pos.max(axis=0)])
    assert np.array_equal(bits(caja_raiz(extremos)), bits(caja_raiz(pos)))
