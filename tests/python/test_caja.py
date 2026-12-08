"""Pruebas de dominio/caja.py: las mismas de test_caja_* en c/tests/test_dominio.c."""

import numpy as np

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
