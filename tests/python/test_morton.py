"""Pruebas de dominio/morton.py: las de c/tests/test_dominio.c y la comparación contra C."""

import numpy as np
import pytest

from gravitree.dominio.caja import caja_raiz
from gravitree.dominio.morton import claves_morton, expandir_bits

CUBO_UNIDAD = (0.0, 0.0, 0.0, 1.0)


def claves_de(pos, caja):
    claves = np.zeros(len(pos), dtype=np.uint64)
    claves_morton(pos, caja, 0, len(pos), claves)
    return claves


# ---- expandir_bits ----


@pytest.mark.parametrize("v, esperado", [(1, 1), (2, 8), (3, 9), (2**21 - 1, 0x1249249249249249)])
def test_expandir_bits(v, esperado):
    assert expandir_bits(v) == esperado


def test_expandir_bits_ignora_los_bits_sobre_el_21():
    assert expandir_bits(1 << 21) == 0
    assert expandir_bits((1 << 21) | 3) == 9


# ---- claves_morton ----


def test_claves_son_uint64():
    pos = np.array([[0.5, 0.5, 0.5]])
    assert claves_de(pos, CUBO_UNIDAD).dtype == np.uint64


def test_curva_z_en_los_8_octantes():
    # x cambia más rápido, luego y, luego z: bit 3k = x, 3k+1 = y, 3k+2 = z.
    k = np.arange(8)
    pos = np.stack([np.where(k & m, 0.75, 0.25) for m in (1, 2, 4)], axis=1)
    claves = claves_de(pos, CUBO_UNIDAD)
    assert np.all(np.diff(claves.astype(np.float64)) > 0)
    assert list(claves >> np.uint64(60)) == list(range(8))


def test_octante_0_antes_que_1_y_borde_superior():
    pos = np.array([[0.4999, 0.4999, 0.4999], [0.5, 0.0, 0.0], [1.0, 1.0, 1.0]])
    claves = claves_de(pos, CUBO_UNIDAD)
    assert claves[0] < claves[1]
    assert claves[2] == np.uint64(2**63 - 1)  # el borde superior da la clave máxima


def test_por_rangos_igual_que_de_una_vez(pos_golden):
    pos = pos_golden
    caja = caja_raiz(pos)
    todo = claves_de(pos, caja)
    trozos = np.zeros(len(pos), dtype=np.uint64)
    p = 3
    for t in range(p):
        claves_morton(pos, caja, t * len(pos) // p, (t + 1) * len(pos) // p, trozos)
    assert np.array_equal(todo, trozos)
    assert np.all(todo < np.uint64(2**63))


def test_rango_no_toca_lo_de_afuera(pos_golden):
    pos = pos_golden
    claves = np.full(len(pos), 7, dtype=np.uint64)
    claves_morton(pos, caja_raiz(pos), 10, 20, claves)
    assert np.all(claves[:10] == 7) and np.all(claves[20:] == 7)


# ---- contra C: la referencia es make claves (fixture referencia_c) ----


def test_claves_iguales_a_c_bit_a_bit(pos_golden, referencia_c):
    caja_c, perm_c, claves_c = referencia_c
    caja = caja_raiz(pos_golden)
    assert caja == caja_c
    claves = claves_de(pos_golden, caja)
    # C imprime las claves ya ordenadas: claves_c[k] = clave de la fila perm_c[k].
    assert len(claves_c) == len(claves) == 2000
    coinciden = int(np.sum(claves[perm_c] == claves_c))
    print(f"contra C: {coinciden}/2000 claves iguales")
    assert coinciden == 2000
