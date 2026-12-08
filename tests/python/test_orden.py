"""Pruebas de dominio/orden.py: las de c/tests/test_dominio.c y perm contra C."""

import numpy as np

from gravitree.dominio.caja import caja_raiz
from gravitree.dominio.morton import claves_morton
from gravitree.dominio.orden import ordenar_por_clave, permutar


def test_ordenar_por_clave_es_estable():
    perm = ordenar_por_clave(np.array([5, 3, 5, 1], dtype=np.uint64))
    assert list(perm) == [3, 1, 0, 2]
    assert perm.dtype == np.int64


def test_ordenar_por_clave_desempata_por_indice_menor():
    # Muchas claves repetidas: el resultado es el orden por (clave, índice), como el qsort de C.
    estado = np.random.default_rng(42)
    claves = estado.integers(0, 50, size=10_000).astype(np.uint64)
    esperado = sorted(range(len(claves)), key=lambda i: (int(claves[i]), i))
    assert list(ordenar_por_clave(claves)) == esperado


def test_ordenar_claves_de_63_bits():
    # Claves por encima de 2^62: no deben pasar por float ni por enteros con signo.
    claves = np.array([2**63 - 1, 2**62 + 1, 2**62, 0], dtype=np.uint64)
    assert list(ordenar_por_clave(claves)) == [3, 2, 1, 0]


def test_permutar():
    destino = np.zeros(3)
    permutar(np.array([10.0, 20.0, 30.0]), np.array([2, 0, 1]), 0, 3, destino)
    assert list(destino) == [30.0, 10.0, 20.0]  # destino[k] = origen[perm[k]]


def test_permutar_filas_de_pos_y_por_rangos():
    origen = np.arange(15, dtype=np.float64).reshape(5, 3)
    perm = np.array([4, 2, 0, 3, 1])
    destino = np.full_like(origen, -1.0)
    permutar(origen, perm, 1, 3, destino)
    assert np.all(destino[[0, 3, 4]] == -1.0)  # fuera del rango no se toca
    permutar(origen, perm, 0, 1, destino)
    permutar(origen, perm, 3, 5, destino)
    assert np.array_equal(destino, origen[perm])


def test_perm_igual_a_c_bit_a_bit(pos_golden, referencia_c):
    _, perm_c, claves_c = referencia_c
    caja = caja_raiz(pos_golden)
    claves = np.zeros(len(pos_golden), dtype=np.uint64)
    claves_morton(pos_golden, caja, 0, len(pos_golden), claves)
    perm = ordenar_por_clave(claves)
    assert len(perm_c) == len(perm) == 2000
    coinciden = int(np.sum(perm == perm_c))
    print(f"contra C: {coinciden}/2000 posiciones de perm iguales")
    assert coinciden == 2000
    assert np.array_equal(claves[perm], claves_c)
