"""Pruebas de dominio/scan.py: las de test_scan en c/tests/test_dominio.c."""

import numpy as np
import pytest

from gravitree.dominio.scan import scan_bloque, scan_desplazar

N = 1000


def scan_por_bloques(entrada, salida, n, p):
    """Lo que hará una versión paralela, en secuencia: bloques, bases y desplazamiento."""
    totales = [scan_bloque(entrada, salida, b * n // p, (b + 1) * n // p) for b in range(p)]
    base = 0.0  # suma prefija exclusiva de los totales
    for b in range(p):
        scan_desplazar(salida, b * n // p, (b + 1) * n // p, base)
        base += totales[b]


def entrada_entera():
    # Enteros: las sumas son exactas en double, así que se puede comparar
    # bit a bit aunque cambie el orden de las sumas (como en C).
    return (np.arange(N) % 7 + 1).astype(np.float64)


def test_scan_bloque_es_la_prefija_inclusiva():
    entrada = entrada_entera()
    salida = np.zeros(N)
    total = scan_bloque(entrada, salida, 0, N)
    assert np.array_equal(salida, np.cumsum(entrada))
    assert total == salida[-1]


def test_suma_en_el_mismo_orden_que_c():
    # Reales al azar: el resultado depende del orden. Un bucle de izquierda a
    # derecha (el de scan.c) y np.cumsum dan lo mismo bit a bit.
    entrada = np.random.default_rng(42).random(N) - 0.5
    salida = np.zeros(N)
    total = scan_bloque(entrada, salida, 0, N)
    acum, esperado = 0.0, np.zeros(N)
    for k in range(N):
        acum += entrada[k]
        esperado[k] = acum
    assert np.array_equal(salida, esperado)
    assert np.array_equal(salida, np.cumsum(entrada))
    assert total == acum


@pytest.mark.parametrize("p", range(1, 17))
def test_por_bloques_igual_al_secuencial(p):
    entrada = entrada_entera()
    secuencial = np.zeros(N)
    scan_bloque(entrada, secuencial, 0, N)
    bloques = np.zeros(N)
    scan_por_bloques(entrada, bloques, N, p)
    assert np.array_equal(bloques, secuencial)


def test_bloque_vacio_devuelve_cero():
    salida = np.full(N, 3.0)
    assert scan_bloque(entrada_entera(), salida, 5, 5) == 0.0
    assert np.all(salida == 3.0)


def test_entrada_y_salida_en_el_mismo_arreglo():
    entrada = entrada_entera()
    en_sitio = entrada.copy()
    scan_bloque(en_sitio, en_sitio, 0, N)
    assert np.array_equal(en_sitio, np.cumsum(entrada))


def test_scan_desplazar_solo_toca_su_rango():
    salida = np.zeros(10)
    scan_desplazar(salida, 2, 5, 1.5)
    assert list(salida) == [0, 0, 1.5, 1.5, 1.5, 0, 0, 0, 0, 0]
