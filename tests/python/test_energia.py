"""Pruebas de dominio/energia.py: P1 a P5 de c/tests/test_energia.c.

Conjuntos: uniforme (N = 2000), Plummer (a = 0,05, N = 2000) y R2 (1000 únicas y 200
grupos de 5 repetidas), los de apoyo.py. ε = 0,01 salvo que se diga otra cosa.
"""

import numpy as np
import pytest
from apoyo import conjunto, desde_puntos, generar_uniforme

from gravitree.dominio.arbol import arbol_construir, arbol_crear
from gravitree.dominio.energia import (
    ENERGIA_N_DIRECTA,
    cinetica,
    potencial_bh,
    potencial_directa,
)
from gravitree.dominio.fuerzas import acc_directa

EPS = 0.01


def relativo(a, b):
    """|a − b| / |b|; un NaN, o b = 0 con a != b, da infinito para que no pase ninguna cota."""
    if b == 0.0:
        return 0.0 if a == b else np.inf
    e = abs(a - b) / abs(b)
    return np.inf if np.isnan(e) else e


def construir(pos, m, claves, caja):
    return arbol_construir(arbol_crear(len(m)), pos, m, claves, caja)


def test_energia_n_directa():
    assert ENERGIA_N_DIRECTA == 5000


# ---- P1: dos cuerpos de K2 ----


def test_p1_dos_cuerpos_exactos():
    pos, m, _, _, _ = desde_puntos([[-0.5, 0.0, 0.0], [0.5, 0.0, 0.0]], [0.5, 0.5])
    v = np.zeros((2, 3))
    v[:, 1] = np.where(pos[:, 0] > 0.0, 0.5, -0.5)
    assert cinetica(v, m, 0, 2) == 0.125
    assert potencial_directa(pos, m, 0, 2, 0.0) == -0.25
    e = relativo(potencial_directa(pos, m, 0, 2, 0.01), -0.25 / np.sqrt(1.0 + 1e-4))
    print(f"P1: potencial_directa (ε = 0,01), error {e:.1e}")
    assert e <= 1e-15


def test_p1_mismo_punto():
    # Con ε = 0 no se suma (r = 0); con ε > 0 el término es −m²/ε, finito.
    pos, m, claves, caja, _ = desde_puntos([[0.3, 0.3, 0.3], [0.3, 0.3, 0.3]], [0.5, 0.5])
    arbol = construir(pos, m, claves, caja)
    assert potencial_directa(pos, m, 0, 2, 0.0) == 0.0
    assert potencial_bh(arbol, pos, m, 0, 2, 0.5, 0.0) == 0.0
    assert relativo(potencial_directa(pos, m, 0, 2, 0.01), -0.25 / 0.01) <= 1e-15


# ---- P2 y P3: potencial_bh contra potencial_directa ----


@pytest.mark.parametrize("k", [0, 1, 2])
def test_p2_p3_bh_contra_directa(k):
    nombre, (pos, m, claves, caja, _) = conjunto(k)
    n = len(m)
    arbol = construir(pos, m, claves, caja)
    w_dir = potencial_directa(pos, m, 0, n, EPS)
    w0 = potencial_bh(arbol, pos, m, 0, n, 0.0, EPS)
    w5 = potencial_bh(arbol, pos, m, 0, n, 0.5, EPS)
    e0, e5 = relativo(w0, w_dir), relativo(w5, w_dir)
    print(f"P2/P3: {nombre}: W directa {w_dir:.10f}, W bh {w5:.10f}, θ=0 {e0:.1e}, θ=0,5 {e5:.2e}")
    assert w_dir < 0.0 and e0 <= 1e-12  # P2
    assert e5 < 1e-2  # P3


# ---- P4: suma por rangos ----


def test_p4_suma_por_rangos():
    _, (pos, m, claves, caja, _) = conjunto(0)
    n = len(m)
    rng = np.random.default_rng(7)
    v = rng.random((n, 3)) - 0.5
    arbol = construir(pos, m, claves, caja)
    t = cinetica(v, m, 0, n)
    w = potencial_directa(pos, m, 0, n, EPS)
    b = potencial_bh(arbol, pos, m, 0, n, 0.5, EPS)
    peor = 0.0
    for k in (0, 1, n // 3, n - 1, n):
        et = relativo(cinetica(v, m, 0, k) + cinetica(v, m, k, n), t)
        ew = relativo(
            potencial_directa(pos, m, 0, k, EPS) + potencial_directa(pos, m, k, n, EPS), w
        )
        eb = relativo(
            potencial_bh(arbol, pos, m, 0, k, 0.5, EPS)
            + potencial_bh(arbol, pos, m, k, n, 0.5, EPS),
            b,
        )
        peor = max(peor, et, ew, eb)
    print(f"P4: [0, k) + [k, N) = [0, N), error {peor:.1e}")
    assert t > 0.0 and peor <= 1e-14


# ---- P5: coherencia entre fuerza y potencial ----


def test_p5_derivada_del_potencial_es_la_fuerza():
    # U_i = m_i·φ_i = 2·potencial_directa(i, i+1) reúne todos los pares de i:
    # −∂U_i/∂x_i = m_i·a_i. Derivada centrada con h = 1e-6, relativa a m_i·|a_i|.
    pos, m, _, _, _ = generar_uniforme(20, 11)
    n = len(m)
    acc = np.zeros((n, 3))
    acc_directa(pos, m, 0, n, EPS, acc)
    h = 1e-6
    peor = 0.0
    for i in range(n):
        fuerza = m[i] * acc[i]
        norma = np.linalg.norm(fuerza)
        for c in range(3):
            original = pos[i, c]
            pos[i, c] = original + h
            u_mas = 2.0 * potencial_directa(pos, m, i, i + 1, EPS)
            pos[i, c] = original - h
            u_menos = 2.0 * potencial_directa(pos, m, i, i + 1, EPS)
            pos[i, c] = original
            e = abs(-(u_mas - u_menos) / (2.0 * h) - fuerza[c]) / norma
            if not e <= peor:  # un NaN también entra
                peor = e
    print(f"P5: −∂(m_i·φ_i)/∂x_i = m_i·a_i, error {peor:.1e}")
    assert peor <= 1e-6
