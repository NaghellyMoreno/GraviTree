"""Pruebas de dominio/prefijas.py: las de c/tests/test_prefijas.c (P1, P2 y P3)."""

import numpy as np
import pytest

from gravitree.dominio.caja import caja_raiz
from gravitree.dominio.prefijas import (
    prefijas_calcular,
    prefijas_crear,
    prefijas_desplazar,
    prefijas_preparar,
    prefijas_rango,
    prefijas_scan_bloque,
    prefijas_terminos,
)

B = 64  # tamaño de bloque con el que la prueba imita una versión paralela


def particulas_azar(n, semilla):
    """Posiciones en [0, 1)^3 y masas en (0,5; 1,5], con su caja raíz."""
    rng = np.random.default_rng(semilla)
    pos = rng.random((n, 3))
    m = 1.5 - rng.random(n)
    return pos, m, caja_raiz(pos)


def prefijas_por_bloques(pos, m, caja, b):
    """Lo que hará una versión paralela, en secuencia: términos y scan por bloques de b,
    suma exclusiva de los totales y desplazamiento."""
    n = len(m)
    pre = prefijas_crear(n)
    centro = prefijas_preparar(pre, caja)
    bloques = [(d, min(d + b, n)) for d in range(0, n, b)]
    totales = []
    for desde, hasta in bloques:
        prefijas_terminos(pre, centro, pos, m, desde, hasta)
        totales.append(prefijas_scan_bloque(pre, desde, hasta))
    base = np.zeros(4)
    for (desde, hasta), total in zip(bloques, totales, strict=True):
        prefijas_desplazar(pre, desde, hasta, base)
        base = base + total
    return pre, centro


# ---- P1: valores a mano ----


def test_p1_n1():
    pos = np.array([[1.0, 2.0, 3.0]])
    m = np.array([2.0])
    # un punto: esquina en él y lado 1, centro (1,5; 2,5; 3,5); cada momento es 2·(−0,5)
    pre, centro = prefijas_calcular(pos, m, caja_raiz(pos))
    assert centro == (1.5, 2.5, 3.5)
    assert pre.shape == (4, 2) and pre.dtype == np.float64
    assert list(pre[:, 0]) == [0.0, 0.0, 0.0, 0.0]
    assert list(pre[:, 1]) == [2.0, -1.0, -1.0, -1.0]


def test_p1_n5():
    i = np.arange(5, dtype=np.float64)
    pos = np.stack([i, 4 - i, np.full(5, 2.0)], axis=1)
    m = i + 1
    # caja fija, centro (2, 2, 2): los valores son enteros y exactos
    pre, centro = prefijas_calcular(pos, m, (0.0, 0.0, 0.0, 4.0))
    assert centro == (2.0, 2.0, 2.0)
    # términos m·(x−2): −2 −2 0 4 10; m·(y−2): 2 2 0 −4 −10; m·(z−2): 0
    assert list(pre[0]) == [0, 1, 3, 6, 10, 15]
    assert list(pre[1]) == [0, -2, -4, -4, 0, 10]
    assert list(pre[2]) == [0, 2, 4, 4, 0, -10]
    assert list(pre[3]) == [0, 0, 0, 0, 0, 0]


# ---- P2: por bloques contra el secuencial ----


@pytest.mark.parametrize("n", [1, B - 1, B, B + 1, 3 * B + 7, 1000])
@pytest.mark.parametrize("b", [1, 7, B])
def test_p2_por_bloques_igual_al_secuencial_bit_a_bit(n, b):
    # Valores exactos (posiciones enteras, masas enteras, centro entero): las
    # sumas no redondean y el resultado no depende de cómo se parta en bloques.
    rng = np.random.default_rng(n)
    pos = rng.integers(0, 64, size=(n, 3)).astype(np.float64)
    m = rng.integers(1, 9, size=n).astype(np.float64)
    caja = (0.0, 0.0, 0.0, 64.0)
    secuencial, centro_s = prefijas_calcular(pos, m, caja)
    bloques, centro_b = prefijas_por_bloques(pos, m, caja, b)
    assert centro_b == centro_s == (32.0, 32.0, 32.0)
    assert np.array_equal(bloques, secuencial)


@pytest.mark.parametrize("n", [1, B - 1, B, B + 1, 3 * B + 7])
def test_p2_reales_al_azar_contra_bucle_directo(n):
    # Como P2 en C: reales cualesquiera, error relativo a Σ|términos| <= 1e-14.
    pos, m, caja = particulas_azar(n, 42 + n)
    pre, centro = prefijas_por_bloques(pos, m, caja, B)
    assert centro == tuple(caja[c] + caja[3] / 2 for c in range(3))
    terminos = np.stack([m, *(m * (pos[:, c] - centro[c]) for c in range(3))])
    for c in range(4):
        acum = np.concatenate([[0.0], np.cumsum(terminos[c])])
        escala = max(np.sum(np.abs(terminos[c])), 1e-300)
        assert np.max(np.abs(pre[c] - acum)) / escala <= 1e-14


def test_terminos_relativos_al_centro_de_la_caja():
    pos, m, caja = particulas_azar(100, 3)
    pre, centro = prefijas_calcular(pos, m, caja)
    assert pre[0, 0] == pre[1, 0] == pre[2, 0] == pre[3, 0] == 0.0
    assert np.array_equal(np.diff(pre[1])[:1], m[:1] * (pos[:1, 0] - centro[0]))


# ---- P3: consulta por rango contra suma directa ----


def test_p3_rango_contra_suma_directa():
    n, rangos = 5000, 1000
    pos, m, caja = particulas_azar(n, 7)
    pre, centro = prefijas_calcular(pos, m, caja)
    rng = np.random.default_rng(123)
    peor_masa = peor_cm = 0.0
    for _ in range(rangos):
        a, b = rng.integers(0, n, size=2)
        i0, i1 = int(min(a, b)), int(max(a, b)) + 1  # al menos una partícula
        masa_d = np.sum(m[i0:i1])
        cm_d = np.sum(m[i0:i1, None] * pos[i0:i1], axis=0) / masa_d
        masa, cm = prefijas_rango(pre, centro, i0, i1)
        peor_masa = max(peor_masa, abs(masa - masa_d))
        peor_cm = max(peor_cm, np.max(np.abs(np.array(cm) - cm_d)))
    print(
        f"P3: máx |Δmasa|/Σm = {peor_masa / m.sum():.2e}, máx |Δcm|/lado = {peor_cm / caja[3]:.2e}"
    )
    assert peor_masa <= 1e-12 * m.sum()
    assert peor_cm <= 1e-10 * caja[3]
