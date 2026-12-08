"""prefijas: sumas prefijas de masa y momentos, en orden Morton. Traducción de prefijas.c.

Capa 1 (dominio): sin E/S ni paralelismo. Ver docs/ALGORITMO.md, `prefijas`.

Sin struct: `pre` es una matriz (4, N+1) de float64 con las filas m, mx, my y
mz, y `centro` es la tupla (cx, cy, cz) del centro de la caja raíz. Son
prefijas EXCLUSIVAS con P[0] = 0:
    pre[0, k] = m_0 + ... + m_{k-1}
    pre[1, k] = m_0·(x_0 − cx) + ...   (igual en y y z)
Los momentos son relativos al centro: términos pequeños y menos cancelación.

Truco de la exclusiva (como en C): los términos de la partícula k se escriben
en P[k+1], y scan_bloque inclusivo sobre la vista pre[c, 1:] deja P exclusiva.

Uso en paralelo: prefijas_preparar; por bloque, prefijas_terminos y
prefijas_scan_bloque; en secuencia, la suma exclusiva de los totales; por
bloque, prefijas_desplazar. La memoria la reserva quien llama, con
prefijas_crear: en Python no hay realloc en el lugar, así que si N crece se
crea otra matriz.
"""

import numpy as np
from numba import njit

from gravitree.dominio.scan import scan_bloque, scan_desplazar


@njit(cache=True)
def prefijas_crear(n_max):
    """Matriz (4, n_max + 1) para las prefijas de hasta n_max partículas."""
    return np.zeros((4, n_max + 1))


@njit(cache=True)
def prefijas_preparar(pre, caja):
    """Pone P[0] = 0 en las cuatro filas y devuelve el centro de la caja (cx, cy, cz)."""
    min_x, min_y, min_z, lado = caja
    for c in range(4):
        pre[c, 0] = 0.0
    return (min_x + lado / 2, min_y + lado / 2, min_z + lado / 2)


@njit(cache=True)
def prefijas_terminos(pre, centro, pos, m, desde, hasta):
    """Escribe en P[k+1] los términos de la partícula k, para k en [desde, hasta)."""
    cx, cy, cz = centro
    for k in range(desde, hasta):
        mk = m[k]
        pre[0, k + 1] = mk
        # relativo al centro: |x − cx| <= lado/2, términos pequeños
        pre[1, k + 1] = mk * (pos[k, 0] - cx)
        pre[2, k + 1] = mk * (pos[k, 1] - cy)
        pre[3, k + 1] = mk * (pos[k, 2] - cz)


@njit(cache=True)
def prefijas_scan_bloque(pre, desde, hasta):
    """Scan inclusivo local de los términos de [desde, hasta). Devuelve los 4 totales."""
    total = np.empty(4)
    for c in range(4):
        fila = pre[c, 1:]  # vista P+1, sin copia: el scan escribe en pre
        total[c] = scan_bloque(fila, fila, desde, hasta)
    return total


@njit(cache=True)
def prefijas_desplazar(pre, desde, hasta, base):
    """Le suma base[c] al bloque [desde, hasta) de cada fila c."""
    for c in range(4):
        scan_desplazar(pre[c, 1:], desde, hasta, base[c])


@njit(cache=True)
def prefijas_calcular(pos, m, caja):
    """Versión secuencial: crear, preparar, términos y un bloque [0, N). Devuelve (pre, centro)."""
    n = m.shape[0]
    pre = prefijas_crear(n)
    centro = prefijas_preparar(pre, caja)
    prefijas_terminos(pre, centro, pos, m, 0, n)
    prefijas_scan_bloque(pre, 0, n)  # un solo bloque: base 0
    return pre, centro


@njit(cache=True)
def prefijas_rango(pre, centro, i0, i1):
    """Masa y centro de masa (tupla) de [i0, i1) en O(1). Requiere i0 < i1 y masa > 0."""
    cx, cy, cz = centro
    masa = pre[0, i1] - pre[0, i0]
    # se vuelve a sumar el centro que se restó en los términos
    cm = (
        cx + (pre[1, i1] - pre[1, i0]) / masa,
        cy + (pre[2, i1] - pre[2, i0]) / masa,
        cz + (pre[3, i1] - pre[3, i0]) / masa,
    )
    return masa, cm
