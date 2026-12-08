"""morton: claves Morton (curva Z) de 63 bits, 21 por eje. Traducción de c/src/dominio/morton.c.

Capa 1 (dominio): sin E/S ni paralelismo. Ver docs/ALGORITMO.md, `morton`.

Numba: si una operación mezcla uint64 con un entero con signo, Numba la
promueve a float64 y se pierden bits. Por eso todo lo que toca la clave se
convierte antes a np.uint64, incluidos los desplazamientos.
"""

import numpy as np
from numba import njit

MORTON_BITS = 21  # bits por eje; la clave usa 3 * 21 = 63 bits


@njit(cache=True)
def expandir_bits(v):
    """Bit b de v pasa al bit 3b del resultado (b = 0..20); los bits sobre el 21 se ignoran."""
    v = np.uint64(v)
    r = np.uint64(0)
    uno = np.uint64(1)
    for b in range(MORTON_BITS):
        bit = (v >> np.uint64(b)) & uno
        r |= bit << np.uint64(3 * b)
    return r


@njit(cache=True)
def coordenada_entera(valor, minimo, lado):
    """Celda de 21 bits de valor en [minimo, minimo + lado]; el borde y el redondeo se recortan."""
    celdas = float(1 << MORTON_BITS)  # 2^21
    t = (valor - minimo) / lado * celdas
    if t < 0.0:
        return np.uint64(0)
    if t >= celdas:
        return np.uint64((1 << MORTON_BITS) - 1)
    return np.uint64(t)  # trunca, como el (uint32_t) de C: t >= 0


@njit(cache=True)
def claves_morton(pos, caja, desde, hasta, claves):
    """claves[i] = clave Morton de la partícula i, para i en [desde, hasta).

    pos es N×3, caja la tupla de caja_raiz y claves un arreglo uint64 de N que
    escribe quien llama (así los trozos de una versión paralela van al mismo arreglo).
    Bit 3k = bit k de x, 3k+1 = de y, 3k+2 = de z.
    """
    min_x, min_y, min_z, lado = caja
    for i in range(desde, hasta):
        ix = coordenada_entera(pos[i, 0], min_x, lado)
        iy = coordenada_entera(pos[i, 1], min_y, lado)
        iz = coordenada_entera(pos[i, 2], min_z, lado)
        claves[i] = (
            expandir_bits(ix)
            | (expandir_bits(iy) << np.uint64(1))
            | (expandir_bits(iz) << np.uint64(2))
        )
