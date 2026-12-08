"""Apoyo común de las pruebas del árbol, las fuerzas y el árbol esencial.

Equivale a c/tests/apoyo/ (generadores y estadística): no es dominio ni se mide.
Las partículas se generan aquí, sin io, y se ordenan con caja_raiz, claves_morton,
ordenar_por_clave y permutar, como lo hará ordenar() en la versión secuencial.

Los generadores usan np.random.default_rng y no el splitmix64 de C: estas pruebas
no se comparan valor a valor con C (eso lo hacen C1 y C2 sobre el golden).
Cada uno devuelve (pos, m, claves, caja, perm): pos N×3 y m ya en orden Morton,
claves ordenadas, la caja raíz y perm (perm[k] = fila original de k).
"""

import numpy as np

from gravitree.dominio.caja import caja_raiz
from gravitree.dominio.morton import claves_morton
from gravitree.dominio.orden import ordenar_por_clave, permutar


def ordenar_particulas(pos, m):
    """Caja, claves y orden Morton: deja (pos, m) listos para arbol_construir."""
    n = len(m)
    caja = caja_raiz(pos)
    claves = np.zeros(n, dtype=np.uint64)
    claves_morton(pos, caja, 0, n, claves)
    perm = ordenar_por_clave(claves)
    pos_o = np.empty_like(pos)
    m_o = np.empty_like(m)
    permutar(pos, perm, 0, n, pos_o)
    permutar(m, perm, 0, n, m_o)
    return pos_o, m_o, claves[perm], caja, perm


def generar_uniforme(n, semilla):
    """Uniformes en [0, 1)³, masa 1/N."""
    rng = np.random.default_rng(semilla)
    return ordenar_particulas(rng.random((n, 3)), np.full(n, 1.0 / n))


def generar_plummer(n, semilla, a, c):
    """Esfera de Plummer de radio de escala a centrada en (c, c, c), masa 1/N.

    Por inversión de la masa acumulada, sin el 1 % exterior, como en C.
    """
    rng = np.random.default_rng(semilla)
    u = rng.uniform(1e-12, 0.99, n)
    r = a / np.sqrt(u ** (-2.0 / 3.0) - 1.0)
    cos_t = 2.0 * rng.random(n) - 1.0
    sin_t = np.sqrt(1.0 - cos_t * cos_t)
    phi = 2.0 * np.pi * rng.random(n)
    pos = np.stack([c + r * sin_t * np.cos(phi), c + r * sin_t * np.sin(phi), c + r * cos_t])
    return ordenar_particulas(np.ascontiguousarray(pos.T), np.full(n, 1.0 / n))


def generar_repetidas(n_unicas, n_grupos, tam, semilla):
    """n_unicas posiciones distintas y n_grupos grupos de tam copias idénticas. Masa 1/N."""
    rng = np.random.default_rng(semilla)
    puntos = rng.random((n_unicas + n_grupos, 3))
    copias = np.concatenate([np.ones(n_unicas, dtype=np.int64), np.full(n_grupos, tam)])
    pos = np.repeat(puntos, copias, axis=0)
    return ordenar_particulas(pos, np.full(len(pos), 1.0 / len(pos)))


def desde_puntos(puntos, masas=None):
    """Partículas dadas a mano; masas 1 si no se dan."""
    pos = np.array(puntos, dtype=np.float64).reshape(-1, 3)
    m = np.ones(len(pos)) if masas is None else np.array(masas, dtype=np.float64)
    return ordenar_particulas(pos, m)


def conjunto(k):
    """Los tres conjuntos de las pruebas de C: (nombre, (pos, m, claves, caja, perm))."""
    if k == 0:
        return "uniforme", generar_uniforme(2000, 42)
    if k == 1:
        return "plummer", generar_plummer(2000, 42, 0.05, 0.5)
    return "R2", generar_repetidas(1000, 200, 5, 43)


def errores(acc, ref):
    """error[i] = |a − ref| / |ref| por partícula (N×3 contra N×3)."""
    return np.linalg.norm(acc - ref, axis=1) / np.linalg.norm(ref, axis=1)


def cuantil(v, q):
    """El elemento en la posición ⌊q·(n−1)⌋ de v ordenado, como el cuantil de C.

    Un NaN se ordena como el mayor (np.sort lo pone al final), para que no se esconda.
    """
    return np.sort(v)[int(q * (len(v) - 1))]


def maximo(v):
    """Máximo de v; un NaN cuenta como infinito."""
    return np.inf if np.any(np.isnan(v)) else float(np.max(v))
