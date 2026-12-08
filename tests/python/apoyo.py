"""Apoyo común de las pruebas del árbol, las fuerzas y el árbol esencial.

Equivale a c/tests/apoyo/ (generadores y estadística): no es dominio ni se mide.
Las partículas se generan aquí, sin io, y se ordenan con caja_raiz, claves_morton,
ordenar_por_clave y permutar, como lo hará ordenar() en la versión secuencial.

Los generadores usan np.random.default_rng y no el splitmix64 de C: estas pruebas
no se comparan valor a valor con C (eso lo hacen C1 y C2 sobre el golden).
Cada uno devuelve (pos, m, claves, caja, perm): pos N×3 y m ya en orden Morton,
claves ordenadas, la caja raíz y perm (perm[k] = fila original de k).

Al final están las utilidades de la LET con procesos simulados (vista, construir,
let_obtener, let_armar y simular_combinado): las usan test_esencial.py (E2–E7) y
tools/medir_let.py, que no las copian.
"""

import time

import numpy as np

from gravitree.dominio.arbol import (
    FILA_CM_X,
    FILA_CM_Y,
    FILA_CM_Z,
    FILA_CUENTA,
    FILA_INICIO,
    FILA_MASA,
    arbol_construir,
    arbol_crear,
)
from gravitree.dominio.caja import caja_raiz
from gravitree.dominio.esencial import caja_ajustada, celdas_para_caja
from gravitree.dominio.fuerzas import acc_indices
from gravitree.dominio.morton import claves_morton
from gravitree.dominio.orden import ordenar_por_clave, permutar

VACIO = np.zeros(0, dtype=np.int64)  # cap = 0: celdas_para_caja solo cuenta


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


# ---- LET con procesos simulados (sin MPI) ----


def vista(datos, desde, hasta):
    """(pos, m, claves, caja) de las partículas [desde, hasta), sin copiar: rebanadas de
    los arreglos globales, con la caja global. Sus índices van de 0 a hasta − desde."""
    pos, m, claves, caja, _ = datos
    return pos[desde:hasta], m[desde:hasta], claves[desde:hasta], caja


def construir(v):
    pos, m, claves, caja = v
    return arbol_construir(arbol_crear(len(m)), pos, m, claves, caja)


def let_obtener(arbol, caja, theta):
    """La LET en las dos pasadas: primero cuenta, después reserva y escribe."""
    nc, nh = celdas_para_caja(arbol, caja, theta, VACIO, VACIO)
    celdas = np.empty(nc, dtype=np.int64)
    hojas = np.empty(nh, dtype=np.int64)
    nc2, nh2 = celdas_para_caja(arbol, caja, theta, celdas, hojas)
    assert (nc2, nh2) == (nc, nh), "la 2ª pasada debe coincidir"
    return celdas, hojas


def let_armar(celdas, hojas, arbol, vr):
    """Pseudopartículas de la LET de r: (masa, cm) de cada celda y las partículas de
    cada hoja. Devuelve (m, pos)."""
    enteros, reales, *_ = arbol
    pos_r, m_r = vr[0], vr[1]
    m = [reales[FILA_MASA, celdas]]
    pos = [
        np.stack(
            [reales[FILA_CM_X, celdas], reales[FILA_CM_Y, celdas], reales[FILA_CM_Z, celdas]],
            axis=1,
        )
    ]
    for h in hojas:
        ini, fin = enteros[FILA_INICIO, h], enteros[FILA_INICIO, h] + enteros[FILA_CUENTA, h]
        m.append(m_r[ini:fin])
        pos.append(pos_r[ini:fin])
    return np.concatenate(m), np.concatenate(pos)


def simular_combinado(datos, theta, p, eps, tiempos=None):
    """Aceleraciones de p procesos simulados con el árbol combinado de v2 (decisión d).

    Tramo k = [N·k/p, N·(k+1)/p). Por cada k: la LET de cada r != k para la caja ajustada
    de k; el arreglo combinado (las n_k locales primero y después la LET, en el orden de
    r), ordenado por clave con la caja GLOBAL; su árbol; y acc_indices sobre las
    posiciones de las locales en ese arreglo.

    Devuelve (acc N×3, interacciones por partícula, |LET| por proceso, n_k + |LET| por
    proceso), acc e interacciones en el orden de datos. Si tiempos es una lista, le agrega
    los segundos de acc_indices de cada proceso (los usa tools/medir_let.py).
    """
    pos, m, _, caja, _ = datos
    n = len(m)
    c = [n * k // p for k in range(p + 1)]
    vistas = [vista(datos, c[k], c[k + 1]) for k in range(p)]
    arboles = [construir(v) for v in vistas]
    acc = np.zeros((n, 3))
    inter = np.zeros(n, dtype=np.int64)
    n_comb = np.zeros(p, dtype=np.int64)
    for k in range(p):
        d, h = c[k], c[k + 1]
        caja_k = caja_ajustada(pos, d, h)
        partes_m, partes_pos = [m[d:h]], [pos[d:h]]
        for r in range(p):
            if r != k:
                celdas, hojas = let_obtener(arboles[r], caja_k, theta)
                m_p, pos_p = let_armar(celdas, hojas, arboles[r], vistas[r])
                partes_m.append(m_p)
                partes_pos.append(pos_p)
        m_c = np.concatenate(partes_m)
        pos_c = np.concatenate(partes_pos)
        nc = len(m_c)
        claves = np.zeros(nc, dtype=np.uint64)
        claves_morton(pos_c, caja, 0, nc, claves)
        perm = ordenar_por_clave(claves)
        pos_o = np.empty_like(pos_c)
        m_o = np.empty_like(m_c)
        permutar(pos_c, perm, 0, nc, pos_o)
        permutar(m_c, perm, 0, nc, m_o)
        arbol = arbol_construir(arbol_crear(nc), pos_o, m_o, claves[perm], caja)
        donde = np.empty(nc, dtype=np.int64)  # donde[j] = posición de la fila j ya ordenada
        donde[perm] = np.arange(nc)
        locales = donde[: h - d]
        acc_c = np.zeros((nc, 3))
        inter_c = np.zeros(nc, dtype=np.int64)
        t0 = time.perf_counter()
        acc_indices(arbol, pos_o, m_o, locales, 0, h - d, theta, eps, acc_c, inter_c)
        if tiempos is not None:
            tiempos.append(time.perf_counter() - t0)
        acc[d:h] = acc_c[locales]
        inter[d:h] = inter_c[locales]
        n_comb[k] = nc
    return acc, inter, n_comb - np.diff(c), n_comb
