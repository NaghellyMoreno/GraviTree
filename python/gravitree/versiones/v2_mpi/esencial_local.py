"""esencial_local: el empaque de la LET y el árbol combinado de v2, sin MPI.

Capa 4 (versiones). Ver docs/ALGORITMO.md, «Plan de paralelización de v2», decisión d.
El MotorMPI lo usa en construir_arbol, y E7c lo compara bit a bit con simular_combinado
de tests/python/apoyo.py, la simulación que validó E7.

- let_empacar: para la caja de un proceso remoto, celdas_para_caja en dos pasadas y una
  fila float64 (x, y, z, masa) por celda aceptada (su cm y su masa) y por partícula de
  cada hoja, en el orden de celdas_para_caja (celdas primero y después las hojas), que
  es el de let_armar. Las filas de varios destinos van seguidas en el mismo buffer.
- combinado_armar: las locales primero y después la LET recibida; claves con la caja
  GLOBAL, ordenar_por_clave (estable), permutar y arbol_construir.

Todo el estado va en un objeto Esencial con buffers que solo crecen (al doble, como los
de particulas_locales), para no reservar memoria en cada paso.
"""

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
from gravitree.dominio.esencial import celdas_para_caja
from gravitree.dominio.morton import claves_morton
from gravitree.dominio.orden import ordenar_por_clave, permutar
from gravitree.versiones.v2_mpi.particulas_locales import crecer

COLUMNAS_LET = 4  # x, y, z y masa


class Esencial:
    """Buffers de la LET y del árbol combinado de un proceso."""

    def __init__(self):
        self.celdas = np.empty(0, dtype=np.int64)
        self.hojas = np.empty(0, dtype=np.int64)
        self.envio = np.empty((0, COLUMNAS_LET))  # las LET de todos los destinos, seguidas
        self.pos = np.empty((0, 3))  # el arreglo combinado, antes y después de ordenar
        self.m = np.empty(0)
        self.pos_c = np.empty((0, 3))
        self.m_c = np.empty(0)
        self.claves = np.empty(0, dtype=np.uint64)
        self.claves_c = np.empty(0, dtype=np.uint64)
        self.donde = np.empty(0, dtype=np.int64)
        self.acc = np.empty((0, 3))  # destino de acc_indices
        self.arbol = arbol_crear(1)  # el árbol combinado; crece con arbol_construir


def let_empacar(est, arbol, pos, m, caja, theta, desde):
    """Escribe la LET de arbol (local: pos, m) para la caja remota (CajaEjes) en
    est.envio[desde:desde + k] y devuelve k. Las filas anteriores a desde se conservan."""
    nc, nh = celdas_para_caja(arbol, caja, theta, est.celdas[:0], est.hojas[:0])  # cuenta
    est.celdas = crecer(est.celdas, nc, False)
    est.hojas = crecer(est.hojas, nh, False)
    celdas, hojas = est.celdas[:nc], est.hojas[:nh]
    celdas_para_caja(arbol, caja, theta, celdas, hojas)

    enteros, reales, *_ = arbol
    inicio, cuenta = enteros[FILA_INICIO, hojas], enteros[FILA_CUENTA, hojas]
    # índices de las partículas de cada hoja, en orden: inicio[h], …, inicio[h] + cuenta[h] − 1
    antes = np.cumsum(cuenta) - cuenta
    total = int(cuenta.sum())
    indices = np.repeat(inicio - antes, cuenta) + np.arange(total)

    k = nc + total
    est.envio = crecer(est.envio, desde + k, True)
    filas = est.envio[desde : desde + k]
    filas[:nc, 0] = reales[FILA_CM_X, celdas]
    filas[:nc, 1] = reales[FILA_CM_Y, celdas]
    filas[:nc, 2] = reales[FILA_CM_Z, celdas]
    filas[:nc, 3] = reales[FILA_MASA, celdas]
    filas[nc:, 0:3] = pos[indices]
    filas[nc:, 3] = m[indices]
    return k


def combinado_armar(est, pos, m, recibido, caja):
    """El árbol combinado de las n locales (pos, m, en el orden de ps) y la LET recibida
    (float64 (k, 4)), con la caja global de Morton.

    Devuelve (arbol, pos_c, m_c, locales): el árbol y los arreglos combinados ya
    ordenados, y locales[j] = posición de la local j en ellos. Son vistas de los buffers
    de est: valen hasta la próxima llamada.
    """
    n, k = len(m), len(recibido)
    total = n + k
    for nombre in ("pos", "m", "pos_c", "m_c", "claves", "claves_c", "donde"):
        setattr(est, nombre, crecer(getattr(est, nombre), total, False))
    pos_a, m_a = est.pos[:total], est.m[:total]
    pos_a[:n] = pos
    pos_a[n:] = recibido[:, 0:3]
    m_a[:n] = m
    m_a[n:] = recibido[:, 3]

    claves = est.claves[:total]
    claves_morton(pos_a, caja, 0, total, claves)
    orden = ordenar_por_clave(claves)
    pos_c, m_c, claves_c = est.pos_c[:total], est.m_c[:total], est.claves_c[:total]
    permutar(pos_a, orden, 0, total, pos_c)
    permutar(m_a, orden, 0, total, m_c)
    permutar(claves, orden, 0, total, claves_c)
    est.arbol = arbol_construir(est.arbol, pos_c, m_c, claves_c, caja)

    donde = est.donde[:total]
    donde[orden] = np.arange(total)  # donde[j] = posición de la fila j ya ordenada
    return est.arbol, pos_c, m_c, donde[:n]
