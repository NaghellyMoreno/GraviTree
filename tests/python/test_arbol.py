"""Pruebas de dominio/arbol.py: las de c/tests/test_arbol.c (A1–A5, I1–I9, R1 y R2).

Las partículas salen de apoyo.py: semilla fija, sin io y ya ordenadas por Morton.
"""

import math

import numpy as np
import pytest
from apoyo import desde_puntos, generar_plummer, generar_repetidas, generar_uniforme

from gravitree.dominio.arbol import (
    ARBOL_NIVEL_MAX,
    EST_N_FRONTERA,
    EST_N_NODOS,
    FILA_CM_X,
    FILA_CM_Y,
    FILA_CM_Z,
    FILA_CUENTA,
    FILA_INICIO,
    FILA_LADO,
    FILA_MASA,
    FILA_PRIMER_HIJO,
    FILA_SIGUIENTE,
    arbol_avanzar_nivel,
    arbol_construir,
    arbol_contar_hijos,
    arbol_crear,
    arbol_escribir_hijos,
    arbol_escribir_raiz,
    arbol_preparar,
    arbol_reservar_nivel,
)
from gravitree.dominio.morton import MORTON_BITS
from gravitree.dominio.prefijas import prefijas_scan_bloque, prefijas_terminos

# ---- utilidades ----


def construir(datos, n_max=None):
    """Árbol nuevo de las partículas (pos, m, claves, caja, perm)."""
    pos, m, claves, caja, _ = datos
    arbol = arbol_crear(len(m) if n_max is None else n_max)
    return arbol_construir(arbol, pos, m, claves, caja)


def nodos(arbol):
    """(enteros, reales, n_nodos, capacidad) del árbol, solo con los nodos en uso."""
    enteros, reales, *_, estado = arbol
    n = int(estado[EST_N_NODOS])
    return enteros[:, :n], reales[:, :n], n, enteros.shape[1]


def nivel_de(lado, nodo):
    """El lado es lado_raiz / 2^nivel exacto: el nivel es la diferencia de exponentes."""
    return math.frexp(lado[0])[1] - math.frexp(lado[nodo])[1]


def prefijo(clave, nivel):
    """Prefijo de la clave en el nivel L: los 3L bits más altos de 63."""
    return int(clave) >> (3 * (ARBOL_NIVEL_MAX - nivel))


def compactar(clave, eje):
    """Junta los bits 3k + eje de la clave (inverso de expandir_bits)."""
    clave = int(clave)
    return sum(((clave >> (3 * b + eje)) & 1) << b for b in range(MORTON_BITS))


# ---- casos pequeños ----


def test_a1_una_particula():
    ent, rea, n, _ = nodos(construir(desde_puntos([[0.3, -0.2, 7.0]])))
    assert n == 1
    assert ent[FILA_PRIMER_HIJO, 0] == -1 and ent[FILA_CUENTA, 0] == 1
    assert ent[FILA_INICIO, 0] == 0 and ent[FILA_SIGUIENTE, 0] == -1
    assert rea[FILA_MASA, 0] == 1.0
    assert (rea[FILA_CM_X, 0], rea[FILA_CM_Y, 0], rea[FILA_CM_Z, 0]) == (0.3, -0.2, 7.0)


def test_a2_dos_octantes_opuestos():
    ent, rea, n, _ = nodos(construir(desde_puntos([[0.9, 0.9, 0.9], [0.1, 0.1, 0.1]])))
    assert n == 3
    assert list(ent[FILA_PRIMER_HIJO]) == [1, -1, -1]
    assert list(ent[FILA_SIGUIENTE]) == [-1, 2, -1]
    assert rea[FILA_CM_X, 1] == 0.1 and rea[FILA_CM_X, 2] == 0.9


def test_a3_una_por_octante_en_orden():
    puntos = [
        [
            0.75 if (7 - k) & 1 else 0.25,
            0.75 if (7 - k) & 2 else 0.25,
            0.75 if (7 - k) & 4 else 0.25,
        ]
        for k in range(8)
    ]  # en desorden: octantes 7..0
    datos = desde_puntos(puntos)
    claves = datos[2]
    ent, _, n, _ = nodos(construir(datos))
    assert n == 9 and ent[FILA_PRIMER_HIJO, 0] == 1
    for k in range(8):
        h = 1 + k
        assert ent[FILA_CUENTA, h] == 1 and ent[FILA_INICIO, h] == k
        assert ent[FILA_PRIMER_HIJO, h] == -1
        assert int(claves[ent[FILA_INICIO, h]]) >> 60 == k
        assert ent[FILA_SIGUIENTE, h] == (h + 1 if k < 7 else -1)


def test_a4_iguales_forman_cadena_hasta_nivel_21():
    datos = desde_puntos([[0.5, 0.25, 0.125], [0.5, 0.25, 0.125]])
    ent, rea, n, _ = nodos(construir(datos))
    assert n == ARBOL_NIVEL_MAX + 1
    for k in range(ARBOL_NIVEL_MAX):
        assert ent[FILA_PRIMER_HIJO, k] == k + 1
        assert ent[FILA_CUENTA, k] == 2 and ent[FILA_SIGUIENTE, k] == -1
    h = ARBOL_NIVEL_MAX
    assert ent[FILA_PRIMER_HIJO, h] == -1 and ent[FILA_CUENTA, h] == 2
    assert ent[FILA_SIGUIENTE, h] == -1
    assert rea[FILA_LADO, h] == math.ldexp(datos[3][3], -ARBOL_NIVEL_MAX)
    assert (rea[FILA_CM_X, h], rea[FILA_CM_Y, h], rea[FILA_CM_Z, h]) == (0.5, 0.25, 0.125)
    assert rea[FILA_MASA, h] == 2.0


def test_a5_cercanas_dejan_nodos_de_un_solo_hijo():
    # Las dos primeras fijan la caja [0, 1]^3; las otras dos están a 1e-4.
    puntos = [[0.0, 0.0, 0.0], [1.0, 1.0, 1.0], [0.2, 0.2, 0.2], [0.2001, 0.2, 0.2]]
    ent, _, n, _ = nodos(construir(desde_puntos(puntos)))
    un_hijo = 0
    for p in range(n):
        h = ent[FILA_PRIMER_HIJO, p]
        if h != -1 and ent[FILA_CUENTA, h] == ent[FILA_CUENTA, p]:
            un_hijo += 1  # el primer hijo se lleva todo: es hijo único
    print(f"A5: {un_hijo} nodos con un solo hijo")
    assert un_hijo >= 2
    hojas = ent[FILA_PRIMER_HIJO] == -1
    assert np.all(ent[FILA_CUENTA][hojas] == 1)


# ---- invariantes I1–I8 ----


def revisar_invariantes(arbol, datos, nombre):
    pos, m, claves, caja, _ = datos
    ent, rea, nn, _ = nodos(arbol)
    n = len(m)
    inicio, cuenta = ent[FILA_INICIO], ent[FILA_CUENTA]
    primer_hijo, siguiente = ent[FILA_PRIMER_HIJO], ent[FILA_SIGUIENTE]
    lado = rea[FILA_LADO]
    masa_total = float(np.sum(m))
    claves_int = [int(c) for c in claves]
    assert nn >= 1, nombre

    # I1
    assert inicio[0] == 0 and cuenta[0] == n, f"{nombre} I1"
    assert abs(rea[FILA_MASA, 0] - masa_total) <= 1e-12 * masa_total, f"{nombre} I1"
    assert lado[0] == caja[3], f"{nombre} I1"

    # I2 e I3
    for p in range(nn):
        L = nivel_de(lado, p)
        ini, fin = int(inicio[p]), int(inicio[p] + cuenta[p])
        assert cuenta[p] >= 1 and 0 <= L <= ARBOL_NIVEL_MAX, f"{nombre} I2 nodo {p}"
        assert lado[p] == math.ldexp(lado[0], -L), f"{nombre} I2 nodo {p}"
        pre = prefijo(claves_int[ini], L)
        assert all(prefijo(c, L) == pre for c in claves_int[ini:fin]), f"{nombre} I3 nodo {p}"
        assert ini == 0 or prefijo(claves_int[ini - 1], L) != pre, f"{nombre} I3 nodo {p}"
        assert fin == n or prefijo(claves_int[fin], L) != pre, f"{nombre} I3 nodo {p}"
        if primer_hijo[p] == -1:
            continue
        h, k, posicion, oct_ant = int(primer_hijo[p]), 0, ini, -1
        while posicion < fin and k < 8 and h + k < nn:
            c = h + k
            octante = prefijo(claves_int[inicio[c]], L + 1) & 7
            assert inicio[c] == posicion and lado[c] == lado[p] / 2, f"{nombre} I2 nodo {p}"
            assert octante > oct_ant and cuenta[c] >= 1, f"{nombre} I2 nodo {p}"
            oct_ant = octante
            posicion += int(cuenta[c])
            k += 1
        assert h > p and 1 <= k <= 8 and posicion == fin, f"{nombre} I2 nodo {p}"

    # I4 e I5
    veces = np.zeros(n, dtype=np.int64)
    tol = 1e-12 * caja[3]
    for p in np.flatnonzero(primer_hijo == -1):
        L = nivel_de(lado, p)
        assert cuenta[p] == 1 or L == ARBOL_NIVEL_MAX, f"{nombre} I4 hoja {p}"
        ini, fin = int(inicio[p]), int(inicio[p] + cuenta[p])
        veces[ini:fin] += 1
        c = claves_int[ini]
        for e in range(3):  # esquina de la celda: los L bits altos de cada coordenada
            minimo = caja[e] + (compactar(c, e) >> (MORTON_BITS - L)) * lado[p]
            assert np.all(pos[ini:fin, e] >= minimo - tol), f"{nombre} I5 hoja {p}"
            assert np.all(pos[ini:fin, e] <= minimo + lado[p] + tol), f"{nombre} I5 hoja {p}"
    assert np.all(veces == 1), f"{nombre} I4"

    # I6
    assert siguiente[0] == -1, f"{nombre} I6"
    for p in range(nn):
        s, fin = siguiente[p], inicio[p] + cuenta[p]
        assert (fin == n) if s == -1 else (0 < s < nn and inicio[s] == fin), f"{nombre} I6"

    # I7
    visitas = np.zeros(nn, dtype=np.int64)
    nodo, pasos, ultimo_inicio = 0, 0, -1
    while nodo != -1 and pasos <= nn:
        visitas[nodo] += 1
        pasos += 1
        if primer_hijo[nodo] != -1:
            nodo = primer_hijo[nodo]
        else:
            assert inicio[nodo] > ultimo_inicio, f"{nombre} I7"
            ultimo_inicio = inicio[nodo]
            nodo = siguiente[nodo]
    assert nodo == -1 and pasos == nn and np.all(visitas == 1), f"{nombre} I7"

    # I8
    peor_masa = peor_cm = 0.0
    for p in range(nn):
        ini, fin = int(inicio[p]), int(inicio[p] + cuenta[p])
        mp = np.sum(m[ini:fin])
        cm = np.sum(m[ini:fin, None] * pos[ini:fin], axis=0) / mp
        dc = np.max(
            np.abs(np.array([rea[FILA_CM_X, p], rea[FILA_CM_Y, p], rea[FILA_CM_Z, p]]) - cm)
        )
        peor_masa = max(peor_masa, abs(rea[FILA_MASA, p] - mp) / masa_total)
        peor_cm = max(peor_cm, dc / lado[p])
    print(f"{nombre} I8: máx |Δmasa|/Σm = {peor_masa:.2e}, máx |Δcm|/lado = {peor_cm:.2e}")
    assert peor_masa <= 1e-12 and peor_cm <= 1e-6, f"{nombre} I8"


@pytest.mark.parametrize(
    "nombre, datos",
    [
        ("uniforme 2000", lambda: generar_uniforme(2000, 42)),
        ("uniforme 20000", lambda: generar_uniforme(20000, 42)),
        ("plummer 20000", lambda: generar_plummer(20000, 42, 0.05, 0.5)),
        (
            "pequeño con repetidas",
            lambda: desde_puntos([[0, 0, 0], [1, 1, 1], [0.2, 0.2, 0.2], [0.2, 0.2, 0.2]]),
        ),
    ],
)
def test_i1_a_i8_invariantes(nombre, datos):
    d = datos()
    revisar_invariantes(construir(d), d, nombre)


# ---- I9: reuso de la memoria ----


def arboles_iguales(a, b):
    ent_a, rea_a, na, _ = nodos(a)
    ent_b, rea_b, nb, _ = nodos(b)
    return na == nb >= 1 and np.array_equal(ent_a, ent_b) and np.array_equal(rea_a, rea_b)


def test_i9_reuso_de_la_memoria():
    grande = generar_plummer(20000, 42, 0.05, 0.5)
    chico = generar_uniforme(2000, 42)
    reusado = arbol_crear(10)  # pequeño a propósito: debe crecer
    reusado = arbol_construir(reusado, *grande[:4])
    reusado = arbol_construir(reusado, *chico[:4])
    nuevo = construir(chico)
    assert arboles_iguales(reusado, nuevo), "I9: 20 000 y luego 2000 = 2000 en un árbol nuevo"
    nuevo = arbol_construir(nuevo, *chico[:4])
    assert arboles_iguales(nuevo, construir(chico)), "I9: dos construcciones seguidas"


def test_fases_por_subrangos_igual_a_construir():
    # Lo que hará v1: las fases de C con la frontera partida en trozos, y las
    # prefijas en un solo bloque. Debe dar el mismo árbol bit a bit.
    pos, m, claves, caja, _ = datos = generar_plummer(5000, 7, 0.05, 0.5)
    n = len(m)
    arbol = arbol_preparar(arbol_crear(n), pos, claves, caja)
    _, _, pre, centro, *_ = arbol
    prefijas_terminos(pre, (centro[0], centro[1], centro[2]), pos, m, 0, n)
    prefijas_scan_bloque(pre, 0, n)
    arbol_escribir_raiz(arbol, pos, m, caja)
    while True:
        n_frontera = int(arbol[-1][EST_N_FRONTERA])
        trozos = [(j, min(j + 37, n_frontera)) for j in range(0, n_frontera, 37)]
        for j0, j1 in trozos:
            arbol_contar_hijos(arbol, claves, j0, j1)
        arbol, total = arbol_reservar_nivel(arbol)
        if total == 0:
            break
        for j0, j1 in reversed(trozos):  # el orden de los trozos no importa
            arbol_escribir_hijos(arbol, pos, m, j0, j1)
        arbol_avanzar_nivel(arbol)
    assert arboles_iguales(arbol, construir(datos))


# ---- R1 y R2: partículas repetidas ----


def hojas_repetidas(arbol, claves, tam):
    """Toda hoja con cuenta > 1 está en el nivel 21 y sus claves son iguales.

    Devuelve cuántas hojas tienen cuenta == tam, o -1 si falla la regla.
    """
    ent, rea, nn, _ = nodos(arbol)
    con_tam = 0
    for p in range(nn):
        if ent[FILA_PRIMER_HIJO, p] != -1 or ent[FILA_CUENTA, p] == 1:
            continue
        ini, fin = ent[FILA_INICIO, p], ent[FILA_INICIO, p] + ent[FILA_CUENTA, p]
        if nivel_de(rea[FILA_LADO], p) != ARBOL_NIVEL_MAX or np.any(claves[ini:fin] != claves[ini]):
            return -1
        con_tam += int(ent[FILA_CUENTA, p] == tam)
    return con_tam


def test_r1_pares_con_capacidad_que_crece():
    # 1000 pares: cada par es una cadena hasta el nivel 21, así que hay mucho
    # más que la estimación inicial 2N+1 y la capacidad crece varias veces.
    r1 = generar_repetidas(0, 1000, 2, 42)
    n = len(r1[1])
    arbol = construir(r1)
    _, _, nn, capacidad = nodos(arbol)
    print(f"R1: {nn} nodos, capacidad {capacidad} (inicial {2 * n + 1})")
    revisar_invariantes(arbol, r1, "R1 pares")
    assert nn > 4 * n + 2, "R1: más de 4N+2 nodos (varias duplicaciones desde 2N+1)"
    assert capacidad >= nn > 2 * n + 1
    assert hojas_repetidas(arbol, r1[2], 2) == 1000
    # Desde un árbol mínimo, un solo nivel puede no caber en el doble.
    assert arboles_iguales(arbol, construir(r1, n_max=1)), "R1: desde arbol_crear(1)"


def test_r2_grupos_de_5():
    r2 = generar_repetidas(1000, 200, 5, 43)
    arbol = construir(r2)
    print(f"R2: {nodos(arbol)[2]} nodos")
    revisar_invariantes(arbol, r2, "R2 grupos")
    assert hojas_repetidas(arbol, r2[2], 5) == 200, "R2: exactamente 200 hojas con cuenta 5"
