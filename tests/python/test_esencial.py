"""Pruebas de dominio/esencial.py: las de c/tests/test_esencial.c (E1–E6), y E7.

E2 simula 4 procesos sin MPI: cada conjunto se parte en 4 tramos Morton contiguos y
cada tramo tiene su árbol, construido sobre una vista de los arreglos (rebanadas de
NumPy, sin copiar) con la caja y las claves globales, como la vista de C. Las
pseudopartículas se arman aquí, a partir de los índices que devuelve celdas_para_caja:
en v2 eso le toca a la versión. Las utilidades comunes (vista, construir, let_obtener,
let_armar y simular_combinado) están en apoyo.py.

E7 es la condición de la decisión (d) de v2 (docs/ALGORITMO.md, «Plan de paralelización
de v2»): las locales y la LET en un solo árbol combinado, recorrido con acc_indices.
"""

import numpy as np
import pytest
from apoyo import (
    VACIO,
    conjunto,
    construir,
    cuantil,
    desde_puntos,
    errores,
    generar_plummer,
    generar_uniforme,
    let_armar,
    let_obtener,
    maximo,
    simular_combinado,
    vista,
)

from gravitree.dominio.arbol import FILA_CM_X, FILA_CM_Y, FILA_CM_Z, FILA_CUENTA, FILA_INICIO
from gravitree.dominio.esencial import caja_ajustada, celdas_para_caja, distancia_a_caja
from gravitree.dominio.fuerzas import acc_directa, acc_rango

EPS = 0.01
P = 4  # procesos simulados


# ---- utilidades ----


def corte(n, k):
    """Tramo k de P: [n·k/P, n·(k+1)/P)."""
    return n * k // P


def let_tamano(celdas, hojas, arbol):
    """Partículas que manda la LET: celdas + partículas de las hojas."""
    enteros, *_ = arbol
    return len(celdas) + int(np.sum(enteros[FILA_CUENTA, hojas]))


def let_cubre(celdas, hojas, arbol, n_remoto):
    """Los tramos de celdas y hojas cubren [0, n_remoto) exactamente una vez."""
    enteros, *_ = arbol
    inicio, cuenta = enteros[FILA_INICIO], enteros[FILA_CUENTA]
    veces = np.zeros(n_remoto, dtype=np.int64)
    for nodo in np.concatenate([celdas, hojas]):
        ini, fin = inicio[nodo], inicio[nodo] + cuenta[nodo]
        if ini < 0 or fin > n_remoto:
            return False
        veces[ini:fin] += 1
    return bool(np.all(veces == 1))


def sumar_pseudo(acc, pos, m_p, pos_p):
    """Suma a acc[i] el núcleo de las pseudopartículas, para cada fila de pos.

    Es el núcleo de fuerzas.py escrito de nuevo para la prueba, con NumPy.
    """
    d = pos_p[None, :, :] - pos[:, None, :]
    s = np.sum(d * d, axis=2) + EPS * EPS
    f = m_p[None, :] / (s * np.sqrt(s))
    acc += np.sum(f[:, :, None] * d, axis=1)


def simular(datos, theta):
    """Aceleraciones de los P procesos simulados. Por cada tramo k: el árbol local de k
    y, por cada r != k, la LET de r para la caja ajustada de k.

    Devuelve (acc, cubre, razon), con razon[k, r] = |LET| / N_r.
    """
    pos, m = datos[0], datos[1]
    n = len(m)
    vistas = [vista(datos, corte(n, k), corte(n, k + 1)) for k in range(P)]
    arboles = [construir(v) for v in vistas]
    acc = np.zeros((n, 3))
    razon = np.zeros((P, P))
    cubre = True
    for k in range(P):
        d, h = corte(n, k), corte(n, k + 1)
        pos_k, m_k = vistas[k][0], vistas[k][1]
        acc_rango(arboles[k], pos_k, m_k, 0, h - d, theta, EPS, acc[d:h], None)
        caja = caja_ajustada(pos, d, h)
        for r in range(P):
            if r == k:
                continue
            celdas, hojas = let_obtener(arboles[r], caja, theta)
            n_r = len(vistas[r][1])
            cubre &= let_cubre(celdas, hojas, arboles[r], n_r)
            razon[k, r] = let_tamano(celdas, hojas, arboles[r]) / n_r
            m_p, pos_p = let_armar(celdas, hojas, arboles[r], vistas[r])
            sumar_pseudo(acc[d:h], pos[d:h], m_p, pos_p)
    return acc, cubre, razon


# ---- E1: distancia_a_caja y caja_ajustada ----


def test_e1_distancias_exactas():
    c = (0.0, 0.0, 0.0, 1.0, 2.0, 3.0)
    assert distancia_a_caja(0.5, 1.0, 1.5, c) == 0.0  # adentro
    assert distancia_a_caja(1.0, 2.0, 3.0, c) == 0.0  # esquina máxima (borde)
    assert distancia_a_caja(4.0, 1.0, 1.5, c) == 3.0  # cara x = 1
    assert distancia_a_caja(0.5, 1.0, -2.0, c) == 2.0  # cara z = 0
    assert distancia_a_caja(4.0, 6.0, 1.5, c) == 5.0  # arista (3, 4)
    assert distancia_a_caja(-2.0, -3.0, -6.0, c) == 7.0  # esquina mínima (2, 3, 6)
    assert distancia_a_caja(3.0, 5.0, 9.0, c) == 7.0  # esquina máxima (2, 3, 6)


def test_e1_caja_ajustada():
    puntos = [[0.5, -1.0, 2.0], [0.25, 3.0, -4.0], [7.0, 0.0, 0.0], [-2.0, 1.0, 9.0]]
    pos = desde_puntos(puntos)[0]
    assert caja_ajustada(pos, 0, 4) == (-2.0, -1.0, -4.0, 7.0, 3.0, 9.0)  # exacta, sin margen
    x, y, z = pos[2]
    assert caja_ajustada(pos, 2, 3) == (x, y, z, x, y, z)  # una partícula: su punto


# ---- E2 y E6: 4 procesos simulados ----


@pytest.mark.parametrize("k", [0, 1, 2])
def test_e2_e6_cuatro_procesos(k):
    nombre, datos = conjunto(k)
    pos, m, claves, caja, _ = datos
    n = len(m)
    ref = np.zeros((n, 3))
    acc_directa(pos, m, 0, n, EPS, ref)

    # θ = 0: todo llega como partículas y el resultado es la suma directa
    acc, cubre, razon = simular(datos, 0.0)
    peor = maximo(errores(acc, ref))
    print(f"E2: {nombre}, θ = 0, 4 procesos, máx error {peor:.1e}")
    assert peor <= 1e-12
    assert np.all(razon[~np.eye(P, dtype=bool)] == 1.0), "la LET trae todas las remotas"
    assert cubre, "E6: θ = 0, celdas y hojas cubren [0, N_r) una vez"

    # θ = 0,5: comparada con el árbol global
    glob = np.zeros((n, 3))
    acc_rango(construir((pos, m, claves, caja)), pos, m, 0, n, 0.5, EPS, glob, None)
    err_g = errores(glob, ref)
    acc, cubre, _ = simular(datos, 0.5)
    err_l = errores(acc, ref)
    med_g, p99_g = cuantil(err_g, 0.5), cuantil(err_g, 0.99)
    med_l, p99_l = cuantil(err_l, 0.5), cuantil(err_l, 0.99)
    print(
        f"E2: {nombre} θ = 0,5  global: mediana {med_g:.2e} p99 {p99_g:.2e}  "
        f"4 procesos: mediana {med_l:.2e} p99 {p99_l:.2e}"
    )
    assert med_l <= 1.1 * med_g and p99_l <= 1.1 * p99_g
    assert cubre, "E6: θ = 0,5, celdas y hojas cubren [0, N_r) una vez"


@pytest.mark.parametrize("theta", [0.3, 1.0, 10.0])
def test_e6_cobertura_con_mas_theta(theta):
    datos = generar_plummer(2000, 42, 0.05, 0.5)
    pos, n = datos[0], len(datos[1])
    vistas = [vista(datos, corte(n, k), corte(n, k + 1)) for k in range(P)]
    arboles = [construir(v) for v in vistas]
    for k in range(P):
        caja = caja_ajustada(pos, corte(n, k), corte(n, k + 1))
        for r in range(P):
            if r != k:
                celdas, hojas = let_obtener(arboles[r], caja, theta)
                assert let_cubre(celdas, hojas, arboles[r], len(vistas[r][1])), f"k={k} r={r}"


# ---- E3: tamaño de la LET ----


def test_e3_tamano_de_la_let():
    datos = generar_uniforme(20000, 42)
    pos, n = datos[0], len(datos[1])
    vistas = [vista(datos, corte(n, k), corte(n, k + 1)) for k in range(P)]
    arboles = [construir(v) for v in vistas]
    razones = []
    print("E3: uniforme N = 20 000, θ = 0,5, |LET| / N_remoto (fila k = caja, columna r = árbol)")
    for k in range(P):
        caja = caja_ajustada(pos, corte(n, k), corte(n, k + 1))
        fila = []
        for r in range(P):
            if r == k:
                fila.append("   -  ")
                continue
            celdas, hojas = let_obtener(arboles[r], caja, 0.5)
            assert let_cubre(celdas, hojas, arboles[r], len(vistas[r][1]))
            q = let_tamano(celdas, hojas, arboles[r]) / len(vistas[r][1])
            razones.append(q)
            fila.append(f"{q:.4f}")
        print(f"E3: k = {k}: " + "  ".join(fila))
    print(f"E3: promedio {np.mean(razones):.4f}, máximo {np.max(razones):.4f}")
    assert 0.0 < np.mean(razones) < 1.0


# ---- E4: una caja que contiene el cm de la raíz ----


def test_e4_con_d_0_la_raiz_no_se_acepta():
    _, datos = conjunto(0)
    arbol = construir(vista(datos, 0, len(datos[1])))
    _, reales, *_ = arbol
    cx, cy, cz = reales[FILA_CM_X, 0], reales[FILA_CM_Y, 0], reales[FILA_CM_Z, 0]
    cajas = [
        (cx, cy, cz, cx, cy, cz),  # el punto mismo
        (cx - 0.01, cy - 0.01, cz - 0.01, cx + 0.01, cy + 0.01, cz + 0.01),
    ]
    for caja in cajas:
        assert distancia_a_caja(cx, cy, cz, caja) == 0.0
        celdas, hojas = let_obtener(arbol, caja, 10.0)  # θ grande: aceptaría casi todo
        assert 0 not in celdas
        assert len(celdas) + len(hojas) > 1  # se bajó de la raíz


# ---- E5: dos pasadas ----


def test_e5_dos_pasadas_con_cap():
    datos = generar_uniforme(2000, 42)
    pos, n = datos[0], len(datos[1])
    arbol = construir(vista(datos, corte(n, 1), corte(n, 2)))
    caja = caja_ajustada(pos, corte(n, 0), corte(n, 1))

    nc, nh = celdas_para_caja(arbol, caja, 0.5, VACIO, VACIO)
    print(f"E5: conteo con cap = 0: {nc} celdas y {nh} hojas")
    assert nc >= 2 and nh >= 2, "el caso sirve"

    celdas = np.empty(nc, dtype=np.int64)
    hojas = np.empty(nh, dtype=np.int64)
    assert celdas_para_caja(arbol, caja, 0.5, celdas, hojas) == (nc, nh)

    # cap = conteo − 1: devuelve el conteo completo y escribe los conteo − 1 primeros.
    # Se pasan rebanadas de arreglos más largos con centinelas: lo de después de cap
    # debe quedar intacto.
    c_cent = np.full(nc + 1, -7, dtype=np.int64)
    h_cent = np.full(nh + 1, -7, dtype=np.int64)
    assert celdas_para_caja(arbol, caja, 0.5, c_cent[: nc - 1], h_cent[: nh - 1]) == (nc, nh)
    assert np.array_equal(c_cent[: nc - 1], celdas[: nc - 1])
    assert np.array_equal(h_cent[: nh - 1], hojas[: nh - 1])
    assert c_cent[nc - 1] == c_cent[nc] == -7 and h_cent[nh - 1] == h_cent[nh] == -7


# ---- E7: árbol combinado con acc_indices (condición de la decisión d de v2) ----


def global_y_combinado(datos, theta, p, ref):
    """Errores contra ref del árbol global (acc_rango sobre las N) y del combinado con p
    procesos, y la razón de interacciones combinado/global por proceso y total."""
    pos, m, claves, caja, _ = datos
    n = len(m)
    glob = np.zeros((n, 3))
    inter_g = np.zeros(n, dtype=np.int64)
    acc_rango(construir((pos, m, claves, caja)), pos, m, 0, n, theta, EPS, glob, inter_g)
    acc, inter, n_let, n_comb = simular_combinado(datos, theta, p, EPS)
    c = [n * k // p for k in range(p + 1)]
    razon = [inter[c[k] : c[k + 1]].mean() / inter_g[c[k] : c[k + 1]].mean() for k in range(p)]
    total = inter.sum() / inter_g.sum()
    return errores(glob, ref), errores(acc, ref), np.array(razon), total, n_let, n_comb


def e7_revisar(nombre, datos, p=P):
    """2a, 2b y 2c de E7 (θ = 0 y θ = 0,5); devuelve ref para los informativos."""
    pos, m = datos[0], datos[1]
    n = len(m)
    ref = np.zeros((n, 3))
    acc_directa(pos, m, 0, n, EPS, ref)

    acc, _, n_let, _ = simular_combinado(datos, 0.0, p, EPS)
    peor = maximo(errores(acc, ref))
    print(f"E7: {nombre} N = {n}, θ = 0, {p} procesos: máx {peor:.1e}, |LET| {n_let}")
    assert peor < 1e-12

    err_g, err_c, razon, total, n_let, n_comb = global_y_combinado(datos, 0.5, p, ref)
    med_g, p99_g = cuantil(err_g, 0.5), cuantil(err_g, 0.99)
    med_c, p99_c = cuantil(err_c, 0.5), cuantil(err_c, 0.99)
    print(
        f"E7: {nombre} θ = 0,5  global: mediana {med_g:.2e} p99 {p99_g:.2e}  "
        f"combinado: mediana {med_c:.2e} p99 {p99_c:.2e}"
    )
    print(f"E7: {nombre} θ = 0,5  interacciones combinado/global {np.round(razon, 4)}, "
          f"total {total:.4f}; |LET| {n_let}, n_k + |LET| {n_comb}")  # fmt: skip
    assert med_c <= 1.1 * med_g and p99_c <= 1.1 * p99_g
    assert np.all(razon <= 1.5) and total <= 1.5, "pasa de 1,5×: volver a decidir (d)"
    return ref


@pytest.mark.parametrize("k", [0, 1, 2])
def test_e7_arbol_combinado(k):
    nombre, datos = conjunto(k)
    ref = e7_revisar(nombre, datos)

    # informativo: θ > 1/√3 revisa la celda propia; p ∈ {2, 8}
    for theta, p in ((0.7, P), (0.9, P), (0.5, 2), (0.5, 8)):
        err_g, err_c, razon, total, n_let, _ = global_y_combinado(datos, theta, p, ref)
        print(
            f"E7: {nombre} θ = {str(theta).replace('.', ',')}, {p} procesos  combinado: mediana "
            f"{cuantil(err_c, 0.5):.2e} p99 {cuantil(err_c, 0.99):.2e} máx {maximo(err_c):.2e}"
            f"  (global: mediana {cuantil(err_g, 0.5):.2e} p99 {cuantil(err_g, 0.99):.2e})"
            f"  interacciones {np.round(razon, 4)}, total {total:.4f}"
        )
        assert np.all(np.isfinite(err_c))


@pytest.mark.parametrize("dist", ["uniforme", "plummer"])
def test_e7b_n_20000(dist):
    if dist == "uniforme":
        datos = generar_uniforme(20000, 42)
    else:
        datos = generar_plummer(20000, 42, 0.05, 0.5)
    e7_revisar(dist, datos)
