"""Pruebas de dominio/fuerzas.py: las de c/tests/test_fuerzas.c y la comparación contra C.

Conjuntos: uniforme (N = 2000), Plummer (a = 0,05, N = 2000) y R2 (1000 únicas y 200
grupos de 5 repetidas). ε = 0,01 salvo que se diga otra cosa. El error por partícula es
|a_bh − a_dir| / |a_dir|.

C1 y C2 comparan contra C sobre el golden, con la caja, las claves y el orden de Python.
"""

import subprocess

import numpy as np
import pytest
from apoyo import conjunto, cuantil, desde_puntos, errores, maximo, ordenar_particulas
from conftest import GOLDEN, RAIZ

from gravitree.dominio.arbol import (
    EST_N_NODOS,
    FILA_CM_X,
    FILA_CM_Y,
    FILA_CM_Z,
    FILA_CUENTA,
    FILA_INICIO,
    FILA_LADO,
    FILA_PRIMER_HIJO,
    arbol_construir,
    arbol_crear,
)
from gravitree.dominio.fuerzas import (
    acc_directa,
    acc_indices,
    acc_particula,
    acc_rango,
    celda_aceptable,
)
from gravitree.dominio.morton import claves_morton

EPS = 0.01


def construir(pos, m, claves, caja):
    return arbol_construir(arbol_crear(len(m)), pos, m, claves, caja)


def directa(pos, m, eps=EPS):
    acc = np.zeros((len(m), 3))
    acc_directa(pos, m, 0, len(m), eps, acc)
    return acc


# ---- F1: dos partículas ----


@pytest.mark.parametrize("eps", [0.0, 0.01])
def test_f1_dos_particulas_contra_la_formula(eps):
    # d = (1, 2, 2), |d| = 3: los números son exactos.
    masas = np.array([1.0, 2.0])
    d = np.array([1.0, 2.0, 2.0])
    pos, m, claves, caja, perm = desde_puntos([[0.0, 0.0, 0.0], [1.0, 2.0, 2.0]], masas)
    arbol = construir(pos, m, claves, caja)
    acc = np.zeros((2, 3))
    acc_rango(arbol, pos, m, 0, 2, 0.5, eps, acc, None)
    k0 = 0 if perm[0] == 0 else 1  # posición Morton de la fila 0
    k1 = 1 - k0
    f = 1.0 / (9.0 + eps * eps) ** 1.5
    esperado0, esperado1 = masas[1] * d * f, -masas[0] * d * f
    peor = max(
        np.max(np.abs(acc[k0] - esperado0) / np.abs(esperado0)),
        np.max(np.abs(acc[k1] - esperado1) / np.abs(esperado1)),
    )
    print(f"F1: ε = {eps}, error {peor:.1e}")
    assert peor <= 1e-14
    momento = np.sum(np.abs(masas[0] * acc[k0] + masas[1] * acc[k1]))
    escala = np.sum(np.abs(masas[0] * acc[k0])) + np.sum(np.abs(masas[1] * acc[k1]))
    assert escala > 0.0 and momento <= 1e-15 * escala  # iguales y opuestas


# ---- F2 y F3: θ = 0 ----


@pytest.mark.parametrize("k", [0, 1, 2])
def test_f2_f3_theta_0_es_la_suma_directa(k):
    nombre, (pos, m, claves, caja, _) = conjunto(k)
    n = len(m)
    arbol = construir(pos, m, claves, caja)
    ref = directa(pos, m)
    acc = np.zeros((n, 3))
    inter = np.zeros(n, dtype=np.int64)
    acc_rango(arbol, pos, m, 0, n, 0.0, EPS, acc, inter)
    peor = maximo(errores(acc, ref))
    iguales = int(np.sum(np.all(acc == ref, axis=1)))
    print(f"F2: {nombre}, θ = 0, máx error {peor:.1e}, {iguales}/{n} filas iguales bit a bit")
    assert peor <= 1e-12
    assert np.all(np.isfinite(acc))
    assert np.all(inter == n - 1), "F3: N − 1 interacciones por partícula"


@pytest.mark.parametrize("eps", [0.0, 0.01])
def test_f2_dos_identicas_dan_cero_sin_nan(eps):
    pos, m, claves, caja, _ = desde_puntos([[0.3, 0.3, 0.3], [0.3, 0.3, 0.3]])
    arbol = construir(pos, m, claves, caja)
    acc = np.full((2, 3), np.nan)
    acc_rango(arbol, pos, m, 0, 2, 0.0, eps, acc, None)
    assert np.all(acc == 0.0)
    acc[:] = 1.0  # que acc_directa tenga que escribir
    acc_directa(pos, m, 0, 2, eps, acc)
    assert np.all(acc == 0.0)


# ---- F4: regla de la celda propia ----


@pytest.mark.parametrize("k", [0, 1, 2])
def test_f4_ningun_ancestro_de_i_se_acepta(k):
    nombre, (pos, m, claves, caja, _) = conjunto(k)
    arbol = construir(pos, m, claves, caja)
    enteros, *_ = arbol
    inicio, cuenta, primer_hijo = (
        enteros[FILA_INICIO],
        enteros[FILA_CUENTA],
        enteros[FILA_PRIMER_HIJO],
    )
    for theta in (0.5, 1.0, 10.0):
        aceptadas = revisadas = 0
        for i in range(len(m)):
            # de la raíz a la hoja de i, por el hijo cuyo tramo contiene a i
            nodo = 0
            while True:
                revisadas += 1
                aceptadas += bool(celda_aceptable(arbol, pos, nodo, i, theta))
                h = primer_hijo[nodo]
                if h == -1:
                    break
                while not (inicio[h] <= i < inicio[h] + cuenta[h]):
                    h += 1
                nodo = h
        print(f"F4: {nombre}, θ = {theta}, {revisadas} ancestros revisados")
        assert aceptadas == 0


def test_f4_celda_armada():
    # Cubo [0, 1]³, i de masa 0,001 en el origen y otra de masa 1 en (0,99, 0,99, 0,99).
    # Con θ = 0,9 el criterio solo aceptaría la raíz; la regla de la celda propia lo impide.
    pos = np.array([[0.0, 0.0, 0.0], [0.99, 0.99, 0.99]])
    m = np.array([0.001, 1.0])
    caja = (0.0, 0.0, 0.0, 1.0)
    claves = np.zeros(2, dtype=np.uint64)
    claves_morton(pos, caja, 0, 2, claves)  # ya en orden: 0 < clave
    assert claves[0] < claves[1]
    arbol = construir(pos, m, claves, caja)
    _, reales, *_ = arbol
    cm = np.array([reales[FILA_CM_X, 0], reales[FILA_CM_Y, 0], reales[FILA_CM_Z, 0]])
    r2, theta = float(np.sum(cm * cm)), 0.9
    print(
        f"F4: celda armada, lado = {reales[FILA_LADO, 0]}, r² = {r2:.4f}, "
        f"θ²·r² = {theta**2 * r2:.4f}"
    )
    assert reales[FILA_LADO, 0] == 1.0 and 1.0 < theta * theta * r2  # el caso que importa
    assert not celda_aceptable(arbol, pos, 0, 0, theta)


# ---- F5: error contra θ ----


@pytest.mark.parametrize("k", [0, 1])
def test_f5_error_contra_theta(k):
    nombre, (pos, m, claves, caja, _) = conjunto(k)
    n = len(m)
    arbol = construir(pos, m, claves, caja)
    ref = directa(pos, m)
    acc = np.zeros((n, 3))
    inter = np.zeros(n, dtype=np.int64)
    medianas, p99_05 = [], np.inf
    for theta in (1.0, 0.7, 0.5, 0.3):
        acc_rango(arbol, pos, m, 0, n, theta, EPS, acc, inter)
        err = errores(acc, ref)
        medianas.append(cuantil(err, 0.5))
        if theta == 0.5:
            p99_05 = cuantil(err, 0.99)
        print(
            f"F5: {nombre:9s} {theta:.1f}  {medianas[-1]:.2e}  {cuantil(err, 0.99):.2e}  "
            f"{maximo(err):.2e}  {inter.sum() / n:.1f}"
        )
    assert medianas[0] > medianas[1] > medianas[2] > medianas[3]
    assert medianas[2] < 5e-3 and p99_05 < 5e-2


def test_theta_09_contra_acc_directa():
    # Umbral de docs/ALGORITMO.md (en C: mediana 2,10e-2, p99 1,32e-1).
    _, (pos, m, claves, caja, _) = conjunto(0)
    n = len(m)
    arbol = construir(pos, m, claves, caja)
    acc = np.zeros((n, 3))
    acc_rango(arbol, pos, m, 0, n, 0.9, EPS, acc, None)
    err = errores(acc, directa(pos, m))
    mediana, p99 = cuantil(err, 0.5), cuantil(err, 0.99)
    print(f"θ = 0,9: uniforme, mediana {mediana:.2e}, p99 {p99:.2e}")
    assert mediana < 3e-2 and p99 < 2e-1


# ---- F6: conservación del momento en la suma directa ----


@pytest.mark.parametrize("k", [0, 1, 2])
def test_f6_momento_de_la_suma_directa(k):
    nombre, (pos, m, _, _, _) = conjunto(k)
    acc = directa(pos, m)
    momento = np.linalg.norm(np.sum(m[:, None] * acc, axis=0))
    escala = np.sum(m * np.linalg.norm(acc, axis=1))
    print(f"F6: {nombre}, |Σ m·a| / Σ m·|a| = {momento / escala:.1e}")
    assert escala > 0.0 and momento <= 1e-12 * escala


# ---- F7: subrangos ----


def test_f7_subrangos_bit_a_bit():
    _, (pos, m, claves, caja, _) = conjunto(1)
    n = len(m)
    arbol = construir(pos, m, claves, caja)
    ref = np.zeros((n, 3))
    inter_ref = np.zeros(n, dtype=np.int64)
    acc_rango(arbol, pos, m, 0, n, 0.5, EPS, ref, inter_ref)
    for k in (0, 1, n // 3, n // 2, n - 1, n):
        acc = np.full((n, 3), np.nan)  # basura que se debe sobrescribir
        inter = np.full(n, -1, dtype=np.int64)
        acc_rango(arbol, pos, m, 0, k, 0.5, EPS, acc, inter)
        acc_rango(arbol, pos, m, k, n, 0.5, EPS, acc, inter)
        assert np.array_equal(acc, ref) and np.array_equal(inter, inter_ref), f"k = {k}"


def test_acc_particula_igual_a_acc_rango():
    _, (pos, m, claves, caja, _) = conjunto(2)
    n = len(m)
    arbol = construir(pos, m, claves, caja)
    acc = np.zeros((n, 3))
    inter = np.zeros(n, dtype=np.int64)
    acc_rango(arbol, pos, m, 0, n, 0.5, EPS, acc, inter)
    for i in (0, 1, n // 2, n - 1):
        ax, ay, az, cuenta = acc_particula(arbol, pos, m, i, 0.5, EPS)
        assert (ax, ay, az) == tuple(acc[i]) and cuenta == inter[i]


# ---- F8: acc_indices, acc_rango sobre una lista de índices ----

THETAS_F8 = (0.0, 0.5, 0.9)


@pytest.fixture(params=["golden", "plummer", "R2"])
def datos_f8(request, golden):
    """(pos, m, arbol) en orden Morton: el golden y dos conjuntos de apoyo.py."""
    if request.param == "golden":
        pos, m, claves, caja, _ = ordenar_particulas(*golden)
    else:
        _, (pos, m, claves, caja, _) = conjunto(1 if request.param == "plummer" else 2)
    return pos, m, construir(pos, m, claves, caja)


def referencia_rango(pos, m, arbol, theta):
    """acc e interacciones de acc_rango sobre [0, n): la referencia de F8."""
    n = len(m)
    acc = np.zeros((n, 3))
    inter = np.zeros(n, dtype=np.int64)
    acc_rango(arbol, pos, m, 0, n, theta, EPS, acc, inter)
    return acc, inter


def centinelas(n):
    """acc en NaN e interacciones en −1: lo que no se escribe se nota."""
    return np.full((n, 3), np.nan), np.full(n, -1, dtype=np.int64)


@pytest.mark.parametrize("theta", THETAS_F8)
def test_f8a_identidad_igual_a_acc_rango(datos_f8, theta):
    pos, m, arbol = datos_f8
    n = len(m)
    ref, inter_ref = referencia_rango(pos, m, arbol, theta)
    acc, inter = centinelas(n)
    acc_indices(arbol, pos, m, np.arange(n, dtype=np.int64), 0, n, theta, EPS, acc, inter)
    assert np.array_equal(acc, ref) and np.array_equal(inter, inter_ref)


@pytest.mark.parametrize("theta", THETAS_F8)
def test_f8b_subrangos_de_la_lista(datos_f8, theta):
    pos, m, arbol = datos_f8
    n = len(m)
    ref, inter_ref = referencia_rango(pos, m, arbol, theta)
    indices = np.arange(n, dtype=np.int64)
    cortes = (0, n // 10, n // 2 + 7, n - 3, n)  # 4 tramos desiguales, uno de 3
    acc, inter = centinelas(n)
    for desde, hasta in zip(cortes[:-1], cortes[1:], strict=True):
        acc_indices(arbol, pos, m, indices, desde, hasta, theta, EPS, acc, inter)
        # El tramo solo, sobre centinelas nuevas: fuera de indices[desde:hasta] no escribe
        # nada (si recalculara [0, desde), arriba no se notaría: escribe lo mismo).
        solo, solo_inter = centinelas(n)
        acc_indices(arbol, pos, m, indices, desde, hasta, theta, EPS, solo, solo_inter)
        fuera = np.setdiff1d(np.arange(n), indices[desde:hasta])
        assert np.all(np.isnan(solo[fuera])), f"[{desde}, {hasta})"
        assert np.all(solo_inter[fuera] == -1), f"[{desde}, {hasta})"
    assert np.array_equal(acc, ref) and np.array_equal(inter, inter_ref)


@pytest.mark.parametrize("theta", THETAS_F8)
def test_f8c_permutados_y_subconjunto(datos_f8, theta):
    pos, m, arbol = datos_f8
    n = len(m)
    ref, inter_ref = referencia_rango(pos, m, arbol, theta)
    rng = np.random.default_rng(8)
    listas = {
        "permutación": rng.permutation(n).astype(np.int64),
        "pares permutados": rng.permutation(np.arange(0, n, 2, dtype=np.int64)),
    }
    for nombre, indices in listas.items():
        acc, inter = centinelas(n)
        mitad = len(indices) // 2  # dos subrangos, para usar también desde > 0
        acc_indices(arbol, pos, m, indices, 0, mitad, theta, EPS, acc, inter)
        acc_indices(arbol, pos, m, indices, mitad, len(indices), theta, EPS, acc, inter)
        assert np.array_equal(acc[indices], ref[indices]), nombre
        assert np.array_equal(inter[indices], inter_ref[indices]), nombre
        fuera = np.setdiff1d(np.arange(n), indices)
        assert np.all(np.isnan(acc[fuera])) and np.all(inter[fuera] == -1), nombre


@pytest.mark.parametrize("theta", THETAS_F8)
def test_f8d_interacciones_none_da_la_misma_acc(datos_f8, theta):
    pos, m, arbol = datos_f8
    n = len(m)
    indices = np.random.default_rng(8).permutation(np.arange(0, n, 2, dtype=np.int64))
    con, inter = centinelas(n)
    sin, _ = centinelas(n)
    acc_indices(arbol, pos, m, indices, 0, len(indices), theta, EPS, con, inter)
    acc_indices(arbol, pos, m, indices, 0, len(indices), theta, EPS, sin, None)
    assert np.array_equal(con, sin, equal_nan=True)
    assert not np.all(np.isnan(con)), "la prueba sirve: algo se escribió"


# ---- C1 y C2: contra C sobre el golden ----


def golden_ordenado(golden):
    """El golden ordenado con la caja, las claves y el orden de Python, y su árbol."""
    pos, m, claves, caja, perm = ordenar_particulas(*golden)
    return pos, m, perm, construir(pos, m, claves, caja)


@pytest.mark.parametrize("theta", [0.0, 0.5])
def test_c1_aceleraciones_iguales_a_c(theta, golden, secuencial_c, tmp_path):
    pos, m, perm, arbol = golden_ordenado(golden)
    n = len(m)
    acc = np.zeros((n, 3))
    acc_rango(arbol, pos, m, 0, n, theta, EPS, acc, None)
    original = np.empty_like(acc)
    original[perm] = acc  # la fila perm[k] recibe acc[k], como guardar_acc

    ruta = tmp_path / "acc.bin"
    r = subprocess.run(
        [str(secuencial_c), "--input", str(GOLDEN), "--steps", "0", "--theta", str(theta)]
        + ["--eps", str(EPS), "--dump-acc", str(ruta)],
        cwd=RAIZ,
        capture_output=True,
        text=True,
    )
    assert r.returncode == 0, r.stdout + r.stderr
    acc_c = np.fromfile(ruta, dtype=np.float64).reshape(-1, 3)
    assert acc_c.shape == (n, 3)

    err = errores(original, acc_c)
    iguales = int(np.sum(np.all(original == acc_c, axis=1)))
    print(
        f"C1: θ = {theta}, error relativo máximo {maximo(err):.3e}, "
        f"{iguales}/{n} filas iguales bit a bit"
    )
    assert maximo(err) <= 1e-14


def test_c2_nodos_e_interacciones_iguales_a_c(golden, contar_arbol_c):
    pos, m, _, arbol = golden_ordenado(golden)
    n = len(m)
    acc = np.zeros((n, 3))
    inter = np.zeros(n, dtype=np.int64)
    acc_rango(arbol, pos, m, 0, n, 0.5, EPS, acc, inter)
    n_nodos = int(arbol[-1][EST_N_NODOS])

    r = subprocess.run(
        [str(contar_arbol_c), "--theta", "0.5", "--eps", str(EPS), str(GOLDEN)],
        cwd=RAIZ,
        capture_output=True,
        text=True,
    )
    assert r.returncode == 0, r.stdout + r.stderr
    cabecera, fila = r.stdout.splitlines()[-2:]
    datos_c = dict(zip(cabecera.split(","), fila.split(","), strict=True))
    print(
        f"C2: nodos Python {n_nodos} / C {datos_c['n_nodos']}, "
        f"interacciones Python {int(inter.sum())} / C {datos_c['interacciones']}"
    )
    assert n_nodos == int(datos_c["n_nodos"])
    assert int(inter.sum()) == int(datos_c["interacciones"])
