"""Pruebas de versiones/v2_mpi/particulas_locales.py: buffers, vistas [:n] y el primer
reparto de v2, sin MPI (docs/ALGORITMO.md, «Plan de paralelización de v2», decisiones c
y f, y la «Regla para v2» del módulo 1).

Los p procesos se simulan uno tras otro: cada uno recibe su propia copia de la
Particulas que leyó main_gravitree, como en v2, donde todos leen el archivo completo.
"""

import numpy as np
import pytest
from conftest import GOLDEN

from gravitree.adaptadores.io_texto import leer_particulas
from gravitree.aplicacion.particulas import Particulas, particulas_crear
from gravitree.versiones.v2_mpi.particulas_locales import (
    CAMPOS,
    PocasParticulas,
    buffers_asegurar,
    buffers_crear,
    primer_reparto,
    tramo,
    vistas_asignar,
)


def bits(a):
    """El arreglo como enteros del mismo tamaño: compara bit a bit."""
    return a.view(np.int64) if a.dtype == np.float64 else a


def iguales(a, b):
    return a.shape == b.shape and np.array_equal(bits(a), bits(b))


def llenar(buf, semilla):
    """Datos distintos en cada campo de los buffers."""
    rng = np.random.default_rng(semilla)
    for campo in CAMPOS:
        a = getattr(buf, campo)
        if a.dtype == np.float64:
            a[:] = rng.random(a.shape)
        else:
            a[:] = rng.integers(0, 2**62, a.shape).astype(a.dtype)


def copia(ps):
    """Una Particulas con copias de los arreglos de ps."""
    return Particulas(*(getattr(ps, c).copy() for c in CAMPOS), caja=ps.caja)


# ---- buffers con capacidad ----


def test_buffers_crear_vacios_y_con_capacidad():
    buf = buffers_crear(0)
    assert buf.capacidad == 0
    buf = buffers_crear(5)
    assert buf.capacidad == 5
    assert buf.pos.shape == (5, 3) and buf.v.shape == (5, 3) and buf.acc.shape == (5, 3)
    assert buf.m.shape == (5,) and buf.claves.dtype == np.uint64 and buf.perm.dtype == np.int64


def test_al_crecer_se_conservan_los_datos():
    buf = buffers_crear(4)
    llenar(buf, 1)
    antes = {c: getattr(buf, c).copy() for c in CAMPOS}

    buffers_asegurar(buf, 5)  # max(2·4, 5) = 8
    assert buf.capacidad == 8
    for c in CAMPOS:
        assert iguales(getattr(buf, c)[:4], antes[c]), c

    buffers_asegurar(buf, 20)  # max(2·8, 20) = 20
    assert buf.capacidad == 20
    for c in CAMPOS:
        assert iguales(getattr(buf, c)[:4], antes[c]), c


def test_sin_crecer_no_se_reemplaza_nada():
    buf = buffers_crear(8)
    arreglos = [getattr(buf, c) for c in CAMPOS]
    buffers_asegurar(buf, 8)
    buffers_asegurar(buf, 3)
    assert buf.capacidad == 8
    assert all(getattr(buf, c) is a for c, a in zip(CAMPOS, arreglos, strict=True))


# ---- vistas [:n] ----


@pytest.mark.parametrize("n", [0, 1, 6, 10])
def test_vistas_comparten_memoria_y_n_sigue_a_la_vista(n):
    buf = buffers_crear(10)
    llenar(buf, 2)
    ps = particulas_crear(3)
    vistas_asignar(ps, buf, n)
    assert ps.n == n
    for c in CAMPOS:
        vista, buffer = getattr(ps, c), getattr(buf, c)
        assert len(vista) == n, c
        assert n == 0 or np.shares_memory(vista, buffer), c
        assert iguales(vista, buffer[:n]), c
    if n > 0:
        ps.pos[0, 0] = -7.5  # escribir en la vista es escribir en el buffer
        assert buf.pos[0, 0] == -7.5


def test_vistas_de_otra_n_sobre_los_mismos_buffers():
    buf = buffers_crear(10)
    ps = particulas_crear(1)
    vistas_asignar(ps, buf, 10)
    assert ps.n == 10
    vistas_asignar(ps, buf, 4)  # como volver a [:n0] después de reunir
    assert ps.n == 4 and np.shares_memory(ps.m, buf.m)


# ---- primer reparto ----


@pytest.fixture(scope="module")
def golden_ps():
    return leer_particulas(str(GOLDEN))


def test_tramo():
    assert [tramo(10, r, 3) for r in range(3)] == [(0, 3), (3, 6), (6, 10)]
    assert tramo(7, 0, 1) == (0, 7)


@pytest.mark.parametrize("p", [1, 2, 3, 7])
def test_primer_reparto_cubre_las_filas_una_vez_y_en_orden(golden_ps, p):
    leida = golden_ps
    n_total = leida.n
    perms = []
    for r in range(p):
        ps = copia(leida)
        buf = buffers_crear(0)
        n = primer_reparto(ps, buf, r, p)
        d, h = tramo(n_total, r, p)
        assert n == h - d == ps.n
        assert buf.capacidad >= n
        assert np.shares_memory(ps.pos, buf.pos) and np.shares_memory(ps.perm, buf.perm)
        assert iguales(ps.perm, np.arange(d, h, dtype=np.int64)), "perm = las filas del tramo"
        for c in ("pos", "v", "acc", "m"):
            assert iguales(getattr(ps, c), getattr(leida, c)[d:h]), f"{c}, bit a bit"
        assert ps.caja == leida.caja
        perms.append(ps.perm.copy())
    juntas = np.concatenate(perms)
    assert iguales(juntas, np.arange(n_total, dtype=np.int64)), "[0, N) una vez y en orden"


def test_primer_reparto_no_cambia_los_arreglos_leidos(golden_ps):
    """La copia que leyó main_gravitree queda igual: ps solo cambia de vistas."""
    leida = copia(golden_ps)
    antes = copia(leida)
    arreglos = {c: getattr(leida, c) for c in CAMPOS}
    primer_reparto(leida, buffers_crear(0), 1, 3)
    for c in CAMPOS:
        assert iguales(arreglos[c], getattr(antes, c)), c


@pytest.mark.parametrize("n, p", [(3, 4), (1, 2), (6, 7)])
def test_primer_reparto_con_n_menor_que_p(n, p):
    ps = particulas_crear(n)
    for r in range(p):
        with pytest.raises(PocasParticulas) as e:
            primer_reparto(ps, buffers_crear(0), r, p)
        assert (e.value.n, e.value.p) == (n, p)
    assert ps.n == n, "sin cambiar ps"


def test_primer_reparto_con_n_igual_a_p():
    ps = particulas_crear(4)
    ps.m[:] = [1.0, 2.0, 3.0, 4.0]
    for r in range(4):
        local = copia(ps)
        assert primer_reparto(local, buffers_crear(0), r, 4) == 1
        assert local.perm.tolist() == [r] and local.m.tolist() == [r + 1.0]
