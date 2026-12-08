"""Pruebas de aplicacion/medicion.py (M6 de c/tests/test_medicion.c), de Particulas y de
param_extra (c/tests/test_parametros.c)."""

import numpy as np

from gravitree.aplicacion.medicion import (
    FASE_CANTIDAD,
    FASE_COMUNICACION,
    FASE_CONSTRUCCION,
    FASE_INTEGRACION,
    FASE_ORDEN,
    FASE_RECORRIDO,
    medicion_leer,
    medicion_nombre,
    medicion_reiniciar,
    medicion_reloj,
    medicion_sumar,
)
from gravitree.aplicacion.parametros import PARAM_EXTRA_MAX, Parametros, param_extra
from gravitree.aplicacion.particulas import particulas_crear

# ---- M6: sumar, leer, reiniciar, nombres y reloj ----


def test_m6_acumulado():
    medicion_reiniciar()
    assert all(medicion_leer(f) == 0.0 for f in range(FASE_CANTIDAD))
    # Potencias de 2: las sumas son exactas y se comparan con ==.
    medicion_sumar(FASE_COMUNICACION, 0.25)
    medicion_sumar(FASE_COMUNICACION, 0.5)
    medicion_sumar(FASE_ORDEN, 2.0)
    assert medicion_leer(FASE_COMUNICACION) == 0.75
    assert medicion_leer(FASE_ORDEN) == 2.0
    assert medicion_leer(FASE_CONSTRUCCION) == 0.0
    assert medicion_leer(FASE_RECORRIDO) == 0.0
    assert medicion_leer(FASE_INTEGRACION) == 0.0
    medicion_reiniciar()
    assert medicion_leer(FASE_COMUNICACION) == 0.0 and medicion_leer(FASE_ORDEN) == 0.0


def test_m6_nombres():
    # Los de docs/ALGORITMO.md, en ese orden.
    esperados = ["orden", "construccion", "recorrido", "integracion", "comunicacion"]
    assert FASE_CANTIDAD == 5
    assert [medicion_nombre(f) for f in range(FASE_CANTIDAD)] == esperados


def test_m6_reloj():
    t0 = medicion_reloj()
    s = sum(range(2_000_000))
    t1 = medicion_reloj()
    t2 = medicion_reloj()
    assert t1 > t0 and s > 0, "el reloj avanza con trabajo"
    assert t2 >= t1, "el reloj no retrocede"


# ---- Particulas ----


def test_particulas_crear():
    ps = particulas_crear(17)
    assert ps.n == 17
    for nombre, forma in (("pos", (17, 3)), ("v", (17, 3)), ("acc", (17, 3)), ("m", (17,))):
        arreglo = getattr(ps, nombre)
        assert arreglo.shape == forma and arreglo.dtype == np.float64, nombre
        assert arreglo.flags.c_contiguous and np.all(arreglo == 0.0), nombre
    assert ps.claves.dtype == np.uint64 and ps.claves.shape == (17,)
    assert ps.perm.dtype == np.int64 and np.array_equal(ps.perm, np.arange(17))
    assert ps.caja == (0.0, 0.0, 0.0, 0.0)


# ---- param_extra ----


def test_param_extra():
    par = Parametros(input="a.txt", extra={"schedule": "static", "chunk": "8"})
    assert param_extra(par, "schedule", "dynamic") == "static"
    assert param_extra(par, "chunk", "64") == "8"
    assert param_extra(par, "sched", "dynamic") == "dynamic", "la comparación es exacta"
    assert param_extra(par, "block", None) is None
    assert PARAM_EXTRA_MAX == 16


def test_parametros_por_defecto():
    par = Parametros(input="a.txt")
    assert (par.steps, par.dt, par.eps, par.theta, par.p) == (100, 0.001, 0.01, 0.5, 1)
    assert par.dump_acc is None and par.energy is None
    assert par.timing is None and par.equipo is None
    assert par.extra == {}
