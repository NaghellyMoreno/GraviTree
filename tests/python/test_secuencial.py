"""Pruebas del Motor secuencial de Python: M1 a M5 de c/tests/test_versiones.c, y S7 de
c/tests/test_cli.c (el punto de entrada de punta a punta).

Las partículas de apoyo.py salen ordenadas por Morton; aquí se desordenan con una
permutación fija y se les ponen velocidades y aceleraciones distintas de cero, para que
ordenar tenga trabajo de verdad en todos los campos. perm empieza en la identidad, como
la deja io.
"""

import os
import subprocess
import sys

import numpy as np
from apoyo import cuantil, errores, generar_plummer, generar_uniforme
from conftest import GOLDEN, RAIZ

from gravitree.adaptadores.io_texto import leer_particulas
from gravitree.aplicacion.parametros import Parametros
from gravitree.aplicacion.particulas import particulas_crear
from gravitree.dominio.arbol import arbol_crear
from gravitree.dominio.caja import caja_raiz
from gravitree.dominio.fuerzas import acc_directa
from gravitree.dominio.morton import claves_morton
from gravitree.versiones.secuencial import MotorSecuencial

N = 2000
EPS = 0.01
CAMPOS = ("pos", "v", "acc", "m")


def parametros(theta):
    return Parametros(input=str(GOLDEN), steps=100, dt=0.001, eps=EPS, theta=theta, p=1)


def desordenar(pos, m, semilla):
    """Particulas con la partícula s[k] de (pos, m) en la posición k, s una permutación al
    azar; v y acc al azar en [−1, 1); perm la identidad."""
    rng = np.random.default_rng(semilla)
    s = rng.permutation(len(m))
    ps = particulas_crear(len(m))
    ps.pos[:] = pos[s]
    ps.m[:] = m[s]
    ps.v[:] = 2.0 * rng.random((len(m), 3)) - 1.0
    ps.acc[:] = 2.0 * rng.random((len(m), 3)) - 1.0
    return ps


def copia(ps):
    return {c: getattr(ps, c).copy() for c in CAMPOS}


def mismos_bits(a, b):
    """Iguales bit a bit (distingue 0 de −0)."""
    return a.shape == b.shape and np.array_equal(a.view(np.uint64), b.view(np.uint64))


def claves_correctas(ps):
    """Claves no decrecientes y, además, cada una es la clave Morton de su partícula con
    ps.caja. Sin lo segundo, unas claves en cero pasarían."""
    ref = np.zeros(ps.n, dtype=np.uint64)
    claves_morton(ps.pos, ps.caja, 0, ps.n, ref)
    return np.array_equal(ref, ps.claves) and bool(np.all(ps.claves[1:] >= ps.claves[:-1]))


def es_permutacion(perm):
    return np.array_equal(np.sort(perm), np.arange(len(perm)))


# ---- M1: ordenar ----


def test_m1_ordenar():
    motor = MotorSecuencial()
    for nombre, (pos, m, _, _, _) in (
        ("uniforme", generar_uniforme(N, 42)),
        ("plummer", generar_plummer(N, 42, 0.05, 0.5)),
    ):
        ps = desordenar(pos, m, 7)
        original = copia(ps)
        motor.iniciar(parametros(0.5))
        motor.ordenar(ps)
        assert claves_correctas(ps), nombre
        assert es_permutacion(ps.perm), nombre
        for c in CAMPOS:
            assert mismos_bits(getattr(ps, c), original[c][ps.perm]), f"{nombre}: {c}"
        assert ps.caja == caja_raiz(ps.pos), f"{nombre}: ps.caja es caja_raiz"
        motor.cerrar()


def test_m1_ordena_en_su_lugar():
    # Regla de Particulas para v1: ordenar reescribe los arreglos, no los reemplaza.
    pos, m, _, _, _ = generar_uniforme(500, 42)
    ps = desordenar(pos, m, 3)
    antes = {c: getattr(ps, c) for c in (*CAMPOS, "claves", "perm")}
    motor = MotorSecuencial()
    motor.iniciar(parametros(0.5))
    motor.ordenar(ps)
    motor.cerrar()
    assert all(getattr(ps, c) is arreglo for c, arreglo in antes.items())


# ---- M2: composición de perm ----


def test_m2_composicion_de_perm():
    pos, m, _, _, _ = generar_uniforme(N, 42)
    ps = desordenar(pos, m, 11)
    original = copia(ps)
    motor = MotorSecuencial()
    motor.iniciar(parametros(0.5))
    motor.ordenar(ps)
    perm1 = ps.perm.copy()
    motor.ordenar(ps)
    assert np.array_equal(perm1, ps.perm), "ordenar dos veces deja perm igual"

    motor.drift(ps, 0.01)
    motor.ordenar(ps)
    cambios = int(np.sum(perm1 != ps.perm))
    print(f"M2: {cambios} posiciones cambiaron de orden tras el drift")
    assert cambios > 0, "si el drift no cambiara el orden, la composición no se probaría"
    assert es_permutacion(ps.perm)
    assert mismos_bits(ps.m, original["m"][ps.perm])
    assert mismos_bits(ps.v[:, 0], original["v"][ps.perm, 0])
    assert claves_correctas(ps)
    motor.cerrar()


# ---- M3 y M4: cadena completa contra acc_directa ----


def cadena(ps, theta):
    """ordenar → construir_arbol → aceleraciones con el Motor secuencial."""
    motor = MotorSecuencial()
    motor.iniciar(parametros(theta))
    motor.ordenar(ps)
    arbol = motor.construir_arbol(ps, arbol_crear(ps.n))
    motor.aceleraciones(arbol, ps)
    motor.cerrar()


def test_m3_theta_0_igual_a_directa_bit_a_bit():
    pos, m, _, _, _ = generar_uniforme(N, 42)
    ps = desordenar(pos, m, 13)
    cadena(ps, 0.0)
    ref = np.zeros((ps.n, 3))
    acc_directa(ps.pos, ps.m, 0, ps.n, EPS, ref)
    assert mismos_bits(ps.acc, ref)


def test_m4_theta_05_en_el_golden():
    ps = leer_particulas(str(GOLDEN))
    cadena(ps, 0.5)
    ref = np.zeros((ps.n, 3))
    acc_directa(ps.pos, ps.m, 0, ps.n, EPS, ref)
    mediana = cuantil(errores(ps.acc, ref), 0.5)
    print(f"M4: mediana del error relativo {mediana:.3e}")
    assert mediana < 1e-2


# ---- M5: forma del Motor y ciclo de vida ----


def test_m5_forma_y_ciclo_de_vida():
    motor = MotorSecuencial()
    assert motor.reunir is None
    assert motor.nombre == "secuencial"
    # Dos ciclos iniciar → cerrar; en cada uno, 500 partículas y luego 2000, para que
    # los buffers crezcan dentro del ciclo.
    for _ in range(2):
        motor.iniciar(parametros(0.5))
        for n in (500, N):
            pos, m, _, _, _ = generar_uniforme(n, 42)
            ps = desordenar(pos, m, 17)
            motor.ordenar(ps)
            motor.ordenar(ps)
            assert claves_correctas(ps) and es_permutacion(ps.perm)
        motor.cerrar()


def test_m5_avisa_si_p_no_es_1(capsys):
    motor = MotorSecuencial()
    par = parametros(0.5)
    par.p = 4
    motor.iniciar(par)
    motor.cerrar()
    assert "secuencial: -p 4 se ignora, usa 1" in capsys.readouterr().err


# ---- S7: el punto de entrada de punta a punta ----


def correr(*argumentos):
    """python -m gravitree.versiones.secuencial con los argumentos; devuelve (código, stderr)."""
    entorno = dict(os.environ, PYTHONPATH=str(RAIZ / "python"))
    r = subprocess.run(
        [sys.executable, "-m", "gravitree.versiones.secuencial", *map(str, argumentos)],
        cwd=RAIZ,
        env=entorno,
        capture_output=True,
        text=True,
    )
    return r.returncode, r.stderr


def test_s7_de_punta_a_punta(tmp_path):
    acc, energia, tiempos = tmp_path / "acc.bin", tmp_path / "energia.csv", tmp_path / "t.csv"
    codigo, err = correr(
        "--input", GOLDEN, "--steps", 10, "--dump-acc", acc, "--energy", energia,
        "--timing", tiempos, "--equipo", "prueba",
    )  # fmt: skip
    assert codigo == 0, err
    assert acc.stat().st_size == 2000 * 3 * 8
    e = energia.read_text().splitlines()
    assert e[0] == "paso,cinetica,potencial,total" and len(e) == 1 + 11
    assert e[1].startswith("0,")
    t = tiempos.read_text().splitlines()
    assert t[0] == "version,equipo,N,p,theta,paso,fase,segundos" and len(t) == 1 + 55
    assert t[1].startswith("secuencial,prueba,2000,1,0.5,0,orden,")


def test_s7_codigos_de_salida(tmp_path):
    assert correr("--input", GOLDEN, "--steps", 1)[0] == 0, "sin salidas pedidas"
    assert correr("--steps", 1)[0] == 2, "falta --input"
    assert correr("--input", tmp_path / "no-existe.txt")[0] == 1, "--input inexistente"
    codigo, _ = correr("--input", GOLDEN, "--steps", 1, "--timing", tmp_path / "no" / "t.csv")
    assert codigo == 1, "--timing en carpeta inexistente"
