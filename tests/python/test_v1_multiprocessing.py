"""Pruebas de v1 multiprocessing contra el Motor secuencial de Python.

Como P1 a P5 de test_v4_pthreads.c, con p de 1 a 4 y cada --estrategia. v1 ordena y
construye el árbol en el principal con la misma secuencial, y los hijos solo calculan
aceleraciones por rangos sobre el mismo árbol: todo sale bit a bit, también con θ = 0,5.

 MP1. ordenar: caja, claves, perm y pos, v, acc, m (uniforme, repetidas, Plummer,
      N = 3 y N = 1, con más procesos que partículas).
 MP2. dos ordenar con la nube reflejada entre ellos: perm se compone.
 MP3. dos pasos completos con θ = 0 y θ = 0,5, desde arbol_crear(1) (el árbol crece):
      el árbol y todas las columnas, bit a bit.
 MP4. --estrategia inválida: iniciar termina con código 2 sin crear procesos ni
      bloques; el ejecutable también.
 MP5. iniciar → paso → cerrar con p = 2, 3, 1: mientras vive hay p hijos; después de
      cerrar no queda ningún hijo ni ningún bloque de SharedMemory.
 MP6. compartida con crecimiento: si un bloque se reemplaza por uno más grande, el viejo
      ya no existe en ese momento (unlink), y después de cerrar no queda ninguno.
 MP7. local y mensajes: con un hijo detenido (SIGSTOP) la barrera no cuelga la corrida:
      construir_arbol o aceleraciones fallan en menos de BARRERA_SEGUNDOS + margen.
 MP8. simulacion con v1: comunicacion > 0 en cada paso (copias, publicación, pickle).
 MP9. de punta a punta: el ejecutable con cada estrategia da el mismo --dump-acc y la
      misma energía que la secuencial de Python, byte a byte.
"""

import multiprocessing
import os
import signal
import subprocess
import sys
import textwrap
from multiprocessing import shared_memory

import numpy as np
import pytest
from apoyo import generar_plummer, generar_repetidas, generar_uniforme
from conftest import GOLDEN, RAIZ
from test_secuencial import claves_correctas, desordenar, es_permutacion, mismos_bits
from test_simulacion import Memoria, leer_golden

from gravitree.aplicacion.medicion import FASE_CANTIDAD, FASE_COMUNICACION, FASE_RECORRIDO
from gravitree.aplicacion.parametros import Parametros
from gravitree.aplicacion.particulas import particulas_crear
from gravitree.aplicacion.simulacion import simulacion_ejecutar
from gravitree.dominio.arbol import EST_N_NODOS, arbol_crear
from gravitree.versiones.secuencial import MotorSecuencial
from gravitree.versiones.v1_multiprocessing import motor as modulo_motor
from gravitree.versiones.v1_multiprocessing.motor import MotorMultiprocessing

EPS = 0.01
DT = 0.001
# Las estrategias que ya existen; crece a medida que se implementan.
ESTRATEGIAS_PROBADAS = ("compartida", "local", "mensajes")
COLUMNAS = ("pos", "v", "acc", "m", "claves", "perm")


def parametros(p, theta, estrategia):
    par = Parametros(input=str(GOLDEN), steps=1, dt=DT, eps=EPS, theta=theta, p=p)
    if estrategia is not None:
        par.extra["estrategia"] = estrategia
    return par


def conjuntos():
    """Partículas desordenadas, con v y acc distintas de cero (como en test_secuencial)."""
    datos = {
        "uniforme": generar_uniforme(2000, 42)[:2],
        "repetidas": generar_repetidas(1000, 200, 5, 42)[:2],
        "plummer": generar_plummer(2000, 5, 0.1, 0.0)[:2],
        "N = 3": generar_uniforme(3, 1)[:2],
        "N = 1": generar_uniforme(1, 1)[:2],
    }
    return {nombre: desordenar(pos, m, 7) for nombre, (pos, m) in datos.items()}


def copiar(ps):
    c = particulas_crear(ps.n)
    for campo in COLUMNAS:
        getattr(c, campo)[:] = getattr(ps, campo)
    c.caja = ps.caja
    return c


def iguales(a, b):
    """Caja y todas las columnas iguales bit a bit; devuelve la primera que difiere."""
    if a.caja != b.caja:
        return "caja"
    for campo in COLUMNAS:
        x, y = getattr(a, campo), getattr(b, campo)
        if x.dtype == np.float64:
            if not mismos_bits(x, y):
                return campo
        elif not np.array_equal(x, y):
            return campo
    return None


def mismo_arbol(a, b):
    n = int(a[7][EST_N_NODOS])
    return (
        n == int(b[7][EST_N_NODOS])
        and np.array_equal(a[0][:, :n], b[0][:, :n])
        and mismos_bits(np.ascontiguousarray(a[1][:, :n]), np.ascontiguousarray(b[1][:, :n]))
    )


def paso(motor, ps, arbol):
    motor.ordenar(ps)
    arbol = motor.construir_arbol(ps, arbol)
    motor.aceleraciones(arbol, ps)
    motor.kick(ps, DT / 2)
    motor.drift(ps, DT)
    return arbol


def bloque_existe(nombre):
    try:
        shm = shared_memory.SharedMemory(name=nombre)
    except FileNotFoundError:
        return False
    shm.close()
    return True


# ---- MP1 a MP3: igual a la secuencial ----


@pytest.mark.parametrize("estrategia", ESTRATEGIAS_PROBADAS)
@pytest.mark.parametrize("p", (1, 2, 3, 4))
def test_mp1_a_mp3_igual_a_la_secuencial(estrategia, p):
    for theta in (0.0, 0.5):
        sec, v1 = MotorSecuencial(), MotorMultiprocessing()
        sec.iniciar(parametros(1, theta, None))
        v1.iniciar(parametros(p, theta, estrategia))
        try:
            for nombre, archivo in conjuntos().items():
                caso = f"{estrategia}, p = {p}, θ = {theta}, {nombre}"
                # MP1: ordenar.
                a, b = copiar(archivo), copiar(archivo)
                sec.ordenar(a)
                v1.ordenar(b)
                assert iguales(a, b) is None, f"MP1 {caso}: difiere {iguales(a, b)}"
                assert claves_correctas(b) and es_permutacion(b.perm), f"MP1 {caso}"

                # MP2: reflejar la nube y ordenar otra vez; perm se compone.
                for ps in (a, b):
                    ps.pos[:] = 1.0 - ps.pos
                sec.ordenar(a)
                v1.ordenar(b)
                assert iguales(a, b) is None, f"MP2 {caso}: difiere {iguales(a, b)}"

                # MP3: dos pasos completos desde un árbol mínimo, que tiene que crecer.
                a, b = copiar(archivo), copiar(archivo)
                arbol_a, arbol_b = arbol_crear(1), arbol_crear(1)
                for k in range(2):
                    arbol_a = paso(sec, a, arbol_a)
                    arbol_b = paso(v1, b, arbol_b)
                    assert mismo_arbol(arbol_a, arbol_b), f"MP3 {caso}, paso {k}: árbol"
                    assert iguales(a, b) is None, f"MP3 {caso}, paso {k}: {iguales(a, b)}"
        finally:
            v1.cerrar()
            sec.cerrar()


# ---- MP4: --estrategia inválida ----


def test_mp4_estrategia_invalida(capsys):
    for valor in ("otra", "", "Compartida"):
        motor = MotorMultiprocessing()
        with pytest.raises(SystemExit) as salida:
            motor.iniciar(parametros(2, 0.5, valor))
        assert salida.value.code == 2, f"--estrategia {valor!r}"
        assert "--estrategia" in capsys.readouterr().err
        assert multiprocessing.active_children() == [], "no crea procesos"
        assert motor.bloques() == {}, "no crea bloques"
    # local y mensajes son válidas: nunca terminan con código 2.
    for valor in ("local", "mensajes"):
        motor = MotorMultiprocessing()
        try:
            motor.iniciar(parametros(2, 0.5, valor))
        except SystemExit:
            pytest.fail(f"--estrategia {valor} es válida")
        finally:
            motor.cerrar()


def correr(modulo, *argumentos):
    entorno = dict(os.environ, PYTHONPATH=str(RAIZ / "python"))
    r = subprocess.run(
        [sys.executable, "-m", modulo, *map(str, argumentos)],
        cwd=RAIZ, env=entorno, capture_output=True, text=True, timeout=300,
    )  # fmt: skip
    return r.returncode, r.stderr


V1 = "gravitree.versiones.v1_multiprocessing"
SECUENCIAL = "gravitree.versiones.secuencial"


def test_mp4_ejecutable_estrategia_invalida():
    codigo, err = correr(V1, "--input", GOLDEN, "--steps", 1, "-p", 2, "--estrategia", "otra")
    assert codigo == 2 and "--estrategia" in err


# ---- MP5 y MP6: ciclo de vida, sin procesos ni bloques huérfanos ----


@pytest.mark.parametrize("estrategia", ESTRATEGIAS_PROBADAS)
def test_mp5_ciclo_de_vida(estrategia):
    archivo = desordenar(*generar_uniforme(500, 42)[:2], 3)
    for p in (2, 3, 1):
        motor = MotorMultiprocessing()
        motor.iniciar(parametros(p, 0.5, estrategia))
        try:
            assert len(multiprocessing.active_children()) == p, f"p = {p}: p hijos"
            paso(motor, copiar(archivo), arbol_crear(500))
            nombres = list(motor.bloques().values())
            if estrategia != "mensajes":
                assert nombres, f"{estrategia} usa memoria compartida"
        finally:
            motor.cerrar()
        assert multiprocessing.active_children() == [], f"p = {p}: ningún hijo tras cerrar"
        vivos = [n for n in nombres if bloque_existe(n)]
        assert vivos == [], f"p = {p}: bloques huérfanos {vivos}"


def test_mp6_compartida_con_crecimiento():
    sec, v1 = MotorSecuencial(), MotorMultiprocessing()
    sec.iniciar(parametros(1, 0.5, None))
    v1.iniciar(parametros(2, 0.5, "compartida"))
    try:
        chica = desordenar(*generar_uniforme(200, 42)[:2], 3)
        paso(v1, chica, arbol_crear(1))
        antes = v1.bloques()

        # Más partículas y grupos repetidos: crecen las partículas y el árbol.
        grande = desordenar(*generar_repetidas(1000, 200, 5, 42)[:2], 5)
        a, b = copiar(grande), copiar(grande)
        arbol_a = paso(sec, a, arbol_crear(1))
        arbol_b = paso(v1, b, arbol_crear(1))
        despues = v1.bloques()
        assert mismo_arbol(arbol_a, arbol_b) and iguales(a, b) is None

        reemplazados = [antes[k] for k in antes if antes[k] != despues.get(k)]
        assert {"enteros", "reales"} <= {k for k in antes if antes[k] != despues.get(k)}
        vivos = [n for n in reemplazados if bloque_existe(n)]
        assert vivos == [], f"bloques viejos sin unlink al crecer: {vivos}"
        assert all(bloque_existe(n) for n in despues.values())
    finally:
        v1.cerrar()
        sec.cerrar()
    vivos = [n for n in despues.values() if bloque_existe(n)]
    assert vivos == [], f"bloques huérfanos tras cerrar: {vivos}"


# ---- MP7: la barrera tiene timeout ----

# Se corre en otro proceso con timeout: si la barrera no lo tuviera, la prueba fallaría
# por tiempo en vez de colgar make test.
GUION_BARRERA = """
import multiprocessing, os, signal, sys, time
sys.path.insert(0, {pruebas!r})
from apoyo import generar_uniforme
from test_secuencial import desordenar
from gravitree.aplicacion.parametros import Parametros
from gravitree.aplicacion.particulas import particulas_crear
from gravitree.dominio.arbol import arbol_crear
from gravitree.versiones.v1_multiprocessing import motor as modulo

if __name__ == "__main__":
    modulo.BARRERA_SEGUNDOS = 2.0
    m = modulo.MotorMultiprocessing()
    par = Parametros(input="x", steps=1, dt=0.001, eps=0.01, theta=0.5, p=2)
    par.extra["estrategia"] = {estrategia!r}
    m.iniciar(par)
    ps = desordenar(*generar_uniforme(2000, 42)[:2], 3)
    m.ordenar(ps)
    detenido = multiprocessing.active_children()[0].pid
    os.kill(detenido, signal.SIGSTOP)
    t0 = time.perf_counter()
    try:
        arbol = m.construir_arbol(ps, arbol_crear(ps.n))
        m.aceleraciones(arbol, ps)
        print("SIN_ERROR")
    except Exception as e:
        print("ERROR", type(e).__name__, round(time.perf_counter() - t0, 1))
    finally:
        os.kill(detenido, signal.SIGCONT)
        m.cerrar()
    print("HIJOS", len(multiprocessing.active_children()))
"""


@pytest.mark.parametrize("estrategia", ("local", "mensajes"))
def test_mp7_barrera_con_timeout(estrategia):
    guion = textwrap.dedent(
        GUION_BARRERA.format(pruebas=str(RAIZ / "tests" / "python"), estrategia=estrategia)
    )
    entorno = dict(os.environ, PYTHONPATH=str(RAIZ / "python"))
    # Sesión propia: si vence el tiempo, se mata el grupo entero (también el hijo
    # detenido), para no dejar procesos huérfanos.
    r = subprocess.Popen(
        [sys.executable, "-c", guion], cwd=RAIZ, env=entorno, start_new_session=True,
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
    )  # fmt: skip
    try:
        salida, err = r.communicate(timeout=120)
    except subprocess.TimeoutExpired:
        os.killpg(r.pid, signal.SIGKILL)
        r.communicate()
        pytest.fail("la corrida se colgó: la barrera no tiene timeout")
    lineas = salida.split("\n")
    error = [x for x in lineas if x.startswith("ERROR")]
    assert error, f"con un hijo detenido no hubo error\n{salida}\n{err}"
    segundos = float(error[0].split()[-1])
    assert 2.0 <= segundos <= 20.0, f"falló a los {segundos} s, no por el timeout de 2 s"
    assert "HIJOS 0" in lineas, f"quedaron hijos tras cerrar\n{salida}"


# ---- MP8: comunicacion en el CSV de tiempos ----


@pytest.mark.parametrize("estrategia", ESTRATEGIAS_PROBADAS)
def test_mp8_comunicacion_medida(estrategia):
    ps = leer_golden()
    par = parametros(2, 0.5, estrategia)
    par.steps = 2
    mem = Memoria(ps.n, acc=False, energia=False)
    assert simulacion_ejecutar(MotorMultiprocessing(), par, ps, mem) == 0
    assert len(mem.tiempos) == (par.steps + 1) * FASE_CANTIDAD
    for k in range(par.steps + 1):
        filas = mem.tiempos[k * FASE_CANTIDAD : (k + 1) * FASE_CANTIDAD]
        assert filas[FASE_COMUNICACION][2] > 0.0, f"paso {k}: comunicacion"
        assert filas[FASE_RECORRIDO][2] > 0.0, f"paso {k}: recorrido"
        assert all(s >= 0.0 for _, _, s in filas), f"paso {k}: ninguna fase negativa"


# ---- MP9: de punta a punta contra la secuencial de Python ----


def test_mp9_de_punta_a_punta(tmp_path):
    comunes = ("--input", GOLDEN, "--steps", 5, "--theta", 0.5)
    ref_acc, ref_e = tmp_path / "ref.bin", tmp_path / "ref.csv"
    codigo, err = correr(SECUENCIAL, *comunes, "--dump-acc", ref_acc, "--energy", ref_e)
    assert codigo == 0, err
    for estrategia in ESTRATEGIAS_PROBADAS:
        acc, energia, tiempos = (tmp_path / f"{estrategia}.{x}" for x in ("bin", "csv", "t"))
        codigo, err = correr(
            V1, *comunes, "-p", 3, "--estrategia", estrategia, "--dump-acc", acc,
            "--energy", energia, "--timing", tiempos,
        )  # fmt: skip
        assert codigo == 0, f"{estrategia}: {err}"
        assert acc.read_bytes() == ref_acc.read_bytes(), f"{estrategia}: --dump-acc"
        assert energia.read_text() == ref_e.read_text(), f"{estrategia}: --energy"
        assert tiempos.read_text().splitlines()[1].startswith("multiprocessing,,2000,3,0.5,0,")


def test_modulo_expone_las_constantes():
    assert modulo_motor.ESTRATEGIAS[0] == "compartida"  # por defecto (docs/ALGORITMO.md)
    assert modulo_motor.TROZOS_POR_PROCESO == 8
    assert modulo_motor.BARRERA_SEGUNDOS > 0
