"""Pruebas de aplicacion/simulacion.py y del puerto Salidas: S1–S5 y S8 de test_simulacion.c.

Las salidas son falsas: guardan en memoria lo que main escribiría en archivos.

S4 y S5 prueban la orquestación (fases, resta de la comunicación, orden de las llamadas
y reunir) con MotorDirecto, un motor de prueba que no ordena ni construye árbol y
calcula las aceleraciones por suma directa: no dependen del Motor secuencial. S1 a S3
usan el Motor secuencial de verdad. S8 usa MotorParcial, que imita al proceso 0 de v2.
"""

import time

import numpy as np
import pytest
from conftest import GOLDEN

from gravitree.adaptadores.io_texto import leer_particulas
from gravitree.aplicacion.medicion import (
    FASE_CANTIDAD,
    FASE_COMUNICACION,
    FASE_CONSTRUCCION,
    FASE_INTEGRACION,
    FASE_ORDEN,
    FASE_RECORRIDO,
    medicion_nombre,
    medicion_reloj,
    medicion_sumar,
)
from gravitree.aplicacion.parametros import Parametros
from gravitree.aplicacion.particulas import particulas_crear
from gravitree.aplicacion.simulacion import simulacion_ejecutar
from gravitree.dominio.arbol import FILA_CUENTA
from gravitree.dominio.caja import caja_raiz
from gravitree.dominio.energia import ENERGIA_N_DIRECTA
from gravitree.dominio.fuerzas import acc_directa
from gravitree.dominio.integrador import drift, kick
from gravitree.versiones.secuencial import MotorSecuencial

IO_ERR_ESCRIBIR = -4  # el código que devolvería io; simulacion lo devuelve tal cual


# ---- salidas en memoria ----


class Memoria:
    """Un puerto Salidas que guarda en memoria; cada salida solo si se pide.

    Lleva la cuenta de reunir en `reunidas` (la suben los motores falsos), para saber
    cuántas hubo antes de cada salida.
    """

    def __init__(self, n, acc=True, energia=True, tiempo=True, error_acc=0):
        self.acc = np.zeros((n, 3))
        self.llamadas_acc = 0
        self.reunidas = 0
        self.reunidas_en_acc = -1
        self.error_acc = error_acc
        self.energia = []  # (paso, cinetica, potencial, reunidas hasta aquí)
        self.tiempos = []  # (paso, fase, segundos)
        self.guardar_acc = self._guardar_acc if acc else None
        self.escribir_energia = self._escribir_energia if energia else None
        self.escribir_tiempo = self._escribir_tiempo if tiempo else None

    def _guardar_acc(self, ps):
        self.llamadas_acc += 1
        self.reunidas_en_acc = self.reunidas
        self.acc[ps.perm] = ps.acc  # como guardar_acc de io: la fila perm[k] recibe acc[k]
        return self.error_acc

    def _escribir_energia(self, paso, cinetica, potencial):
        self.energia.append((paso, cinetica, potencial, self.reunidas))
        return 0

    def _escribir_tiempo(self, paso, fase, segundos):
        self.tiempos.append((paso, fase, segundos))
        return 0


# ---- utilidades ----


def parametros(steps, theta):
    return Parametros(input=str(GOLDEN), steps=steps, dt=0.001, eps=0.01, theta=theta, p=1)


def leer_golden():
    """El golden en Particulas, sin io (io es un adaptador y tiene sus propias pruebas)."""
    datos = np.loadtxt(GOLDEN, comments="#")
    ps = particulas_crear(len(datos))
    ps.pos[:] = datos[:, :3]
    ps.v[:] = datos[:, 3:6]
    ps.m[:] = datos[:, 6]
    return ps


class MotorDirecto:
    """Motor de prueba: no ordena ni construye árbol; aceleraciones por suma directa."""

    nombre = "directo"
    reunir = None

    def iniciar(self, par):
        self.eps = par.eps

    def ordenar(self, ps):
        ps.caja = caja_raiz(ps.pos)

    def construir_arbol(self, ps, arbol):
        return arbol

    def aceleraciones(self, arbol, ps):
        acc_directa(ps.pos, ps.m, 0, ps.n, self.eps, ps.acc)

    def kick(self, ps, dt_medio):
        kick(ps.v, ps.acc, dt_medio, 0, ps.n)

    def drift(self, ps, dt):
        drift(ps.pos, ps.v, dt, 0, ps.n)

    def cerrar(self):
        pass


# ---- S4: comunicación interna restada de su fase ----

COMUNICACION_FALSA = 0.25
ESPERA = 0.3


class MotorLento(MotorDirecto):
    """Calcula de verdad, espera ESPERA segundos y declara 0,25 s de comunicación interna,
    como haría un Alltoallv en MPI. Guarda la duración de cada llamada, medida por dentro."""

    nombre = "falso"

    def __init__(self):
        self.duraciones = []

    def aceleraciones(self, arbol, ps):
        t0 = medicion_reloj()
        super().aceleraciones(arbol, ps)
        while medicion_reloj() - t0 < ESPERA:
            time.sleep(0.001)
        medicion_sumar(FASE_COMUNICACION, COMUNICACION_FALSA)
        self.duraciones.append(medicion_reloj() - t0)


def test_s4_comunicacion_interna():
    ps = leer_golden()
    motor = MotorLento()
    par = parametros(2, 0.5)
    mem = Memoria(ps.n, acc=False, energia=False)
    assert simulacion_ejecutar(motor, par, ps, mem) == 0
    assert len(mem.tiempos) == (par.steps + 1) * FASE_CANTIDAD
    assert len(motor.duraciones) == par.steps + 1
    for paso in range(par.steps + 1):
        filas = mem.tiempos[paso * FASE_CANTIDAD : (paso + 1) * FASE_CANTIDAD]
        com = filas[FASE_COMUNICACION][2]
        rec = filas[FASE_RECORRIDO][2]
        # simulacion mide desde afuera: la duración de adentro más la llamada en sí.
        esperado = motor.duraciones[paso] - COMUNICACION_FALSA
        print(f"S4: paso {paso}: comunicacion {com:.6f}, recorrido {rec:.6f} (≥ {esperado:.6f})")
        assert abs(com - COMUNICACION_FALSA) <= 1e-12
        assert esperado <= rec <= esperado + 0.01


# S4b: la resta vale en toda llamada, no solo en aceleraciones. v1 registra comunicación
# dentro de ordenar (copia de partículas) y de construir_arbol (publicación del árbol).
COM_ORDEN = 0.05
COM_CONSTRUCCION = 0.07


class MotorComunicaEnTodas(MotorDirecto):
    """Declara comunicación dentro de ordenar y de construir_arbol, y espera un poco más
    que eso para que la fase quede con un resto positivo. Guarda las duraciones."""

    nombre = "falso"

    def __init__(self):
        self.duraciones = {"orden": [], "construccion": []}

    def _esperar(self, fase, segundos):
        t0 = medicion_reloj()
        while medicion_reloj() - t0 < segundos + 0.02:
            time.sleep(0.001)
        medicion_sumar(FASE_COMUNICACION, segundos)
        self.duraciones[fase].append(medicion_reloj() - t0)

    def ordenar(self, ps):
        super().ordenar(ps)
        self._esperar("orden", COM_ORDEN)

    def construir_arbol(self, ps, arbol):
        self._esperar("construccion", COM_CONSTRUCCION)
        return arbol


def test_s4b_comunicacion_en_ordenar_y_construir():
    ps = leer_golden()
    motor = MotorComunicaEnTodas()
    par = parametros(1, 0.5)
    mem = Memoria(ps.n, acc=False, energia=False)
    assert simulacion_ejecutar(motor, par, ps, mem) == 0
    for paso in range(par.steps + 1):
        filas = mem.tiempos[paso * FASE_CANTIDAD : (paso + 1) * FASE_CANTIDAD]
        assert abs(filas[FASE_COMUNICACION][2] - (COM_ORDEN + COM_CONSTRUCCION)) <= 1e-12
        for fase, com in ((FASE_ORDEN, COM_ORDEN), (FASE_CONSTRUCCION, COM_CONSTRUCCION)):
            nombre = medicion_nombre(fase)
            esperado = motor.duraciones[nombre][paso] - com
            assert esperado <= filas[fase][2] <= esperado + 0.01, f"paso {paso}: {nombre}"


# ---- S5: reunir y la secuencia de llamadas ----


class MotorRegistro(MotorDirecto):
    """Anota una letra por llamada y cuenta las de reunir en la Memoria."""

    nombre = "registro"

    def __init__(self, mem, con_reunir=True):
        self.mem = mem
        self.bitacora = ""
        self.reunir = self._reunir if con_reunir else None

    def _reunir(self, ps):
        self.mem.reunidas += 1
        self.bitacora += "r"

    def iniciar(self, par):
        self.bitacora += "i"
        super().iniciar(par)

    def ordenar(self, ps):
        self.bitacora += "o"
        super().ordenar(ps)

    def construir_arbol(self, ps, arbol):
        self.bitacora += "c"
        return super().construir_arbol(ps, arbol)

    def aceleraciones(self, arbol, ps):
        self.bitacora += "a"
        super().aceleraciones(arbol, ps)

    def kick(self, ps, dt_medio):
        self.bitacora += "k"
        super().kick(ps, dt_medio)

    def drift(self, ps, dt):
        self.bitacora += "d"
        super().drift(ps, dt)

    def cerrar(self):
        self.bitacora += "x"


def correr_registro(acc, energia, tiempo, error_acc=0, con_reunir=True):
    """3 pasos con las salidas pedidas: (código, motor, memoria)."""
    ps = leer_golden()
    mem = Memoria(ps.n, acc, energia, tiempo, error_acc)
    motor = MotorRegistro(mem, con_reunir)
    r = simulacion_ejecutar(motor, parametros(3, 0.5), ps, mem)
    return r, motor, mem


def test_s5_todas_las_salidas():
    r, motor, mem = correr_registro(True, True, True)
    print(f"S5: bitácora {motor.bitacora}")
    assert r == 0
    assert mem.reunidas == 6, "reunir: 1 (dump) + 4 (energía) + 1 (final)"
    assert mem.reunidas_en_acc == 1, "el dump ve 1 reunir antes"
    assert [fila[3] for fila in mem.energia] == [2, 3, 4, 5], "un reunir antes de cada fila"
    # i, fuerzas del paso 0, r del dump, r de la energía 0; luego cada paso
    # k d o c a k r; reunir final y cerrar.
    assert motor.bitacora == "iocarr" + "kdocakr" * 3 + "rx"


@pytest.mark.parametrize(
    "acc, energia, tiempo, reunidas",
    [(True, False, False, 2), (False, True, False, 5), (False, False, True, 1)],
)
def test_s5_reunir_segun_salidas(acc, energia, tiempo, reunidas):
    r, motor, mem = correr_registro(acc, energia, tiempo)
    assert r == 0 and mem.reunidas == reunidas
    if tiempo:
        assert motor.bitacora == "ioca" + "kdocak" * 3 + "rx", "sin reunir extra"


def test_s5_sin_reunir():
    r, motor, mem = correr_registro(True, True, True, con_reunir=False)
    assert r == 0 and mem.reunidas == 0 and "r" not in motor.bitacora
    assert mem.llamadas_acc == 1 and len(mem.energia) == 4
    assert len(mem.tiempos) == 4 * FASE_CANTIDAD


def test_s5_sin_salidas():
    ps = leer_golden()
    motor = MotorRegistro(Memoria(ps.n))
    assert simulacion_ejecutar(motor, parametros(3, 0.5), ps, None) == 0
    # El reunir final no depende de las salidas: junta las partículas al terminar.
    assert motor.bitacora == "ioca" + "kdocak" * 3 + "rx", "sal = None: solo el reunir final"


def test_s5_error_en_guardar_acc():
    r, motor, _ = correr_registro(True, True, True, error_acc=IO_ERR_ESCRIBIR)
    assert r == IO_ERR_ESCRIBIR, "devuelve el código de la salida"
    assert motor.bitacora == "iocarx", "no sigue y cierra el Motor"


def test_s5_cierra_con_excepcion():
    # En Python una llamada puede lanzar una excepción: igual se cierra el Motor.
    ps = leer_golden()
    mem = Memoria(ps.n)
    motor = MotorRegistro(mem)

    def falla(ps):
        raise RuntimeError("falla a propósito")

    mem.guardar_acc = falla
    with pytest.raises(RuntimeError):
        simulacion_ejecutar(motor, parametros(3, 0.5), ps, mem)
    assert motor.bitacora.endswith("x")


# ---- S1 a S3: con el Motor secuencial ----


def test_s1_dump_del_paso_0_contra_directa():
    ps = leer_particulas(str(GOLDEN))
    par = parametros(0, 0.0)
    # La referencia se suma en el orden del archivo, sin árbol.
    ref = np.zeros((ps.n, 3))
    acc_directa(ps.pos, ps.m, 0, ps.n, par.eps, ref)
    mem = Memoria(ps.n, energia=False, tiempo=False)
    assert simulacion_ejecutar(MotorSecuencial(), par, ps, mem) == 0
    assert mem.llamadas_acc == 1
    err = np.linalg.norm(mem.acc - ref, axis=1) / np.linalg.norm(ref, axis=1)
    peor = np.inf if np.any(np.isnan(err)) else float(err.max())
    print(f"S1: máximo error relativo {peor:.3e}")
    assert peor <= 1e-12


def test_s2_conservacion_de_la_energia():
    ps = leer_particulas(str(GOLDEN))
    par = parametros(100, 0.5)
    mem = Memoria(ps.n, acc=False, tiempo=False)
    assert simulacion_ejecutar(MotorSecuencial(), par, ps, mem) == 0
    assert [fila[0] for fila in mem.energia] == list(range(101))
    total = np.array([k + w for _, k, w, _ in mem.energia])
    peor = float(np.max(np.abs((total - total[0]) / total[0])))
    print(f"S2: E0 = {total[0]:.10f}, E100 = {total[-1]:.10f}, máx |ΔE/E0| = {peor:.3e}")
    assert mem.energia[0][1] == 0.0, "el paso 0 está en reposo"
    # Sin esto, un motor que no calcula aceleraciones pasaría: nada se mueve y la energía
    # queda constante. A t = 0,1 las partículas ya cayeron un poco.
    assert mem.energia[-1][1] > 0.0 and mem.energia[-1][2] < mem.energia[0][2]
    assert peor < 1e-3


def test_s3_filas_de_tiempos():
    ps = leer_particulas(str(GOLDEN))
    par = parametros(3, 0.5)
    mem = Memoria(ps.n, acc=False, energia=False)
    assert simulacion_ejecutar(MotorSecuencial(), par, ps, mem) == 0
    nombres = ["orden", "construccion", "recorrido", "integracion", "comunicacion"]
    assert len(mem.tiempos) == (par.steps + 1) * FASE_CANTIDAD
    for k, (paso, fase, segundos) in enumerate(mem.tiempos):
        assert paso == k // FASE_CANTIDAD and fase == nombres[k % FASE_CANTIDAD]
        assert segundos >= 0.0
        if k % FASE_CANTIDAD == FASE_COMUNICACION:
            assert segundos == 0.0, "comunicacion = 0 en la secuencial"
    assert mem.tiempos[FASE_INTEGRACION][2] == 0.0, "paso 0: no hay kick"
    assert mem.tiempos[FASE_CANTIDAD + FASE_RECORRIDO][2] > 0.0


# ---- S8: la energía después de un reunir que cambia n ----

N_S8 = 6000  # > ENERGIA_N_DIRECTA: el potencial va con árbol
N0_S8 = 1500  # las del proceso 0


class MotorParcial(MotorDirecto):
    """Imita al proceso 0 de v2 sin MPI: ordenar ordena las N con la caja global (con el
    Motor secuencial) y deja ps con la vista [:N0_S8]; construir_arbol devuelve el árbol de
    esas N0_S8 (el árbol local); reunir vuelve a poner las N en ps. Guarda el árbol que
    devolvió construir_arbol."""

    nombre = "parcial"

    def __init__(self):
        self.secuencial = MotorSecuencial()
        self.todas = None  # los arreglos de las N, tomados en el primer ordenar
        self.arbol = None

    def iniciar(self, par):
        super().iniciar(par)
        self.secuencial.iniciar(par)

    def _vistas(self, ps, n):
        ps.pos, ps.v, ps.acc, ps.m, ps.claves, ps.perm = (a[:n] for a in self.todas)

    def ordenar(self, ps):
        if self.todas is None:
            self.todas = (ps.pos, ps.v, ps.acc, ps.m, ps.claves, ps.perm)
        self._vistas(ps, N_S8)
        self.secuencial.ordenar(ps)
        self._vistas(ps, N0_S8)

    def construir_arbol(self, ps, arbol):
        self.arbol = self.secuencial.construir_arbol(ps, arbol)
        return self.arbol

    def reunir(self, ps):
        self._vistas(ps, N_S8)


def particulas_s8():
    """N_S8 partículas con velocidad (la cinética no es 0), semilla fija."""
    rng = np.random.default_rng(8)
    ps = particulas_crear(N_S8)
    ps.pos[:] = rng.random((N_S8, 3))
    ps.v[:] = rng.normal(0.0, 0.1, (N_S8, 3))
    ps.m[:] = 1.0 / N_S8
    return ps


def test_s8_energia_con_el_arbol_de_las_reunidas():
    assert N_S8 > ENERGIA_N_DIRECTA
    par = parametros(0, 0.5)
    ref = Memoria(N_S8, acc=False, tiempo=False)
    assert simulacion_ejecutar(MotorSecuencial(), par, particulas_s8(), ref) == 0

    motor = MotorParcial()
    ps = particulas_s8()
    mem = Memoria(N_S8, acc=False, tiempo=False)
    assert simulacion_ejecutar(motor, par, ps, mem) == 0
    enteros = motor.arbol[0]
    assert enteros[FILA_CUENTA, 0] == N0_S8, "el árbol del paso es solo de las del proceso 0"
    assert ps.n == N_S8, "reunir dejó las N en ps"

    (_, k, w, _), (_, k_ref, w_ref, _) = mem.energia[0], ref.energia[0]
    print(f"S8: cinética {k!r} / {k_ref!r}, potencial {w!r} / {w_ref!r}")
    assert k == k_ref and w == w_ref, "potencial_bh con el árbol de las N reunidas, bit a bit"
