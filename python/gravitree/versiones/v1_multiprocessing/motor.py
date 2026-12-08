"""motor: Motor de v1 multiprocessing. Ver docs/ALGORITMO.md («v1 multiprocessing»).

Capa 4 (versiones). Un Pool de p procesos hijos, creado en iniciar y cerrado en cerrar;
el principal solo coordina (a diferencia de v4, donde el principal es el hilo 0).

- ordenar y construir_arbol: en el principal, con un MotorSecuencial interno (el mismo
  código ya probado, no una copia). Es la fracción secuencial de v1.
- aceleraciones: acc_rango repartido en K = TROZOS_POR_PROCESO · p trozos contiguos en
  orden Morton, que los hijos toman a medida que se desocupan (Pool.map, chunksize=1).
- kick y drift: en el principal (O(N), una fracción mínima del paso).

--estrategia dice cómo llega el árbol a los hijos. compartida: el principal publica el
árbol y las partículas en bloques de SharedMemory y los hijos los leen.

Lo que el principal gasta en mover datos (copias a los bloques y de vuelta) se registra
con medicion_sumar(FASE_COMUNICACION), y simulacion lo resta de la fase que lo contiene.
"""

import dataclasses
import multiprocessing
import sys

import numpy as np

from gravitree.adaptadores.cli import MAIN_ERR_PARAMETROS
from gravitree.aplicacion.medicion import FASE_COMUNICACION, medicion_reloj, medicion_sumar
from gravitree.aplicacion.parametros import param_extra
from gravitree.dominio.arbol import EST_N_NODOS
from gravitree.versiones.secuencial import MotorSecuencial
from gravitree.versiones.v1_multiprocessing import trabajador
from gravitree.versiones.v1_multiprocessing.bloques import Bloques

# Valores de --estrategia; el primero es el por defecto (docs/ALGORITMO.md).
ESTRATEGIAS = ("compartida", "local", "mensajes")
_IMPLEMENTADAS = ("compartida",)

# aceleraciones se reparte en K = TROZOS_POR_PROCESO · p trozos contiguos en orden Morton.
# Con un trozo por proceso, el más lento (la parte densa de cúmulos o concentrado) marca
# el tiempo de todos; con 8 por proceso, el que termina antes toma otro trozo y el
# desbalance queda acotado a un trozo, unas N/(8p) partículas. Más trozos casi no
# balancean más y cada uno cuesta un mensaje de ida y vuelta al Pool.
TROZOS_POR_PROCESO = 8

# Espera máxima en la barrera de local y mensajes, en segundos.
BARRERA_SEGUNDOS = 60.0


def trozos(n, k):
    """Los k trozos contiguos [n·j/k, n·(j+1)/k) no vacíos, en orden."""
    limites = [n * j // k for j in range(k + 1)]
    return [(d, h) for d, h in zip(limites[:-1], limites[1:], strict=True) if d < h]


class MotorMultiprocessing:
    nombre = "multiprocessing"
    reunir = None  # solo MPI

    def __init__(self):
        self._sec = MotorSecuencial()
        self._pool = None
        self._bloques = Bloques()
        self._desc = {}  # nombre lógico → descriptor del bloque, para las tareas

    def iniciar(self, par):
        estrategia = param_extra(par, "estrategia", ESTRATEGIAS[0])
        if estrategia not in ESTRATEGIAS:
            validas = ", ".join(ESTRATEGIAS)
            mensaje = f'multiprocessing: --estrategia debe ser {validas}: "{estrategia}"'
            print(mensaje, file=sys.stderr)
            sys.exit(MAIN_ERR_PARAMETROS)  # código 2, como un --schedule inválido en v3
        if estrategia not in _IMPLEMENTADAS:
            raise NotImplementedError(f"multiprocessing: --estrategia {estrategia} aún no existe")
        self.estrategia = estrategia
        self.p = par.p
        self.theta = par.theta
        self.eps = par.eps
        # La secuencial avisa si p != 1; aquí p es de los hijos, no de ella.
        self._sec.iniciar(dataclasses.replace(par, p=1))
        try:
            contexto = multiprocessing.get_context("spawn")  # el mismo en macOS y Linux
            self._pool = contexto.Pool(
                self.p, initializer=trabajador.iniciar_hijo, initargs=(self.theta, self.eps)
            )
        except BaseException:
            self.cerrar()  # lo que alcanzó a crearse
            raise

    def ordenar(self, ps):
        self._sec.ordenar(ps)
        t0 = medicion_reloj()
        self._desc["pos"] = self._bloques.publicar("pos", ps.pos)
        self._desc["m"] = self._bloques.publicar("m", ps.m)
        self._desc["acc"] = self._bloques.reservar("acc", ps.acc.shape, np.float64)
        medicion_sumar(FASE_COMUNICACION, medicion_reloj() - t0)

    def construir_arbol(self, ps, arbol):
        arbol = self._sec.construir_arbol(ps, arbol)
        t0 = medicion_reloj()
        n = int(arbol[7][EST_N_NODOS])
        self._desc["enteros"] = self._bloques.publicar("enteros", arbol[0][:, :n])
        self._desc["reales"] = self._bloques.publicar("reales", arbol[1][:, :n])
        medicion_sumar(FASE_COMUNICACION, medicion_reloj() - t0)
        return arbol

    def aceleraciones(self, arbol, ps):
        tareas = [(self._desc, d, h) for d, h in trozos(ps.n, TROZOS_POR_PROCESO * self.p)]
        self._pool.map(trabajador.acc_compartida, tareas, chunksize=1)
        t0 = medicion_reloj()
        ps.acc[:] = self._bloques.vista(self._desc["acc"])
        medicion_sumar(FASE_COMUNICACION, medicion_reloj() - t0)

    def kick(self, ps, dt_medio):
        self._sec.kick(ps, dt_medio)

    def drift(self, ps, dt):
        self._sec.drift(ps, dt)

    def cerrar(self):
        """Termina los hijos y libera todos los bloques. Sirve dos veces seguidas y
        después de un iniciar a medias."""
        if self._pool is not None:
            self._pool.terminate()
            self._pool.join()
            self._pool = None
        self._bloques.liberar_todos()
        self._desc = {}
        self._sec.cerrar()

    def bloques(self):
        """Nombre lógico → nombre de SharedMemory de los bloques vivos (para las pruebas)."""
        return self._bloques.nombres()
