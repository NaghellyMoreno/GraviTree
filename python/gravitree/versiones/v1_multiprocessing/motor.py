"""motor: Motor de v1 multiprocessing. Ver docs/ALGORITMO.md («v1 multiprocessing»).

Capa 4 (versiones). Un Pool de p procesos hijos, creado en iniciar y cerrado en cerrar;
el principal solo coordina (a diferencia de v4, donde el principal es el hilo 0).

- ordenar y construir_arbol: en el principal, con un MotorSecuencial interno (el mismo
  código ya probado, no una copia). Es la fracción secuencial de v1.
- aceleraciones: acc_rango repartido en K = TROZOS_POR_PROCESO · p trozos contiguos en
  orden Morton, que los hijos toman a medida que se desocupan (Pool.map, chunksize=1).
- kick y drift: en el principal (O(N), una fracción mínima del paso).

--estrategia dice cómo llega el árbol a los hijos:
- compartida: el principal publica el árbol y las partículas en bloques de SharedMemory
  y los hijos los leen.
- local: las partículas (pos, m, claves) van en bloques; cada hijo reconstruye su propio
  árbol con arbol_construir, a la vez que el principal construye el suyo (que el puerto
  devuelve y que potencial_bh usa).
- mensajes: sin memoria compartida. En aceleraciones el principal serializa el árbol,
  pos y m y se los manda a cada hijo; los hijos devuelven sus filas de acc.

Lo que el principal gasta en mover datos (copias a los bloques y de vuelta, pickle del
mensaje, filas devueltas) se registra con medicion_sumar(FASE_COMUNICACION), y
simulacion lo resta de la fase que lo contiene. La deserialización en los hijos no la
ve el principal: queda en recorrido.
"""

import dataclasses
import multiprocessing
import pickle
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

# aceleraciones se reparte en K = TROZOS_POR_PROCESO · p trozos contiguos en orden Morton.
# Con un trozo por proceso, el más lento (la parte densa de cúmulos o concentrado) marca
# el tiempo de todos; con 8 por proceso, el que termina antes toma otro trozo y el
# desbalance queda acotado a un trozo, unas N/(8p) partículas. Más trozos casi no
# balancean más y cada uno cuesta un mensaje de ida y vuelta al Pool.
TROZOS_POR_PROCESO = 8

# Espera máxima en la barrera de local y mensajes, en segundos. Un paso con N = 200 000
# y p = 1 cuesta unos 2 s, así que 60 s solo se alcanzan si un hijo murió o se colgó.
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
        self._barrera = None
        self._bloques = Bloques()
        self._desc = {}  # nombre lógico → descriptor del bloque, para las tareas

    def iniciar(self, par):
        estrategia = param_extra(par, "estrategia", ESTRATEGIAS[0])
        if estrategia not in ESTRATEGIAS:
            validas = ", ".join(ESTRATEGIAS)
            mensaje = f'multiprocessing: --estrategia debe ser {validas}: "{estrategia}"'
            print(mensaje, file=sys.stderr)
            sys.exit(MAIN_ERR_PARAMETROS)  # código 2, como un --schedule inválido en v3
        self.estrategia = estrategia
        self.p = par.p
        self.theta = par.theta
        self.eps = par.eps
        # La secuencial avisa si p != 1; aquí p es de los hijos, no de ella.
        self._sec.iniciar(dataclasses.replace(par, p=1))
        try:
            contexto = multiprocessing.get_context("spawn")  # el mismo en macOS y Linux
            self._barrera = contexto.Barrier(self.p, timeout=BARRERA_SEGUNDOS)
            argumentos = (self.theta, self.eps, self._barrera)
            self._pool = contexto.Pool(
                self.p, initializer=trabajador.iniciar_hijo, initargs=argumentos
            )
        except BaseException:
            self.cerrar()  # lo que alcanzó a crearse
            raise

    def ordenar(self, ps):
        self._sec.ordenar(ps)
        if self.estrategia == "mensajes":
            return  # las partículas viajan con el árbol, en aceleraciones
        t0 = medicion_reloj()
        self._desc["pos"] = self._bloques.publicar("pos", ps.pos)
        self._desc["m"] = self._bloques.publicar("m", ps.m)
        if self.estrategia == "local":
            self._desc["claves"] = self._bloques.publicar("claves", ps.claves)
        self._desc["acc"] = self._bloques.reservar("acc", ps.acc.shape, np.float64)
        medicion_sumar(FASE_COMUNICACION, medicion_reloj() - t0)

    def construir_arbol(self, ps, arbol):
        if self.estrategia == "local":
            # Los hijos reconstruyen mientras el principal construye el suyo.
            tareas = [(self._desc, ps.caja)] * self.p
            hijos = self._pool.map_async(trabajador.construir_local, tareas, chunksize=1)
            arbol = self._sec.construir_arbol(ps, arbol)
            hijos.get()  # si un hijo falló o la barrera venció, lanza aquí
            return arbol
        arbol = self._sec.construir_arbol(ps, arbol)
        if self.estrategia == "compartida":
            t0 = medicion_reloj()
            n = int(arbol[7][EST_N_NODOS])
            self._desc["enteros"] = self._bloques.publicar("enteros", arbol[0][:, :n])
            self._desc["reales"] = self._bloques.publicar("reales", arbol[1][:, :n])
            medicion_sumar(FASE_COMUNICACION, medicion_reloj() - t0)
        return arbol

    def aceleraciones(self, arbol, ps):
        rangos = trozos(ps.n, TROZOS_POR_PROCESO * self.p)
        if self.estrategia == "mensajes":
            self._acc_mensajes(arbol, ps, rangos)
            return
        tarea = (
            trabajador.acc_compartida if self.estrategia == "compartida" else trabajador.acc_local
        )
        self._pool.map(tarea, [(self._desc, d, h) for d, h in rangos], chunksize=1)
        t0 = medicion_reloj()
        ps.acc[:] = self._bloques.vista(self._desc["acc"])
        medicion_sumar(FASE_COMUNICACION, medicion_reloj() - t0)

    def _acc_mensajes(self, arbol, ps, rangos):
        """Un mensaje por hijo con el árbol, pos y m (barrera); después, los trozos."""
        t0 = medicion_reloj()
        n = int(arbol[7][EST_N_NODOS])
        datos = (arbol[0][:, :n].copy(), arbol[1][:, :n].copy(), ps.pos, ps.m)
        mensaje = pickle.dumps(datos, protocol=pickle.HIGHEST_PROTOCOL)
        medicion_sumar(FASE_COMUNICACION, medicion_reloj() - t0)
        self._pool.map(trabajador.recibir_mensaje, [mensaje] * self.p, chunksize=1)
        del mensaje
        filas = self._pool.map(trabajador.acc_mensajes, rangos, chunksize=1)
        t0 = medicion_reloj()
        for desde, acc in filas:
            ps.acc[desde : desde + acc.shape[0]] = acc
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
        self._barrera = None
        self._bloques.liberar_todos()
        self._desc = {}
        self._sec.cerrar()

    def bloques(self):
        """Nombre lógico → nombre de SharedMemory de los bloques vivos (para las pruebas)."""
        return self._bloques.nombres()
