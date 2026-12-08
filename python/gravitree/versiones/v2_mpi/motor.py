"""motor: Motor de v2 MPI. Ver docs/ALGORITMO.md («Plan de paralelización de v2»).

Capa 4 (versiones). Cada proceso de MPI tiene un tramo de la curva Morton: sus
partículas viven en buffers con capacidad (particulas_locales) y ps son vistas [:n].
Estado en el objeto, como la secuencial. Usa MPI.COMM_WORLD sin Dup (decisión n), y
solo los métodos en mayúscula de mpi4py (búferes de NumPy, sin pickle). Cada llamada
MPI se mide con medicion_sumar(FASE_COMUNICACION), y simulacion la resta de su fase.
"""

import sys

import numpy as np
from mpi4py import MPI

from gravitree.adaptadores.cli import MAIN_ERR_EJECUCION, MAIN_ERR_PARAMETROS
from gravitree.aplicacion.medicion import FASE_COMUNICACION, medicion_reloj, medicion_sumar
from gravitree.dominio.arbol import EST_N_NODOS, arbol_construir
from gravitree.dominio.caja import caja_raiz
from gravitree.dominio.esencial import caja_ajustada
from gravitree.dominio.fuerzas import acc_indices
from gravitree.dominio.integrador import drift, kick
from gravitree.dominio.morton import claves_morton
from gravitree.dominio.orden import ordenar_por_clave, permutar
from gravitree.versiones.v2_mpi.esencial_local import (
    COLUMNAS_LET,
    Esencial,
    combinado_armar,
    let_empacar,
)
from gravitree.versiones.v2_mpi.intercambio import Intercambio, desplazamientos, intercambiar
from gravitree.versiones.v2_mpi.opciones import Bytes, opciones_validar
from gravitree.versiones.v2_mpi.particulas_locales import (
    PocasParticulas,
    buffers_asegurar,
    buffers_crear,
    crecer,
    primer_reparto,
    vistas_asignar,
)
from gravitree.versiones.v2_mpi.reunion import REUNIR_COLUMNAS, reunir_en_0


class MotorMPI:
    nombre = "mpi"

    def __init__(self):
        self.theta = 0.5
        self.eps = 0.01
        self.comm = None
        self.rank = 0
        self.size = 1
        self.bytes = None  # los contadores de --medir-bytes, solo con la opción
        self._liberar()

    def _liberar(self):
        """Buffers sin reservar y sin repartir; sirve dos veces seguidas."""
        self.repartido = False
        self.reunido = False  # el 0 tiene las N en ps, hasta la próxima llamada
        self.n0 = 0  # n del tramo propio, para volver a [:n0] después de reunir
        self.n_total = 0
        self.reunir_filas = np.empty((0, REUNIR_COLUMNAS))
        self.buf = buffers_crear(0)  # las partículas locales; ps son vistas [:n]
        self.tmp = buffers_crear(0)  # destino de permutar en _ordenar_local
        self.intercambio = Intercambio()  # buffers del Alltoallv de ordenar
        self.esencial = Esencial()  # buffers de la LET y del árbol combinado
        self.recibo_let = np.empty((0, COLUMNAS_LET))
        self.combinado = None  # (arbol, pos, m, locales) de construir_arbol
        self.n_nodos = np.zeros(0, dtype=np.int64)  # del árbol local de cada proceso

    def _mpi(self, llamada, *args, **kwargs):
        """Una llamada MPI, medida como comunicación interna."""
        t0 = medicion_reloj()
        resultado = llamada(*args, **kwargs)
        medicion_sumar(FASE_COMUNICACION, medicion_reloj() - t0)
        return resultado

    def _salir(self, codigo, mensaje):
        """Salida con error en todos los procesos, que llegan aquí por la misma condición:
        el 0 imprime con flush, Barrier (para que nadie aborte antes de que el mensaje
        salga) y todos hacen sys.exit, que el runner de mpi4py convierte en MPI_Abort."""
        if self.rank == 0:
            print(f"mpi: {mensaje}", file=sys.stderr, flush=True)
        self.comm.Barrier()
        sys.exit(codigo)

    def iniciar(self, par):
        """Lee θ, ε, rank y size, y valida -p, --particion y --medir-bytes (código 2)."""
        self.theta = par.theta
        self.eps = par.eps
        self.comm = MPI.COMM_WORLD
        self.rank = self.comm.Get_rank()
        self.size = self.comm.Get_size()
        self._liberar()
        mensaje, medir_bytes = opciones_validar(par, self.size)
        if mensaje is not None:
            self._salir(MAIN_ERR_PARAMETROS, mensaje)
        self.bytes = Bytes(self.rank) if medir_bytes else None

    def _caja_global(self, ps):
        """caja_raiz de los 2 extremos globales: igual bit a bit a la de las N (MPI0)."""
        local = np.array(caja_ajustada(ps.pos, 0, ps.n))
        local[3:] = -local[3:]  # un solo Allreduce(MIN): mínimos y −máximos
        glob = np.empty(6)
        self._mpi(self.comm.Allreduce, local, glob, op=MPI.MIN)
        extremos = np.array([glob[:3], -glob[3:]])
        return caja_raiz(extremos)

    def _ordenar_local(self, ps, caja):
        """claves_morton, ordenar_por_clave y permutar en [0, n), en el lugar, como la
        secuencial. acc no se permuta: aceleraciones la reescribe antes de usarla."""
        n = ps.n
        buffers_asegurar(self.tmp, n)
        claves = self.tmp.claves[:n]
        claves_morton(ps.pos, caja, 0, n, claves)
        orden = ordenar_por_clave(claves)
        for campo, tmp in ((ps.pos, self.tmp.pos), (ps.v, self.tmp.v), (ps.m, self.tmp.m)):
            permutar(campo, orden, 0, n, tmp[:n])
            campo[:] = tmp[:n]
        permutar(claves, orden, 0, n, ps.claves)
        permutar(ps.perm, orden, 0, n, self.tmp.perm[:n])
        ps.perm[:] = self.tmp.perm[:n]

    def _volver(self, ps):
        """Después de reunir, toda llamada del Motor salvo reunir y cerrar empieza
        volviendo a la vista [:n0] de su tramo. Es O(1): solo cambian las vistas, y en el
        0 las n0 primeras filas siguen siendo las suyas."""
        if self.reunido:
            if self.rank == 0:
                vistas_asignar(ps, self.buf, self.n0)
            self.reunido = False

    def reunir(self, ps):
        """Junta las N en el 0 (reunion.reunir_en_0). Idempotente: si ya está reunido no
        hace nada."""
        if self.reunido:
            return
        n = ps.n
        self.reunir_filas = reunir_en_0(
            self.reunir_filas, self.comm, self._mpi, ps, self.buf, self.n_total
        )
        if self.rank == 0:
            self.n0 = n
        self.reunido = True

    def ordenar(self, ps):
        """Caja global, orden local, partición e intercambio, y el orden de lo recibido.
        Con p = 1 no hay partición ni intercambio (decisión o)."""
        self._volver(ps)
        if not self.repartido:
            self.n_total = ps.n
            try:
                primer_reparto(ps, self.buf, self.rank, self.size)
            except PocasParticulas as e:
                self._salir(MAIN_ERR_EJECUCION, str(e))  # decisión l, código 1
            self.repartido = True
        caja = self._caja_global(ps)
        self._ordenar_local(ps, caja)
        if self.size > 1:
            recibe = intercambiar(
                self.intercambio, self.comm, self._mpi, ps, self.buf, self.n_total
            )
            self._ordenar_local(ps, caja)  # mezcla los tramos recibidos
            if self.bytes is not None:
                self.bytes.sumar_migracion(recibe)
        if self.bytes is not None:
            self.bytes.n_local = ps.n
        ps.caja = caja

    def construir_arbol(self, ps, arbol):
        """El árbol local (el que se devuelve a simulacion), la LET para cada proceso y el
        árbol combinado de las locales y la LET recibida (decisión d), que se guarda en el
        motor. Con p = 1 no hay LET: el combinado es el local (decisión p)."""
        self._volver(ps)
        n = ps.n
        arbol = arbol_construir(arbol, ps.pos, ps.m, ps.claves, ps.caja)
        if self.size == 1:
            self.combinado = (arbol, ps.pos, ps.m, np.arange(n, dtype=np.int64))
            return arbol

        # La caja ajustada y el n_nodos del árbol local de cada proceso: 7 float64.
        mio = np.array([*caja_ajustada(ps.pos, 0, n), arbol[7][EST_N_NODOS]], dtype=np.float64)
        todas = np.empty((self.size, 7))
        self._mpi(self.comm.Allgather, mio, todas)
        self.n_nodos = todas[:, 6].astype(np.int64)

        envia = np.zeros(self.size, dtype=np.int64)
        desde = 0
        for r in range(self.size):  # contiguo por destino, en orden de proceso
            if r != self.rank:
                caja_r = tuple(float(x) for x in todas[r, :6])
                est = self.esencial
                envia[r] = let_empacar(est, arbol, ps.pos, ps.m, caja_r, self.theta, desde)
                desde += envia[r]
        recibe = np.empty(self.size, dtype=np.int64)
        self._mpi(self.comm.Alltoall, envia, recibe)
        if self.bytes is not None:
            self.bytes.sumar_let(recibe, self.n_nodos)

        k = int(recibe.sum())
        self.recibo_let = crecer(self.recibo_let, k, False)
        recibo = self.recibo_let[:k]
        e, r = envia * COLUMNAS_LET, recibe * COLUMNAS_LET
        self._mpi(
            self.comm.Alltoallv,
            [self.esencial.envio[:desde], (e, desplazamientos(e)), MPI.DOUBLE],
            [recibo, (r, desplazamientos(r)), MPI.DOUBLE],
        )
        self.combinado = combinado_armar(self.esencial, ps.pos, ps.m, recibo, ps.caja)
        return arbol

    def aceleraciones(self, arbol, ps):
        """acc_indices sobre las locales en el árbol combinado; arbol (el local) no se usa."""
        self._volver(ps)
        arbol_c, pos_c, m_c, locales = self.combinado
        est = self.esencial
        est.acc = crecer(est.acc, len(m_c), False)
        acc_c = est.acc[: len(m_c)]
        acc_indices(arbol_c, pos_c, m_c, locales, 0, ps.n, self.theta, self.eps, acc_c, None)
        ps.acc[:] = acc_c[locales]

    def kick(self, ps, dt_medio):
        self._volver(ps)
        kick(ps.v, ps.acc, dt_medio, 0, ps.n)

    def drift(self, ps, dt):
        self._volver(ps)
        drift(ps.pos, ps.v, dt, 0, ps.n)

    def cerrar(self):
        """Con --medir-bytes, imprime la línea de este proceso (con flush). Libera los
        buffers. Nunca se comunica (ver «Salida con error»)."""
        if self.bytes is not None:
            print(self.bytes.linea(), file=sys.stderr, flush=True)
            self.bytes = None
        self._liberar()
