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
from gravitree.aplicacion.parametros import param_extra
from gravitree.dominio.caja import caja_raiz
from gravitree.dominio.esencial import caja_ajustada
from gravitree.dominio.integrador import drift, kick
from gravitree.dominio.morton import claves_morton
from gravitree.dominio.orden import ordenar_por_clave, permutar
from gravitree.versiones.v2_mpi.particion import contar_menores, particion_conteo
from gravitree.versiones.v2_mpi.particulas_locales import (
    PocasParticulas,
    buffers_asegurar,
    buffers_crear,
    primer_reparto,
    vistas_asignar,
)

COLUMNAS = 7  # lo que viaja por partícula en float64: pos (3), v (3) y m (1)
PARTICIONES = ("conteo",)  # costo llega en el paso 16 (decisión k)


def _crecer(arreglo, filas):
    """arreglo si tiene al menos filas filas; si no, uno nuevo de max(2·len, filas), sin
    conservar los datos (son buffers de envío y recepción)."""
    if len(arreglo) >= filas:
        return arreglo
    return np.empty((max(2 * len(arreglo), filas),) + arreglo.shape[1:], arreglo.dtype)


def _desplazamientos(cuentas):
    """Dónde empieza el bloque de cada proceso en un Alltoallv."""
    return np.concatenate([[0], np.cumsum(cuentas)[:-1]])


class MotorMPI:
    nombre = "mpi"
    reunir = None  # paso 12

    def __init__(self):
        self.theta = 0.5
        self.eps = 0.01
        self.comm = None
        self.rank = 0
        self.size = 1
        self.medir_bytes = False
        self._liberar()

    def _liberar(self):
        """Buffers sin reservar y sin repartir; sirve dos veces seguidas."""
        self.repartido = False
        self.n_total = 0
        self.buf = buffers_crear(0)  # las partículas locales; ps son vistas [:n]
        self.tmp = buffers_crear(0)  # destino de permutar en _ordenar_local
        self.envio = np.empty((0, COLUMNAS))
        self.recibo = np.empty((0, COLUMNAS))
        self.recibo_perm = np.empty(0, dtype=np.int64)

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
        if par.p != self.size:
            self._salir(
                MAIN_ERR_PARAMETROS,
                f"-p {par.p} no coincide con el número de procesos ({self.size})",
            )
        particion = param_extra(par, "particion", PARTICIONES[0])
        if particion == "costo":
            self._salir(MAIN_ERR_PARAMETROS, "--particion costo no está implementada todavía")
        if particion not in PARTICIONES:
            self._salir(MAIN_ERR_PARAMETROS, f'--particion debe ser conteo: "{particion}"')
        # Sin valor, como --medir-reserva: cli la guarda como "1"; otro valor es un error,
        # para que --medir-bytes 0 no mida en silencio.
        medir = param_extra(par, "medir-bytes", None)
        if medir is not None and medir != "1":
            self._salir(MAIN_ERR_PARAMETROS, f'--medir-bytes no lleva valor: "{medir}"')
        self.medir_bytes = medir is not None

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

    def _intercambiar(self, ps):
        """Partición exacta por conteo y Alltoallv de pos, v, m y perm. Deja en ps las
        vistas de lo recibido, en el orden de llegada (todavía sin ordenar)."""
        comm = self.comm

        def contar_global(candidatos):
            total = np.empty(len(candidatos), dtype=np.int64)
            self._mpi(comm.Allreduce, contar_menores(ps.claves, candidatos), total, op=MPI.SUM)
            return total

        def juntar_iguales(iguales):
            todas = np.empty((self.size, len(iguales)), dtype=np.int64)
            self._mpi(comm.Allgather, np.ascontiguousarray(iguales), todas)
            return todas

        envia, _ = particion_conteo(
            ps.claves, self.n_total, self.size, self.rank, contar_global, juntar_iguales
        )
        recibe = np.empty(self.size, dtype=np.int64)
        self._mpi(comm.Alltoall, envia, recibe)

        n, n_nuevo = ps.n, int(recibe.sum())
        self.envio = _crecer(self.envio, n)
        envio = self.envio[:n]
        envio[:, 0:3] = ps.pos
        envio[:, 3:6] = ps.v
        envio[:, 6] = ps.m
        self.recibo = _crecer(self.recibo, n_nuevo)
        self.recibo_perm = _crecer(self.recibo_perm, n_nuevo)
        recibo, recibo_perm = self.recibo[:n_nuevo], self.recibo_perm[:n_nuevo]
        e, r = envia * COLUMNAS, recibe * COLUMNAS
        self._mpi(
            comm.Alltoallv,
            [envio, (e, _desplazamientos(e)), MPI.DOUBLE],
            [recibo, (r, _desplazamientos(r)), MPI.DOUBLE],
        )
        self._mpi(
            comm.Alltoallv,
            [ps.perm, (envia, _desplazamientos(envia)), MPI.INT64_T],
            [recibo_perm, (recibe, _desplazamientos(recibe)), MPI.INT64_T],
        )

        buffers_asegurar(self.buf, n_nuevo)
        vistas_asignar(ps, self.buf, n_nuevo)
        ps.pos[:] = recibo[:, 0:3]
        ps.v[:] = recibo[:, 3:6]
        ps.m[:] = recibo[:, 6]
        ps.perm[:] = recibo_perm

    def ordenar(self, ps):
        """Caja global, orden local, partición e intercambio, y el orden de lo recibido.
        Con p = 1 no hay partición ni intercambio (decisión o)."""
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
            self._intercambiar(ps)
            self._ordenar_local(ps, caja)  # mezcla los tramos recibidos
        ps.caja = caja

    def construir_arbol(self, ps, arbol):
        raise NotImplementedError("v2: construir_arbol llega en el paso 11")

    def aceleraciones(self, arbol, ps):
        raise NotImplementedError("v2: aceleraciones llega en el paso 11")

    def kick(self, ps, dt_medio):
        kick(ps.v, ps.acc, dt_medio, 0, ps.n)

    def drift(self, ps, dt):
        drift(ps.pos, ps.v, dt, 0, ps.n)

    def cerrar(self):
        """Libera los buffers. Nunca se comunica (ver «Salida con error»)."""
        self._liberar()
