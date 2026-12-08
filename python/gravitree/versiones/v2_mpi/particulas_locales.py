"""particulas_locales: buffers con capacidad, vistas [:n] y el primer reparto de v2.

Capa 4 (versiones), sin MPI: lo usa el MotorMPI y se prueba sin mpirun. Ver
docs/ALGORITMO.md, «Plan de paralelización de v2» (decisiones c y f) y la «Regla para
v2» del módulo 1.

En v2 el número de partículas de cada proceso cambia de un paso a otro. El motor guarda
buffers con capacidad, que solo crecen, y los campos de ps son vistas [:n] de ellos: al
cambiar n se reasigna la vista (ps.pos = buf.pos[:n]), no se copia la memoria. ps.n
sigue siendo m.shape[0], así que sigue a la vista.
"""

from dataclasses import dataclass

import numpy as np

# Los campos de Particulas que viven en los buffers, en el orden de la dataclass.
CAMPOS = ("pos", "v", "acc", "m", "claves", "perm")


class PocasParticulas(Exception):
    """N < p: la partición exacta dejaría procesos sin partículas (decisión l).

    La lanza primer_reparto en todos los procesos por igual, porque todos leen el mismo
    archivo. Convertirla en el código 1 le toca al motor.
    """

    def __init__(self, n, p):
        super().__init__(f"hay {n} partículas y {p} procesos: se necesita N >= p")
        self.n = n
        self.p = p


@dataclass(slots=True)
class Buffers:
    """Los arreglos de las partículas locales, con capacidad filas cada uno."""

    pos: np.ndarray
    v: np.ndarray
    acc: np.ndarray
    m: np.ndarray
    claves: np.ndarray
    perm: np.ndarray

    @property
    def capacidad(self):
        return self.m.shape[0]


def buffers_crear(capacidad):
    """Buffers en cero para capacidad partículas (puede ser 0: sin reservar)."""
    return Buffers(
        pos=np.zeros((capacidad, 3)),
        v=np.zeros((capacidad, 3)),
        acc=np.zeros((capacidad, 3)),
        m=np.zeros(capacidad),
        claves=np.zeros(capacidad, dtype=np.uint64),
        perm=np.zeros(capacidad, dtype=np.int64),
    )


def buffers_asegurar(buf, necesario):
    """Que quepan necesario partículas. Si no caben, cada buffer se reemplaza por uno de
    max(2·capacidad, necesario) filas, con las capacidad filas viejas copiadas al
    principio (como el árbol: crecer al doble deja pocas reservas en toda la corrida).

    Las vistas que hubiera sobre los buffers viejos quedan sueltas: después de crecer,
    quien llama vuelve a asignar las de ps con vistas_asignar.
    """
    capacidad = buf.capacidad
    if necesario <= capacidad:
        return
    nuevos = buffers_crear(max(2 * capacidad, necesario))
    for campo in CAMPOS:
        getattr(nuevos, campo)[:capacidad] = getattr(buf, campo)
        setattr(buf, campo, getattr(nuevos, campo))


def crecer(arreglo, filas, conservar):
    """arreglo si tiene al menos filas filas; si no, uno de max(2·len, filas) filas, con
    las viejas copiadas al principio si conservar."""
    if len(arreglo) >= filas:
        return arreglo
    nuevo = np.empty((max(2 * len(arreglo), filas),) + arreglo.shape[1:], arreglo.dtype)
    if conservar:
        nuevo[: len(arreglo)] = arreglo
    return nuevo


def vistas_asignar(ps, buf, n):
    """Los campos de ps pasan a ser las vistas [:n] de los buffers (n <= capacidad). No
    copia nada; ps.caja no cambia."""
    for campo in CAMPOS:
        setattr(ps, campo, getattr(buf, campo)[:n])


def tramo(n_total, r, p):
    """Filas [N·r/p, N·(r+1)/p) del proceso r de p: los p tramos cubren [0, N) en orden.

    Es la misma cuenta del tramo k de la partición por conteo (decisión b).
    """
    return n_total * r // p, n_total * (r + 1) // p


def primer_reparto(ps, buf, r, p):
    """El proceso r se queda con su tramo de las N filas que leyó main_gravitree.

    Copia pos, v, acc y m de esas filas a los buffers (que crecen si hace falta), pone
    perm = las filas del archivo y claves en 0 (las calcula ordenar), y deja en ps las
    vistas [:n]. Los arreglos de las N quedan sin referencias desde ps, así que se pueden
    liberar. Devuelve n. Si N < p, lanza PocasParticulas sin tocar ps ni los buffers.
    """
    n_total = ps.n
    if n_total < p:
        raise PocasParticulas(n_total, p)
    desde, hasta = tramo(n_total, r, p)
    n = hasta - desde
    buffers_asegurar(buf, n)
    for campo in ("pos", "v", "acc", "m"):
        getattr(buf, campo)[:n] = getattr(ps, campo)[desde:hasta]
    buf.claves[:n] = 0
    buf.perm[:n] = np.arange(desde, hasta, dtype=np.int64)
    vistas_asignar(ps, buf, n)
    return n
