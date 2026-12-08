"""motor: el puerto Motor, que implementa cada versión. Traducción de motor.h.

Capa 2 (aplicación). simulacion solo llama a estos miembros; cada versión entrega su
motor. Ver docs/ARQUITECTURA.md («El puerto Motor»).

Diferencia con C: construir_arbol recibe el árbol y DEVUELVE el árbol, porque en Python
puede crecer y ser otra tupla (ver dominio/arbol.py). simulacion lo crea con arbol_crear
y se queda siempre con el que le devuelven, igual que en C es su dueña.
"""

from collections.abc import Callable
from typing import Protocol

from gravitree.aplicacion.parametros import Parametros
from gravitree.aplicacion.particulas import Particulas


class Motor(Protocol):
    nombre: str  # "secuencial", "multiprocessing", "mpi"
    reunir: Callable[[Particulas], None] | None  # solo MPI; None en las demás

    def iniciar(self, par: Parametros) -> None:
        """Crea procesos, pools, etc.; p sale de par.p (en MPI, del comunicador)."""

    def ordenar(self, ps: Particulas) -> None:
        """Claves Morton + orden; escribe ps.caja, ps.claves y ps.perm (compuesta)."""

    def construir_arbol(self, ps: Particulas, arbol: tuple) -> tuple:
        """Prefijas y niveles sobre partículas ya ordenadas; devuelve el árbol."""

    def aceleraciones(self, arbol: tuple, ps: Particulas) -> None:
        """Escribe ps.acc con el θ y el ε que recibió en iniciar."""

    def kick(self, ps: Particulas, dt_medio: float) -> None:
        """v += a · dt_medio."""

    def drift(self, ps: Particulas, dt: float) -> None:
        """x += v · dt."""

    def cerrar(self) -> None:
        """Libera procesos y buffers."""
