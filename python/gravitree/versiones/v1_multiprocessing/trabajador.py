"""trabajador: lo que corre en cada proceso hijo del Pool de v1 multiprocessing.

Capa 4 (versiones). Las funciones de este módulo son las tareas que el principal manda
al Pool; reciben solo descriptores de bloques y rangos, y llaman al dominio.

Estado privado: _estado, un único diccionario por proceso hijo que llena iniciar_hijo
(el initializer del Pool) con θ, ε y los bloques adjuntos. Es lo que en C sería el único
`static` privado de una versión. El principal nunca lo usa.
"""

from gravitree.dominio.arbol import arbol_crear
from gravitree.dominio.fuerzas import acc_rango
from gravitree.versiones.v1_multiprocessing.bloques import Adjuntos

_estado = {}


def iniciar_hijo(theta, eps):
    """Initializer del Pool: corre una vez en cada hijo, al crearlo."""
    _estado["theta"] = theta
    _estado["eps"] = eps
    _estado["adjuntos"] = Adjuntos()
    # acc_rango solo lee enteros y reales del árbol; el resto de la tupla se completa
    # con un árbol mínimo, para que Numba reciba siempre los mismos tipos.
    _estado["plantilla"] = arbol_crear(1)


def _arbol_compartido(bloques):
    vista = _estado["adjuntos"].vista
    return (vista(bloques["enteros"]), vista(bloques["reales"])) + _estado["plantilla"][2:]


def acc_compartida(tarea):
    """compartida: acc_rango sobre [desde, hasta) con el árbol y las partículas de los
    bloques; escribe solo esas filas del bloque acc."""
    bloques, desde, hasta = tarea
    vista = _estado["adjuntos"].vista
    acc_rango(
        _arbol_compartido(bloques),
        vista(bloques["pos"]),
        vista(bloques["m"]),
        desde,
        hasta,
        _estado["theta"],
        _estado["eps"],
        vista(bloques["acc"]),
        None,
    )
