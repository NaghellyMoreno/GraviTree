"""trabajador: lo que corre en cada proceso hijo del Pool de v1 multiprocessing.

Capa 4 (versiones). Las funciones de este módulo son las tareas que el principal manda
al Pool; reciben descriptores de bloques, rangos o el mensaje con el árbol, y llaman al
dominio.

Estado privado: _estado, un único diccionario por proceso hijo que llena iniciar_hijo
(el initializer del Pool): θ, ε, la barrera, los bloques adjuntos y, según la
estrategia, el árbol propio (local) o el último mensaje (mensajes). Es lo que en C sería
el único `static` privado de una versión. El principal nunca lo usa.

Barrera: en local y mensajes el principal manda p tareas a la vez y cada una espera en
la barrera de p al terminar, así que ningún hijo puede tomar dos: cada hijo reconstruye
(o recibe) exactamente una vez. La barrera tiene timeout (BARRERA_SEGUNDOS en motor.py):
si un hijo no llega, los demás fallan con BrokenBarrierError en vez de esperar para
siempre. Si una tarea falla antes, rompe la barrera (abort) para que los demás no esperen.
"""

import pickle

from gravitree.dominio.arbol import arbol_construir, arbol_crear
from gravitree.dominio.fuerzas import acc_rango
from gravitree.versiones.v1_multiprocessing.bloques import Adjuntos

_estado = {}


def iniciar_hijo(theta, eps, barrera):
    """Initializer del Pool: corre una vez en cada hijo, al crearlo."""
    _estado["theta"] = theta
    _estado["eps"] = eps
    _estado["barrera"] = barrera
    _estado["adjuntos"] = Adjuntos()
    # acc_rango solo lee enteros y reales del árbol; el resto de la tupla se completa
    # con un árbol mínimo, para que Numba reciba siempre los mismos tipos.
    _estado["plantilla"] = arbol_crear(1)
    _estado["arbol"] = None  # local: el árbol propio, que se reutiliza entre pasos
    _estado["mensaje"] = None  # mensajes: (árbol, pos, m) del paso
    _estado["acc_mensajes"] = None  # mensajes: buffer propio de acc, solo crece


def _esperar_a_todos(trabajo, *argumentos):
    """Hace el trabajo y espera en la barrera; si algo falla, rompe la barrera."""
    barrera = _estado["barrera"]
    try:
        trabajo(*argumentos)
        barrera.wait()
    except BaseException:
        barrera.abort()
        raise


def _acc(arbol, pos, m, desde, hasta, acc):
    acc_rango(arbol, pos, m, desde, hasta, _estado["theta"], _estado["eps"], acc, None)


# ---- compartida: el árbol y las partículas en bloques de SharedMemory ----


def acc_compartida(tarea):
    """acc_rango sobre [desde, hasta) con el árbol y las partículas de los bloques;
    escribe solo esas filas del bloque acc."""
    bloques, desde, hasta = tarea
    vista = _estado["adjuntos"].vista
    arbol = (vista(bloques["enteros"]), vista(bloques["reales"])) + _estado["plantilla"][2:]
    _acc(arbol, vista(bloques["pos"]), vista(bloques["m"]), desde, hasta, vista(bloques["acc"]))


# ---- local: cada hijo reconstruye el árbol desde las partículas compartidas ----


def _construir(bloques, caja):
    vista = _estado["adjuntos"].vista
    pos = vista(bloques["pos"])
    arbol = _estado["arbol"]
    if arbol is None:
        arbol = arbol_crear(pos.shape[0])
    _estado["arbol"] = arbol_construir(
        arbol, pos, vista(bloques["m"]), vista(bloques["claves"]), caja
    )


def construir_local(tarea):
    """Una por hijo y por paso (barrera): arbol_construir sobre los bloques."""
    _esperar_a_todos(_construir, *tarea)


def acc_local(tarea):
    """acc_rango sobre [desde, hasta) con el árbol propio; escribe sus filas del bloque acc."""
    bloques, desde, hasta = tarea
    vista = _estado["adjuntos"].vista
    _acc(
        _estado["arbol"],
        vista(bloques["pos"]),
        vista(bloques["m"]),
        desde,
        hasta,
        vista(bloques["acc"]),
    )


# ---- mensajes: el principal envía el árbol y las partículas en cada paso ----


def _guardar(datos):
    enteros, reales, pos, m = pickle.loads(datos)  # deserializar: cuenta en recorrido
    _estado["mensaje"] = ((enteros, reales) + _estado["plantilla"][2:], pos, m)


def recibir_mensaje(datos):
    """Una por hijo y por paso (barrera): guarda el árbol y las partículas recibidas."""
    _esperar_a_todos(_guardar, datos)


def acc_mensajes(tarea):
    """acc_rango sobre [desde, hasta) con lo recibido; devuelve (desde, filas de acc)."""
    desde, hasta = tarea
    arbol, pos, m = _estado["mensaje"]
    acc = _estado["acc_mensajes"]
    if acc is None or acc.shape[0] < pos.shape[0]:
        acc = _estado["acc_mensajes"] = pos.copy()  # N×3 float64; los valores se pisan
    _acc(arbol, pos, m, desde, hasta, acc)
    return desde, acc[desde:hasta].copy()
