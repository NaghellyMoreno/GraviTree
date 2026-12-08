"""simulacion: el leapfrog kick–drift–kick sobre el puerto Motor. Traducción de simulacion.c.

Capa 2 (aplicación). Sigue el pseudocódigo de docs/ARQUITECTURA.md («El paso de tiempo»).
Solo conoce el dominio, el Motor, medicion y el puerto Salidas: nunca nombra una versión
ni abre un archivo. io y tiempos_csv son adaptadores, y los conecta main_gravitree
(adaptadores/cli.py).
"""

from collections.abc import Callable
from typing import Protocol

from gravitree.aplicacion.medicion import (
    FASE_CANTIDAD,
    FASE_COMUNICACION,
    FASE_CONSTRUCCION,
    FASE_INTEGRACION,
    FASE_ORDEN,
    FASE_RECORRIDO,
    medicion_leer,
    medicion_nombre,
    medicion_reiniciar,
    medicion_reloj,
)
from gravitree.aplicacion.particulas import Particulas
from gravitree.dominio.arbol import arbol_construir, arbol_crear
from gravitree.dominio.energia import (
    ENERGIA_N_DIRECTA,
    cinetica,
    potencial_bh,
    potencial_directa,
)


class Salidas(Protocol):
    """Puerto de salida. Cada función devuelve 0, o un código de error que simulacion
    devuelve sin seguir. Un miembro en None es una salida que no se pidió: simulacion no
    la llama, y tampoco hace el reunir ni el cálculo que la acompañan.

    En C es un struct de punteros a función con un `void *ctx`; aquí el contexto es el
    propio objeto que implementa el puerto (adaptadores/cli.py, o uno falso en las
    pruebas).
    """

    # Aceleraciones del paso 0, en orden Morton; ps.perm da la fila del archivo.
    guardar_acc: Callable[[Particulas], int] | None
    # Una fila de --energy (paso, cinetica, potencial): paso 0 y el final de cada paso.
    escribir_energia: Callable[[int, float, float], int] | None
    # Una fila de --timing (paso, fase, segundos); fase es un nombre de medicion_nombre.
    # Las columnas fijas (version, equipo, N, p, theta) las pone quien implementa el puerto.
    escribir_tiempo: Callable[[int, str, float], int] | None


def _marcar():
    """Cronómetro de una llamada al Motor: (t0, c0).

    Guarda también la comunicación acumulada al empezar: lo que la versión sume con
    medicion_sumar durante la llamada es comunicación interna y no cuenta en su fase.
    """
    return medicion_reloj(), medicion_leer(FASE_COMUNICACION)


def _anotar(t, fase, marca):
    """Suma la llamada a t: (tiempo − Δc) a su fase y Δc a comunicacion."""
    t0, c0 = marca
    total = medicion_reloj() - t0
    com = medicion_leer(FASE_COMUNICACION) - c0
    t[fase] += total - com
    t[FASE_COMUNICACION] += com


def _fuerzas(motor, ps, arbol, t):
    """ordenar → construir_arbol → aceleraciones, cada una en su fase. Devuelve el árbol."""
    c = _marcar()
    motor.ordenar(ps)
    _anotar(t, FASE_ORDEN, c)
    c = _marcar()
    arbol = motor.construir_arbol(ps, arbol)
    _anotar(t, FASE_CONSTRUCCION, c)
    c = _marcar()
    motor.aceleraciones(arbol, ps)
    _anotar(t, FASE_RECORRIDO, c)
    return arbol


def _kick_medido(motor, ps, dt_medio, t):
    c = _marcar()
    motor.kick(ps, dt_medio)
    _anotar(t, FASE_INTEGRACION, c)


def _volcar_acc(motor, ps, sal):
    """Las aceleraciones del paso 0; sin cronometrar, es solo para verificar."""
    if sal is None or sal.guardar_acc is None:
        return 0
    if motor.reunir is not None:
        motor.reunir(ps)
    return sal.guardar_acc(ps)


def _escribir_energia(motor, par, ps, arbol, sal, paso):
    """Una fila de energía, sin cronometrar.

    Se llama después del segundo kick: ahí posiciones y velocidades corresponden al mismo
    instante. El árbol es el del paso, construido con las posiciones de ahora (el kick no
    las mueve), salvo si hay reunir.
    """
    if sal is None or sal.escribir_energia is None:
        return 0
    if motor.reunir is not None:
        motor.reunir(ps)
    n = ps.n
    k = cinetica(ps.v, ps.m, 0, n)
    if n <= ENERGIA_N_DIRECTA:
        w = potencial_directa(ps.pos, ps.m, 0, n, par.eps)
    else:
        if motor.reunir is not None:
            # reunir cambió ps, así que el árbol del paso ya no lo describe (en MPI es el
            # árbol local de un proceso): se construye uno nuevo de las reunidas, con las
            # claves y la caja que dejó reunir. Tampoco se cronometra.
            arbol = arbol_construir(arbol_crear(n), ps.pos, ps.m, ps.claves, ps.caja)
        w = potencial_bh(arbol, ps.pos, ps.m, 0, n, par.theta, par.eps)
    return sal.escribir_energia(paso, k, w)


def _escribir_tiempos(sal, paso, t):
    """Las 5 filas de un paso, en el orden de las fases, y t vuelve a 0."""
    r = 0
    if sal is not None and sal.escribir_tiempo is not None:
        for f in range(FASE_CANTIDAD):
            r = sal.escribir_tiempo(paso, medicion_nombre(f), t[f])
            if r != 0:
                break
    for f in range(FASE_CANTIDAD):
        t[f] = 0.0
    return r


def simulacion_ejecutar(motor, par, ps, sal):
    """Corre la simulación: iniciar, fuerzas del paso 0, par.steps pasos kick–drift–kick,
    reunir final si existe y cerrar.

    ps viene de leer_particulas (perm identidad). sal puede ser None (sin salidas).
    Devuelve 0 o el primer código de error de sal; con error, igual cierra el Motor. Si
    una llamada lanza una excepción, también cierra el Motor (try/finally) y la deja
    pasar.
    """
    t = [0.0] * FASE_CANTIDAD
    medicion_reiniciar()
    motor.iniciar(par)
    try:
        arbol = arbol_crear(ps.n)

        # Paso 0: aceleraciones antes del primer kick.
        arbol = _fuerzas(motor, ps, arbol, t)
        r = _volcar_acc(motor, ps, sal)
        if r == 0:
            r = _escribir_energia(motor, par, ps, arbol, sal, 0)

        # Las filas de tiempos de un paso se escriben al empezar el siguiente: el reunir
        # final, que va después del bucle, es parte del último paso.
        paso = 1
        while paso <= par.steps and r == 0:
            r = _escribir_tiempos(sal, paso - 1, t)
            if r != 0:
                break
            _kick_medido(motor, ps, par.dt / 2, t)
            c = _marcar()
            motor.drift(ps, par.dt)
            _anotar(t, FASE_INTEGRACION, c)
            arbol = _fuerzas(motor, ps, arbol, t)
            _kick_medido(motor, ps, par.dt / 2, t)
            r = _escribir_energia(motor, par, ps, arbol, sal, paso)
            paso += 1

        if r == 0:
            if motor.reunir is not None:
                c = _marcar()
                motor.reunir(ps)
                _anotar(t, FASE_COMUNICACION, c)
            r = _escribir_tiempos(sal, par.steps, t)
    finally:
        motor.cerrar()
    return r
