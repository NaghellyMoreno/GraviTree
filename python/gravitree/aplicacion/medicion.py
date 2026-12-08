"""medicion: tiempo acumulado por fase de --timing. Traducción de medicion.c.

Capa 2 (aplicación). Las versiones registran aquí su comunicación interna con
medicion_sumar; simulacion lee el acumulado antes y después de cada llamada al Motor y
lo resta de la fase que la contiene. Ver docs/ARQUITECTURA.md («Comunicación interna»).

El acumulado es el único estado privado del módulo (el `static` de C): medicion_sumar
no recibe contexto porque la llaman las versiones desde dentro de una llamada al Motor,
que tampoco lo tiene. Cada proceso de v1 o v2 tiene el suyo.
"""

import time

# Las fases del CSV de --timing, en el orden de docs/ALGORITMO.md (el enum Fase de C).
FASE_ORDEN = 0
FASE_CONSTRUCCION = 1
FASE_RECORRIDO = 2
FASE_INTEGRACION = 3
FASE_COMUNICACION = 4
FASE_CANTIDAD = 5  # no es una fase: cuántas hay

# Nombres del CSV, en el orden de las constantes.
_NOMBRES = ("orden", "construccion", "recorrido", "integracion", "comunicacion")

# Segundos acumulados por fase desde el último reinicio.
_acumulado = [0.0] * FASE_CANTIDAD


def medicion_nombre(fase):
    """Nombre de la fase tal como va en el CSV: "orden", "construccion"..."""
    assert 0 <= fase < FASE_CANTIDAD
    return _NOMBRES[fase]


def medicion_sumar(fase, segundos):
    """Suma segundos al acumulado de la fase."""
    assert 0 <= fase < FASE_CANTIDAD
    _acumulado[fase] += segundos


def medicion_leer(fase):
    """Segundos acumulados en la fase desde el último reinicio."""
    assert 0 <= fase < FASE_CANTIDAD
    return _acumulado[fase]


def medicion_reiniciar():
    """Pone en 0 el acumulado de todas las fases."""
    for f in range(FASE_CANTIDAD):
        _acumulado[f] = 0.0


def medicion_reloj():
    """Segundos de un reloj monótono (time.perf_counter); solo sirven las diferencias."""
    return time.perf_counter()
