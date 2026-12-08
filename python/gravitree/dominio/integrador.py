"""integrador: las dos medias etapas del leapfrog kick–drift–kick. Traducción de integrador.c.

Capa 1 (dominio): sin E/S ni paralelismo. Ver docs/ALGORITMO.md, `integrador`.

El Motor llama kick(ps, dt_medio) y drift(ps, dt) y cada versión los traduce a estas
funciones sobre su rango. El orden kick(dt/2), drift(dt), aceleraciones, kick(dt/2) es de
simulacion, no de este módulo: así ninguna versión tiene su propio bucle de pasos.

Cada iteración lee y escribe solo su i: las versiones se reparten subrangos sin carreras.
pos, v y acc son N×3; escriben en el arreglo que pasa quien llama.
"""

from numba import njit


@njit(cache=True)
def kick(v, acc, dt_medio, desde, hasta):
    """v += a·dt_medio para i en [desde, hasta)."""
    for i in range(desde, hasta):
        v[i, 0] += acc[i, 0] * dt_medio
        v[i, 1] += acc[i, 1] * dt_medio
        v[i, 2] += acc[i, 2] * dt_medio


@njit(cache=True)
def drift(pos, v, dt, desde, hasta):
    """x += v·dt para i en [desde, hasta)."""
    for i in range(desde, hasta):
        pos[i, 0] += v[i, 0] * dt
        pos[i, 1] += v[i, 1] * dt
        pos[i, 2] += v[i, 2] * dt
