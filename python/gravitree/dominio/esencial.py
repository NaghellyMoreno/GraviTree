"""esencial: árbol esencial (LET) para la caja de un proceso remoto. Traducción de esencial.c.

Capa 1 (dominio): sin E/S, sin MPI y sin paralelismo. Solo decide qué celdas y hojas
del árbol local se envían; enviarlas le toca a la versión. Ver docs/ALGORITMO.md,
`esencial`.

CajaEjes es una tupla de 6, (min_x, min_y, min_z, max_x, max_y, max_z), en el orden
del struct de C, igual que la caja de Morton es una tupla de 4. Es una caja alineada
con los ejes, con lados que pueden ser distintos: no es la Caja cúbica de Morton.

Por qué basta la caja: sea d = distancia_a_caja(cm, caja). Para toda partícula p de la
caja, |p − cm| >= d, así que si lado² < θ²·d², también lado² < θ²·|p − cm|²: cada
partícula remota habría aceptado esa celda. Si la caja se solapa con la celda (o
contiene su cm), d = 0, nunca se acepta y se baja de nivel. Las partículas remotas
nunca están en las celdas locales, así que la regla de la celda propia no aplica aquí.
"""

import numpy as np
from numba import njit

from gravitree.dominio.arbol import (
    FILA_CM_X,
    FILA_CM_Y,
    FILA_CM_Z,
    FILA_LADO,
    FILA_PRIMER_HIJO,
    FILA_SIGUIENTE,
)


@njit(cache=True)
def caja_ajustada(pos, desde, hasta):
    """Caja de las partículas [desde, hasta) (desde < hasta), ajustada y SIN margen.

    Es una cota para distancias, no un cubo para Morton: la caja que cada proceso de
    v2 envía a los demás. Devuelve la tupla CajaEjes.
    """
    min_x = max_x = pos[desde, 0]
    min_y = max_y = pos[desde, 1]
    min_z = max_z = pos[desde, 2]
    for i in range(desde + 1, hasta):
        min_x = min(min_x, pos[i, 0])
        min_y = min(min_y, pos[i, 1])
        min_z = min(min_z, pos[i, 2])
        max_x = max(max_x, pos[i, 0])
        max_y = max(max_y, pos[i, 1])
        max_z = max(max_z, pos[i, 2])
    return (min_x, min_y, min_z, max_x, max_y, max_z)


@njit(cache=True)
def _exceso(p, minimo, maximo):
    """Cuánto se sale p del intervalo [minimo, maximo]: max(minimo − p, 0, p − maximo)."""
    return max(max(minimo - p, 0.0), p - maximo)


@njit(cache=True)
def _distancia2(x, y, z, caja):
    """Distancia al cuadrado: el criterio de celdas_para_caja compara cuadrados, sin raíz."""
    min_x, min_y, min_z, max_x, max_y, max_z = caja
    dx = _exceso(x, min_x, max_x)
    dy = _exceso(y, min_y, max_y)
    dz = _exceso(z, min_z, max_z)
    return dx * dx + dy * dy + dz * dz


@njit(cache=True)
def distancia_a_caja(x, y, z, caja):
    """Distancia euclídea mínima del punto a la caja, o 0 si está adentro o en el borde."""
    return np.sqrt(_distancia2(x, y, z, caja))


@njit(cache=True)
def celdas_para_caja(arbol, caja, theta, celdas, hojas):
    """Celdas aceptadas y hojas del árbol local que necesita la caja de un proceso remoto.

    El mismo recorrido sin pila que acc_particula, con la caja en vez de una
    partícula. En cada nodo, con d = distancia_a_caja(cm, caja):
    - si lado² < θ²·d², la celda se acepta: va a `celdas` y salta a siguiente;
    - si es hoja, va a `hojas` y salta a siguiente;
    - si no, baja a primer_hijo.
    Los tramos de celdas y hojas cubren [0, N_local) exactamente una vez.

    Dos pasadas: cuenta siempre y escribe solo hasta la capacidad, que es la longitud
    de cada arreglo (int64). Con arreglos vacíos solo cuenta; el llamador reserva y
    vuelve a llamar. Devuelve (n_celdas, n_hojas), los que hacen falta. En C la
    capacidad va aparte (cap_celdas, cap_hojas); aquí sale del arreglo, y para pedir
    una capacidad menor se pasa una rebanada.
    """
    enteros, reales, _, _, _, _, _, _ = arbol
    cap_celdas = celdas.shape[0]
    cap_hojas = hojas.shape[0]
    nc = 0
    nh = 0
    theta2 = theta * theta
    n = 0
    while n != -1:
        lado = reales[FILA_LADO, n]
        d2 = _distancia2(reales[FILA_CM_X, n], reales[FILA_CM_Y, n], reales[FILA_CM_Z, n], caja)
        if lado * lado < theta2 * d2:
            if nc < cap_celdas:
                celdas[nc] = n
            nc += 1
            n = enteros[FILA_SIGUIENTE, n]
        elif enteros[FILA_PRIMER_HIJO, n] == -1:
            if nh < cap_hojas:
                hojas[nh] = n
            nh += 1
            n = enteros[FILA_SIGUIENTE, n]
        else:
            n = enteros[FILA_PRIMER_HIJO, n]
    return nc, nh
