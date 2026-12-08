"""energia: energía cinética y potencial, por rangos. Traducción de c/src/dominio/energia.c.

Capa 1 (dominio): sin E/S ni paralelismo. Ver docs/ALGORITMO.md, `energia`.

Coherencia con fuerzas: el potencial de la masa m a distancia r es −m/√(r² + ε²), y su
gradiente es exactamente la aceleración m·d/(r² + ε²)^(3/2) del núcleo de fuerzas.py. Por
eso se usa el mismo ε, se salta j == i (sin autoenergía) y, si r² + ε² == 0 (ε = 0 y dos
partículas en el mismo punto), el término no se suma, igual que la fuerza.

Firmas: donde C recibe `const Particulas *ps`, aquí van los arreglos sueltos (v, pos N×3
y m), como en fuerzas.py; el rango va antes de theta y eps. Todas devuelven la suma
parcial de [desde, hasta); quien llama suma los rangos.
"""

import numpy as np
from numba import njit

from gravitree.dominio.arbol import (
    FILA_CM_X,
    FILA_CM_Y,
    FILA_CM_Z,
    FILA_CUENTA,
    FILA_INICIO,
    FILA_MASA,
    FILA_PRIMER_HIJO,
    FILA_SIGUIENTE,
)
from gravitree.dominio.fuerzas import celda_aceptable

# Con N <= ENERGIA_N_DIRECTA, simulacion usa potencial_directa (exacto); con más,
# potencial_bh con el θ de la corrida. Mismo valor que dominio.h.
ENERGIA_N_DIRECTA = 5000


@njit(cache=True)
def _potencial_nucleo(m, px, py, pz, xi, yi, zi, eps2):
    """−m/√(r² + ε²) de la masa m en p sobre x_i; 0 si r² + ε² == 0.

    En C resta en *phi; aquí devuelve el término y quien llama lo suma, porque Numba no
    pasa escalares por referencia. Las operaciones son las mismas.
    """
    dx = px - xi
    dy = py - yi
    dz = pz - zi
    s = dx * dx + dy * dy + dz * dz + eps2
    if s <= 0.0:  # s = |d|² + ε² ≥ 0: solo pasa si s es exactamente 0
        return 0.0
    return -(m / np.sqrt(s))


@njit(cache=True)
def cinetica(v, m, desde, hasta):
    """Σ ½·m_i·|v_i|² sobre [desde, hasta). v es N×3."""
    suma = 0.0
    for i in range(desde, hasta):
        v2 = v[i, 0] * v[i, 0] + v[i, 1] * v[i, 1] + v[i, 2] * v[i, 2]
        suma += m[i] * v2
    return 0.5 * suma


@njit(cache=True)
def potencial_directa(pos, m, desde, hasta, eps):
    """−½ Σ_{i∈[desde,hasta)} Σ_{j≠i} m_i·m_j / √(r² + ε²).

    Cada i suma sobre TODOS los j != i, no solo j > i: cada par se cuenta dos veces (de
    ahí el ½) y cuesta el doble, pero cada i es independiente y el trabajo se reparte
    por rangos de i sin carreras ni desbalance.
    """
    eps2 = eps * eps
    n = pos.shape[0]
    suma = 0.0
    for i in range(desde, hasta):
        xi, yi, zi = pos[i, 0], pos[i, 1], pos[i, 2]
        phi = 0.0
        for j in range(n):
            if j == i:
                continue
            phi += _potencial_nucleo(m[j], pos[j, 0], pos[j, 1], pos[j, 2], xi, yi, zi, eps2)
        suma += m[i] * phi
    return 0.5 * suma


@njit(cache=True)
def _phi_particula(arbol, pos, m, i, theta, eps2):
    """φ_i por el mismo recorrido sin pila que acc_particula.

    Monopolo si celda_aceptable, partícula por partícula en las hojas (saltando j == i)
    y, si no, bajar al primer hijo. Con θ = 0 las hojas se visitan en orden de inicio, el
    mismo orden de j que potencial_directa: φ_i coincide bit a bit.
    """
    enteros, reales, _, _, _, _, _, _ = arbol
    xi, yi, zi = pos[i, 0], pos[i, 1], pos[i, 2]
    phi = 0.0
    n = 0
    while n != -1:
        if celda_aceptable(arbol, pos, n, i, theta):
            phi += _potencial_nucleo(
                reales[FILA_MASA, n],
                reales[FILA_CM_X, n],
                reales[FILA_CM_Y, n],
                reales[FILA_CM_Z, n],
                xi,
                yi,
                zi,
                eps2,
            )
            n = enteros[FILA_SIGUIENTE, n]
        elif enteros[FILA_PRIMER_HIJO, n] == -1:
            ini = enteros[FILA_INICIO, n]
            for j in range(ini, ini + enteros[FILA_CUENTA, n]):
                if j == i:
                    continue
                phi += _potencial_nucleo(m[j], pos[j, 0], pos[j, 1], pos[j, 2], xi, yi, zi, eps2)
            n = enteros[FILA_SIGUIENTE, n]
        else:
            n = enteros[FILA_PRIMER_HIJO, n]
    return phi


@njit(cache=True)
def potencial_bh(arbol, pos, m, desde, hasta, theta, eps):
    """½ Σ_{i∈[desde,hasta)} m_i·φ_i, con φ_i del árbol. pos y m en orden Morton."""
    eps2 = eps * eps
    suma = 0.0
    for i in range(desde, hasta):
        suma += m[i] * _phi_particula(arbol, pos, m, i, theta, eps2)
    return 0.5 * suma
