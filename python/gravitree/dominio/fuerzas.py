"""fuerzas: aceleraciones por recorrido del árbol sin pila y por suma directa.

Traducción de c/src/dominio/fuerzas.c. Capa 1 (dominio): sin E/S ni paralelismo.
Ver docs/ALGORITMO.md, `fuerzas`.

Todo índice (i, j, inicio) es del arreglo ordenado por Morton. Las aceleraciones
quedan en ese orden; volver al orden del archivo con perm le toca a io.

Firmas: donde C recibe `const Particulas *ps`, aquí van pos (N×3) y m sueltos, como en
la primera parte del dominio; las aceleraciones van a `acc` (N×3), que pasa quien
llama, para que los trozos de una versión paralela caigan en el mismo arreglo.

Mismo orden de sumas que C: cada término se suma al acumulador en el mismo orden de
nodos y de j. En arm64, clang fusiona `acc += f·dx` en una sola instrucción FMA
(-ffp-contract=on por defecto) y Numba no (sin fastmath), así que ahí los últimos bits
pueden diferir de C. Se deja sin FMA: el resultado no depende de la máquina.
"""

import numpy as np
from numba import njit

from gravitree.dominio.arbol import (
    FILA_CM_X,
    FILA_CM_Y,
    FILA_CM_Z,
    FILA_CUENTA,
    FILA_INICIO,
    FILA_LADO,
    FILA_MASA,
    FILA_PRIMER_HIJO,
    FILA_SIGUIENTE,
)


@njit(cache=True)
def _nucleo(m, px, py, pz, xi, yi, zi, eps2):
    """Aceleración que la masa m en p ejerce sobre x_i: m·d / (|d|² + ε²)^(3/2), d = p − x_i.

    El mismo núcleo, con suavizado, para partículas y monopolos de celda. Con
    s = |d|² + ε², s^(3/2) = s·√s: una raíz y una división, sin pow. Si s == 0 (ε = 0 y
    dos partículas en el mismo punto) devuelve 0 en vez de 0·∞ = NaN.

    En C suma en acc[3]; aquí devuelve la tupla y quien llama la suma: Numba no pasa
    escalares por referencia, y crear un arreglo de 3 por término sería lento. Las
    operaciones son las mismas.
    """
    dx = px - xi
    dy = py - yi
    dz = pz - zi
    s = dx * dx + dy * dy + dz * dz + eps2
    if s <= 0.0:  # s = |d|² + ε² ≥ 0: solo pasa si s es exactamente 0
        return 0.0, 0.0, 0.0
    f = m / (s * np.sqrt(s))
    return f * dx, f * dy, f * dz


@njit(cache=True)
def celda_aceptable(arbol, pos, nodo, i, theta):
    """¿Se puede usar la celda `nodo` como una sola masa para la partícula i?

    1. Celda propia: si la celda contiene a i, se abre siempre. Dentro de su celda, i
       puede estar hasta a lado·√3 del cm; con θ > 1/√3 el criterio de abajo podría
       aceptarla e i se atraería a sí misma.
    2. lado² < θ²·r², con r la distancia de i al centro de MASA de la celda (así lo
       fija el enunciado). Al cuadrado, sin raíz. Con θ = 0 nunca se cumple.
    """
    enteros, reales, _, _, _, _, _, _ = arbol
    ini = enteros[FILA_INICIO, nodo]
    if ini <= i and i < ini + enteros[FILA_CUENTA, nodo]:
        return False
    dx = reales[FILA_CM_X, nodo] - pos[i, 0]
    dy = reales[FILA_CM_Y, nodo] - pos[i, 1]
    dz = reales[FILA_CM_Z, nodo] - pos[i, 2]
    lado = reales[FILA_LADO, nodo]
    return lado * lado < theta * theta * (dx * dx + dy * dy + dz * dz)


@njit(cache=True)
def acc_particula(arbol, pos, m, i, theta, eps):
    """Aceleración de la partícula i por recorrido sin pila. Devuelve (ax, ay, az, interacciones).

    siguiente[n] es el primer nodo que no desciende de n: aceptar una celda (o
    terminar una hoja) es saltar a siguiente[n], y abrirla es bajar a primer_hijo[n].
    Una hoja no aceptada se suma partícula por partícula, saltando j == i: cubre igual
    las hojas de una partícula y las de varias del nivel 21. Con θ = 0 se suma cada
    j != i una vez, en orden de inicio, el mismo orden de j que acc_directa.
    """
    enteros, reales, _, _, _, _, _, _ = arbol
    xi, yi, zi = pos[i, 0], pos[i, 1], pos[i, 2]
    eps2 = eps * eps
    sx = sy = sz = 0.0
    cuenta = 0
    n = 0
    while n != -1:
        if celda_aceptable(arbol, pos, n, i, theta):
            ax, ay, az = _nucleo(
                reales[FILA_MASA, n],
                reales[FILA_CM_X, n],
                reales[FILA_CM_Y, n],
                reales[FILA_CM_Z, n],
                xi,
                yi,
                zi,
                eps2,
            )
            sx += ax
            sy += ay
            sz += az
            cuenta += 1
            n = enteros[FILA_SIGUIENTE, n]
        elif enteros[FILA_PRIMER_HIJO, n] == -1:
            ini = enteros[FILA_INICIO, n]
            for j in range(ini, ini + enteros[FILA_CUENTA, n]):
                if j == i:
                    continue
                ax, ay, az = _nucleo(m[j], pos[j, 0], pos[j, 1], pos[j, 2], xi, yi, zi, eps2)
                sx += ax
                sy += ay
                sz += az
                cuenta += 1
            n = enteros[FILA_SIGUIENTE, n]
        else:
            n = enteros[FILA_PRIMER_HIJO, n]
    return sx, sy, sz, cuenta


@njit(cache=True)
def acc_rango(arbol, pos, m, desde, hasta, theta, eps, acc, interacciones):
    """acc_particula para i en [desde, hasta): escribe acc[i] y, si interacciones no es
    None (un int64 de N), interacciones[i].

    Cada iteración lee el árbol, pos y m y escribe solo su i: las versiones pueden
    repartirse subrangos sin carreras. El total de interacciones lo suma quien llama.
    Con None, Numba compila una variante sin la rama (como el NULL de C).
    """
    for i in range(desde, hasta):
        ax, ay, az, cuenta = acc_particula(arbol, pos, m, i, theta, eps)
        acc[i, 0] = ax
        acc[i, 1] = ay
        acc[i, 2] = az
        if interacciones is not None:
            interacciones[i] = cuenta


@njit(cache=True)
def acc_indices(arbol, pos, m, indices, desde, hasta, theta, eps, acc, interacciones):
    """acc_rango sobre una lista: acc_particula para i = indices[k], con k en [desde, hasta).

    Escribe acc[i] y, si interacciones no es None (un int64 de N), interacciones[i], como
    acc_rango. El rango es de la lista, no de las partículas. Los índices no se repiten,
    así que cada iteración escribe solo su i y las versiones se reparten subrangos de la
    lista sin carreras. La regla de la celda propia no cambia: i es un índice del mismo
    arreglo que recorre el árbol. Con indices[k] = k da lo mismo que acc_rango, bit a bit.
    La usa v2, porque en su árbol combinado las partículas locales no son contiguas.
    """
    for k in range(desde, hasta):
        i = indices[k]
        ax, ay, az, cuenta = acc_particula(arbol, pos, m, i, theta, eps)
        acc[i, 0] = ax
        acc[i, 1] = ay
        acc[i, 2] = az
        if interacciones is not None:
            interacciones[i] = cuenta


@njit(cache=True)
def acc_directa(pos, m, desde, hasta, eps, acc):
    """Suma directa O(N²): para cada i de [desde, hasta), suma las N fuentes saltando j == i
    y escribe acc[i]. Es la referencia de las pruebas."""
    eps2 = eps * eps
    n = pos.shape[0]
    for i in range(desde, hasta):
        xi, yi, zi = pos[i, 0], pos[i, 1], pos[i, 2]
        sx = sy = sz = 0.0
        for j in range(n):
            if j == i:
                continue
            ax, ay, az = _nucleo(m[j], pos[j, 0], pos[j, 1], pos[j, 2], xi, yi, zi, eps2)
            sx += ax
            sy += ay
            sz += az
        acc[i, 0] = sx
        acc[i, 1] = sy
        acc[i, 2] = sz
