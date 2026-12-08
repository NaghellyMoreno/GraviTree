"""particion: la partición exacta por conteo de v2, por bisección, sin MPI.

Capa 4 (versiones). Ver docs/ALGORITMO.md, «Plan de paralelización de v2», decisión b.

El tramo k son las posiciones globales [N·k/p, N·(k+1)/p) del orden total (clave,
proceso, posición local): el de un ordenamiento estable de las claves concatenadas en
orden de proceso. Para cada uno de los p − 1 separadores t_k = N·k/p se busca la clave
K_k que ocupa la posición t_k, por bisección sobre [0, 2⁶³): K_k es la mayor clave con
menores(K_k) <= t_k, donde menores(K) cuenta las claves globales < K. Son exactamente 63
iteraciones (el intervalo es una potencia de 2 que se parte a la mitad), con las p − 1
bisecciones a la vez.

Las colectivas entran como funciones, para probar sin MPI (MPI-B):
- contar_global(candidatos): Allreduce(SUM) de contar_menores(claves locales, candidatos);
- juntar_iguales(iguales): Allgather de cuántas claves iguales a K_k tiene cada proceso,
  (p, p − 1), para el desempate.
Todos los procesos hacen las mismas llamadas, porque la bisección solo depende de las
cuentas globales.

Todo en np.uint64: las claves Morton usan 63 bits y 2⁶³ cabe en uint64, así que ni el
punto medio ni la comparación de searchsorted se desbordan.
"""

import numpy as np

BISECCION_MAX = 63  # bits de la clave Morton
_TECHO = np.uint64(2**63)  # cota exclusiva de las claves


def contar_menores(claves, candidatos):
    """Cuántas claves locales (ordenadas, uint64) son < cada candidato (uint64): int64."""
    return np.searchsorted(claves, candidatos, side="left").astype(np.int64)


def contar_iguales(claves, valores):
    """Cuántas claves locales (ordenadas) son iguales a cada valor: int64."""
    derecha = np.searchsorted(claves, valores, side="right")
    return (derecha - np.searchsorted(claves, valores, side="left")).astype(np.int64)


def separadores(n_total, p, contar_global):
    """Las p − 1 claves K_k de las posiciones t_k = N·k/p, con k = 1..p − 1.

    Devuelve (K uint64, menores int64 = claves globales < K, iteraciones). Invariante de
    la bisección: menores(bajo) <= t < menores(alto), con bajo = 0 y alto = 2⁶³ al
    empezar (menores(2⁶³) = N > t). Termina cuando alto = bajo + 1: entonces bajo es K.
    """
    t = np.array([n_total * k // p for k in range(1, p)], dtype=np.int64)
    bajo = np.zeros(p - 1, dtype=np.uint64)
    alto = np.full(p - 1, _TECHO, dtype=np.uint64)
    menores = np.zeros(p - 1, dtype=np.int64)
    iteraciones = 0
    while np.any(alto - bajo > np.uint64(1)):
        medio = bajo + (alto - bajo) // np.uint64(2)
        cuenta = np.asarray(contar_global(medio), dtype=np.int64)
        sube = cuenta <= t
        bajo = np.where(sube, medio, bajo)
        menores = np.where(sube, cuenta, menores)
        alto = np.where(sube, alto, medio)
        iteraciones += 1
    return bajo, menores, iteraciones


def particion_conteo(claves, n_total, p, proceso, contar_global, juntar_iguales):
    """Cuántas claves locales van a cada destino, con la partición exacta por conteo.

    claves: las locales, ya ordenadas (uint64). Devuelve (cuentas int64 (p,), iteraciones):
    las cuentas[k] primeras claves que quedan van al proceso k, en orden.

    Desempate: de las claves iguales a K_k, t_k − menores_k van antes del separador; se
    toman en orden de proceso, así que este proceso aporta lo que le toca después de los
    anteriores, sin pasarse de las suyas.
    """
    claves_sep, menores, iteraciones = separadores(n_total, p, contar_global)
    t = np.array([n_total * k // p for k in range(1, p)], dtype=np.int64)
    iguales = contar_iguales(claves, claves_sep)
    todas = np.asarray(juntar_iguales(iguales), dtype=np.int64).reshape(p, p - 1)
    antes = todas[:proceso].sum(axis=0)  # iguales a K_k de los procesos anteriores
    toma = np.clip(t - menores - antes, 0, iguales)
    cortes = contar_menores(claves, claves_sep) + toma
    bordes = np.concatenate([[0], cortes, [len(claves)]])
    return np.diff(bordes).astype(np.int64), iteraciones
