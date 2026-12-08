"""arbol: octree por niveles sobre partículas ordenadas por Morton. Traducción de arbol.c.

Capa 1 (dominio): sin E/S ni paralelismo. Ver docs/ALGORITMO.md, `arbol`.

Idea: con las partículas ordenadas por Morton, una celda de nivel L es un tramo
maximal [inicio, inicio+cuenta) de claves con el mismo prefijo clave >> 3(21−L). Sus
hijos son subtramos contiguos, uno por cada valor no vacío del siguiente dígito de 3
bits (el octante). Los nodos van por niveles (BFS); la raíz es el nodo 0.

Representación sin clases. El árbol es una tupla de 8 elementos, que cada función
desempaca en este orden:

    arbol = (enteros, reales, pre, centro, cortes, n_hijos, desplazamiento, estado)

- enteros: int64 (4, capacidad), una fila por campo entero del struct Arbol de C:
  FILA_INICIO, FILA_CUENTA, FILA_PRIMER_HIJO y FILA_SIGUIENTE. enteros[FILA_SIGUIENTE, n]
  es el siguiente[n] de C.
- reales: float64 (5, capacidad): FILA_MASA, FILA_CM_X, FILA_CM_Y, FILA_CM_Z y FILA_LADO.
- pre: las prefijas (4, n_max + 1) de prefijas.py; centro: float64 (3,), su centro.
- cortes: int64 (n_max, 9), los 9 cortes de cada nodo de la frontera; n_hijos y
  desplazamiento: int64 (n_max,). Son el estado de trabajo de la construcción.
- estado: int64 (7,), los escalares del struct, con los índices EST_*.

Por qué dos matrices y no nueve arreglos: v1 puede publicar el árbol terminado en
solo dos bloques de SharedMemory (enteros[:, :n_nodos] y reales[:, :n_nodos]).

Por qué una tupla que puede cambiar: en Python no hay realloc en el lugar. Cuando un
nivel no cabe, arbol_reservar_nivel crea matrices más grandes, copia los nodos ya
escritos y devuelve una tupla NUEVA; arbol_preparar hace lo mismo si llegan más
partículas que n_max. Quien llama debe quedarse siempre con la tupla que le
devuelven (arbol = arbol_reservar_nivel(arbol)[0]), igual que en C nadie guarda
punteros a los arreglos de un nivel a otro. Los escalares van en el arreglo estado,
y no en la tupla, porque las fases los cambian sin devolver nada.

Índices en int64 (en C son int): es el entero nativo de Numba para indexar.
"""

import numpy as np
from numba import njit

from gravitree.dominio.prefijas import (
    prefijas_crear,
    prefijas_preparar,
    prefijas_rango,
    prefijas_scan_bloque,
    prefijas_terminos,
)

ARBOL_NIVEL_MAX = 21  # 21 bits por eje en la clave Morton

# Con cuenta <= ARBOL_DIRECTO, masa y cm se suman directo, no con prefijas.
ARBOL_DIRECTO = 8

# Filas de `enteros` (campos int del struct Arbol de C).
FILA_INICIO = 0
FILA_CUENTA = 1
FILA_PRIMER_HIJO = 2
FILA_SIGUIENTE = 3
N_FILAS_ENTEROS = 4

# Filas de `reales` (campos double del struct Arbol de C).
FILA_MASA = 0
FILA_CM_X = 1
FILA_CM_Y = 2
FILA_CM_Z = 3
FILA_LADO = 4
N_FILAS_REALES = 5

# Posiciones de `estado` (escalares del struct Arbol de C).
EST_N_NODOS = 0  # nodos en uso
EST_N_MAX = 1  # partículas para las que hay espacio en los arreglos de la frontera
EST_NIVEL = 2  # nivel de los nodos de la frontera
EST_FRONTERA = 3  # primer nodo de la frontera (el nivel que se expande)
EST_N_FRONTERA = 4  # nodos en la frontera: [frontera, frontera + n_frontera)
EST_HIJOS = 5  # primer nodo del nivel siguiente (lo fija reservar)
EST_N_HIJOS_NIVEL = 6  # nodos del nivel siguiente (lo fija reservar)
N_ESTADO = 7


@njit(cache=True)
def _nodos_crecidos(enteros, reales, n_nodos, cap):
    """Matrices de nodos con capacidad cap y los n_nodos primeros copiados.

    Es el realloc de C: conserva los nodos ya escritos; el resto queda sin iniciar.
    """
    nuevos_e = np.empty((N_FILAS_ENTEROS, cap), dtype=np.int64)
    nuevos_r = np.empty((N_FILAS_REALES, cap), dtype=np.float64)
    nuevos_e[:, :n_nodos] = enteros[:, :n_nodos]
    nuevos_r[:, :n_nodos] = reales[:, :n_nodos]
    return nuevos_e, nuevos_r


@njit(cache=True)
def arbol_crear(n_max):
    """Árbol con espacio para n_max partículas (n_max >= 1).

    Estimación inicial de 2·n_max + 1 nodos: alcanza sin repetidas (unos 1,5 nodos
    por partícula). Con cadenas hasta el nivel 21 crece en la primera construcción.
    """
    cap = 2 * n_max + 1
    enteros = np.empty((N_FILAS_ENTEROS, cap), dtype=np.int64)
    reales = np.empty((N_FILAS_REALES, cap), dtype=np.float64)
    pre = prefijas_crear(n_max)
    centro = np.zeros(3)
    # Un nivel tiene a lo sumo N nodos (cada uno con al menos una partícula).
    cortes = np.empty((n_max, 9), dtype=np.int64)
    n_hijos = np.empty(n_max, dtype=np.int64)
    desplazamiento = np.empty(n_max, dtype=np.int64)
    estado = np.zeros(N_ESTADO, dtype=np.int64)
    estado[EST_N_MAX] = n_max
    return (enteros, reales, pre, centro, cortes, n_hijos, desplazamiento, estado)


@njit(cache=True)
def _claves_ordenadas(claves):
    """Precondición de la construcción: claves no decrecientes."""
    for i in range(1, claves.shape[0]):
        if claves[i - 1] > claves[i]:
            return False
    return True


@njit(cache=True)
def arbol_preparar(arbol, pos, claves, caja):
    """Fase 1, secuencial: revisa la precondición, asegura memoria y prepara las prefijas.

    Precondición: N >= 1 y claves no decrecientes, calculadas con caja. En C es un
    assert que los binarios medidos quitan con -DNDEBUG; aquí se revisa siempre
    (cuesta O(N), poco frente a la construcción). Devuelve el árbol, que es otra tupla
    si N > n_max: las prefijas y los arreglos de la frontera se reservan de nuevo con
    max(2·n_max, N), como en C.
    """
    enteros, reales, pre, centro, cortes, n_hijos, desplazamiento, estado = arbol
    n = pos.shape[0]
    assert n >= 1
    assert _claves_ordenadas(claves)
    if n > estado[EST_N_MAX]:
        n_max = max(2 * estado[EST_N_MAX], n)
        pre = prefijas_crear(n_max)
        cortes = np.empty((n_max, 9), dtype=np.int64)
        n_hijos = np.empty(n_max, dtype=np.int64)
        desplazamiento = np.empty(n_max, dtype=np.int64)
        estado[EST_N_MAX] = n_max
    cx, cy, cz = prefijas_preparar(pre, caja)
    centro[0] = cx
    centro[1] = cy
    centro[2] = cz
    return (enteros, reales, pre, centro, cortes, n_hijos, desplazamiento, estado)


@njit(cache=True)
def _masa_cm(enteros, reales, pre, centro, pos, m, nodo):
    """Masa y centro de masa del nodo, que ya tiene inicio y cuenta.

    Con pocas partículas se suma directo en vez de restar prefijas: la resta
    P[fin] − P[inicio] tiene un error absoluto del orden de ε_máquina·Σ, grande frente
    a una celda de poca masa. La suma es relativa a la primera partícula, así que con
    cuenta == 1, o con partículas en el mismo punto, el cm es la posición exacta.
    Arriba de ARBOL_DIRECTO la resta es despreciable y cuesta O(1).
    """
    ini = enteros[FILA_INICIO, nodo]
    cuenta = enteros[FILA_CUENTA, nodo]
    if cuenta > ARBOL_DIRECTO:
        masa, cm = prefijas_rango(pre, (centro[0], centro[1], centro[2]), ini, ini + cuenta)
        reales[FILA_MASA, nodo] = masa
        reales[FILA_CM_X, nodo] = cm[0]
        reales[FILA_CM_Y, nodo] = cm[1]
        reales[FILA_CM_Z, nodo] = cm[2]
        return
    x0, y0, z0 = pos[ini, 0], pos[ini, 1], pos[ini, 2]
    masa = sx = sy = sz = 0.0
    # Mismo orden de sumas que C: de ini a ini + cuenta, un término por partícula.
    for i in range(ini, ini + cuenta):
        masa += m[i]
        sx += m[i] * (pos[i, 0] - x0)
        sy += m[i] * (pos[i, 1] - y0)
        sz += m[i] * (pos[i, 2] - z0)
    reales[FILA_MASA, nodo] = masa
    reales[FILA_CM_X, nodo] = x0 + sx / masa
    reales[FILA_CM_Y, nodo] = y0 + sy / masa
    reales[FILA_CM_Z, nodo] = z0 + sz / masa


@njit(cache=True)
def arbol_escribir_raiz(arbol, pos, m, caja):
    """Fase 3, secuencial (después de las prefijas): escribe la raíz; la frontera pasa a
    ser el nivel 0."""
    enteros, reales, pre, centro, _, _, _, estado = arbol
    enteros[FILA_INICIO, 0] = 0
    enteros[FILA_CUENTA, 0] = pos.shape[0]
    reales[FILA_LADO, 0] = caja[3]
    enteros[FILA_PRIMER_HIJO, 0] = -1  # provisional: lo fija escribir_hijos
    enteros[FILA_SIGUIENTE, 0] = -1  # nada sigue a la raíz
    _masa_cm(enteros, reales, pre, centro, pos, m, 0)
    estado[EST_N_NODOS] = 1
    estado[EST_NIVEL] = 0
    estado[EST_FRONTERA] = 0
    estado[EST_N_FRONTERA] = 1


@njit(cache=True)
def _primero_desde_octante(claves, desde, hasta, desp, octante):
    """Primer k de [desde, hasta) cuyo dígito (clave >> desp) & 7 es >= octante, o hasta.

    Dentro de un nodo todas las claves comparten los bits de arriba, así que ese
    dígito es no decreciente: sirve la búsqueda binaria. desp y el 7 van como uint64
    porque en Numba uint64 con un entero con signo da float64 (ver morton.py).
    """
    d = np.uint64(desp)
    siete = np.uint64(7)
    lo, hi = desde, hasta
    while lo < hi:
        medio = lo + (hi - lo) // 2
        if np.int64((claves[medio] >> d) & siete) < octante:
            lo = medio + 1
        else:
            hi = medio
    return lo


@njit(cache=True)
def arbol_contar_hijos(arbol, claves, j0, j1):
    """Fase 4.1, por rango [j0, j1) de la frontera: cortes y número de hijos de cada nodo.

    j es una posición en la frontera; el nodo es frontera + j. Cada iteración escribe
    solo sus posiciones de cortes y n_hijos: v1 puede repartir subrangos.
    """
    enteros, _, _, _, cortes, n_hijos, _, estado = arbol
    nivel = estado[EST_NIVEL]
    if nivel >= ARBOL_NIVEL_MAX:  # nivel 21: todas son hojas
        for j in range(j0, j1):
            n_hijos[j] = 0
        return
    # El octante de un hijo (nivel L+1) es el dígito de 3 bits que sigue al prefijo
    # del padre: (clave >> 3(20−L)) & 7.
    desp = 3 * (ARBOL_NIVEL_MAX - 1 - nivel)
    frontera = estado[EST_FRONTERA]
    for j in range(j0, j1):
        nodo = frontera + j
        ini = enteros[FILA_INICIO, nodo]
        fin = ini + enteros[FILA_CUENTA, nodo]
        if fin - ini == 1:
            n_hijos[j] = 0  # hoja
            continue
        # cortes[j, o] = inicio del octante o; cortes[j, 8] = fin. 7 búsquedas, cada
        # una desde el corte anterior: O(8·log cuenta).
        cortes[j, 0] = ini
        cortes[j, 8] = fin
        for o in range(1, 8):
            cortes[j, o] = _primero_desde_octante(claves, cortes[j, o - 1], fin, desp, o)
        nh = 0
        for o in range(8):
            if cortes[j, o + 1] > cortes[j, o]:
                nh += 1  # solo hijos no vacíos
        n_hijos[j] = nh


@njit(cache=True)
def arbol_reservar_nivel(arbol):
    """Fase 4.2, secuencial: suma prefija exclusiva de n_hijos y espacio para el nivel
    siguiente. Devuelve (arbol, nodos del nivel siguiente); 0 = terminar.

    Es la parte serial de la construcción (una suma por nodo de la frontera). Si el
    nivel siguiente no cabe, la capacidad pasa a max(2·capacidad, necesarios) y el
    árbol devuelto es otra tupla, con los nodos ya escritos copiados.
    """
    enteros, reales, pre, centro, cortes, n_hijos, desplazamiento, estado = arbol
    total = 0
    for j in range(estado[EST_N_FRONTERA]):
        desplazamiento[j] = total
        total += n_hijos[j]
    n_nodos = estado[EST_N_NODOS]
    necesarios = n_nodos + total
    capacidad = enteros.shape[1]
    if necesarios > capacidad:
        # Al doble, o más si un nivel solo no cabe en el doble: pocas reservas.
        enteros, reales = _nodos_crecidos(enteros, reales, n_nodos, max(2 * capacidad, necesarios))
    estado[EST_HIJOS] = n_nodos
    estado[EST_N_HIJOS_NIVEL] = total
    estado[EST_N_NODOS] = necesarios
    return (enteros, reales, pre, centro, cortes, n_hijos, desplazamiento, estado), total


@njit(cache=True)
def arbol_escribir_hijos(arbol, pos, m, j0, j1):
    """Fase 4.3, por rango [j0, j1) de la frontera: cada nodo escribe su primer_hijo y
    los campos de sus hijos. Cada iteración escribe solo sus nodos."""
    enteros, reales, pre, centro, cortes, n_hijos, desplazamiento, estado = arbol
    frontera = estado[EST_FRONTERA]
    hijos = estado[EST_HIJOS]
    for j in range(j0, j1):
        nodo = frontera + j
        desde = desplazamiento[j]
        hasta = desde + n_hijos[j]
        if hasta == desde:
            enteros[FILA_PRIMER_HIJO, nodo] = -1  # hoja: sus cortes no se calcularon
            continue
        primero = hijos + desde
        ultimo = hijos + hasta - 1
        enteros[FILA_PRIMER_HIJO, nodo] = primero
        lado = reales[FILA_LADO, nodo] / 2  # exacto: dividir por 2
        h = primero
        for o in range(8):
            if cortes[j, o + 1] == cortes[j, o]:
                continue  # octante vacío: no hay nodo
            enteros[FILA_INICIO, h] = cortes[j, o]
            enteros[FILA_CUENTA, h] = cortes[j, o + 1] - cortes[j, o]
            reales[FILA_LADO, h] = lado
            enteros[FILA_PRIMER_HIJO, h] = -1  # provisional: lo fija el nivel siguiente
            # El último hijo continúa donde continuaría el padre, que ya está fijo
            # porque se escribió en el nivel anterior.
            enteros[FILA_SIGUIENTE, h] = h + 1 if h < ultimo else enteros[FILA_SIGUIENTE, nodo]
            _masa_cm(enteros, reales, pre, centro, pos, m, h)
            h += 1


@njit(cache=True)
def arbol_avanzar_nivel(arbol):
    """Fase 4.4, secuencial: el nivel siguiente pasa a ser la frontera."""
    _, _, _, _, _, _, _, estado = arbol
    estado[EST_FRONTERA] = estado[EST_HIJOS]
    estado[EST_N_FRONTERA] = estado[EST_N_HIJOS_NIVEL]
    estado[EST_NIVEL] += 1


@njit(cache=True)
def arbol_construir(arbol, pos, m, claves, caja):
    """Construye el árbol de (pos, m), ya ordenadas por claves, calculadas con caja.

    Encadena las fases en secuencia, con las prefijas en un solo bloque; las
    versiones paralelas las llaman con subrangos de la frontera. Devuelve el árbol,
    que puede ser otra tupla si la memoria creció.
    """
    n = pos.shape[0]
    arbol = arbol_preparar(arbol, pos, claves, caja)
    # estado es el mismo arreglo en toda tupla que devuelvan las fases: se desempaca una vez.
    _, _, pre, centro, _, _, _, estado = arbol
    prefijas_terminos(pre, (centro[0], centro[1], centro[2]), pos, m, 0, n)
    prefijas_scan_bloque(pre, 0, n)  # un solo bloque: base 0
    arbol_escribir_raiz(arbol, pos, m, caja)
    while True:
        arbol_contar_hijos(arbol, claves, 0, estado[EST_N_FRONTERA])
        arbol, total = arbol_reservar_nivel(arbol)
        if total == 0:
            break  # el nivel siguiente queda vacío: todo son hojas
        arbol_escribir_hijos(arbol, pos, m, 0, estado[EST_N_FRONTERA])
        arbol_avanzar_nivel(arbol)
    return arbol
