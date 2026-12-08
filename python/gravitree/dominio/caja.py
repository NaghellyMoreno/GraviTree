"""caja: cubo raíz del octree. Traducción de c/src/dominio/caja.c.

Capa 1 (dominio): sin E/S ni paralelismo. Ver docs/ALGORITMO.md, `caja`.
La caja es una tupla (min_x, min_y, min_z, lado), en el orden del struct Caja de C.
"""

from numba import njit

# Margen relativo del lado: el máximo de los datos queda dentro del cubo
# aunque min + lado se redondee un poco hacia abajo.
MARGEN_CAJA = 1e-12


@njit(cache=True)
def caja_raiz(pos):
    """Cubo mínimo que contiene a las N partículas de pos (N×3, N >= 1).

    Esquina en el mínimo de cada eje y lado igual a la mayor extensión, con el
    margen relativo de 1e-12. Si todas coinciden (extensión 0), el lado es 1.
    """
    min_x = max_x = pos[0, 0]
    min_y = max_y = pos[0, 1]
    min_z = max_z = pos[0, 2]
    # Un solo recorrido, como en C (pos.min(axis=0) recorrería tres veces).
    for i in range(1, pos.shape[0]):
        x, y, z = pos[i, 0], pos[i, 1], pos[i, 2]
        if x < min_x:
            min_x = x
        if x > max_x:
            max_x = x
        if y < min_y:
            min_y = y
        if y > max_y:
            max_y = y
        if z < min_z:
            min_z = z
        if z > max_z:
            max_z = z

    # Un cubo: el lado es la mayor de las tres extensiones.
    lado = max_x - min_x
    if max_y - min_y > lado:
        lado = max_y - min_y
    if max_z - min_z > lado:
        lado = max_z - min_z

    if lado <= 0.0:  # lado ≥ 0: solo pasa si es exactamente 0
        lado = 1.0  # todas en el mismo punto: cualquier cubo sirve
    else:
        lado *= 1.0 + MARGEN_CAJA
    return (min_x, min_y, min_z, lado)
