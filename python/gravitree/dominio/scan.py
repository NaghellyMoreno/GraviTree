"""scan: sumas prefijas por bloques. Traducción de c/src/dominio/scan.c.

Capa 1 (dominio): sin E/S ni paralelismo. Ver docs/ALGORITMO.md, `scan`.

Uso en paralelo: (1) scan_bloque de cada bloque; (2) en secuencia, la suma
prefija exclusiva de los totales da la base de cada bloque; (3) scan_desplazar
de cada bloque con su base.

Es un bucle y no np.cumsum para poder escribir en un rango de un arreglo
compartido y devolver el total, igual que en C. Suma de izquierda a derecha,
en el mismo orden que C: el resultado es el mismo bit a bit (np.sum no
serviría, porque suma por pares).
"""

from numba import njit


@njit(cache=True)
def scan_bloque(entrada, salida, desde, hasta):
    """Suma prefija INCLUSIVA local: salida[k] = entrada[desde] + ... + entrada[k].

    Devuelve el total del bloque (0 si está vacío). entrada y salida pueden
    ser el mismo arreglo: se lee entrada[k] antes de escribir salida[k].
    """
    acum = 0.0
    for k in range(desde, hasta):
        acum += entrada[k]
        salida[k] = acum
    return acum


@njit(cache=True)
def scan_desplazar(salida, desde, hasta, base):
    """Le suma base a salida[k] para k en [desde, hasta)."""
    for k in range(desde, hasta):
        salida[k] += base
