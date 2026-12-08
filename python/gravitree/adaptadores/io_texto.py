"""io_texto: lectura de partículas y volcado de aceleraciones. Traducción de c/src/adaptadores/io.c.

Capa 3 (adaptadores): abre archivos e imprime los errores en stderr. Formatos en
docs/ALGORITMO.md (Contrato común).

Errores: los mismos códigos que io.h. guardar_acc devuelve IO_OK o un código negativo,
como en C. leer_particulas devuelve las partículas, así que no puede devolver el código:
lanza ErrorIO con el código en `codigo`. En los dos casos, antes se imprime en stderr la
ruta y la causa; un error de formato sale como `ruta:línea: …`.
"""

import math
import re
import sys

import numpy as np

from gravitree.aplicacion.particulas import particulas_crear

IO_OK = 0
IO_ERR_ABRIR = -1  # no se pudo abrir el archivo
IO_ERR_FORMATO = -2  # una línea no tiene exactamente 7 números
IO_ERR_VACIO = -3  # el archivo no tiene ninguna partícula
IO_ERR_ESCRIBIR = -4  # falló una escritura o el cierre
IO_ERR_ARGUMENTO = -5  # argumento inválido (perm fuera de rango)

COLUMNAS = 7  # x y z vx vy vz m

# Un número decimal como lo lee strtod: signo, dígitos con punto opcional y exponente.
# float() de Python acepta además "1_0" y dígitos que no son ASCII; strtod no. Por eso
# cada campo se revisa con esta expresión antes de convertirlo. inf y nan no entran:
# romperían el árbol sin avisar.
NUMERO = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")


class ErrorIO(Exception):
    """Error de leer_particulas, con el código IO_ERR_* de io.h en `codigo`."""

    def __init__(self, codigo, mensaje):
        super().__init__(mensaje)
        self.codigo = codigo


def _numeros_de_linea(linea):
    """Los números de una línea: una lista (vacía si la línea está vacía, solo tiene
    espacios o es un comentario), COLUMNAS + 1 si hay más de 7 campos, o −1 si uno de los
    primeros 7 no es un número finito. Mismo orden de revisión que numeros_de_linea de C.

    Un campo es lo que hay entre espacios: "7x" no se acepta como 7.
    """
    campos = linea.split()  # espacios, tabuladores, \r…: lo mismo que isspace de C
    if not campos or campos[0].startswith("#"):
        return []
    valores = []
    for k, campo in enumerate(campos):
        if k == COLUMNAS:
            return COLUMNAS + 1
        if NUMERO.fullmatch(campo) is None:
            return -1
        valor = float(campo)
        if not math.isfinite(valor):  # 1e999 es un número pero da infinito
            return -1
        valores.append(valor)
    return valores


def _fallar(codigo, mensaje):
    print(mensaje, file=sys.stderr)
    raise ErrorIO(codigo, mensaje)


def leer_particulas(ruta):
    """Lee un archivo de texto con una partícula por línea: x y z vx vy vz m, en float64.

    Ignora las líneas cuyo primer carácter no blanco es '#' y las vacías o solo con
    espacios. Devuelve Particulas con perm[k] = k y acc en 0. Si falla, lanza ErrorIO y
    no devuelve nada a medias.

    Una pasada (C hace dos para no usar realloc): las filas van a una lista y al final se
    copian a los arreglos. El número de línea cuenta todas las líneas físicas, desde 1,
    separadas solo por '\\n' (newline="\\n"), como getline en C; un '\\r' suelto queda
    dentro de la línea y split() lo trata como espacio.
    """
    filas = []
    try:
        with open(ruta, encoding="utf-8", errors="replace", newline="\n") as f:
            for num_linea, linea in enumerate(f, start=1):
                v = _numeros_de_linea(linea)
                if v == []:
                    continue
                if v == -1:
                    _fallar(
                        IO_ERR_FORMATO,
                        f"{ruta}:{num_linea}: hay un campo que no es un número finito",
                    )
                if v == COLUMNAS + 1 or len(v) != COLUMNAS:
                    texto = "más de 7" if v == COLUMNAS + 1 else str(len(v))
                    _fallar(
                        IO_ERR_FORMATO,
                        f"{ruta}:{num_linea}: {texto} números; se esperaban 7 (x y z vx vy vz m)",
                    )
                filas.append(v)
    except OSError as e:
        _fallar(IO_ERR_ABRIR, f"{ruta}: no se pudo abrir: {e.strerror}")
    if not filas:
        _fallar(IO_ERR_VACIO, f"{ruta}: no tiene ninguna partícula")

    datos = np.array(filas, dtype=np.float64)
    ps = particulas_crear(len(filas))  # perm = 0..n−1: ordenar compone sobre ella
    ps.pos[:] = datos[:, 0:3]
    ps.v[:] = datos[:, 3:6]
    ps.m[:] = datos[:, 6]
    return ps


def guardar_acc(ruta, acc, perm):
    """Escribe las aceleraciones en el ORDEN ORIGINAL del archivo: la fila perm[k] recibe
    acc[k].

    Formato: binario de N×3 float64, fila por fila (ax, ay, az de cada partícula), en el
    orden de bytes nativo y sin cabecera. Mide exactamente N·3·8 bytes. En NumPy:
    np.fromfile(ruta).reshape(-1, 3). Devuelve IO_OK o un código IO_ERR_*.
    """
    n = acc.shape[0]
    # Se revisa antes de escribir: un perm malo escribiría filas que no existen.
    fuera = np.flatnonzero((perm < 0) | (perm >= n))
    if fuera.size > 0:
        k = int(fuera[0])
        print(f"{ruta}: perm[{k}] = {int(perm[k])} fuera de [0, {n})", file=sys.stderr)
        return IO_ERR_ARGUMENTO

    # Se arma el archivo entero en memoria y se escribe de una vez.
    filas = np.zeros((n, 3), dtype=np.float64)
    filas[perm] = acc
    try:
        f = open(ruta, "wb")
    except OSError as e:
        print(f"{ruta}: no se pudo abrir: {e.strerror}", file=sys.stderr)
        return IO_ERR_ABRIR
    r = IO_OK
    try:
        filas.tofile(f)
    except OSError as e:
        print(f"{ruta}: no se pudo escribir: {e.strerror}", file=sys.stderr)
        r = IO_ERR_ESCRIBIR
    # close vacía el búfer: un disco lleno puede aparecer recién aquí.
    try:
        f.close()
    except OSError as e:
        if r == IO_OK:
            print(f"{ruta}: no se pudo cerrar: {e.strerror}", file=sys.stderr)
            r = IO_ERR_ESCRIBIR
    return r
