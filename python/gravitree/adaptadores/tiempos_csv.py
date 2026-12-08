"""tiempos_csv: CSV de tiempos (--timing) y de energía (--energy). Traducción de tiempos_csv.c.

Capa 3 (adaptadores). Los dos CSV siguen el mismo patrón: abrir y escribir la cabecera
una vez, una fila por llamada, cerrar. El estado (el archivo abierto) va en un
ArchivoCsv de quien llama: sin globales. Todas devuelven IO_OK o un código IO_ERR_*.

Los reales van con "%.17g" % x: Python da el mismo texto que el printf de C (los dos
redondean bien), y el número vuelve al mismo double al leerlo.
"""

import sys

from gravitree.adaptadores.io_texto import (
    IO_ERR_ABRIR,
    IO_ERR_ARGUMENTO,
    IO_ERR_ESCRIBIR,
    IO_OK,
)

CABECERA_TIEMPOS = "version,equipo,N,p,theta,paso,fase,segundos"
CABECERA_ENERGIA = "paso,cinetica,potencial,total"

# Lo que no puede ir en un campo de texto: coma, comillas, espacio, tabulador y saltos.
PROHIBIDOS = ',"' + " \t\r\n"


class ArchivoCsv:
    """Un CSV abierto: el archivo `f` (None si está cerrado) y su `ruta`, para los mensajes."""

    def __init__(self):
        self.f = None
        self.ruta = None


def _abrir(csv, ruta, cabecera):
    """Abre ruta y escribe la cabecera. Si falla, csv.f queda en None."""
    csv.ruta = ruta
    try:
        # newline="\n": '\n' también en Windows, como el CSV de C en macOS y Linux.
        csv.f = open(ruta, "w", encoding="utf-8", newline="\n")
    except OSError as e:
        print(f"{ruta}: no se pudo abrir: {e.strerror}", file=sys.stderr)
        csv.f = None
        return IO_ERR_ABRIR
    return _escribir(csv, cabecera + "\n")


def _escribir(csv, texto):
    try:
        csv.f.write(texto)
    except OSError:
        print(f"{csv.ruta}: no se pudo escribir", file=sys.stderr)
        return IO_ERR_ESCRIBIR
    return IO_OK


def _cerrar(csv):
    """close vacía el búfer: un error de escritura puede aparecer recién aquí."""
    if csv.f is None:
        return IO_OK
    r = IO_OK
    try:
        csv.f.close()
    except OSError as e:
        print(f"{csv.ruta}: no se pudo cerrar: {e.strerror}", file=sys.stderr)
        r = IO_ERR_ESCRIBIR
    csv.f = None
    return r


def _campo_valido(texto):
    """Verdadero si el texto se puede escribir como campo sin comillas: sin coma, comillas
    ni espacios (incluidos tabuladores y saltos de línea)."""
    return texto is not None and not any(c in texto for c in PROHIBIDOS)


def tiempos_abrir(csv, ruta):
    """CSV de --timing: abre ruta y escribe la cabecera una sola vez."""
    return _abrir(csv, ruta, CABECERA_TIEMPOS)


def tiempos_escribir(csv, version, equipo, n, p, theta, paso, fase, segundos):
    """Una fila por cada (paso, fase). Si equipo es None, el campo queda vacío.

    Un texto con coma, comillas o espacios da IO_ERR_ARGUMENTO y no se escribe: correría
    las columnas.
    """
    eq = equipo if equipo is not None else ""
    if csv.f is None or not (_campo_valido(version) and _campo_valido(eq) and _campo_valido(fase)):
        print(
            f"{csv.ruta or '(sin ruta)'}: fila de tiempos inválida (archivo cerrado o texto "
            "con coma, comillas o espacios)",
            file=sys.stderr,
        )
        return IO_ERR_ARGUMENTO
    fila = "%s,%s,%d,%d,%.17g,%d,%s,%.17g\n" % (version, eq, n, p, theta, paso, fase, segundos)
    return _escribir(csv, fila)


def tiempos_cerrar(csv):
    """Cierra el archivo; csv.f queda en None."""
    return _cerrar(csv)


def energia_abrir(csv, ruta):
    """CSV de --energy, con la cabecera paso,cinetica,potencial,total."""
    return _abrir(csv, ruta, CABECERA_ENERGIA)


def energia_escribir(csv, paso, cinetica, potencial):
    """Una fila por paso. El total se calcula aquí: así siempre es la suma de las otras dos."""
    if csv.f is None:
        print(f"{csv.ruta or '(sin ruta)'}: el CSV de energía no está abierto", file=sys.stderr)
        return IO_ERR_ARGUMENTO
    fila = "%d,%.17g,%.17g,%.17g\n" % (paso, cinetica, potencial, cinetica + potencial)
    return _escribir(csv, fila)


def energia_cerrar(csv):
    """Cierra el archivo; csv.f queda en None."""
    return _cerrar(csv)
