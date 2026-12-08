"""opciones: las opciones propias de v2 (--particion y --medir-bytes).

Capa 4 (versiones), sin MPI. Ver docs/ALGORITMO.md, «Parámetros propios» y «Plan de
paralelización de v2», decisiones i, j y k. Sale de motor.py para que quede corto:
validar es puro (devuelve el mensaje, y el motor sale con código 2), y los contadores de
--medir-bytes solo suman enteros (no leen ningún reloj).
"""

from gravitree.aplicacion.parametros import param_extra

PARTICIONES = ("conteo",)  # costo llega en el paso 16 (decisión k)
BYTES_NODO = 72  # un nodo del árbol: 4 int64 y 5 float64
BYTES_LET = 32  # una fila de la LET: x, y, z y masa en float64
BYTES_MIGRA = 64  # una partícula en ordenar: pos, v y m (7 float64) y perm (int64)


def opciones_validar(par, size):
    """(mensaje, medir_bytes): mensaje es None si -p, --particion y --medir-bytes sirven;
    si no, el error (código 2), y medir_bytes no importa."""
    if par.p != size:
        return f"-p {par.p} no coincide con el número de procesos ({size})", False
    particion = param_extra(par, "particion", PARTICIONES[0])
    if particion == "costo":
        return "--particion costo no está implementada todavía", False
    if particion not in PARTICIONES:
        return f'--particion debe ser conteo: "{particion}"', False
    # Sin valor, como --medir-reserva: cli la guarda como "1"; otro valor es un error,
    # para que --medir-bytes 0 no mida en silencio.
    medir = param_extra(par, "medir-bytes", None)
    if medir is not None and medir != "1":
        return f'--medir-bytes no lleva valor: "{medir}"', False
    return None, medir is not None


class Bytes:
    """Contadores de --medir-bytes de un proceso, acumulados en todos los pasos. Solo
    cuentan lo recibido de OTROS procesos (lo propio no viaja)."""

    def __init__(self, rank):
        self.rank = rank
        self.n_local = 0
        self.let = 0
        self.arboles_remotos = 0
        self.migracion = 0

    def sumar_migracion(self, recibe):
        """recibe[q]: partículas recibidas de q en los Alltoallv de ordenar."""
        self.migracion += (int(recibe.sum()) - int(recibe[self.rank])) * BYTES_MIGRA

    def sumar_let(self, recibe, n_nodos):
        """recibe[q]: filas de la LET recibidas de q; n_nodos[q]: del árbol local de q."""
        self.let += (int(recibe.sum()) - int(recibe[self.rank])) * BYTES_LET
        remotos = int(n_nodos.sum()) - int(n_nodos[self.rank])
        self.arboles_remotos += remotos * BYTES_NODO

    def linea(self):
        """La línea de «Parámetros propios»; razon es 0 si no hay árboles remotos (p = 1)."""
        b, a = self.let, self.arboles_remotos
        razon = b / a if a > 0 else 0.0
        return (
            f"{self.rank},medir_bytes,n_local,{self.n_local},bytes_let,{b},"
            f"bytes_arboles_remotos,{a},razon,{razon:.17g},bytes_migracion,{self.migracion}"
        )
