"""cli: línea de comandos de GraviTree y el programa común. Traducción de c/src/adaptadores/cli.c.

Capa 3 (adaptadores). cli_leer reconoce los parámetros comunes del contrato
(docs/ALGORITMO.md) y guarda toda otra opción en par.extra, que las versiones leen solo
con param_extra. main_gravitree es el programa común a todas las versiones: conecta el
puerto Salidas con io_texto y tiempos_csv.

Mismas reglas que C: --clave valor y --clave=valor (y -p 4 o -p=4); los números se
validan con la sintaxis de strtol y strtod (sin "1_000", que int() y float() de Python
aceptarían); los enteros, hasta INT_MAX. No se usa argparse porque tiene otras reglas:
abrevia opciones, no guarda las desconocidas y sale con código 2 por su cuenta.
"""

import math
import re
import sys

from gravitree.adaptadores.io_texto import ErrorIO, guardar_acc, leer_particulas
from gravitree.adaptadores.tiempos_csv import (
    ArchivoCsv,
    energia_abrir,
    energia_cerrar,
    energia_escribir,
    tiempos_abrir,
    tiempos_cerrar,
    tiempos_escribir,
)
from gravitree.aplicacion.parametros import PARAM_EXTRA_MAX, Parametros
from gravitree.aplicacion.simulacion import simulacion_ejecutar

# Códigos de salida del ejecutable (cli.h).
MAIN_OK = 0
MAIN_ERR_EJECUCION = 1  # lectura, escritura o simulación
MAIN_ERR_PARAMETROS = 2  # cli_leer rechazó argv

INT_MAX = 2**31 - 1  # el int de C en las plataformas del proyecto

# Los parámetros comunes del contrato, sin guiones.
COMUNES = ("input", "steps", "dt", "eps", "theta", "p", "dump-acc", "energy", "timing", "equipo")

# Sintaxis de strtol (base 10) y de strtod (decimal), con los espacios iniciales que ellos
# saltan. La de strtod no incluye la hexadecimal (0x1p3): nadie la usa en la línea de
# comandos.
_ESPACIOS = "[ \t\n\v\f\r]*"
_ENTERO = re.compile(_ESPACIOS + r"[+-]?[0-9]+")
_REAL = re.compile(_ESPACIOS + r"[+-]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")
_NO_FINITO = re.compile(_ESPACIOS + r"[+-]?(?:inf(?:inity)?|nan(?:\([0-9a-z_]*\))?)", re.I)


def _leer_entero(texto, minimo):
    """Entero de todo el texto, dentro de [minimo, INT_MAX]; None si no sirve."""
    if _ENTERO.fullmatch(texto) is None:
        return None
    v = int(texto)
    return v if minimo <= v <= INT_MAX else None


def _leer_real(texto, positivo):
    """Real finito de todo el texto; si positivo, además > 0, si no, >= 0. None si no sirve."""
    if _REAL.fullmatch(texto) is None:
        return None
    v = float(texto)
    if not math.isfinite(v) or not (v > 0.0 if positivo else v >= 0.0):
        return None
    return v


def _es_numero(texto):
    """Verdadero si el texto entero es un número para strtod: "-5" es un valor, no opción."""
    return _REAL.fullmatch(texto) is not None or _NO_FINITO.fullmatch(texto) is not None


def _guiones(clave):
    """Los guiones con que se escribe la opción, para los mensajes."""
    return "-" if clave == "p" else "--"


def _asignar_comun(par, clave, valor):
    """Guarda el valor de un parámetro común; False si el valor no sirve."""
    if clave in ("steps", "p"):
        v = _leer_entero(valor, 0 if clave == "steps" else 1)
    elif clave == "dt":
        v = _leer_real(valor, True)
    elif clave in ("eps", "theta"):
        v = _leer_real(valor, False)
    else:
        v = valor if valor != "" else None  # una ruta o una etiqueta vacía no sirve
    if v is None:
        return False
    setattr(par, clave.replace("-", "_"), v)  # "dump-acc" → par.dump_acc
    return True


def _error(mensaje):
    print(f"gravitree: {mensaje}", file=sys.stderr)


def cli_leer(argv):
    """Parametros desde argv[1:] (argv[0] es el programa, como sys.argv), o None si no sirve.

    Toda opción que no sea común va a par.extra, con la clave sin guiones; si no lleva
    valor, vale "1". Devuelve None, con el motivo en stderr, si falta --input, si un valor
    no es válido o si hay más de PARAM_EXTRA_MAX opciones extra (contando repetidas,
    como en C).
    """
    par = Parametros()
    n_extra = 0
    k = 1
    while k < len(argv):
        arg = argv[k]
        if arg.startswith("--"):
            clave = arg[2:]
        elif arg == "-p" or arg.startswith("-p="):
            clave = arg[1:]
        else:
            _error(f"argumento inesperado: {arg}")
            return None

        valor = None
        if "=" in clave:
            clave, valor = clave.split("=", 1)
        if clave == "":
            _error(f"opción sin nombre: {arg}")
            return None

        if clave in COMUNES:
            # Los comunes siempre llevan valor: el siguiente argumento, aunque empiece con
            # '-' (--dt -0.001 llega a _leer_real y ahí se rechaza).
            if valor is None:
                if k + 1 >= len(argv):
                    _error(f"{_guiones(clave)}{clave} necesita un valor")
                    return None
                k += 1
                valor = argv[k]
            if not _asignar_comun(par, clave, valor):
                _error(f'valor inválido para {_guiones(clave)}{clave}: "{valor}"')
                return None
            k += 1
            continue

        # Extra: el siguiente argumento es su valor salvo que sea otra opción; un número
        # negativo sí es un valor.
        if valor is None:
            siguiente = argv[k + 1] if k + 1 < len(argv) else None
            if siguiente is not None and (not siguiente.startswith("-") or _es_numero(siguiente)):
                k += 1
                valor = siguiente
            else:
                valor = "1"
        if n_extra >= PARAM_EXTRA_MAX:
            _error(f"más de {PARAM_EXTRA_MAX} opciones extra (--{clave})")
            return None
        n_extra += 1
        par.extra[clave] = valor  # si se repite, gana la última
        k += 1

    if par.input is None:
        _error("falta --input")
        return None
    return par


class SalidasArchivo:
    """El puerto Salidas sobre archivos: --dump-acc, --energy y --timing.

    Guarda las rutas, los CSV abiertos y las columnas fijas de --timing (version, equipo,
    N, p, theta). Cada salida se conecta solo si se pidió; las demás quedan en None.
    """

    def __init__(self, par, version, n):
        self.ruta_acc = par.dump_acc
        self.ruta_energia = par.energy
        self.ruta_tiempos = par.timing
        self.energia = ArchivoCsv()
        self.tiempos = ArchivoCsv()
        self.version = version
        self.equipo = par.equipo
        self.n = n
        self.p = par.p
        self.theta = par.theta
        self.guardar_acc = self._guardar_acc if par.dump_acc is not None else None
        self.escribir_energia = None  # se conectan al abrir su CSV
        self.escribir_tiempo = None

    def _guardar_acc(self, ps):
        return guardar_acc(self.ruta_acc, ps.acc, ps.perm)

    def _escribir_energia(self, paso, cinetica, potencial):
        return energia_escribir(self.energia, paso, cinetica, potencial)

    def _escribir_tiempo(self, paso, fase, segundos):
        return tiempos_escribir(
            self.tiempos,
            self.version,
            self.equipo,
            self.n,
            self.p,
            self.theta,
            paso,
            fase,
            segundos,
        )

    def conectar_sin_escribir(self):
        """Conecta las salidas pedidas a _no_escribir: no abre ni crea ningún archivo."""
        if self.ruta_acc is not None:
            self.guardar_acc = _no_escribir
        if self.ruta_energia is not None:
            self.escribir_energia = _no_escribir
        if self.ruta_tiempos is not None:
            self.escribir_tiempo = _no_escribir


def _no_escribir(*_):
    """Una salida pedida que este proceso no escribe: no hace nada y devuelve 0."""
    return 0


def main_gravitree(motor, argv, escribe=True):
    """El programa completo, común a todas las versiones: cli_leer → leer_particulas →
    abre los CSV pedidos → simulacion_ejecutar con el Motor → cierra todo.

    Cada versión tiene un punto de entrada de una línea que la llama con su Motor.
    Devuelve MAIN_OK, MAIN_ERR_EJECUCION o MAIN_ERR_PARAMETROS.

    Con escribe=False no se crea ningún archivo, pero las salidas pedidas quedan
    conectadas (devuelven 0 sin hacer nada): así simulacion llama a reunir en los mismos
    momentos que en el proceso que escribe. En MPI, escribe es rank == 0.
    """
    par = cli_leer(argv)
    if par is None:
        return MAIN_ERR_PARAMETROS
    try:
        ps = leer_particulas(par.input)
    except ErrorIO:
        return MAIN_ERR_EJECUCION  # el mensaje ya salió por stderr

    sal = SalidasArchivo(par, motor.nombre, ps.n)
    r = 0
    try:
        if not escribe:
            sal.conectar_sin_escribir()
        elif par.energy is not None:
            r = energia_abrir(sal.energia, par.energy)
            sal.escribir_energia = sal._escribir_energia
        if r == 0 and escribe and par.timing is not None:
            r = tiempos_abrir(sal.tiempos, par.timing)
            sal.escribir_tiempo = sal._escribir_tiempo
        if r == 0:
            r = simulacion_ejecutar(motor, par, ps, sal)
    finally:
        # Se cierra siempre (sin abrir no hace nada): el cierre vacía el búfer y puede
        # fallar recién ahí.
        r_energia = energia_cerrar(sal.energia)
        r_tiempos = tiempos_cerrar(sal.tiempos)
    if r != 0 or r_energia != 0 or r_tiempos != 0:
        return MAIN_ERR_EJECUCION
    return MAIN_OK
