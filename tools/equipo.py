"""Escribe la fila de este computador en resultados/equipos.csv para web/resultados.html.

La página dibuja las líneas de núcleos físicos e hilos de cada equipo, pero un navegador
no puede saber cuántos núcleos tenía el computador que midió: solo ve el suyo, y en hilos
lógicos. Por eso cada autora corre esto una vez en su computador, con la misma etiqueta
que pasa a --equipo al medir:

    python tools/equipo.py --equipo pc1-karen

Lo detecta con `lscpu -p=CORE,SOCKET` y /proc/cpuinfo en Linux y WSL2, y con `sysctl`
en macOS. --nucleos, --hilos y --descripcion reemplazan lo detectado. Si el equipo ya
está en el archivo, se reemplaza su fila; las demás quedan igual y en el mismo orden.

Salida: 0 si escribió la fila, 2 si un dato no sirve o no se pudo detectar.
"""

import argparse
import platform
import subprocess
import sys
from pathlib import Path

CABECERA = "equipo,nucleos,hilos,descripcion"
PROHIBIDOS = ', "\t\r\n'  # como --equipo en el CSV de tiempos: sin coma, comillas ni espacios


def nucleos_lscpu(texto):
    """(núcleos físicos, hilos) de la salida de `lscpu -p=CORE,SOCKET`.

    Cada fila que no es comentario es un hilo; un núcleo es un par (núcleo, socket)
    distinto, porque los ids de núcleo se repiten en cada socket.
    """
    filas = [linea.strip() for linea in texto.splitlines()]
    filas = [f for f in filas if f and not f.startswith("#")]
    if not filas:
        raise ValueError("lscpu no listó ningún procesador")
    return len(set(filas)), len(filas)


def modelo_cpuinfo(texto):
    """Nombre del procesador en /proc/cpuinfo, o "" si no lo trae (algunos ARM)."""
    for linea in texto.splitlines():
        clave, _, valor = linea.partition(":")
        if clave.strip() == "model name":
            return valor.strip()
    return ""


def leer_sysctl(texto):
    """(núcleos, hilos, modelo) de `sysctl -n` con hw.physicalcpu, hw.logicalcpu y el modelo."""
    lineas = texto.splitlines()
    if len(lineas) < 3:
        raise ValueError("sysctl no devolvió núcleos, hilos y modelo")
    return int(lineas[0]), int(lineas[1]), lineas[2].strip()


def _correr(comando):
    return subprocess.run(comando, capture_output=True, text=True, check=True).stdout


def detectar():
    """(núcleos físicos, hilos, modelo) de este computador; ValueError si no se puede."""
    sistema = platform.system()
    try:
        if sistema == "Linux":
            nucleos, hilos = nucleos_lscpu(_correr(["lscpu", "-p=CORE,SOCKET"]))
            modelo = modelo_cpuinfo(Path("/proc/cpuinfo").read_text(encoding="utf-8"))
            return nucleos, hilos, _limpiar(modelo)
        if sistema == "Darwin":
            claves = ["hw.physicalcpu", "hw.logicalcpu", "machdep.cpu.brand_string"]
            nucleos, hilos, modelo = leer_sysctl(_correr(["sysctl", "-n", *claves]))
            return nucleos, hilos, _limpiar(modelo)
    except (OSError, subprocess.CalledProcessError) as e:
        raise ValueError(f"no se pudo detectar el procesador: {e}") from e
    raise ValueError(f"no sé detectar el procesador en {sistema}: usar --nucleos y --hilos")


def _limpiar(texto):
    """Descripción en una sola celda: la página separa por comas y no entiende comillas."""
    return " ".join(texto.replace(",", " ").replace('"', " ").split())


def actualizar(ruta, equipo, nucleos, hilos, descripcion):
    """Agrega o reemplaza la fila de `equipo` en el CSV `ruta`; ValueError si algo no sirve.

    Valida todo antes de tocar el archivo, así que un error nunca lo deja a medias.
    """
    if not equipo or any(c in PROHIBIDOS for c in equipo):
        raise ValueError(f"equipo inválido: {equipo!r} (sin coma, comillas ni espacios)")
    if nucleos < 1 or hilos < nucleos:
        raise ValueError(f"se necesita 1 <= núcleos <= hilos (núcleos {nucleos}, hilos {hilos})")
    ruta = Path(ruta)
    filas = []
    if ruta.exists():
        lineas = ruta.read_text(encoding="utf-8").splitlines()
        if not lineas or lineas[0].strip() != CABECERA:
            raise ValueError(f"{ruta}: la cabecera no es {CABECERA}; no se pisa")
        filas = [f for f in lineas[1:] if f.strip()]
    nueva = f"{equipo},{nucleos},{hilos},{_limpiar(descripcion)}"
    salida, puesta = [], False
    for f in filas:
        if f.split(",")[0].strip() != equipo:
            salida.append(f)
        elif not puesta:  # la primera fila del equipo se reemplaza; si se repetía, sobra
            salida.append(nueva)
            puesta = True
    if not puesta:
        salida.append(nueva)
    ruta.parent.mkdir(parents=True, exist_ok=True)
    ruta.write_text("\n".join([CABECERA, *salida]) + "\n", encoding="utf-8")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--equipo", required=True, help="la misma etiqueta de --equipo al medir")
    ap.add_argument("--nucleos", type=int, help="núcleos físicos (si no, se detectan)")
    ap.add_argument("--hilos", type=int, help="hilos lógicos (si no, se detectan)")
    ap.add_argument("--descripcion", help="texto libre (si no, el modelo del procesador)")
    ap.add_argument("--salida", default="resultados/equipos.csv", help="archivo que se escribe")
    a = ap.parse_args(argv)
    try:
        nucleos, hilos, descripcion = a.nucleos, a.hilos, a.descripcion
        if nucleos is None or hilos is None or descripcion is None:
            d_nucleos, d_hilos, d_modelo = detectar()
            nucleos = d_nucleos if nucleos is None else nucleos
            hilos = d_hilos if hilos is None else hilos
            descripcion = d_modelo if descripcion is None else descripcion
        actualizar(a.salida, a.equipo, nucleos, hilos, descripcion)
    except ValueError as e:
        print(f"equipo: {e}", file=sys.stderr)
        return 2
    print(f"equipo: {a.equipo},{nucleos},{hilos},{_limpiar(descripcion)} en {a.salida}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
