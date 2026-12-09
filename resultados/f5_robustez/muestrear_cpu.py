"""Ocupación de cada CPU lógica cada 0,1 s, leída de /proc/stat (Linux y WSL2).

Uso: python muestrear_cpu.py salida.csv   (termina con SIGTERM, p. ej. kill).
Escribe t,cpu0,cpu1,...: la fracción de cada intervalo en que la CPU no estuvo ociosa.
Es lo mismo que dibuja htop o el Monitor de Actividad, pero queda en un archivo.
"""

import signal
import sys
import time

INTERVALO = 0.1


def leer():
    """{cpuN: (tiempo total, tiempo ocioso)} en ticks, acumulados desde el arranque."""
    filas = {}
    with open("/proc/stat") as f:
        for linea in f:
            if linea.startswith("cpu") and linea[3].isdigit():
                campos = linea.split()
                v = [int(x) for x in campos[1:9]]
                filas[campos[0]] = (sum(v), v[3] + v[4])  # idle + iowait
    return filas


def main():
    seguir = [True]
    signal.signal(signal.SIGTERM, lambda *_: seguir.__setitem__(0, False))
    antes, t0 = leer(), time.monotonic()
    cpus = sorted(antes, key=lambda k: int(k[3:]))
    with open(sys.argv[1], "w") as out:
        out.write("t," + ",".join(cpus) + "\n")
        while seguir[0]:
            time.sleep(INTERVALO)
            ahora = leer()
            fracciones = []
            for k in cpus:
                total = ahora[k][0] - antes[k][0]
                ocioso = ahora[k][1] - antes[k][1]
                fracciones.append(0.0 if total == 0 else 1 - ocioso / total)
            t = time.monotonic() - t0
            out.write(f"{t:.2f}," + ",".join(f"{x:.2f}" for x in fracciones) + "\n")
            antes = ahora


if __name__ == "__main__":
    main()
