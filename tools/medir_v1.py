"""medir_v1: mediciones de v1 multiprocessing para elegir --estrategia.

Corre la secuencial de Python y v1 (build/py/, de make py) sobre la distribución
uniforme con θ = 0,5 y 10 pasos, sin --energy, y escribe:

- un CSV de --timing por corrida en CARPETA/ (version_estrategia_N_p_rep.csv);
- CARPETA/resumen.csv: segundos por fase (suma de los pasos 1 a 10, sin el paso 0) de
  la repetición mediana por total, y el speedup frente a la secuencial del mismo N.

Casos (docs/ALGORITMO.md, «Decisión de estrategia»): N = 20 000 y 200 000, p ∈ {1, 2,
4, 6}, las tres estrategias; mensajes es la acotada y con N = 200 000 solo se mide con
p ∈ {1, 6}.

Uso, desde la raíz con el entorno activo:
    python tools/medir_v1.py [--equipo ETIQUETA] [--reps 3] [--carpeta resultados/medicion_v1]
"""

import argparse
import csv
import statistics
import subprocess
from pathlib import Path

FASES = ("orden", "construccion", "recorrido", "integracion", "comunicacion")
ESTRATEGIAS = ("compartida", "local", "mensajes")
TAMANOS = (20_000, 200_000)
PROCESOS = (1, 2, 4, 6)
P_ACOTADA = (1, 6)  # mensajes con N = 200 000
PASOS = 10
THETA = 0.5


def casos():
    for n in TAMANOS:
        yield n, "secuencial", None, 1
        for estrategia in ESTRATEGIAS:
            acotada = estrategia == "mensajes" and n == 200_000
            for p in P_ACOTADA if acotada else PROCESOS:
                yield n, "multiprocessing", estrategia, p


def entrada(n):
    ruta = Path(f"data/uniforme_{n}.txt")
    if not ruta.exists():
        subprocess.run(
            ["python", "tools/genera.py", "--dist", "uniforme", "-n", str(n), "--seed", "42",
             "--output", str(ruta)],
            check=True,
        )  # fmt: skip
    return ruta


def fases(ruta):
    """Segundos por fase sumados sobre los pasos 1 a PASOS (el paso 0 es el cálculo
    inicial, sin kick)."""
    total = dict.fromkeys(FASES, 0.0)
    with open(ruta) as f:
        for fila in csv.DictReader(f):
            if int(fila["paso"]) >= 1:
                total[fila["fase"]] += float(fila["segundos"])
    return total


def correr(n, version, estrategia, p, rep, args):
    nombre = f"{version}_{estrategia or 'sec'}_{n}_{p}_{rep}.csv"
    tiempos = args.carpeta / nombre
    orden = [f"build/py/gravitree_{version}", "--input", str(entrada(n)), "--steps",
             str(PASOS), "--theta", str(THETA), "-p", str(p), "--timing", str(tiempos)]  # fmt: skip
    if estrategia is not None:
        orden += ["--estrategia", estrategia]
    if args.equipo:
        orden += ["--equipo", args.equipo]
    subprocess.run(orden, check=True, capture_output=True)
    return fases(tiempos)


def main():
    analizador = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    analizador.add_argument("--equipo", default="")
    analizador.add_argument("--reps", type=int, default=3)
    analizador.add_argument("--carpeta", type=Path, default=Path("resultados/medicion_v1"))
    args = analizador.parse_args()
    args.carpeta.mkdir(parents=True, exist_ok=True)

    filas, base = [], {}
    for n, version, estrategia, p in casos():
        reps = [correr(n, version, estrategia, p, r, args) for r in range(args.reps)]
        totales = [sum(t.values()) for t in reps]
        mediana = reps[totales.index(statistics.median_low(totales))]
        total = sum(mediana.values())
        if version == "secuencial":
            base[n] = total
        fila = {"N": n, "estrategia": estrategia or "secuencial", "p": p}
        fila.update({f: round(mediana[f], 4) for f in FASES})
        fila["total"] = round(total, 4)
        fila["speedup"] = round(base[n] / total, 2)
        filas.append(fila)
        print(",".join(str(v) for v in fila.values()), flush=True)

    with open(args.carpeta / "resumen.csv", "w", newline="") as f:
        escritor = csv.DictWriter(f, fieldnames=list(filas[0]), lineterminator="\n")
        escritor.writeheader()
        escritor.writerows(filas)


if __name__ == "__main__":
    main()
