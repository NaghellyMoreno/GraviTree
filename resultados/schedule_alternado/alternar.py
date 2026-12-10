"""alternar: static frente a dynamic en v3 (OpenMP), alternando en cada repetición.

Mismo protocolo que tools/medir_escalado.py (θ = 0,5, 10 pasos, sin --energy, semilla 42,
total de los pasos 1 a 10), pero cada caso (repetición, distribución, p) corre static y
dynamic uno tras otro. Así una deriva del equipo (temperatura, carga) afecta a los dos por
igual. El orden se invierte en cada repetición (static primero en las pares, dynamic en las
impares), para que ninguno corra siempre segundo.

Uso, desde la raíz con el entorno activo:
    python resultados/schedule_alternado/alternar.py --equipo ETIQUETA [--reps 3]
        [-p "1 2 4 6 8 12 16"]

Escribe en resultados/schedule_alternado/<equipo>/: corridas/<sched>_<dist>_p<p>_r<rep>.csv (el
--timing de cada corrida) y totales.csv (una fila por corrida). Imprime el resumen.
"""

import argparse
import csv
import statistics
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from medir_escalado import PASOS, THETA, entrada, fases  # noqa: E402

AQUI = Path(__file__).resolve().parent
BINARIO = "build/omp/gravitree_openmp"
DISTS = ("uniforme", "cumulos")
N = 200_000


def correr(salida, equipo, sched, dist, p, rep):
    ruta = salida / "corridas" / f"{sched}_{dist}_p{p}_r{rep}.csv"
    orden = [BINARIO, "--input", str(entrada(Path("data"), dist, N)), "--steps", str(PASOS),
             "--theta", str(THETA), "-p", str(p), "--timing", str(ruta),
             "--equipo", equipo, "--schedule", sched]  # fmt: skip
    subprocess.run(orden, check=True, capture_output=True)
    return sum(fases(ruta).values())


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--equipo", required=True, help="etiqueta de resultados/equipos.csv")
    ap.add_argument("--reps", type=int, default=3)
    ap.add_argument("-p", default="1 2 4 6 8 12 16")
    a = ap.parse_args()
    ps = [int(x) for x in a.p.split()]
    salida = AQUI / a.equipo
    (salida / "corridas").mkdir(parents=True, exist_ok=True)

    t = {}  # (sched, dist, p) -> [total de cada repetición]
    filas = []
    for rep in range(a.reps):
        orden = ("static", "dynamic") if rep % 2 == 0 else ("dynamic", "static")
        for dist in DISTS:
            for p in ps:
                for sched in orden:
                    total = correr(salida, a.equipo, sched, dist, p, rep)
                    t.setdefault((sched, dist, p), []).append(total)
                    filas.append((rep, dist, p, sched, f"{total:.4f}"))
                    print(f"r{rep} {dist} p={p} {sched}: {total:.3f} s", flush=True)

    with open(salida / "totales.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(("rep", "distribucion", "p", "schedule", "total"))
        w.writerows(filas)

    print("\ndist       p  dynamic   static  st/dy  sp dy  sp st  st/dy por repetición")
    for dist in DISTS:
        md = {s: {p: statistics.median(t[(s, dist, p)]) for p in ps} for s in ("dynamic", "static")}
        for p in ps:
            d, s = md["dynamic"][p], md["static"][p]
            # Cociente emparejado: static y dynamic de la misma repetición corrieron seguidos.
            st, dy = t[("static", dist, p)], t[("dynamic", dist, p)]
            pares = [x / y for x, y in zip(st, dy, strict=True)]
            print(f"{dist:9}{p:>3} {d:8.3f} {s:8.3f} {s / d:6.3f} "
                  f"{md['dynamic'][ps[0]] / d:6.2f} {md['static'][ps[0]] / s:6.2f}  "
                  + " ".join(f"{x:.3f}" for x in pares))  # fmt: skip


if __name__ == "__main__":
    main()
