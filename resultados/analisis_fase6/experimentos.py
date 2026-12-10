"""experimentos: pruebas para el análisis de la fase 6, alternando variantes en cada repetición.

Tres experimentos, uno por subcomando. En todos: semilla 42, N = 200 000, 10 pasos, sin
--energy y el total de los pasos 1 a 10. Dentro de cada repetición corren todas las
variantes seguidas, y en las repeticiones impares en orden inverso, para que una deriva
del equipo (temperatura, carga) las afecte por igual.

- chunk:   v3 con p = 6, --schedule static y dynamic, --chunk de 1 a N/p (33 334), en
           cúmulos y concentrado. ¿Desde qué chunk static se desbalancea?
- nucleos: la secuencial de C (p = 1) y v3 con p = 4, normal y con «taskpolicy -b»
           (prioridad de fondo: macOS la corre en los núcleos de eficiencia). Da r, la
           velocidad de un núcleo de eficiencia frente a uno de rendimiento.
- theta:   v3 y v2 (MPI), p = 1 y 6, θ = 0,3, 0,5 y 0,7, en cúmulos. ¿Cómo cambian el
           speedup y el peso de la comunicación con el trabajo por partícula?

Uso, desde la raíz con el entorno activo:
    python resultados/analisis_fase6/experimentos.py {chunk,nucleos,theta} --equipo ETIQUETA \
        [--reps N]

nucleos usa taskpolicy, que solo existe en macOS.

Escribe en resultados/analisis_fase6/<equipo>/: <experimento>.csv (una fila por corrida, con los
segundos de cada fase) y corridas/<experimento>/ (el --timing de cada corrida). Imprime
el resumen (medianas).
"""

import argparse
import csv
import platform
import statistics
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from medir_escalado import FASES, PASOS, entrada, fases  # noqa: E402

AQUI = Path(__file__).resolve().parent
N = 200_000
OPENMP = "build/omp/gravitree_openmp"
SECUENCIAL_C = "build/cc/gravitree_secuencial"
MPI = "build/py/gravitree_mpi"
CHUNKS = (1, 16, 64, 256, 1024, 4096, 33_334)


def correr(salida, equipo, experimento, nombre, binario, dist, p, theta, extra, antes):
    """Corre una vez y devuelve los segundos de cada fase (pasos 1 a 10)."""
    ruta = salida / "corridas" / experimento / f"{nombre}.csv"
    ruta.parent.mkdir(parents=True, exist_ok=True)
    orden = [*antes, binario, "--input", str(entrada(Path("data"), dist, N)),
             "--steps", str(PASOS), "--theta", str(theta), "-p", str(p),
             "--timing", str(ruta), "--equipo", equipo, *extra]  # fmt: skip
    subprocess.run(orden, check=True, capture_output=True)
    return fases(ruta)


def casos_chunk():
    """(nombre, binario, dist, p, theta, extra, antes) de cada variante."""
    return [(f"{dist}_{s}_c{c}", OPENMP, dist, 6, 0.5, ("--schedule", s, "--chunk", str(c)), ())
            for dist in ("cumulos", "concentrado") for c in CHUNKS
            for s in ("static", "dynamic")]  # fmt: skip


def casos_nucleos():
    casos = []
    for modo, antes in (("rendimiento", ()), ("eficiencia", ("taskpolicy", "-b"))):
        casos.append((f"secuencial_p1_{modo}", SECUENCIAL_C, "uniforme", 1, 0.5, (), antes))
        casos.append((f"openmp_p4_{modo}", OPENMP, "uniforme", 4, 0.5, (), antes))
    return casos


def casos_theta():
    return [(f"{v}_p{p}_t{t}", b, "cumulos", p, t, (), ())
            for v, b in (("openmp", OPENMP), ("mpi", MPI)) for p in (1, 6)
            for t in (0.3, 0.5, 0.7)]  # fmt: skip


CASOS = {"chunk": casos_chunk, "nucleos": casos_nucleos, "theta": casos_theta}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("experimento", choices=CASOS)
    ap.add_argument("--equipo", required=True, help="etiqueta de resultados/equipos.csv")
    ap.add_argument("--reps", type=int, default=5)
    a = ap.parse_args()
    if a.experimento == "nucleos" and platform.system() != "Darwin":
        sys.exit("experimentos: nucleos usa taskpolicy, que solo existe en macOS")
    salida = AQUI / a.equipo
    casos = CASOS[a.experimento]()

    filas = []
    for rep in range(a.reps):
        for nombre, binario, dist, p, theta, extra, antes in casos[:: 1 if rep % 2 == 0 else -1]:
            f = correr(salida, a.equipo, a.experimento, f"{nombre}_r{rep}", binario, dist, p,
                       theta, extra, antes)  # fmt: skip
            total = sum(f.values())
            filas.append({"rep": rep, "caso": nombre, "total": total, **f})
            print(f"r{rep} {nombre}: {total:.3f} s", flush=True)

    with open(salida / f"{a.experimento}.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["rep", "caso", "total", *FASES], lineterminator="\n")
        w.writeheader()
        w.writerows(filas)

    print(f"\n{'caso':28}{'mediana':>9}{'min':>8}{'max':>8}" + "".join(f"{f:>13}" for f in FASES))
    for nombre, *_ in casos:
        mias = [x for x in filas if x["caso"] == nombre]
        tot = [x["total"] for x in mias]
        med = {f: statistics.median(x[f] for x in mias) for f in FASES}
        print(f"{nombre:28}{statistics.median(tot):9.3f}{min(tot):8.3f}{max(tot):8.3f}"
              + "".join(f"{med[f]:13.3f}" for f in FASES))  # fmt: skip


if __name__ == "__main__":
    main()
