"""karp_flatt: fracción serial medida (Karp-Flatt) y speedup por fase del escalado.

Lee las medianas de resultados/escalado/<equipo>/<version>/ (las de make bench) y, para
cada versión, distribución y p > 1, calcula:

- S = T(1) / T(p), con T el total de los pasos 1 a 10;
- e = (1/S − 1/p) / (1 − 1/p), la fracción serial «experimental» de Karp y Flatt. Si e se
  mantiene al subir p, lo que limita es la parte serial (Amdahl); si crece, lo que limita
  crece con p (coordinación, comunicación, desbalance o el hardware).

Después, con p = 6 (los núcleos de mac-karen y de pc2-camila), el speedup de cada fase por
separado y su peso en T(6), para ver qué fase deja de escalar.

Uso, desde la raíz:
    python resultados/analisis_fase6/karp_flatt.py --equipo ETIQUETA [--p-fases 6]
"""

import argparse
import csv
from pathlib import Path

VERSIONES = ("openmp", "pthreads", "multiprocessing", "mpi")
DISTS = ("uniforme", "cumulos")
FASES = ("orden", "construccion", "recorrido", "integracion", "comunicacion")
PS = (1, 2, 4, 6, 8, 12, 16)


def fases(ruta):
    """Segundos de cada fase sumados sobre los pasos 1 a 10."""
    total = dict.fromkeys(FASES, 0.0)
    with open(ruta, newline="") as f:
        for fila in csv.DictReader(f):
            if int(fila["paso"]) >= 1:
                total[fila["fase"]] += float(fila["segundos"])
    return total


def karp_flatt(speedup, p):
    return (1 / speedup - 1 / p) / (1 - 1 / p)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--equipo", required=True)
    ap.add_argument("--p-fases", type=int, default=6)
    a = ap.parse_args()
    raiz = Path("resultados/escalado") / a.equipo

    def leer(version, dist, p):
        return fases(raiz / version / f"{version}_{a.equipo}_{dist}_200000_p{p}.csv")

    print("Karp-Flatt: e por p (S entre paréntesis)")
    print(f"{'version':16}{'dist':9}" + "".join(f"{'p=' + str(p):>14}" for p in PS[1:]))
    for v in VERSIONES:
        for d in DISTS:
            t1 = sum(leer(v, d, 1).values())
            celdas = []
            for p in PS[1:]:
                s = t1 / sum(leer(v, d, p).values())
                celdas.append(f"{karp_flatt(s, p):7.3f} ({s:4.2f})")
            print(f"{v:16}{d:9}" + "".join(f"{c:>14}" for c in celdas))

    p = a.p_fases
    print(f"\nSpeedup de cada fase con p = {p} (y su % de T({p}))")
    print(f"{'version':16}{'dist':9}" + "".join(f"{f:>20}" for f in FASES))
    for v in VERSIONES:
        for d in DISTS:
            f1, fp = leer(v, d, 1), leer(v, d, p)
            tp = sum(fp.values())
            celdas = []
            for f in FASES:
                if fp[f] == 0:
                    celdas.append("—")
                    continue
                s = f"{f1[f] / fp[f]:5.2f}" if f1[f] > 0 else "  —  "
                celdas.append(f"{s} ({100 * fp[f] / tp:4.1f} %)")
            print(f"{v:16}{d:9}" + "".join(f"{c:>20}" for c in celdas))


if __name__ == "__main__":
    main()
