"""Resume medir.sh: recorrido y total de los pasos 1 a 10 por caso (mediana, mín, máx de las
repeticiones) y la razón de la mediana del recorrido frente a dyn64 con el mismo p."""

import csv
import glob
import os
import statistics
import sys

carpeta = sys.argv[1]
casos = {}
for ruta in glob.glob(os.path.join(carpeta, "t", "*.csv")):
    nombre = os.path.basename(ruta)[:-4]  # cumulos_p6_dyn64_r0
    dist, p, var, rep = nombre.split("_")
    rec = tot = 0.0
    for fila in csv.DictReader(open(ruta)):
        if int(fila["paso"]) >= 1:
            s = float(fila["segundos"])
            tot += s
            if fila["fase"] == "recorrido":
                rec += s
    casos.setdefault((dist, int(p[1:]), var), []).append((rec, tot))

orden = ["dyn64", "dyn512", "dyn2048", "sta64", "stabloque"]
print("dist         p   variante    n  recorrido med (min-max)       × dyn64   total med")
for dist in ["cumulos", "concentrado"]:
    for p in [6, 12]:
        base = statistics.median(r for r, _ in casos[(dist, p, "dyn64")])
        for var in orden:
            datos = casos.get((dist, p, var), [])
            if not datos:
                continue
            recs = [r for r, _ in datos]
            tots = [t for _, t in datos]
            med = statistics.median(recs)
            print(
                f"{dist:12s} {p:2d}  {var:10s} {len(datos):2d}  {med:6.3f}"
                f" ({min(recs):6.3f}-{max(recs):6.3f})"
                f"   {med / base:5.3f}   {statistics.median(tots):6.3f}"
            )
        print()
