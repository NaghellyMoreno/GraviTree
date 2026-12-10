"""Resume medir.sh: por caso, la mediana de las repeticiones de cada fase (pasos 1 a 10),
orden + construcción y el total."""

import csv
import glob
import os
import statistics
import sys

carpeta = sys.argv[1]
casos = {}
for ruta in glob.glob(os.path.join(carpeta, "t", "*.csv")):
    nombre = os.path.basename(ruta)[:-4]  # cumulos_p6_omp_passive_r0
    dist, p, resto = nombre.split("_", 2)
    var, rep = resto.rsplit("_", 1)
    fases = {}
    for fila in csv.DictReader(open(ruta)):
        if int(fila["paso"]) >= 1:
            fases[fila["fase"]] = fases.get(fila["fase"], 0.0) + float(fila["segundos"])
    casos.setdefault((dist, int(p[1:]), var), []).append(fases)


def mediana(datos, fase):
    return statistics.median(f.get(fase, 0.0) for f in datos)


print("dist       p   variante     n   orden  constr  orden+c  recorrido  total")
for dist in ["cumulos", "uniforme"]:
    for p in [6, 12]:
        for var in ["omp", "omp_passive", "pth"]:
            datos = casos.get((dist, p, var), [])
            if not datos:
                continue
            orden = mediana(datos, "orden")
            constr = mediana(datos, "construccion")
            oc = statistics.median(f["orden"] + f["construccion"] for f in datos)
            total = statistics.median(sum(f.values()) for f in datos)
            print(
                f"{dist:10s} {p:2d}  {var:11s} {len(datos):2d}  {orden:6.3f}  {constr:6.3f}"
                f"  {oc:6.3f}   {mediana(datos, 'recorrido'):6.3f}   {total:6.3f}"
            )
        print()
