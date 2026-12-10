#!/bin/bash
# ¿Con p = 6, static pierde porque dos hilos caen en el mismo núcleo?
# Compara los hilos libres con los hilos fijados uno por núcleo físico
# (OMP_PLACES=cores OMP_PROC_BIND=spread). Cúmulos, N = 200 000, 10 pasos,
# 5 repeticiones intercaladas. Uso (desde la raíz del repo): bash fijar.sh SALIDA
set -u
O=$1
mkdir -p "$O"
for rep in 0 1 2 3 4; do
  for fij in libre nucleos; do
    for v in dyn64 sta64 stabloque; do
      case $v in
      dyn64) s=dynamic c=64 ;;
      sta64) s=static c=64 ;;
      stabloque) s=static c=33334 ;; # 200 000 / 6, hacia arriba: un bloque por hilo
      esac
      if [ $fij = nucleos ]; then
        export OMP_PLACES=cores OMP_PROC_BIND=spread
      else
        unset OMP_PLACES OMP_PROC_BIND
      fi
      build/omp/gravitree_openmp --input data/cumulos_200000.txt --steps 10 -p 6 \
        --schedule $s --chunk $c --timing "$O/${fij}_${v}_r$rep.csv" >/dev/null 2>&1 || echo FALLO
    done
  done
done
unset OMP_PLACES OMP_PROC_BIND
python3 - "$O" <<'PY'
import csv, glob, os, statistics, sys
d = {}
for f in glob.glob(sys.argv[1] + "/*.csv"):
    fij, v, _ = os.path.basename(f)[:-4].split("_")
    rec = sum(float(x["segundos"]) for x in csv.DictReader(open(f))
              if int(x["paso"]) >= 1 and x["fase"] == "recorrido")
    d.setdefault((fij, v), []).append(rec)
for fij in ["libre", "nucleos"]:
    b = statistics.median(d[(fij, "dyn64")])
    for v in ["dyn64", "sta64", "stabloque"]:
        x = d[(fij, v)]
        m = statistics.median(x)
        print(f"{fij:8s} {v:10s} {m:6.3f} ({min(x):.3f}-{max(x):.3f})  x{m / b:.3f}")
PY
