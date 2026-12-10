#!/bin/bash
# static frente a dynamic en v3 con p = 6 y 12, en pc2-camila.
# Uso (desde la raíz del repo): bash medir.sh SALIDA
# Cada corrida: N = 200 000, θ = 0,5, 10 pasos, sin --energy, con --timing.
# Las repeticiones se intercalan: todas las combinaciones y después la siguiente.
set -u
O=$1
mkdir -p "$O/t"
BIN=build/omp/gravitree_openmp
N=200000
REPS=5
echo "rep,dist,p,variante,schedule,chunk,segundos_pared" >"$O/corridas.csv"
for rep in $(seq 0 $((REPS - 1))); do
  for dist in cumulos concentrado; do
    for p in 6 12; do
      bloque=$(((N + p - 1) / p)) # static con bloques contiguos: un trozo por hilo
      for v in dyn64 dyn512 dyn2048 sta64 stabloque; do
        case $v in
        dyn64) s=dynamic c=64 ;;
        dyn512) s=dynamic c=512 ;;
        dyn2048) s=dynamic c=2048 ;;
        sta64) s=static c=64 ;;
        stabloque) s=static c=$bloque ;;
        esac
        t="$O/t/${dist}_p${p}_${v}_r${rep}.csv"
        t0=$(date +%s.%N)
        $BIN --input data/${dist}_$N.txt --steps 10 -p $p --schedule $s --chunk $c --timing "$t" \
          >/dev/null 2>"$O/t/${dist}_p${p}_${v}_r${rep}.err" || echo "FALLO $t"
        t1=$(date +%s.%N)
        echo "$rep,$dist,$p,$v,$s,$c,$(echo "$t1 - $t0" | bc)" | tee -a "$O/corridas.csv"
      done
    done
  done
done
echo FIN
