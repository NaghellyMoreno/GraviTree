#!/bin/bash
# La barrera de v3 (OpenMP) frente a la de v4 (pthreads) en pc2-camila: v3 con la espera
# por defecto de libgomp, v3 con OMP_WAIT_POLICY=passive (los hilos duermen en las
# barreras, como en v4) y v4.
# Uso (desde la raíz del repo): bash resultados/medicion_wait_policy/medir.sh SALIDA
# Cada corrida: N = 200 000, θ = 0,5, 10 pasos, sin --energy, con --timing.
# Las repeticiones se intercalan: todas las combinaciones y después la siguiente.
set -u
O=$1
mkdir -p "$O/t"
OMP=build/omp/gravitree_openmp
PTH=build/pthreads/gravitree_pthreads
N=200000
REPS=5
for rep in $(seq 0 $((REPS - 1))); do
  for dist in cumulos uniforme; do
    for p in 6 12; do
      for v in omp omp_passive pth; do
        t="$O/t/${dist}_p${p}_${v}_r${rep}.csv"
        case $v in
        omp) $OMP --input data/${dist}_$N.txt --steps 10 -p $p --timing "$t" >/dev/null ;;
        omp_passive) OMP_WAIT_POLICY=passive \
          $OMP --input data/${dist}_$N.txt --steps 10 -p $p --timing "$t" >/dev/null ;;
        pth) $PTH --input data/${dist}_$N.txt --steps 10 -p $p --timing "$t" >/dev/null ;;
        esac || echo "FALLO $t"
        echo "$rep $dist p$p $v"
      done
    done
  done
done
echo FIN
