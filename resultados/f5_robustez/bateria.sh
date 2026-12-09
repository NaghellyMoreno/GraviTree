#!/bin/bash
# Balance de carga: corre cada versión con muestrear_cpu.py encendido.
# Uso (desde la raíz del repo, con make secuencial openmp pthreads py hecho):
#   bash resultados/f5_robustez/bateria.sh resultados/f5_robustez/datos
set -u
O=$1
AQUI=$(dirname "$0")
correr() { # nombre, comando...
  local n=$1
  shift
  python "$AQUI/muestrear_cpu.py" "$O/$n.cpu.csv" &
  local m=$!
  sleep 1
  local t0=$(date +%s.%N)
  "$@" >"$O/$n.log" 2>&1
  local rc=$?
  local t1=$(date +%s.%N)
  sleep 1
  kill $m
  wait $m 2>/dev/null
  echo "$n rc=$rc $(echo "$t1 - $t0" | bc) s" | tee -a "$O/duraciones.txt"
}
for dist in cumulos concentrado; do
  D=data/${dist}_200000.txt
  correr v3_dynamic_p6_$dist build/omp/gravitree_openmp --input $D --steps 60 -p 6 --schedule dynamic --timing $O/v3_dynamic_p6_$dist.t.csv
  correr v3_static_p6_$dist build/omp/gravitree_openmp --input $D --steps 60 -p 6 --schedule static --timing $O/v3_static_p6_$dist.t.csv
  correr v4_p6_$dist build/pthreads/gravitree_pthreads --input $D --steps 60 -p 6 --timing $O/v4_p6_$dist.t.csv
  correr v1_p6_$dist build/py/gravitree_multiprocessing --input $D --steps 30 -p 6 --timing $O/v1_p6_$dist.t.csv
  # build/py/gravitree_mpi ya hace mpirun -n p por dentro: no se le antepone mpirun.
  correr v2_p6_$dist build/py/gravitree_mpi --input $D --steps 30 -p 6 --timing $O/v2_p6_$dist.t.csv
  correr v3_dynamic_p12_$dist build/omp/gravitree_openmp --input $D --steps 60 -p 12 --schedule dynamic --timing $O/v3_dynamic_p12_$dist.t.csv
  correr v3_static_p12_$dist build/omp/gravitree_openmp --input $D --steps 60 -p 12 --schedule static --timing $O/v3_static_p12_$dist.t.csv
done
