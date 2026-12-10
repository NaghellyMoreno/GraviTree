#!/bin/bash
# make bench EQUIPO=pc2-camila BENCH_REPS=5, pero escribiendo en resultados/escalado_5reps
# para no tocar lo publicado (resultados/escalado/). Desde la raíz del repo, con el entorno
# activo y después de make secuencial openmp pthreads py.
set -e
C=resultados/escalado_5reps
E=pc2-camila
P="1 2 4 6 8 12 16"
date -Iseconds
python tools/medir_escalado.py base_c build/cc/gravitree_secuencial --equipo $E --reps 5 --carpeta $C
python tools/medir_escalado.py openmp build/omp/gravitree_openmp --equipo $E --reps 5 -p "$P" --carpeta $C
python tools/medir_escalado.py pthreads build/pthreads/gravitree_pthreads --equipo $E --reps 5 -p "$P" --carpeta $C
python tools/medir_escalado.py base_python build/py/gravitree_secuencial --equipo $E --reps 5 --carpeta $C
python tools/medir_escalado.py multiprocessing build/py/gravitree_multiprocessing --equipo $E --reps 5 -p "$P" --carpeta $C
python tools/medir_escalado.py mpi build/py/gravitree_mpi --equipo $E --reps 5 -p "$P" --carpeta $C
date -Iseconds
