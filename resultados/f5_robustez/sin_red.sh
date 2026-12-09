#!/bin/bash
# Prueba sin conexión sobre un clon limpio del repo (sin build/), en un espacio de red
# aislado que solo tiene la interfaz local. Uso, con el clon en $C:
#   unshare -rn bash -c "ip link set lo up && exec unshare --user --map-user=$(id -u) \
#     --map-group=$(id -g) bash resultados/f5_robustez/sin_red.sh $C" > sin_red.log 2>&1
# El segundo unshare devuelve el usuario normal: con solo -rn se es root dentro, y
# Open MPI se niega a correr como root.
set -u
echo "uid=$(id -u)"
echo "== red dentro del espacio aislado"
ip -brief addr
getent hosts github.com || echo "github.com: sin DNS"
C=$1
cd "$C" || exit 1
source ~/miniconda3/etc/profile.d/conda.sh && conda activate gravitree
echo "== make test (desde cero)"
make test >make_test.log 2>&1
echo "make test rc=$?"
tail -4 make_test.log
echo "== compilar"
make secuencial openmp pthreads py >/dev/null 2>&1
echo "rc=$?"
G=tests/golden/ic_2000.txt
echo "== secuencial + verifica"
build/cc/gravitree_secuencial --input $G --theta 0.5 --dump-acc sec.bin
echo "rc=$?"
python tools/verifica.py --input $G --acc sec.bin --eps 0.01 --theta 0.5
echo "verifica rc=$?"
echo "== openmp"
build/omp/gravitree_openmp --input $G -p 4 --timing t.csv
echo "rc=$?"
head -2 t.csv
echo "== pthreads"
build/pthreads/gravitree_pthreads --input $G -p 4
echo "rc=$?"
echo "== multiprocessing"
build/py/gravitree_multiprocessing --input $G -p 4
echo "rc=$?"
echo "== mpi"
build/py/gravitree_mpi --input $G -p 4
echo "rc=$?"
echo "== make web"
make web
echo "rc=$?"
