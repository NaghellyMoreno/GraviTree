#!/usr/bin/env bash
# Pruebas largas del análisis de la fase 6, una tras otra (nunca en paralelo, para que no
# compitan por los núcleos). Escribe en resultados/analisis_fase6/<equipo>/. Desde la raíz,
# con el entorno activo:
#   caffeinate -dims bash resultados/analisis_fase6/correr_resto.sh mac-karen   # macOS
#   bash resultados/analisis_fase6/correr_resto.sh pc2-camila                    # Linux
set -euo pipefail
EQUIPO=${1:?uso: correr_resto.sh EQUIPO (una etiqueta de resultados/equipos.csv)}
A=resultados/analisis_fase6
S=$A/$EQUIPO
OMP=build/omp/gravitree_openmp
mkdir -p "$S"
make -s secuencial openmp pthreads py

# 1. Barrido de --chunk (static y dynamic) y 5. θ
python $A/experimentos.py chunk --equipo "$EQUIPO" --reps 5 | tee "$S/chunk.log"
python $A/experimentos.py theta --equipo "$EQUIPO" --reps 3 | tee "$S/theta.log"

# 4a. Escalado fuerte con otros N (openmp, uniforme). Cada carpeta necesita equipos.csv.
mkdir -p "$S/n_variable" && cp resultados/equipos.csv "$S/n_variable/"
for n in 20000 50000 1000000; do
  python tools/medir_escalado.py openmp $OMP --equipo "$EQUIPO" -n $n -d uniforme \
    --carpeta "$S/n_variable"
done | tee "$S/n_variable/bench.log"

# 4b. Escalado débil: N = 33 334·p, hasta los 6 núcleos.
mkdir -p "$S/debil" && cp resultados/equipos.csv "$S/debil/"
for p in 1 2 4 6; do
  python tools/medir_escalado.py openmp $OMP --equipo "$EQUIPO" -n $((33334 * p)) -p $p \
    -d uniforme --carpeta "$S/debil"
done | tee "$S/debil/bench.log"

# 5b. Escalado completo en concentrado (la distribución más desbalanceada).
mkdir -p "$S/concentrado" && cp resultados/equipos.csv "$S/concentrado/"
for v in base_c openmp pthreads base_python multiprocessing mpi; do
  case $v in
    base_c) b=build/cc/gravitree_secuencial ;;
    openmp) b=$OMP ;;
    pthreads) b=build/pthreads/gravitree_pthreads ;;
    base_python) b=build/py/gravitree_secuencial ;;
    multiprocessing) b=build/py/gravitree_multiprocessing ;;
    mpi) b=build/py/gravitree_mpi ;;
  esac
  p_opc=()
  [[ $v == base_* ]] || p_opc=(-p "1 2 4 6 8 12 16")
  python tools/medir_escalado.py $v $b --equipo "$EQUIPO" -d concentrado \
    ${p_opc[@]+"${p_opc[@]}"} --carpeta "$S/concentrado"
done | tee "$S/concentrado/bench.log"
echo "terminado: $(date '+%Y-%m-%d %H:%M')"
