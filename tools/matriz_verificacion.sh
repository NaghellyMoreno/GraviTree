#!/bin/bash
# Matriz de verificación de una versión de GraviTree (fase 5): distribución × θ × p
# (× variante), con los criterios de docs/PLAN_DESARROLLO.md, sección 8.
#
# Uso, desde cualquier carpeta (las rutas son relativas a la raíz del repositorio) y con
# el entorno conda activo:
#
#   tools/matriz_verificacion.sh VERSION BINARIO [-p "1 2 4 6 12"] [-v "OPCIONES"]... [-r REF]
#                                [-f] [-c esencial]
#
#   VERSION  nombre del resumen: resultados/verificacion_VERSION.csv
#   BINARIO  ejecutable de la versión, p. ej. build/omp/gravitree_openmp
#   -p       valores de p (por defecto "1 2 4 6 12"; la secuencial usa -p 1)
#   -v       una variante: opciones propias que se pasan a cada corrida, p. ej.
#            -v "--schedule static" -v "--schedule dynamic". Se puede repetir; sin -v
#            hay una sola variante, sin opciones.
#   -r       binario de referencia (por defecto build/cc/gravitree_secuencial). Si
#            BINARIO es la referencia, no se compara con ella.
#   -f       tolerancia de float, para CUDA (precisión mixta): verifica.py --float y la
#            comparación con la referencia por p99 < 1e-5 (ver Criterios).
#   -c       criterio de la comparación con la referencia: esencial, para v2 MPI (cada
#            proceso usa su árbol local y el esencial, no el global). Sin -c, la
#            comparación de las versiones con árbol global.
#
# Entradas, con N = 2000 y semilla 42: uniforme es el golden (tests/golden/ic_2000.txt);
# cumulos y concentrado los genera tools/genera.py en una carpeta temporal.
#
# Criterios (resultado pasa o falla; los informativos se guardan aparte con resultado
# "informativo"):
#   1. Aceleraciones del paso 0 (verifica.py): θ = 0, error máximo < 1e-10; θ > 0,
#      mediana con el límite de su θ.
#   2. Paso de tiempo: dt ≤ ¼·√(ε³/(G·M)), con G = 1 y M la masa total del archivo.
#   3. Energía, max |E_t − E_0|/|E_0| < 1e-3:
#      a. uniforme (golden) con 0 < θ ≤ 0,7 y los valores por defecto (dt = 0,001,
#         100 pasos);
#      b. θ = 0 en cada distribución, con dt según la regla y el mismo tiempo total
#         (0,1): pasos = ⌈0,1/dt_máx⌉ y dt = 0,1/pasos (400 pasos de 2,5e-4);
#      c. θ > 0 en cúmulos y concentrado: la energía es informativa.
#   Comparación con la referencia (si la versión no es la referencia), sobre las
#   aceleraciones del paso 0 y la energía de cada paso:
#      - θ = 0, o p = 1: bit a bit;
#      - θ > 0 y p > 1: p99 de |a_i − ref_i| / |ref_i| por partícula < 1e-10. El
#        máximo, cuántas partículas pasan de 1e-10 y la diferencia de energía,
#        max |E_t − E_ref,t| / |E_ref,0|, son informativos: una diferencia de 1e-13 en
#        un centro de masa puede cambiar la decisión de una celda justo en el borde de
#        lado² < θ²·r², y esa partícula difiere en el orden del error de Barnes-Hut.
#      - con -f (CUDA), en todos los casos: p99 < 1e-5, la tolerancia de float. El
#        núcleo de fuerzas en precisión mixta no puede dar lo mismo bit a bit; las
#        interacciones iguales a las de C las comprueban las pruebas de v5.
#   Con -c esencial (v2), la comparación con la referencia cambia cuando p > 1:
#      - θ = 0: el criterio es el error máximo contra la suma directa (la fila de
#        verifica.py, criterio 1); no se exige igualdad con la referencia;
#      - θ > 0: la mediana y el p99 del error contra la suma directa ≤ 1,1× los de la
#        referencia (como E2 y E7 del dominio);
#      - en los dos, la diferencia de energía con la referencia es informativa.
#     Con p = 1, bit a bit, como sin -c.
#
# Columnas del CSV: version,distribucion,theta,p,variante,dt,pasos,criterio,valor,
# limite,resultado. Código de salida: 0 si ninguna fila falla, 1 si alguna falla.

set -u
cd "$(dirname "$0")/.." || exit 2

if [ $# -lt 2 ]; then
  sed -n '5,23s/^# \{0,1\}//p' "$0" >&2
  exit 2
fi
VERSION=$1
BIN=$2
shift 2
HILOS="1 2 4 6 12"
VARIANTES=()
REF=build/cc/gravitree_secuencial
CRITERIO=global
FLOAT=0
while getopts "p:v:r:c:f" opcion; do
  case $opcion in
    p) HILOS=$OPTARG ;;
    v) VARIANTES+=("$OPTARG") ;;
    r) REF=$OPTARG ;;
    c) CRITERIO=$OPTARG ;;
    f) FLOAT=1 ;;
    *) exit 2 ;;
  esac
done
case $CRITERIO in
  global | esencial) ;;
  *) echo "matriz: -c debe ser esencial: \"$CRITERIO\"" >&2; exit 2 ;;
esac
if [ $CRITERIO = esencial ] && [ $FLOAT = 1 ]; then
  echo "matriz: -f y -c esencial no van juntas (v2 no usa float)" >&2
  exit 2
fi
[ ${#VARIANTES[@]} -eq 0 ] && VARIANTES=("")
for b in "$BIN" "$REF"; do
  [ -x "$b" ] || { echo "matriz: no existe el ejecutable $b (¿make?)" >&2; exit 2; }
done
COMPARAR=1
[ "$(realpath "$BIN")" = "$(realpath "$REF")" ] && COMPARAR=0

EPS=0.01
THETAS="0 0.3 0.5 0.7"
PASOS_DEF=100
DT_DEF=0.001
T_TOTAL=0.1
DIF_P99=1e-10
FACTOR_ESENCIAL=1.1
OPCION_FLOAT=""
if [ $FLOAT = 1 ]; then
  DIF_P99=1e-5
  OPCION_FLOAT=--float
fi
UMBRAL_ENERGIA=1e-03

TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
mkdir -p resultados
CSV=resultados/verificacion_${VERSION}.csv
echo "version,distribucion,theta,p,variante,dt,pasos,criterio,valor,limite,resultado" >"$CSV"

for d in cumulos concentrado; do
  python tools/genera.py --dist $d -n 2000 --seed 42 --output "$TMP/$d.txt" || exit 2
done

# Archivo de entrada de una distribución. Función y no arreglo asociativo (declare -A):
# el /bin/bash de macOS es 3.2 y no los tiene.
entrada() {
  if [ "$1" = uniforme ]; then echo tests/golden/ic_2000.txt; else echo "$TMP/$1.txt"; fi
}

# dt y pasos de la regla 3b para un archivo: dt_máx = ¼·√(ε³/(G·M)).
regla_dt() {
  python - "$1" "$EPS" "$T_TOTAL" <<'EOF'
import math, sys
import numpy as np
m = np.loadtxt(sys.argv[1], comments="#", usecols=6).sum()
eps, total = float(sys.argv[2]), float(sys.argv[3])
dt_max = 0.25 * math.sqrt(eps**3 / m)
pasos = math.ceil(total / dt_max - 1e-9)  # 1e-9: que M = 1 + 4e-16 no agregue un paso
print(repr(total / pasos), pasos)
EOF
}

# Agrega una fila al CSV y muestra las que fallan.
fila() {
  echo "$VERSION,$d,$th,$p,$var,$dt,$pasos,$1,$2,$3,$4" >>"$CSV"
  [ "$4" = falla ] && echo "FALLA $VERSION $d θ=$th p=$p ${var:+$var }$1: $2 (límite $3)"
}

# 1 (verdadero) si $1 cumple el límite: $1 < $2, o $1 ≤ $2 si $3 es "<=".
cumple() { awk -v x="$1" -v l="$2" -v o="${3:-<}" 'BEGIN { exit !(o == "<" ? x < l : x <= l) }'; }

# Comparación con la referencia. Imprime "p99 máximo n_mayor dif_energia": diferencia
# relativa por partícula de las aceleraciones (p99 y máximo), cuántas pasan de $DIF_P99
# y max |E_t − E_ref,t| / |E_ref,0|. Cada valor es exactamente 0 si es bit a bit igual.
comparar() {
  python - "$1" "$2" "$3" "$4" "$DIF_P99" <<'EOF'
import sys
import numpy as np
sys.path.insert(0, "tools")
from verifica import errores_relativos
acc, ref, en, en_ref, umbral = sys.argv[1:]
a, b = np.fromfile(acc).reshape(-1, 3), np.fromfile(ref).reshape(-1, 3)
dif = errores_relativos(a, b)  # |a_i − ref_i| / |ref_i|, 0 si son iguales
ea = np.loadtxt(en, delimiter=",", skiprows=1, ndmin=2)[:, 3]
eb = np.loadtxt(en_ref, delimiter=",", skiprows=1, ndmin=2)[:, 3]
dif_e = np.max(np.abs(ea - eb)) / abs(eb[0]) if ea.shape == eb.shape else float("inf")
print(f"{np.percentile(dif, 99):.3e} {np.max(dif):.3e} {np.sum(dif > float(umbral))} "
      f"{0.0 if np.array_equal(ea, eb) else dif_e:.3e}")
EOF
}

# Comparación de -c esencial. Imprime "mediana p99 mediana_ref p99_ref dif_energia": el
# error relativo contra la suma directa (verifica.py) de la versión y de la referencia, y
# max |E_t − E_ref,t| / |E_ref,0| (0 si las energías son iguales bit a bit).
comparar_esencial() {
  python - "$1" "$2" "$3" "$4" "$5" "$EPS" <<'EOF'
import sys
import numpy as np
sys.path.insert(0, "tools")
from verifica import acc_referencia, errores_relativos, leer_acc, leer_entrada
acc, ref, en, en_ref, ic, eps = sys.argv[1:]
pos, m = leer_entrada(ic)
directa = acc_referencia(pos, m, float(eps))
e = errores_relativos(leer_acc(acc, len(m)), directa)
e_ref = errores_relativos(leer_acc(ref, len(m)), directa)
ea = np.loadtxt(en, delimiter=",", skiprows=1, ndmin=2)[:, 3]
eb = np.loadtxt(en_ref, delimiter=",", skiprows=1, ndmin=2)[:, 3]
dif_e = np.max(np.abs(ea - eb)) / abs(eb[0]) if ea.shape == eb.shape else float("inf")
print(f"{np.median(e):.3e} {np.percentile(e, 99):.3e} {np.median(e_ref):.3e} "
      f"{np.percentile(e_ref, 99):.3e} {0.0 if np.array_equal(ea, eb) else dif_e:.3e}")
EOF
}

# Límite de -c esencial: FACTOR_ESENCIAL × el valor de la referencia, con 3 cifras.
por_factor() { awk -v x="$1" -v f="$FACTOR_ESENCIAL" 'BEGIN { printf "%.3e", f * x }'; }

for d in uniforme cumulos concentrado; do
  ic=$(entrada "$d")
  read -r dt_regla pasos_regla < <(regla_dt "$ic")
  for th in $THETAS; do
    if [ "$th" = 0 ]; then
      dt=$dt_regla pasos=$pasos_regla tipo_energia=criterio
    else
      dt=$DT_DEF pasos=$PASOS_DEF tipo_energia=informativo
      [ "$d" = uniforme ] && cumple "$th" 0.7 "<=" && tipo_energia=criterio
    fi
    comunes=(--input "$ic" --steps "$pasos" --dt "$dt" --eps "$EPS" --theta "$th")
    if [ $COMPARAR = 1 ]; then
      "$REF" "${comunes[@]}" -p 1 --dump-acc "$TMP/ref.bin" --energy "$TMP/ref.csv" \
        >/dev/null 2>"$TMP/err.txt" || { echo "matriz: falla la referencia $d θ=$th" >&2; exit 2; }
    fi
    for p in $HILOS; do
      for var in "${VARIANTES[@]}"; do
        # shellcheck disable=SC2086  # la variante son varias palabras a propósito
        if ! "$BIN" "${comunes[@]}" -p "$p" $var --dump-acc "$TMP/acc.bin" \
          --energy "$TMP/e.csv" >/dev/null 2>"$TMP/err.txt"; then
          fila ejecucion "$(head -c 80 "$TMP/err.txt" | tr ',\n' ';' )" "" falla
          continue
        fi
        # 1. Aceleraciones, con verifica.py (sin --energy: la energía va aparte).
        # shellcheck disable=SC2086  # sin -f, OPCION_FLOAT vacía no pasa ningún argumento
        salida=$(python tools/verifica.py --input "$ic" --acc "$TMP/acc.bin" --eps "$EPS" \
          --theta "$th" $OPCION_FLOAT)
        if [ "$th" = 0 ]; then nombre=máximo criterio=aceleraciones_maximo
        else nombre=mediana criterio=aceleraciones_mediana; fi
        read -r valor limite resultado < <(echo "$salida" | awk -v n="$nombre" '
          $0 ~ "error relativo: " n {
            if ($5 == "—") print $4, "", "informativo";
            else print $4, $6, ($7 == "PASA" ? "pasa" : "falla") }')
        fila "$criterio" "$valor" "$limite" "$resultado"
        # 3a y 3b, criterio; 3c, informativa.
        deriva=$(python -c "import sys; sys.path.insert(0, 'tools'); import verifica as v; \
print(f'{v.deriva_energia(v.leer_total(\"$TMP/e.csv\")):.3e}')")
        if [ $tipo_energia = criterio ]; then
          if cumple "$deriva" $UMBRAL_ENERGIA; then r=pasa; else r=falla; fi
          fila energia "$deriva" $UMBRAL_ENERGIA $r
        else
          fila energia "$deriva" "" informativo
        fi
        # Comparación con la referencia.
        if [ $COMPARAR = 1 ] && [ $CRITERIO = esencial ] && [ "$p" != 1 ]; then
          read -r med p99 med_ref p99_ref dif_e < <(comparar_esencial "$TMP/acc.bin" \
            "$TMP/ref.bin" "$TMP/e.csv" "$TMP/ref.csv" "$ic")
          if [ "$th" != 0 ]; then
            lim=$(por_factor "$med_ref")
            if cumple "$med" "$lim" "<="; then r=pasa; else r=falla; fi
            fila esencial_mediana "$med" "$lim" $r
            lim=$(por_factor "$p99_ref")
            if cumple "$p99" "$lim" "<="; then r=pasa; else r=falla; fi
            fila esencial_p99 "$p99" "$lim" $r
          fi
          fila igual_referencia_energia "$dif_e" "" informativo
        elif [ $COMPARAR = 1 ]; then
          read -r p99 maximo n_mayor dif_e < <(comparar "$TMP/acc.bin" "$TMP/ref.bin" \
            "$TMP/e.csv" "$TMP/ref.csv")
          if [ $FLOAT = 0 ] && { [ "$th" = 0 ] || [ "$p" = 1 ]; }; then
            # Bit a bit: el máximo y la diferencia de energía tienen que ser 0.
            if cumple "$maximo" 0 "<="; then r=pasa; else r=falla; fi
            fila igual_referencia_acc "$maximo" 0 $r
            if cumple "$dif_e" 0 "<="; then r=pasa; else r=falla; fi
            fila igual_referencia_energia "$dif_e" 0 $r
          else
            if cumple "$p99" $DIF_P99; then r=pasa; else r=falla; fi
            fila igual_referencia_acc_p99 "$p99" $DIF_P99 $r
            fila igual_referencia_acc_maximo "$maximo" "" informativo
            fila igual_referencia_acc_n_mayor "$n_mayor" "" informativo
            fila igual_referencia_energia "$dif_e" "" informativo
          fi
        fi
      done
    done
  done
done

pasa=$(grep -c ',pasa$' "$CSV")
falla=$(grep -c ',falla$' "$CSV")
info=$(grep -c ',informativo$' "$CSV")
echo "$CSV: $pasa pasan, $falla fallan, $info informativas"
[ "$falla" -eq 0 ]
