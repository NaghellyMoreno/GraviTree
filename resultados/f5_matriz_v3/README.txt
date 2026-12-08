GraviTree · Fase 5, verificación de v3 (OpenMP)
================================================

Fecha: 2026-12-08 (corridas entre las 07:29 y las 07:38, hora local -05:00).
Equipo: WSL2 (Linux 6.6.87.2), Ryzen 5 5600X (6 núcleos / 12 hilos).

Commit
------
No corrió sobre main. Corrió sobre la rama fix/v3-medir-reserva, commit 9af0e6e
(«docs: tamaño estimado de v3 y v4»), que sale de main eec25fe («feat(v3):
construir_arbol en paralelo por niveles y --medir-reserva»).
La única diferencia de código C con main es la validación de --medir-reserva
(c/src/versiones/v3_openmp.c y su prueba); no se usa en estas corridas.
Los binarios los compiló `make test` a las 07:18-07:19, con el código C que
quedó en e2d0a95 y 9af0e6e (el segundo commit solo toca docs/).

Compilación (comandos que da `make -n -B openmp secuencial`)
-------------------------------------------------------------
gcc 15.2.0 (Ubuntu 15.2.0-16ubuntu1), como CC y como OMPCC.

build/omp/gravitree_openmp (v3):
  gcc -Ic/include -std=gnu11 -O2 -Wall -Wextra -fopenmp -DNDEBUG \
      c/src/dominio/*.c c/src/aplicacion/*.c c/src/adaptadores/*.c \
      c/src/versiones/v3_openmp.c c/src/versiones/main_openmp.c \
      -o build/omp/gravitree_openmp -lm

build/cc/gravitree_secuencial (comparación):
  gcc -Ic/include -std=gnu11 -O2 -Wall -Wextra -DNDEBUG \
      c/src/dominio/*.c c/src/aplicacion/*.c c/src/adaptadores/*.c \
      c/src/versiones/secuencial.c c/src/versiones/main_secuencial.c \
      -o build/cc/gravitree_secuencial -lm

Python 3.12.16 y NumPy 2.5.5 (entorno conda «gravitree») para genera.py y
verifica.py.

Entradas
--------
uniforme.txt     copia de tests/golden/ic_2000.txt (N = 2000, seed 42)
cumulos.txt      python tools/genera.py --dist cumulos -n 2000 --output cumulos.txt
concentrado.txt  python tools/genera.py --dist concentrado -n 2000 --output concentrado.txt
g_*.txt          las tres distribuciones con -n 100000 (medición de balance de carga)
(semilla por defecto de genera.py: 42)

Cómo se ejecuta matriz.sh
-------------------------
Desde la raíz del repositorio (usa ./build/omp/gravitree_openmp y
tools/verifica.py con rutas relativas), con el entorno activo y las tres
entradas de N = 2000 en la carpeta que se pasa como argumento:

  cd ~/concurrente/GraviTree
  source ~/miniconda3/etc/profile.d/conda.sh && conda activate gravitree
  make openmp
  rm -f ~/gravitree_f5/registro.txt     # matriz.sh agrega al final con >>
  ~/gravitree_f5/matriz.sh ~/gravitree_f5

Recorre 3 distribuciones × θ (0; 0,3; 0,5; 0,7) × p (1, 2, 4, 6, 12) ×
--schedule (static, dynamic) = 120 corridas de 100 pasos (dt = 0,001,
ε = 0,01). Cada corrida pasa por verifica.py y deja una línea en registro.txt.
En la terminal imprime solo las fallas y el total. Tardó 5 min 40 s.

Archivos que quedaron de la última corrida de cada experimento (se
sobrescriben): acc.bin, e.csv y err.txt (matriz: concentrado, θ = 0,7, p = 12,
dynamic); sec.bin, sec.csv, omp.bin y omp.csv (comparación con la secuencial:
concentrado, θ = 0,5); x.bin y x.csv (última corrida de dt); t.csv (última
corrida de balance de carga).

Resultados: matriz (N = 2000, 100 pasos)
----------------------------------------
Para cada distribución y θ, las 10 combinaciones de p y schedule dan los mismos
números. Criterios: θ = 0, error máximo < 1e-10; θ > 0, mediana < 1e-2;
energía, max |E_t − E_0|/|E_0| < 1e-3.

  distribución  θ = 0               θ = 0,3             θ = 0,5             θ = 0,7
  uniforme      pasa                pasa                pasa                falla mediana 1,005e-2
  cúmulos       pasa                pasa                falla energía 1,7e-3  falla energía 4,2e-3
  concentrado   falla energía 5,0e-3  falla energía 3,5e-3  falla energía 3,6e-3  falla energía 6,9e-3

50 de 120 corridas pasan y 70 fallan (7 casos × 10 corridas). La versión secuencial da lo mismo: con θ = 0,
aceleraciones y energía idénticas bit a bit; con θ > 0, diferencia relativa en
las aceleraciones de ~1e-9 (orden de las sumas del centro de masa).

Resultados: deriva de energía con θ = 0 y dt decreciente
--------------------------------------------------------
Tiempo total 0,1 (pasos = 0,1/dt), p = 12. Deriva máxima |E_t − E_0|/|E_0|:

  distribución  dt = 0,001  0,0005   0,00025  0,000125
  cúmulos       8,4e-4      2,1e-4   5,4e-5   1,3e-5
  concentrado   5,0e-3      1,4e-3   3,4e-4   8,6e-5

Baja ~4 veces cada vez que dt se reduce a la mitad: leapfrog de orden 2. El
integrador está bien; dt = 0,001 es grande para las distribuciones densas.

Pruebas de mutación de tools/matriz_verificacion.sh (2026-12-08)
================================================================
Objetivo: comprobar que la matriz falla cuando debe. Cada mutación se hizo en un
clon temporal de la rama fix/criterios-verificacion (ec29da4, rebasada sobre
main a1ed83c), compilando ahí `make secuencial pthreads`; nada de esto se subió.
Comando en cada clon (las 3 distribuciones, θ ∈ {0; 0,3; 0,5; 0,7}, p ∈ {1, 4}):

  tools/matriz_verificacion.sh mut_X BINARIO -p "1 4"

a. v4 se salta el último trozo de la cola (c/src/versiones/cola.c, cola_tomar
   devuelve 0 si hasta == n). Con N = 2000 y chunk 64 son las 16 últimas
   partículas en orden Morton, que quedan con aceleración 0.
   Código de salida 1: 39 pasan, 36 fallan, 39 informativas.
   Fallan: aceleraciones_maximo con θ = 0 (p = 1 y 4, error 1,0 frente a la suma
   directa) en las 3 distribuciones; igual_referencia_acc (1,0) e
   igual_referencia_energia (de 3,9e-11 a 5,1e-5) en todas las corridas con
   θ = 0 o p = 1.
   NO falla con θ > 0 y p = 4: la mediana frente a la suma directa no cambia y
   el p99 de la comparación con la secuencial sigue en ~3e-13, porque 16
   partículas son el 0,8 % (< 1 %). Solo lo muestran las filas informativas:
   igual_referencia_acc_maximo = 1,0 e igual_referencia_acc_n_mayor = 16.

b. v4 sin la barrera tras el scan del radix (c/src/versiones/v4_pthreads.c,
   pth_tarea_radix). Con p > 1 los hilos dispersan con histogramas sin terminar
   y el programa termina con violación de segmento (código 139).
   Código de salida 1: 42 pasan, 12 fallan, 6 informativas.
   Fallan: la fila `ejecucion` de las 12 corridas con p = 4 (3 distribuciones ×
   4 θ). Con p = 1 todo pasa, como se espera (con un hilo la barrera no hace
   falta). La fila `ejecucion` queda con el valor vacío: la violación de
   segmento no escribe nada en stderr.

c. Binario falso: un script que corre la v4 de verdad y luego escribe NaN en la
   componente x de las partículas 0 a 9 del --dump-acc.
   Código de salida 1: 27 pasan, 48 fallan, 39 informativas.
   Fallan las 24 corridas: aceleraciones_maximo (θ = 0) y aceleraciones_mediana
   (θ > 0) de verifica.py, con valor nan; igual_referencia_acc (θ = 0 o p = 1)
   e igual_referencia_acc_p99 (θ > 0 y p = 4), con valor nan. Ninguna fila con
   nan da «pasa». verifica.py la marca FALLA en Python (nan < límite es falso).
   En el script, cumple() recibe el texto "nan" y gawk, que no lo reconoce como
   número, lo compara como texto ("nan" < "1e-10" es falso): da falla, pero
   no porque el script trate NaN a propósito. "-inf" sí pasaría, pero ningún
   valor que llega a cumple() puede ser negativo.
