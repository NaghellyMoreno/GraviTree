GraviTree · Fase 6, ¿OpenMP es lento en mac-karen por el compilador?
=====================================================================

Fecha: 2026-12-09, de las 10:56 a las 10:58 (hora local -05:00).
Equipo: mac-karen (resultados/equipos.csv), Apple A18 Pro, 6 núcleos.
Commit: 13b15cf (main local; c/ igual a 4fe6648).
Compiladores: Apple clang 21.0.0 (clang-2100.4.1.1) y gcc-16 (Homebrew GCC 16.2.0), los
dos con -std=gnu11 -O2 -Wall -Wextra -DNDEBUG.

Pregunta
--------
En el escalado de mac-karen, OpenMP con p = 1 tarda más que la secuencial de C (10,13 s
frente a 7,00 s en uniforme; 23,59 s frente a 14,01 s en cúmulos), y pthreads con p = 1
no (7,66 y 15,17 s). OpenMP es la única que se compila con gcc-16 (OMPCC); la secuencial y
pthreads, con clang. En pc1-karen y pc2-camila, donde las tres usan gcc, OpenMP con p = 1
tarda lo mismo que la secuencial. Hipótesis: es el compilador, no OpenMP.

Comandos
--------
  make secuencial                                       # clang, build/cc/
  make secuencial CC=gcc-16 BUILD=<carpeta temporal>    # el mismo código con gcc-16
  make openmp                                           # gcc-16 -fopenmp, build/omp/
  <binario> --input data/<dist>_200000.txt --steps 10 [-p 1] --timing <csv> --equipo mac-karen

Protocolo de la sección 4 del informe (θ = 0,5, 10 pasos, sin --energy, semilla 42),
3 repeticiones, alternando los tres binarios. Apple clang no acepta -fopenmp, así que no
se puede hacer la prueba al revés (OpenMP con clang).

Archivos
--------
<binario>_<dist>_200000_r<k>.csv, con binario = secuencial_clang, secuencial_gcc16 u
openmp_gcc16_p1: el --timing del contrato. No están en escalado/, así que graficas.py y
la web no los leen.

Resultado (total de los pasos 1 a 10, mediana de 3, y el recorrido)
-------------------------------------------------------------------
  distribución  secuencial clang   secuencial gcc-16   openmp gcc-16 p = 1
  uniforme      7,10 s (6,92)      9,63 s (9,44)       9,57 s (9,37)
  cumulos       14,23 s (13,98)    23,30 s (23,05)     22,80 s (22,59)

- La secuencial compilada con gcc-16 tarda lo mismo que OpenMP con p = 1: la hipótesis se
  confirma. OpenMP no agrega costo con un hilo.
- Toda la diferencia está en el recorrido (acc_rango): clang genera un recorrido 1,36
  (uniforme) y 1,65 (cúmulos) veces más rápido en este procesador. Orden, construcción e
  integración salen iguales.
- Consecuencia para el informe: en mac-karen el speedup de OpenMP frente a la secuencial
  de C mezcla el paralelismo con el compilador. El speedup frente a su propio p = 1 sí es
  comparable con el de pthreads.
