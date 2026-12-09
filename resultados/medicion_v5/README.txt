GraviTree · Fase 6, medición de v5 (CUDA): divergencia de los warps y precisión del núcleo
=========================================================================================

Fecha: 2026-12-08 (corrida entre las 19:16 y las 19:32, hora local -05:00).
Equipo: Google Colab, Tesla T4 (sm_75, 15 GB), driver 580.82.07, CUDA 13.0 (nvcc V13.0.88).
Etiqueta en los CSV: colab-t4. La GPU es compartida y no se controla su reloj (ver
«Lo que no se controla»).

Commit
------
El cuaderno cuda/GraviTree_CUDA.ipynb de la rama feat/v5-divergencia, commit 7cd5144,
con todas sus salidas (es la corrida guardada en ese archivo). El C, las herramientas y
el golden los clona el cuaderno de main, commit c028703. Entorno de ejecución borrado
antes de correr: contadores de celda del 1 al 39, sin errores. En la misma corrida:
pruebas de v5 141 ok («todo bien»), matriz 60 pasan, 0 fallan, 84 informativas
(idéntica a resultados/verificacion_cuda.csv), memcheck y racecheck sin errores.

Comandos (secciones 7 y 7b del cuaderno)
----------------------------------------
Entradas: tools/genera.py --dist {uniforme,cumulos,concentrado} -n 200000 --seed 42.
θ = 0,5, ε = 0,01, bloques de 128 hilos (4 warps), CUDA_MODULE_LOADING=EAGER, sin --energy.

  ./divergencia <archivo>               interacciones por warp, una vez (es determinista)
  ./gravitree_cuda --input <archivo> --steps 10 --timing ... [--no-ordenar]
                                        5 repeticiones; las dos variantes se alternan
  ./precision <archivo>                 recorrido en la GPU (cudaEvent), mediana de 5,
                                        con el núcleo en precisión mixta, float y double

Archivos
--------
warps.csv      distribucion,asignacion,N,theta,media,maximo,cociente
               asignacion = morton (hilo t, partícula t del orden Morton) o archivo
               (hilo t, partícula de la fila t, como --no-ordenar). media y maximo:
               interacciones por hilo, promedio y promedio del máximo de cada warp.
               cociente = Σ_w 32·máx_w / Σ interacciones: el trabajo que ocupa el warp
               (todos sus hilos esperan al más largo) sobre el útil. Sin divergencia, 1.
tiempos.csv    distribucion,N,variante,rep,<fases>,total: segundos por fase sumados
               sobre los pasos 1 a 10 (sin el paso 0), como en medicion_v1.
precision.csv  distribucion,precision,N,theta,segundos,error_p99,error_max: recorrido
               en la GPU (cudaEvent, una llamada, mediana de 5) y error relativo de
               |a| frente al núcleo en double sobre el mismo árbol. Las interacciones
               de las tres precisiones son iguales (el programa termina con 1 si no).

Resultado 1 · Asignación a warps (--no-ordenar)
-----------------------------------------------
Mediana de 5 repeticiones, segundos de recorrido en los pasos 1 a 10:

  distribución  ordenado  --no-ordenar  ×      cociente Morton  archivo  ×
  uniforme      0,586     3,569         6,09   1,120            1,305    1,17
  cumulos       1,076     4,203         3,91   1,062            1,259    1,19
  concentrado   1,187     8,610         7,25   1,055            1,257    1,19

- En orden Morton, los warps pierden entre el 5 y el 12 % del trabajo en divergencia
  (cociente 1,055 a 1,120): hilos vecinos tienen partículas vecinas y abren casi las
  mismas celdas.
- Con la asignación del archivo el cociente sube un 17-19 %. Si la divergencia fuera
  todo, el recorrido tardaría 1,17-1,19 veces más; tarda de 3,9 a 7,3 veces más.
  Lo que falta es el acceso a memoria: los hilos de un warp leen celdas y posiciones
  dispersas, y cada lectura del warp se parte en muchas transacciones. El cociente
  cuenta solo interacciones, no las celdas que se abren sin sumar, así que es una
  cota inferior de la divergencia: explica al menos (1,17 − 1)/(6,09 − 1) ≈ 3 % del
  tiempo extra en uniforme, 7 % en cúmulos y 3 % en concentrado.
- El recorrido es el 91-95 % del total ordenado y el 97-99 % con --no-ordenar.

Resultado 2 · Precisión del núcleo
----------------------------------
                        recorrido (s)  × mixta   error p99   error máximo
  uniforme     mixta    0,0503         1,00      8,3e-08     6,1e-07
               float    0,0318         0,63      2,0e-06     2,5e-05
               double   0,0890         1,77      0           0
  cumulos      mixta    0,1040         1,00      7,6e-08     7,0e-07
               float    0,0697         0,67      2,0e-06     1,9e-05
               double   0,1709         1,64      0           0
  concentrado  mixta    0,1127         1,00      6,3e-08     6,5e-07
               float    0,0747         0,66      1,9e-06     1,3e-05
               double   0,1810         1,61      0           0

- La precisión mixta cuesta 1,5-1,6 veces lo que todo en float (1/0,63 a 1/0,67) y
  ahorra el 38-44 % frente a todo en double.
- Todo en float pasa de 10⁻⁵ en el error máximo en las tres distribuciones
  (1,3-2,5·10⁻⁵; con N = 2000 era 7,7·10⁻⁶, medido con NumPy en PLAN_DESARROLLO.md,
  sección 8: el error de la suma en float crece con N). La mixta queda en 6-7·10⁻⁷, 14 veces
  por debajo. Con N = 200 000, todo en float no cumpliría el criterio de v5.
- Double va 1,6-1,8 veces más lento, no 32 (la razón de FLOPs de la T4): el
  recorrido lo limita el acceso a memoria más que las operaciones.

Lo que no se controla
---------------------
- Con --no-ordenar también suben orden (×1,5-1,9) y construccion (×1,9-2,1),
  que no dependen de la asignación (con el golden, orden ×0,99). Lo más probable es
  que la T4 (70 W, enfriamiento pasivo) baje el reloj tras recorridos largos; no se
  registró el reloj. Así, ×3,9-7,3 es una cota superior del efecto de la asignación y
  el 3-7 % de la divergencia, una cota inferior.
- La variación entre repeticiones es grande con --no-ordenar (concentrado: 7,0 a
  10,4 s) y pequeña ordenado (1,16 a 1,19 s). Una corrida anterior de la misma noche,
  descartada porque enlazó un C viejo (docs/PROMPTS.md), dio ×8,6 / ×4,4 / ×9,6 con
  --no-ordenar y los mismos tiempos ordenados (±5 %), los mismos cocientes y los
  mismos errores.
