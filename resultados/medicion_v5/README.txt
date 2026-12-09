GraviTree · Fase 6, medición de v5 (CUDA): divergencia de los warps, reloj de la GPU y precisión del núcleo
==========================================================================================================

Fecha: 2026-12-08 (corrida entre las 20:59 y las 21:14, hora local -05:00).
Equipo: Google Colab, Tesla T4 (sm_75, 15 GB), driver 580.82.07, CUDA 13.0 (nvcc V13.0.88).
Etiqueta en los CSV: colab-t4 (resultados/equipos.csv: 1 núcleo y 2 hilos de la CPU de la
máquina virtual, de tools/equipo.py en la misma corrida).

Commit
------
El cuaderno cuda/GraviTree_CUDA.ipynb de la rama feat/v5-graficas, commit b997831, con
todas sus salidas (es la corrida guardada en ese archivo). El C, las herramientas y el
golden los clona el cuaderno de main, commit f2cc4fc. Entorno de ejecución borrado antes
de correr: contadores de celda del 1 al 42, sin errores. En la misma corrida: pruebas de
v5 141 ok («todo bien»), matriz 60 pasan, 0 fallan, 84 informativas (idéntica a
resultados/verificacion_cuda.csv), memcheck y racecheck sin errores.

Esta corrida reemplaza a la del commit 7cd5144 (primera versión de este README). Los
cocientes y los errores salen iguales (son deterministas); los tiempos, parecidos (ver
«Variación entre corridas»). Lo nuevo es el reloj de la GPU.

Comandos (secciones 7, 7b y 7c del cuaderno)
--------------------------------------------
Entradas: tools/genera.py --dist {uniforme,cumulos,concentrado} -n {20000,200000} --seed 42.
θ = 0,5, ε = 0,01, bloques de 128 hilos (4 warps), CUDA_MODULE_LOADING=EAGER, sin --energy.

  ./divergencia <archivo>               interacciones por warp, una vez (es determinista)
  ./gravitree_cuda --input <archivo> --steps 10 --timing ... [--no-ordenar]
                                        5 repeticiones; las dos variantes se alternan
  nvidia-smi --query-gpu=timestamp,clocks.sm,utilization.gpu,temperature.gpu
             --format=csv,noheader,nounits -lms 200
                                        en paralelo con las corridas de tiempo
  ./precision <archivo>                 recorrido en la GPU (cudaEvent), mediana de 5,
                                        con el núcleo en precisión mixta, float y double
  ./gravitree_cuda ... --timing         sección 7c: 3 repeticiones por caso, para las gráficas

Archivos
--------
warps.csv      distribucion,asignacion,N,theta,media,maximo,cociente
               asignacion = morton (hilo t, partícula t del orden Morton) o archivo
               (hilo t, partícula de la fila t, como --no-ordenar). media y maximo:
               interacciones por hilo, promedio y promedio del máximo de cada warp.
               cociente = Σ_w 32·máx_w / Σ interacciones: el trabajo que ocupa el warp
               (todos sus hilos esperan al más largo) sobre el útil. Sin divergencia, 1.
tiempos.csv    distribucion,N,variante,rep,<fases>,total,reloj_sm_mhz,temperatura_c:
               segundos por fase sumados sobre los pasos 1 a 10 (sin el paso 0), como
               en medicion_v1; reloj_sm_mhz es la mediana de las muestras de nvidia-smi
               con la GPU ocupada (uso > 0 %) durante esa corrida, y temperatura_c, la
               máxima. Ninguna corrida quedó sin muestras (525 en total).
precision.csv  distribucion,precision,N,theta,segundos,error_p99,error_max: recorrido
               en la GPU (cudaEvent, una llamada, mediana de 5) y error relativo de
               |a| frente al núcleo en double sobre el mismo árbol. Las interacciones
               de las tres precisiones son iguales (el programa termina con 1 si no).
../escalado/colab-t4/cuda/cuda_colab-t4_<dist>_<N>_p1.csv
               el --timing (formato del contrato) de la repetición mediana de 3 por el
               total de los pasos 1 a 10, N = 20 000 y 200 000: lo que leen
               tools/graficas.py y la web (figuras fases_colab-t4_*). El cuaderno los
               escribe en medicion_v5/ de Colab; en el repositorio van en
               escalado/colab-t4/cuda/. Las repeticiones (medicion_v5/graficas/ en
               Colab) no se guardaron.

Resultado 1 · Asignación a warps (--no-ordenar)
-----------------------------------------------
Mediana de 5 repeticiones, segundos de recorrido en los pasos 1 a 10:

  distribución  ordenado  --no-ordenar  ×      cociente Morton  archivo  ×
  uniforme      0,501     3,483         6,95   1,120            1,305    1,17
  cumulos       1,015     3,596         3,54   1,062            1,259    1,19
  concentrado   1,113     5,994         5,39   1,055            1,257    1,19

- En orden Morton, los warps pierden entre el 5 y el 12 % del trabajo en divergencia
  (cociente 1,055 a 1,120): hilos vecinos tienen partículas vecinas y abren casi las
  mismas celdas.
- Con la asignación del archivo el cociente sube un 17-19 %. Si la divergencia de las
  interacciones fuera todo, el recorrido tardaría 1,17-1,19 veces más. El cociente
  cuenta solo interacciones, no las celdas que se abren sin sumar, así que es una cota
  inferior de la divergencia.
- El recorrido es el 89-95 % del total ordenado y el 97-99 % con --no-ordenar.

Resultado 2 · El reloj de la GPU baja con --no-ordenar
------------------------------------------------------
Mediana de las corridas: reloj del SM con la GPU ocupada y temperatura máxima.

  distribución  ordenado          --no-ordenar      reloj --no-ord. / ordenado
  uniforme      1515 MHz, 67 °C   960 MHz, 67 °C    0,63
  cumulos       1470 MHz, 68 °C   510 MHz, 68 °C    0,35
  concentrado   1425 MHz, 68 °C   720 MHz, 69 °C    0,51

- Con --no-ordenar el SM corre a entre el 35 y el 63 % del reloj, a la misma
  temperatura: no es el calor. Lo más probable es el límite de potencia de la T4
  (70 W): las lecturas dispersas mueven mucha más memoria. La potencia no se registró.
- Eso explica que suban fases que la opción no cambia: orden ×1,31 / ×1,51 / ×1,37 y
  construccion ×1,26 / ×1,86 / ×1,64 (uniforme / cúmulos / concentrado). Las dos suben
  menos de lo que baja el reloj (con el reloj corregido darían ×0,5-0,8), porque no
  dependen solo del reloj del SM: también esperan a la memoria.
- Para el recorrido hay dos cotas. Sin corregir, ×3,5-7,0, si el recorrido no dependiera
  del reloj del SM. Corregido por el reloj de cada corrida, ×4,4 / ×1,2 / ×2,7, si
  dependiera solo de él. El efecto de la asignación está entre las dos. En cúmulos,
  donde el reloj baja más, la cota inferior (×1,24) ya es casi lo que predice la
  divergencia (×1,19); en uniforme, aun corregido, el recorrido tarda 4,4 veces más:
  ahí pesa el acceso disperso a memoria.

Resultado 3 · Precisión del núcleo
----------------------------------
                        recorrido (s)  × mixta   error p99   error máximo
  uniforme     mixta    0,0484         1,00      8,3e-08     6,1e-07
               float    0,0295         0,61      2,0e-06     2,5e-05
               double   0,0849         1,76      0           0
  cumulos      mixta    0,0994         1,00      7,6e-08     7,0e-07
               float    0,0668         0,67      2,0e-06     1,9e-05
               double   0,1637         1,65      0           0
  concentrado  mixta    0,1083         1,00      6,3e-08     6,5e-07
               float    0,0719         0,66      1,9e-06     1,3e-05
               double   0,1736         1,60      0           0

- La precisión mixta cuesta 1,5-1,6 veces lo que todo en float y ahorra el 38-43 %
  frente a todo en double (0,57-0,62 veces su tiempo).
- Todo en float pasa de 10⁻⁵ en el error máximo en las tres distribuciones
  (1,3-2,5·10⁻⁵; con N = 2000 era 7,7·10⁻⁶, medido con NumPy en PLAN_DESARROLLO.md,
  sección 8: el error de la suma en float crece con N). La mixta queda en 6-7·10⁻⁷, 14
  veces por debajo. Con N = 200 000, todo en float no cumpliría el criterio de v5.
- Double va 1,6-1,8 veces más lento, no 32 (la razón de FLOPs de la T4): el
  recorrido lo limita el acceso a memoria más que las operaciones.

Resultado 4 · Tiempos por fase (sección 7c, para las gráficas)
---------------------------------------------------------------
Total de los pasos 1 a 10, de la más rápida a la más lenta de 3 repeticiones:

  N         uniforme        cumulos         concentrado
  20 000    0,053-0,054 s   0,101-0,126 s   0,114-0,115 s
  200 000   0,557-0,573 s   1,082-1,101 s   1,170-1,176 s

Variación entre corridas
------------------------
Recorrido, mediana de 5 (s):

  corrida   uniforme ord. / --no-ord.   cumulos ord. / --no-ord.   concentrado ord. / --no-ord.
  7cd5144   0,586 / 3,569               1,076 / 4,203              1,187 / 8,610
  b997831   0,501 / 3,483               1,015 / 3,596              1,113 / 5,994

Ordenado varía un 6-17 % entre corridas; con --no-ordenar, hasta un 44 % (concentrado),
y dentro de la corrida de 7cd5144, de 7,0 a 10,4 s en concentrado. Con el reloj
registrado se ve por qué: con --no-ordenar el reloj cambia mucho de una corrida a otra
(concentrado, de 548 a 945 MHz en esta). La de 7cd5144 no lo registró.
