GraviTree · Fase 5, balance de carga con el monitor del sistema y prueba sin conexión
=====================================================================================

Fecha: 2026-12-09, de las 14:56 a las 15:06 (hora local -05:00).
Equipo: mac-karen (resultados/equipos.csv): Apple A18 Pro, 6 núcleos (4 de eficiencia y
2 de rendimiento), sin hilos virtuales. Wi-Fi apagado durante las corridas.
Compiladores: los del escalado de mac-karen (clang para pthreads, gcc-16 para OpenMP).

1. Balance de carga con el monitor del sistema
-----------------------------------------------
Monitor de Actividad → Ventana → Historial de la CPU (una gráfica por núcleo; verde =
usuario, rojo = sistema). Entradas de genera.py con N = 200 000 y semilla 42; p = 6 (los
núcleos), θ = 0,5, una sola corrida de cada caso y 5 s de pausa entre corridas:

  build/omp/gravitree_openmp --input $D --steps 60 -p 6 --schedule dynamic
  build/omp/gravitree_openmp --input $D --steps 60 -p 6 --schedule static
  build/pthreads/gravitree_pthreads --input $D --steps 60 -p 6
  build/py/gravitree_multiprocessing --input $D --steps 30 -p 6
  build/py/gravitree_mpi --input $D --steps 30 -p 6

Tiempo de `time` (total de la corrida, con la lectura del archivo y el paso 0) y uso de
CPU (600 % = los 6 núcleos llenos):

  cúmulos             pasos  total     por paso  CPU
  OpenMP dynamic      60     40,98 s   0,683 s   563 %
  OpenMP static       60     44,22 s   0,737 s   551 %
  pthreads            60     30,94 s   0,516 s   550 %
  multiprocessing     30     40,00 s   1,333 s   510 %
  MPI                 30     46,31 s   1,544 s   548 %

  concentrado         pasos  total     por paso  CPU
  OpenMP dynamic      60     54,15 s   0,902 s   558 %
  OpenMP static       60     48,53 s   0,809 s   576 %
  pthreads            60     33,79 s   0,563 s   585 %
  multiprocessing     30     43,86 s   1,462 s   533 %
  MPI                 30     52,50 s   1,750 s   582 %

Lo que se vio (captura: monitor_mac-karen.png, las dos tandas seguidas):
- En las diez corridas los 6 núcleos quedan llenos, los de eficiencia y los de
  rendimiento por igual; las franjas negras angostas son las pausas de 5 s entre
  corridas. El uso de CPU de `time` (510-585 %) lo confirma: ninguna versión deja
  núcleos sin usar.
- El monitor muestrea una vez por segundo y un paso dura entre 0,5 y 1,8 s, así que no
  alcanza a mostrar el desbalance dentro de un paso: static y dynamic se ven iguales.
  La diferencia entre ellos se ve en el tiempo, no en la gráfica.
- MPI llena los 6 núcleos aunque tenga desbalance (resultados/medicion_balance_mpi/):
  Open MPI espera en los colectivos sin soltar la CPU. El monitor no sirve para ver su
  desbalance; para eso está tools/medir_balance_mpi.py. Es también la versión con más
  tiempo de sistema (rojo; 2,43 s en cúmulos), por la comunicación.
- multiprocessing usa menos CPU (510-533 %): el proceso principal ordena y construye el
  árbol mientras los hijos esperan (docs/ALGORITMO.md, «Plan de paralelización de v1»).

static frente a dynamic (una sola corrida; para el informe haría falta repetir):
- cúmulos: dynamic es 1,08 veces más rápido, lo esperado (el costo por partícula varía).
- concentrado: static es 1,12 veces más rápido, al revés de lo esperado. Sin
  repeticiones no se puede decir si es ruido. Una explicación posible: en concentrado
  casi todas las partículas están en la zona densa y el costo por trozo varía poco, así
  que el reparto fijo ya balancea y dynamic solo agrega el costo de repartir.
- OpenMP es más lento que pthreads en todo: es el compilador (gcc-16 frente a clang),
  no OpenMP (resultados/medicion_compilador/README.txt).

En pc2-camila, con muestreo cada 0,1 s
2026-12-09, commit 36af804. pc2-camila (resultados/equipos.csv): AMD Ryzen 5 5600X,
6 núcleos y 12 hilos, en WSL2; gcc 15.2.0, Open MPI 5.0.10, Python 3.12.16.
En vez de mirar el monitor, muestrear_cpu.py lee /proc/stat cada 0,1 s (lo mismo que
dibuja htop, pero en un archivo y diez veces más seguido que el Monitor de Actividad)
mientras bateria.sh corre los mismos cinco casos con p = 6, y además OpenMP con p = 12
(los hilos). analizar.py resume (resumen_cpu.txt) y dibuja (figuras/):

  bash resultados/f5_robustez/bateria.sh resultados/f5_robustez/datos
  python resultados/f5_robustez/analizar.py resultados/f5_robustez/datos \
      resultados/f5_robustez/figuras > resultados/f5_robustez/resumen_cpu.txt

CPU ocupadas = suma de la ocupación de las 12 CPU en cada muestra, mientras corre el
programa; «hilo parado» = muestras con menos de p − 0,5 CPU ocupadas; recorrido en
segundos por paso, sin el paso 0 (de --timing):

  cúmulos, p = 6      total    CPU ocupadas  hilo parado  recorrido
  OpenMP dynamic      30,2 s   6,20          0 %          0,482 s
  OpenMP static       35,2 s   5,46          30 %         0,564 s
  pthreads            30,6 s   6,00          13 %         0,475 s
  multiprocessing     40,6 s   5,77          14 %         1,210 s
  MPI                 49,5 s   6,09          1 %          1,124 s + 0,338 s de comunicacion
  (concentrado da lo mismo: static 29 % parado y recorrido 0,665 s frente a 0,589 s)

- Con 0,1 s sí se ve el desbalance dentro de un paso: con static, dientes de sierra
  que bajan a 2-4 CPU en cada paso (figuras/static_vs_dynamic_*.png); con dynamic, las
  6 CPU llenas todo el tiempo. Aquí dynamic es más rápido en las dos distribuciones
  (el recorrido tarda 17 % más con static en cúmulos y 13 % más en concentrado).
- pthreads y multiprocessing llenan los núcleos en el recorrido, con bajas breves entre
  fases (en multiprocessing, el proceso principal ordena y construye el árbol solo).
- MPI, al 100 % por la espera activa en los colectivos. Su desbalance aparece en
  comunicacion: comunicacion / (recorrido + comunicacion) = 0,23 en cúmulos y 0,24 en
  concentrado, como predice resultados/medicion_balance_mpi/ para cúmulos con p = 6
  (0,224).
- Con p = 12, static tardó menos que dynamic (0,387 frente a 0,440 s por paso en
  cúmulos), pero con 5 repeticiones no se repite: static es 2-6 % más lento, y la corrida
  rara fue la de dynamic (resultados/medicion_static_dynamic/README.txt).
- No se antepone mpirun a build/py/gravitree_mpi: ya hace «mpirun -n p» por dentro.
  Con «mpirun -n 6 build/py/gravitree_mpi ... -p 6» se lanzan 36 procesos: esa corrida
  (datos/v2doble_*.cpu.csv) tardó 235 s en cúmulos en vez de 49 s.

2. Prueba sin conexión a internet
---------------------------------
Con el Wi-Fi apagado, en mac-karen:
- make clean && make test: todo en verde (pruebas de C, OpenMP y pthreads, 475 de
  Python y 15 de la web).
- Las cinco corridas de la sección 1 (cinco versiones, incluido MPI con Open MPI local).
- make web y web/resultados.html en el navegador: se ven el logo, las tarjetas y las
  gráficas. web/ no carga nada de internet (ningún http:// ni https://).
- verifica.py sobre el golden (15:10), θ = 0,5, ε = 0,01:
    build/cc/gravitree_secuencial --input $G --theta 0.5 --dump-acc /tmp/sec.bin
    build/omp/gravitree_openmp --input $G -p 4 --theta 0.5 --dump-acc /tmp/omp.bin
    python tools/verifica.py --input $G --acc <bin> --eps 0.01 --theta 0.5
  Las dos pasan con los mismos valores: mediana 3,861e-03 (< 1e-02), p99 1,930e-02 y
  máximo 5,239e-02 (informativos).

Con la red apagada, en portatil-camila (resultados/equipos.csv: Intel Core i5-6300U, 2
núcleos y 4 hilos), el 2026-12-09, con main actualizado antes de apagarla:
- make clean && make test: 475 pruebas de Python pasan (8 min 59 s) y make test termina
  con código 0, así que también pasan las de C, OpenMP y pthreads.
- Las cinco versiones de CPU con el golden y p = 4 (secuencial de C, OpenMP, pthreads,
  multiprocessing y MPI, este último con build/py/gravitree_mpi, sin mpirun delante):
  todas terminan con código 0.
- verifica.py sobre la secuencial (θ = 0,5, ε = 0,01): pasa con mediana 3,861e-03
  (< 1e-02), el mismo valor que en mac-karen.
- make web termina con código 0.
- cuda/GraviTree_CUDA.ipynb, abierto en VS Code desde WSL sin red: la primera vez se
  abrió vacío; la segunda, también sin red y sin cambiar nada, se ven las celdas con
  sus salidas (41 de las 42 celdas de código; la que no, es una compilación sin
  advertencias). No se sabe por qué falló la primera vez. Para la sustentación: abrirlo
  antes de empezar y, si sale vacío, cerrarlo y abrirlo otra vez.

En pc2-camila, en un espacio de red aislado de Linux en vez de apagar la red (sin_red.sh;
salida en sin_red.log): solo existe la interfaz local, no hay DNS y cualquier conexión
da «Network is unreachable». Corre sobre un clon limpio del repo (sin build/):
- make test: 475 de Python, y las de C, OpenMP y pthreads, todo en verde.
- Las cinco versiones de CPU con el golden y p = 4, y verifica.py (mediana 3,861e-03),
  terminan bien. make web también.
- web/index.html y web/resultados.html, abiertas en Edge con el tráfico de red
  bloqueado: completas (figuras/web_sin_red_*.png).
- Con solo «unshare -rn» se es root dentro y Open MPI se niega a correr como root: un
  segundo unshare con --map-user devuelve el usuario normal.

- Si la presentación es en otro equipo, se repite allí esta sección.
- v5 (CUDA) necesita Colab y no corre sin conexión: lo que se presenta sin red es
  cuda/GraviTree_CUDA.ipynb ya ejecutado, con sus salidas.
