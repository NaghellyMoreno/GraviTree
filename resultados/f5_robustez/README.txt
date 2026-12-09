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
- Si la presentación es en otro equipo, se repite allí esta sección.
- v5 (CUDA) necesita Colab y no corre sin conexión: lo que se presenta sin red es
  cuda/GraviTree_CUDA.ipynb ya ejecutado, con sus salidas.
