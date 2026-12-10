GraviTree · Fase 6, la espera en las barreras de v3 (OpenMP) frente a v4 (pthreads)
==================================================================================

Fecha: 2026-12-10 (hora local -05:00).
Equipo: pc2-camila (resultados/equipos.csv), AMD Ryzen 5 5600X, 6 núcleos y 12 hilos, en
WSL2. gcc 15.2.0.
Commit: a97d2b6; build/omp/gravitree_openmp y build/pthreads/gravitree_pthreads al día con
make openmp pthreads.

Pregunta
--------
En pc2-camila, con 5 repeticiones (resultados/escalado_5reps/), v3 y v4 tardan lo mismo en
el recorrido, pero orden + construcción tarda 2 a 3 veces más en v4. Son las fases con más
barreras por paso. Hipótesis: la barrera de libgomp espera activa un rato antes de dormir
(spin), mientras que la de v4 (c/src/versiones/barrera.c, mutex + variable de condición)
duerme a los hilos de inmediato, y despertarlos cuesta. Si es así, v3 con
OMP_WAIT_POLICY=passive (los hilos duermen en las barreras, como en v4) debería acercarse a v4
en esas fases.

Medición · medir.sh (60 corridas)
---------------------------------
N = 200 000, θ = 0,5, 10 pasos, sin --energy, con --timing. Cúmulos y uniforme, p = 6 (los
núcleos) y 12 (los hilos), tres variantes:

  omp           v3 con la espera por defecto de libgomp
  omp_passive   v3 con OMP_WAIT_POLICY=passive
  pth           v4

5 repeticiones intercaladas: todas las combinaciones y después la siguiente repetición.
Desde la raíz del repo, con data/cumulos_200000.txt y data/uniforme_200000.txt:

  bash resultados/medicion_wait_policy/medir.sh resultados/medicion_wait_policy/pc2-camila
  python3 resultados/medicion_wait_policy/resumir.py resultados/medicion_wait_policy/pc2-camila

Archivos: pc2-camila/t/<dist>_p<p>_<variante>_r<rep>.csv (el --timing de cada corrida),
pc2-camila.log (el avance) y resumen.txt (la salida de resumir.py).

Resultados
----------
Segundos de los pasos 1 a 10, mediana de 5 (orden+c es la mediana de la suma por corrida):

  dist        p   variante     orden  constr  orden+c  recorrido  total
  cúmulos     6   omp          0,043   0,049    0,092      4,921  5,026
                  omp_passive  0,067   0,102    0,169      4,838  5,019
                  pth          0,087   0,128    0,215      4,858  5,094
  cúmulos    12   omp          0,057   0,073    0,136      3,794  3,952
                  omp_passive  0,095   0,149    0,244      3,795  4,058
                  pth          0,142   0,223    0,364      3,811  4,220
  uniforme    6   omp          0,041   0,042    0,083      2,281  2,375
                  omp_passive  0,068   0,084    0,151      2,236  2,405
                  pth          0,083   0,106    0,189      2,241  2,448
  uniforme   12   omp          0,038   0,044    0,081      1,660  1,748
                  omp_passive  0,092   0,120    0,212      1,710  1,940
                  pth          0,140   0,180    0,323      1,710  2,055

Lectura
-------
1. Con passive, orden + construcción de v3 casi se duplica (×1,8 a ×2,6) en los cuatro
   casos, y cierra entre la mitad y dos tercios de la distancia con v4: 63 % y 64 % con
   p = 6, 47 % y 54 % con p = 12. La hipótesis se confirma en parte: la espera activa de
   libgomp explica la mayor parte de la ventaja de v3 en esas fases, pero no toda.
2. El recorrido no cambia con la política de espera (diferencias de 0-3 %, en los dos
   sentidos): tiene una sola barrera por paso y mucho trabajo entre barreras.
3. Lo que queda entre omp_passive y pth (0,04-0,12 s en 10 pasos) no se midió por partes.
   Diferencias que podrían explicarlo, sin comprobar: v4 usa dos barreras por tarea
   (pth_repartir) y su barrera despierta a todos con pthread_cond_broadcast, y cada hilo
   tiene que volver a tomar el mutex antes de salir; libgomp duerme y despierta con futex
   directamente.
4. En el total, la diferencia es pequeña: orden + construcción son 2-16 % del paso. Con
   p = 12, v4 tarda un 7 % más que v3 en cúmulos y un 18 % más en uniforme; frente a v3 con
   passive, un 4 % y un 6 % más.
5. Solo se midió en pc2-camila (WSL2). En pc1-karen v3 y v4 ya tardaban lo mismo en todas
   las fases, así que no se repitió allá.
