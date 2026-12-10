GraviTree · Fase 6, pruebas para un análisis más profundo del escalado (mac-karen)
==================================================================================

Fecha: 2026-12-10. nucleos de las 09:42 a las 09:47; el resto (correr_resto.sh) de las
09:48 a las 11:11, hora local -05:00. Commit 69e5edb (código igual a 4fe6648).
Equipo: mac-karen (Apple A18 Pro, 2 núcleos de rendimiento y 4 de eficiencia), con el
cargador conectado y la batería cargando (59 %). Compiladores: los del escalado de
mac-karen (resultados/escalado/mac-karen/README.txt).
Protocolo de la fase 6 salvo lo que diga cada prueba: semilla 42, N = 200 000, θ = 0,5,
10 pasos, sin --energy, total de los pasos 1 a 10, mediana de las repeticiones.

Comandos (desde la raíz, con el entorno gravitree)
--------------------------------------------------
  A=resultados/analisis_fase6
  python $A/karp_flatt.py --equipo mac-karen > $A/mac-karen/karp_flatt.txt
  python $A/experimentos.py nucleos --equipo mac-karen | tee $A/mac-karen/nucleos.log
  caffeinate -dims bash $A/correr_resto.sh mac-karen
Los scripts están en resultados/analisis_fase6/ (compartidos por los equipos) y escriben
en resultados/analisis_fase6/<equipo>/. Se corrieron con mac-karen escrito en el código;
después se les agregó --equipo y los resultados se movieron a esta carpeta.
experimentos.py alterna las variantes dentro de cada repetición (orden inverso en las
impares). correr_resto.sh corre, una tras otra: chunk (5 reps), theta (3), n_variable/,
debil/ y concentrado/ (medir_escalado.py con --carpeta, 3 reps cada una).

Archivos
--------
karp_flatt.txt; correr_resto.log; <exp>.csv y <exp>.log de
chunk, nucleos y theta; corridas/<exp>/ (el --timing de cada corrida); n_variable/,
debil/ y concentrado/ con la estructura de resultados/escalado/ y su bench.log.

1. Barrido de --chunk (v3, p = 6; chunk.log)
--------------------------------------------
Cúmulos: de chunk 1 a 4096 todo queda entre 7,78 y 8,13 s, static y dynamic iguales
dentro del ruido. Solo con chunk = 33 334 (N/p, un trozo por hilo) sube a 8,66 s: un 11 %
más que el mejor caso. Con ese chunk static y dynamic hacen lo mismo (6 trozos, 6 hilos).
Concentrado: todo entre 8,00 y 8,44 s; ni siquiera N/p se desbalancea.
- Confirma por qué static y dynamic empatan con el chunk 64 por defecto: el reparto por
  turnos de trozos chicos ya balancea.
- El desbalance de dar a cada hilo un bloque contiguo en orden Morton es pequeño (≤ 11 %).
- dynamic con chunk 1 no cuesta más que con 64: repartir es despreciable frente al
  recorrido de una partícula.
- Lo inesperado: si los núcleos de eficiencia fueran mucho más lentos, un trozo fijo por
  hilo (33 334) dejaría a los de rendimiento esperando y costaría mucho más que 11 %.

2. Karp-Flatt (karp_flatt.txt, desde las medianas de resultados/escalado/mac-karen/)
------------------------------------------------------------------------------------
e = (1/S − 1/p)/(1 − 1/p). En las cuatro versiones e BAJA de p = 2 a p = 6 (OpenMP
uniforme: 0,31, 0,20, 0,16) y sube de p = 8 a 16 (0,20 a 0,26). Una fracción serial fija
(Amdahl) daría e constante. Con p = 6 el recorrido es el 75-98 % del tiempo y escala
solo 3,0-3,4: no tiene parte serial, así que el límite no es el algoritmo.
- Con p = 2 el speedup es 1,4-1,5 en todas las versiones, aunque haya 2 núcleos de
  rendimiento y el recorrido sea el 97 % del tiempo.
- Fases (p = 6): orden y construcción escalan 1,6-2,6 en C y nada en multiprocessing
  (las hace el proceso principal), pero pesan < 7 %. En MPI la comunicación es el 15 %
  (uniforme) y el 22 % (cúmulos) de T(6).

3. Núcleos de eficiencia (nucleos.log; taskpolicy -b)
------------------------------------------------------
Secuencial de C, uniforme: 7,18 s normal y 36,20 s con taskpolicy -b (r = 0,20).
v3 con p = 4: 3,95 s y 15,84 s. Con r = 0,20 el techo sería 2 + 4·0,20 = 2,8 y se mide
3,4: «taskpolicy -b» no solo manda el proceso a los núcleos de eficiencia, también les
baja el reloj (prioridad de fondo). r = 0,20 es una cota inferior, no la velocidad real.
Con la prueba 1, la heterogeneidad de núcleos no explica sola el techo.

4. N variable y escalado débil (n_variable/, debil/; v3, uniforme)
------------------------------------------------------------------
Speedup en p = 6: N = 20 000: 3,39; 50 000: 3,57; 200 000: 3,34 (escalado de mac-karen);
1 000 000: 3,16. Con N chico no cae (no hay costo de coordinación que pese), y con
1 000 000 escala peor: apunta a memoria (el árbol y las partículas ya no caben en caché).
Débil (N = 33 334·p): 1,29 s con p = 1 y 3,52 s con p = 6 (ideal: ≈ 1,6 s, por el log N
del trabajo por partícula). Eficiencia débil ≈ 9,55/(6·3,52) ≈ 0,45 con T(1, 200 000)
de la corrida de make bench del mismo día; coincide con la fuerte (3,34/6 = 0,56) en que
el equipo no da más de ~3,4 núcleos de trabajo.

5. θ (theta.log, cúmulos) y concentrado (concentrado/)
------------------------------------------------------
θ = 0,3 cuesta 3,1 veces lo de θ = 0,5 y θ = 0,7, 0,40 veces. Speedup con p = 6:
  OpenMP 3,26 / 3,32 / 3,00 (θ = 0,3 / 0,5 / 0,7); MPI 2,29 / 2,30 / 2,16.
MPI con p = 6: comunicación / total = 0,27 / 0,22 / 0,20, y comunicación / recorrido =
0,37 / 0,29 / 0,28. La comunicación crece con el trabajo del recorrido, no con los datos
enviados: es espera en los colectivos por desbalance (resultados/medicion_balance_mpi/).
Concentrado, speedup en p = 6: OpenMP 3,34, pthreads 3,09, multiprocessing 2,83,
MPI 2,62; casi lo mismo que cúmulos. En concentrado nada se desbalancea más.

Lectura de conjunto (hipótesis, no comprobada)
----------------------------------------------
El techo de ~3,4 no es el algoritmo (Karp-Flatt, el recorrido sin parte serial), ni el
reparto (chunk, concentrado), ni el costo de coordinar (N chico escala igual). Lo más
probable es el chip: con varios núcleos ocupados, el A18 Pro baja el reloj por su límite
de potencia (p = 2 da 1,5, no 2), y con N grande se suma la memoria. Para comprobarlo:
registrar la frecuencia de cada grupo de núcleos con «sudo powermetrics --samplers
cpu_power» mientras corre v3 con p = 1, 2, 4 y 6.
