GraviTree · Fase 6, pruebas para un análisis más profundo del escalado (pc2-camila)
===================================================================================

Las mismas pruebas que resultados/analisis_fase6/mac-karen/README.txt, con los mismos
scripts y comandos, para comparar los dos equipos.

Fecha: 2026-12-10, hora local -05:00. Escalado débil (4b) de las 11:59:36 a las
12:00:04; el resto, una prueba tras otra: chunk de 12:14 a 12:29, θ de 12:29 a 12:58,
n_variable de 12:58 a 13:08 y concentrado de 13:08 a 13:40. Commit a97d2b6.
Equipo: pc2-camila (resultados/equipos.csv), AMD Ryzen 5 5600X, 6 núcleos y 12 hilos
(todos los núcleos iguales), en WSL2. gcc 15.2.0, Open MPI 5.0.10, Python 3.12.
Protocolo de la fase 6 salvo lo que diga cada prueba: semilla 42, N = 200 000, θ = 0,5,
10 pasos, sin --energy, total de los pasos 1 a 10, mediana de las repeticiones.

Comandos (desde la raíz, con el entorno gravitree)
--------------------------------------------------
  A=resultados/analisis_fase6
  python $A/karp_flatt.py --equipo pc2-camila > $A/pc2-camila/karp_flatt.txt
  # Los comandos de correr_resto.sh con EQUIPO=pc2-camila, copiados en ese orden, sin el
  # paso 4b (el escalado débil, que se corrió antes y solo: comando en la sección 4).
  # Correr «bash $A/correr_resto.sh pc2-camila» da lo mismo y repite el 4b.
La prueba nucleos no se corrió: usa taskpolicy, que solo existe en macOS, y en este
equipo los 6 núcleos son iguales.

Archivos
--------
karp_flatt.txt; <exp>.csv y <exp>.log de chunk y theta; corridas/<exp>/ (el --timing de
cada corrida); n_variable/, debil/ y concentrado/ con la estructura de
resultados/escalado/ y su bench.log. Ninguna corrida falló.

1. Barrido de --chunk (v3, p = 6; chunk.log)
--------------------------------------------
                 static (chunk 1 a 4096)   dynamic (chunk 1 a 4096)   chunk = 33 334 (N/p)
  cúmulos        5,74 a 5,96 s             5,08 a 5,21 s              6,01 (st) / 6,15 (dy)
  concentrado    6,10 a 6,32 s             5,36 a 5,62 s              5,95 (st) / 5,99 (dy)

- Aquí, a diferencia de mac-karen, dynamic gana con *todos* los trozos de 1 a 4096: static
  tarda 12-15 % más (chunk 64: 5,857 frente a 5,174 s en cúmulos, 6,254 frente a 5,434 en
  concentrado). Con trozos chicos por turnos el trabajo de cada hilo es casi igual, así
  que lo que static no compensa es que los hilos avancen a distinta velocidad.
- Con un trozo por hilo (N/p) static y dynamic hacen lo mismo (6 trozos, 6 hilos) y quedan
  18 % (cúmulos) y 11 % (concentrado) sobre el mejor dynamic.
- dynamic con chunk 1 cuesta lo mismo que con 64 (+0,6 % en cúmulos, +3,4 % en
  concentrado): pedir un trozo es despreciable frente al recorrido de una partícula. Lo
  mismo que en mac-karen.

2. Karp-Flatt (karp_flatt.txt, desde las medianas de resultados/escalado/pc2-camila/,
   las del 2026-12-08)
-------------------------------------------------------------------------------------
e crece con p en las cuatro versiones (OpenMP: uniforme 0,035 con p = 2 a 0,127 con
p = 16; cúmulos 0,030 a 0,137). Una fracción serial fija daría e constante: lo que limita
crece con p. Con p = 6, el recorrido es el 91-98 % de T(6) en memoria compartida y escala
4,1-4,9; en MPI pesa el 68-74 % y la comunicación el 21-29 %.
- Para revisar: en pthreads, orden y construcción escalan 0,9-1,2 con p = 6 (en OpenMP,
  2,4-2,8). Pesan < 5 % de T(6), así que no cambian el total.

3. Núcleos de eficiencia
------------------------
No aplica (ver arriba).

4. N variable y escalado débil (n_variable/, debil/; v3, uniforme)
------------------------------------------------------------------
Escalado fuerte con otros N (speedup):
  N            p = 6   p = 12   p = 16
  20 000       4,90    6,12     2,24
  50 000       4,69    6,08     3,78
  200 000      4,45    6,04     5,59     (resultados/escalado_5reps/, el mismo día)
  1 000 000    4,38    5,91     5,89
- Hasta los 12 hilos, con N chico escala un poco mejor y con 1 000 000 un poco peor
  (apunta a memoria, como en mac-karen).
- Con p = 16 (más hilos que los 12 del procesador) y N chico se cae: con 20 000, de 6,12 a
  2,24. Cada paso dura milisegundos, y en cada barrera todos esperan al hilo que el
  sistema sacó del procesador. Con N grande ese tiempo se diluye.

Escalado débil, comando:
  S=resultados/analisis_fase6/pc2-camila
  mkdir -p $S/debil && cp resultados/equipos.csv $S/debil/
  for p in 1 2 4 6; do
    python tools/medir_escalado.py openmp build/omp/gravitree_openmp --equipo pc2-camila \
      -n $((33334 * p)) -p $p -d uniforme --carpeta $S/debil
  done | tee $S/debil/bench.log

  p   N         T (s)    T(1) / T(p)
  1    33 334   1,347    1,00
  2    66 668   1,683    0,80
  4   133 336   2,028    0,66
  6   200 004   2,406    0,56

Con escalado débil perfecto T se quedaría en 1,35 s, pero Barnes-Hut es O(N log N): con
más N cada partícula trabaja más. Medido con p = 1: T(1, 200 000) = 10,77 s
(resultados/escalado_5reps/), 1,33 veces el trabajo por partícula de N = 33 334; el
tiempo ideal con p = 6 es 10,77 / 6 = 1,79 s. Eficiencia débil con la fórmula de
mac-karen: T(1, 200 000) / (6 · T(6, 200 004)) = 10,77 / (6 · 2,406) = 0,75. Escalado
fuerte del mismo día con p = 6: speedup 4,45, eficiencia 0,74.
- Ojo: con p = 6, N = 200 004 ≈ 200 000, así que esa fórmula es la eficiencia fuerte con
  N = 200 000 medida en otra corrida. Que coincidan es de esperar, no una prueba aparte.
  Lo que sí agrega la prueba débil es la curva de T con p = 1 a 6.
- La pregunta «¿más datos por hilo suben la eficiencia?» (Gustafson) la contesta mejor la
  tabla de N variable: con p = 6, la eficiencia baja un poco de N = 20 000 a 1 000 000
  (4,90 / 6 = 0,82 a 4,38 / 6 = 0,73). No hay una parte secuencial que se diluya con más
  N; el límite es el equipo (núcleos y memoria).

5. θ (theta.log, cúmulos) y concentrado (concentrado/)
------------------------------------------------------
θ = 0,3 cuesta 3,6 veces lo de θ = 0,5, y θ = 0,7, 0,46 veces (v3, p = 1). Speedup con
p = 6 (θ = 0,3 / 0,5 / 0,7): OpenMP 4,45 / 4,47 / 4,50; MPI 3,73 / 3,66 / 3,60.
MPI con p = 6: comunicación / total = 0,29 / 0,26 / 0,28, y comunicación / recorrido =
0,42 / 0,36 / 0,42. La comunicación crece con el trabajo del recorrido (×3,6 de θ = 0,5
a 0,3, como el recorrido): es espera en los colectivos, como en mac-karen.
Concentrado, speedup (p = 6 / 12 / 16):
  OpenMP 4,42 / 5,77 / 5,74; pthreads 4,50 / 5,65 / 5,48;
  multiprocessing 4,55 / 6,51 / 6,54; MPI 4,30 / 5,53 / 4,07.
Casi lo mismo que cúmulos con p = 6 (resultados/escalado_5reps/: 4,38, 4,55, 4,59 y
3,86); MPI incluso mejor.

Frente a mac-karen
------------------
                                mac-karen          pc2-camila
  speedup v3 con p = 6          3,3-3,4            4,4-4,7
  static frente a dynamic       empate             static 12-19 % más lento
  chunk N/p frente al mejor     +11 %              +11-18 %
  θ no cambia el speedup        sí                 sí
  N chico                       escala igual       igual o mejor hasta 12 hilos; con 16 se cae
  eficiencia débil = fuerte     sí (0,45 / 0,56)   sí (0,75 / 0,74)

Lectura de conjunto (hipótesis, no comprobada)
----------------------------------------------
Como en mac-karen, el techo no es el algoritmo (e crece con p; el recorrido no tiene
parte serial) ni el costo de coordinar (N chico escala igual o mejor hasta los 12 hilos).
Lo propio de este equipo: los hilos no avanzan a la misma velocidad (WSL2 sobre Windows,
que reparte el procesador con sus propios procesos). Por eso dynamic, que le da menos
trozos al hilo lento, le gana a static incluso con el mismo trabajo por hilo. Con más
hilos que los del procesador, eso pesa más cuanto más corto es el paso. Para comprobarlo:
medir en Linux nativo, o registrar el tiempo de cada hilo en el recorrido.
