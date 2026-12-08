GraviTree · Fase 3, medición de v1 (multiprocessing) para elegir --estrategia
==========================================================================

Fecha: 2026-12-08 (corridas entre las 12:28 y las 12:36, hora local -05:00).
Equipo: mac-karen (resultados/equipos.csv), Mac con Apple A18 Pro, 6 núcleos
(2 de rendimiento y 4 de eficiencia), 8 GB, macOS 27.2.1. Sin otras cargas durante la medición.
Python 3.12.16, NumPy 2.5.5, Numba 0.68.1.

MEDICIÓN INDICATIVA. Con 2 núcleos de rendimiento y 4 de eficiencia, desde p = 3
los procesos caen en núcleos más lentos y el speedup no mide solo a v1. La
medición oficial va en el PC2, con el mismo comando y su etiqueta en --equipo.

Variación entre corridas
------------------------
Estos CSV son de la segunda corrida. La primera (11:09 a 11:38, mismo commit de
v1, sin --equipo) se reemplazó; sus números siguen en el historial de git
(commit f481779). Speedup con p = 6:

  N        corrida  compartida  local  mensajes
  20 000   1.ª      2,17        1,91   1,44
  20 000   2.ª      2,51        2,25   1,02
  200 000  1.ª      2,34        2,15   1,75
  200 000  2.ª      2,39        2,48   1,89

Dos corridas iguales difieren hasta en un 30 % (mensajes, N = 20 000, p = 6), y con
N = 200 000 el orden de compartida y local cambia de una a otra. La decisión y su
justificación están en docs/ALGORITMO.md, «Plan de paralelización de v1».

Commit
------
Rama feat/v1-multiprocessing, commit f481779 («docs: decisión de estrategia de v1
con mediciones») más el lineterminator de tools/medir_v1.py, con los envoltorios
de `make py`. El código de v1 es el de 1272e91.

Comando
-------
make py
python tools/medir_v1.py --equipo mac-karen --reps 3

Uniforme (tools/genera.py, semilla 42), θ = 0,5, ε = 0,01, dt = 0,001, 10 pasos,
sin --energy. N = 20 000 y 200 000; p ∈ {1, 2, 4, 6} para compartida y local;
mensajes (la estrategia acotada) con N = 20 000 en p ∈ {1, 2, 4, 6} y con
N = 200 000 solo en p ∈ {1, 6}.

Archivos
--------
<version>_<estrategia>_<N>_<p>_<repetición>.csv  el --timing de cada corrida.
resumen.csv  segundos por fase sumados sobre los pasos 1 a 10 (sin el paso 0) de la
             repetición mediana por total, y speedup = total de la secuencial de
             Python con el mismo N / total.
