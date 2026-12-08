GraviTree · Fase 3, medición de v1 (multiprocessing) para elegir --estrategia
==========================================================================

Fecha: 2026-12-08 (corridas entre las 11:09 y las 11:38, hora local -05:00).
Equipo: Mac con Apple A18 Pro, 6 núcleos (2 de rendimiento y 4 de eficiencia),
8 GB, macOS 27.2.1. Sin otras cargas durante la medición.
Python 3.12.16, NumPy 2.5.5, Numba 0.68.1.

MEDICIÓN INDICATIVA. Con 2 núcleos de rendimiento y 4 de eficiencia, desde p = 3
los procesos caen en núcleos más lentos y el speedup no mide solo a v1. La
medición oficial va en el PC2, con el mismo comando.

Commit
------
Rama feat/v1-multiprocessing, commit 1272e91 («feat(v1): estrategias local y
mensajes»), con los envoltorios de `make py`.

Comando
-------
make py
python tools/medir_v1.py --reps 3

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
