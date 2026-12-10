GraviTree · Fase 6, escalado en mac-karen
=========================================

Fecha: 2026-12-10, de las 07:19 a las 07:56, hora local -05:00.
Reemplaza a la del 2026-12-09 10:50 (commit 4fe6648), y esa a la del 2026-12-08 (de las
21:16 a las 21:56, commit 61ed1fa). Con el mismo código, esta salió entre un 5 % y un 12 %
más rápida en todas las versiones menos base_c: es el estado del equipo, no el código.
Equipo: mac-karen (resultados/equipos.csv): Apple A18 Pro, 6 núcleos (2 de rendimiento
y 4 de eficiencia) y 6 hilos, sin hilos virtuales. Con p = 8, 12 y 16 hay más
procesos o hilos que núcleos.
Commit: 171b605 (el código C y Python es el mismo que en 4fe6648).
Compiladores y bibliotecas: Apple clang 21.0.0 (secuencial de C y pthreads), gcc-16
(Homebrew GCC 16.2.0, OpenMP), los dos con -std=gnu11 -O2; Open MPI 5.0.11 (mpirun
--oversubscribe); Python 3.12.16, NumPy 2.5.5, Numba 0.68.1, mpi4py 4.1.2.

Comando
-------
  caffeinate -dims make bench EQUIPO=mac-karen 2>&1 | tee resultados/escalado/mac-karen/bench.log

Protocolo de la sección 4 del informe: uniforme y cúmulos, N = 200 000, semilla 42,
θ = 0,5, 10 pasos, sin --energy, p ∈ {1, 2, 4, 6, 8, 12, 16} (las bases, solo p = 1),
3 repeticiones y variantes por defecto (compartida en v1, conteo en v2, dynamic en v3).

Archivos
--------
- Aquí: bench.log, con la mediana, el mínimo y el máximo de cada caso, y una carpeta
  por versión (base_c, base_python, mpi, multiprocessing, openmp y pthreads).
- En cada <version>/: sus medianas (<version>_mac-karen_<dist>_200000_p<p>.csv), lo que
  leen tools/graficas.py y la web, y en <version>/repeticiones/ sus repeticiones
  (<version>_<dist>_200000_p<p>_r<k>.csv); 180 en total. Ninguna corrida falló.

Observaciones (para el análisis, no son conclusiones)
------------------------------------------------------
- El speedup frente a su p = 1 se aplana en p = 6, los núcleos: en p = 6 queda entre 2,50
  (MPI, cúmulos) y 3,41 (OpenMP, cúmulos), y de p = 6 a 16 no sube más de 0,04 en
  ninguna versión. Sin hilos virtuales, p > 6 solo reparte el mismo trabajo en turnos.
- OpenMP con p = 1 tarda más que la secuencial de C: 9,55 s frente a 7,13 s en uniforme
  y 22,46 s frente a 14,02 s en cúmulos; pthreads con p = 1, 7,18 y 14,10 s. Es el
  compilador (gcc-16 frente a clang), no OpenMP: comprobado en
  resultados/medicion_compilador/README.txt.
- MPI: la comunicación del proceso 0 sube de 0,87 a 2,95 s de p = 4 a p = 6 en cúmulos.
  Es desbalance de la partición por conteo: resultados/medicion_balance_mpi/README.txt.
- Con 4 núcleos de eficiencia, los primeros hilos y los últimos no valen lo mismo: el
  aplanamiento antes de p = 6 (eficiencia 0,56 en p = 6 en OpenMP, uniforme) puede deberse en parte
  a eso, no solo a la memoria.
- No se registraron la temperatura ni el reloj. El orden de las corridas (todas las p y
  luego la siguiente repetición) reparte un posible bajón de reloj entre todos los p.
