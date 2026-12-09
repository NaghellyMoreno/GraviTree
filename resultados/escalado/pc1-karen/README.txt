GraviTree · Fase 6, escalado en pc1-karen
=========================================

Fecha: COMPLETAR (antes del 2026-12-09 10:52, hora local -05:00).
Equipo: pc1-karen (resultados/equipos.csv): AMD Ryzen 7 5700X, 8 núcleos y 16 hilos.
Con p = 12 y 16 se usan los hilos virtuales; ningún p pasa de los 16 hilos.
Sistema: COMPLETAR (Ubuntu o WSL2, versión, memoria).
Commit: COMPLETAR (el de main al lanzar make bench).
Compiladores y bibliotecas: COMPLETAR (gcc para la secuencial de C, OpenMP y pthreads,
con -std=gnu11 -O2; versión de Open MPI; Python, NumPy, Numba y mpi4py).

Comando
-------
  make bench EQUIPO=pc1-karen

Protocolo de la sección 4 del informe: uniforme y cúmulos, N = 200 000, semilla 42,
θ = 0,5, 10 pasos, sin --energy, p ∈ {1, 2, 4, 6, 8, 12, 16} (las bases, solo p = 1),
3 repeticiones y variantes por defecto (compartida en v1, conteo en v2, dynamic en v3).

Archivos
--------
Una carpeta por versión (base_c, base_python, mpi, multiprocessing, openmp y pthreads),
con sus medianas (<version>_pc1-karen_<dist>_200000_p<p>.csv) y sus repeticiones en
<version>/repeticiones/; 240 archivos. No se guardó la salida de make (no hay bench.log).

Tiempo total de los pasos 1 a 10 (mediana) y speedup frente a su p = 1
------------------------------------------------------------------------
Bases: secuencial de C 10,39 s (uniforme) y 21,83 s (cúmulos); secuencial de Python
24,87 s y 54,61 s.

  uniforme          p=1     p=2    p=4    p=6    p=8    p=12   p=16
  openmp          10,28 s   1,99   3,93   5,71   7,28   7,86   8,43
  pthreads        10,23 s   1,98   3,91   5,67   7,18   7,85   8,26
  multiprocessing 24,77 s   1,95   3,76   5,34   6,65   7,48   8,39
  mpi             24,93 s   1,95   3,82   5,30   6,71   6,30   7,39

  cúmulos           p=1     p=2    p=4    p=6    p=8    p=12   p=16
  openmp          21,61 s   1,98   3,92   5,73   7,30   7,81   8,17
  pthreads        21,61 s   1,99   3,94   5,73   7,26   7,84   8,28
  multiprocessing 54,58 s   1,95   3,79   5,45   6,82   7,74   8,67
  mpi             54,91 s   1,99   3,83   4,83   6,02   5,72   7,08

Observaciones (para el análisis, no son conclusiones)
------------------------------------------------------
- Hasta p = 8, los núcleos, el speedup de C queda cerca del ideal (eficiencia 0,91 en
  p = 8). Con los hilos virtuales (p = 16) sube solo de 7,2-7,3 a 8,2-8,4: un 13-16 %
  más con el doble de hilos.
- OpenMP y pthreads con p = 1 tardan lo mismo que la secuencial de C (las tres con gcc).
- MPI se separa desde p = 6 en cúmulos (4,83 frente a 5,73 de OpenMP): la comunicación
  del proceso 0 sube de 0,33 a 2,43 s. Es desbalance de la partición por conteo
  (resultados/medicion_balance_mpi/README.txt).
- No se registraron la temperatura ni el reloj.
