GraviTree · Fase 6, escalado en pc2-camila
==========================================

Fecha: 2026-12-08, de las 22:00 a las 22:46 (hora local -05:00).
Equipo: pc2-camila (resultados/equipos.csv): AMD Ryzen 5 5600X, 6 núcleos y 12 hilos,
en WSL2 (Linux 6.6.87.2-microsoft-standard-WSL2) con 7 GB de memoria y los 12 hilos
visibles. Con p = 8 y 12 se usan los hilos virtuales; con p = 16 hay más procesos o
hilos que hilos del procesador.
Commit: d906982 (rama feat/v5-graficas, con main 61ed1fa). En c/, python/, tools/ y el
Makefile es el mismo código que midió mac-karen (61ed1fa).
Compiladores y bibliotecas: gcc 15.2.0 (Ubuntu 15.2.0-16ubuntu1) para la secuencial de C,
OpenMP y pthreads, con -std=gnu11 -O2; Open MPI 5.0.10 de Debian (mpirun
--oversubscribe); Python 3.12.16, NumPy 2.5.5, Numba 0.68.1, mpi4py 4.1.2.

Comando
-------
  make bench EQUIPO=pc2-camila

Protocolo de la sección 4 del informe: uniforme y cúmulos, N = 200 000, semilla 42,
θ = 0,5, 10 pasos, sin --energy, p ∈ {1, 2, 4, 6, 8, 12, 16} (las bases, solo p = 1),
3 repeticiones y variantes por defecto (compartida en v1, conteo en v2, dynamic en v3).

Archivos
--------
- Aquí: una carpeta por versión (base_c, base_python, mpi, multiprocessing, openmp y
  pthreads). No se guardó la salida de make (no hay bench.log).
- En cada <version>/: sus medianas (<version>_pc2-camila_<dist>_200000_p<p>.csv), lo que
  leen tools/graficas.py y la web, y en <version>/repeticiones/ sus repeticiones
  (<version>_<dist>_200000_p<p>_r<k>.csv, k = 0, 1, 2); 180 en total. Ninguna corrida
  falló.

Tiempo total de los pasos 1 a 10 (mediana) y speedup frente a su p = 1
------------------------------------------------------------------------
Bases: secuencial de C 10,78 s (uniforme) y 22,48 s (cúmulos); secuencial de Python
26,21 s y 58,72 s.

  uniforme          p=1     p=2    p=4    p=6    p=8    p=12   p=16
  openmp          10,60 s   1,93   3,30   4,63   5,22   6,15   5,50
  pthreads        11,10 s   1,93   3,33   4,07   4,61   4,85   4,71
  multiprocessing 26,03 s   1,79   3,58   4,67   5,31   6,49   6,41
  mpi             26,46 s   1,95   3,42   3,81   4,82   5,71   3,88

  cúmulos           p=1     p=2    p=4    p=6    p=8    p=12   p=16
  openmp          23,11 s   1,94   3,22   4,02   4,81   5,43   5,24
  pthreads        23,47 s   1,94   3,27   4,31   4,78   5,28   4,87
  multiprocessing 57,65 s   1,90   3,58   4,72   5,45   6,68   6,66
  mpi             58,52 s   1,93   3,32   3,69   4,43   5,33   3,95

Observaciones (para el análisis, no son conclusiones)
------------------------------------------------------
- Hasta p = 4 el speedup está cerca del ideal (3,2 a 3,6). En p = 6, los núcleos, queda
  entre 3,7 y 4,7; sigue subiendo con los hilos virtuales hasta p = 12 (4,9 a 6,7) y con
  p = 16, más que los hilos, se mantiene o baja.
- OpenMP con p = 1 tarda lo mismo que la secuencial de C (10,60 frente a 10,78 s en
  uniforme, 23,11 frente a 22,48 s en cúmulos), y pthreads también (11,10 y 23,47 s).
  Aquí las tres se compilan con gcc 15.2.0. En mac-karen OpenMP con p = 1 tardaba 1,6 y
  1,7 veces más y era la única compilada con otro compilador (gcc-16 frente a clang): este
  equipo es un dato a favor de la hipótesis del compilador, pero es otro procesador y
  otro sistema, así que no la comprueba.
- MPI casi no mejora de p = 4 a p = 6 (3,42 a 3,81 en uniforme, 3,32 a 3,69 en
  cúmulos): el recorrido baja (6,77 a 5,10 s y 16,49 a 10,81 s), pero la comunicación
  sube (0,66 a 1,47 s y 0,66 a 4,53 s). En MPI la comunicación incluye la espera en las
  operaciones colectivas, así que puede reflejar desbalance entre procesos y no solo
  volumen de datos: hay que mirarlo por proceso antes de explicarlo.
- MPI es la que más baja con p = 16 (5,71 a 3,88 en uniforme, 5,33 a 3,95 en cúmulos):
  la comunicación pasa de 0,95 a 3,63 s y de 3,65 a 7,01 s.
- multiprocessing es la que mejor escala (6,5 y 6,7 en p = 12).
- Variación entre repeticiones, (máximo - mínimo) / mediana del total: las versiones de
  Python varían poco (hasta 13 %; en 22 de los 28 casos, 6 % o menos). Las de C varían
  más, hasta 64 % en OpenMP cúmulos p = 2 (11,65, 11,90 y 19,26 s); la mediana deja
  fuera esos valores. Como corren en WSL2, otros programas de Windows pueden haber
  interferido: no se registró qué más corría.
- No se registraron la temperatura ni el reloj. El orden de las corridas (todas las p y
  luego la siguiente repetición) reparte un posible bajón de reloj entre todos los p.
