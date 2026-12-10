GraviTree · Fase 6, escalado de pc2-camila repetido con 5 repeticiones
=====================================================================

Fecha: 2026-12-10, de las 09:29:28 a las 10:43:57 (hora local -05:00).
Equipo: pc2-camila (resultados/equipos.csv), AMD Ryzen 5 5600X, 6 núcleos y 12 hilos, en
WSL2, sin otro uso durante la medición. gcc 15.2.0, Open MPI 5.0.10, Python 3.12.
Commit 171b605 (en c/, python/ y tools/ es el mismo código que el escalado publicado).

Para qué
--------
Verificar el escalado publicado de pc2-camila (resultados/escalado/pc2-camila/, 3
repeticiones, el 2026-12-08 de 22:00 a 22:46) con más repeticiones. Va en una carpeta
aparte para no tocar lo publicado: así los cuatro equipos siguen con el mismo protocolo
(3 repeticiones), y make web y tools/graficas.py no leen esta carpeta (solo leen
resultados/*.csv y resultados/escalado/*/*/*.csv).

Comando (desde la raíz, con el entorno gravitree y después de make secuencial openmp
pthreads py)
------------------------------------------------------------------------------------
  bash resultados/escalado_5reps/medir.sh
Es make bench EQUIPO=pc2-camila BENCH_REPS=5 con --carpeta resultados/escalado_5reps, que
pide una copia de resultados/equipos.csv (está aquí). Protocolo de la sección 4 del
informe: uniforme y cúmulos, N = 200 000, θ = 0,5, 10 pasos, sin --energy,
p ∈ {1, 2, 4, 6, 8, 12, 16} (las bases, solo p = 1), variantes por defecto.

Archivos: escalado/pc2-camila/<version>/ con sus medianas y repeticiones/ (300 corridas;
ninguna falló), medir.sh y comparar.py, que imprime la comparación de abajo:
  python3 resultados/escalado_5reps/comparar.py

Comparación con el escalado publicado (speedup, 3 repeticiones → 5)
-------------------------------------------------------------------
Total con p = 1: todos dentro de ±3,1 %.

  uniforme          p=2         p=4         p=6         p=8         p=12        p=16
  openmp            1,93→1,96   3,30→3,56   4,63→4,45   5,22→5,31   6,15→6,04   5,50→5,59
  pthreads          1,93→1,94   3,33→3,53   4,07→4,52   4,61→4,96   4,85→5,30   4,71→5,17
  multiprocessing   1,79→1,86   3,58→3,43   4,67→4,57   5,31→5,31   6,49→6,38   6,41→6,43
  mpi               1,95→1,93   3,42→3,46   3,81→3,95   4,82→4,89   5,71→5,14   3,88→3,90

  cúmulos           p=2         p=4         p=6         p=8         p=12        p=16
  openmp            1,94→1,88   3,22→3,39   4,02→4,38   4,81→5,23   5,43→5,90   5,24→5,60
  pthreads          1,94→1,92   3,27→3,58   4,31→4,55   4,78→5,05   5,28→5,52   4,87→5,36
  multiprocessing   1,90→1,93   3,58→3,46   4,72→4,59   5,45→5,45   6,68→6,60   6,66→6,63
  mpi               1,93→1,90   3,32→3,29   3,69→3,86   4,43→4,61   5,33→5,38   3,95→3,92

Dispersión entre repeticiones de cada combinación, (máximo − mínimo) / mediana:
  3 repeticiones (2026-12-08): mediana 7,0 %, máximo 64 %, 23 de 60 sobre 10 %.
  5 repeticiones (2026-12-10): mediana 4,8 %, máximo 19 %, 8 de 60 sobre 10 %.

Conclusiones
------------
- Las versiones de Python (multiprocessing y MPI) dan lo mismo (±0,15), salvo MPI uniforme
  con p = 12 (5,71 → 5,14).
- En C (OpenMP y pthreads) el speedup con p ≥ 4 sube 5-11 % en casi todos los casos: la
  medición del 2026-12-08 fue más ruidosa (de noche, dispersión máxima 64 %). La
  diferencia entre OpenMP y pthreads en uniforme también se achica (p = 6: 4,63 frente
  a 4,07 → 4,45 frente a 4,52).
- Ninguna conclusión cambia: en C, eficiencia ≥ 0,85 hasta p = 4; los hilos virtuales
  todavía agregan (p = 6 → 12: +17 % a +36 % en C), con p = 16 el speedup se mantiene o baja,
  y MPI es la que más cae.
