GraviTree · Fase 6, tiempos de v5 (CUDA) en colab-t4
====================================================

Fecha: 2026-12-08 (corrida entre las 20:59 y las 21:14, hora local -05:00).
Equipo: colab-t4 (resultados/equipos.csv): Tesla T4 (sm_75, 15 GB) en Google Colab, con
1 núcleo y 2 hilos de la CPU de la máquina virtual.
Commit, compilador y entorno: los de resultados/medicion_v5/README.txt (cuaderno
cuda/GraviTree_CUDA.ipynb, commit b997831; nvcc V13.0.88, -arch=sm_75 -O2).

No es una corrida de make bench: la escribe la sección 7c del cuaderno, con el mismo
protocolo (θ = 0,5, 10 pasos, sin --energy, semilla 42, repetición mediana de 3 por el
total de los pasos 1 a 10), con una sola p (la GPU) y N = 20 000 y 200 000, en las tres
distribuciones.

Archivos
--------
- cuda/: las 6 medianas (cuda_colab-t4_<dist>_<N>_p1.csv), lo que leen tools/graficas.py
  y la web (figuras fases_colab-t4_*).
- No hay cuda/repeticiones/: las 3 repeticiones de cada caso quedaron en Colab
  (medicion_v5/graficas/) y no se guardaron. Del más rápido al más lento, sus totales
  están en resultados/medicion_v5/README.txt, «Resultado 4».
