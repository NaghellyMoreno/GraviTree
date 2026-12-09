GraviTree · Fase 6, ¿por qué sube la comunicación de MPI con p = 6?
====================================================================

Fecha: 2026-12-09 (hora local -05:00), en mac-karen, commit 13b15cf.
Comando:
  python tools/medir_balance_mpi.py data/uniforme_200000.txt data/cumulos_200000.txt \
      > resultados/medicion_balance_mpi/balance.csv

Pregunta
--------
En el escalado de v2, la fase `comunicacion` salta al pasar de p = 4 a p = 6 en cúmulos
en todos los equipos (pc1-karen 0,33 a 2,43 s; pc2-camila 0,66 a 4,53 s; mac-karen 1,20
a 3,10 s). El CSV de v2 es del proceso 0, y la espera de un proceso más lento queda en la
`comunicacion` del colectivo siguiente (docs/ALGORITMO.md, «Plan de paralelización de v2»).
¿Es volumen de datos o desbalance?

Método
------
Sin MPI: el costo de una partícula son sus interacciones en acc_rango con el árbol global
(en el árbol combinado de v2 son exactamente las mismas), con las posiciones del paso 0,
θ = 0,5. El tramo del proceso k son las posiciones [N·k/p, N·(k+1)/p) del orden Morton,
las de la partición por conteo. Se suman las interacciones de cada tramo.

balance.csv: entrada,p,inter_proceso0,inter_maximo,proceso_maximo,maximo_sobre_promedio,
espera_p0, con espera_p0 = (máximo − propio) / máximo: la fracción del tiempo del más
cargado que el proceso 0 pasa esperando.

Resultado
---------
  cúmulos   p           4      6      8      12     16
            máx / prom  1,020  1,176  1,152  1,197  1,201
            espera p0   0,012  0,224  0,246  0,328  0,383
  uniforme  máx / prom  1,002  1,016  1,004  1,053  1,080
            espera p0   0,002  0,042  0,005  0,121  0,149

Comparación con lo medido en cúmulos: comunicacion / (recorrido + comunicacion) del
proceso 0 en escalado/<equipo>/mpi/:

  p              4      6      8      12     16
  predicho       0,012  0,224  0,246  0,328  0,383
  pc1-karen      0,024  0,221  0,276  0,321  0,376
  mac-karen      0,071  0,219  0,258  0,375  0,408
  pc2-camila     0,038  0,295  0,327  0,359  0,507

- En cúmulos, con p = 6 un separador de la partición por conteo cae dentro de un cúmulo:
  el proceso 1 recibe 1,18 veces el trabajo promedio y el proceso 0 espera el 22 % del
  tiempo. pc1-karen (sin sobresuscripción hasta p = 16) coincide con la predicción con
  un error de 0,03 en todos los p: el salto es desbalance, no volumen de la LET.
- Por encima de la predicción queda la comunicación propia y, en pc2-camila con p = 16
  (más procesos que hilos) y en mac-karen con p > 6, la sobresuscripción.
- En uniforme el desbalance es pequeño (≤ 1,08), y la comunicación medida con p = 6 en
  pc2-camila (0,22) y mac-karen (0,14) es más que la predicha (0,04): con p igual a los
  núcleos, cualquier otro programa del sistema retrasa a un proceso y los demás lo
  esperan en el colectivo. No se midió.
- La partición ponderada por costo (extensión de v2, no implementada) es justo lo que
  quitaría esta espera: usar las interacciones del paso anterior en vez del conteo.
