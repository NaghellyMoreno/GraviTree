GraviTree · v3 (OpenMP), --schedule static frente a dynamic en pc2-camila
==========================================================================

Fecha: 2026-12-10, de las 12:04 a las 12:14 (hora local -05:00). Commit a97d2b6.
Equipo: pc2-camila (resultados/equipos.csv), AMD Ryzen 5 5600X, 6 núcleos y 12 hilos, en
WSL2. gcc 15.2.0.
Solo la corrida 3 del README de mac-karen (alternar.py); las corridas 1 y 2 (static y
dynamic por separado) no se repitieron, porque en mac-karen no sirvieron para comparar.

Comando (desde la raíz, con el entorno gravitree)
-------------------------------------------------
  python resultados/schedule_alternado/alternar.py --equipo pc2-camila \
      | tee resultados/schedule_alternado/pc2-camila/alternar.log

Uniforme y cúmulos, N = 200 000, θ = 0,5, 10 pasos, --chunk 64, p ∈ {1, 2, 4, 6, 8, 12,
16}, 3 repeticiones; en cada caso static y dynamic seguidos, con el orden invertido en
cada repetición. Archivos: alternar.log (salida y resumen), totales.csv y corridas/ (el
--timing de las 84 corridas). Ninguna falló.

Resultado (mediana de 3; st/dy = static / dynamic)
--------------------------------------------------
  p      uniforme st/dy   cúmulos st/dy   speedup dynamic / static (cúmulos)
  1      0,996            0,989           1,00 / 1,00
  2      0,993            0,977           1,91 / 1,93
  4      0,996            1,081           3,74 / 3,42
  6      1,135            1,190           4,69 / 3,90
  8      1,145            1,108           5,22 / 4,66
  12     1,020            1,005           5,77 / 5,68
  16     1,076            1,078           5,64 / 5,18

- Con p = 1 y 2, empate (el ruido entre repeticiones es de ±3-5 %).
- Con p = 6 y 8, static tarda 11-19 % más, en las 3 repeticiones de los 4 casos.
  Coincide con resultados/medicion_static_dynamic/ (p = 6: 16-17 %).
- Con p = 12 casi empatan (0,5-2 %), y con p = 16 static vuelve a perder 8 %.

Frente a mac-karen
------------------
En mac-karen, dynamic gana apenas (1-4 % con p ≥ 6, del tamaño del ruido); aquí gana
11-19 % con p = 6 y 8. Con trozos de 64 por turnos, el trabajo de cada hilo es casi
igual con los dos schedules (lo confirma el barrido de chunk de mac-karen), así que la
diferencia no viene del trabajo sino de la velocidad de los hilos: en WSL2 los hilos no
avanzan parejo, y static obliga a todos a esperar al más lento, mientras que dynamic le
da menos trozos. Ver resultados/analisis_fase6/pc2-camila/README.txt, sección 1, para
el barrido de chunk en este equipo.
