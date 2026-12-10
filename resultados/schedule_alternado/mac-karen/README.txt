GraviTree · v3 (OpenMP), --schedule static frente a dynamic en mac-karen
=========================================================================

Fecha: 2026-12-10, hora local -05:00. Commit 171b605. Equipo y compiladores: los de
resultados/escalado/mac-karen/README.txt. Protocolo de la fase 6: uniforme y cúmulos,
N = 200 000, semilla 42, θ = 0,5, 10 pasos, sin --energy, p ∈ {1, 2, 4, 6, 8, 12, 16},
--chunk 64 (por defecto), total de los pasos 1 a 10.

Tres corridas, en este orden
----------------------------
1. resultados/schedule_static/ (unos 7 min): medir_escalado.py con --schedule static.
     python tools/medir_escalado.py openmp build/omp/gravitree_openmp --equipo mac-karen \
         --opciones "--schedule static" --carpeta resultados/schedule_static
2. resultados/schedule_dynamic/ (justo después, unos 6 min): lo mismo con dynamic.
   Cada carpeta lleva una copia de resultados/equipos.csv, que --carpeta exige.
3. resultados/schedule_alternado/ (unos 15 min): alternar.py corre static y dynamic
   seguidos en cada (repetición, distribución, p) e invierte el orden en cada repetición.
     python resultados/schedule_alternado/alternar.py --equipo mac-karen \
         | tee resultados/schedule_alternado/mac-karen/alternar.log
   alternar.py escribe en resultados/schedule_alternado/<equipo>/ (aquí). Se corrió con
   mac-karen escrito en el código; después se le agregó --equipo. Archivos: alternar.log (salida y resumen), totales.csv (una fila por corrida) y
   corridas/ (el --timing de las 84 corridas).

Por qué la tercera
------------------
Entre la 1 y la 2 el equipo cambió: con p = 1, donde el schedule no influye, dynamic tardó
un 9 % más que static en cúmulos (25,16 frente a 22,91 s), y la corrida de make bench del
mismo día había dado 22,46 s. Esa deriva (hasta 12 %) es mayor que el efecto que se busca,
así que las corridas 1 y 2 no sirven para comparar tiempos; solo el speedup de cada una
frente a su propio p = 1. La batería estaba cargando (46 %); no hubo aviso térmico.

Resultado de la corrida alternada (mediana de 3; st/dy = static / dynamic)
---------------------------------------------------------------------------
- Con p = 1 st/dy va de 0,97 a 1,04 entre repeticiones: ese es el ruido (±3 %).
- Con p ≤ 4, empate (0,99 a 1,01).
- Con p ≥ 6, dynamic apenas mejor en los 8 casos: st/dy de 1,01 a 1,04, speedup 0,06 a
  0,16 mayor (cúmulos p = 6: 3,33 frente a 3,23; uniforme p = 12: 3,01 frente a 2,85).
  Es consistente, pero del tamaño del ruido.

Explicación probable (no comprobada todavía): el bucle de aceleraciones usa
schedule(runtime) con chunk 64 (c/src/versiones/v3_openmp.c), así que static es
«static, 64»: los 3125 trozos se reparten por turnos y cada hilo recibe unos 520 trozos
de todo el espacio, densos y vacíos. Para comprobarlo: barrer --chunk hasta N/p.
En pc2-camila (resultados/f5_robustez/) static tardó 13-17 % más con p = 6, en una sola
corrida y sin alternar.
