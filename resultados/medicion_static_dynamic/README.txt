GraviTree · Fase 6, static frente a dynamic en v3, con repeticiones
===================================================================

Fecha: 2026-12-09, en la tarde (hora local -05:00).
Equipo: pc2-camila (resultados/equipos.csv), AMD Ryzen 5 5600X, 6 núcleos y 12 hilos, en
WSL2; los dos hilos de cada núcleo son las CPU 2k y 2k + 1 (lscpu -e). gcc 15.2.0.
Commit: 171b605; build/omp/gravitree_openmp al día con make openmp.

Pregunta
--------
En la fase 5 (resultados/f5_robustez/README.txt), con p = 12, static pareció más rápido
que dynamic: 0,387 frente a 0,440 s por paso en cúmulos, en una sola corrida. ¿Se repite?
¿Por qué?

Un detalle de v3 que cambia la pregunta
---------------------------------------
--schedule static con el --chunk por defecto queda como schedule(static, 64) (fijar_schedule
en c/src/versiones/v3_openmp.c). OpenMP reparte esos trozos por turnos: el hilo t recibe
los trozos t, t + p, t + 2p… por todo el orden Morton, así que el trabajo de cada hilo es
casi igual. Para repartir en bloques contiguos (un trozo por hilo) hay que pasar
--chunk = ⌈N/p⌉: 33 334 con p = 6 y 16 667 con p = 12. Se midieron las dos.

Medición 1 · medir.sh (100 corridas)
------------------------------------
N = 200 000, θ = 0,5, 10 pasos, sin --energy, con --timing. Cúmulos y concentrado, p = 6
(los núcleos) y 12 (los hilos), cinco variantes:

  dyn64       --schedule dynamic --chunk 64       (el valor por defecto)
  dyn512      --schedule dynamic --chunk 512
  dyn2048     --schedule dynamic --chunk 2048
  sta64       --schedule static  --chunk 64       (por turnos)
  stabloque   --schedule static  --chunk ⌈N/p⌉    (bloques contiguos)

5 repeticiones intercaladas: todas las combinaciones y después la siguiente repetición.
Desde la raíz del repo, con data/cumulos_200000.txt y data/concentrado_200000.txt
(tools/genera.py --dist <dist> -n 200000 --seed 42):

  bash resultados/medicion_static_dynamic/medir.sh <carpeta>
  python3 resultados/medicion_static_dynamic/resumir.py <carpeta>

Archivos: datos/t/<dist>_p<p>_<variante>_r<rep>.csv (el --timing de cada corrida),
datos/corridas.csv (el tiempo de pared) y resumen.txt (la salida de resumir.py).

Recorrido de los pasos 1 a 10, mediana de 5; en la primera fila, en segundos, y en las
demás, la razón frente a dyn64 con el mismo p:

  Variante    cúmulos p = 6   cúmulos p = 12   concentrado p = 6   concentrado p = 12
  dyn64       5,055 s         3,708 s          5,443 s             3,900 s
  dyn512      1,016           1,002            1,018               1,027
  dyn2048     0,960           1,023            0,973               1,061
  sta64       1,174           1,018            1,160               1,062
  stabloque   1,175           1,122            1,150               1,125

Medición 2 · fijar.sh (30 corridas)
-----------------------------------
Cúmulos, p = 6: ¿static pierde porque dos hilos caen en el mismo núcleo? Hilos libres
frente a fijados uno por núcleo físico (OMP_PLACES=cores OMP_PROC_BIND=spread; con
OMP_DISPLAY_AFFINITY=true se ve cada hilo en las CPU 2k y 2k + 1 de un núcleo distinto).
dyn64, sta64 y stabloque, 5 repeticiones intercaladas:

  bash resultados/medicion_static_dynamic/fijar.sh <carpeta>

Archivos: datos_fijado/<libre|nucleos>_<variante>_r<rep>.csv y resumen_fijado.txt.

  Variante    libres            fijados a núcleos
  dyn64       5,044 s (1,000)   5,050 s (1,000)
  sta64       1,193             1,174
  stabloque   1,182             1,203

Conclusiones
------------
1. Lo de la fase 5 no se repite. Con 5 repeticiones y p = 12, static (sta64) es entre un
   2 y un 6 % más lento que dynamic. La corrida rara de la fase 5 fue la de dynamic
   (0,440 s por paso; aquí, 0,371).
2. Con hilos virtuales, static pierde mucho menos: del 16-17 % con p = 6 al 2-6 % con
   p = 12. Cuando un hilo termina antes, el otro hilo de su núcleo se queda con el núcleo
   entero.
3. Con p = 6, static pierde aunque el trabajo esté parejo: por turnos (sta64) es tan
   lento como en bloques. La espera viene de que los hilos avanzan a velocidades
   distintas, no de que unos tengan más trabajo; fijar los hilos dentro de Linux no lo
   arregla. Hipótesis sin probar: en WSL2, Hyper-V decide en qué procesador real corre
   cada CPU virtual y puede juntar dos hilos en un mismo núcleo físico; con p = 12 todos
   los núcleos tienen dos y van parejos. Se probaría en Linux nativo (pc1-karen).
4. Los bloques contiguos con p = 6 en cúmulos (1,175) coinciden con el desbalance de la
   partición por conteo de MPI con p = 6 (1,176, resultados/medicion_balance_mpi/): es la
   misma partición en tramos de la curva Morton. Con p = 12 se predice 1,20 y se mide
   1,12: otra vez los hilos virtuales amortiguan la espera.
5. El trozo de 64 por defecto está bien: con 512 o 2048 el recorrido cambia a lo sumo un
   6 %.
