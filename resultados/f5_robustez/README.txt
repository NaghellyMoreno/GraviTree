GraviTree · Fase 5, balance de carga y prueba sin conexión
===========================================================

Fecha: 2026-12-09 (hora local -05:00).
Equipo: pc2-camila (resultados/equipos.csv): AMD Ryzen 5 5600X, 6 núcleos y 12 hilos,
en WSL2 (Linux 6.6.87.2-microsoft-standard-WSL2), los 12 hilos visibles.
Commit: 36af804 (main).
Compiladores y bibliotecas: gcc 15.2.0, Open MPI 5.0.10, Python 3.12.16, NumPy 2.5.5,
Numba 0.68.1, mpi4py 4.1.2 (las mismas del escalado de pc2-camila).

Falta: la prueba sin conexión en el portátil y en el Mac, si se presenta en ellos (abajo).


Prueba 1 · Balance de carga
---------------------------

En vez de mirar htop, muestrear_cpu.py lee /proc/stat cada 0,1 s mientras corre cada
versión y guarda la ocupación de cada CPU lógica: es lo mismo que dibuja el monitor,
pero queda en un archivo y se puede resumir.

Entradas (no están en git):
  python tools/genera.py --dist cumulos     -n 200000 --seed 42 --output data/cumulos_200000.txt
  python tools/genera.py --dist concentrado -n 200000 --seed 42 --output data/concentrado_200000.txt
Comandos:
  make secuencial openmp pthreads py
  bash resultados/f5_robustez/bateria.sh resultados/f5_robustez/datos
  python resultados/f5_robustez/analizar.py resultados/f5_robustez/datos \
      resultados/f5_robustez/figuras > resultados/f5_robustez/resumen_cpu.txt

p = 6 (los núcleos) en todas; además v3 con p = 12 (los hilos). v1 y v2, 30 pasos; las
de C, 60. --timing en cada corrida, para el tiempo por fase. Sin --energy.

resumen_cpu.txt (CPU ocupadas = suma de la ocupación de las 12 CPU en cada muestra,
solo mientras corre el programa; %<p = muestras con algún hilo parado, menos de p − 0,5
CPU ocupadas; recorrido y comunicacion en segundos por paso, sin el paso 0):

                       cúmulos                          concentrado
                  s     media  p10   %<p  recorrido  s     media  p10   %<p  recorrido
  v3 dynamic p6   30,2  6,20   6,00   0   0,482      36,6  6,16   6,00   0   0,589
  v3 static  p6   35,2  5,46   3,34  30   0,564      41,3  5,44   3,11  29   0,665
  v4         p6   30,6  6,00   5,39  13   0,475      37,2  5,97   5,34  13   0,583
  v1         p6   40,6  5,77   4,36  14   1,210      48,0  5,65   3,76  16   1,438
  v2         p6   49,5  6,09   6,00   1   1,124      57,8  6,14   6,00   1   1,320
  v3 dynamic p12  28,5 12,00  12,00   0   0,440      30,1 12,00  12,00   0   0,473
  v3 static  p12  24,5 11,82  11,40  11   0,387      28,8 11,78  11,44  10   0,457

Figuras: figuras/historial_cpu_<dist>.png (una franja por corrida, una fila por CPU
lógica, verde = ocupada; es la vista «Historial de la CPU» del monitor) y
figuras/static_vs_dynamic_<dist>.png (CPU ocupadas en 6 s del medio de la corrida).

Lo que se vio
- v3 static frente a dynamic (p = 6): es el contraste esperado. Con static, en cada paso
  algunos hilos terminan su tramo antes que otros y se quedan parados: dientes de
  sierra que bajan a 2-4 CPU, el 29-30 % del tiempo con algún hilo parado. Con dynamic,
  las 6 CPU llenas todo el tiempo (0 %). El recorrido tarda 17 % más con static en
  cúmulos y 13 % más en concentrado; la corrida, 5 s más.
- v4 y v1 (p = 6): los 6 núcleos llenos durante el recorrido. Hay bajas breves (p10 de
  5,4 en v4 y de 3,8-4,4 en v1), no dientes de sierra; probablemente son las fases que
  no reparten (en v1 el proceso principal ordena y construye el árbol solo), no se
  comprobó.
- v2 MPI (p = 6): los 6 procesos al 100 % todo el tiempo, aunque la partición por conteo
  está desbalanceada: Open MPI espera en los colectivos haciendo polling (revisa en un
  ciclo si ya llegaron los datos), así que el proceso que espera gasta CPU igual. El
  desbalance no se ve en el monitor, se ve en la fase comunicacion del proceso 0:
  comunicacion / (recorrido + comunicacion) = 0,23 en cúmulos y 0,24 en concentrado,
  como predice medicion_balance_mpi/ para cúmulos con p = 6 (0,224).
- p = 12 (todos los hilos): con dynamic, 12 CPU llenas; con static vuelven las bajas
  (10-11 %), pero static tarda menos que dynamic (0,387 frente a 0,440 s por paso en
  cúmulos). Con 2 hilos por núcleo el reparto ya no es lo único que decide; no se
  investigó por qué.
- Los hilos cambian de CPU lógica durante la corrida (en la figura, las franjas
  saltan de fila): con p = 6 se ocupan entre 8 y 12 CPU distintas a lo largo de la
  corrida.

Error en el comando de v2 de la guía
- La guía de la fase 5 decía «mpirun -n 6 build/py/gravitree_mpi ... -p 6». Pero
  build/py/gravitree_mpi ya hace «mpirun -n p» por dentro (docs/ALGORITMO.md, v2;
  README.md): así se lanzan 6 copias de mpirun con 6 procesos cada una, 36 procesos.
  Esa corrida (datos/v2doble_*.cpu.csv) ocupó las 12 CPU y tardó 235 s en cúmulos y
  275 s en concentrado, en vez de 49 y 58 s. Su CSV de tiempos salió mezclado (las 6
  copias escriben el mismo archivo) y no se guardó. Lo correcto es:
    build/py/gravitree_mpi --input $D --steps 30 -p 6


Prueba 2 · Sin conexión
-----------------------

En vez de apagar la red de Windows, la prueba corre en un espacio de red aislado de
Linux (unshare): solo existe la interfaz local, no hay DNS y cualquier conexión da
«Network is unreachable». Para no borrar build/ de la carpeta de trabajo, corre sobre un
clon limpio del repo (git clone local, sin build/), así que make test compila todo
desde cero. Comando en sin_red.sh; salida en sin_red.log.

Resultado
- make test: 475 pruebas de Python pasan, y las de C, v3 y v4 también (3 min 40 s).
  Las de web/js se omiten porque este equipo no tiene node.
- Secuencial con --dump-acc y verifica.py (θ = 0,5, ε = 0,01): PASA, error relativo
  mediano 3,9·10⁻³.
- OpenMP, pthreads, multiprocessing y MPI con p = 4 y el golden: terminan con código 0.
- make web: arma web/resultados/datos.js con 253 CSV.
- Las dos páginas (web/index.html y web/resultados.html), abiertas en Edge con todo el
  tráfico de red bloqueado (--proxy-server a un puerto cerrado y sin DNS): se ven
  completas, con logo, gráficas y tablas (figuras/web_sin_red_*.png). No cargan nada
  de internet: en web/ no hay ningún http:// ni https:// más que el espacio de nombres
  de los SVG, que el navegador no descarga.
- Detalle de la prueba: con unshare -rn se es root dentro, y Open MPI se niega a correr
  como root (las 40 pruebas de v2 fallaron por eso en un primer intento). Un segundo
  unshare con --map-user devuelve el usuario normal y todo pasa.
- v5 necesita Colab y no corre sin red. Lo que se presenta sin red es el cuaderno
  ejecutado: cuda/GraviTree_CUDA.ipynb tiene salida en 41 de sus 42 celdas de código,
  sin errores; la que no tiene es una compilación con nvcc, que no imprime nada si
  compila sin advertencias.

Visto de paso
- web/resultados.html muestra un recuadro «Avisos de los datos» con los seis
  verificacion_*.csv: make web los copia porque están en resultados/*.csv, pero no
  tienen las columnas de tiempos. No afecta las gráficas.
