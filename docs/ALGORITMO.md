# GraviTree · Algoritmo y contrato común

Fuente de verdad de las 5 versiones. Todo prompt a la IA adjunta este archivo. Si algo de aquí cambia, cambia en todas las versiones a la vez.

**Equivalencia de nombres:** `base_c` = `c/src/dominio/` + `c/src/versiones/secuencial.c`; `base_python` = `python/gravitree/dominio/` + `python/gravitree/versiones/secuencial.py`.

## Contrato común de las 5 versiones

Si las 5 versiones leen y escriben lo mismo, un solo script verifica todas y uno solo grafica todas.

**Entrada.** Archivo de texto con N filas y 7 columnas separadas por espacios: `x y z vx vy vz m`. Las líneas que empiezan con `#` son comentarios. Todo en doble precisión. La única excepción es v5 CUDA, con el kernel de fuerzas en precisión mixta: dx = p − x_i y la acumulación de aceleraciones en double; |d|², la raíz, la división y f·dx en float (ver «Verificación»).

**Condiciones iniciales.** Las genera `tools/genera.py` (`--dist`, `-n`, `--seed`, `--output`), con semilla 42 por defecto, G = 1 y masa total 1 (cada partícula pesa 1/N):

| `--dist` | Posiciones | Velocidades |
| --- | --- | --- |
| `uniforme` | uniformes en el **cubo unitario [0, 1)³**, como dice el enunciado | en reposo |
| `cumulos` | dos esferas de Plummer (radio de escala 0,1) centradas en x = −0,6 y x = +0,6 | ±0,3 en x, una hacia la otra |
| `concentrado` | una esfera de Plummer compacta (radio de escala 0,05) en el origen | en reposo |

**Nota:** `cumulos` y `concentrado` están centrados en el origen y pueden tener coordenadas negativas. El dominio no asume el cubo unitario: `caja_raiz` se ajusta a los datos en cada paso.

En Plummer se descarta el 1 % exterior de la masa. El archivo golden es `tests/golden/ic_2000.txt`, generado con `python tools/genera.py --dist uniforme -n 2000 --seed 42 --output tests/golden/ic_2000.txt`. Si cambia `genera.py`, se regenera con ese mismo comando.

**Parámetros**, con los mismos nombres en todas las versiones:

| Parámetro | Por defecto | Para qué |
| --- | --- | --- |
| `--input` | obligatorio | archivo de condiciones iniciales |
| `--steps` | 100 | pasos de tiempo |
| `--dt` | 0.001 | paso de tiempo; debe cumplir dt ≤ ¼·√(ε³/(G·M)) (ver «Verificación»), y el valor por defecto solo sirve para distribuciones poco densas como el golden |
| `--eps` | 0.01 | suavizado ε |
| `--theta` | 0.5 | criterio de apertura; 0 = suma directa |
| `-p` | 1 | procesos o hilos (en MPI lo da `mpirun -n`) |
| `--dump-acc` | ninguno | guarda las aceleraciones del paso 0 para verificar |
| `--energy` | ninguno | CSV con la energía de cada paso |
| `--timing` | ninguno | CSV de tiempos por fase |
| `--equipo` | ninguno | etiqueta del computador (`pc1-karen`, `pc2-camila`…) |

**Parámetros propios de cada versión**, con sus valores por defecto:

| Opción | Versión | Valores | Por defecto |
| --- | --- | --- | --- |
| `--estrategia` | v1 multiprocessing | `compartida`, `local`, `mensajes` | `compartida` (elegida con las mediciones de «Plan de paralelización de v1») |
| `--particion` | v2 MPI | `conteo`, `costo` | `conteo` (pasa a `costo` cuando exista) |
| `--medir-bytes` | v2 MPI | solo sin valor; otro valor (`0`, `no`…) es inválido | no mide |
| `--schedule` | v3 OpenMP | `static`, `dynamic` | `dynamic` |
| `--chunk` | v3 OpenMP y v4 pthreads | entero > 0 | `64` |
| `--medir-reserva` | v3 OpenMP y v4 pthreads | solo sin valor; otro valor (`0`, `no`…) es inválido | no mide |
| `--block` | v5 CUDA | hilos por bloque | `128` |
| `--ordenar` / `--no-ordenar` | v5 CUDA | solo sin valor; otro valor, o las dos juntas, es inválido | ordena; `--no-ordenar` lo desactiva solo en el recorrido |

- **Cómo se leen.** La línea de comandos guarda toda opción que no sea común como un par `clave=valor`: `--clave valor` o `--clave=valor`, con la clave sin guiones. Una opción sin valor, como `--no-ordenar`, se guarda con valor `"1"`. Caben como máximo 16; con más, el programa termina con un error.
- Cada versión lee sus opciones solo con `param_extra(par, clave, por_defecto)`, que devuelve el texto del valor o `por_defecto` si la opción no se pasó (detalle en `docs/ARQUITECTURA.md`). Si una opción se repite, gana la última. El `por_defecto` que pasa cada versión es el de la tabla anterior.
- **`--medir-reserva`** mide la fracción serial de la construcción (`arbol_reservar_nivel`, ver `arbol`). Solo acepta la forma sin valor, que `cli` guarda como `"1"`: con cualquier otro valor (`--medir-reserva 0`) el programa termina con código 2, igual que con un `--schedule` inválido. Con la opción, la versión acumula en su estado privado, con `medicion_reloj` antes y después, el tiempo de `arbol_reservar_nivel` y el de todo `construir_arbol`. Al cerrar imprime una línea en stderr: `reserva_nivel,<segundos>,construccion,<segundos>,fraccion,<reserva/construccion>`, con lo acumulado en todos los pasos (también el paso 0). No es una fase del contrato: el CSV de tiempos sigue con sus 5 fases y `medicion_sumar` sigue siendo solo para la comunicación interna. Sin la opción no se lee el reloj, así que las corridas normales no pagan nada.
- **`--medir-bytes`** (v2) es la evidencia de que v2 no replica el árbol. Solo acepta la forma sin valor, como `--medir-reserva`; con otro valor, código 2. Con la opción, cada proceso acumula en su estado privado los bytes que recibe y, al cerrar, imprime su propia línea en stderr, con `flush` y sin comunicarse: `<proceso>,medir_bytes,n_local,<n>,bytes_let,<b>,bytes_arboles_remotos,<B>,razon,<b/B>,bytes_migracion,<m>`, con lo acumulado en todos los pasos (también el paso 0). Detalle en «Plan de paralelización de v2». Tampoco es una fase del contrato, y sin la opción no se cuenta nada.
- **`--no-ordenar`** (v5) cambia solo qué partícula calcula cada hilo del recorrido, la asignación de partículas a warps. Las partículas y el árbol siguen en orden Morton, porque el octree lo necesita: cada celda es un rango contiguo `[inicio, inicio + cuenta)`. Lo que cambia es que el hilo t del recorrido calcula la partícula de la fila t del archivo, la que está en la posición k con `perm[k] = t`. `ordenar` calcula esa inversa de `perm` en la GPU. Los hilos de un warp quedan dispersos en el espacio; así se aísla la asignación a warps, que es lo que pide el enunciado. Con `--no-ordenar` cambian dos cosas: la divergencia (hilos vecinos recorren caminos distintos del árbol) y el acceso a memoria (cada hilo lee las posiciones de su partícula, la k con `perm[k] = t`, dispersas en el arreglo). El tiempo mide las dos juntas; para separarlas, en la fase 6 se reportan también las interacciones por warp (el máximo frente a la media), que dependen solo de la divergencia. La medición se hace con N = 200 000: con el golden (N = 2000) hay unos 63 warps, que no llenan la GPU. Resultado en la T4 (`resultados/medicion_v5/README.txt`): con `--no-ordenar` el recorrido tarda de 3,5 a 7,0 veces más según la distribución, y las interacciones por warp solo explicarían 1,17 a 1,19 veces. En orden Morton los warps pierden el 5-12 % del trabajo por divergencia. Cada partícula hace el mismo recorrido, así que las aceleraciones, las interacciones y la energía salen iguales bit a bit. Por diseño, la opción solo cambia el trabajo del `recorrido` y agrega a `orden` el cálculo de la inversa, que con el golden no se nota (`orden` ×0,99). Con N = 200 000 también suben `orden` (×1,3-1,5) y `construccion` (×1,3-1,9), porque **el reloj del SM baja**: con `--no-ordenar` corre al 35-63 % del reloj del orden Morton, a la misma temperatura (registrado con `nvidia-smi` en la misma corrida; lo más probable es el límite de potencia de 70 W de la T4, pero la potencia no se registró). Por eso el efecto de la asignación en el recorrido queda entre dos cotas: ×3,5-7,0 sin corregir y ×1,2-4,4 corregido por el reloj de cada corrida. En cúmulos la cota inferior (×1,24) es casi lo que predice la divergencia; en uniforme, aun corregido, el recorrido tarda 4,4 veces más: ahí pesa el acceso disperso a memoria. Como `--medir-reserva`, las dos opciones solo aceptan la forma sin valor. Son claves distintas, así que «gana la última» no se puede aplicar: pasarlas juntas termina con código 2.
- **`-p`** es la única fuente del número de hilos o procesos. En MPI lo da el tamaño del comunicador (`mpirun -n`): `-p` tiene que coincidir con él, y si no coincide el programa termina con código 2 (el CSV de tiempos escribe `par.p`, así que una `p` distinta lo dejaría mal).

**Salidas.**

- `--dump-acc`: binario de N×3 `float64` con las aceleraciones **en el orden original del archivo**, no en el orden Morton. Este detalle evita el error más común al verificar.
  - **Formato exacto.** Fila por fila: `ax, ay, az` de la fila 0 del archivo, después los de la fila 1, y así hasta la N − 1. Orden de bytes nativo (little-endian en x86-64 y en Apple Silicon), **sin cabecera**. El archivo mide exactamente N·3·8 bytes. Se lee con `np.fromfile(ruta, dtype=np.float64).reshape(-1, 3)`.
  - La fila `perm[k]` recibe `(ax[k], ay[k], az[k])`.
- Los CSV se escriben sin comillas ni espacios, con los reales en `%.17g` (vuelven al mismo `double` al leerlos). En `--timing`, si no se pasa `--equipo`, ese campo queda vacío (`secuencial,,2000,…`). En `--energy`, `total` es siempre `cinetica + potencial`.
- `--energy`: CSV `paso,cinetica,potencial,total`.
- `--timing`: CSV `version,equipo,N,p,theta,paso,fase,segundos`, con las fases `orden` (Morton y ordenamiento), `construccion`, `recorrido`, `integracion` y `comunicacion` (vacía cuando no aplica).

**Verificación: `tools/verifica.py`.** Decide si una versión es correcta a partir de sus salidas, sin importar en qué lenguaje esté:

```bash
python tools/verifica.py --input IC --acc ACC.bin --eps 0.01 --theta 0.5 [--energy ENERGIA.csv] [--float]
```

- Referencia: suma directa O(N²) en NumPy con el núcleo de `fuerzas` (salta `j == i` y no suma si `|d|² + ε² = 0`), por bloques de filas de a lo sumo 64 MiB. Con N = 2000 tarda 0,3 s; con N = 20 000, unos 20 s.
- Error relativo por partícula `|a − a_ref| / |a_ref|`; reporta la mediana, el percentil 99 y el máximo.
- Umbrales (`PLAN_DESARROLLO.md`, sección 8, con su porqué): con θ = 0, máximo < 10⁻¹⁰ (< 10⁻⁵ con `--float`, para CUDA, por su kernel de fuerzas en precisión mixta: dx = p − x_i y la acumulación de aceleraciones en double; |d|², la raíz, la división y f·dx en float; la elección está medida en `PLAN_DESARROLLO.md`, sección 8). Con θ > 0, la mediana tiene un límite según θ, porque el error aceptable crece con θ: < 10⁻² hasta θ = 0,5, < 2·10⁻² hasta 0,7 y < 5·10⁻² hasta 1; con θ > 1 es informativa. El límite que se aplica sale impreso en la fila de la mediana. Con `--energy`, `max_t |E_t − E_0| / |E_0| < 10⁻³` sobre la columna `total`.
- **Paso de tiempo.** dt ≤ ¼·√(ε³/(G·M)), con M la masa total: √(ε³/(G·M)) es la escala de tiempo de un encuentro suavizado. Con G = M = 1 y ε = 0,01, dt ≤ 2,5·10⁻⁴. El dt por defecto (10⁻³) es 4 veces ese límite y solo sirve para distribuciones poco densas como el golden. La regla vale también para la distribución de la demostración.
- **Cuándo la energía es un criterio.** (a) En el golden con 0 < θ ≤ 0,7 y los valores por defecto. (b) En cualquier distribución con θ = 0 y dt según la regla, con el mismo tiempo total (0,1: 400 pasos de 2,5·10⁻⁴). (c) Con θ > 0 en cúmulos y concentrado es informativa, porque mide el error de `potencial_bh`, que cambia al moverse las partículas y no baja con dt.
- **Comparación con la secuencial** (v1, v3 y v4, que usan el mismo árbol global; v2 y v5 tienen su propio criterio en `PLAN_DESARROLLO.md`, sección 8). Se comparan las aceleraciones del paso 0 partícula por partícula, `|a_i − sec_i| / |sec_i|`, y la energía de cada paso. Con θ = 0, o con p = 1, tienen que ser iguales bit a bit. Con θ > 0 y p > 1, el criterio es el p99 de esa diferencia < 10⁻¹⁰; el máximo, cuántas partículas pasan de 10⁻¹⁰ y la diferencia de energía se reportan como dato. **Por qué no el máximo:** con p > 1 el centro de masa se suma en otro orden y cambia en ~10⁻¹³. Eso basta para que una celda que está justo en el borde de `lado² < θ²·r²` se abra en una versión y se acepte en la otra, y esa partícula difiere en el orden del error de Barnes-Hut (~10⁻³) sin que haya un error. Con N grande eso le pasa a algunas partículas, nunca al 1 %. TOL_SUMAS = 10⁻¹² de las pruebas de C de v3 y v4 no cambia.
- Código de salida: 0 si todo pasa, 1 si algo falla y 2 si un archivo no sirve (por ejemplo, un `--dump-acc` que no mide N·3·8 bytes: el mensaje dice cuántos esperaba y cuántos encontró).
- Pruebas: `tests/python/test_verifica.py` (V1 a V13; V8 a V12, una por fila de la tabla de límites, y V13, los bordes de cada tramo).
- **Matriz de la fase 5: `tools/matriz_verificacion.sh VERSION BINARIO [-p "1 2 4 6 12"] [-v "OPCIONES"]… [-r REF] [-f]`.** Corre una versión con las tres distribuciones (N = 2000, semilla 42), θ ∈ {0; 0,3; 0,5; 0,7}, los p de `-p` y cada variante de `-v` (por ejemplo `-v "--schedule static" -v "--schedule dynamic"` en v3). Aplica los criterios anteriores (θ = 0 con dt según la regla) y, si la versión no es la referencia (por defecto la secuencial), la compara con ella. Escribe `resultados/verificacion_VERSION.csv` (`version,distribucion,theta,p,variante,dt,pasos,criterio,valor,limite,resultado`, con resultado `pasa`, `falla` o `informativo`) y termina con código 1 si alguna fila falla. Con `-f` (CUDA, por su precisión mixta), `verifica.py` va con `--float` y la comparación con la referencia es, en todos los casos, el p99 < 10⁻⁵ (criterio de v5 en `PLAN_DESARROLLO.md`, sección 8).
- **Escalado de la fase 6: `tools/medir_escalado.py VERSION BINARIO --equipo ETIQUETA [-p "1 2 4 6 8 12 16"] [-n 200000] [-d uniforme -d cumulos] [--reps 3] [--opciones "..."] [--carpeta resultados] [--datos data]`.** Mide una versión con el protocolo de la sección 4 del informe: θ = 0,5, 10 pasos, sin `--energy`, semilla 42 (`genera.py` crea `DATOS/<dist>_<N>.txt` si falta) y las opciones propias de `--opciones` (por defecto, las de la versión).
  - `VERSION` es el prefijo que entienden `tools/graficas.py` y la web: `base_c`, `base_python`, `multiprocessing`, `mpi`, `openmp` o `pthreads` (CUDA se mide en el cuaderno). Las dos `base_` solo corren con p = 1; las demás, por defecto con p ∈ {1, 2, 4, 6, 8, 12 y 16}.
  - Corre todas las combinaciones (distribución, p) una vez y luego repite: así una deriva del equipo (temperatura, otra carga) afecta a todos los p por igual.
  - Guarda cada repetición en `CARPETA/escalado/<equipo>/<VERSION>/repeticiones/<VERSION>_<dist>_<N>_p<p>_r<rep>.csv` y copia la mediana (la de `statistics.median_low` del total de los pasos 1 a 10) a `CARPETA/escalado/<equipo>/<VERSION>/<VERSION>_<equipo>_<dist>_<N>_p<p>.csv`, el único archivo de ese caso que leen las gráficas y la web (si hubiera varios archivos de un caso, los promediarían). Así cada equipo tiene una carpeta y, dentro, una por versión.
  - Qué leen `tools/graficas.py` y `tools/web_datos.py` de una carpeta: sus `*.csv` (como `equipos.csv`) y los de `escalado/<equipo>/<version>/`. Nunca los de `repeticiones/` ni los de otras subcarpetas (`medicion_v1/`, `medicion_v5/`…). `web_datos.py` tampoco empaqueta los `verificacion_<version>.csv` de `matriz_verificacion.sh`: no son tiempos, y la página los mostraría como avisos de columnas faltantes.
  - `ETIQUETA` tiene que estar en `CARPETA/equipos.csv` (con `tools/equipo.py`), para que las gráficas marquen los núcleos y los hilos. No puede tener las palabras `c`, `py`, `python`, ni una distribución, porque de las palabras del nombre del archivo salen la base secuencial y la distribución.
  - Imprime, por caso, la mediana, el mínimo y el máximo del total y el speedup frente a su p = 1.
  - Código de salida: 0; 1 si una corrida falla (imprime su stderr y no copia nada de ese caso); 2 si un argumento no sirve.
  - `make bench EQUIPO=<etiqueta>` corre `BENCH_VERSIONES` (por defecto las seis) con `BENCH_N`, `BENCH_P` y `BENCH_REPS`, después de compilar con `make secuencial openmp pthreads py`.
  - Pruebas: `tests/python/test_medir_escalado.py`.

**Comportamiento.** Leapfrog *kick–drift–kick*. Las aceleraciones del paso 0 se calculan antes del primer *kick*. La caja raíz se ajusta a los datos en cada paso, no al cubo unitario.

**Qué mide cada fase de `--timing`.** `simulacion` orquesta el paso y cronometra cada llamada al puerto `Motor` por separado (ver `docs/ARQUITECTURA.md`):

| Llamada al `Motor` | Fase en el CSV |
| --- | --- |
| `ordenar` (Morton + orden; en MPI, además redistribución) | `orden` |
| `construir_arbol` (en MPI, además el intercambio del árbol esencial y el árbol combinado) | `construccion` |
| `aceleraciones` | `recorrido` |
| `kick` y `drift` (se suman) | `integracion` |
| `reunir` (MPI y CUDA) y toda comunicación interna registrada con `medicion_sumar` | `comunicacion` |

- **Comunicación interna.** Si una versión se comunica dentro de una llamada, registra ese tiempo con `medicion_sumar(fase, segundos)`; en MPI son las llamadas MPI de `ordenar` y de `construir_arbol` (`Allreduce`, `Allgather`, `Alltoall` y `Alltoallv`), y en CUDA, la subida de las partículas a la GPU en el primer `ordenar`. `simulacion` lo resta de la fase que lo contiene. Así `comunicacion` es toda la comunicación de MPI y todo el PCIe de CUDA, y `orden`, `construccion` y `recorrido` son solo cálculo.
- **CUDA: los datos viven en la GPU.** Se suben una vez y `reunir` los baja antes de `--dump-acc`, antes de cada fila de `--energy` y al final; dentro de un paso no se copia nada. Como un lanzamiento de kernel vuelve antes de que la GPU termine, cada función del `Motor` espera a la GPU antes de volver, para que el reloj de `simulacion` mida la fase correcta. Espera con dos marcas `cudaEvent` alrededor de su trabajo, que dan además el tiempo de la fase en la GPU. Con `--timing`, al cerrar escribe en stderr una línea `cuda: cudaEvent por fase (s): orden=… construccion=… recorrido=… integracion=…` con los totales de la simulación; no puede pasar de la suma de esa fase en el CSV, y la diferencia es lo que cuesta lanzar los kernels y esperar.
- **La energía no se cronometra.** El cálculo de la energía de `--energy` y el `reunir` que necesita no entran en ninguna fase, y tampoco el `--dump-acc` del paso 0. Las mediciones de escalado se corren **sin `--energy`**.

## El algoritmo base

La base se escribe **dos veces con los mismos nombres y la misma estructura**: en Python con Numba (`base_python/`), que usan multiprocessing y MPI, y en C (`base_c/`), que usan OpenMP y pthreads y que se traduce a CUDA. La clave de diseño: **toda función de trabajo pesado recibe un rango `[desde, hasta)`**. Paralelizar después es solo repartir rangos, sin reescribir el algoritmo.

**Módulos, en el orden en que se construyen y prueban:**

1. `io` (adaptador, no dominio): `leer_particulas(ruta)` y `guardar_acc(ruta, acc, perm)`, que devuelve las aceleraciones al orden original. En C, `acc` y `perm` van dentro de `Particulas`; los CSV de `--timing` y `--energy` viven en `tiempos_csv.c` y se declaran en `io.h`. En Python: `adaptadores/io_texto.py` y `adaptadores/tiempos_csv.py`.

   | Función | C (`c/include/gravitree/io.h`) | Python |
   | --- | --- | --- |
   | Lectura | `int leer_particulas(const char *ruta, Particulas *ps)` | `leer_particulas(ruta) -> Particulas`; si falla, lanza `ErrorIO` con el código en `codigo` |
   | Volcado de `--dump-acc` | `int guardar_acc(const char *ruta, const Particulas *ps)` | `guardar_acc(ruta, acc, perm) -> int` |
   | CSV de tiempos | `int tiempos_abrir(ArchivoCsv *csv, const char *ruta)`, `int tiempos_escribir(ArchivoCsv *csv, const char *version, const char *equipo, int n, int p, double theta, int paso, const char *fase, double segundos)`, `int tiempos_cerrar(ArchivoCsv *csv)` | `tiempos_abrir(csv, ruta)`, `tiempos_escribir(csv, version, equipo, n, p, theta, paso, fase, segundos)`, `tiempos_cerrar(csv)`, con `csv = ArchivoCsv()`; devuelven el código |
   | CSV de energía | `int energia_abrir(ArchivoCsv *csv, const char *ruta)`, `int energia_escribir(ArchivoCsv *csv, int paso, double cinetica, double potencial)`, `int energia_cerrar(ArchivoCsv *csv)` | `energia_abrir(csv, ruta)`, `energia_escribir(csv, paso, cinetica, potencial)`, `energia_cerrar(csv)`; devuelven el código |

   - **Errores.** Las funciones de C devuelven `IO_OK` (0) o un código negativo: `IO_ERR_ABRIR`, `IO_ERR_FORMATO`, `IO_ERR_VACIO`, `IO_ERR_ESCRIBIR` o `IO_ERR_ARGUMENTO`. Ante un error imprimen en stderr la ruta y la causa; un error de formato sale como `ruta:línea: …`, con la línea física contada desde 1.
   - **Lectura.** Se ignoran las líneas cuyo primer carácter no blanco es `#` y las vacías o solo con espacios; los campos se separan con espacios o tabuladores. Una línea con otro número de campos que 7, o con un campo que no es un número finito (`7x`, `nan`, `inf`), da `IO_ERR_FORMATO`. Un archivo sin partículas da `IO_ERR_VACIO`. Hay dos pasadas: la primera valida y cuenta sin reservar, la segunda reserva con `particulas_reservar` (dominio) y guarda; si algo falla, no queda nada reservado y `ps` queda en cero. Deja `perm[k] = k`, porque `ordenar` compone sobre esa permutación, y `ax, ay, az` en 0.
   - **`ArchivoCsv`** guarda el archivo abierto (y la ruta, para los mensajes): no hay variables globales. Un texto con coma, comillas o espacios en `version`, `equipo` o `fase` da `IO_ERR_ARGUMENTO` y la fila no se escribe.
   - **Pruebas** (`c/tests/test_io.c`): el golden (N, Σm, primera y última fila, `perm` identidad); comentarios, tabuladores y CRLF; errores con su número de línea; ida y vuelta bit a bit con `%.17g`; `guardar_acc` con una `perm` no trivial y tamaño N·3·8; cabeceras, filas y columnas de los CSV; sin fugas con `particulas_reservar` y `particulas_destruir`.
   - **En Python** los códigos son los mismos (`IO_OK`, `IO_ERR_*`, en `io_texto.py`) y los mensajes salen igual por stderr. `leer_particulas` hace una sola pasada (las filas van a una lista y al final a los arreglos): si falla, no devuelve nada a medias. Cada campo se revisa con la sintaxis decimal de `strtod` antes de `float()`, porque `float()` acepta además `1_0` y dígitos que no son ASCII; las líneas se cortan solo en `\n`, como `getline`. `"%.17g" % x` de Python escribe el mismo texto que el `printf` de C (comprobado en 15 valores difíciles, subnormales y −0 incluidos). `ArchivoCsv` es un objeto con `f` y `ruta`. Pruebas (`tests/python/test_io.py`): IO1–IO5 y la falla en la línea 1001 de IO6; las fugas de IO6 no aplican.
   **`Particulas` en Python** (`aplicacion/particulas.py`). El dominio no la usa: sus funciones reciben los arreglos sueltos. La usan el `Motor`, `simulacion`, `io` y las `Salidas`, así que vive en la capa de aplicación como `@dataclass(slots=True)`, sin romper «sin clases en el dominio». Campos, con los nombres de los parámetros del dominio: `pos`, `v` y `acc` float64 (N, 3), `m` float64 (N,), `claves` uint64 (N,), `perm` int64 (N,) y `caja`, la tupla `(min_x, min_y, min_z, lado)`; `n` es una propiedad. `particulas_crear(n)` es el `particulas_reservar` de C: ceros y `perm = 0..n−1`. **Regla para v1:** `ordenar` reescribe los arreglos en su lugar (`ps.pos[:] = …`) y nunca los reemplaza, así que pueden ser vistas de NumPy sobre bloques de `SharedMemory` y cada proceso arma su propia `Particulas` sobre ellas; la caja sí se reemplaza y viaja aparte. **Regla para v2:** el número de partículas de cada proceso cambia de un paso a otro, así que los campos de `ps` son vistas `[:n]` de buffers con capacidad que guarda el motor, y el motor las reasigna (`ps.pos = buffer[:n]`) en `ordenar`, en `reunir` y al volver a su tramo después de `reunir`. La memoria no se reemplaza: solo la vista. `ps.n` sigue siendo `m.shape[0]`. Nadie guarda una referencia a un campo de `ps` entre dos llamadas al `Motor` (`simulacion` no lo hace).

   **En Python (módulos 2 a 6),** un archivo por cada `.c`: `python/gravitree/dominio/{caja,morton,orden,scan,prefijas}.py`. Sin clases: `pos` es una matriz N×3 de `float64` (la que da `genera.py`), la caja es la tupla `(min_x, min_y, min_z, lado)`, en el orden del struct `Caja`, las claves son `uint64` y `perm` es `int64`. **Los índices, `perm` incluida, son `int64` en todo el dominio de Python** (en C son `int`): es el entero nativo de Numba para indexar, y con N = 200 000 la diferencia de memoria (1,6 MB contra 0,8 MB) no importa. Las funciones con rango **escriben en un arreglo que pasa quien llama**, como en C, para que los trozos de una versión paralela caigan en el mismo arreglo. Los bucles van con `@njit(cache=True)` de Numba: con `cache=True` los procesos de multiprocessing, que en macOS arrancan con *spawn*, leen lo compilado en vez de compilar otra vez.
2. `caja`: `caja_raiz(pos)`, con el mínimo y el máximo, devuelve un cubo que contiene a todas.

   | Función | C (`dominio.h`) | Python (`caja.py`) |
   | --- | --- | --- |
   | Cubo raíz | `Caja caja_raiz(const Particulas *ps)` | `caja_raiz(pos) -> (min_x, min_y, min_z, lado)` |
3. `morton`: `expandir_bits(v)` y `claves_morton(pos, caja, desde, hasta)`, con 21 bits por eje en una clave de 63 bits.

   | Función | C (`dominio.h`) | Python (`morton.py`) |
   | --- | --- | --- |
   | Separar bits | `uint64_t expandir_bits(uint32_t v)` | `expandir_bits(v) -> np.uint64` |
   | Claves por rango | `void claves_morton(const Particulas *ps, Caja caja, int desde, int hasta, uint64_t *claves)` | `claves_morton(pos, caja, desde, hasta, claves)` |

   - **Numba y `uint64`.** Una operación entre `uint64` y un entero con signo da `float64` en Numba y pierde bits. Por eso `morton.py` convierte todo lo que toca la clave, también los desplazamientos, a `np.uint64`.
   - **Contra C.** `tests/python/test_morton.py` y `test_orden.py` comparan la caja, las 2000 claves y toda `perm` del golden con `build/imprimir_claves --todas` (la herramienta de `make claves`, que sin `--todas` imprime solo 10 filas). La prueba llama siempre a `make build/imprimir_claves`, que solo recompila si algo cambió; sin `make` ni compilador se salta con el motivo.
4. `orden`: devuelve la permutación `perm` que ordena las claves, y `permutar(arreglos, perm)`. Se guarda `perm` para deshacer el orden.

   | Función | C (`dominio.h`) | Python (`orden.py`) |
   | --- | --- | --- |
   | Ordenar | `void ordenar_por_clave(const uint64_t *claves, int n, int *perm)` | `ordenar_por_clave(claves) -> perm` (`np.argsort(kind="stable")`) |
   | Permutar | `void permutar(const double *origen, const int *perm, int desde, int hasta, double *destino)` | `permutar(origen, perm, desde, hasta, destino)`; `origen` puede ser de N o N×3 (copia la fila) |
   | Radix | `radix_histograma`, `radix_dispersar` | sin traducción: solo los usan OpenMP y pthreads |
   - `ordenar_por_clave(claves)`: con `qsort` (en Python, `argsort`). **Solo la usan la versión secuencial, el proceso principal de v1**, que ordena con un `MotorSecuencial` interno (ver «Plan de paralelización de v1»), **y cada proceso de v2 sobre sus claves locales** (ver «Plan de paralelización de v2»). Dentro de un proceso de v2 no hay hilos entre los que repartir trozos, y `argsort` estable da la misma permutación que el radix LSD, que también es estable.
     - Reserva memoria (`malloc` de los pares clave–índice) en cada llamada, así que la secuencial hace un `malloc` por paso al ordenar. Se acepta porque solo la usan la secuencial, v1 y v2 (en Python, donde `argsort` reserva igual); v3 y v4 ordenan con el radix por rangos, sobre buffers que reservan ellas.
   - Radix sort por rango, para las versiones paralelas: 8 pasadas de 8 bits sobre la clave de 63 bits, del dígito menos significativo al más significativo. Cada pasada tiene dos funciones:
     - `radix_histograma(claves, desplazamiento, desde, hasta, hist)`: cuenta en `hist[256]` cuántas claves del trozo `[desde, hasta)` tienen cada valor del dígito `(clave >> desplazamiento) & 0xFF`. Un histograma por trozo.
     - `radix_dispersar(claves, perm, desplazamiento, desde, hasta, inicio_dig, claves_dest, perm_dest)`: copia cada elemento del trozo a su posición final según `inicio_dig[256]`, la primera posición libre de cada dígito para ese trozo. Recorre el trozo en orden, así que la pasada es estable.
     - Entre las dos funciones, un *scan* de los histogramas en orden (dígito, trozo) da `inicio_dig` de cada trozo. Son solo 256 × p números y se hace en secuencia.
5. `scan`: sumas prefijas por bloques, que usan `prefijas` y el radix sort. Las cuentas de hijos del `arbol` no lo usan: su *scan* es entero y secuencial (módulo 7).
   - `scan_bloque(entrada, salida, desde, hasta)`: suma prefija **inclusiva** local del bloque `[desde, hasta)`. Devuelve el total del bloque.
   - `scan_desplazar(salida, desde, hasta, base)`: le suma `base` a cada elemento del bloque.
   - En Python (`scan.py`) las firmas son las mismas, `scan_bloque(entrada, salida, desde, hasta) -> total` y `scan_desplazar(salida, desde, hasta, base)`. Es un bucle de Numba que suma de izquierda a derecha, en el mismo orden que C, así que da lo mismo bit a bit (`np.sum` no, porque suma por pares).
   - Uso: (1) `scan_bloque` en paralelo, un bloque por hilo; (2) suma prefija exclusiva en secuencia de los p totales, que da la `base` de cada bloque; (3) `scan_desplazar` en paralelo. La versión secuencial llama a `scan_bloque(entrada, salida, 0, N)` una vez.
6. `prefijas`: sumas prefijas **exclusivas** en orden Morton, de longitud N+1 y con P[0] = 0, de `m`, `m·(x − cx)`, `m·(y − cy)` y `m·(z − cz)`. `(cx, cy, cz)` es el centro de la caja raíz: así los términos son pequeños y la resta de dos prefijas cancela menos.
   - Fases: `prefijas_preparar` (secuencial), y luego `prefijas_terminos`, `prefijas_scan_bloque` y `prefijas_desplazar` por bloques, que usan `scan_bloque` y `scan_desplazar`. La versión secuencial llama a `prefijas_calcular`.
   - `prefijas_rango(pre, i0, i1, &masa, cm)` da la masa y el centro de masa de `[i0, i1)` en O(1).
   - **En Python** (`prefijas.py`) no hay struct `Prefijas`: `pre` es una matriz `(4, N+1)` con las filas `m`, `mx`, `my` y `mz`, y `centro` es la tupla `(cx, cy, cz)`. La memoria la reserva quien llama, con `prefijas_crear`; como no hay `realloc` en el lugar, si N crece se crea otra matriz.

     | Función | C (`dominio.h`) | Python |
     | --- | --- | --- |
     | Reservar | `void prefijas_crear(Prefijas *pre, int n_max)` | `prefijas_crear(n_max) -> pre` |
     | Preparar | `void prefijas_preparar(Prefijas *pre, const Particulas *ps)` | `prefijas_preparar(pre, caja) -> centro` |
     | Términos | `void prefijas_terminos(Prefijas *pre, const Particulas *ps, int desde, int hasta)` | `prefijas_terminos(pre, centro, pos, m, desde, hasta)` |
     | Scan del bloque | `void prefijas_scan_bloque(Prefijas *pre, int desde, int hasta, double total[4])` | `prefijas_scan_bloque(pre, desde, hasta) -> total` (4) |
     | Desplazar | `void prefijas_desplazar(Prefijas *pre, int desde, int hasta, const double base[4])` | `prefijas_desplazar(pre, desde, hasta, base)` |
     | Secuencial | `void prefijas_calcular(Prefijas *pre, const Particulas *ps)` | `prefijas_calcular(pos, m, caja) -> (pre, centro)` |
     | Consulta | `void prefijas_rango(const Prefijas *pre, int i0, int i1, double *masa, double cm[3])` | `prefijas_rango(pre, centro, i0, i1) -> (masa, (cx, cy, cz))` |
7. `arbol`: `arbol_construir(a, ps)` construye el árbol nivel por nivel y lee `claves` y `caja` de `ps`. Resultado: arreglos planos `inicio`, `cuenta`, `masa`, `cm_x/y/z`, `lado`, `primer_hijo`, `siguiente`.
   - **Precondición.** `ps` ya está ordenado por `claves`, calculadas con `ps->caja`, y N >= 1. Se revisa con `assert` en O(N); los binarios que se miden se compilan con `-DNDEBUG`, y las pruebas sin él.
   - **Celdas como tramos.** Una celda de nivel L (0 = raíz, 21 = máximo) es un tramo maximal `[inicio, inicio+cuenta)` de claves con el mismo prefijo `clave >> 3(21−L)`. Sus hijos son subtramos contiguos; el octante de un hijo es `(clave >> 3(20−L)) & 7`. Solo se crean los hijos no vacíos, de 1 a 8. `lado = lado_raiz / 2^L` es exacto.
   - **Sin compresión de cadenas.** Un nodo con un solo hijo se guarda igual. Así `lado` queda exacto y el código es más simple. El costo son más nodos con partículas muy cercanas o repetidas: hasta 22 por cadena.
   - **Hojas.** Un nodo es hoja si `cuenta == 1` o si está en la **profundidad máxima, 21** (los 21 bits por eje de la clave). Como regla general cada hoja tiene a lo sumo una partícula, pero **una hoja de nivel 21 puede tener varias**: son partículas con la misma clave Morton (iguales o a menos de `lado_raiz / 2²¹` entre sí) y no se pueden separar más. Es **la única excepción** a «a lo sumo una partícula por hoja». Sin este límite, dos partículas en la misma posición harían que el árbol se dividiera sin fin.
   - **Orden de los nodos (BFS).** La raíz es el nodo 0 y cada nivel ocupa un bloque contiguo. Los hijos de un nodo son contiguos y van en orden de octante, que es el orden Morton. `primer_hijo` vale −1 en las hojas. `siguiente` es el hermano que sigue o, en el último hijo, el `siguiente` del padre; se calcula de arriba hacia abajo, sin recursión. **Invariante:** si `siguiente[n] != −1`, entonces `inicio[siguiente[n]] == inicio[n] + cuenta[n]`; si no, `inicio[n] + cuenta[n] == N`.
   - **Fases.** Primero `arbol_preparar` (precondición y memoria), las prefijas y `arbol_escribir_raiz`. Después, por cada nivel con frontera F:
     1. `arbol_contar_hijos(a, ps, j0, j1)`: hace 7 búsquedas binarias por nodo, cada una desde el corte anterior, y guarda los 9 cortes en `cortes` y la cuenta en `n_hijos`. Cuesta O(8·log cuenta) por nodo.
     2. `arbol_reservar_nivel(a)`: suma prefija exclusiva de `n_hijos` en `desplazamiento`, **entera y secuencial**. Suma una vez por nodo, unas 1,5N operaciones por paso en todo el árbol. Es poco frente a las otras fases, pero es **la parte serial (Amdahl) de la construcción: v3 y v4 la miden aparte con `--medir-reserva`**. Si el nivel siguiente no cabe, hace crecer la memoria.
     3. `arbol_escribir_hijos(a, ps, j0, j1)`: cada nodo escribe su `primer_hijo` y los campos de sus hijos.
     4. `arbol_avanzar_nivel(a)`: el nivel siguiente pasa a ser la frontera. Si quedó vacío, se termina.

     En las fases 1 y 3 cada iteración escribe solo sus propias posiciones: v3 y v4 reparten subrangos `[j0, j1)` de esas mismas funciones. Costo total: O(N·profundidad), con a lo sumo 21 niveles.
   - **Masa y centro de masa.** Con `cuenta > ARBOL_DIRECTO` (8), salen de `prefijas_rango` en O(1). Con `cuenta <= 8` se suma directo, relativo a la primera partícula del tramo: la resta de prefijas tiene un error absoluto del orden de ε·Σ, que pesa mucho en una celda de poca masa. La suma directa existe **por precisión en las celdas pequeñas que sí se aceptan** (θ > 0). Con `cuenta == 1`, o con partículas en el mismo punto, el cm es la posición exacta.
   - **θ = 0.** Ninguna celda se acepta. La exactitud frente a `acc_directa` no depende de `masa` ni del cm: depende de que `fuerzas` sume las hojas partícula por partícula.
   - **Memoria.** `arbol_crear(n_max)` reserva 2·n_max + 1 nodos, que alcanzan sin repetidas (unos 1,5 nodos por partícula). Si un nivel no cabe, `arbol_reservar_nivel` lleva la capacidad a max(2·capacidad, nodos necesarios) con `realloc`. Con cadenas hasta el nivel 21 puede haber **varias duplicaciones** en la primera construcción, antes de que la capacidad se estabilice; con 1000 pares repetidos (N = 2000) hay 3. Después, cada paso reutiliza la memoria sin `malloc`. Como `arbol_reservar_nivel` puede mover los arreglos, **las versiones paralelas no guardan punteros a los arreglos del árbol de un nivel a otro**. Las prefijas y los arreglos de la frontera (`cortes`, 9 por nodo, `n_hijos` y `desplazamiento`) viven en `Arbol`; un nivel tiene a lo sumo N nodos. Los índices son `int`, de 32 bits en las plataformas del proyecto.
   - Pruebas asociadas: dos partículas en la misma posición dan una hoja de nivel 21 con `cuenta == 2`, y la construcción termina. Conjuntos con pares y con grupos de 5 partículas repetidas cumplen los mismos invariantes que los uniformes.
   - **En Python** (`arbol.py`), sin clases: el árbol es la tupla `(enteros, reales, pre, centro, cortes, n_hijos, desplazamiento, estado)`, que cada función desempaca en ese orden. Los nodos van en **dos matrices**, para que v1 publique el árbol terminado en solo dos bloques de `SharedMemory` (`enteros[:, :n_nodos]` y `reales[:, :n_nodos]`) que leen varios procesos. Las filas se nombran siempre con constantes, nunca con números sueltos: `enteros[FILA_SIGUIENTE, n]` se lee igual que `siguiente[n]` en C.

     | Python | Tipo | Campo de `struct Arbol` |
     | --- | --- | --- |
     | `enteros[FILA_INICIO]`, `enteros[FILA_CUENTA]`, `enteros[FILA_PRIMER_HIJO]`, `enteros[FILA_SIGUIENTE]` | int64 (4, capacidad), filas 0 a 3 | `inicio`, `cuenta`, `primer_hijo`, `siguiente` |
     | `reales[FILA_MASA]`, `reales[FILA_CM_X]`, `reales[FILA_CM_Y]`, `reales[FILA_CM_Z]`, `reales[FILA_LADO]` | float64 (5, capacidad), filas 0 a 4 | `masa`, `cm_x`, `cm_y`, `cm_z`, `lado` |
     | `enteros.shape[1]` | | `capacidad` |
     | `pre`, `centro` | float64 (4, n_max + 1) de `prefijas_crear` y float64 (3,) | `pre`, con su centro `cx, cy, cz` |
     | `cortes[j, o]` | int64 (n_max, 9) | `cortes[9·j + o]` |
     | `n_hijos`, `desplazamiento` | int64 (n_max,) | `n_hijos`, `desplazamiento` |
     | `estado[EST_N_NODOS]`, `[EST_N_MAX]`, `[EST_NIVEL]`, `[EST_FRONTERA]`, `[EST_N_FRONTERA]`, `[EST_HIJOS]`, `[EST_N_HIJOS_NIVEL]` | int64 (7,) | `n_nodos`, `n_max`, `nivel`, `frontera`, `n_frontera`, `hijos`, `n_hijos_nivel` |

     | Función | C (`arbol.h`) | Python (`arbol.py`) |
     | --- | --- | --- |
     | Crear | `Arbol *arbol_crear(int n_max)` | `arbol_crear(n_max) -> arbol` |
     | Construir | `void arbol_construir(Arbol *a, const Particulas *ps)` | `arbol_construir(arbol, pos, m, claves, caja) -> arbol` |
     | Preparar | `void arbol_preparar(Arbol *a, const Particulas *ps)` | `arbol_preparar(arbol, pos, claves, caja) -> arbol` |
     | Raíz | `void arbol_escribir_raiz(Arbol *a, const Particulas *ps)` | `arbol_escribir_raiz(arbol, pos, m, caja)` |
     | Contar | `void arbol_contar_hijos(Arbol *a, const Particulas *ps, int j0, int j1)` | `arbol_contar_hijos(arbol, claves, j0, j1)` |
     | Reservar | `int arbol_reservar_nivel(Arbol *a)` | `arbol_reservar_nivel(arbol) -> (arbol, nodos del nivel siguiente)` |
     | Escribir | `void arbol_escribir_hijos(Arbol *a, const Particulas *ps, int j0, int j1)` | `arbol_escribir_hijos(arbol, pos, m, j0, j1)` |
     | Avanzar | `void arbol_avanzar_nivel(Arbol *a)` | `arbol_avanzar_nivel(arbol)` |

     - **Crecimiento sin `realloc`.** Si un nivel no cabe, `arbol_reservar_nivel` crea matrices de max(2·capacidad, necesarios) nodos, copia los ya escritos y devuelve **otra tupla**; `arbol_preparar` hace lo mismo con las prefijas y la frontera si N > n_max (a max(2·n_max, N)). Quien llama se queda siempre con la tupla que le devuelven, igual que en C nadie guarda punteros de un nivel a otro. `estado` es el mismo arreglo en todas las tuplas: las fases cambian los escalares sin devolver nada. No hay `arbol_destruir`: libera el recolector.
     - `pos` y `m` ya están en orden Morton. La precondición se revisa con `assert` también en lo medido (Numba no tiene `NDEBUG`); cuesta O(N), poco frente a la construcción.
     - **Pruebas** (`tests/python/test_arbol.py`): A1–A5, I1–I9, R1 y R2 de `test_arbol.c`. En R1 la capacidad crece de 4001 a 32 008 nodos en 3 duplicaciones, como en C, y desde `arbol_crear(1)` da el mismo árbol bit a bit. Además, las fases llamadas por subrangos de la frontera dan el mismo árbol bit a bit que `arbol_construir`.
8. `fuerzas`: aceleraciones por recorrido del árbol sin recursión y por suma directa. Cuenta las interacciones por partícula, que sirven como costo.

   | Función | C | Python |
   | --- | --- | --- |
   | Criterio de apertura | `int celda_aceptable(const Arbol *a, const Particulas *ps, int nodo, int i, double theta)` | `celda_aceptable(arbol, pos, nodo, i, theta) -> bool` |
   | Una partícula | `void acc_particula(const Arbol *a, const Particulas *ps, int i, double theta, double eps, double acc[3], int *interacciones)` | `acc_particula(arbol, pos, m, i, theta, eps) -> (ax, ay, az, interacciones)` |
   | Por rango | `void acc_rango(const Arbol *a, Particulas *ps, int desde, int hasta, double theta, double eps, int *interacciones)` | `acc_rango(arbol, pos, m, desde, hasta, theta, eps, acc, interacciones)` |
   | Por lista de índices | `void acc_indices(const Arbol *a, Particulas *ps, const int *indices, int desde, int hasta, double theta, double eps, int *interacciones)` | `acc_indices(arbol, pos, m, indices, desde, hasta, theta, eps, acc, interacciones)` |
   | Suma directa O(N²) | `void acc_directa(Particulas *ps, int desde, int hasta, double eps)` | `acc_directa(pos, m, desde, hasta, eps, acc)` |

   - **Índices.** Las funciones reciben las partículas como parámetro; el árbol no guarda punteros a ellas. `i`, `j`, `inicio` y `cuenta` son índices del arreglo **ordenado por Morton**, y las aceleraciones quedan en ese orden. `ps->perm` las devuelve al orden del archivo, y eso lo hace `io`.
   - **Núcleo.** La masa `m` en `p` acelera a `i` con `m·d / (|d|² + ε²)^(3/2)`, con `d = p − x_i` y G = 1. Es el mismo núcleo, con suavizado, para partículas y para monopolos de celda. Se calcula con `s = |d|² + ε²` y `1/(s·√s)`, sin `pow`. Si `s == 0` (ε = 0 y dos partículas en el mismo punto) no se suma nada, en vez de dar NaN. Con ε > 0, dos partículas idénticas ya se aportan 0 porque `d = 0`.
   - **`celda_aceptable`.** Devuelve verdadero si la celda se puede usar como una sola masa para `i`:
     1. Si la celda contiene a `i` (`inicio[nodo] <= i < inicio[nodo] + cuenta[nodo]`), devuelve **falso**, sin mirar θ.
     2. Si no, devuelve `lado² < θ²·r²`, con `r` la distancia de `i` al **centro de masa** de la celda. Se compara al cuadrado, sin raíz. Con θ = 0 nunca se cumple.
   - **Por qué la regla 1.** Dentro de su propia celda, `i` puede estar hasta a `lado·√3` del centro de masa (la diagonal del cubo). Con θ > 1/√3 ≈ 0,577 el criterio `lado² < θ²·r²` puede aceptar esa celda, y entonces la masa de `i`, incluida en la celda, atraería a la propia `i`.
   - **Limitación conocida del criterio.** Usa el centro de masa y no el centro geométrico, porque así lo fija el enunciado. Si el centro de masa queda cerca de una esquina de la celda, una partícula puede aceptar la celda estando cerca de su masa, y el error no queda acotado (Salmon y Warren, 1994). No se corrige.
   - **Recorrido sin pila.** Desde la raíz, mientras `n != −1`:
     - si `celda_aceptable`: suma el monopolo (`masa`, `cm`), cuenta 1 interacción y va a `siguiente[n]`;
     - si es hoja: suma partícula por partícula sobre `[inicio, inicio + cuenta)`, salta `j == i`, cuenta 1 interacción por cada `j` y va a `siguiente[n]`. Así cubre igual las hojas de una partícula y las de varias del nivel 21;
     - si no: baja a `primer_hijo[n]`.

     `interacciones` puede ser `NULL`.
   - **θ = 0 es exacto.** No se acepta ninguna celda, se llega a todas las hojas y cada `j != i` se suma una vez: **N − 1 interacciones exactas** por partícula. Las hojas se visitan en orden de `inicio`, el mismo orden de `j` que `acc_directa`, así que el resultado coincide **bit a bit** con la suma directa y no depende de `masa` ni del cm.
   - **`acc_rango`** llama a `acc_particula` para cada `i` de `[desde, hasta)`, escribe `ps->ax/ay/az[i]` y, si `interacciones` (un arreglo de longitud `ps->n`) no es `NULL`, `interacciones[i]`. Cada iteración escribe solo su `i`, así que v3 y v4 se reparten subrangos con `schedule(dynamic)` sin carreras. El total de interacciones lo suma quien llama, en `long long`.
   - **`acc_indices`** es `acc_rango` sobre una lista: para cada `k` de `[desde, hasta)` toma `i = indices[k]`, llama a `acc_particula` y escribe `ps->ax/ay/az[i]` y, si `interacciones` no es `NULL`, `interacciones[i]` (de longitud `ps->n`, como en `acc_rango`). El rango es de la lista, no de las partículas. Los `indices` no se repiten, así que cada iteración escribe solo su `i` y los subrangos se reparten sin carreras. Con `indices[k] = k` da lo mismo que `acc_rango`, bit a bit. La usa v2: en su árbol combinado, las partículas locales no son contiguas (ver «Plan de paralelización de v2»), y la regla de la celda propia no cambia, porque `i` es un índice del arreglo que recorre el árbol. En Python, `indices` es int64. Prueba F8 (Python y C): igual bit a bit a `acc_rango` con la identidad, por subrangos de la lista y con los índices permutados.
   - **`acc_directa`** suma sobre las N fuentes para cada `i` de `[desde, hasta)`, salta `j == i` y escribe en `ps->ax/ay/az`. Es la referencia de las pruebas y de `verifica`. Como escribe en `ps`, no lo recibe `const`, igual que `acc_rango`.
   - **Pruebas** (`c/tests/test_fuerzas.c`): dos partículas contra la fórmula (ε = 0 y 0,01); θ = 0 contra `acc_directa` (error ≤ 10⁻¹², bit a bit en la práctica) y N − 1 interacciones exactas; la regla de la celda propia en todos los ancestros de cada `i` con θ ∈ {0,5; 1; 10}; error contra θ; Σ m·a ≈ 0 en la suma directa; `acc_rango` por subrangos igual bit a bit.
   - **Prueba de la celda armada.** Se arma una celda de `lado = 1` (cubo `[0, 1]³`) con dos partículas. `i` tiene masa `0,001` y está en `(0, 0, 0)`; la otra tiene masa `1` y está en `(0,99, 0,99, 0,99)`. El centro de masa queda cerca de la esquina opuesta, con `r² ≈ 2,93`, así que con **θ = 0,9** se cumple `lado² < θ²·r²` (`1 < 2,37`). La prueba verifica primero esa desigualdad, para asegurar que el caso es el que importa, y luego que `celda_aceptable` devuelve **falso**.
   - **θ = 0,9 contra `acc_directa`** (uniforme, N = 2000): la primera medición dio mediana 2,10·10⁻² y p99 1,32·10⁻¹, y los umbrales quedaron en 3·10⁻² y 2·10⁻¹. Esta prueba acota el error, pero no detecta que falte la regla de la celda propia: con θ = 0,9 la celda propia casi nunca cumple el criterio, y sin la regla los números no cambian. La regla la detectan la prueba de los ancestros (θ = 1 y 10) y la de la celda armada.
   - **En Python** (`fuerzas.py`): donde C recibe `ps`, van `pos` (N×3) y `m` sueltos, como en los módulos 2 a 6, y las aceleraciones se escriben en `acc` (N×3), que pasa quien llama. `interacciones` es un int64 de N o `None` (el `NULL` de C: Numba compila una variante sin la rama). El núcleo devuelve la tupla `(ax, ay, az)` en vez de sumar en `acc[3]`, porque Numba no pasa escalares por referencia; las operaciones y el orden de las sumas son los de C.
   - **Bit a bit frente a C.** Dentro de Python, θ = 0 da `acc_directa` bit a bit (2000 de 2000 filas). Contra C no siempre: en arm64, clang fusiona `acc += f·dx` y `dx·dx + dy·dy + …` en instrucciones FMA (`-ffp-contract=on` por defecto) y Numba no, así que cambia el último bit. Con `fastmath={"contract"}` tampoco coincide, porque LLVM fusiona en otros lugares que clang; se deja sin FMA, para que el resultado no dependa de la máquina. En x86-64 sin `-mfma`, gcc no emite FMA.
   - **Pruebas** (`tests/python/test_fuerzas.py`): F1–F7, la celda armada y θ = 0,9 de `test_fuerzas.c`, y dos contra C sobre el golden, con la caja, las claves y el orden de Python. **C1**: `acc_rango` llevada al orden original con `perm`, contra el `--dump-acc` de `build/cc/gravitree_secuencial --steps 0` (ε = 0,01): error relativo máximo 1,6·10⁻¹⁵ con θ = 0 y 1,8·10⁻¹⁵ con θ = 0,5 (cota 10⁻¹⁴), con unas 100 de 2000 filas iguales bit a bit, por la FMA. **C2**: con θ = 0,5, el número de nodos (2941) y la suma de interacciones (487 857) son iguales a los de `build/cc/contar_arbol` (`make contar`); con N = 200 000 uniforme también (293 861 y 135 617 601). Las dos pruebas llaman siempre a make con su objetivo, que solo recompila si algo cambió: así nunca comparan contra un binario viejo. Sin make, se saltan con el motivo.
9. `esencial`: lo que necesita MPI para enviar solo lo que pide θ. Es dominio puro: no envía mensajes ni reserva memoria, solo decide qué se envía.

   | Función | C | Python |
   | --- | --- | --- |
   | Caja de un proceso | `void caja_ajustada(const Particulas *ps, int desde, int hasta, CajaEjes *caja)` | `caja_ajustada(pos, desde, hasta) -> (min_x, min_y, min_z, max_x, max_y, max_z)` |
   | Distancia | `double distancia_a_caja(double x, double y, double z, CajaEjes caja)` | `distancia_a_caja(x, y, z, caja)` |
   | Árbol esencial | `void celdas_para_caja(const Arbol *a, CajaEjes caja, double theta, int *celdas, int cap_celdas, int *n_celdas, int *hojas, int cap_hojas, int *n_hojas)` | `celdas_para_caja(arbol, caja, theta, celdas, hojas) -> (n_celdas, n_hojas)` |

   - **`CajaEjes`** (`min_x/y/z`, `max_x/y/z`) es una caja alineada con los ejes, con lados que pueden ser distintos. No es la `Caja` cúbica de Morton.
   - **`caja_ajustada`** es la caja de las partículas `[desde, hasta)`, ajustada y **sin margen**: es una cota de distancias, no un cubo para Morton. Es la caja que cada proceso de v2 envía a los demás.
   - **`distancia_a_caja`** es la distancia euclídea mínima del punto a la caja, o 0 si el punto está adentro o en el borde. Se calcula por ejes con `max(min − p, 0, p − max)`.
   - **Criterio por caja.** `celdas_para_caja` recorre el árbol local sin pila, como `acc_particula`, pero contra la caja de un proceso remoto. En cada nodo calcula `d = distancia_a_caja(cm, caja)`:
     - si `lado² < θ²·d²`, la celda se acepta: va a `celdas` y se envía como pseudopartícula (`masa`, `cm_x/y/z`); salta a `siguiente`;
     - si es hoja: va a `hojas` y se envían sus partículas `[inicio, inicio + cuenta)`; salta a `siguiente`;
     - si no: baja a `primer_hijo`.

     Los tramos de `celdas` y `hojas` cubren `[0, N_local)` exactamente una vez. Con θ = 0 no se acepta nada y la LET trae todas las partículas.
   - **Por qué basta.** Para toda partícula `p` de la caja, `|p − cm| >= d`, así que si la caja acepta la celda, cada `p` la aceptaría. Si la caja se solapa con la celda, o contiene su cm, `d = 0`, no se acepta y se baja de nivel: no hace falta una regla de solapamiento. Las partículas remotas nunca están en las celdas locales, por eso la regla de la celda propia no aplica aquí. Cada proceso la aplica a sus partículas con `acc_particula`.
   - **Dos pasadas.** La función cuenta siempre y escribe solo hasta `cap_celdas` y `cap_hojas`. En `*n_celdas` y `*n_hojas` deja cuántos hacen falta. Con `cap = 0` y punteros `NULL` solo cuenta. El llamador reserva y vuelve a llamar. Así el dominio no reserva memoria y la versión puede reutilizar sus búferes de un paso al otro.
   - **La LET es conservadora.** Puede enviar los hijos de una celda que el árbol global habría aceptado entera, porque una partícula remota acepta celdas que la caja completa no acepta. Las fuerzas resultan iguales o más precisas que con el árbol global, pero no idénticas bit a bit. Las pseudopartículas las arma la versión a partir de los índices.
   - **Pruebas** (`c/tests/test_esencial.c`): distancias exactas (adentro, cara, arista, esquina). Cuatro procesos simulados sin MPI: cada conjunto se parte en 4 tramos Morton y cada tramo es una vista de `Particulas` sin copiar, con la caja y las claves globales. Con θ = 0 dan la suma directa. Con θ = 0,5, la mediana y el p99 del error no superan en más de 10 % los del árbol global. Además: la cobertura exacta de `[0, N_r)`, la raíz que no se acepta con `d = 0` y las dos pasadas con `cap = conteo − 1`.
   - **Tamaño de la LET** (uniforme, N = 20 000, θ = 0,5, 4 tramos): `|LET| / N_remoto` tiene un promedio de 0,34 y un máximo de 1,00.
   - **En Python** (`esencial.py`): `CajaEjes` es la tupla `(min_x, min_y, min_z, max_x, max_y, max_z)`, en el orden del struct, como la caja de Morton es una tupla de 4. En `celdas_para_caja`, `celdas` y `hojas` son int64 y su longitud es la capacidad (`cap_celdas` y `cap_hojas` de C): con arreglos vacíos solo cuenta, y para pedir menos capacidad se pasa una rebanada. Devuelve `(n_celdas, n_hojas)`, los que hacen falta.
   - **Pruebas** (`tests/python/test_esencial.py`): E1–E6 de `test_esencial.c`; cada tramo es una rebanada de los arreglos, sin copiar, como la vista de C. Con el generador de NumPy (no el de C), E3 da un promedio de 0,39 y un máximo de 1,00.
   - **Limitación: una sola caja por proceso.** Con una caja ajustada por proceso, `|LET| / N_remoto` llega a **1,00** cuando el tramo Morton abarca varios octantes. En E3, el tramo 2 va del octante 3 al 6 y su caja (y de 0,001 a 0,990, z de 0,44 a 1) cubre casi toda la región del tramo 3. Ahí `d = 0` para casi todas las celdas remotas, ninguna se acepta y se envía el tramo completo. Las fuerzas siguen siendo correctas; lo que se pierde es el ahorro de comunicación.
   - **Advertencia para v2: varias cajas por proceso.** Si un proceso describe su región con varias cajas, **no se pueden unir las listas de llamadas separadas a `celdas_para_caja`**, una por caja. Una celda aceptada para una caja y abierta para otra se enviaría junto con sus hijos, y su masa contaría dos veces. Lo correcto es **un solo recorrido** en el que `r` sea la **menor** `distancia_a_caja` sobre todas las cajas. Así cada tramo del árbol se emite una sola vez y el criterio sigue siendo conservador para cualquier partícula de cualquiera de las cajas. No está implementado.
10. `energia`: energía cinética y potencial por rangos, con G = 1. Cada función devuelve la suma parcial de `[desde, hasta)` y quien llama suma los rangos.

    | Función | C | Python |
    | --- | --- | --- |
    | Cinética | `double cinetica(const Particulas *ps, int desde, int hasta)` | `cinetica(v, m, desde, hasta) -> float` |
    | Potencial directo O(N²) | `double potencial_directa(const Particulas *ps, int desde, int hasta, double eps)` | `potencial_directa(pos, m, desde, hasta, eps) -> float` |
    | Potencial por árbol | `double potencial_bh(const Arbol *a, const Particulas *ps, int desde, int hasta, double theta, double eps)` | `potencial_bh(arbol, pos, m, desde, hasta, theta, eps) -> float` |

    - **Firmas.** Como en `acc_directa` y `acc_rango`, los arreglos sueltos de Python (`v`, `m`, `pos`) son `Particulas *ps` en C, y el rango va antes de `theta` y `eps`. Ninguna escribe en `ps`, así que lo reciben `const`.
    - **En Python** (`dominio/energia.py`), con `@njit(cache=True)`: `v` y `pos` son N×3. El núcleo devuelve el término `−m/√s` y quien llama lo suma (`phi += …` da el mismo resultado bit a bit que el `phi -= …` de C). Pruebas (`tests/python/test_energia.py`): P1–P5, con los conjuntos de `apoyo.py`. P3 da 1,1·10⁻⁴ (uniforme), 3,2·10⁻⁴ (Plummer) y 1,1·10⁻⁴ (R2); P4, 1,6·10⁻¹⁵; P5, 2,5·10⁻¹⁰.
    - **`cinetica`** = Σ ½·m_i·|v_i|² sobre `[desde, hasta)`.
    - **`potencial_directa`** = −½ Σ_{i∈[desde,hasta)} Σ_{j≠i} m_i·m_j / √(r² + ε²). **El factor ½ con j ≠ i:** cada `i` suma sobre todos los `j` distintos de `i`, no solo `j > i`, así que cada par se cuenta dos veces. Cuesta el doble, pero cada `i` es independiente: se reparte por rangos de `i` sin carreras y sin el desbalance de `j > i`, donde las primeras `i` harían casi todo el trabajo.
    - **`potencial_bh`** usa el mismo recorrido sin pila que `acc_particula`, con `celda_aceptable`, pero acumula φ_i = −Σ m/√(r² + ε²): el monopolo (`masa`, `cm`) si la celda se acepta y partícula por partícula en las hojas, saltando `j == i`. Devuelve ½ Σ m_i·φ_i. Con θ = 0 las hojas se visitan en el mismo orden de `j` que `potencial_directa` y el resultado coincide bit a bit.
    - **Coherencia entre fuerza y potencial.** El potencial −m/√(r² + ε²) es exactamente el que produce la aceleración m·d/(r² + ε²)^(3/2) del núcleo de `fuerzas`: −∂(m_i·φ_i)/∂x_i = m_i·a_i. Por eso se usa el mismo ε, se salta `j == i` (sin autoenergía) y, si r² + ε² = 0 (ε = 0 y dos partículas en el mismo punto), el término no se suma, igual que la fuerza. Así la energía que se reporta es la que el integrador conserva.
    - **`ENERGIA_N_DIRECTA` = 5000** (`dominio.h`). Con N ≤ 5000, `simulacion` calcula el potencial con `potencial_directa` (exacto); con más, con `potencial_bh` y el θ de la corrida. La energía no se cronometra, pero no debe costar mucho más que un paso. Medición en un solo hilo (macOS, clang `-O2`, uniforme, ε = 0,01):

      | Cálculo | N | Segundos |
      | --- | --- | --- |
      | `potencial_directa` | 2000 | 0,005 |
      | `potencial_directa` | 5000 | 0,03 |
      | `potencial_directa` | 20 000 | 0,45 |
      | `potencial_bh`, θ = 0,5 | 200 000 | 0,9 (construir el árbol: 0,013; `acc_rango`: 0,69) |

      Un paso del árbol (construir + `acc_rango`, θ = 0,5) cuesta 0,01–0,02 s con N = 5000 y 0,05 s con N = 20 000. Con N = 5000 la suma directa (0,03 s) es del orden de un paso y da la energía exacta. Con N = 20 000 ya cuesta 0,45 s, unas 9 veces un paso, y crece como N², mientras `potencial_bh` cuesta 0,06 s.
    - **Pruebas** (`c/tests/test_energia.c`): P1, dos cuerpos con cinética 0,125 y potencial −0,25 exactos, y −0,25/√(1 + 10⁻⁴) con ε = 0,01; dos partículas en el mismo punto dan 0 con ε = 0 y −m²/ε con ε > 0. P2, `potencial_bh` con θ = 0 igual a `potencial_directa` (error ≤ 10⁻¹², 0 en la práctica) en uniforme, Plummer y R2. P3, con θ = 0,5 el error relativo es 1,5·10⁻⁶ (uniforme), 3,2·10⁻⁴ (Plummer) y 4,0·10⁻⁵ (R2), con cota 10⁻². P4, la suma por rangos `[0, k) + [k, N)` es igual a la completa (error ≤ 10⁻¹⁴ relativo, porque el orden de las sumas cambia). P5, la derivada centrada (h = 10⁻⁶) de m_i·φ_i respecto a x_i, y_i y z_i coincide con −m_i·a_i de `acc_directa` (error ≤ 10⁻⁶ relativo a m_i·|a_i|; da 2,5·10⁻¹⁰).
11. `integrador`: las dos medias etapas del leapfrog *kick–drift–kick*.

    | Función | C | Python |
    | --- | --- | --- |
    | Kick | `void kick(Particulas *ps, double dt_medio, int desde, int hasta)` | `kick(v, acc, dt_medio, desde, hasta)` |
    | Drift | `void drift(Particulas *ps, double dt, int desde, int hasta)` | `drift(pos, v, dt, desde, hasta)` |

    - `kick` hace v += a·dt_medio y `drift` hace x += v·dt, para `i` en `[desde, hasta)`. Cada iteración escribe solo su `i`. Escriben en `ps`, así que no lo reciben `const`.
    - El `Motor` llama `kick(ps, dt_medio)` y `drift(ps, dt)`, y cada versión los traduce a estas funciones sobre su rango. El bucle *kick–drift–kick* es de `simulacion`, no de este módulo.
    - **En Python** (`dominio/integrador.py`): `kick(v, acc, dt_medio, desde, hasta)` y `drift(pos, v, dt, desde, hasta)`, con `@njit(cache=True)`, escriben en `v` y `pos` (N×3). Pruebas (`tests/python/test_integrador.py`): K1–K4 dan los mismos números que C (K2: 1,05·10⁻⁶ y razón 3,999; K3: 1,8·10⁻¹⁶; K4: 9,0·10⁻⁶ en cada órbita, razón 4,000).
    - **Por qué las pruebas usan dos cuerpos.** Dos cuerpos en órbita circular tienen solución exacta: la posición tras un periodo y la energía se conocen sin otra simulación de referencia. Con G = 1, m = 0,5 cada uno, separación 1, ε = 0 y v = 0,5 perpendicular en sentidos opuestos, el periodo es T = 2π y E₀ = −0,125. La prueba escribe su propio bucle *kick–drift–kick* con `acc_directa`.
    - **Pruebas** (`c/tests/test_integrador.c`): K1, valores a mano con N = 5 y fuera del rango nada cambia. K2, una órbita con `round(2π/dt)` pasos y dt = 2π/pasos, para que el tiempo final sea T exacto (con dt = 0,001 fijo, los 6283 pasos se quedan cortos en 1,9·10⁻⁴ de tiempo y eso solo da 9·10⁻⁵ de error de posición). La posición vuelve a la inicial con error < 10⁻⁵ y |ΔE/E₀| < 10⁻⁸ en todo momento; además, los cuerpos sí recorren la órbita (distancia máxima 1). K3, reversibilidad: 1000 pasos con dt y 1000 con −dt regresan al estado inicial con error ≤ 10⁻¹².

      | dt nominal | Pasos | Error de posición tras una órbita | Máximo de \|ΔE/E₀\| |
      | --- | --- | --- | --- |
      | 0,002 | 3142 | 4,19·10⁻⁶ | 4,0·10⁻¹² |
      | 0,001 | 6283 | 1,05·10⁻⁶ | 2,4·10⁻¹³ |
      | 0,0005 | 12 566 | 2,62·10⁻⁷ | 3,6·10⁻¹⁴ |

      El error de posición baja 4,00 veces al dividir dt entre 2: el método es de segundo orden. La energía casi no cambia porque en una órbita circular la distancia apenas varía; en órbitas excéntricas |ΔE/E₀| sería mucho mayor.
    - **K4, órbita excéntrica (e = 0,5, separación de 1 a 1/3, E₀ = −0,1875), 10 órbitas.** Leapfrog es simpléctico, así que el error de energía oscila sin crecer: sube cerca del pericentro y vuelve a bajar, y su máximo es el mismo en cada órbita (9,0·10⁻⁶ con dt = 0,001 y 3,6·10⁻⁵ con dt = 0,002, razón 4,00). Lo que sí crece, linealmente, es el error de fase: 6,4·10⁻⁶ de posición por órbita.
12. `simulacion` y `medicion` (capa de aplicación): `simulacion_ejecutar(m, par, ps, sal)` orquesta el leapfrog llamando al puerto `Motor` y mide cada fase por separado; los resultados salen por el puerto `Salidas` (ver `docs/ARQUITECTURA.md`). `medicion_sumar(fase, segundos)` acumula tiempo en una fase; las versiones la usan para su comunicación interna, y `simulacion` resta ese tiempo de la fase que lo contiene. `main_gravitree` (`cli.c`) lee los parámetros del contrato con `cli_leer`.

    | Función | C | Python |
    | --- | --- | --- |
    | Simular | `int simulacion_ejecutar(const Motor *m, const Parametros *par, Particulas *ps, const Salidas *sal)` | `simulacion_ejecutar(motor, par, ps, sal) -> int` (`aplicacion/simulacion.py`) |
    | Medición | `medicion_nombre`, `medicion_sumar`, `medicion_leer`, `medicion_reiniciar`, `medicion_reloj` y el enum `Fase` | las mismas funciones y las constantes `FASE_ORDEN` … `FASE_COMUNICACION`, `FASE_CANTIDAD` (`aplicacion/medicion.py`); el reloj es `time.perf_counter` |
    | Línea de comandos | `int cli_leer(int argc, char **argv, Parametros *par)` | `cli_leer(argv) -> Parametros \| None` (`adaptadores/cli.py`; `argv` como `sys.argv`) |
    | Programa | `int main_gravitree(const Motor *m, int argc, char **argv)` | `main_gravitree(motor, argv, escribe=True) -> int` (`adaptadores/cli.py`) |

    - **`escribe`** (solo en Python, porque en C no hay versión MPI). Con `escribe=False`, `main_gravitree` arma un `SalidasArchivo` que no abre ni escribe nada, pero con los mismos miembros no `None` que pidió `par`: cada uno devuelve 0. Así los procesos de v2 distintos del 0 llaman igual a `reunir`, que es colectivo, en los mismos momentos que el 0, y solo el 0 escribe (`escribe = rank == 0`). Prueba S9.

    - **Al empezar**, `medicion_reiniciar`, `iniciar(par)` y `arbol_crear(n)`; al terminar, `cerrar` y `arbol_destruir`. θ y ε los toma el `Motor` de `par` en `iniciar`.
    - **Cómo se resta la comunicación interna.** Cada llamada al `Motor` se cronometra con `medicion_reloj`. Antes de la llamada se lee `c0 = medicion_leer(FASE_COMUNICACION)`; después, `Δc = medicion_leer(FASE_COMUNICACION) − c0` es lo que la versión registró adentro. La fase de la llamada recibe `tiempo − Δc` y `comunicacion` recibe `Δc`. `kick` y `drift` se suman en `integracion`, y el `reunir` final va entero a `comunicacion`. Ejemplo (prueba S4): `aceleraciones` dura 0,30 s y declara 0,25 s, así que `recorrido` recibe 0,05 y `comunicacion` 0,25.
    - **Cuándo se escribe la energía.** Una fila en el paso 0, después de las primeras aceleraciones, y una al final de cada paso, **después del segundo *kick***: en leapfrog es el único momento en que posiciones y velocidades son del mismo instante. Antes de cada fila, `reunir` si existe. La cinética se suma sobre `[0, N)`; el potencial es `potencial_directa` con N ≤ `ENERGIA_N_DIRECTA` y `potencial_bh` con el árbol del paso, θ y ε si N es mayor (el segundo *kick* no mueve las posiciones, así que el árbol sigue valiendo). **Si existe `reunir`**, el potencial con árbol usa **un árbol nuevo de las partículas reunidas** (`arbol_construir(arbol_crear(n), …)` sobre `ps` después de `reunir`), no el árbol del paso: en v2 el árbol del paso es el local del proceso 0 y no describe las N partículas que deja `reunir`. Después de `reunir`, `ps` está en orden Morton global y con la caja global, así que cumple la precondición de `arbol_construir`. `simulacion` solo revisa `reunir != NULL`, sin preguntar qué versión es, así que la regla vale en **MPI y en CUDA**: en C la usa v5, porque `cuda_reunir` baja de la GPU las posiciones, `claves`, `perm` y la caja, y `ps` cumple la misma precondición. **Nota para CUDA:** `cuda_reunir` no arma un árbol para la energía. Antes armaba uno (`arbol_cpu`), que quedó redundante con esta regla y se quitó; la prueba del `Motor` con N = 6000 y `--energy` falla si `cuda_reunir` deja de bajar las claves, `perm` o la caja. Prueba S8, en Python y en C. Nada de esto se cronometra.
    - **`cli_leer`.** Valores por defecto de la tabla de parámetros; `--input` obligatorio. Acepta `--clave valor` y `--clave=valor` (y `-p 4` o `-p=4`). Rechaza `--steps` < 0, `--dt` ≤ 0, `--eps` o `--theta` < 0, valores que no son números finitos, `-p` ≤ 0, rutas vacías, argumentos sueltos y una opción común sin valor. En una opción extra, el argumento siguiente es su valor salvo que empiece con `-` y no sea un número (`--desfase -5` vale `"-5"`). Como las claves de `par->extra` apuntan a `argv`, en `--clave=valor` escribe un `'\0'` sobre el `=`.
    - **En Python.** `simulacion.py` sigue el mismo pseudocódigo, con la misma resta de la comunicación interna y la misma regla de la energía. Diferencias: (1) `construir_arbol(ps, arbol)` **devuelve** el árbol, que puede ser otra tupla si creció; `simulacion` lo crea con `arbol_crear(n)` y se queda con el que le devuelven, así que sigue siendo su dueña, como en C. (2) `Salidas` es un `Protocol` con tres miembros, `guardar_acc(ps)`, `escribir_energia(paso, cinetica, potencial)` y `escribir_tiempo(paso, fase, segundos)`, cada uno `None` si no se pidió; devuelven 0 o un código, como en C. El contexto es el objeto que implementa el puerto (`SalidasArchivo` en `cli.py`). (3) `cerrar` va en un `try/finally`: también se llama si una llamada lanza una excepción. (4) `Parametros` es un `@dataclass` (`aplicacion/parametros.py`) con los valores por defecto de la tabla y `extra: dict[str, str]`; el límite de 16 cuenta opciones, repetidas incluidas, como en C. `cli_leer` valida con la sintaxis de `strtol` y `strtod` (rechaza `1_000`, que `int()` aceptaría), los enteros hasta `INT_MAX`, y no usa `argparse`, que abrevia opciones y sale con su propio código. El Motor secuencial es `MotorSecuencial` (`versiones/secuencial.py`): su estado (θ, ε y los buffers de `ordenar`, que solo crecen) va en el objeto, no en un `static`. Ejecutable: `python -m gravitree.versiones.secuencial`, con los mismos argumentos y códigos 0/1/2 que `build/cc/gravitree_secuencial`.
    - **Pruebas en Python:** `test_medicion.py` (M6, `Particulas` y `param_extra`), `test_simulacion.py` (S1–S5; S4 y S5 con motores de prueba que no dependen del secuencial), `test_cli.py` (S6), `test_secuencial.py` (M1–M5, que `ordenar` no reemplace los arreglos, y S7 con el punto de entrada) y `test_contra_c.py`, que corre los dos ejecutables sobre el golden y siempre compila el de C con make: **X1**, `--dump-acc` con `--steps 0`: error relativo máximo 1,6·10⁻¹⁵ con θ = 0 y 1,8·10⁻¹⁵ con θ = 0,5 (cota 10⁻¹⁴; unas 100 de 2000 filas iguales bit a bit, por la FMA de clang). **X2**, energía de 100 pasos con θ = 0,5: diferencia relativa máxima 5,0·10⁻¹⁶ (cota 10⁻¹⁰). **X3**, `--timing`: la misma cabecera, las mismas 30 filas y las mismas columnas salvo los segundos. **X4**, `tools/verifica.py` sobre la salida de Python con `--energy`: θ = 0, máximo 1,2·10⁻¹⁴ y |ΔE/E₀| 3,5·10⁻⁸; θ = 0,5, mediana 3,86·10⁻³ y |ΔE/E₀| 6,8·10⁻⁶. S2 se reforzó tras el rojo, en Python y en C (`test_simulacion.c`): con un motor sin aceleraciones nada se mueve y la energía quedaba constante, así que ahora exige cinética > 0 y un potencial más bajo al final.
    - **Medición** (macOS, Apple Silicon, un hilo; uniforme, θ = 0,5, 10 pasos; segundos de los pasos 1 a 10):

      | Fase | Golden, Python | Golden, C | N = 200 000, Python | N = 200 000, C | Python / C (200 000) |
      | --- | --- | --- | --- | --- | --- |
      | `orden` | 0,0016 | 0,0005 | 0,341 | 0,060 | 5,7 |
      | `construccion` | 0,0014 | 0,0009 | 0,185 | 0,113 | 1,6 |
      | `recorrido` | 0,056 | 0,025 | 14,42 | 6,93 | 2,1 |
      | `integracion` | 0,0014 | 0,00004 | 0,011 | 0,005 | 2,2 |
      | Total | 0,060 | 0,027 | 14,95 | 7,11 | 2,1 |

      El recorrido es el 96 % del tiempo en los dos lenguajes. `orden` es el que más se aleja (`argsort` más cuatro copias de vuelta), pero pesa poco. En el golden, `integracion` de Python es casi toda el costo fijo de llamar a una función de Numba desde Python.
    - **Pruebas** (`c/tests/test_simulacion.c` y `c/tests/test_cli.c`): S1, con θ = 0 y 0 pasos el *dump* en el orden del archivo coincide con `acc_directa` sobre el archivo sin ordenar (error relativo 1,2·10⁻¹⁴, cota 10⁻¹²; no es bit a bit porque cambia el orden de las sumas). S2, el golden con θ = 0,5, dt = 0,001, ε = 0,01 y 100 pasos da máx |ΔE/E₀| = 6,8·10⁻⁶ (cota 10⁻³, criterio de salida de la fase 1). S3, (steps + 1)·5 filas de tiempos con los nombres de `medicion_nombre`, `comunicacion` en 0 y segundos ≥ 0. S4, la resta de la comunicación interna. S5, cuántas veces se llama `reunir` y la secuencia de llamadas del pseudocódigo, con un `Motor` que las anota. S6, la línea de comandos. S7, el binario sobre el golden con `--steps 10 --dump-acc --energy --timing`: 48 000 bytes, 11 filas de energía y 55 de tiempos con sus cabeceras.

**Cómo lo reutiliza cada versión:**

| Versión | Parte de | Qué se paraleliza | Requisito del enunciado que cubre |
| --- | --- | --- | --- |
| v1 multiprocessing | `base_python` | `acc_rango` por trozos en orden Morton; el árbol en memoria compartida, reconstruido o enviado | Estrategia del árbol elegida con mediciones |
| v2 MPI | `base_python` | Cada proceso, un tramo de la curva Morton; `ordenar` redistribuye, `construir_arbol` intercambia solo las celdas y hojas de `celdas_para_caja` y arma un árbol combinado (locales + árbol esencial) que recorre `acc_indices`, y `reunir` junta todo para las salidas | Partición espacial sin replicar el árbol |
| v3 OpenMP | `base_c` | `#pragma omp parallel for` sobre los rangos de Morton, radix sort (`radix_histograma`/`radix_dispersar`), *scan* por bloques, niveles y fuerzas | Construcción paralela por Morton y balance de carga |
| v4 pthreads | `base_c` | Los mismos rangos y las mismas funciones de radix y *scan*, repartidos a mano entre hilos, con barreras entre fases y una cola de trozos para balancear | Igual que OpenMP, con control explícito de hilos |
| v5 CUDA | `base_c` traducido | Cada función de rango pasa a ser un kernel; `thrust::sort_by_key` para ordenar | Árbol plano, ordenado, recorrido sin recursión |

OpenMP y pthreads frente a frente son una ventaja para el informe: el mismo núcleo en C, uno con directivas y otro con hilos explícitos. Permiten comparar el costo de programar cada uno y si el balance automático de `schedule(dynamic)` le gana a una cola de trabajo hecha a mano.

### Plan de paralelización de v1

v1 reparte entre procesos solo `acc_rango`, que es el 97 % del paso. `ordenar` y `construir_arbol` se quedan en el principal: es la fracción secuencial de v1, medida más abajo. Archivos en `python/gravitree/versiones/v1_multiprocessing/`: `motor.py` (`MotorMultiprocessing`), `trabajador.py` (las tareas de los hijos), `bloques.py` (los bloques de `SharedMemory`) y `__main__.py` (`python -m gravitree.versiones.v1_multiprocessing`, o `build/py/gravitree_multiprocessing` con `make py`).

- **Procesos.** `iniciar` crea un `Pool(p)` con el contexto `spawn` (el mismo en macOS y Linux), y `cerrar` lo termina. Los p hijos calculan y **el principal solo coordina**: reparte las tareas y espera. En v4, en cambio, el principal es el hilo 0 y trabaja como los demás. Así, con p = 1, v1 mide lo que cuesta cada estrategia frente a la secuencial.
- **Lo secuencial.** El principal delega `ordenar`, `construir_arbol`, `kick` y `drift` en un `MotorSecuencial` interno, que es el mismo código ya probado y no una copia. Por eso v1 usa `ordenar_por_clave` (`argsort`) y no el radix, que no se traduce a Python. `kick` y `drift` son O(N) y pesan a lo sumo el 0,3 % del paso.
- **Reparto de `aceleraciones`.** Hay K = `TROZOS_POR_PROCESO` · p trozos contiguos en orden Morton, con `TROZOS_POR_PROCESO = 8`. Se reparten con `Pool.map(…, chunksize=1)`: un hijo que termina toma el trozo siguiente. Con un trozo por proceso, el que cae en la parte densa (cúmulos, concentrado) marcaría el tiempo de todos; con 8, el desbalance queda acotado a un trozo de unas N/(8p) partículas. Más trozos casi no balancean más, y cada uno cuesta un mensaje de ida y vuelta al `Pool`.
- **Estado de los hijos.** Cada hijo tiene un único diccionario privado, `_estado` en `trabajador.py`, que llena el `initializer` del `Pool`: θ, ε, la barrera, los bloques adjuntos y su árbol o su último mensaje. Es el equivalente del `static` privado de C.

**Qué hace cada estrategia en cada fase.** Los tamaños son con N = 200 000: el árbol tiene unos 294 000 nodos de 72 B (unos 21 MB), `pos` y `m` ocupan 6,4 MB, `claves` 1,6 MB y `acc` 4,8 MB.

| Fase | `compartida` | `local` | `mensajes` |
| --- | --- | --- | --- |
| `ordenar` | Principal: la secuencial. Después copia `pos` y `m` a sus bloques (6,4 MB) | Igual, y además copia `claves` (8 MB en total) | Principal: la secuencial. No copia nada |
| `construir_arbol` | Principal: `arbol_construir`. Publica `enteros[:, :n_nodos]` y `reales[:, :n_nodos]` en dos bloques (21 MB, copia local) | Principal y cada hijo **a la vez**: el principal construye el suyo, que el puerto devuelve y `potencial_bh` usa; cada hijo reconstruye el suyo desde los bloques. Se manda una tarea por hijo con `(descriptores, caja)` | Principal: `arbol_construir`. Nada a los hijos |
| `aceleraciones` | Hijos: `acc_rango` por trozos, con el árbol y las partículas de los bloques; cada uno escribe sus filas en el bloque `acc`. El principal copia `acc` a `ps.acc` | Igual, con el árbol propio de cada hijo | El principal serializa con pickle el árbol, `pos` y `m` (27 MB) y manda una copia a cada hijo. Después los trozos, que llevan solo `(desde, hasta)`; los hijos devuelven sus filas de `acc` y el principal las escribe en `ps.acc` |
| `kick`, `drift` | Principal, sobre todo el rango | Igual | Igual |

- **Barrera.** En `local` (la reconstrucción) y en `mensajes` (la recepción), el principal manda p tareas a la vez, y cada una espera en una `Barrier(p)` al terminar. Así ningún hijo puede tomar dos, y cada hijo reconstruye o recibe exactamente una vez por paso. La barrera tiene un timeout, `BARRERA_SEGUNDOS = 60`: un paso con N = 200 000 y p = 1 tarda unos 2 s, así que solo se alcanza si un hijo murió o se colgó. Entonces los demás fallan con `BrokenBarrierError` en vez de esperar para siempre. Si una tarea falla antes de llegar, rompe la barrera (`abort`) para que los demás no esperen.
- **Bloques sin fugas.**
  - Cada bloque tiene un nombre lógico (`pos`, `m`, `claves`, `acc`, `enteros` y `reales`). Si no alcanza, se reemplaza por uno de max(necesario, 2·actual) bytes y **el viejo se cierra y se libera (`close` y `unlink`) en ese momento**.
  - Los hijos ven el nombre nuevo en el descriptor, cierran el viejo y se adjuntan al nuevo.
  - `cerrar` termina el `Pool` y hace `close` y `unlink` de todos los bloques. `simulacion` llama a `cerrar` en un `finally`, y si `iniciar` falla a mitad, libera lo que alcanzó a crear.
  - Con `--estrategia` inválida, `iniciar` termina con código 2 (`MAIN_ERR_PARAMETROS`) antes de crear nada.
- **`comunicacion`.** El principal registra con `medicion_sumar(FASE_COMUNICACION)` lo que él mismo mide: la copia de partículas a los bloques (dentro de `ordenar`), la publicación del árbol (dentro de `construir_arbol`), el pickle del mensaje y la copia de `acc` de vuelta (dentro de `aceleraciones`). `simulacion` lo resta de la fase que lo contiene; S4b, en `test_simulacion.py`, prueba que la resta vale en `ordenar` y en `construir_arbol`. Lo que el principal no ve queda en la fase de la llamada: el envío por el pipe del `Pool`, la deserialización en los hijos y la espera de la barrera.
- **Pruebas** (`tests/python/test_v1_multiprocessing.py`, contra el `MotorSecuencial` de Python):
  - MP1 a MP3: con p de 1 a 4, cada estrategia y θ ∈ {0; 0,5}, `ordenar`, `perm` compuesta en dos pasos y dos pasos completos desde `arbol_crear(1)`, para que el árbol crezca. Todo sale **bit a bit**, también con θ = 0,5, porque el árbol es el de la secuencial y cada partícula se calcula igual.
  - MP4: `--estrategia` inválida termina con código 2.
  - MP5: ciclos `iniciar`/`cerrar` con p = 2, 3 y 1, sin hijos ni bloques huérfanos.
  - MP6: `compartida` con crecimiento, donde los bloques viejos ya no existen en ese momento.
  - MP7: `local` y `mensajes` con un hijo detenido con `SIGSTOP` y la barrera de 2 s: la corrida falla en vez de colgarse.
  - MP8: `comunicacion` > 0 en cada paso.
  - MP9: el ejecutable con `-p 3` da el mismo `--dump-acc` y la misma energía que la secuencial de Python, byte a byte.
- **Matriz.** `tools/matriz_verificacion.sh multiprocessing build/py/gravitree_multiprocessing -r build/py/gravitree_secuencial -p "1 2 4 6" -v "--estrategia compartida" -v "--estrategia local" -v "--estrategia mensajes"`, con la secuencial de Python como referencia. La de C no sirve: por la FMA de clang en arm64 difiere en el último bit. Resultado: 423 filas pasan, 0 fallan y 315 son informativas (`resultados/verificacion_multiprocessing.csv`). La diferencia con la secuencial es 0 en todas, también el p99 y el máximo con θ > 0 y p > 1.

**Decisión de estrategia.**
- Mac Apple A18 Pro (`mac-karen` en `resultados/equipos.csv`), con 2 núcleos de rendimiento y 4 de eficiencia.
- Uniforme, θ = 0,5, 10 pasos, sin `--energy`.
- Segundos de los pasos 1 a 10, de la repetición mediana de 3.
- Speedup frente a la secuencial de Python con el mismo N.
- Registro y comando en `resultados/medicion_v1/` (`python tools/medir_v1.py --equipo mac-karen --reps 3`).

**Esta medición es indicativa:** desde p = 3 los procesos caen en núcleos de eficiencia, más lentos, así que el speedup no mide solo a v1. La oficial va en el PC2, con el mismo comando y su etiqueta en `--equipo`.

| N | Estrategia | p | `orden` | `construccion` | `recorrido` | `integracion` | `comunicacion` | Total | Speedup |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 20 000 | secuencial | 1 | 0,034 | 0,016 | 0,940 | 0,003 | 0 | 0,994 | 1,00 |
| 20 000 | compartida | 1 | 0,034 | 0,016 | 0,952 | 0,003 | 0,001 | 1,006 | 0,99 |
| 20 000 | compartida | 2 | 0,037 | 0,016 | 0,528 | 0,003 | 0,001 | 0,586 | 1,70 |
| 20 000 | compartida | 4 | 0,038 | 0,017 | 0,378 | 0,003 | 0,001 | 0,437 | 2,27 |
| 20 000 | compartida | 6 | 0,041 | 0,020 | 0,329 | 0,004 | 0,002 | 0,395 | **2,51** |
| 20 000 | local | 1 | 0,032 | 0,039 | 1,108 | 0,003 | 0,001 | 1,183 | 0,84 |
| 20 000 | local | 2 | 0,039 | 0,049 | 0,620 | 0,003 | 0,001 | 0,713 | 1,39 |
| 20 000 | local | 4 | 0,041 | 0,060 | 0,417 | 0,003 | 0,001 | 0,522 | 1,90 |
| 20 000 | local | 6 | 0,042 | 0,073 | 0,322 | 0,004 | 0,001 | 0,441 | 2,25 |
| 20 000 | mensajes | 1 | 0,035 | 0,017 | 1,028 | 0,003 | 0,004 | 1,086 | 0,91 |
| 20 000 | mensajes | 2 | 0,040 | 0,018 | 0,699 | 0,003 | 0,004 | 0,765 | 1,30 |
| 20 000 | mensajes | 4 | 0,042 | 0,021 | 0,576 | 0,004 | 0,005 | 0,648 | 1,53 |
| 20 000 | mensajes | 6 | 0,041 | 0,051 | 0,870 | 0,004 | 0,008 | 0,973 | 1,02 |
| 200 000 | secuencial | 1 | 0,336 | 0,171 | 14,48 | 0,008 | 0 | 14,99 | 1,00 |
| 200 000 | compartida | 1 | 0,335 | 0,172 | 14,70 | 0,010 | 0,015 | 15,23 | 0,98 |
| 200 000 | compartida | 2 | 0,345 | 0,177 | 9,97 | 0,012 | 0,016 | 10,52 | 1,42 |
| 200 000 | compartida | 4 | 0,412 | 0,206 | 6,87 | 0,014 | 0,016 | 7,52 | 1,99 |
| 200 000 | compartida | 6 | 0,435 | 0,215 | 5,60 | 0,016 | 0,017 | 6,28 | 2,39 |
| 200 000 | local | 1 | 0,332 | 0,376 | 16,19 | 0,017 | 0,013 | 16,92 | 0,89 |
| 200 000 | local | 2 | 0,342 | 0,366 | 10,21 | 0,013 | 0,007 | 10,94 | 1,37 |
| 200 000 | local | 4 | 0,356 | 0,435 | 6,60 | 0,013 | 0,007 | 7,41 | 2,02 |
| 200 000 | local | 6 | 0,391 | 0,536 | 5,09 | 0,015 | 0,008 | 6,03 | **2,48** |
| 200 000 | mensajes | 1 | 0,336 | 0,171 | 15,27 | 0,008 | 0,037 | 15,83 | 0,95 |
| 200 000 | mensajes | 6 | 0,364 | 0,175 | 7,34 | 0,013 | 0,043 | 7,94 | 1,89 |

Speedup con p = 6 en las dos corridas del Mac (la primera, a las 11:09; la de la tabla, a las 12:28):

| N | Corrida | `compartida` | `local` | `mensajes` |
| --- | --- | --- | --- | --- |
| 20 000 | 1.ª | **2,17** | 1,91 | 1,44 |
| 20 000 | 2.ª | **2,51** | 2,25 | 1,02 |
| 200 000 | 1.ª | **2,34** | 2,15 | 1,75 |
| 200 000 | 2.ª | 2,39 | **2,48** | 1,89 |

- **Por defecto: `compartida`**, por tres razones:
  1. Con N = 20 000 es la más rápida en todo p, en las dos corridas.
  2. Con N = 200 000 la diferencia con `local` es de 3–4 % y cambia de signo entre corridas (2,34 contra 2,15 en la primera y 2,39 contra 2,48 en la segunda, con p = 6), así que está dentro del ruido de este Mac.
  3. `local` construye p + 1 árboles por paso: (p + 1) × 21 MB y el mismo trabajo repetido. Es un costo que crece con p y que empeora cuando p + 1 pasa del número de núcleos. `compartida` construye uno solo, y todo lo que copia el principal (partículas, árbol y `acc`) cuesta menos de 2 ms por paso con N = 200 000, el 0,3 % del paso con p = 6.
- **`local`.** Su `construccion` pasa de 0,38 s (p = 1) a 0,54 s (p = 6) con N = 200 000, porque el principal espera la reconstrucción más lenta y p + 1 construcciones a la vez compiten por los núcleos y por el ancho de banda de memoria. Su `recorrido` es algo menor que el de `compartida` con N = 200 000 (5,09 contra 5,60 s con p = 6), y eso compensó la construcción en la segunda corrida, pero no en la primera.
- **`mensajes` es la peor y deja de escalar.** Lo que mide el principal, el pickle y la copia de `acc`, es poco: unos 4 ms por paso con N = 200 000. Lo caro es lo que no ve el principal: enviar 27 MB a cada hijo por el pipe del `Pool`, de uno en uno, y deserializarlos. Eso va en `recorrido`, que con p = 6 suma 1,7 s más que en `compartida` en los 10 pasos. Con N = 20 000 no gana nada entre p = 4 y p = 6 (0,648 contra 0,973 s en esta corrida). Por eso quedó como la estrategia acotada: tiene las mismas pruebas y la misma matriz que las otras dos, pero con N = 200 000 solo se mide con p ∈ {1, 6}.
- **Fracción secuencial.** `orden` + `construccion` en el principal son ≈ 3 % del paso con N = 200 000 y p = 1 (2,9 % y 3,4 % en dos corridas; ≈ 5 % con N = 20 000). Con p = 6 ya son el 9–10 %, porque `recorrido` se reparte y ellas no. La cota de Amdahl con p = 6 es 1/(0,03 + 0,97/6) ≈ 5,2. Los ≈ 2,4 medidos están lejos de esa cota, sobre todo por los núcleos de eficiencia de este equipo, así que el PC2 dirá cuánto se acerca. Con p = 1 de `compartida`, tener procesos cuesta entre 0 % y 2 % con N = 200 000 y entre 1 % y 8 % con N = 20 000, según la corrida.
- **La medición del Mac es indicativa:** dos corridas iguales dieron speedups distintos hasta en un 30 % (mensajes, N = 20 000, p = 6: 1,44 y 1,02). La decisión se confirma con `tools/medir_v1.py` en el PC2; si allí `local` gana por más que la variación entre repeticiones, se cambia el valor por defecto.

### Plan de paralelización de v2

**Estado:** implementado (rama `feat/v2-mpi`, pasos 1 a 15), con las pruebas MPI0–MPI13, E7c y T4 y la matriz de verificación (`PLAN_DESARROLLO.md`, sección 8). La tabla por fase conserva las estimaciones del plan; lo medido está en «Lo medido», más abajo (Mac Apple A18 Pro, Open MPI 5.0.11 de Homebrew, mpi4py 4.1.2). Falta la medición en el PC2.

v2 reparte las partículas por tramos de la curva Morton: cada proceso de MPI tiene las suyas, construye su árbol local y recibe de los demás **solo la parte de sus árboles que pide θ**, el árbol esencial (LET, de `celdas_para_caja`). No se replica ni el árbol ni las partículas. Archivos en `python/gravitree/versiones/v2_mpi/`:

- `motor.py`: `MotorMPI`.
- `particulas_locales.py`: buffers con capacidad, vistas `[:n]` y el primer reparto.
- `particion.py`: la bisección de los separadores.
- `intercambio.py`: la partición y el `Alltoallv` de `ordenar`, y el intercambio de la LET de `construir_arbol` (`Allgather` de las cajas, empaque por destino, `Alltoall` y `Alltoallv`); sale de `motor.py` para que cada módulo quede corto.
- `esencial_local.py`: el empaque de la LET y el árbol combinado, sin MPI (E7c los compara bit a bit con la simulación de E7).
- `reunion.py`: el `reunir` al 0 (sale de `motor.py`, como el intercambio; el indicador `reunido` y la vuelta a `[:n0]` siguen en el motor).
- `opciones.py`: la validación de `-p`, `--particion` y `--medir-bytes`, y los contadores de `--medir-bytes`, sin MPI.
- `calentar.py`: compila la caché de Numba con un solo proceso.
- `__main__.py`: `python -m mpi4py -m gravitree.versiones.v2_mpi`, o `build/py/gravitree_mpi` con `make py`.

Todo lo de MPI vive ahí: el dominio no importa MPI y `aplicacion` no nombra versiones.

**Qué hace cada proceso en cada fase.** Los tamaños son con N = 200 000 y p = 4, así que n ≈ 50 000 por proceso y N_remoto = 150 000. Un nodo del árbol ocupa 72 B (4 int64 y 5 float64), y el árbol global tiene unos 294 000 nodos (≈ 21 MB). **Después de `reunir`, toda llamada del `Motor` salvo `reunir` y `cerrar` (`ordenar`, `construir_arbol`, `aceleraciones`, `kick` y `drift`) empieza volviendo a la vista `[:n0]`** de su tramo; es O(1).

| Fase | Qué calcula cada proceso | Qué se comunica (mpi4py; bytes) | `medicion_sumar(FASE_COMUNICACION)` |
| --- | --- | --- | --- |
| `iniciar` | Guarda θ y ε y valida `--particion` y `--medir-bytes`. Toma `size` y `rank` de `COMM_WORLD`, sin `Dup` (decisión n). Si `par.p != size`, sale con código 2 (ver «Salida con error»). Deja `repartido = reunido = False` y los buffers sin reservar | nada (`Barrier` si hay error) | nada |
| `ordenar` | **1ª vez:** si N < p, sale con código 1. Si no, se queda con las filas `[N·r/p, N·(r+1)/p)` del archivo, copiadas a sus buffers, con `perm` = esas filas. **Siempre:** `caja_ajustada(pos, 0, n)`; la caja global es `caja_raiz` de los 2 puntos extremos globales, igual bit a bit a `caja_raiz` de las N. `claves_morton`, `ordenar_por_clave` y `permutar` en `[0, n)`; la bisección de los separadores; el intercambio; y otra vez `claves_morton`, `ordenar_por_clave` y `permutar` en `[0, n_nuevo)`, que mezcla los tramos recibidos | `Allreduce(MIN)` de 6 float64 (los mínimos y −máximos): 48 B. Bisección: ≤ 63 `Allreduce(SUM)` de p − 1 int64 (≈ 1,5 KB) y un `Allgather` de las cuentas iguales para desempatar. `Alltoall` de cuentas: 32 B. Dos `Alltoallv`: float64 (k, 7) con pos, v y m, e int64 con `perm`, **64 B por partícula que migra**. En el primer paso migra ≈ 75 %: ≈ 2,4 MB enviados y recibidos por proceso (9,6 MB en total). Después, solo las que cruzan un borde (estimado < 1 %, < 32 KB por proceso; medido: 0 o 1 partícula por proceso y paso, ver «Lo medido») | cada llamada MPI |
| `construir_arbol` | `arbol_construir` local en `[0, n)`, que se devuelve a `simulacion`. Por cada caja remota, `celdas_para_caja(arbol, caja_r, θ, …)` en dos pasadas, y se empacan las celdas aceptadas como pseudopartículas (cm, masa) y las partículas de las hojas como (pos, m). Con lo recibido, el **árbol combinado**, privado del motor: locales y LET en buffers, con `claves_morton`, `ordenar_por_clave`, `permutar` y `arbol_construir` sobre n + \|LET\| | `Allgather` de 7 float64 por proceso (la caja ajustada y el `n_nodos` del árbol local): 224 B. `Alltoall` de cuentas. `Alltoallv` de la LET, float64 (k, 4), 32 B por pseudopartícula: ≈ 0,34–0,39 × 150 000 ≈ 51 000–58 000, es decir ≈ 1,6–1,9 MB recibidos por proceso (cota de E3 con N = 20 000). Replicar los árboles locales de los demás costaría ≈ 16 MB por proceso | las 3 llamadas |
| `aceleraciones` | `acc_indices(arbol_combinado, …, locales, 0, n, θ, ε, …)` sobre las posiciones de las locales en el arreglo combinado, y se copian a `ps.acc` | nada | nada |
| `kick`, `drift` | `kick` y `drift` del dominio en `[0, n)` | nada | nada |
| `reunir` | Idempotente: si ya está `reunido`, no hace nada (con `--dump-acc` y `--energy`, el paso 0 la llama dos veces). Si no, el 0 junta las N en sus buffers: su tramo es el primero, así que quedan en orden Morton global. Los demás no cambian, y el `ordenar` siguiente no tiene que repartir nada | `Gather` de n (p int64) y `Gatherv` con `IN_PLACE` en el 0 de float64 (n, 10) con pos, v, acc y m, más `perm` y `claves`: 96 B por partícula. El 0 recibe ≈ 14,4 MB | nada: `simulacion` anota el `reunir` final entero en `comunicacion`, y los de `--energy` y `--dump-acc` no se cronometran |
| `cerrar` | Libera los buffers. **Nunca se comunica**: `simulacion` lo llama en un `finally`, y si un proceso llega por un error, un colectivo lo dejaría esperando frente a los demás. Con `--medir-bytes`, imprime su línea | nada | nada |

**Decisiones.**

- **a. Orden local.** Cada proceso ordena sus n claves con `ordenar_por_clave` (`argsort` estable); el radix no se traduce a Python (módulo `orden`).
- **b. Partición por conteo exacta, por bisección.**
  - El tramo k tiene las partículas de posición global `[N·k/p, N·(k+1)/p)`.
  - Con las claves locales ya ordenadas, cada separador se busca por bisección sobre `[0, 2⁶³)`: en cada iteración, cada proceso cuenta con `searchsorted` cuántas claves tiene por debajo de los p − 1 candidatos, y un `Allreduce(SUM)` da las cuentas globales. Son a lo sumo 63 iteraciones.
  - **Desempate determinista:** el orden total es (clave, proceso, posición local), el de un ordenamiento estable de la concatenación por procesos. Si un separador cae entre claves iguales a K, las que faltan se toman en orden de proceso, con un `Allgather` de cuántas iguales a K tiene cada uno. Con p = 1 es el `argsort` estable de la secuencial.
  - **Qué viaja:** pos, v y m (float64, k × 7) y `perm` (int64), que tiene que viajar para que `perm[k]` siga siendo la fila del archivo. Las claves se calculan de nuevo con la misma caja (salen idénticas). `acc` no viaja, porque `aceleraciones` la reescribe antes del segundo *kick*.
  - La bisección recibe una función `contar_global(candidatos)`, para probarla sin MPI con p procesos simulados (prueba MPI-B).
  - Se descartaron el `Allgather` de todas las claves (replica N claves y su orden en cada proceso: 1,6 MB por paso), el histograma de los bits altos (aproximado; en «concentrado» casi todo cae en pocas casillas) y el muestreo (aproximado en ±N/s).
- **c. n variable.** Buffers con capacidad, que crecen a max(2·capacidad, necesario) como el árbol, y vistas `[:n]` (regla para v2 en el módulo 1). `arbol_crear(ps.n)` de `simulacion` recibe la N global, porque cada proceso leyó el archivo completo: sobra memoria (≈ 50 MB por proceso con N = 200 000) y no hace falta tocar `simulacion`.
- **d. Fuerzas remotas: árbol combinado con `acc_indices`.**
  - Las pseudopartículas de la LET entran al árbol como partículas, junto con las locales, ordenadas por clave con la caja global.
  - Las locales ya no son contiguas: el cm de una celda remota cuyo cubo corta el borde entre dos tramos puede tener una clave dentro del tramo local. Por eso las recorre `acc_indices`, con la lista de sus posiciones.
  - La regla de la celda propia queda igual, porque `i` es un índice del arreglo combinado. Con p = 1 la LET está vacía y `acc_indices` con la identidad da lo mismo que `acc_rango`.
  - Se descartaron:
    - la suma directa contra la LET, como en E2: 50 000 × 51 000 ≈ 2,6·10⁹ interacciones por proceso y paso, unas 75 veces las ≈ 3,4·10⁷ de un cuarto del árbol global (678 por partícula con θ = 0,5), ≈ 28 s por paso;
    - un árbol aparte con solo la LET, que necesitaría una regla geométrica nueva para destinos que no están en el árbol.
  - **Condición para seguir: la prueba E7** (dominio, 4 procesos simulados como E2, en las tres distribuciones). Con θ = 0, máximo < 10⁻¹² contra `acc_directa`. Con θ = 0,5, la mediana y el p99 ≤ 1,1 veces los del árbol global. Reporta además el promedio de interacciones por partícula local en el árbol combinado frente al árbol global, y el tamaño del árbol combinado (n + \|LET\|). **Si las interacciones pasan de 1,5 veces las del árbol global, se para y se vuelve a decidir (d).**
  - **Resultado de E7: pasa** (`tests/python/test_esencial.py`, ayudante `simular_combinado` de `apoyo.py`). En los tres conjuntos de N = 2000 con p = 4, y en uniforme y Plummer con N = 20 000 (E7b):
    - con θ = 0, el error máximo contra `acc_directa` es 0;
    - con θ = 0,5, la mediana y el p99 son los del árbol global en sus tres cifras;
    - las interacciones de cada partícula local en el árbol combinado son **exactamente** las del árbol global (razón 1,0000 por proceso y total, también con θ = 0,7 y 0,9 y con p ∈ {2, 8}), y la aceleración difiere en ≈ 10⁻¹³–10⁻¹¹ en valor absoluto, solo por el orden de las sumas. No se llega al límite de 1,5.
- **e. Una caja por proceso.** Una sola `caja_ajustada` (con la limitación \|LET\|/N_remoto ≤ 1 del módulo `esencial`). Varias cajas en un solo recorrido quedan como extensión, con su especificación antes.
- **f. Primer reparto.** `main_gravitree` no cambia: cada proceso lee las N filas, y en el primer `ordenar` se queda con un bloque de filas y suelta el resto. El primer `Alltoallv` es grande, pero cae en el paso 0, y las mediciones usan los pasos 1 a 10.
- **g. Salidas y `reunir`.**
  - `main_gravitree(motor, argv, escribe=rank == 0)` (módulo 12): solo el 0 escribe, y los demás llaman a `reunir` en los mismos momentos.
  - Después de `reunir`, el 0 tiene las N hasta la próxima llamada del `Motor`, que vuelve a `[:n0]`. Los demás no cambian.
- **h. Energía con N > `ENERGIA_N_DIRECTA`.** Si existe `reunir` (MPI y CUDA), el potencial con árbol usa un árbol nuevo de las partículas reunidas (módulo 12), en Python y en C; en CUDA, `cuda_reunir` baja lo que necesita ese árbol y no arma uno propio (nota del módulo 12). Los procesos distintos del 0 calculan una energía local que se descarta; va en paralelo con la del 0, así que no suma tiempo de pared.
- **i. Medición.**
  - Al CSV van los tiempos del proceso 0, sin `Barrier`. La espera de un proceso desbalanceado queda en la `comunicacion` del colectivo siguiente (el `Allreduce` de la caja o el `Alltoallv` de la LET).
  - **`--medir-bytes`:** cada proceso acumula, en todos los pasos:
    - `bytes_let`: los bytes que recibe en los `Alltoallv` de la LET;
    - `bytes_migracion`: los que recibe en los `Alltoallv` de `ordenar`;
    - `bytes_arboles_remotos`: lo que costaría recibir los árboles locales de los demás, Σ_{q ≠ r} `n_nodos_q` × 72 B, con el `n_nodos` del **árbol local** de cada proceso (el que devuelve `construir_arbol`, no el combinado), que llega en el `Allgather` de las cajas.
  - Solo cuenta lo recibido de **otros** procesos: lo propio no viaja. `razon` se imprime con `%.17g`, como la `fraccion` de `--medir-reserva`, y es 0 si no hay árboles remotos (p = 1).
  - Al cerrar, cada proceso imprime su línea (formato en «Parámetros propios»), y la prueba las ordena.
- **j. `-p` y ejecución.**
  - Si `-p` no coincide con el tamaño del comunicador, código 2.
  - `build/py/gravitree_mpi` lee `-p`/`-p=` (1 por defecto), calienta la caché y hace `exec mpirun $(MPIRUN_OPCIONES) -n $p python -m mpi4py -m gravitree.versiones.v2_mpi "$@"`.
  - En el Makefile, `MPIRUN_OPCIONES ?= --oversubscribe`. En este Mac, `-n 7` falla sin esa opción (6 núcleos). Con MPICH, que no la tiene, se usa `make py MPIRUN_OPCIONES=`, y va en el README.
- **k. `--particion {conteo,costo}`.** El mínimo es `conteo`. Bosquejo de `costo`: el peso de cada partícula son sus interacciones del paso anterior (`acc_indices` las escribe), viajan con ella, y la bisección suma pesos en vez de cuentas; el primer paso pesa 1, como `conteo`. Un valor inválido termina con código 2 en `iniciar`, antes de cualquier colectivo de trabajo. **Hasta el paso 16, `costo` también termina con código 2** («no implementada todavía»).
- **l. N < p.** Se rechaza: el primer `ordenar` termina con código 1 y un mensaje. Con N ≥ p, la partición exacta nunca deja un proceso vacío, y `reunir` no vacía a nadie, así que no hay guardas para procesos vacíos (`caja_ajustada` y `arbol_construir` exigen n ≥ 1). Las hojas de nivel 21 con claves iguales repartidas entre dos procesos dan fuerzas correctas: para la caja del otro proceso, d ≈ 0, así que la hoja viaja como partículas y se suma directo.
- **m. El intercambio de la LET va en `construir_arbol`**, para que `recorrido` sea solo `acc_indices`, como en las otras versiones. **Por eso la `construccion` de v2 no se compara uno a uno con la de v3 y v4:** incluye `celdas_para_caja`, el empaque de la LET y dos árboles (el local y el combinado).
- **n. Sin `Dup`.** El motor usa `MPI.COMM_WORLD` directamente. `Comm.Free` es colectivo, así que liberar un comunicador propio en `cerrar` rompería la regla de que `cerrar` nunca se comunica.
- **o. Con p = 1, `ordenar` no llama a `particion_conteo` ni hace intercambio**: el resto del camino (el `Allreduce` de la caja, `claves_morton`, `ordenar_por_clave` y `permutar`) es el mismo.
- **p. Con p = 1 no hay LET:** el árbol combinado **es** el local, y `locales = arange(n)`, sin reconstruir nada. `aceleraciones` es entonces `acc_indices` con la identidad, que da lo mismo que `acc_rango` (F8).

**Salida con error.** Comprobado con `mpirun -n 2` (paso 0b):

| Caso | Con `python -m mpi4py` | Sin el runner |
| --- | --- | --- |
| Todos hacen `sys.exit(2)` | código 2, termina en 0,9 s | — |
| Solo el 0 hace `sys.exit(2)` y el otro espera en un `Allreduce` | código 2 | **se cuelga** |
| Solo el 1 lanza una excepción | código 1, con el traceback | **se cuelga** |
| El 0 llama a `Abort(3)` | código 3 | — |

- **Siempre con el runner de mpi4py** (`python -m mpi4py -m …`), en el envoltorio y en las pruebas. El runner convierte un `SystemExit` con código distinto de 0, o una excepción sin atrapar, en `MPI_Abort(código)`, y Open MPI mata a los demás procesos y devuelve ese código. Sin el runner, un error en un solo proceso deja a los demás esperando para siempre.
- **Código 2** (parámetros): `cli_leer` falla, `--particion` o `--medir-bytes` no sirven, o `-p` no coincide con el tamaño. Todos los procesos llegan a la misma conclusión, porque leen el mismo `argv`, y salen con `sys.exit(2)`.
- **Código 1** (ejecución): N < p en el primer `ordenar`, o un error de lectura o escritura. Si solo el 0 falla al escribir, su `sys.exit(1)` aborta a los que esperan en un colectivo. Una excepción inesperada también da 1. El `__main__` es de una línea, como el de las otras versiones, y no llama a `Abort` por su cuenta.
- **Mensajes propios de v2** (código 2 de `iniciar` y código 1 de N < p): el primer proceso que sale aborta a los demás y puede matar al 0 antes de que imprima. Por eso el 0 imprime con `flush`, después hay un `Barrier`, y luego todos hacen `sys.exit`. Todos llegan al `Barrier` porque evalúan la misma condición, así que el mensaje sale una sola vez.
- Los mensajes de `cli_leer` vienen del `main` común y salen de 1 a p veces: cada proceso imprime antes de su propio `exit`, así que al menos uno siempre aparece. Se acepta.
- Open MPI agrega a stderr un aviso de unas 15 líneas (`MPI_ABORT was invoked…`). Las pruebas revisan el código de salida y que el mensaje aparezca, no el stderr completo, y ninguna lee stdout, donde Open MPI a veces agrega `\x1b[0m`.

**Calentar la caché de Numba.**

| Corrida (N = 500) | Tiempo de pared |
| --- | --- |
| Caché vacía, `mpirun -n 4` (3 veces) | 7,0–7,9 s: los 4 procesos compilan a la vez |
| La misma, repetida | 0,7–1,0 s |
| Caché vacía, con un solo proceso | 5,2 s |
| Después, `mpirun -n 4` | 0,8 s |

- En las tres corridas en frío nada falló ni se corrompió: los mismos resultados y los mismos archivos de caché. Tres corridas no prueban que no haya una carrera, así que la caché **se calienta siempre con un solo proceso antes de `mpirun`**: en el envoltorio, en cada corrida (≈ 0,4 s con la caché caliente, fuera de lo que se mide; Numba invalida la caché cuando cambia un archivo fuente), y en el ayudante de pytest, una vez por sesión.
- `python -m gravitree.versiones.v2_mpi.calentar` **llama** con datos pequeños a toda función de Numba que corre en un proceso de v2, porque Numba compila en la primera llamada y por tipos: las del motor (`caja_ajustada`, `caja_raiz`, `claves_morton`, `permutar`, `arbol_construir`, `celdas_para_caja`, `acc_indices`), las de `simulacion` (`cinetica`, `potencial_directa`, `potencial_bh`, el `arbol_construir` de (h), `kick` y `drift`), y cada variante de tipos que se use (por ejemplo, `interacciones` como `None` o como arreglo, en `acc_indices` y en `acc_rango` si se usa).
- Prueba MPI13: con `NUMBA_CACHE_DIR` en `tmp_path`, después de calentar, una corrida de v2 no escribe ningún `.nbi` ni `.nbc` nuevo.

**Pruebas previstas.**

- **Sin MPI:**
  - F8: `acc_indices`, en Python y en C.
  - E7: la condición de (d).
  - MPI0: `caja_raiz` de los 2 extremos es igual a `caja_raiz` de todas.
  - MPI-B: la bisección con p procesos simulados.
  - S8: la energía después de un `reunir` que cambia n, en Python y en C.
  - S9: `escribe=False`.
- **Con `mpirun`** (desde pytest con `subprocess`, sin importar `mpi4py.MPI` en el proceso de pytest, con timeout; se saltan con el motivo si falta `mpirun` o `mpi4py`):
  - MPI1: con `-n 1`, el `--dump-acc` y la energía son iguales byte a byte a los de la secuencial de Python.
  - MPI2: θ = 0 con n ∈ {1, 2, 4}, máximo < 10⁻¹⁰ contra `acc_directa`.
  - MPI3: θ = 0,5, la mediana y el p99 ≤ 1,1 veces los de la secuencial.
  - MPI4: con las filas del archivo mezcladas, `--dump-acc` sigue en el orden del archivo.
  - MPI5: energía; con N = 6000, la fila del paso 0 es igual bit a bit a la de la secuencial.
  - MPI6: código 2 para `-p` y `--particion`.
  - MPI7: `--medir-bytes`.
  - MPI8: `iniciar` y `cerrar` repetidos.
  - MPI9: N < p da código 1; partículas repetidas repartidas; determinismo.
  - MPI10: `ordenar` igual al de la secuencial, con cuentas exactas.
  - MPI11: `comunicacion` > 0, y las filas de tiempos una sola vez, con N global y p = `size`.
  - MPI12: después de `reunir`, cada llamada del `Motor` vuelve a `[:n0]`, con un orden de llamadas distinto al de `simulacion`.
  - MPI13: calentar.
- **Matriz:** `tools/matriz_verificacion.sh mpi build/py/gravitree_mpi -r build/py/gravitree_secuencial -p "1 2 4" -c esencial`. La opción nueva `-c esencial` aplica el criterio de v2 de `PLAN_DESARROLLO.md`, sección 8:
  - p = 1: bit a bit con la referencia;
  - p > 1: con θ = 0, el máximo contra la suma directa; con θ > 0, la mediana y el p99 contra la suma directa ≤ 1,1 veces los de la referencia;
  - la diferencia de energía con la referencia es informativa.

  **Resultado:** 114 filas pasan, 0 fallan y 42 son informativas (resumen en `PLAN_DESARROLLO.md`, sección 8). **Mutación** (en un clon, no se subió): un motor en el que los procesos distintos del 0 descartan la LET que les manda el 0 hace que la matriz termine con código 1, con 66 filas que fallan, todas con p > 1: las 36 de `-c esencial` (mediana y p99, en las tres distribuciones, los tres θ > 0 y p ∈ {2, 4}), las 6 de máximo con θ = 0 (error de hasta ≈ 10), 16 de mediana de verifica y 8 de energía. Con p = 1 no cambia nada, porque no hay LET.

**Lo medido** (Mac Apple A18 Pro, Open MPI 5.0.11, mpi4py 4.1.2).

- **Bytes de `ordenar` por llamada**, con N = 20 000 uniforme, filas barajadas y `-n 4` (lo que envía y recibe cada proceso):

  | Llamada | Bytes | En el primer `ordenar` | En el segundo (dt = 0,001, v ~ N(0; 0,05)) |
  | --- | --- | --- | --- |
  | `Allreduce(MIN)` de la caja | 48 B | 1 vez | 1 vez |
  | `Allreduce(SUM)` de la bisección | 24 B (p − 1 = 3 int64) | 63 veces | 63 veces |
  | `Allgather` de las iguales | 24 B enviados, 96 B recibidos | 1 vez | 1 vez |
  | `Alltoall` de las cuentas | 32 B | 1 vez | 1 vez |
  | `Alltoallv` (k, 7) de pos, v y m | 280 000 B en total, con lo propio | 208–212 KB de otros procesos | 0–56 B de otros |
  | `Alltoallv` de `perm` | 40 000 B en total, con lo propio | 29,7–30,3 KB de otros | 0–8 B de otros |

  En el primer paso migra ≈ 75 % (≈ 3750 de 5000 partículas por proceso, 64 B cada una); después, **0 o 1 partícula por proceso y paso**: la estimación de < 1 % era holgada.
- **`--medir-bytes`** con N = 20 000, `-p 4`, filas barajadas y 3 pasos (4 llamadas a `construir_arbol` y a `ordenar`, contando el paso 0), una línea por proceso (prueba MPI7):

  | Distribución | Proceso | `bytes_let` | `bytes_arboles_remotos` | `razon` | `bytes_migracion` |
  | --- | --- | --- | --- | --- | --- |
  | uniforme | 0 | 797 088 | 6 360 048 | 0,125 | 240 768 |
  | uniforme | 1 | 1 298 272 | 6 354 576 | 0,204 | 244 608 |
  | uniforme | 2 | 499 584 | 6 339 312 | 0,079 | 240 576 |
  | uniforme | 3 | 413 568 | 6 351 336 | 0,065 | 242 176 |
  | Plummer | 0 | 1 144 800 | 6 428 448 | 0,178 | 242 816 |
  | Plummer | 1 | 1 560 896 | 6 426 000 | 0,243 | 249 728 |
  | Plummer | 2 | 1 748 640 | 6 420 816 | 0,272 | 245 824 |
  | Plummer | 3 | 1 919 488 | 6 423 768 | 0,299 | 244 992 |

  - En Plummer, el proceso 3 recibe 1 919 488 / 4 / 32 ≈ 14 996 filas por paso de las 15 000 partículas remotas: \|LET\|/N_remoto ≈ 1,00, como en la tabla de `medir_let.py`.
  - **`razon` está en bytes y no llega a 1** aunque la LET tenga todas las remotas: una fila de la LET son 32 B y un nodo 72 B, y el árbol local tiene ≈ 1,49 nodos por partícula, así que el máximo es 32 / (72 × 1,49) ≈ 0,30. Recibir la LET cuesta entre 6,5 % y 30 % de lo que costaría replicar los árboles remotos.
- **Diferencia de energía con la referencia en la matriz** (cúmulos con θ = 0,5: 2,5·10⁻⁹; concentrado con θ = 0,7: 2,9·10⁻⁷; en las demás filas ≤ 4·10⁻¹⁴). Comprobado con `-p 4` contra la secuencial de Python, N = 2000, semilla 42, dt = 0,001:
  - **En el paso 0 ninguna partícula difiere más de 10⁻¹⁰** (\|a_v2 − a_sec\| / \|a_sec\|): en cúmulos con θ = 0,5, máximo 1,1·10⁻¹³ y p99 2,5·10⁻¹⁴; en concentrado con θ = 0,7, máximo 4,7·10⁻¹³ y p99 2,2·10⁻¹³. Es el orden de v3 y v4 frente a la secuencial (0 partículas > 10⁻¹⁰, máximo hasta 2,2·10⁻¹²): solo redondeo del cm.
  - **La diferencia aparece de golpe en un solo paso y después crece:** se mantiene en el redondeo (≤ 10⁻¹³) hasta el paso 43 en cúmulos y el 30 en concentrado, y en el paso siguiente la energía cinética salta cinco órdenes (cúmulos, paso 44: de 1,4·10⁻¹⁶ a 5,9·10⁻¹¹; concentrado, paso 31: de 5·10⁻¹⁴ a 1,7·10⁻⁸); al paso 100 llega a 2,5·10⁻⁹ y 2,7·10⁻⁷. Un salto discreto en la cinética es un *kick* con una aceleración distinta en ese paso: una celda que estaba justo en el borde de lado² < θ²·r² se abre en una versión y se acepta en la otra, por el redondeo distinto del árbol combinado (la explicación del criterio del p99 de `PLAN_DESARROLLO.md`, sección 8). No es un error de v2, y por eso la diferencia de energía es informativa.
- **Medición indicativa del Mac** (N = 200 000 uniforme, θ = 0,5, pasos 1 a 3, sin `--energy`, una sola corrida; tiempos del proceso 0, en segundos):

  | Versión | `orden` | `construccion` | `recorrido` | `integracion` | `comunicacion` | Total | Speedup |
  | --- | --- | --- | --- | --- | --- | --- | --- |
  | Secuencial (Python) | 0,098 | 0,053 | 4,314 | 0,004 | 0 | 4,469 | 1,00 |
  | v2, p = 1 | 0,065 | 0,054 | 4,238 | 0,004 | 0,006 | 4,367 | 1,02 |
  | v2, p = 2 | 0,074 | 0,079 | 2,677 | 0,004 | 0,044 | 2,879 | 1,55 |
  | v2, p = 4 | 0,037 | 0,061 | 1,922 | 0,004 | 0,067 | 2,091 | 2,14 |

  La comunicación es menos del 4 % del paso. El `recorrido` con p = 4 (1,92 s) está lejos del ideal (≈ 1,08 s): desde p = 3 los procesos caen en los núcleos de eficiencia de este Mac. No sirve para el informe: la medición de verdad es la del PC2.
- **\|LET\|/N_remoto con N = 200 000**: medido con `tools/medir_let.py` (procesos simulados sin MPI, θ = 0,5; Mac Apple A18 Pro). \|LET_k\|/N_remoto es el tamaño de la LET que recibe el proceso k dividido entre N − n_k, y «combinado/global» es la razón de interacciones por partícula local:

  | Distribución | p | \|LET\|/N_remoto (promedio; máximo) | n_k + \|LET\| (mín–máx) | combinado/global | `acc_indices` (máx. por proceso) frente a `acc_rango` global / p |
  | --- | --- | --- | --- | --- | --- |
  | uniforme | 2 | 0,19; 0,25 | 113 251–125 448 | 1,0000 | 0,74 s frente a 0,71 s |
  | uniforme | 4 | 0,23; 0,50 | 64 290–125 448 | 1,0000 | 0,36 s frente a 0,35 s |
  | uniforme | 8 | 0,21; 0,57 | 36 603–125 448 | 1,0000 | 0,18 s frente a 0,18 s |
  | Plummer | 2 | 0,64; 1,00 | 127 159–199 933 | 1,0000 | 1,76 s frente a 1,71 s |
  | Plummer | 4 | 0,56; 1,00 | 88 602–199 933 | 1,0000 | 0,89 s frente a 0,86 s |
  | Plummer | 8 | 0,42; 1,00 | 58 880–199 867 | 1,0000 | 0,45 s frente a 0,43 s |

  - El recorrido no cuesta más que el del árbol global repartido.
  - El costo está en la LET: en Plummer, el proceso del núcleo recibe casi todas las remotas (máximo ≈ 1,00), por la limitación \|LET\|/N_remoto ≤ 1 de una sola caja ajustada (decisión e). Con p = 4 y N = 200 000 eso es ≈ 150 000 × 32 B ≈ 4,8 MB recibidos por ese proceso en cada paso, más que los 1,6–1,9 MB estimados en la tabla por fase con la cota de E3.

- **Escalado de la fase 6** (`resultados/escalado/<equipo>/mpi/`): con N = 200 000, v2 escala como las demás hasta p = 4 y se separa desde p = 6 en cúmulos, donde la `comunicacion` del proceso 0 salta (pc1-karen: 0,33 a 2,43 s).
- **Balance de la partición por conteo**: medido con `tools/medir_balance_mpi.py DATOS…` (sin MPI). El costo de una partícula son sus interacciones en `acc_rango` con el árbol global (en el combinado son las mismas, E7), y el tramo del proceso k son las posiciones [N·k/p, N·(k+1)/p) del orden Morton. En cúmulos, el máximo sobre el promedio pasa de 1,02 (p = 4) a 1,18 (p = 6): un separador cae dentro de un cúmulo. La espera del proceso 0 que eso predice, (máximo − propio) / máximo, es la fracción `comunicacion` / (`recorrido` + `comunicacion`) medida en pc1-karen con p = 4 a 16, con 0,03 de diferencia como máximo: el salto es desbalance, no volumen de la LET. Detalle en `resultados/medicion_balance_mpi/README.txt`.

**Lo que falta medir.**

- La asignación de procesos a núcleos: en este Mac, desde p = 3 los procesos caen en núcleos de eficiencia, y la asignación que hace Open MPI por defecto también puede influir.

### Plan de paralelización de v3 y v4

v4 copia el plan de v3 fase por fase: los mismos trozos, en el mismo orden y con barreras en los mismos lugares, para que la comparación solo cambie la herramienta. El reparto fijo es `trozo(n, t, p)`: partes contiguas `[n·t/p, n·(t+1)/p)` en el orden de los hilos, igual en las dos. Por eso las sumas prefijas por bloques dan lo mismo en v3 y en v4 con el mismo p, y lo único que se aparta de la secuencial (dentro de `TOL_SUMAS` = 10⁻¹²) es la masa y el cm con p > 1.

| Fase | Qué se reparte | Cómo en v3 (OpenMP) | Cómo en v4 (pthreads) | Qué queda secuencial |
| --- | --- | --- | --- | --- |
| `ordenar` 1: claves | `claves_morton` y `orden` identidad, un trozo fijo por hilo | `omp parallel`; barrera implícita al final | tarea `TAREA_CLAVES`; barrera de salida | `asegurar_buffers` y `caja_raiz` (O(N)) |
| `ordenar` 2: radix (8 pasadas) | `radix_histograma` y `radix_dispersar`, un trozo fijo y un histograma por hilo | en una región: `omp barrier` tras el histograma, `omp single` para el scan (barrera implícita) y `omp barrier` tras dispersar | tarea `TAREA_RADIX`: barrera, el hilo 0 hace el scan, barrera, dispersar, barrera | scan de los 256 × p histogramas en orden (dígito, hilo) |
| `ordenar` 3: permutar | las 10 columnas y `perm`, un trozo fijo por hilo | en una región: `omp barrier` entre `permutar` y la copia de vuelta de cada columna, y entre leer y escribir `perm` | tarea `TAREA_PERMUTAR`, con las mismas barreras | — |
| `construir_arbol`: prefijas | `prefijas_terminos`, `prefijas_scan_bloque` y `prefijas_desplazar`, un bloque por hilo | en una región: `omp barrier` entre el scan local y la base (suma de los ≤ p − 1 totales anteriores) | tarea `TAREA_PREFIJAS`, con la misma barrera | `arbol_preparar` y `arbol_escribir_raiz` (O(1)) |
| `construir_arbol`: niveles | `arbol_contar_hijos` y `arbol_escribir_hijos`, un trozo fijo de la frontera por hilo | dos `omp parallel` por nivel; barrera implícita al final de cada uno | dos tareas por nivel, `TAREA_CONTAR` y `TAREA_ESCRIBIR` | `arbol_reservar_nivel` (la fracción serial, se mide con `--medir-reserva`) y `arbol_avanzar_nivel` |
| `aceleraciones` | `acc_rango`, en trozos de `--chunk` partículas (64) | `omp parallel for schedule(runtime)`: `dynamic, 64` por defecto; `--schedule static` lo cambia | tarea `TAREA_ACELERACIONES`: cola de trozos con un contador atómico (`atomic_fetch_add`); siempre dinámica, sin `--schedule` | — |
| `kick`, `drift` | `kick` y `drift`, un trozo fijo por hilo | `omp parallel`; barrera implícita | tareas `TAREA_KICK` y `TAREA_DRIFT` | — |

Para comparar v3 con v4, las dos van con el mismo compilador, así la tabla mide la herramienta y no el compilador. En macOS, v3 usa gcc-16 (`OMPCC`) y v4 usa clang por defecto, así que v4 se compila con `make -B pthreads CC='$(OMPCC)'`. En el PC2 (Linux), las dos usan gcc por defecto.

- **Cómo reparte v4.** `iniciar` crea p − 1 trabajadores que viven toda la simulación; el principal es el hilo 0 y también trabaja. Cada fila de la tabla es una tarea: el principal la escribe en el estado privado, todos cruzan la barrera (que publica la tarea), cada uno hace su parte y todos cruzan la barrera otra vez (la barrera implícita al final de un `omp parallel`). Lo secuencial lo hace el principal entre dos tareas, con los trabajadores esperando en la barrera, igual que en v3 fuera de las regiones. `cerrar` publica `TAREA_TERMINAR` y une los hilos con `pthread_join`.
- **Barrera propia.** macOS no tiene `pthread_barrier_t`. `c/src/versiones/barrera.c` usa un mutex, una variable de condición, la cuenta de llegados y un contador de generación: el último en llegar cambia la generación y despierta a todos, y los demás esperan en un `while` hasta que cambie. La generación evita que un hilo que despierta tarde confunda la barrera siguiente con la actual; el `while` cubre los despertares espurios.
- **Cola de trozos.** `c/src/versiones/cola.c`: `cola_tomar` hace `atomic_fetch_add(&siguiente, chunk)`, así que dos hilos nunca reciben el mismo trozo. El contador es `long long` para que no se desborde con N cerca de `INT_MAX`.
- **Opciones de v4.** `--chunk` (entero > 0, 64 por defecto) y `--medir-reserva`. v3 y v4 aceptan `--medir-reserva` solo sin valor (`"1"`); con cualquier otro valor (`--medir-reserva 0`) terminan con código 2, como un `--chunk` inválido.
- **Pruebas.** `c/tests/test_v4_pthreads.c` (`make test-v4`): P1–P6, las de v3 contra `motor_secuencial` con p de 1 a 4; T1, la barrera con 2, 3 y 8 hilos y 10 000 cruces; T2, la cola con 8 hilos y chunk ∈ {1, 7, 64, N} (cada índice una sola vez) y `aceleraciones` bit a bit con esos chunks; T3, `iniciar`/`cerrar` repetidos con p distinto, contando los hilos del proceso. `make tsan-v4` corre las mismas pruebas y el ejecutable con ThreadSanitizer. T4, de punta a punta: `tests/python/test_contra_versiones.py` corre secuencial, v3 y v4 sobre el golden (θ = 0 y 0,5, `--energy`) y exige que `verifica.py` pase.
