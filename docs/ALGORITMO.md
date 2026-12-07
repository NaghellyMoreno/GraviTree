# GraviTree · Algoritmo y contrato común

Fuente de verdad de las 5 versiones. Todo prompt a la IA adjunta este archivo. Si algo de aquí cambia, cambia en todas las versiones a la vez.

**Equivalencia de nombres:** `base_c` = `c/src/dominio/` + `c/src/versiones/secuencial.c`; `base_python` = `python/gravitree/dominio/` + `python/gravitree/versiones/secuencial.py`.

## Contrato común de las 5 versiones

Si las 5 versiones leen y escriben lo mismo, un solo script verifica todas y uno solo grafica todas.

**Entrada.** Archivo de texto con N filas y 7 columnas separadas por espacios: `x y z vx vy vz m`. Las líneas que empiezan con `#` son comentarios. Todo en doble precisión (la excepción es el kernel de fuerzas de CUDA, en `float`, y se documenta).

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
| `--dt` | 0.001 | paso de tiempo |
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
| `--estrategia` | v1 multiprocessing | `compartida`, `local`, `mensajes` | `compartida` (provisional: se fija con las mediciones) |
| `--particion` | v2 MPI | `conteo`, `costo` | `conteo` (pasa a `costo` cuando exista) |
| `--schedule` | v3 OpenMP | `static`, `dynamic` | `dynamic` |
| `--chunk` | v3 OpenMP y v4 pthreads | entero > 0 | `64` |
| `--block` | v5 CUDA | hilos por bloque | `128` |
| `--ordenar` / `--no-ordenar` | v5 CUDA | sin valor | ordena; `--no-ordenar` lo desactiva |

- **Cómo se leen.** La línea de comandos guarda toda opción que no sea común como un par `clave=valor`: `--clave valor` o `--clave=valor`, con la clave sin guiones. Una opción sin valor, como `--no-ordenar`, se guarda con valor `"1"`. Caben como máximo 16; con más, el programa termina con un error.
- Cada versión lee sus opciones solo con `param_extra(par, clave, por_defecto)`, que devuelve el texto del valor o `por_defecto` si la opción no se pasó (detalle en `docs/ARQUITECTURA.md`). Si una opción se repite, gana la última. El `por_defecto` que pasa cada versión es el de la tabla anterior.
- **`-p`** es la única fuente del número de hilos o procesos. En MPI lo da el tamaño del comunicador (`mpirun -n`), no `-p`.

**Salidas.**

- `--dump-acc`: binario de N×3 `float64` con las aceleraciones **en el orden original del archivo**, no en el orden Morton. Este detalle evita el error más común al verificar.
- `--energy`: CSV `paso,cinetica,potencial,total`.
- `--timing`: CSV `version,equipo,N,p,theta,paso,fase,segundos`, con las fases `orden` (Morton y ordenamiento), `construccion`, `recorrido`, `integracion` y `comunicacion` (vacía cuando no aplica).

**Comportamiento.** Leapfrog *kick–drift–kick*. Las aceleraciones del paso 0 se calculan antes del primer *kick*. La caja raíz se ajusta a los datos en cada paso, no al cubo unitario.

**Qué mide cada fase de `--timing`.** `simulacion` orquesta el paso y cronometra cada llamada al puerto `Motor` por separado (ver `docs/ARQUITECTURA.md`):

| Llamada al `Motor` | Fase en el CSV |
| --- | --- |
| `ordenar` (Morton + orden; en MPI, además redistribución) | `orden` |
| `construir_arbol` | `construccion` |
| `aceleraciones` | `recorrido` |
| `kick` y `drift` (se suman) | `integracion` |
| `reunir` (solo MPI) y toda comunicación interna registrada con `medicion_sumar` | `comunicacion` |

- **Comunicación interna.** Si una versión se comunica dentro de una llamada (en MPI, los `Alltoallv` de `ordenar` y de `aceleraciones`), registra ese tiempo con `medicion_sumar(fase, segundos)`. `simulacion` lo resta de la fase que lo contiene. Así `comunicacion` es toda la comunicación de MPI, y `orden`, `construccion` y `recorrido` son solo cálculo.
- **La energía no se cronometra.** El cálculo de la energía de `--energy` y el `reunir` que necesita no entran en ninguna fase, y tampoco el `--dump-acc` del paso 0. Las mediciones de escalado se corren **sin `--energy`**.

## El algoritmo base

La base se escribe **dos veces con los mismos nombres y la misma estructura**: en Python con Numba (`base_python/`), que usan multiprocessing y MPI, y en C (`base_c/`), que usan OpenMP y pthreads y que se traduce a CUDA. La clave de diseño: **toda función de trabajo pesado recibe un rango `[desde, hasta)`**. Paralelizar después es solo repartir rangos, sin reescribir el algoritmo.

**Módulos, en el orden en que se construyen y prueban:**

1. `io`: `leer_particulas(ruta)` y `guardar_acc(ruta, acc, perm)`, que devuelve las aceleraciones al orden original.
2. `caja`: `caja_raiz(pos)`, con el mínimo y el máximo, devuelve un cubo que contiene a todas.
3. `morton`: `expandir_bits(v)` y `claves_morton(pos, caja, desde, hasta)`, con 21 bits por eje en una clave de 63 bits.
4. `orden`: devuelve la permutación `perm` que ordena las claves, y `permutar(arreglos, perm)`. Se guarda `perm` para deshacer el orden.
   - `ordenar_por_clave(claves)`: con `qsort` (en Python, `argsort`). **Solo la usa la versión secuencial.**
   - Radix sort por rango, para las versiones paralelas: 8 pasadas de 8 bits sobre la clave de 63 bits, del dígito menos significativo al más significativo. Cada pasada tiene dos funciones:
     - `radix_histograma(claves, desplazamiento, desde, hasta, hist)`: cuenta en `hist[256]` cuántas claves del trozo `[desde, hasta)` tienen cada valor del dígito `(clave >> desplazamiento) & 0xFF`. Un histograma por trozo.
     - `radix_dispersar(claves, perm, desplazamiento, desde, hasta, inicio_dig, claves_dest, perm_dest)`: copia cada elemento del trozo a su posición final según `inicio_dig[256]`, la primera posición libre de cada dígito para ese trozo. Recorre el trozo en orden, así que la pasada es estable.
     - Entre las dos funciones, un *scan* de los histogramas en orden (dígito, trozo) da `inicio_dig` de cada trozo. Son solo 256 × p números y se hace en secuencia.
5. `scan`: sumas prefijas por bloques, que usan `prefijas` y el radix sort. Las cuentas de hijos del `arbol` no lo usan: su *scan* es entero y secuencial (módulo 7).
   - `scan_bloque(entrada, salida, desde, hasta)`: suma prefija **inclusiva** local del bloque `[desde, hasta)`. Devuelve el total del bloque.
   - `scan_desplazar(salida, desde, hasta, base)`: le suma `base` a cada elemento del bloque.
   - Uso: (1) `scan_bloque` en paralelo, un bloque por hilo; (2) suma prefija exclusiva en secuencia de los p totales, que da la `base` de cada bloque; (3) `scan_desplazar` en paralelo. La versión secuencial llama a `scan_bloque(entrada, salida, 0, N)` una vez.
6. `prefijas`: sumas prefijas **exclusivas** en orden Morton, de longitud N+1 y con P[0] = 0, de `m`, `m·(x − cx)`, `m·(y − cy)` y `m·(z − cz)`. `(cx, cy, cz)` es el centro de la caja raíz: así los términos son pequeños y la resta de dos prefijas cancela menos.
   - Fases: `prefijas_preparar` (secuencial), y luego `prefijas_terminos`, `prefijas_scan_bloque` y `prefijas_desplazar` por bloques, que usan `scan_bloque` y `scan_desplazar`. La versión secuencial llama a `prefijas_calcular`.
   - `prefijas_rango(pre, i0, i1, &masa, cm)` da la masa y el centro de masa de `[i0, i1)` en O(1).
7. `arbol`: `arbol_construir(a, ps)` construye el árbol nivel por nivel y lee `claves` y `caja` de `ps`. Resultado: arreglos planos `inicio`, `cuenta`, `masa`, `cm_x/y/z`, `lado`, `primer_hijo`, `siguiente`.
   - **Precondición.** `ps` ya está ordenado por `claves`, calculadas con `ps->caja`, y N >= 1. Se revisa con `assert` en O(N); los binarios que se miden se compilan con `-DNDEBUG`, y las pruebas sin él.
   - **Celdas como tramos.** Una celda de nivel L (0 = raíz, 21 = máximo) es un tramo maximal `[inicio, inicio+cuenta)` de claves con el mismo prefijo `clave >> 3(21−L)`. Sus hijos son subtramos contiguos; el octante de un hijo es `(clave >> 3(20−L)) & 7`. Solo se crean los hijos no vacíos, de 1 a 8. `lado = lado_raiz / 2^L` es exacto.
   - **Sin compresión de cadenas.** Un nodo con un solo hijo se guarda igual. Así `lado` queda exacto y el código es más simple. El costo son más nodos con partículas muy cercanas o repetidas: hasta 22 por cadena.
   - **Hojas.** Un nodo es hoja si `cuenta == 1` o si está en la **profundidad máxima, 21** (los 21 bits por eje de la clave). Como regla general cada hoja tiene a lo sumo una partícula, pero **una hoja de nivel 21 puede tener varias**: son partículas con la misma clave Morton (iguales o a menos de `lado_raiz / 2²¹` entre sí) y no se pueden separar más. Es **la única excepción** a «a lo sumo una partícula por hoja». Sin este límite, dos partículas en la misma posición harían que el árbol se dividiera sin fin.
   - **Orden de los nodos (BFS).** La raíz es el nodo 0 y cada nivel ocupa un bloque contiguo. Los hijos de un nodo son contiguos y van en orden de octante, que es el orden Morton. `primer_hijo` vale −1 en las hojas. `siguiente` es el hermano que sigue o, en el último hijo, el `siguiente` del padre; se calcula de arriba hacia abajo, sin recursión. **Invariante:** si `siguiente[n] != −1`, entonces `inicio[siguiente[n]] == inicio[n] + cuenta[n]`; si no, `inicio[n] + cuenta[n] == N`.
   - **Fases.** Primero `arbol_preparar` (precondición y memoria), las prefijas y `arbol_escribir_raiz`. Después, por cada nivel con frontera F:
     1. `arbol_contar_hijos(a, ps, j0, j1)`: hace 7 búsquedas binarias por nodo, cada una desde el corte anterior, y guarda los 9 cortes en `cortes` y la cuenta en `n_hijos`. Cuesta O(8·log cuenta) por nodo.
     2. `arbol_reservar_nivel(a)`: suma prefija exclusiva de `n_hijos` en `desplazamiento`, **entera y secuencial**. Suma una vez por nodo, unas 1,5N operaciones por paso en todo el árbol. Es poco frente a las otras fases, pero es **la parte serial (Amdahl) de la construcción: v3 y v4 la miden aparte**. Si el nivel siguiente no cabe, hace crecer la memoria.
     3. `arbol_escribir_hijos(a, ps, j0, j1)`: cada nodo escribe su `primer_hijo` y los campos de sus hijos.
     4. `arbol_avanzar_nivel(a)`: el nivel siguiente pasa a ser la frontera. Si quedó vacío, se termina.

     En las fases 1 y 3 cada iteración escribe solo sus propias posiciones: v3 y v4 reparten subrangos `[j0, j1)` de esas mismas funciones. Costo total: O(N·profundidad), con a lo sumo 21 niveles.
   - **Masa y centro de masa.** Con `cuenta > ARBOL_DIRECTO` (8), salen de `prefijas_rango` en O(1). Con `cuenta <= 8` se suma directo, relativo a la primera partícula del tramo: la resta de prefijas tiene un error absoluto del orden de ε·Σ, que pesa mucho en una celda de poca masa. La suma directa existe **por precisión en las celdas pequeñas que sí se aceptan** (θ > 0). Con `cuenta == 1`, o con partículas en el mismo punto, el cm es la posición exacta.
   - **θ = 0.** Ninguna celda se acepta. La exactitud frente a `acc_directa` no depende de `masa` ni del cm: depende de que `fuerzas` sume las hojas partícula por partícula.
   - **Memoria.** `arbol_crear(n_max)` reserva 2·n_max + 1 nodos, que alcanzan sin repetidas (unos 1,5 nodos por partícula). Si un nivel no cabe, `arbol_reservar_nivel` lleva la capacidad a max(2·capacidad, nodos necesarios) con `realloc`. Con cadenas hasta el nivel 21 puede haber **varias duplicaciones** en la primera construcción, antes de que la capacidad se estabilice; con 1000 pares repetidos (N = 2000) hay 3. Después, cada paso reutiliza la memoria sin `malloc`. Como `arbol_reservar_nivel` puede mover los arreglos, **las versiones paralelas no guardan punteros a los arreglos del árbol de un nivel a otro**. Las prefijas y los arreglos de la frontera (`cortes`, 9 por nodo, `n_hijos` y `desplazamiento`) viven en `Arbol`; un nivel tiene a lo sumo N nodos. Los índices son `int`, de 32 bits en las plataformas del proyecto.
   - Pruebas asociadas: dos partículas en la misma posición dan una hoja de nivel 21 con `cuenta == 2`, y la construcción termina. Conjuntos con pares y con grupos de 5 partículas repetidas cumplen los mismos invariantes que los uniformes.
8. `fuerzas`: `acc_particula(const Arbol *a, const Particulas *ps, int i, double theta, double eps, double acc[3], int *interacciones)` (recorrido sin recursión; escribe la aceleración de `i` en `acc` y el número de interacciones en `*interacciones`), `acc_rango(a, ps, desde, hasta, …)` y `acc_directa(pos, m, desde, hasta, eps)` para O(N²). Cuenta las interacciones por partícula, que sirven como costo.
   - **Las funciones del dominio reciben las partículas como parámetro; el árbol no guarda punteros a ellas.** `i`, `inicio` y `cuenta` son índices del arreglo **ordenado por Morton**; `ps->perm` los traduce al orden original del archivo.
   - `celda_aceptable(const Arbol *a, const Particulas *ps, int nodo, int i, double theta)`: el criterio de apertura en una sola función, que `acc_particula` llama en cada nodo. Devuelve verdadero si la celda se puede usar como una sola masa para la partícula `i`, y falso si hay que abrirla:
     1. Si la celda contiene a `i` (`inicio[nodo] <= i < inicio[nodo] + cuenta[nodo]`), devuelve **falso**, sin mirar θ.
     2. Si no, devuelve `lado² < θ²·r²`, con `r` la distancia de `i` al centro de masa de la celda.
   - **Por qué la regla 1.** Dentro de su propia celda, `i` puede estar hasta a `lado·√3` del centro de masa (la diagonal del cubo). Con θ > 1/√3 ≈ 0,577 el criterio `lado² < θ²·r²` puede aceptar esa celda, y entonces la masa de `i`, incluida en la celda, atraería a la propia `i`.
   - Al abrir una hoja, `acc_particula` hace **suma directa sobre todas sus partículas** (`inicio` a `inicio + cuenta − 1`) y se salta a `i`. Así cubre igual las hojas de una partícula y las de varias de nivel 21.
   - Prueba de `celda_aceptable`: se arma una celda de `lado = 1` (cubo `[0, 1]³`) con dos partículas. `i` tiene masa `0,001` y está en `(0, 0, 0)`; la otra tiene masa `1` y está en `(0,99, 0,99, 0,99)`. El centro de masa queda cerca de la esquina opuesta, con `r² ≈ 2,93`, así que con **θ = 0,9** se cumple `lado² < θ²·r²` (`1 < 2,37`). La prueba verifica primero esa desigualdad, para asegurar que el caso es el que importa, y luego que `celda_aceptable` devuelve **falso**.
   - Prueba adicional: con θ = 0,9, `acc_rango` contra `acc_directa` sobre un conjunto pequeño. El error relativo debe quedar acotado; el umbral inicial se ajusta con la primera medición.
9. `esencial`: lo que necesita MPI para enviar solo lo que pide θ. Es dominio puro: no envía mensajes, solo decide qué se envía.
   - `distancia_a_caja(x, y, z, caja)`: distancia mínima del punto a la caja (0 si el punto está adentro).
   - `celdas_para_caja(arbol, caja, theta)`: recorre el árbol local sin recursión, como `acc_particula`, pero contra la caja de un proceso remoto, con `r = distancia_a_caja(cm, caja)`. Así el criterio es conservador para cualquier partícula de esa caja. Devuelve dos listas de índices de nodos:
     - `celdas`: las aceptadas (`lado² < θ²·r²`); se envían como pseudopartículas (`masa`, `cm_x/y/z`).
     - `hojas`: las hojas a las que se llegó sin aceptarlas; se envían sus partículas.
   - No usa `celda_aceptable` ni la regla de la celda propia. Ninguna celda local contiene partículas remotas, así que no hay autoatracción, y `r = distancia_a_caja` ya es la menor distancia posible a cualquier partícula de la caja. Cada proceso aplica la regla de la celda propia a sus partículas con `acc_particula`.
10. `energia`: `cinetica(v, m)`, `potencial_directa(pos, m, eps)` para N pequeño y `potencial_bh(arbol, …)` para N grande.
11. `integrador`: `kick(v, acc, dt_medio, desde, hasta)` y `drift(pos, v, dt, desde, hasta)`.
12. `simulacion` y `medicion` (capa de aplicación): `paso()` orquesta el leapfrog llamando al puerto `Motor` y mide cada fase por separado. `medicion_sumar(fase, segundos)` acumula tiempo en una fase; las versiones la usan para su comunicación interna, y `simulacion` resta ese tiempo de la fase que lo contiene. `main` lee los parámetros del contrato.

**Cómo lo reutiliza cada versión:**

| Versión | Parte de | Qué se paraleliza | Requisito del enunciado que cubre |
| --- | --- | --- | --- |
| v1 multiprocessing | `base_python` | `acc_rango` por trozos en orden Morton; el árbol en memoria compartida, reconstruido o enviado | Estrategia del árbol elegida con mediciones |
| v2 MPI | `base_python` | Cada proceso, un tramo de la curva Morton; `ordenar` redistribuye, se intercambian solo las celdas y hojas de `celdas_para_caja` y `reunir` junta todo para las salidas | Partición espacial sin replicar el árbol |
| v3 OpenMP | `base_c` | `#pragma omp parallel for` sobre los rangos de Morton, radix sort (`radix_histograma`/`radix_dispersar`), *scan* por bloques, niveles y fuerzas | Construcción paralela por Morton y balance de carga |
| v4 pthreads | `base_c` | Los mismos rangos y las mismas funciones de radix y *scan*, repartidos a mano entre hilos, con barreras entre fases y una cola de trozos para balancear | Igual que OpenMP, con control explícito de hilos |
| v5 CUDA | `base_c` traducido | Cada función de rango pasa a ser un kernel; `thrust::sort_by_key` para ordenar | Árbol plano, ordenado, recorrido sin recursión |

OpenMP y pthreads frente a frente son una ventaja para el informe: el mismo núcleo en C, uno con directivas y otro con hilos explícitos. Permiten comparar el costo de programar cada uno y si el balance automático de `schedule(dynamic)` le gana a una cola de trabajo hecha a mano.
