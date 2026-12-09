---
title: "GraviTree: simulación de N cuerpos con Barnes-Hut en cinco versiones paralelas"
author: "Karen Moreno · Camila Giraldo"
lang: es
---

<!--
Informe de la entrega (máximo seis páginas). Los bloques «PENDIENTE» se llenan con las
mediciones de la fase 6; no se inventan números: cada cifra sale de resultados/ o de
docs/PLAN_DESARROLLO.md y docs/ALGORITMO.md.
-->

## 1. Problema y algoritmo base

GraviTree simula entre 20 000 y 200 000 partículas que se atraen por gravedad (G = 1, suavizado ε = 0,01) con un integrador *leapfrog kick–drift–kick*. La suma directa cuesta O(N²) por paso; Barnes-Hut lo baja a O(N log N) agrupando el espacio en un octree y aceptando una celda lejana como una sola masa cuando `lado² < θ²·r²`. Con θ = 0 ninguna celda se acepta y el resultado es la suma directa, que usamos para verificar.

El enunciado pide cuatro versiones (Python con multiprocessing, MPI, C con OpenMP **o** pthreads, y CUDA). Hicimos las dos de C, porque comparten el mismo núcleo y permiten comparar directivas con hilos explícitos sobre exactamente los mismos trozos de trabajo.

**Un solo algoritmo base para las cinco versiones.** El dominio (física, Morton, árbol y recorrido) está escrito dos veces con los mismos nombres: en C, que usan OpenMP, pthreads y, traducido a kernels, CUDA; y en Python con Numba, que usan multiprocessing y MPI. Sus decisiones centrales:

- **Orden Morton.** Cada partícula recibe una clave de 63 bits (21 por eje intercalados). Ordenadas por clave, las partículas cercanas quedan seguidas en el arreglo.
- **Árbol por niveles, sin punteros.** Una celda del nivel L es un tramo contiguo `[inicio, inicio + cuenta)` del arreglo ordenado: las claves con el mismo prefijo de 3L bits. Sus hijos son subtramos, que se encuentran con búsquedas binarias. El árbol vive en arreglos planos (`inicio`, `cuenta`, `masa`, `cm`, `lado`, `primer_hijo`, `siguiente`) y se construye nivel por nivel, sin recursión. Las hojas tienen una partícula, salvo en el nivel 21, donde pueden tener varias casi superpuestas.
- **Sumas prefijas** de `m` y `m·x`: la masa y el centro de masa de cualquier tramo salen en O(1).
- **Recorrido sin recursión** con el puntero `siguiente` (el hermano siguiente o, si no hay, el del padre). Es el mismo código en C, Python y CUDA. Una celda que contiene a la propia partícula nunca se acepta: con θ > 1/√3 la partícula se atraería a sí misma.
- **Funciones por rango.** Toda función pesada recibe un rango `[desde, hasta)`. Paralelizar es decidir quién hace cada rango, no reescribir el algoritmo.

**Arquitectura.** El código sigue una arquitectura limpia: el dominio no hace E/S ni paralelismo y no conoce a las versiones. La capa de aplicación (`simulacion`) es dueña del bucle de pasos y llama a un puerto `Motor` (`iniciar`, `ordenar`, `construir_arbol`, `aceleraciones`, `kick`, `drift`, `reunir`, `cerrar`) que cada versión implementa. `simulacion` cronometra cada llamada por separado, así que todas las versiones reportan las mismas fases: `orden`, `construccion`, `recorrido`, `integracion` y `comunicacion`. La comunicación interna de una versión (MPI, o la copia a la GPU) se resta de su fase y va a `comunicacion`. Las cinco versiones leen el mismo archivo (`x y z vx vy vz m`) y escriben las mismas salidas (`--dump-acc`, `--energy`, `--timing`), así que un solo script verifica las cinco y otro las grafica.

## 2. Diseño de cada versión

### v1 · Python con multiprocessing

*Dificultad: compartir o reconstruir el árbol entre procesos, decidido con mediciones.*

Los procesos reparten solo `aceleraciones`, que es el 97 % del paso; `ordenar` y `construir_arbol` se quedan en el proceso principal. Un `Pool(p)` creado una sola vez calcula trozos contiguos en orden Morton: 8 por proceso, entregados con `chunksize = 1`, para que el proceso que cae en una zona densa no marque el tiempo de todos. Implementamos las tres estrategias que pide el enunciado:

| Estrategia | Qué reciben los procesos en cada paso |
| --- | --- |
| `compartida` | El árbol construido una vez por el principal, publicado como dos arreglos planos en `SharedMemory` (≈ 21 MB con N = 200 000) |
| `local` | Las partículas en `SharedMemory`; cada proceso reconstruye su propio árbol (p + 1 árboles por paso) |
| `mensajes` | El árbol y las partículas serializados con pickle (≈ 27 MB) y enviados a cada proceso por el pipe del `Pool` |

**Decisión: `compartida`.** Con N = 20 000 fue la más rápida con todo p en las dos corridas. Con N = 200 000, la diferencia con `local` fue de 3–4 % y cambió de signo entre corridas, es decir, quedó dentro del ruido. `local` repite la construcción p + 1 veces y compite por memoria y núcleos. `mensajes` deja de escalar: con p = 6 y N = 20 000 su speedup bajó a 1,02, por el envío serializado de 27 MB a cada proceso. *(Medición indicativa en un Mac con 2 núcleos de rendimiento y 4 de eficiencia; la decisión se confirma en el equipo de medición, sección 4.)*

### v2 · MPI (mpi4py)

*Dificultad: particionar el espacio y enviar a cada proceso solo las partes remotas del árbol que necesita.*

- **Partición por la curva Morton.** Cada proceso se queda con un tramo de la curva con N/p partículas. Los separadores se buscan por bisección sobre las claves, con un `Allreduce` de las cuentas, y el desempate es determinista. Las partículas migran con `Alltoallv`. La caja global sale de un `Allreduce` de los extremos.
- **Árbol esencial local (LET).** Cada proceso construye el árbol de sus partículas. Para cada proceso remoto, `celdas_para_caja` (una función pura del dominio) recorre ese árbol con la caja del remoto y θ, y devuelve las celdas aceptadas, que viajan como pseudopartículas (centro de masa y masa), y las hojas que hay que abrir. El intercambio es un `Allgather` de las cajas, un `Alltoall` de los tamaños y un `Alltoallv` de la LET. Con lo recibido, cada proceso arma un árbol combinado y recorre sus partículas con `acc_indices`.
- **Evidencia de que el árbol no se replica** (`--medir-bytes`, N = 20 000, p = 4): cada proceso recibe en la LET entre el 6,5 % y el 30 % de los bytes que costaría recibir los árboles remotos. Las interacciones de cada partícula en el árbol combinado son **exactamente** las del árbol global (razón 1,0000), así que la aproximación no cambia.
- **Robustez.** Siempre se lanza con `python -m mpi4py`: si un proceso falla, terminan todos en vez de quedar colgados en un colectivo. `cerrar` nunca se comunica.

### v3 · C con OpenMP y v4 · C con pthreads

*Dificultad: construir el árbol en paralelo a partir del orden Morton y balancear la carga.*

v4 copia el plan de v3 fase por fase: los mismos trozos, en el mismo orden y con barreras en los mismos lugares. Así la comparación entre las dos solo cambia la herramienta.

| Fase | Qué se reparte | Qué queda secuencial |
| --- | --- | --- |
| Orden | Claves Morton; radix sort LSD de 8 pasadas de 8 bits, con un histograma por hilo y dispersión estable; permutación | El scan de los 256 × p histogramas |
| Construcción | Sumas prefijas por bloques; por nivel, `contar_hijos` (búsquedas binarias) y `escribir_hijos` sobre trozos de la frontera | `arbol_reservar_nivel`, una suma prefija entera por nivel (se mide aparte con `--medir-reserva`) |
| Fuerzas | `acc_rango` en trozos de 64 partículas | — |
| Integración | `kick` y `drift` por trozos | — |

- **Balance de carga en las fuerzas**, que es donde el costo por partícula varía (una partícula en un cúmulo abre muchas más celdas). En v3 se usa `schedule(dynamic, 64)`, y `--schedule static` permite comparar. En v4 hay una cola de trozos con un contador atómico (`atomic_fetch_add`): un hilo que termina toma el trozo siguiente, y dos hilos nunca reciben el mismo.
- **Hilos en v4.** Se crean una vez por simulación, y el principal trabaja como hilo 0. Como macOS no ofrece `pthread_barrier_t`, la barrera es propia: un mutex, una variable de condición y un contador de generación, para que un hilo que despierta tarde no confunda una barrera con la siguiente. v4 se revisó con ThreadSanitizer (`make tsan-v4`).

### v5 · CUDA en Colab (T4)

*Dificultad: árbol plano, partículas ordenadas y recorrido sin recursión con poca divergencia en los warps.*

- **Pipeline en la GPU.** Cada función de rango del dominio en C es un kernel con un hilo por elemento: caja (`thrust::minmax_element`), claves Morton, orden (`thrust::stable_sort_by_key`), permutación, prefijas (scan de Thrust), y contar y escribir los hijos de cada nivel. El árbol es el mismo arreglo plano que en C.
- **Fuerzas.** Un hilo por partícula hace el mismo recorrido con `siguiente`, sin pila ni recursión. Como las partículas están en orden Morton, los 32 hilos de un warp son vecinos en el espacio, recorren casi las mismas celdas y divergen poco; `--no-ordenar` existe para comparar.
- **Precisión mixta.** `dx` y la acumulación se hacen en `double`; |d|², la raíz y la división, en `float`. En la T4 el `double` es 32 veces más lento. Elegimos la variante midiendo, entre cinco, el error de la suma directa en `float32`: el error máximo es 3,6·10⁻⁷, 27 veces por debajo del límite de 10⁻⁵.
- **Medición y revisión.** Cada fase se mide con dos `cudaEvent`. `compute-sanitizer` (`memcheck` con `--leak-check full` y `racecheck`) terminó sin errores.

## 3. Verificación de correctitud

Una versión es correcta si sus aceleraciones del paso 0 coinciden con la suma directa O(N²) sobre N = 2 000 y si conserva la energía. `tools/matriz_verificacion.sh` corre cada versión en las tres distribuciones (uniforme; dos cúmulos en colisión; volumen concentrado) con θ ∈ {0; 0,3; 0,5; 0,7} y varios p, y aplica tres criterios:

1. **Aceleraciones frente a la suma directa.** Con θ = 0, error máximo < 10⁻¹⁰ (10⁻⁵ en CUDA). Con θ > 0, la mediana del error relativo bajo un límite que crece con θ: 10⁻² hasta θ = 0,5 y 2·10⁻² hasta θ = 0,7. Cada límite deja al menos 1,9 veces de margen sobre la versión secuencial.
2. **Energía:** max_t |E_t − E₀| / |E₀| < 10⁻³, con dt ≤ ¼·√(ε³/(G·M)). En las distribuciones densas con θ > 0 la deriva mide el error de la energía potencial calculada con el árbol y no baja al reducir dt, así que es informativa.
3. **Frente a la versión secuencial.** Bit a bit con θ = 0 o p = 1. Con θ > 0 y p > 1, el p99 de la diferencia relativa < 10⁻¹⁰. Se usa el p99 y no el máximo porque, con otro orden de sumas, una celda justo en el borde del criterio se puede abrir en una versión y aceptarse en la otra.

| Versión | p | Filas que pasan | Fallan | Informativas | Frente a la secuencial |
| --- | --- | --- | --- | --- | --- |
| Secuencial (C) | 1 | 18 | 0 | 6 | — |
| v1 multiprocessing | 1, 2, 4, 6 × 3 estrategias | 423 | 0 | 315 | Diferencia 0 en todas |
| v2 MPI | 1, 2, 4 | 114 | 0 | 42 | Mediana y p99 iguales a la secuencial en sus 3 cifras |
| v3 OpenMP | 1, 2, 4, 6, 12 × `static`/`dynamic` | 348 | 0 | 276 | p99 ≤ 9,1·10⁻¹³ |
| v4 pthreads | 1, 2, 4, 6, 12 | 174 | 0 | 138 | Igual que v3 |
| v5 CUDA | — | 60 | 0 | 84 | p99 ≤ 1,5·10⁻⁷ frente al límite de `float` |

Las filas informativas son las de energía con θ > 0 en cúmulos y concentrado, y las diferencias de energía con la secuencial. Además, la matriz detecta errores reales: un motor de v2 modificado para ignorar la LET de un proceso hace que termine con código 1. Las pruebas unitarias del dominio (por ejemplo, Σ mᵢaᵢ ≈ 0, el árbol sin ciclos o la hoja de nivel 21) y las de cada versión corren con `make test`.

## 4. Mediciones

> **PENDIENTE (fase 6).** Equipo de medición: `resultados/equipos.csv` (núcleos físicos e hilos de cada equipo). Protocolo común: distribución uniforme y de cúmulos, N = 200 000, θ = 0,5, 10 pasos medidos (pasos 1 a 10; el paso 0 es el cálculo inicial de fuerzas), sin `--energy`, repetición mediana de 3, con la variante por defecto de cada versión (`compartida` en v1, `conteo` en v2, `dynamic` en v3). Se mide con `make bench EQUIPO=<etiqueta>` (`tools/medir_escalado.py`; ver `docs/ALGORITMO.md`, «Escalado de la fase 6»); v5, en el cuaderno de Colab: la sección 7c guarda los CSV del contrato (`cuda_colab-t4_<distribucion>_<N>_p1.csv`, N = 20 000 y 200 000), que en el repositorio van en `resultados/escalado/colab-t4/cuda/` y la sección 7 registra el reloj de la GPU (`resultados/medicion_v5/README.txt`).
>
> **Archivos.** `graficas.py` y `web/resultados.html` sacan del contenido del CSV la versión, el equipo, N, p y θ; del nombre, solo la distribución (`uniforme`, `cumulos` o `concentrado`) y el lenguaje de la secuencial (`base_c_…` o `base_python_…`). Leen los CSV del nivel superior de `resultados/` (como `equipos.csv`) y los de `resultados/escalado/<equipo>/<version>/`, y promedian todos los archivos de una misma configuración. Por eso:
>
> - En `resultados/escalado/<equipo>/<version>/` va **un archivo por configuración**, la repetición mediana por tiempo total: `<version>_<equipo>_<distribucion>_<N>_p<p>.csv`, y las secuenciales `base_c_<equipo>_<distribucion>_<N>_p1.csv` y `base_python_<equipo>_<distribucion>_<N>_p1.csv`.
> - Las tres repeticiones crudas van en `resultados/escalado/<equipo>/<version>/repeticiones/` como `<version>_<distribucion>_<N>_p<p>_r<k>.csv` (las escribe `make bench`), y en `resultados/escalado/<equipo>/` un `README.txt` escrito a mano (fecha, commit y compilador). Las herramientas no leen `repeticiones/`, así que no se mezclan con la mediana.
> - Otras variantes (`local` en v1, `static` en v3) no van en `resultados/escalado/`: el CSV no dice cuál es y se mezclarían en un mismo punto.
> - La etiqueta del equipo no lleva comas, espacios ni comillas (reglas de `tools/equipo.py`), ni las palabras sueltas `c`, `py`, `python` o una distribución, que distinguen las dos bases y la distribución; tiene que estar en `resultados/equipos.csv` (`make bench` rechaza otra con código 2).
>
> Figuras con `python tools/graficas.py resultados resultados/equipos.csv --salida docs/informe/figuras`.

### 4.1 Escalado con 1, 2, 4, 6, 8, 12 y 16 procesos o hilos

> **PENDIENTE.** Tabla: tiempo por paso, speedup y eficiencia de v1 a v4 con p = 1, 2, 4, 6, 8, 12 y 16, contra su p = 1 y contra la secuencial de su lenguaje. Figuras: `speedup_*.png` y `eficiencia_*.png`.

### 4.2 Más procesos que núcleos

> **PENDIENTE.** Los mismos p, leídos según los núcleos e hilos de cada equipo (`resultados/equipos.csv`): la curva hasta los núcleos físicos, entre los núcleos y los hilos virtuales, y por encima de los hilos (en `pc1-karen`, 8 núcleos y 16 hilos, p = 12 queda entre los dos y p = 16 en los hilos). v2 necesita `--oversubscribe` (Open MPI) para lanzar más procesos que núcleos.

### 4.3 Desglose por fase en la GPU

> **PENDIENTE.** T4 de Colab, N = 20 000 y 200 000: segundos por fase (`cudaEvent`) de orden, construcción, recorrido e integración, y la subida y bajada por PCIe. Comparación del kernel de fuerzas en precisión mixta con uno todo en `float`, y del orden Morton con `--no-ordenar`. Figura: `fases_*.png`.

## 5. Análisis: por qué se aplanan las curvas

> **PENDIENTE: se completa con los datos de la sección 4.** Para cada efecto, qué se espera y qué medición lo confirma:

- **Fracción secuencial (Amdahl).** En v1, `ordenar` y `construir_arbol` en el principal son ≈ 3 % del paso con N = 200 000 y p = 1, lo que da una cota de 1/(0,03 + 0,97/6) ≈ 5,2 con p = 6. En v3 y v4 quedan secuenciales el scan de los histogramas del radix y `arbol_reservar_nivel` (medido con `--medir-reserva`). En v2, la LET del proceso que tiene la zona densa: con una sola caja por proceso, recibe casi todas las partículas remotas.
- **Núcleos físicos frente a hilos virtuales.** El recorrido del árbol es limitado por la latencia de memoria y las ramas, no por el cómputo: dos hilos del mismo núcleo comparten las unidades y la caché L1/L2, y la ganancia más allá de los núcleos físicos debería ser pequeña.
- **Ancho de banda de memoria.** Orden, permutación, prefijas e integración recorren arreglos de N elementos con poco cálculo por byte: escalan peor que el recorrido.
- **Más procesos que hilos.** El sistema operativo alterna procesos, y cada barrera espera al más lento; en MPI, además, aumenta la comunicación.
- **GPU.** Qué fase domina con N grande, cuánto pesa el PCIe y el efecto del orden en la divergencia de los warps.

## 6. Historial de git y proceso

- **Ramas y pull requests.** El repositorio tiene 169 commits (151 sin contar los merges): 123 de Karen y 28 de Camila. `main` siempre compila y pasa las pruebas. Cada tarea vive en su rama (`feat/v2-mpi`, `feat/v3-openmp`, `fix/criterios-verificacion`…) y entra por pull request, con la revisión de la otra integrante: 11 PR fusionados hasta ahora.
- **Convenciones y etiquetas.** Los commits llevan prefijo y capa: `feat(v4): …`, `test(dominio): …`, `docs: …`. Cada fase cerrada tiene su etiqueta: `v0.1-esqueleto`, `v0.2-dominio-c`, `v0.3-dominio-python` y `v0.4-memoria-compartida`.
- **Pruebas primero.** La prueba de cada función se escribió antes que la función. `make test` corre las pruebas de C, las de v3 y v4 y 450 de Python.
- **Uso de IA.** El código se escribió con asistentes de IA, con una regla: nada entra si su autora no puede explicarlo y modificarlo a mano. `docs/PROMPTS.md` registra cada solicitud, 76 hasta ahora, con las correcciones hechas a mano.
