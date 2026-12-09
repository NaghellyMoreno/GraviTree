---
title: "GraviTree: simulación de N cuerpos con Barnes-Hut en cinco versiones paralelas"
author: "Karen Moreno · Camila Giraldo"
lang: es
fontsize: 11pt
geometry: margin=2cm
---

<!--
Informe de la entrega (máximo seis páginas). No se inventan números: cada cifra sale de
resultados/ o de docs/PLAN_DESARROLLO.md y docs/ALGORITMO.md.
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

**Decisión: `compartida`.** Con N = 20 000 fue la más rápida con todo p en las dos corridas. Con N = 200 000, la diferencia con `local` fue de 3–4 % y cambió de signo entre corridas, es decir, quedó dentro del ruido. `local` repite la construcción p + 1 veces y compite por memoria y núcleos. `mensajes` deja de escalar: con p = 6 y N = 20 000 su speedup bajó a 1,02, por el envío serializado de 27 MB a cada proceso. *(Medido en mac-karen; las otras estrategias no se repitieron en los demás equipos.)*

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

**Protocolo.** Uniforme y cúmulos, N = 200 000, θ = 0,5, 10 pasos medidos (el paso 0 es el cálculo inicial de fuerzas), sin `--energy`, mediana de 3 repeticiones y la variante por defecto de cada versión (`compartida` en v1, `conteo` en v2, `dynamic` en v3). Se mide con `make bench EQUIPO=<etiqueta>` en cuatro equipos (`resultados/equipos.csv`): pc1-karen (Ryzen 7 5700X, 8 núcleos y 16 hilos), pc2-camila (Ryzen 5 5600X, 6 y 12, en WSL2), mac-karen (Apple A18 Pro, 6 núcleos sin hilos virtuales) y portatil-camila (Core i5-6300U, 2 y 4). v5 se mide en el cuaderno de Colab con el mismo protocolo. Cada equipo tiene su `README.txt` en `resultados/escalado/<equipo>/`, y las figuras salen de `tools/graficas.py`.

### 4.1 Escalado con 1, 2, 4, 6, 8, 12 y 16 procesos o hilos

pc1-karen, el equipo de escritorio con más núcleos. Speedup frente al p = 1 de la misma versión; entre paréntesis, la eficiencia (speedup / p).

| Versión | Distribución | p = 1 | p = 2 | p = 4 | p = 8 | p = 16 | Frente a la secuencial (mejor p) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| v3 OpenMP | uniforme | 10,28 s | 1,99 | 3,93 | 7,28 (0,91) | 8,43 (0,53) | 8,53 (C) |
| v3 OpenMP | cúmulos | 21,61 s | 1,98 | 3,92 | 7,30 (0,91) | 8,17 (0,51) | 8,26 (C) |
| v4 pthreads | uniforme | 10,23 s | 1,98 | 3,91 | 7,18 (0,90) | 8,26 (0,52) | 8,40 (C) |
| v4 pthreads | cúmulos | 21,61 s | 1,99 | 3,94 | 7,26 (0,91) | 8,28 (0,52) | 8,36 (C) |
| v1 multiprocessing | uniforme | 24,77 s | 1,95 | 3,76 | 6,65 (0,83) | 8,39 (0,52) | 8,43 (Python) |
| v1 multiprocessing | cúmulos | 54,58 s | 1,95 | 3,79 | 6,82 (0,85) | 8,67 (0,54) | 8,68 (Python) |
| v2 MPI | uniforme | 24,93 s | 1,95 | 3,82 | 6,71 (0,84) | 7,39 (0,46) | 7,37 (Python) |
| v2 MPI | cúmulos | 54,91 s | 1,99 | 3,83 | 6,02 (0,75) | 7,08 (0,44) | 7,04 (Python) |

Las secuenciales tardan 10,39 s y 21,83 s (C) y 24,87 s y 54,61 s (Python, 2,4-2,5 veces más). Con p = 1, cada versión tarda lo mismo que la secuencial de su lenguaje: repartir no cuesta nada medible. Figuras: `speedup_pc1-karen_*.png` y `eficiencia_pc1-karen_*.png`.

### 4.2 Más procesos que núcleos

Speedup en cúmulos con p igual a los núcleos físicos, a los hilos del procesador y con p = 16:

| Equipo | Núcleos / hilos | OpenMP | pthreads | multiprocessing | MPI |
| --- | --- | --- | --- | --- | --- |
| portatil-camila | 2 / 4 | 1,67 / 2,25 / 2,21 | 1,69 / 2,21 / 2,14 | 1,46 / 1,84 / 1,84 | 1,44 / 1,85 / 1,49 |
| mac-karen | 6 / 6 | 3,22 / — / 3,12 | 3,06 / — / 2,78 | 2,86 / — / 2,82 | 2,46 / — / 2,48 |
| pc2-camila | 6 / 12 | 4,02 / 5,43 / 5,24 | 4,31 / 5,28 / 4,87 | 4,72 / 6,68 / 6,66 | 3,69 / 5,33 / 3,95 |
| pc1-karen | 8 / 16 | 7,30 / 8,17 / 8,17 | 7,26 / 8,28 / 8,28 | 6,82 / 8,67 / 8,67 | 6,02 / 7,08 / 7,08 |

Los hilos virtuales agregan entre el 12 % (OpenMP en pc1-karen) y el 44 % (MPI en pc2-camila); en mac-karen, que no tiene, nada pasa de p = 6. Por encima de los hilos del procesador (p = 16 en pc2-camila y desde p = 8 en mac-karen) el speedup se mantiene o baja, y MPI es la que más cae (5,33 a 3,95 en pc2-camila). v2 se lanza con `--oversubscribe`.

### 4.3 Desglose por fase en la GPU

T4 de Colab, 10 pasos (`resultados/escalado/colab-t4/` y `resultados/medicion_v5/`):

| N | Distribución | Total | Orden | Construcción | Recorrido | Integración | PCIe |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 20 000 | uniforme | 0,053 s | 7 % | 17 % | 73 % | 1 % | 2 % |
| 20 000 | cúmulos | 0,103 s | 4 % | 13 % | 81 % | 1 % | 1 % |
| 200 000 | uniforme | 0,563 s | 2 % | 6 % | 90 % | 0 % | 2 % |
| 200 000 | cúmulos | 1,085 s | 1 % | 4 % | 94 % | 0 % | 1 % |

Con N = 200 000, la T4 hace los 10 pasos 18-20 veces más rápido que la secuencial de C en pc1-karen y 2,2-2,4 veces más rápido que OpenMP con 16 hilos. **Precisión mixta:** el recorrido tarda 1,5-1,6 veces lo que todo en `float` y 0,57-0,62 veces lo que todo en `double`; todo en `float` llega a 1,3-2,5·10⁻⁵ de error máximo, por encima del límite de 10⁻⁵, y la mixta a 7·10⁻⁷. **Orden Morton:** con `--no-ordenar` el trabajo que ocupa a cada warp sube un 17-19 % y el recorrido tarda 3,5-7,0 veces más. Parte de esa diferencia es que el reloj de la GPU baja al 35-63 %, probablemente por el límite de potencia. Figuras: `fases_colab-t4_*.png`.

## 5. Análisis: por qué se aplanan las curvas

- **Núcleos físicos.** Es el límite principal. Hasta los núcleos, C escala con eficiencia ≥ 0,90 en pc1-karen. Pasados los núcleos, los hilos virtuales agregan poco (12-16 % en C en pc1-karen, con el doble de hilos): el recorrido es casi todo el paso (97-99 % en C con p = 1) y lo limitan la latencia de memoria y las ramas, así que dos hilos del mismo núcleo compiten por las mismas unidades y la misma caché. En mac-karen, sin hilos virtuales, la curva se aplana exactamente en p = 6. Además, 4 de sus 6 núcleos son de eficiencia, lo que puede explicar parte de que su eficiencia ya sea 0,54 en p = 6.
- **Fracción secuencial (Amdahl).** Es pequeña. En v1, `ordenar` y `construir_arbol` en el principal son el 1 % del paso en pc1-karen (0,24 s de 24,8 s), lo que limita el speedup a ≈ 14 con p = 16. No es lo que aplana la curva en p = 8. En v3 y v4, orden y construcción ya son paralelos y suman el 2 %.
- **Desbalance en MPI.** En cúmulos, la comunicación de v2 salta al pasar de p = 4 a p = 6 en todos los equipos (pc1-karen: 0,33 a 2,43 s). El CSV es del proceso 0, y su espera al más lento queda en `comunicacion`. Con las interacciones por partícula sumadas por tramo de la partición por conteo (`tools/medir_balance_mpi.py`), el proceso más cargado tiene 1,18 veces el trabajo promedio con p = 6 (1,02 con p = 4): un separador cae dentro de un cúmulo. La espera predicha para el proceso 0 (22 %) coincide con la medida en pc1-karen con p = 4 a 16 (diferencia ≤ 0,03). Es desbalance, no volumen de la LET. La partición ponderada por costo, una extensión que no implementamos, lo corregiría. v1, v3 y v4 no lo sufren porque reparten trozos pequeños de forma dinámica.
- **Más procesos que hilos.** El sistema operativo alterna los procesos y cada colectivo espera al que quedó fuera de turno. Por eso MPI cae con p = 16 en pc2-camila y en portatil-camila. En memoria compartida el reparto dinámico lo absorbe: el speedup se mantiene o baja menos del 10 %.
- **El compilador, no OpenMP.** En mac-karen, OpenMP con p = 1 tarda 1,4-1,7 veces lo que la secuencial. Compilada con gcc-16 (el compilador de OpenMP en macOS), la secuencial tarda lo mismo que OpenMP con p = 1 (9,63 s frente a 9,57 s): clang genera un recorrido más rápido en ese procesador (`resultados/medicion_compilador/`). En los equipos con gcc no hay diferencia.
- **GPU.** El recorrido domina (90-94 % con N = 200 000), y lo limita el acceso a memoria más que los FLOPs: `double` es solo 1,6-1,8 veces más lento, no 32. El PCIe solo pesa al subir las partículas (1-2 %). Con N pequeño pesan más el orden y la construcción, que son lanzamientos cortos de kernels.

## 6. Historial de git y proceso

- **Ramas y pull requests.** El repositorio tiene 202 commits (174 sin contar los merges): 132 de Karen y 42 de Camila. `main` siempre compila y pasa las pruebas. Cada tarea vive en su rama (`feat/v2-mpi`, `feat/v3-openmp`, `fix/criterios-verificacion`…) y entra por pull request, con la revisión de la otra integrante: los pull requests llegan al #28.
- **Convenciones y etiquetas.** Los commits llevan prefijo y capa: `feat(v4): …`, `test(dominio): …`, `docs: …`. Cada fase cerrada tiene su etiqueta: `v0.1-esqueleto`, `v0.2-dominio-c`, `v0.3-dominio-python`, `v0.4-memoria-compartida` y `v0.5-distribuida-gpu`.
- **Pruebas primero.** La prueba de cada función se escribió antes que la función. `make test` corre las pruebas de C, las de v3 y v4, 475 de Python y las de la página web.
- **Uso de IA.** El código se escribió con asistentes de IA, con una regla: nada entra si su autora no puede explicarlo y modificarlo a mano. `docs/PROMPTS.md` registra cada solicitud, 95 hasta ahora, con las correcciones hechas a mano.
