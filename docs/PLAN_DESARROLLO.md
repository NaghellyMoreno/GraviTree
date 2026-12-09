# GraviTree · Plan de desarrollo

Este documento describe cómo se construye GraviTree: los principios de trabajo, la arquitectura, el contrato común entre versiones, el algoritmo base y las fases de desarrollo con sus criterios de salida. El detalle técnico vive en [`ALGORITMO.md`](ALGORITMO.md) (contrato y algoritmo) y [`ARQUITECTURA.md`](ARQUITECTURA.md) (capas y puerto `Motor`); este plan los ordena en el tiempo.

## 1. Objetivo

Implementar una simulación gravitacional de N cuerpos (20 000 a 200 000 partículas) con el algoritmo de Barnes-Hut y paralelizarla en cinco versiones que comparten un mismo algoritmo base:

| Versión | Modelo de paralelismo | Lenguaje | Dificultad que resuelve |
| --- | --- | --- | --- |
| v1 | Procesos con `multiprocessing` | Python | Compartir o reconstruir el árbol entre procesos, decidido con mediciones |
| v2 | Paso de mensajes con MPI | Python (mpi4py) | Particionar el espacio y enviar solo las partes remotas del árbol que cada proceso necesita |
| v3 | Memoria compartida con OpenMP | C | Construir el árbol en paralelo a partir del orden Morton y balancear la carga |
| v4 | Hilos explícitos con pthreads | C | Lo mismo que v3, con control manual de hilos, barreras y cola de trabajo |
| v5 | GPU con CUDA (Google Colab, T4) | C/CUDA | Árbol plano, partículas ordenadas y recorrido sin recursión con poca divergencia en los warps |

Una versión se considera correcta si sus aceleraciones coinciden con las de la suma directa O(N²) sobre un N pequeño, con un error relativo aceptable para el θ elegido, y si la energía total se conserva durante la simulación.

## 2. Principios de trabajo

### Desarrollo asistido por IA

El código se escribe con ayuda de asistentes de IA. La sustentación y la demostración se hacen sin ellos, así que la regla principal es: **nada entra al repositorio si su autora no puede explicarlo línea por línea y modificarlo a mano**. Las demás reglas sirven para cumplir esa.

1. **Especificación antes que código.** `ALGORITMO.md` define estructuras, nombres, parámetros y formatos. Cada solicitud a la IA la incluye, de modo que las cinco versiones resultan compatibles.
2. **Pasos pequeños.** Cada solicitud pide una sola función o un módulo de menos de unas 150 líneas, que se ejecuta y se prueba antes de continuar.
3. **Pruebas primero.** La prueba de una función se escribe antes que la función, y nunca se ajusta para que pase un código incorrecto.
4. **Lectura de cada cambio.** La autora lee todo lo generado antes del commit; lo que no puede explicar, no se sube.
5. **Revisión cruzada.** Todo entra por pull request y lo aprueba la otra integrante, que también debe poder explicarlo.
6. **Registro.** [`PROMPTS.md`](PROMPTS.md) anota cada solicitud: fecha, autora, resumen y correcciones hechas a mano.
7. **Dependencias acotadas.** Solo NumPy, Numba, mpi4py, OpenMP, pthreads y CUDA/Thrust. Cualquier otra biblioteca propuesta se rechaza.
8. **Determinismo.** Semilla fija, mismos valores por defecto en todas las versiones y ninguna aleatoriedad dentro del cálculo.
9. **Estilo automático.** `ruff` y `black` para Python; `clang-format` para C y CUDA.

### Convenciones de git

- **Ramas:** `main` siempre compila y pasa las pruebas. Cada tarea vive en su rama, con el formato `<tipo>/<tarea-corta>` y los mismos tipos que los prefijos de los commits (`feat/`, `fix/`, `docs/`, `test/`, `refactor/`): `feat/genera-distribuciones`, `feat/dominio-c`, `feat/v1-multiprocessing`, `feat/v3-openmp`, etc.
- **Commits** con prefijo y capa: `feat(dominio): construcción del octree por niveles`, `feat(v4): barrera con mutex y variable de condición`, `test(dominio): θ = 0 coincide con la suma directa`, `docs: …`, `perf: …`.
- **Pull requests:** qué cambia, en qué capa, cómo se probó (salida de `make test`) y qué parte generó la IA. Un pull request que introduce E/S o paralelismo en `dominio/` se rechaza.
- **Etiquetas:** una por fase cerrada (ver sección 6).

## 3. Arquitectura

GraviTree sigue una arquitectura limpia. La **regla de dependencias** dice que el código interno no conoce al externo: el algoritmo (física, Morton, árbol y recorrido) no sabe si se ejecuta con procesos, hilos, MPI o una GPU, ni de dónde vienen los datos.

| Capa | Contenido | Depende de |
| --- | --- | --- |
| Dominio | Partículas, física, Morton, ordenamiento, árbol, recorrido. Funciones puras, sin E/S ni paralelismo | Nada |
| Aplicación | Casos de uso (simular, verificar, medir) y el puerto `Motor` | Dominio |
| Adaptadores | Lectura de archivos, CSV de tiempos, línea de comandos | Aplicación y dominio |
| Versiones | Implementaciones del puerto `Motor`: secuencial, v1 a v5 | Aplicación y dominio |
| Presentación | Página de resultados, presentación e informe | Solo los CSV de `resultados/` |

### El puerto `Motor`

Cada versión entrega un motor; `simulacion` orquesta el leapfrog y mide cada fase sin saber qué versión está usando. Las firmas del puerto (`c/include/gravitree/motor.h` en C y el `Protocol` de `python/gravitree/aplicacion/motor.py` en Python) están en [`ARQUITECTURA.md`](ARQUITECTURA.md#el-puerto-motor); este plan no las repite. Un paso de simulación es: medio *kick*, *drift*, `ordenar`, `construir_arbol`, `aceleraciones` y medio *kick*. Cada llamada se cronometra por separado, lo que da directamente el desglose por fase que pide el análisis de la GPU.

Con este diseño, `v3_openmp.c` y `v4_pthreads.c` son adaptadores cortos que reparten los rangos del dominio sin copiar el algoritmo, y agregar una sexta versión no exige tocar el dominio.

### Estructura del repositorio

```
gravitree/
├── README.md  LICENSE  Makefile  environment.yml  pyproject.toml
├── .gitignore  .gitattributes  .clang-format
├── assets/marca/        logo (ícono y horizontal) y paleta.css
├── docs/                PLAN_DESARROLLO.md  ALGORITMO.md  ARQUITECTURA.md  PROMPTS.md  informe/
├── python/gravitree/    dominio/  aplicacion/  adaptadores/  versiones/ (secuencial, v1, v2)
├── c/                   include/gravitree/  src/{dominio,aplicacion,adaptadores,versiones}/  tests/
├── cuda/                v5: gravitree.cu y notebook de Colab
├── tools/               genera.py  verifica.py  graficas.py
├── tests/               golden/  python/
├── web/                 index.html (presentación)  resultados.html
├── resultados/          un CSV por versión y equipo
└── data/                condiciones iniciales grandes (fuera de git)
```

## 4. Contrato común

Todas las versiones leen y escriben lo mismo, de modo que un solo script verifica las cinco y otro las grafica.

**Entrada.** Archivo de texto con N filas y 7 columnas separadas por espacios: `x y z vx vy vz m`. Las líneas que empiezan con `#` son comentarios. Se trabaja en doble precisión; la única excepción es v5 CUDA, con el kernel de fuerzas en precisión mixta: dx = p − x_i y la acumulación de aceleraciones en double; |d|², la raíz, la división y f·dx en float (sección 8).

**Parámetros comunes:**

| Parámetro | Por defecto | Descripción |
| --- | --- | --- |
| `--input` | obligatorio | Archivo de condiciones iniciales |
| `--steps` | 100 | Pasos de tiempo |
| `--dt` | 0.001 | Paso de tiempo |
| `--eps` | 0.01 | Suavizado ε |
| `--theta` | 0.5 | Criterio de apertura; 0 equivale a la suma directa |
| `-p` | 1 | Procesos o hilos (en MPI lo fija `mpirun -n`) |
| `--dump-acc` | — | Guarda las aceleraciones del paso 0 para verificar |
| `--energy` | — | CSV con la energía de cada paso |
| `--timing` | — | CSV de tiempos por fase |
| `--equipo` | — | Etiqueta del computador donde se mide |

**Parámetros propios:** `--estrategia {compartida,local,mensajes}` (v1), `--particion {conteo,costo}` (v2), `--schedule {static,dynamic}` (v3), `--chunk` (v4), `--block` y `--ordenar/--no-ordenar` (v5). Son los puntos donde se hacen los cambios pedidos en la demostración: estrategia de particionado, criterio θ y asignación de partículas a warps.

**Salidas:**

- `--dump-acc`: binario N×3 `float64` con las aceleraciones **en el orden original del archivo**, no en el orden Morton.
- `--energy`: CSV `paso,cinetica,potencial,total`.
- `--timing`: CSV `version,equipo,N,p,theta,paso,fase,segundos`, con las fases `orden`, `construccion`, `recorrido`, `integracion` y `comunicacion`.

**Comportamiento:** leapfrog *kick–drift–kick*; las aceleraciones iniciales se calculan antes del primer *kick*; la caja raíz se ajusta a las partículas en cada paso.

## 5. Algoritmo base

El dominio se implementa en C (`c/src/dominio/`) y en Python con Numba (`python/gravitree/dominio/`), con los mismos nombres y la misma estructura. Toda función de trabajo pesado recibe un rango `[desde, hasta)`: paralelizar consiste en repartir rangos, no en reescribir el algoritmo.

| Módulo | Funciones principales | Notas |
| --- | --- | --- |
| `io` (adaptador) | `leer_particulas`, `guardar_acc` | Las aceleraciones se devuelven al orden original con la permutación `perm` |
| `caja` | `caja_raiz` | Cubo mínimo que contiene a todas las partículas |
| `morton` | `expandir_bits`, `claves_morton` | 21 bits por eje, clave de 63 bits |
| `orden` | `radix_histograma`, `radix_dispersar`, `permutar` | Radix sort por pasadas de 8 bits, por rangos; la versión secuencial puede usar `qsort` |
| `prefijas` | `scan_bloque`, `scan_desplazar` | Sumas prefijas de `m`, `m·x`, `m·y`, `m·z` por bloques; dan masa y centro de masa de cualquier rango en O(1) |
| `arbol` | `contar_hijos`, `escribir_hijos`, `construir_arbol` | Construcción nivel por nivel sobre el arreglo ordenado; arreglos planos `inicio`, `cuenta`, `masa`, `cm`, `lado`, `primer_hijo`, `siguiente` |
| `fuerzas` | `acc_particula`, `acc_rango`, `acc_directa` | Recorrido sin recursión con el puntero `siguiente`; criterio `lado² < θ²·r²`; cuenta interacciones por partícula como medida de costo |
| `mpi` (dominio puro) | `distancia_a_caja`, `celdas_para_caja` | Qué celdas y hojas necesita un proceso remoto, según θ y la caja de su dominio |
| `energia` | `cinetica`, `potencial_directa`, `potencial_bh` | La potencial directa solo para N pequeño |
| `integrador` | `kick`, `drift` | Por rangos |

**Hojas en la profundidad máxima.** Con 21 niveles, partículas casi superpuestas (frecuentes en distribuciones muy concentradas) pueden compartir la celda más pequeña. El árbol admite hojas con más de una partícula en ese nivel, y `acc_particula` suma de forma directa dentro de ellas. Es la única excepción a «a lo sumo una partícula por celda».

**Reutilización por versión:**

| Versión | Parte de | Qué se paraleliza |
| --- | --- | --- |
| v1 multiprocessing | Dominio en Python | `acc_rango` por trozos en orden Morton; el árbol en memoria compartida, reconstruido en cada proceso o enviado por mensajes |
| v2 MPI | Dominio en Python | Cada proceso recibe un tramo de la curva Morton; intercambia solo las celdas que devuelve `celdas_para_caja` |
| v3 OpenMP | Dominio en C | `parallel for` sobre los rangos de Morton, radix, scan, niveles y fuerzas; `schedule(dynamic)` para balancear |
| v4 pthreads | Dominio en C | Los mismos rangos repartidos a mano, barreras entre fases y cola de trozos con contador atómico |
| v5 CUDA | Dominio en C traducido a kernels | Un kernel por función de rango; `thrust::sort_by_key`; tiempos por fase con `cudaEvent` |

## 6. Fases de desarrollo

Cada fase termina con un criterio de salida verificable y una etiqueta en git. Las fases 3 y 4 dependen solo de las anteriores, por lo que sus versiones se desarrollan en paralelo entre las integrantes.

| Fase | Contenido | Responsable | Etiqueta |
| --- | --- | --- | --- |
| 0 | Fundamentos del repositorio | Karen | `v0.1-esqueleto` |
| 1 | Dominio en C y versión secuencial | Karen | `v0.2-dominio-c` |
| 2 | Dominio en Python y versión secuencial | Karen | `v0.3-dominio-python` |
| 3 | Memoria compartida: v1, v3 y v4 | Karen (v1, v4), Camila (v3) | `v0.4-memoria-compartida` |
| 4 | Memoria distribuida y GPU: v2 y v5 | Karen (v2), Camila (v5) | `v0.5-distribuida-gpu` |
| 5 | Verificación integral y robustez | Ambas | `v0.9-verificado` |
| 6 | Medición y análisis | Ambas | `v0.9.1-analizado`|
| 7 | Documentación y entrega | Ambas | `v1.0` |

### Fase 0 · Fundamentos del repositorio

- Estructura de carpetas, `Makefile` (`test`, `bench`, `web`), `environment.yml`, `pyproject.toml`, `.gitignore`, `.gitattributes`, `.clang-format`, `LICENSE`.
- README con la marca, instalación en macOS, Ubuntu y WSL2, y la tabla de versiones.
- `ALGORITMO.md`, `ARQUITECTURA.md` y `PROMPTS.md`.
- `tools/genera.py` con tres distribuciones (uniforme, dos cúmulos en colisión y volumen concentrado) y semilla fija; archivo de referencia `tests/golden/ic_2000.txt`.

**Criterio de salida:** `make test` termina sin errores en macOS, Ubuntu y WSL2.

### Fase 1 · Dominio en C y versión secuencial

- Encabezados `dominio.h` y `motor.h`: son el acuerdo entre las versiones en C y CUDA.
- Módulos del dominio en el orden de la tabla de la sección 5, cada uno con sus pruebas en `c/tests/test_dominio.c`.
- `simulacion.c`, adaptadores (`io.c`, `tiempos_csv.c`, `cli.c`) y motor secuencial.
- `tools/verifica.py` y las aceleraciones de referencia de la suma directa sobre el archivo golden.

**Criterio de salida:** pruebas unitarias en verde; θ = 0 coincide con la suma directa (error < 10⁻¹⁰); θ = 0,5 con mediana de error < 10⁻²; energía conservada en 100 pasos (|ΔE/E₀| < 10⁻³).

### Fase 2 · Dominio en Python y versión secuencial

- Traducción del dominio a Python con Numba, con los mismos nombres, arreglos y rangos.
- Pruebas equivalentes en `tests/python/`.
- Motor secuencial y CLI con los mismos parámetros que la versión en C.

**Criterio de salida:** pruebas en verde y aceleraciones de Python y C coincidentes para el mismo θ.

### Fase 3 · Memoria compartida (v1, v3, v4)

- **v1 multiprocessing:** las tres estrategias para el árbol (memoria compartida, reconstrucción local y mensajes), con `Pool` creado una sola vez, trozos en orden Morton y comparación medida entre estrategias.
- **v3 OpenMP:** Morton, radix, scan y niveles en paralelo; fuerzas con `schedule(dynamic)`; compilación con `OMPCC`.
- **v4 pthreads:** hilos creados una vez por simulación, barrera propia con mutex y variable de condición (macOS no ofrece `pthread_barrier_t`) y cola de trozos con contador atómico; revisión con `-fsanitize=thread`.

**Criterio de salida:** las tres versiones pasan `verifica.py` con distintos valores de p.

### Fase 4 · Memoria distribuida y GPU (v2, v5)

- **v2 MPI:** caja global con `Allreduce`; partición por tramos de la curva Morton (por conteo y ponderada por costo); árbol local; árbol esencial local con `celdas_para_caja` y el `Alltoallv` de la LET en `construir_arbol`; recolección con `Gatherv`; registro de bytes recibidos por proceso frente al tamaño del árbol completo, como evidencia de que el árbol no se replica; lanzamiento siempre con `mpirun … python -m mpi4py -m gravitree.versiones.v2_mpi`, para que un error en un proceso termine a todos en vez de colgarlos (detalle en `ALGORITMO.md`, «Plan de paralelización de v2»).
- **v5 CUDA:** kernels de caja, Morton, construcción por niveles, fuerzas e integración; `thrust::sort_by_key`; recorrido sin recursión; `cudaEvent` por fase; `compute-sanitizer` (memcheck y racecheck); notebook de Colab ejecutado con sus salidas.

**Criterio de salida:** v2 pasa `verifica.py` con `mpirun -n 1, 2, 4`; v5 pasa con la tolerancia de `float` y sin errores de `compute-sanitizer`.

### Fase 5 · Verificación integral y robustez

- Las cinco versiones contra el archivo golden con θ = 0; 0,3; 0,5 y 0,7.
- Ejecución con las distribuciones de dos cúmulos y volumen concentrado, observando el balance de carga con un monitor del sistema.
- Prueba completa sin conexión a internet en los equipos de presentación.

**Criterio de salida:** todas las versiones correctas en las tres distribuciones, con los criterios de la sección 8 (`tools/matriz_verificacion.sh` sin filas que fallen).

### Fase 6 · Medición y análisis

- Escalado con p = 1, 2, 4, 6, 8, 12 y 16 en los equipos de escritorio, con sus núcleos e hilos en `resultados/equipos.csv` (`pc1-karen`: 8 núcleos y 16 hilos), incluido el efecto de usar más procesos que núcleos.
- Desglose por fase en la GPU, y el costo de la precisión mixta del kernel de fuerzas de v5 frente a todo en `float` (sección 8).
- Gráficas de speedup, eficiencia y fases con `tools/graficas.py` y la página `web/resultados.html`.
- Análisis de dónde se aplanan las curvas: núcleos físicos frente a hilos virtuales, ancho de banda de memoria y fracción secuencial.

### Fase 7 · Documentación y entrega

- Informe de máximo seis páginas: diseño de cada versión, mediciones, análisis y verificación.
- Página de presentación en `web/index.html`.
- Notebook de CUDA con la sesión ejecutada.
- Repositorio con su historial y la etiqueta `v1.0`.

## 7. Alcance mínimo y extensiones

El alcance mínimo de cada versión es el que exige el enunciado. Estas partes se consideran extensiones y se implementan después del mínimo:

1. **v2:** partición ponderada por costo (el mínimo es la partición por conteo).
2. **v1:** comparación exhaustiva de las tres estrategias (el mínimo son dos completas y una tercera con medición acotada).
3. **v3/v4:** radix sort paralelo (el mínimo es ordenamiento por bloques con mezcla, documentado como fracción secuencial).
4. **v5:** votación de warp con `__any_sync` para reducir divergencia (el mínimo es el orden Morton).

La verificación de correctitud nunca se considera extensión.

## 8. Pruebas y verificación

**Pruebas unitarias del dominio** (equivalentes en C y Python):

| Módulo | Prueba | Resultado esperado |
| --- | --- | --- |
| `morton` | `expandir_bits` con valores conocidos | 1 → 1, 2 → 8, 3 → 9 |
| `orden` | Entrada desordenada al azar | Mismas aceleraciones en el orden original |
| `arbol` | Raíz | Masa total y centro de masa global |
| `arbol` | Cada nodo interno | La suma de `cuenta` de los hijos es la del padre |
| `arbol` | Recorrido por `siguiente` | Termina en −1, sin ciclos, visita cada hoja una vez |
| `arbol` | Partículas superpuestas | Hoja de profundidad máxima con varias partículas |
| `fuerzas` | Dos partículas | Coincide con la fórmula con ε |
| `fuerzas` | θ = 0 frente a la suma directa | Error relativo < 10⁻¹² |
| `fuerzas` | Suma directa | Σ mᵢaᵢ ≈ 0 (tercera ley de Newton) |
| `integrador` | Órbita circular de dos cuerpos | Vuelve cerca del inicio con energía casi constante |

**Verificación de versiones** con `tools/verifica.py` (una corrida) y `tools/matriz_verificacion.sh` (fase 5: distribución × θ × p para una versión, con resumen en `resultados/verificacion_<version>.csv`). Los criterios se fijaron con la matriz de la fase 5 (registro en `resultados/f5_matriz_v3/`). Esa matriz mostró que los umbrales iniciales, pensados para el golden uniforme, fallaban también en la versión secuencial: no medían un error de las versiones, sino la aproximación de Barnes-Hut y el paso de tiempo.

**1. Aceleraciones** del paso 0 frente a la suma directa. El enunciado pide un error «aceptable para el θ elegido»: con θ más grande se aceptan celdas más cercanas y el error de la aproximación crece, así que cada θ tiene su límite.

| θ | Criterio |
| --- | --- |
| θ = 0 | Error máximo < 10⁻¹⁰ (10⁻⁵ en CUDA, por la precisión mixta de su kernel de fuerzas) |
| 0 < θ ≤ 0,5 | Mediana < 10⁻² |
| 0,5 < θ ≤ 0,7 | Mediana < 2·10⁻² |
| 0,7 < θ ≤ 1 | Mediana < 5·10⁻² |
| θ > 1 | Mediana informativa |

Cada límite deja al menos 1,5× de margen sobre la mediana de la versión secuencial con N = 2 000 en las tres distribuciones:

| θ | Uniforme (golden) | Cúmulos | Concentrado | Límite | Margen mínimo |
| --- | --- | --- | --- | --- | --- |
| 0,3 | 9,3·10⁻⁴ | 9,1·10⁻⁴ | 6,6·10⁻⁴ | 10⁻² | 10,7× |
| 0,5 | 3,9·10⁻³ | 3,6·10⁻³ | 2,6·10⁻³ | 10⁻² | 2,6× |
| 0,7 | 1,005·10⁻² | 8,0·10⁻³ | 6,2·10⁻³ | 2·10⁻² | 1,99× |
| 1 | 2,6·10⁻² | 1,9·10⁻² | 1,6·10⁻² | 5·10⁻² | 1,94× |

**2. Paso de tiempo:** dt ≤ ¼·√(ε³/(G·M)), con M la masa total. √(ε³/(G·M)) es la escala de tiempo de un encuentro suavizado: una partícula a distancia ε de la masa M tiene aceleración G·M/ε² y recorre ε en ese tiempo. El ¼ da varios pasos por encuentro. Con G = M = 1 y ε = 0,01, dt ≤ 2,5·10⁻⁴. El dt por defecto (10⁻³) es la escala del encuentro misma, 4 veces el límite: sirve para distribuciones poco densas como el golden, donde casi no hay pares a distancia ε, pero no para cúmulos ni concentrado. La regla vale también para la distribución de la demostración. Con θ = 0, la deriva de energía baja unas 4 veces cada vez que dt se reduce a la mitad (leapfrog de orden 2; tiempo total 0,1):

| Distribución | dt = 10⁻³ | 5·10⁻⁴ | 2,5·10⁻⁴ | 1,25·10⁻⁴ |
| --- | --- | --- | --- | --- |
| Cúmulos | 8,4·10⁻⁴ | 2,1·10⁻⁴ | 5,4·10⁻⁵ | 1,3·10⁻⁵ |
| Concentrado | 5,0·10⁻³ | 1,4·10⁻³ | 3,4·10⁻⁴ | 8,6·10⁻⁵ |

**3. Energía**, max_t |E_t − E₀| / |E₀| < 10⁻³:

- **a.** En el golden uniforme con 0 < θ ≤ 0,7 y los valores por defecto (100 pasos, dt = 10⁻³). La deriva máxima es 2,9·10⁻⁵, con θ = 0,7.
- **b.** En cualquier distribución con θ = 0 y dt según la regla, con el mismo tiempo total 0,1: 400 pasos de 2,5·10⁻⁴.
- **c.** Con θ > 0 en cúmulos y concentrado, la energía es informativa. Con θ > 0 la energía potencial se calcula con el árbol (`potencial_bh`, con el mismo θ), y su error de aproximación cambia al moverse las partículas. Por eso la deriva mide el error de `potencial_bh` y no baja al reducir dt: en concentrado con θ = 0,5 da 3,6·10⁻³, 4,3·10⁻³ y 4,9·10⁻³ con dt = 10⁻³, 5·10⁻⁴ y 2,5·10⁻⁴.

Tabla para el informe (versión secuencial, N = 2 000, 100 pasos, dt = 10⁻³): deriva de energía con θ > 0, que muestra cómo crece el error de `potencial_bh` con θ y con la densidad. La columna uniforme es el criterio 3a; las otras dos son informativas.

| θ | Uniforme | Cúmulos | Concentrado |
| --- | --- | --- | --- |
| 0,3 | 3,1·10⁻⁶ | 4,4·10⁻⁴ | 3,5·10⁻³ |
| 0,5 | 6,8·10⁻⁶ | 1,7·10⁻³ | 3,6·10⁻³ |
| 0,7 | 2,9·10⁻⁵ | 4,2·10⁻³ | 6,9·10⁻³ |

Las filas están en `resultados/verificacion_secuencial.csv` (`criterio = energia`).

**Comparación con la secuencial.** Como con θ > 0 la energía de las distribuciones densas no es un criterio, una versión paralela se verifica además comparándola con la secuencial. Se comparan las aceleraciones del paso 0 partícula por partícula, `|a_i − sec_i| / |sec_i|`, y la energía de cada paso:

- **θ = 0, o p = 1:** iguales bit a bit.
- **θ > 0 y p > 1:** p99 de la diferencia < 10⁻¹⁰. El máximo, cuántas partículas pasan de 10⁻¹⁰ y la diferencia de energía, max_t |E_t − E_sec,t| / |E_sec,0|, se reportan como dato, no como criterio.

**Por qué el p99 y no el máximo.** Con p > 1 el centro de masa de cada celda se suma en otro orden y cambia en ~10⁻¹³. Eso basta para que una celda que está justo en el borde de lado² < θ²·r² se abra en una versión y se acepte en la otra. Esa partícula difiere entonces en el orden del error de Barnes-Hut (~10⁻³) sin que haya un error, y con N grande eso le pasa a algunas partículas. Un máximo con tolerancia fija fallaría por esas pocas partículas; el p99 solo falla si la diferencia alcanza a más del 1 % de ellas, y eso ya no es redondeo. TOL_SUMAS = 10⁻¹² de las pruebas de C de v3 y v4 no cambia: ahí se compara el árbol y un paso, no una corrida de la matriz.

Medido con N = 2 000 (`resultados/verificacion_openmp.csv` y `verificacion_pthreads.csv`). v3 y v4 dan los mismos valores porque reparten los mismos trozos. Con θ = 0 o p = 1, las 144 comparaciones salen bit a bit. Con θ > 0 y p > 1, el máximo sobre p = 2, 4, 6 y 12 y, en v3, sobre `static` y `dynamic`:

| Distribución | θ | p99 | Máximo | Partículas > 10⁻¹⁰ | Energía |
| --- | --- | --- | --- | --- | --- |
| Uniforme | 0,3 | 4,3·10⁻¹⁴ | 8,5·10⁻¹⁴ | 0 | 5,9·10⁻¹⁶ |
| Uniforme | 0,5 | 2,7·10⁻¹³ | 8,9·10⁻¹³ | 0 | 1,8·10⁻¹⁵ |
| Uniforme | 0,7 | 4,4·10⁻¹³ | 2,2·10⁻¹² | 0 | 2,1·10⁻¹⁵ |
| Cúmulos | 0,3 | 3,0·10⁻¹³ | 4,8·10⁻¹³ | 0 | 3,9·10⁻¹⁴ |
| Cúmulos | 0,5 | 5,7·10⁻¹³ | 6,7·10⁻¹³ | 0 | 1,2·10⁻¹³ |
| Cúmulos | 0,7 | 9,1·10⁻¹³ | 1,1·10⁻¹² | 0 | 2,4·10⁻¹³ |
| Concentrado | 0,3 | 1,2·10⁻¹³ | 1,3·10⁻¹³ | 0 | 9,0·10⁻¹⁴ |
| Concentrado | 0,5 | 2,6·10⁻¹³ | 3,0·10⁻¹³ | 0 | 1,8·10⁻¹³ |
| Concentrado | 0,7 | 4,4·10⁻¹³ | 7,7·10⁻¹³ | 0 | 4,0·10⁻¹³ |

**Para qué versiones vale.** La tabla de límites por θ (criterio 1), la regla del paso de tiempo (criterio 2) y los criterios de energía (3) valen para las cinco versiones, porque el dominio en Python coincide con el de C. La comparación con la secuencial depende de la versión:

- **v1 multiprocessing:** como v3 y v4, porque usa el mismo árbol global.
- **v2 MPI:** cada proceso usa su árbol local y el árbol esencial, no el global, así que la aceptación de celdas no es la misma que en la secuencial. Con θ > 0 se compara como en la prueba E2 del dominio: la mediana y el p99 del error frente a la suma directa tienen que ser ≤ 1,1× los de la secuencial. Con θ = 0, el error máximo frente a la suma directa tiene que ser < 10⁻¹⁰.
- **v5 CUDA:** kernel de fuerzas en precisión mixta: dx = p − x_i y la acumulación de aceleraciones en double; |d|², la raíz, la división y f·dx en float. El criterio es el de la tabla: con θ = 0, error máximo < 10⁻⁵ con `verifica.py --float`. **Comparación con la secuencial:** con θ > 0, el p99 de |a_i − sec_i| / |sec_i| < 10⁻⁵, la misma tolerancia de `float` que con θ = 0, y las interacciones de cada partícula iguales a las de C. Con el núcleo en precisión mixta no puede ser bit a bit, así que `tools/matriz_verificacion.sh -f` aplica el p99 < 10⁻⁵ también con θ = 0; el máximo, las partículas que pasan de 10⁻⁵ y la diferencia de energía son datos, por la misma razón que con p > 1: el árbol de la GPU suma las prefijas en otro orden y una celda en el borde del criterio de apertura puede cambiar de decisión. El programa no escribe las interacciones, así que las comprueban las pruebas de v5 (`pruebas.cu`): con el mismo árbol, iguales a las de `acc_rango` de C en las tres distribuciones y con los θ de la matriz.

  La variante se eligió midiendo con NumPy en `float32` la suma directa (θ = 0) de las tres distribuciones con N = 2 000. En la tabla va el peor caso de las tres:

  | Qué va en `double` | Error máximo | Margen frente a 10⁻⁵ |
  | --- | --- | --- |
  | Nada (todo en `float`) | 7,7·10⁻⁶ | 1,3× |
  | La suma (posiciones y resta en `float`) | 7,3·10⁻⁶ | 1,4× |
  | La resta (suma en `float`) | 2,9·10⁻⁶ | 3,4× |
  | La resta y la suma (la elegida) | 3,6·10⁻⁷ | 27× |
  | Todo (como C) | 1,3·10⁻¹⁴ (la suma directa de v5 en `double` contra NumPy) | — |

  Con posiciones en `float` (error de ~6·10⁻⁸) y vecinos a distancia ε = 0,01, `dx` ya tiene un error relativo de ~6·10⁻⁶; y el error de una suma en `float` crece con N. En la T4 el `double` tiene 32 veces menos FLOPs que el `float`. El costo se midió en la fase 6, con N = 200 000 y θ = 0,5 (`resultados/medicion_v5/README.txt`): el recorrido en precisión mixta tarda 1,5-1,6 veces lo que todo en `float` y 0,57-0,62 veces lo que todo en `double` (el recorrido lo limita la memoria más que los FLOPs), y todo en `float` llega a 1,3-2,5·10⁻⁵ de error máximo frente al núcleo en `double`, por encima de 10⁻⁵; la mixta, a 7·10⁻⁷.

**v1:** su matriz (`resultados/verificacion_multiprocessing.csv`, p ∈ {1, 2, 4, 6} y las tres estrategias, con la secuencial de Python como referencia) da 423 filas que pasan, 0 que fallan y 315 informativas, con diferencia 0 frente a la secuencial en todas (detalle en `ALGORITMO.md`, «Plan de paralelización de v1»).

**v2:** su matriz (`resultados/verificacion_mpi.csv`, `tools/matriz_verificacion.sh mpi build/py/gravitree_mpi -r build/py/gravitree_secuencial -p "1 2 4" -c esencial`, con la secuencial de Python como referencia) da **114 filas que pasan, 0 que fallan y 42 informativas** (≈ 9 min en el Mac):

- **Pasan:** los criterios 1 y 3 de las 36 corridas (9 de máximo con θ = 0, 27 de mediana con θ > 0 y 18 de energía); con p = 1, las 24 comparaciones bit a bit con la referencia (aceleraciones y energía, diferencia 0); con p > 1 y θ > 0, las 18 de mediana y las 18 de p99 de `-c esencial` (≤ 1,1× la referencia). Con p > 1 y θ = 0, el criterio es el máximo de verifica: a lo sumo 1,2·10⁻¹⁴.
- **Informativas:** las 18 de energía con θ > 0 en cúmulos y concentrado (3c) y las 24 de diferencia de energía con la referencia con p > 1.
- **Resultado:** con θ > 0, la mediana y el p99 de v2 son los de la referencia en sus 3 cifras, en las tres distribuciones y con p ∈ {2, 4} (la razón con la referencia es 1,0000 ± 10⁻⁴, por el redondeo del límite). La diferencia de energía con la referencia es 0 con θ = 0, ≤ 4·10⁻¹⁴ con θ > 0, salvo cúmulos con θ = 0,5 (2,5·10⁻⁹) y concentrado con θ = 0,7 (2,9·10⁻⁷). En el paso 0 ninguna partícula difiere más de 10⁻¹⁰ de la referencia (máximo 4,7·10⁻¹³), y la diferencia de energía aparece de golpe en un solo paso (el 44 y el 31), primero en la cinética: es la celda en el borde de la explicación del p99, durante los 100 pasos (detalle en `ALGORITMO.md`, «Lo medido»).
- **La matriz detecta un error de v2:** con un motor mutado (en un clon, no se subió) que ignora la LET del proceso 0, la matriz termina con código 1 (detalle en `ALGORITMO.md`, «Plan de paralelización de v2»).

**v5:** su matriz (`resultados/verificacion_cuda.csv`, en la T4 de Colab: `tools/matriz_verificacion.sh cuda gravitree_cuda -p 1 -f -v "" -v "--no-ordenar"`, con la secuencial de C como referencia) da 60 filas que pasan, 0 que fallan y 84 informativas. `--no-ordenar` da los mismos valores que sin la opción en todas las filas. Frente a la secuencial, ninguna partícula pasa de 10⁻⁵ y el p99 queda al menos 64 veces por debajo del límite; las interacciones de cada partícula son iguales a las de C en las tres distribuciones con los cuatro θ (pruebas de v5, con el mismo árbol). Valores sin opciones:

| Distribución | θ | p99 | Máximo | Partículas > 10⁻⁵ | Energía |
| --- | --- | --- | --- | --- | --- |
| Uniforme | 0 | 1,2·10⁻⁷ | 3,2·10⁻⁷ | 0 | 1,0·10⁻⁹ |
| Uniforme | 0,3 | 1,2·10⁻⁷ | 3,5·10⁻⁷ | 0 | 5,8·10⁻¹⁰ |
| Uniforme | 0,5 | 1,3·10⁻⁷ | 3,5·10⁻⁷ | 0 | 4,3·10⁻¹⁰ |
| Uniforme | 0,7 | 1,5·10⁻⁷ | 5,1·10⁻⁷ | 0 | 7,9·10⁻¹¹ |
| Cúmulos | 0 | 8,9·10⁻⁸ | 1,5·10⁻⁷ | 0 | 6,2·10⁻⁸ |
| Cúmulos | 0,3 | 8,6·10⁻⁸ | 3,2·10⁻⁷ | 0 | 4,2·10⁻⁸ |
| Cúmulos | 0,5 | 8,5·10⁻⁸ | 3,3·10⁻⁷ | 0 | 3,6·10⁻⁸ |
| Cúmulos | 0,7 | 1,1·10⁻⁷ | 4,9·10⁻⁷ | 0 | 4,5·10⁻⁸ |
| Concentrado | 0 | 7,7·10⁻⁸ | 1,0·10⁻⁷ | 0 | 6,1·10⁻⁸ |
| Concentrado | 0,3 | 6,8·10⁻⁸ | 9,4·10⁻⁸ | 0 | 3,5·10⁻⁸ |
| Concentrado | 0,5 | 7,2·10⁻⁸ | 1,3·10⁻⁷ | 0 | 4,6·10⁻⁸ |
| Concentrado | 0,7 | 8,6·10⁻⁸ | 1,7·10⁻⁷ | 0 | 4,3·10⁻⁸ |

**Dominio en C frente a dominio en Python:** coincidencia casi a precisión de máquina.