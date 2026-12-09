# GraviTree · Reglas del proyecto

Simulación de N cuerpos con Barnes-Hut (octree ordenado por Morton, recorrido sin recursión) en 5 versiones paralelas. Plan completo: `docs/PLAN_DESARROLLO.md`.

**Regla de oro:** nada entra al repositorio si quien lo sube no puede explicarlo línea por línea y cambiarlo a mano. La sustentación y la demo son sin IA.

## Documentos de referencia

- `docs/ALGORITMO.md` — contrato común (entrada, parámetros, salidas) y módulos del algoritmo base. **Fuente de verdad.** Leerlo antes de escribir código; no inventar nombres, parámetros ni formatos que no estén ahí.
- `docs/ARQUITECTURA.md` — capas, regla de dependencias y puerto `Motor`.
- `docs/PROMPTS.md` — registro del uso de IA.

## Arquitectura limpia

Capas: dominio → aplicación → adaptadores → versiones → presentación.

**Regla de dependencias (no negociable):**
- `dominio/` (Python `python/gravitree/dominio/`, C `c/src/dominio/`) **no importa nada de afuera**: ni `aplicacion`, ni `adaptadores`, ni `versiones`. Sin E/S (no abre archivos, no imprime), sin paralelismo (ni hilos, ni procesos, ni MPI, ni OpenMP).
- `aplicacion/` depende solo del dominio y del puerto `Motor`; nunca nombra una versión concreta.
- `adaptadores/` y `versiones/` pueden depender de aplicación y dominio.
- `web/` y el informe solo leen los CSV de `resultados/`.
- Toda función de trabajo pesado del dominio recibe un rango `[desde, hasta)`. Paralelizar = repartir rangos, nunca copiar el algoritmo.

**Puerto `Motor`:** en C, struct de punteros a función en `c/include/gravitree/motor.h` (`nombre`, `iniciar`, `ordenar`, `construir_arbol`, `aceleraciones`, `kick(ps, dt_medio)`, `drift(ps, dt)`, `reunir`, `cerrar`); en Python, un `Protocol` en `python/gravitree/aplicacion/motor.py` con los mismos miembros. `ordenar` hace Morton + orden (en MPI, además redistribuye). En MPI, `construir_arbol` además intercambia el árbol esencial y arma el árbol combinado. `reunir` existe en MPI (junta las partículas en el proceso 0) y en CUDA (las baja de la GPU); en las demás versiones es `NULL`/`None`. Cada versión es un adaptador que implementa el `Motor`.

**Parámetros:** `iniciar(const Parametros *par)` no recibe `p` aparte: `par->p` es la única fuente, y en MPI se usa el tamaño del comunicador, que tiene que coincidir con `par->p` (si no, código 2). Las opciones propias de cada versión (`--schedule`, `--chunk`…) las guarda `cli.c` en `par->extra` (máximo 16 pares clave=valor), y las versiones las leen **solo** con `param_extra(par, clave, por_defecto)`.

**`Particulas` guarda el estado del orden** (`dominio.h`): `claves`, `perm` y `caja`. `ordenar` los calcula y `construir_arbol` los lee. `perm[k]` es siempre el índice en el archivo original. En Python, `ordenar` reescribe los arreglos en su lugar; en v2, donde n cambia, son vistas `[:n]` de buffers del motor, que las reasigna.

**`simulacion` es dueña del leapfrog:** orquesta *kick–drift–kick* llamando al puerto y mide cada llamada como una fase separada. Ninguna versión implementa su propio bucle de pasos.

**Medición:**
- La comunicación interna de una versión se registra con `medicion_sumar(fase, segundos)` de `aplicacion/medicion`, y `simulacion` la resta de la fase que la contiene; en MPI son las llamadas MPI de `ordenar` y de `construir_arbol` (`Allreduce`, `Allgather`, `Alltoall` y `Alltoallv`), y en CUDA, la subida de las partículas a la GPU. Así `comunicacion` refleja toda la comunicación de MPI y todo el PCIe de CUDA.
- En CUDA, cada función del `Motor` espera a la GPU antes de volver: los lanzamientos son asíncronos y `simulacion` mide con el reloj de la CPU. Espera con dos marcas `cudaEvent` alrededor de su trabajo, que además dan el tiempo de la fase en la GPU; con `--timing`, el `Motor` los escribe en stderr al cerrar, para compararlos con el CSV.
- La energía (cálculo y `reunir`) y el `--dump-acc` no se cronometran. Las mediciones de escalado se corren **sin `--energy`**.
- Si existe `reunir` (MPI y CUDA), el potencial con árbol (N > `ENERGIA_N_DIRECTA`) usa un árbol nuevo de las partículas reunidas, no el árbol del paso (en Python y en C). En CUDA, `cuda_reunir` no arma un árbol: baja las claves, `perm` y la caja que necesita el de `simulacion`.

**Funciones del dominio para paralelizar** (siguen siendo puras y por rango):
- Orden: `radix_histograma` y `radix_dispersar` (radix por pasadas de 8 bits). `qsort`/`ordenar_por_clave` **solo en la versión secuencial, en el proceso principal de v1 y en cada proceso de v2 sobre sus claves locales** (en un proceso de v2 no hay hilos entre los que repartir trozos, y `argsort` estable da la misma permutación que el radix LSD). v1 delega `ordenar` y `construir_arbol` en un `MotorSecuencial` interno: juntos son ≈ 3 % del paso con N = 200 000 y p = 1 (2,9 % y 3,4 % en dos corridas) (medición en `docs/ALGORITMO.md`, «Plan de paralelización de v1»), así que el radix no se traduce a Python.
- Sumas prefijas: `scan_bloque` y `scan_desplazar` (por bloques).
- MPI: `distancia_a_caja` y `celdas_para_caja(arbol, caja, theta)`, que devuelve las celdas aceptadas y las hojas que se envían a un proceso remoto. El envío de mensajes es de la versión, no del dominio. `acc_indices`, que es `acc_rango` sobre una lista de índices, porque en el árbol combinado de v2 las partículas locales no son contiguas.

**Índices y punteros:** las funciones del dominio reciben las partículas como parámetro (`const Particulas *ps`); el árbol **no guarda punteros** a ellas. `i`, `inicio` y `cuenta` son índices del arreglo **ordenado por Morton**; `perm` los traduce al orden original.

**Hojas:** a lo sumo una partícula por hoja, **excepto en la profundidad máxima (21)**, donde una hoja puede tener varias. `acc_particula` hace suma directa dentro de cada hoja que abre.

**Celda propia:** el criterio de apertura es la función del dominio `celda_aceptable(a, ps, nodo, i, theta)`, que usa `acc_particula(a, ps, i, theta, eps, acc, &interacciones)`. **Nunca acepta una celda que contiene a la partícula `i`** (`inicio <= i < inicio + cuenta`): con θ > 1/√3 la partícula se atraería a sí misma. La regla es solo de `acc_particula`; `celdas_para_caja` no la necesita. Pruebas: una celda armada que con θ = 0,9 cumpliría `lado² < θ²·r²` y en la que `celda_aceptable` debe devolver falso, y además la comparación de `acc_rango` contra `acc_directa` con θ = 0,9.

## Contrato común

Las 5 versiones aceptan los mismos parámetros (`--input --steps --dt --eps --theta -p --dump-acc --energy --timing --equipo`), leen el mismo formato (`x y z vx vy vz m`, `#` = comentario, `float64`) y escriben las mismas salidas (`--dump-acc` en el **orden original** del archivo, CSV de energía y de tiempos). Detalle en `docs/ALGORITMO.md`.

## Cómo trabajar (vibe coding)

1. **Especificación antes que código:** todo cambio respeta `docs/ALGORITMO.md`.
2. **Una función por prompt:** una sola función o un módulo de menos de ~150 líneas. Nunca «hazme el proyecto». Se ejecuta y se prueba antes de seguir.
3. **Pruebas primero:** escribir la prueba antes que la función. **La prueba nunca se ajusta para que pase un código malo.**
4. **Leer cada diff** y explicar lo que no se entienda; si no se puede explicar, no se sube.
5. **Revisión cruzada:** todo entra por pull request aprobado por la otra autora.
6. **Registro:** cada prompt se anota en `docs/PROMPTS.md` (fecha, autora, prompt, correcciones a mano).
7. **Nada de magia:** solo NumPy, Numba, mpi4py, OpenMP, pthreads y CUDA/Thrust. Rechazar cualquier otra librería.
8. **Determinismo:** semilla fija, mismos valores por defecto en todas las versiones, sin aleatoriedad en el cálculo.
9. **Estilo automático:** `ruff` y `black` (Python, línea 100), `clang-format` estilo LLVM (C y CUDA).

## Convenciones

- **Nombres en español** (funciones, variables, archivos, commits): `construir_arbol`, `acc_rango`, `desde`, `hasta`.
- C: `gnu11`, sin recursión, sin variables globales, `malloc`/`free` con un destructor por estructura, sin advertencias con `-Wall -Wextra`.
  - **Excepción: estado privado `static`.** El `Motor` no tiene parámetro de contexto, así que cada archivo de versión (`c/src/versiones/*.c`) y `aplicacion/medicion.c` pueden tener **un único** `static` privado (un struct) con lo que llega en `iniciar` y sus buffers de trabajo. Es inaccesible desde fuera: no se declara en ningún `.h` ni se comparte entre archivos. Las funciones del `Motor` son `static` con el prefijo de la versión (`sec_kick`, `sec_drift`…) y el archivo exporta solo su constante (`const Motor motor_secuencial`, declarada en `versiones.h`).
- Python: sin clases ni punteros en el dominio, solo arreglos de NumPy (se traduce a C y CUDA).
- Ramas: `main` siempre funciona; una rama por tarea con el formato `<tipo>/<tarea-corta>`, con los mismos tipos que los prefijos de los commits (`feat/`, `fix/`, `docs/`, `test/`, `refactor/`): `feat/genera-distribuciones`, `feat/dominio-c`, `feat/v3-openmp`.
- Commits con prefijo y capa: `feat(dominio): ...`, `test(dominio): ...`, `feat(v4): ...`.

## Comandos

- `make test` — pruebas de C (`c/tests/*.c`) y de Python (`tests/python/`). Debe pasar antes de cada commit.
- `make bench EQUIPO=<etiqueta>` — escalado de la fase 6 con `tools/medir_escalado.py` (la etiqueta tiene que estar en `resultados/equipos.csv`; ver `docs/ALGORITMO.md`, «Escalado de la fase 6»).
- `make web` — copia `resultados/*.csv`, las medianas de `resultados/escalado/<equipo>/<version>/` y `assets/marca/` a `web/`.
- Compiladores: macOS `CC=clang`, `OMPCC=gcc-16`; Linux/WSL2 `gcc`.
- **No se mezclan `.o` de compiladores distintos.** Cuando existan OpenMP y pthreads, cada objetivo del Makefile compila el dominio con su propio compilador (`OMPCC` para OpenMP) en su propia carpeta de `build/`.
