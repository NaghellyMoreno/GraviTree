# GraviTree · Arquitectura

## Regla de dependencias

El código de adentro no conoce al de afuera. Lo de adentro es el algoritmo (física, Morton, árbol, recorrido), que no sabe si corre con hilos, procesos, MPI o una GPU, ni de dónde salen los datos. Cada versión paralela es un **adaptador** que implementa el mismo **puerto**, el `Motor`, que construye el árbol, calcula fuerzas e integra. Agregar una sexta versión no toca el algoritmo.

| Capa | Qué contiene | Depende de | En GraviTree |
| --- | --- | --- | --- |
| 1. Dominio | Reglas puras, sin E/S ni paralelismo | Nada | Partículas, física, Morton, árbol, recorrido |
| 2. Aplicación | Casos de uso y puertos | Dominio | Simular N pasos, verificar, medir; interfaz `Motor` |
| 3. Adaptadores | Lo que habla con el mundo | Aplicación y dominio | Lectura de archivos, CSV de tiempos, línea de comandos |
| 4. Versiones | Implementaciones del puerto `Motor` | Aplicación y dominio | Secuencial, multiprocessing, MPI, OpenMP, pthreads, CUDA |
| 5. Presentación | Lo que ve una persona | Solo los CSV de `resultados/` | HTML de resultados, HTML de presentación, informe |

Qué significa en la práctica:

- `dominio/` no importa nada de `aplicacion/`, `adaptadores/` ni `versiones/`, no abre archivos, no imprime y no crea hilos ni procesos. En C, `c/src/dominio/*.c` solo incluye la biblioteca estándar y `c/include/gravitree/{dominio,arbol}.h`. `prefijas`, `scan`, `esencial`, `energia` e `integrador` se declaran en `dominio.h`.
- `aplicacion/` solo conoce el dominio y el puerto `Motor`; nunca nombra una versión concreta.
- Toda función de trabajo pesado del dominio recibe un rango `[desde, hasta)`. Las versiones paralelas solo reparten rangos.
- Un pull request que mete E/S o paralelismo en `dominio/` se rechaza.

## Estructura

```
gravitree/
├── README.md  LICENSE  Makefile  environment.yml  pyproject.toml
├── .gitignore  .gitattributes  .clang-format
├── .github/workflows/               ci.yml (opcional): make test en cada pull request
├── assets/marca/                    logo y paleta (única fuente)
├── docs/                            ALGORITMO.md  ARQUITECTURA.md  PROMPTS.md  informe/
├── python/gravitree/
│   ├── dominio/                     caja.py  morton.py  orden.py  scan.py  prefijas.py  arbol.py  fuerzas.py  esencial.py  energia.py  integrador.py
│   ├── aplicacion/                  particulas.py  parametros.py (Parametros, param_extra)  motor.py (puerto)  medicion.py  simulacion.py (puerto Salidas y simulacion_ejecutar)
│   ├── adaptadores/                 io_texto.py  tiempos_csv.py  cli.py (cli_leer, SalidasArchivo y main_gravitree)
│   └── versiones/                   secuencial.py (MotorSecuencial y punto de entrada)  v1_multiprocessing/ (motor.py, trabajador.py, bloques.py y __main__.py)  v2_mpi/
├── c/
│   ├── include/gravitree/           dominio.h (también prefijas, scan, esencial, energia e integrador)  arbol.h  motor.h (puerto)  simulacion.h (puerto Salidas y simulacion_ejecutar)  medicion.h  versiones.h (los Motor de cada versión)  io.h  cli.h (cli_leer y main_gravitree)
│   ├── src/dominio/                 caja.c  morton.c  orden.c  scan.c  prefijas.c  arbol.c  fuerzas.c  esencial.c  energia.c  integrador.c
│   ├── src/aplicacion/              parametros.c  simulacion.c  medicion.c
│   ├── src/adaptadores/             io.c  tiempos_csv.c  cli.c
│   ├── src/versiones/               secuencial.c  main_secuencial.c  v3_openmp.c  main_openmp.c  v4_pthreads.c  main_pthreads.c  barrera.c  barrera.h  cola.c  cola.h (barrera.h y cola.h son privados de v4)
│   ├── herramientas/                imprimir_claves.c (make claves)  contar_arbol.c (make contar): imprimen datos de C para las pruebas de Python; no son pruebas
│   └── tests/                       test_dominio.c  test_parametros.c  test_prefijas.c  test_arbol.c  test_fuerzas.c  test_esencial.c  test_integrador.c  test_energia.c  test_io.c  test_medicion.c  test_versiones.c  test_simulacion.c  test_cli.c  test_v3_openmp.c (make test-v3)  test_v4_pthreads.c (make test-v4 y make tsan-v4)  apoyo/ (generadores y estadística, comunes a las pruebas)
├── cuda/                            v5: gravitree.cu + GraviTree_CUDA.ipynb (Colab)
├── tools/                           genera.py  verifica.py  graficas.py  matriz_verificacion.sh  medir_v1.py (mediciones de v1 por estrategia)  medir_escalado.py (escalado de la fase 6, `make bench`)
├── tests/                           golden/  python/ (pytest por capa; apoyo.py: generadores y estadística, como c/tests/apoyo/; test_contra_c.py: los dos ejecutables secuenciales frente a frente; test_contra_versiones.py: secuencial, v3 y v4 de C pasan verifica.py sobre el golden; test_v1_multiprocessing.py: v1 contra la secuencial de Python)
├── web/                             index.html  resultados.html
├── resultados/                      un CSV por versión y equipo
└── data/                            condiciones iniciales grandes (fuera de git)
```

## El puerto `Motor`

Es el centro del diseño. `simulacion` solo llama a estas funciones; cada versión entrega su motor.

**En C** (`c/include/gravitree/motor.h`):

```c
typedef struct {
    const char *nombre;                                       /* "openmp", "pthreads"... */
    void (*iniciar)(const Parametros *par);                   /* crea hilos, pools, etc.; p sale de par->p */
    void (*ordenar)(Particulas *ps);                          /* claves Morton + orden; en MPI, además redistribuye */
    void (*construir_arbol)(const Particulas *ps, Arbol *a);  /* prefijas y niveles, sobre partículas ya ordenadas */
    void (*aceleraciones)(const Arbol *a, Particulas *ps);
    void (*kick)(Particulas *ps, double dt_medio);            /* v += a · dt_medio */
    void (*drift)(Particulas *ps, double dt);                 /* x += v · dt */
    void (*reunir)(Particulas *ps);                           /* MPI: junta en el proceso 0; CUDA: baja de la GPU; NULL en las demás */
    void (*cerrar)(void);
} Motor;
```

**En Python** (`python/gravitree/aplicacion/motor.py`), el mismo contrato con un `Protocol`:

```python
class Motor(Protocol):
    nombre: str
    reunir: Callable[[Particulas], None] | None   # solo MPI; None en las demás

    def iniciar(self, par: Parametros) -> None: ...
    def ordenar(self, ps: Particulas) -> None: ...
    def construir_arbol(self, ps: Particulas, arbol: Arbol) -> Arbol: ...
    def aceleraciones(self, arbol: Arbol, ps: Particulas) -> None: ...
    def kick(self, ps: Particulas, dt_medio: float) -> None: ...
    def drift(self, ps: Particulas, dt: float) -> None: ...
    def cerrar(self) -> None: ...
```

`construir_arbol` recibe el árbol y lo **devuelve**: en Python el árbol es una tupla que puede ser otra si la memoria creció (`dominio/arbol.py`). `simulacion` lo crea con `arbol_crear(n)` y se queda siempre con el que le devuelven: es su dueña, como en C. Cada versión de Python es una clase (las clases solo están fuera del dominio) y guarda en el objeto lo que en C va en el `static` privado: θ, ε y sus buffers.

**Qué guarda `Particulas` (`c/include/gravitree/dominio.h`).** Además de posiciones, velocidades, masas y aceleraciones, guarda el estado del orden, para que `ordenar` y `construir_arbol` se comuniquen sin argumentos extra:

| Campo | Lo escribe | Lo lee | Qué es |
| --- | --- | --- | --- |
| `claves` | `ordenar` | `construir_arbol` | Clave Morton de 63 bits de cada partícula, ya ordenadas de menor a mayor |
| `perm` | `ordenar` | `construir_arbol`, salidas | `perm[k]` = índice en el archivo original de la partícula que está en la posición `k`. `ordenar` la compone con la del paso anterior, así que siempre apunta al orden del archivo; `--dump-acc` la usa para deshacer el orden |
| `caja` | `ordenar` | `construir_arbol` | Cubo raíz de este paso (`caja_raiz`), con el que se calcularon las claves |

En Python, `Particulas` es un `@dataclass` de la capa de aplicación (`aplicacion/particulas.py`), no del dominio, que no tiene clases y recibe los arreglos sueltos: `pos`, `v` y `acc` (N×3), `m`, `claves` (uint64), `perm` (int64) y la `caja`, que es la tupla `(min_x, min_y, min_z, lado)`. `ordenar` reescribe los arreglos en su lugar y nunca los reemplaza, para que en v1 puedan ser vistas de `SharedMemory` (detalle en `docs/ALGORITMO.md`, módulo 1). En v2, donde n cambia de un paso a otro, los campos son vistas `[:n]` de buffers del motor, que el motor reasigna cuando n cambia; la memoria no se reemplaza (regla para v2, en el mismo módulo).

**Índices y punteros.** Las funciones del dominio reciben las partículas como parámetro (`const Particulas *ps`); `Arbol` **no guarda punteros** a ellas. Por eso `celda_aceptable(a, ps, nodo, i, theta)` y `acc_particula(a, ps, i, theta, eps, acc, &interacciones)` reciben `ps`. `i`, `inicio` y `cuenta` son índices del arreglo **ordenado por Morton**, y `perm` los traduce al orden original del archivo.

Las partículas se guardan como estructura de arreglos (un arreglo por componente), igual que las columnas de NumPy en Python y como las lee CUDA:

```c
#include <stdint.h>

/* Cubo raíz del octree: esquina mínima y lado. */
typedef struct {
    double min_x, min_y, min_z;
    double lado;
} Caja;

typedef struct {
    int n;                     /* número de partículas (en MPI, las locales) */
    double *x, *y, *z;         /* posición */
    double *vx, *vy, *vz;      /* velocidad */
    double *ax, *ay, *az;      /* aceleración */
    double *m;                 /* masa */
    uint64_t *claves;          /* Morton de 63 bits, ordenadas; las escribe ordenar */
    int *perm;                 /* perm[k] = índice original de la posición k; la escribe ordenar */
    Caja caja;                 /* cubo raíz de este paso; lo escribe ordenar */
} Particulas;

/* Se define en arbol.h; aquí solo se declara para poder usar punteros. */
typedef struct Arbol Arbol;
```

`Parametros` (en `motor.h`) guarda los parámetros comunes del contrato, con los valores por defecto de `docs/ALGORITMO.md`, y las opciones propias de cada versión:

```c
#define PARAM_EXTRA_MAX 16

/* Una opción propia de una versión: --clave valor o --clave=valor. */
typedef struct {
    const char *clave;     /* sin los guiones: "schedule", "chunk", "no-ordenar" */
    const char *valor;     /* el texto tal cual; "1" si la opción no lleva valor */
} ParamExtra;

typedef struct {
    const char *input;     /* --input, obligatorio */
    int steps;             /* --steps, 100 */
    double dt;             /* --dt, 0.001 */
    double eps;            /* --eps, 0.01 */
    double theta;          /* --theta, 0.5 */
    int p;                 /* -p, 1 */
    const char *dump_acc;  /* --dump-acc, NULL si no se pide */
    const char *energy;    /* --energy, NULL si no se pide */
    const char *timing;    /* --timing, NULL si no se pide */
    const char *equipo;    /* --equipo, NULL si no se pide */
    int n_extra;                        /* cuántas opciones extra hay */
    ParamExtra extra[PARAM_EXTRA_MAX];  /* opciones propias de la versión */
} Parametros;

/* Valor de la opción extra `clave`, o `por_defecto` si no se pasó. */
const char *param_extra(const Parametros *par, const char *clave, const char *por_defecto);
```

**`p` tiene una sola fuente.** `iniciar` recibe solo `par`, y el número de hilos o procesos es `par->p`. En MPI, el motor toma el tamaño del comunicador (lo que dio `mpirun -n`), y `par->p` tiene que coincidir con él: si no, `iniciar` termina con código 2, porque el CSV de tiempos escribe `par->p`.

**`theta` y `eps` llegan en `iniciar(par)`.** Como el `Motor` no tiene parámetro de contexto, cada versión los guarda, junto con sus buffers de trabajo, en un único `static` privado de su archivo (ver `CLAUDE.md`), y `aceleraciones` los lee de ahí.

**Opciones propias de cada versión** (`--estrategia`, `--particion`, `--schedule`, `--chunk`…):
- `cli.c` (adaptador) reconoce los parámetros comunes y guarda **toda otra opción** en `par->extra`, en el orden en que llegan. Con más de `PARAM_EXTRA_MAX` (16) opciones extra, termina con un error.
- Las versiones leen sus opciones **solo con `param_extra`**: no recorren `par->extra` ni miran `argv`. Ejemplo en OpenMP: `const char *sch = param_extra(par, "schedule", "dynamic");`, con el valor por defecto de la tabla de `docs/ALGORITMO.md`. Si una clave se repite, gana la última. Convertir a número (`strtol`, `strtod`) le toca a la versión.
- `clave` y `valor` apuntan a los textos de `argv`, que viven todo el programa; no se copian ni se liberan.
- En Python, `Parametros.extra` es un `dict[str, str]` y `param_extra(par, clave, por_defecto)` hace lo mismo.

**Por qué esta división.** `ordenar` va aparte de `construir_arbol` porque es la fase que más cambia entre versiones (`qsort` en la secuencial, radix por rangos en OpenMP y pthreads, `thrust::sort_by_key` en CUDA, redistribución entre procesos en MPI) y porque se mide por separado. `kick` y `drift` van aparte para que `simulacion`, y no cada versión, sea dueña del leapfrog.

## El puerto `Salidas` y el ejecutable

`simulacion` es capa de aplicación: no puede llamar a `io` ni a `tiempos_csv`, que son adaptadores. Entrega sus resultados por un segundo puerto, `Salidas` (`c/include/gravitree/simulacion.h`), un struct de punteros a función más un `void *ctx` que se pasa tal cual a cada llamada:

```c
typedef struct {
    void *ctx;
    int (*guardar_acc)(void *ctx, const Particulas *ps);                           /* --dump-acc, paso 0 */
    int (*escribir_energia)(void *ctx, int paso, double cinetica, double potencial); /* --energy */
    int (*escribir_tiempo)(void *ctx, int paso, const char *fase, double segundos);  /* --timing */
} Salidas;

int simulacion_ejecutar(const Motor *m, const Parametros *par, Particulas *ps, const Salidas *sal);
```

- Un puntero en `NULL` es una salida que no se pidió: `simulacion` no la llama, y tampoco hace el `reunir` ni el cálculo de energía que la acompañan. `sal` entero puede ser `NULL`.
- Cada función devuelve 0 o un código de error. Con el primer error, `simulacion` deja de simular, igual llama a `cerrar`, libera el árbol y devuelve ese código.
- `guardar_acc` recibe las partículas en orden Morton; `ps->perm` da la fila del archivo. `fase` es un nombre de `medicion_nombre`.
- `escribir_tiempo` lleva solo lo que cambia por fila. Las columnas fijas del CSV (`version`, `equipo`, `N`, `p`, `theta`) las pone quien implementa el puerto.

**Quién lo implementa.** `main_gravitree(const Motor *m, int argc, char **argv)` (`cli.c`, declarada en `cli.h`) es el programa común a todas las versiones: `cli_leer` → `leer_particulas` → abre los CSV pedidos → `simulacion_ejecutar` con un `Salidas` hecho con `guardar_acc`, `energia_escribir` y `tiempos_escribir` → cierra todo y libera. Devuelve 0, 1 si falla la lectura, una escritura o un cierre, y 2 si los parámetros no son válidos. `version` es `m->nombre`.

Cada versión tiene un `main` de una línea que solo elige su `Motor`; v3 y v4 agregan el suyo igual:

```c
/* c/src/versiones/main_secuencial.c */
int main(int argc, char **argv) { return main_gravitree(&motor_secuencial, argc, argv); }
```

`make secuencial` lo compila en `build/cc/gravitree_secuencial`, con `-DNDEBUG`. `make openmp` compila v3 en `build/omp/gravitree_openmp` (con `$(OMPCC) -fopenmp`) y `make pthreads` compila v4 en `build/pthreads/gravitree_pthreads` (con `$(CC) -pthread`); cada una con su propia copia del dominio. Las pruebas (`test_simulacion.c`) implementan un `Salidas` falso que guarda en memoria.

**En Python** (`aplicacion/simulacion.py`), `Salidas` es un `Protocol` con los mismos tres miembros, sin `ctx` (el contexto es el propio objeto), cada uno `None` si no se pidió:

```python
class Salidas(Protocol):
    guardar_acc: Callable[[Particulas], int] | None                  # --dump-acc, paso 0
    escribir_energia: Callable[[int, float, float], int] | None     # (paso, cinetica, potencial)
    escribir_tiempo: Callable[[int, str, float], int] | None        # (paso, fase, segundos)
```

Lo implementa `SalidasArchivo` (`adaptadores/cli.py`), y `main_gravitree(motor, argv, escribe=True)` es el mismo programa que en C, con los códigos 0/1/2. Con `escribe=False` no abre ni escribe nada, pero deja conectados los mismos miembros que pidió `par`, cada uno devolviendo 0: así los procesos de v2 distintos del 0 llaman a `reunir`, que es colectivo, en los mismos momentos que el 0, y solo el 0 escribe. En C no hay `escribe`, porque no hay versión MPI en C. El punto de entrada de una línea está en `versiones/secuencial.py`: `python -m gravitree.versiones.secuencial`; el de v1, en `versiones/v1_multiprocessing/__main__.py`: `python -m gravitree.versiones.v1_multiprocessing`. `make py` escribe en `build/py/` un envoltorio de una línea para cada una (`gravitree_secuencial` y `gravitree_multiprocessing`), para las herramientas que piden un ejecutable, como `tools/matriz_verificacion.sh`. El de v2, `gravitree_mpi`, lee `-p` (1 por defecto), calienta la caché de Numba con un solo proceso y hace `exec mpirun $MPIRUN_OPCIONES -n $p python -m mpi4py -m gravitree.versiones.v2_mpi`.

## El paso de tiempo: `simulacion` orquesta el leapfrog

`simulacion` es la única que conoce el orden *kick–drift–kick*. Cronometra cada llamada al `Motor` por separado y la anota en la fase del CSV de `--timing` (tabla en `docs/ALGORITMO.md`).

```
iniciar(par)
ordenar → construir_arbol → aceleraciones          # aceleraciones del paso 0, antes del primer kick
si --dump-acc: reunir (si existe) y guardar acc en el orden original   # sin cronometrar
repetir --steps veces:
    kick(dt/2)                                      # integracion
    drift(dt)                                       # integracion
    ordenar                                         # orden        (menos su comunicación interna)
    construir_arbol                                 # construccion (menos su comunicación interna)
    aceleraciones                                   # recorrido    (menos su comunicación interna)
    kick(dt/2)                                      # integracion
    si --energy: reunir (si existe) y escribir la energía del paso   # sin cronometrar
                 # con reunir y N > ENERGIA_N_DIRECTA: potencial_bh con un árbol nuevo de las reunidas
reunir (si existe)                                  # comunicacion
cerrar()
```

`simulacion` revisa `reunir != NULL` (o `is not None`) antes de llamarla; no pregunta qué versión es. Por la misma revisión, cuando `reunir` existe y la energía se calcula con árbol (N > `ENERGIA_N_DIRECTA`), el potencial usa un árbol nuevo de las partículas reunidas y no el árbol del paso, que en MPI es solo el local del proceso 0 (ver `docs/ALGORITMO.md`, módulo 12). Vale también en CUDA: `cuda_reunir` baja las claves, `perm` y la caja que necesita ese árbol, y no arma uno propio.

**Filas de `--timing`.** Cinco por paso, una por fase y en el orden de `medicion_nombre`, con `comunicacion` en 0 si no hubo. `paso = 0` es el cálculo inicial (sin *kick*, así que su `integracion` es 0) y `1..steps` son los demás. El `reunir` final se suma a la `comunicacion` del último paso, por eso las filas de un paso se escriben al empezar el siguiente.

**La energía no se cronometra.** Calcular la energía, y la llamada a `reunir` que necesita, no entra en ninguna fase. Igual con el `--dump-acc` del paso 0, que es solo para verificar. Las mediciones de escalado (`make bench`) se corren **sin `--energy`**.

**Comunicación interna: `medicion_sumar`.** `aplicacion/medicion` ofrece `medicion_sumar(fase, segundos)`. Una versión la llama cuando se comunica dentro de una llamada al `Motor`; en MPI, las llamadas MPI de `ordenar` y de `construir_arbol` (`Allreduce`, `Allgather`, `Alltoall` y `Alltoallv`), y en CUDA, la subida de las partículas a la GPU en el primer `ordenar`. Cada llamada se mide por separado, por ejemplo:

```
t0 = medicion_reloj(); Alltoallv(...); medicion_sumar(FASE_COMUNICACION, medicion_reloj() - t0)
```

`simulacion` lee cuánto se sumó a `comunicacion` durante cada llamada y **lo resta** del tiempo de la fase que la contiene. Ejemplo: si `construir_arbol` tardó 2,0 s y 0,3 s fueron `Alltoallv`, se anotan 1,7 s en `construccion` y 0,3 s en `comunicacion`. Así `comunicacion` refleja **toda** la comunicación de MPI (la interna y la de `reunir`), y en CUDA todo el PCIe (la subida y la bajada final de `reunir`), y ningún tiempo se cuenta dos veces. Las versiones sin comunicación nunca llaman a `medicion_sumar`, y su `comunicacion` queda en 0.

## Cómo encaja cada versión

| Versión | Dónde vive | Usa el dominio de |
| --- | --- | --- |
| Secuencial (Python) | `python/gravitree/versiones/secuencial.py` | `python/gravitree/dominio/` |
| v1 multiprocessing | `python/gravitree/versiones/v1_multiprocessing/`: `motor.py` (`MotorMultiprocessing`: `Pool` y estrategias), `trabajador.py` (tareas de los hijos), `bloques.py` (bloques de `SharedMemory`) y `__main__.py` | `python/gravitree/dominio/` (ordena y construye con un `MotorSecuencial` interno) |
| v2 MPI | `python/gravitree/versiones/v2_mpi/` | `python/gravitree/dominio/` (además reparte partículas entre procesos) |
| Secuencial (C) | `c/src/versiones/secuencial.c` | `c/src/dominio/` |
| v3 OpenMP | `c/src/versiones/v3_openmp.c` | `c/src/dominio/` |
| v4 pthreads | `c/src/versiones/v4_pthreads.c` | `c/src/dominio/` |
| v5 CUDA | `cuda/`: `motor_cuda.cuh` implementa el `Motor` y `gravitree.cu` llama a `main_gravitree` (`cli.c`), como las demás versiones en C | Traducción de `c/src/dominio/` a kernels, con la misma división en archivos y fases |

`v3_openmp.c` y `v4_pthreads.c` son adaptadores de 250 a 400 líneas de código, sin contar comentarios ni líneas en blanco (hoy 280 y 371), que reparten los rangos del dominio sin copiar el algoritmo. v4 es más largo porque hace a mano lo que en v3 hacen las directivas (crear y unir los hilos, publicar cada tarea), y la barrera y la cola van aparte, en `barrera.c` y `cola.c`.

**Funciones del dominio que existen para paralelizar.** Siguen siendo dominio puro (sin hilos ni mensajes); las versiones solo deciden quién llama a cada rango:

| Necesidad | Funciones del dominio | Quién las usa |
| --- | --- | --- |
| Ordenar por clave | `ordenar_por_clave` (`qsort`) | La secuencial, el proceso principal de v1 y cada proceso de v2 (sobre sus claves locales) |
| Ordenar por clave en paralelo | `radix_histograma`, `radix_dispersar` | OpenMP, pthreads |
| Sumas prefijas en paralelo | `scan_bloque`, `scan_desplazar` | `prefijas` y `arbol` en todas; en paralelo, OpenMP y pthreads |
| Árbol esencial de MPI | `distancia_a_caja`, `celdas_para_caja` | MPI |
| Fuerzas sobre una lista de índices | `acc_indices` | MPI (las locales en el árbol combinado no son contiguas) |

Las hojas de profundidad 21 pueden tener más de una partícula. Es la única excepción a «a lo sumo una partícula por hoja», y `acc_particula` hace suma directa dentro de ellas (ver `docs/ALGORITMO.md`, módulo `arbol`).

**Una celda que contiene a `i` nunca se acepta.** El criterio vive en una sola función del dominio, `celda_aceptable(a, ps, nodo, i, theta)`, que usa `acc_particula`. Devuelve falso si `inicio <= i < inicio + cuenta`, aunque `lado² < θ²·r²` se cumpla: con θ > 1/√3 ese criterio puede aceptar la celda propia y la partícula se atraería a sí misma. `celdas_para_caja` no usa esta regla, porque las partículas remotas nunca están en una celda local (ver `docs/ALGORITMO.md`, módulos `fuerzas` y `esencial`).
