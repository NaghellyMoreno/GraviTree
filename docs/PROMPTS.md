# Registro de prompts

Evidencia honesta del uso de IA y guion para estudiar. Una fila por prompt (ver regla 6 de `docs/PLAN_DESARROLLO.md`).

| Fecha | Autora | Prompt (resumen) | Correcciones a mano |
| --- | --- | --- | --- |
| 2026-12-07 | Karen | Esqueleto del repositorio: CLAUDE.md, docs, carpetas, Makefile, entorno conda, README y paleta | environment.yml sin MPI (MPI del sistema + mpi4py con pip); `CC` según `origin`; `-std=gnu11`; LICENSE MIT; solo `*.png` binario |
| 2026-12-07 | Karen | Motor: separar `ordenar`, `kick`/`drift` y `reunir`; radix y scan por rangos; `celdas_para_caja`; hojas de nivel 21 | Ninguna |
| 2026-12-07 | Karen | Ajustes: celda propia, estado del orden en `Particulas`, `medicion_sumar`, energía sin cronometrar | Motor sin `Caja` en las firmas (la caja va en `Particulas`); regla de la celda propia (`inicio <= i < inicio + cuenta`); comunicación interna restada de su fase |
| 2026-12-07 | Karen | Commits separados del esqueleto | `.vscode/` agregado a `.gitignore` |
| 2026-12-07 | Karen | Quitar la regla geométrica de `celdas_para_caja`; extraer `celda_aceptable` con su prueba | Regla de la celda propia solo en `acc_particula`; criterio en `celda_aceptable`; `--dump-acc` sin cronometrar |
| 2026-12-07 | Karen | Partículas como parámetro; `dominio.h`, `motor.h` y `secuencial.c` vacío | Partículas como parámetro (el árbol no guarda punteros); `i`, `inicio` y `cuenta` en orden Morton |
| 2026-12-07 | Karen | Opciones de versión en `par->extra`; quitar `p` de `iniciar`; un compilador por carpeta de `build/` | `param_extra` (máximo 16 pares); quitar `p` de `iniciar` (`par->p` o el comunicador en MPI) |
| 2026-12-07 | Karen | Valores por defecto de versión, plan sin firmas, prueba e implementación de `param_extra` | Valores por defecto de las opciones de versión |
| 2026-12-07 | Karen | Registrar los prompts de la sesión en este archivo | Ninguna |
| 2026-12-07 | Karen | `tools/genera.py` con su prueba primero (`tests/python/test_genera.py`) y golden `ic_2000.txt` | Ninguna |
| 2026-12-07 | Camila | v5 paso 1: notebook CUDA base (`cuda/GraviTree_CUDA.ipynb`): GPU, lectura del golden, suma directa O(N²), claves Morton y `cudaEvent` por fase; pruebas primero | Corrido en la T4: sin correcciones a mano en este paso (la única fue el `#undef` de la última fila) |
| 2026-12-07 | Camila | v5: alinear el notebook con `caja.c` y `morton.c` de Karen (orden de ejes x\|y<<1\|z<<2, margen de la caja); claves de la GPU comparadas contra `claves_morton` de C | Corrido en la T4: sin correcciones a mano en este paso (la única fue el `#undef` de la última fila) |
| 2026-12-07 | Camila | v5: notebook igual al dominio en C: caja de `caja.c`, Morton como `morton.c`, orden con `thrust::stable_sort_by_key` (empate: índice menor), `p = 1` y prueba contra la salida de `make claves` | `stable_sort_by_key` en vez de `sort_by_key`, porque solo la estable garantiza el desempate de `orden.c`. Confirmado en la T4 (resultados en la última fila) |
| 2026-12-07 | Camila | v5: en Colab (CUDA 13) `pruebas.cu` no compilaba: cientos de errores en `cub/agent/agent_radix_sort_*.cuh` | Causa: `dominio.h` define la macro `RADIX_BITS 8` y CUB tiene una constante con ese nombre. Arreglo: `#undef RADIX_BITS/RADIX_DIGITOS/RADIX_PASADAS` en `dominio_c.cuh` (v5 ordena con Thrust, no con el radix de C). Reproducido en el emulador con un identificador `RADIX_BITS` en el sustituto de Thrust. Confirmado en la T4 (Colab, CUDA 13.0): compila sin advertencias, 14 pruebas ok, `make claves` True/True, error vs NumPy 1,12e-15, compute-sanitizer 0 errores y 0 fugas. A mano: puse los `#undef` dentro del `extern "C"` con un comentario propio que explica el choque con CUB |
| 2026-12-07 | Karen | Fase 1, paso 2: `arbol.h`, `caja.c`, `morton.c`, `scan.c` y `orden.c` con pruebas primero en `c/tests/test_dominio.c` | Revisadas las 6 decisiones; aceptadas sin cambios |
| 2026-12-07 | Karen | Fase 1, paso 3: `prefijas.c` y `arbol.c` (construcción por niveles en fases por rango) con pruebas primero en `c/tests/test_prefijas.c` y `c/tests/test_arbol.c` | Justificación de θ = 0 corregida por Claude Code; capacidad, desplazamientos, duplicados y NDEBUG corregidos tras la revisión. |
| 2026-12-07 | Karen | Revisión de `feat/dominio-prefijas-arbol`: capacidad max(2·capacidad, necesarios), `desplazamiento` separado de `n_hijos`, pruebas con repetidas (R1 pares, R2 grupos) y mutación de capacidad, `-DNDEBUG` en lo medido, módulos 6 y 7 de ALGORITMO.md integrados | Pendiente de revisión |
