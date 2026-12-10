# GraviTree · Makefile
# Objetivos: make test | make py | make test-web | make test-v4 | make tsan-v4 | make secuencial | make openmp | make pthreads | make claves | make contar | make bench | make web | make clean
SISTEMA := $(shell uname -s)

# make ya define CC=cc; solo se cambia si nadie lo pasó desde afuera.
ifeq ($(origin CC),default)
CC = $(if $(filter Darwin,$(SISTEMA)),clang,gcc)
endif

# OpenMP: Apple clang no lo trae, en macOS se usa gcc de Homebrew.
ifeq ($(SISTEMA),Darwin)
OMPCC ?= gcc-16
else
OMPCC ?= gcc
endif

PYTHON ?= python
# Opciones de mpirun para v2 (build/py/gravitree_mpi y las pruebas). Open MPI necesita
# --oversubscribe para lanzar más procesos que núcleos; con MPICH: make py MPIRUN_OPCIONES=
MPIRUN_OPCIONES ?= --oversubscribe
CFLAGS ?= -std=gnu11 -O2 -Wall -Wextra
# Lo que se mide va sin assert; las pruebas los conservan.
MEDIR := -DNDEBUG
CPPFLAGS += -Ic/include
LDLIBS += -lm

BUILD := build
# Las pruebas de v3 (test_v3_*.c) llevan OpenMP y las de v4 (test_v4_*.c),
# pthreads: las corren test-v3 y test-v4, no test-c.
PRUEBAS_C := $(filter-out c/tests/test_v3_%.c c/tests/test_v4_%.c,$(wildcard c/tests/*.c))
PRUEBAS_V3 := $(wildcard c/tests/test_v3_*.c)
PRUEBAS_V4 := $(wildcard c/tests/test_v4_*.c)
# Apoyo común de las pruebas (generadores): se enlaza con cada prueba.
APOYO_C := $(wildcard c/tests/apoyo/*.c)
FUENTES_C := $(wildcard c/src/dominio/*.c c/src/aplicacion/*.c c/src/adaptadores/*.c)
# Versiones que compilan con $(CC) sin banderas extra (OpenMP y pthreads llevan las suyas).
VERSIONES_C := $(wildcard c/src/versiones/secuencial.c)
ENCABEZADOS := $(wildcard c/include/gravitree/*.h)
# Ejecutables: cada versión tiene un main de una línea (main_<versión>.c) y
# no se enlaza con las pruebas, que tienen su propio main.
SECUENCIAL := $(BUILD)/cc/gravitree_secuencial
# v3 OpenMP: se compila con $(OMPCC) -fopenmp, con su propia copia del dominio.
FUENTES_V3 := c/src/versiones/v3_openmp.c
OMPFLAGS := -fopenmp
OPENMP := $(BUILD)/omp/gravitree_openmp
# v4 pthreads: se compila con $(CC) -pthread, con su propia copia del dominio.
FUENTES_V4 := c/src/versiones/v4_pthreads.c c/src/versiones/barrera.c c/src/versiones/cola.c
# barrera.h y cola.h son privados de v4: viven junto a sus .c, no en c/include.
ENCABEZADOS_V4 := $(wildcard c/src/versiones/*.h)
PTHFLAGS := -pthread
PTHREADS := $(BUILD)/pthreads/gravitree_pthreads
# tsan-v4: ThreadSanitizer, con -g para que los avisos digan la línea.
TSANFLAGS := -fsanitize=thread -g -O1
TSAN_V4 := $(BUILD)/pthreads-tsan/gravitree_pthreads

.PHONY: py test test-c compilar-c test-v3 test-v4 tsan-v4 test-python test-web secuencial openmp pthreads claves contar bench web clean
test: test-c test-v3 test-v4 test-python test-web

# Regla: no se mezclan .o de compiladores distintos. Cada compilador tiene
# su carpeta: $(BUILD)/cc para $(CC). Cuando existan OpenMP y pthreads, su
# objetivo compila el dominio otra vez con su propio compilador y banderas
# (OpenMP: $(OMPCC) -fopenmp en $(BUILD)/omp; pthreads: $(CC) -pthread en
# $(BUILD)/pthreads) y enlaza solo los .o de su carpeta. Todo lo medido
# (cc, omp, pthreads) lleva $(CFLAGS) $(MEDIR); las pruebas, solo $(CFLAGS),
# en $(BUILD)/test y sin compartir objetos con lo medido.

# Compila cada fuente de C por separado (solo .o): detecta errores en los
# encabezados y en archivos que todavía no tienen pruebas.
compilar-c:
	@mkdir -p $(BUILD)/cc
	@set -e; for f in $(FUENTES_C) $(VERSIONES_C); do \
		echo "CC $$f"; \
		$(CC) $(CPPFLAGS) $(CFLAGS) $(MEDIR) -c $$f -o $(BUILD)/cc/$$(basename $$f .c).o; \
	done

# test_cli corre el ejecutable de punta a punta (S7): se compila antes.
test-c: compilar-c $(SECUENCIAL)
ifeq ($(strip $(PRUEBAS_C)),)
	@echo "test-c: sin pruebas de C todavía"
else
	@mkdir -p $(BUILD)/test
	@set -e; for t in $(PRUEBAS_C); do \
		bin=$(BUILD)/test/$$(basename $$t .c); \
		echo "CC $$t"; \
		$(CC) $(CPPFLAGS) $(CFLAGS) $$t $(APOYO_C) $(FUENTES_C) $(VERSIONES_C) -o $$bin $(LDLIBS); \
		./$$bin; \
	done
endif

# Ejecutable secuencial, con las banderas de medición. Se recompila si cambia
# una fuente o un encabezado; con otras CFLAGS, hacer make clean antes.
secuencial: $(SECUENCIAL)

$(SECUENCIAL): $(FUENTES_C) $(VERSIONES_C) c/src/versiones/main_secuencial.c $(ENCABEZADOS)
	@mkdir -p $(BUILD)/cc
	$(CC) $(CPPFLAGS) $(CFLAGS) $(MEDIR) $(filter %.c,$^) -o $@ $(LDLIBS)

# Ejecutable de v3 OpenMP: como el secuencial, pero todo (dominio incluido)
# se compila con $(OMPCC) -fopenmp y queda en su propia carpeta, $(BUILD)/omp.
openmp: $(OPENMP)

$(OPENMP): $(FUENTES_C) $(FUENTES_V3) c/src/versiones/main_openmp.c $(ENCABEZADOS)
	@mkdir -p $(BUILD)/omp
	$(OMPCC) $(CPPFLAGS) $(CFLAGS) $(OMPFLAGS) $(MEDIR) $(filter %.c,$^) -o $@ $(LDLIBS)

# Pruebas de v3 contra el Motor secuencial (por eso enlazan $(VERSIONES_C)),
# en $(BUILD)/omp-test. Compilar antes el ejecutable revisa también lo medido.
test-v3: $(OPENMP)
	@mkdir -p $(BUILD)/omp-test
	@set -e; for t in $(PRUEBAS_V3); do \
		bin=$(BUILD)/omp-test/$$(basename $$t .c); \
		echo "OMPCC $$t"; \
		$(OMPCC) $(CPPFLAGS) $(CFLAGS) $(OMPFLAGS) $$t $(APOYO_C) $(FUENTES_C) $(VERSIONES_C) $(FUENTES_V3) -o $$bin $(LDLIBS); \
		./$$bin; \
	done

# Ejecutable de v4 pthreads: como el secuencial, pero todo (dominio incluido)
# se compila con $(CC) -pthread y queda en su propia carpeta, $(BUILD)/pthreads.
# Para comparar con v3 en macOS (v3 va con gcc-16), v4 se compila con el mismo
# compilador: make -B pthreads CC='$(OMPCC)'. Las comillas evitan que la shell
# tome $(OMPCC) como un comando; make lo expande. Luego, make -B pthreads
# vuelve al compilador por defecto.
pthreads: $(PTHREADS)

$(PTHREADS): $(FUENTES_C) $(FUENTES_V4) c/src/versiones/main_pthreads.c $(ENCABEZADOS) $(ENCABEZADOS_V4)
	@mkdir -p $(BUILD)/pthreads
	$(CC) $(CPPFLAGS) $(CFLAGS) $(PTHFLAGS) $(MEDIR) $(filter %.c,$^) -o $@ $(LDLIBS)

# Pruebas de v4 contra el Motor secuencial, con $(CC) -pthread y sin
# -DNDEBUG, en $(BUILD)/pthreads-test. P6 corre el ejecutable: va antes.
test-v4: $(PTHREADS)
	@mkdir -p $(BUILD)/pthreads-test
	@set -e; for t in $(PRUEBAS_V4); do \
		bin=$(BUILD)/pthreads-test/$$(basename $$t .c); \
		echo "CC $$t"; \
		$(CC) $(CPPFLAGS) $(CFLAGS) $(PTHFLAGS) $$t $(APOYO_C) $(FUENTES_C) $(VERSIONES_C) $(FUENTES_V4) -o $$bin $(LDLIBS); \
		./$$bin; \
	done

# Las pruebas de v4 y su ejecutable con ThreadSanitizer, en
# $(BUILD)/pthreads-tsan (no es parte de make test: tarda más). P6 corre el
# ejecutable con TSan (BINARIO_V4). Con el primer aviso el proceso termina
# con código 66 y la prueba falla.
tsan-v4:
	@mkdir -p $(BUILD)/pthreads-tsan
	$(CC) $(CPPFLAGS) $(CFLAGS) $(TSANFLAGS) $(PTHFLAGS) $(FUENTES_C) $(FUENTES_V4) c/src/versiones/main_pthreads.c -o $(TSAN_V4) $(LDLIBS)
	@set -e; for t in $(PRUEBAS_V4); do \
		bin=$(BUILD)/pthreads-tsan/$$(basename $$t .c); \
		echo "CC (tsan) $$t"; \
		$(CC) $(CPPFLAGS) $(CFLAGS) $(TSANFLAGS) $(PTHFLAGS) -DBINARIO_V4='"$(TSAN_V4)"' $$t $(APOYO_C) $(FUENTES_C) $(VERSIONES_C) $(FUENTES_V4) -o $$bin $(LDLIBS); \
		TSAN_OPTIONS="halt_on_error=1 exitcode=66" ./$$bin; \
	done

test-python:
	@$(PYTHON) -m pytest -q tests/python; s=$$?; \
	if [ $$s -eq 5 ]; then echo "test-python: sin pruebas de Python todavía"; exit 0; fi; \
	exit $$s

# Pruebas de web/js: el modelo de la página de resultados (modelo.js) y las barras
# por fase de las láminas (graficas.js), con el corredor de pruebas que trae node.
# Sin node se avisa y no falla.
test-web:
	@if command -v node >/dev/null 2>&1; then node --test tests/web/test_modelo.js tests/web/test_graficas.js; \
	else echo "test-web: no hay node, se omiten las pruebas de web/js"; fi

# Herramienta (no es prueba): primeras 10 claves Morton ordenadas del golden,
# para compararlas con el notebook de Python.
# El binario es su propio objetivo: tests/python/test_morton.py lo compila
# con make build/imprimir_claves si no existe y lo corre con --todas.
claves: $(BUILD)/imprimir_claves
	./$(BUILD)/imprimir_claves tests/golden/ic_2000.txt

$(BUILD)/imprimir_claves: c/herramientas/imprimir_claves.c $(wildcard c/src/dominio/*.c) $(ENCABEZADOS)
	@mkdir -p $(BUILD)
	$(CC) $(CPPFLAGS) $(CFLAGS) $(filter %.c,$^) -o $@ $(LDLIBS)

# Herramienta (no es prueba): nodos del árbol, suma de interacciones y
# tiempos de arbol_construir y acc_rango. La usa tests/python/test_fuerzas.py
# (C2, la compila con make si no existe). Lleva las banderas de medición.
contar: $(BUILD)/cc/contar_arbol
	./$(BUILD)/cc/contar_arbol tests/golden/ic_2000.txt

$(BUILD)/cc/contar_arbol: c/herramientas/contar_arbol.c $(FUENTES_C) $(ENCABEZADOS)
	@mkdir -p $(BUILD)/cc
	$(CC) $(CPPFLAGS) $(CFLAGS) $(MEDIR) $(filter %.c,$^) -o $@ $(LDLIBS)

# Envoltorios de una línea para las versiones de Python, para las herramientas que
# piden un ejecutable (tools/matriz_verificacion.sh): build/py/gravitree_secuencial y
# build/py/gravitree_multiprocessing (y gravitree_mpi, abajo). Corren python -m con
# python/ en PYTHONPATH, desde cualquier carpeta, con el python del entorno activo.
PY_VERSIONES := secuencial:secuencial multiprocessing:v1_multiprocessing
py: $(BUILD)/py/gravitree_mpi
	@mkdir -p $(BUILD)/py
	@for par in $(PY_VERSIONES); do \
		bin=$(BUILD)/py/gravitree_$${par%%:*}; \
		printf '#!/bin/sh\nraiz=$$(cd "$$(dirname "$$0")/../.." && pwd)\nPYTHONPATH="$$raiz/python" exec $(PYTHON) -m gravitree.versiones.%s "$$@"\n' $${par#*:} > $$bin; \
		chmod +x $$bin; echo "py: $$bin"; \
	done

# v2 MPI: build/py/gravitree_mpi lee -p o -p= (1 por defecto; si no es un entero positivo,
# lanza 1 proceso y cli_leer da el error), calienta la caché de Numba con un solo proceso
# y lanza mpirun con el runner de mpi4py. MPIRUN_OPCIONES del entorno, si está definida
# (aunque sea vacía), gana sobre la del Makefile.
$(BUILD)/py/gravitree_mpi: Makefile
	@mkdir -p $(BUILD)/py
	@printf '%s\n' '#!/bin/sh' \
		'raiz=$$(cd "$$(dirname "$$0")/../.." && pwd)' \
		'p=1' 'previo=' \
		'for a in "$$@"; do' \
		'  if [ "$$previo" = "-p" ]; then p=$$a; fi' \
		'  case $$a in -p=*) p=$${a#-p=} ;; esac' \
		'  previo=$$a' \
		'done' \
		'case $$p in ""|*[!0-9]*|0*) p=1 ;; esac' \
		'export PYTHONPATH="$$raiz/python"' \
		'$(PYTHON) -m gravitree.versiones.v2_mpi.calentar || exit 1' \
		'exec mpirun $${MPIRUN_OPCIONES-$(MPIRUN_OPCIONES)} -n "$$p" $(PYTHON) -m mpi4py -m gravitree.versiones.v2_mpi "$$@"' \
		> $@
	@chmod +x $@; echo "py: $@"

# make bench EQUIPO=<etiqueta de resultados/equipos.csv>: escalado de la fase 6 con
# tools/medir_escalado.py (docs/ALGORITMO.md, «Escalado de la fase 6»). Se pueden cambiar
# BENCH_VERSIONES, BENCH_P (las dos bases corren solo con p = 1), BENCH_N y BENCH_REPS;
# por ejemplo, sin MPI: make bench EQUIPO=pc-camila BENCH_VERSIONES="base_c openmp pthreads".
BENCH_VERSIONES ?= base_c openmp pthreads base_python multiprocessing mpi
BENCH_P ?= 1 2 4 6 8 12 16
BENCH_N ?= 200000
BENCH_REPS ?= 3
BIN_base_c := $(SECUENCIAL)
BIN_openmp := $(OPENMP)
BIN_pthreads := $(PTHREADS)
BIN_base_python := $(BUILD)/py/gravitree_secuencial
BIN_multiprocessing := $(BUILD)/py/gravitree_multiprocessing
BIN_mpi := $(BUILD)/py/gravitree_mpi
bench: secuencial openmp pthreads py
	@test -n "$(EQUIPO)" || { echo "bench: falta EQUIPO=<etiqueta de resultados/equipos.csv>"; exit 2; }
	@set -e; $(foreach v,$(BENCH_VERSIONES),$(PYTHON) tools/medir_escalado.py $(v) $(BIN_$(v)) \
		--equipo "$(EQUIPO)" -n $(BENCH_N) --reps $(BENCH_REPS) $(if $(filter base_%,$(v)),,-p "$(BENCH_P)");)

# web/resultados.html no puede leer archivos con file://: los CSV de resultados/
# van empaquetados en web/resultados/datos.js. Sin CSV, la página usa datos de ejemplo.
web:
	@mkdir -p web/resultados web/marca
	@cp assets/marca/* web/marca/
	@csv="$(wildcard resultados/*.csv resultados/escalado/*/*/*.csv)"; \
	if [ -n "$$csv" ]; then cp $$csv web/resultados/; \
	else echo "web: no hay CSV en resultados/ todavía"; fi
	@$(PYTHON) tools/web_datos.py resultados web/resultados/datos.js

clean:
	rm -rf $(BUILD)
