/*
 * imprimir_claves.c: imprime la caja raíz y las primeras 10 claves Morton
 * del golden, ya ordenadas, para compararlas con el notebook de Python.
 *
 * No es una prueba: no compara nada, solo imprime, y por eso vive fuera de
 * c/tests (make test no la corre). Se corre desde la raíz del repositorio
 * con make claves.
 * Uso: imprimir_claves [--todas] [ruta]   (por defecto el golden)
 * Con --todas imprime las n filas, no solo 10: así la prueba de Python
 * (tests/python/test_morton.py) compara todas las claves y toda perm.
 *
 * Columnas: k (posición en orden Morton), perm[k] (fila del archivo,
 * contando desde 0 y sin comentarios), clave en decimal y en hexadecimal.
 */
#include "gravitree/dominio.h"

#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define RUTA_GOLDEN "tests/golden/ic_2000.txt"
#define N_MAX 2000
#define N_IMPRIMIR 10

/* Lee x, y, z del archivo (ignora velocidades y masa). Devuelve n o 0. */
static int leer_posiciones(const char *ruta, Particulas *ps) {
  FILE *f = fopen(ruta, "r");
  if (f == NULL) {
    return 0;
  }
  char linea[512];
  int n = 0;
  while (fgets(linea, sizeof linea, f) != NULL && n < N_MAX) {
    if (linea[0] == '#') {
      continue;
    }
    if (sscanf(linea, "%lf %lf %lf", &ps->x[n], &ps->y[n], &ps->z[n]) == 3) {
      n++;
    }
  }
  fclose(f);
  ps->n = n;
  return n;
}

int main(int argc, char **argv) {
  const char *ruta = RUTA_GOLDEN;
  int todas = 0;
  for (int a = 1; a < argc; a++) {
    if (strcmp(argv[a], "--todas") == 0) {
      todas = 1;
    } else {
      ruta = argv[a];
    }
  }

  Particulas ps = {0};
  ps.x = malloc(N_MAX * sizeof(double));
  ps.y = malloc(N_MAX * sizeof(double));
  ps.z = malloc(N_MAX * sizeof(double));
  uint64_t *claves = malloc(N_MAX * sizeof(uint64_t));
  int *perm = malloc(N_MAX * sizeof(int));
  if (ps.x == NULL || ps.y == NULL || ps.z == NULL || claves == NULL ||
      perm == NULL) {
    abort();
  }

  int n = leer_posiciones(ruta, &ps);
  if (n == 0) {
    printf("imprimir_claves: no se pudo leer %s\n", ruta);
  } else {
    Caja caja = caja_raiz(&ps);
    claves_morton(&ps, caja, 0, n, claves);
    ordenar_por_clave(claves, n, perm);

    printf("imprimir_claves: %s, n = %d\n", ruta, n);
    printf("caja: min = (%.17g, %.17g, %.17g), lado = %.17g\n", caja.min_x,
           caja.min_y, caja.min_z, caja.lado);
    printf("k,perm,clave,clave_hex\n");
    int limite = todas || n < N_IMPRIMIR ? n : N_IMPRIMIR;
    for (int k = 0; k < limite; k++) {
      uint64_t c = claves[perm[k]];
      printf("%d,%d,%" PRIu64 ",0x%016" PRIx64 "\n", k, perm[k], c, c);
    }
  }

  free(ps.x);
  free(ps.y);
  free(ps.z);
  free(claves);
  free(perm);
  return n == 0;
}
