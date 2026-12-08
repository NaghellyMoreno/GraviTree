/*
 * contar_arbol.c: imprime el número de nodos del árbol y la suma de las
 * interacciones de acc_rango, y cuánto tardan, para compararlos con Python.
 *
 * No es una prueba: no compara nada, solo imprime, y por eso vive fuera de
 * c/tests (make test no la corre). La usa tests/python/test_fuerzas.py
 * (prueba C2) y sirve para medir C al lado de Python.
 * Uso: contar_arbol [--theta T] [--eps E] [ruta]
 *      (por defecto θ = 0,5, ε = 0,01 y el golden)
 *
 * Ordena como el motor secuencial: caja_raiz, claves_morton,
 * ordenar_por_clave y permutar. Construye el árbol y llama a acc_rango dos
 * veces cada uno: los tiempos que imprime son los de la segunda llamada,
 * como en la medición de Python, donde la primera compila con Numba.
 *
 * Salida (una línea de cabecera y una de datos, separadas por comas):
 *   n,theta,eps,n_nodos,interacciones,seg_construir,seg_acc_rango
 */
#include "gravitree/arbol.h"
#include "gravitree/dominio.h"
#include "gravitree/io.h"
#include "gravitree/medicion.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define RUTA_GOLDEN "tests/golden/ic_2000.txt"

/* Reemplaza *arreglo por su versión permutada. */
static void permutar_en(double **arreglo, const int *perm, int n) {
  double *nuevo = malloc((size_t)n * sizeof(double));
  if (nuevo == NULL)
    abort();
  permutar(*arreglo, perm, 0, n, nuevo);
  free(*arreglo);
  *arreglo = nuevo;
}

/* Caja, claves y orden Morton, como sec_ordenar en la primera llamada. */
static void ordenar(Particulas *ps) {
  int n = ps->n;
  ps->caja = caja_raiz(ps);
  uint64_t *claves = malloc((size_t)n * sizeof(uint64_t));
  if (claves == NULL)
    abort();
  claves_morton(ps, ps->caja, 0, n, claves);
  ordenar_por_clave(claves, n, ps->perm);
  for (int k = 0; k < n; k++)
    ps->claves[k] = claves[ps->perm[k]];
  free(claves);
  permutar_en(&ps->x, ps->perm, n);
  permutar_en(&ps->y, ps->perm, n);
  permutar_en(&ps->z, ps->perm, n);
  permutar_en(&ps->m, ps->perm, n);
}

int main(int argc, char **argv) {
  const char *ruta = RUTA_GOLDEN;
  double theta = 0.5, eps = 0.01;
  for (int k = 1; k < argc; k++) {
    if (strcmp(argv[k], "--theta") == 0 && k + 1 < argc) {
      theta = strtod(argv[++k], NULL);
    } else if (strcmp(argv[k], "--eps") == 0 && k + 1 < argc) {
      eps = strtod(argv[++k], NULL);
    } else {
      ruta = argv[k];
    }
  }

  Particulas ps;
  if (leer_particulas(ruta, &ps) != IO_OK)
    return 1; /* leer_particulas ya dijo por qué en stderr */
  ordenar(&ps);

  int n = ps.n;
  int *inter = malloc((size_t)n * sizeof(int));
  if (inter == NULL)
    abort();
  Arbol *a = arbol_crear(n);

  double t_construir = 0.0, t_acc = 0.0;
  for (int vez = 0; vez < 2; vez++) {
    double t0 = medicion_reloj();
    arbol_construir(a, &ps);
    double t1 = medicion_reloj();
    acc_rango(a, &ps, 0, n, theta, eps, inter);
    double t2 = medicion_reloj();
    t_construir = t1 - t0;
    t_acc = t2 - t1;
  }

  long long total = 0; /* la suma no cabe en int con N grande */
  for (int i = 0; i < n; i++)
    total += inter[i];

  printf("n,theta,eps,n_nodos,interacciones,seg_construir,seg_acc_rango\n");
  printf("%d,%.17g,%.17g,%d,%lld,%.6f,%.6f\n", n, theta, eps, a->n_nodos, total,
         t_construir, t_acc);

  arbol_destruir(a);
  free(inter);
  particulas_destruir(&ps);
  return 0;
}
