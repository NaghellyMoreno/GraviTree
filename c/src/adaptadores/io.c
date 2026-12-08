/*
 * io.c: lectura de partículas y volcado de aceleraciones.
 *
 * Capa 3 (adaptadores): abre archivos e imprime los errores en stderr. Usa
 * el dominio solo para reservar y liberar Particulas.
 */
#include "gravitree/io.h"

#include "gravitree/dominio.h"

#include <ctype.h>
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define COLUMNAS 7 /* x y z vx vy vz m */

/*
 * Lee los números de una línea en v[0..6]. Devuelve cuántos hay: 0 si la
 * línea está vacía, solo tiene espacios o es un comentario (su primer
 * carácter no blanco es '#'); COLUMNAS + 1 si hay más de 7; −1 si un campo
 * no es un número finito. Un campo es lo que hay entre espacios: "7x" no se
 * acepta como 7, para no leer en silencio un archivo mal escrito.
 */
static int numeros_de_linea(const char *linea, double v[COLUMNAS]) {
  const char *p = linea;
  int cuenta = 0;
  for (;;) {
    while (isspace((unsigned char)*p)) {
      p++;
    }
    if (*p == '\0') {
      return cuenta;
    }
    if (cuenta == 0 && *p == '#') {
      return 0;
    }
    if (cuenta == COLUMNAS) {
      return COLUMNAS + 1;
    }
    char *fin;
    double valor = strtod(p, &fin);
    /* nan o inf romperían el árbol sin avisar: se rechazan aquí. */
    if (fin == p || !(isspace((unsigned char)*fin) || *fin == '\0') ||
        !isfinite(valor)) {
      return -1;
    }
    v[cuenta++] = valor;
    p = fin;
  }
}

/*
 * Recorre el archivo desde donde esté. Cuenta las filas válidas en *filas y,
 * si ps no es NULL, guarda cada una en la posición siguiente (a lo sumo
 * ps->n) con perm[k] = k. Devuelve IO_OK, IO_ERR_FORMATO o IO_ERR_ABRIR si
 * falla la lectura. El número de línea cuenta todas las líneas físicas,
 * desde 1, para que coincida con lo que muestra un editor.
 */
static int recorrer(FILE *f, const char *ruta, Particulas *ps, int *filas) {
  char *linea = NULL;
  size_t cap = 0;
  long num_linea = 0;
  int n = 0;
  int r = IO_OK;
  while (getline(&linea, &cap, f) != -1) {
    num_linea++;
    double v[COLUMNAS];
    int c = numeros_de_linea(linea, v);
    if (c == 0) {
      continue;
    }
    if (c < 0) {
      fprintf(stderr, "%s:%ld: hay un campo que no es un número finito\n", ruta,
              num_linea);
      r = IO_ERR_FORMATO;
      break;
    }
    if (c != COLUMNAS) {
      fprintf(stderr,
              "%s:%ld: %s%d números; se esperaban 7 (x y z vx vy vz m)\n", ruta,
              num_linea, c > COLUMNAS ? "más de " : "",
              c > COLUMNAS ? COLUMNAS : c);
      r = IO_ERR_FORMATO;
      break;
    }
    if (n == INT_MAX || (ps != NULL && n >= ps->n)) {
      /* Más filas que en la primera pasada: el archivo cambió. */
      fprintf(stderr, "%s:%ld: demasiadas filas\n", ruta, num_linea);
      r = IO_ERR_FORMATO;
      break;
    }
    if (ps != NULL) {
      ps->x[n] = v[0];
      ps->y[n] = v[1];
      ps->z[n] = v[2];
      ps->vx[n] = v[3];
      ps->vy[n] = v[4];
      ps->vz[n] = v[5];
      ps->m[n] = v[6];
      ps->perm[n] = n; /* ordenar compone sobre esta permutación */
    }
    n++;
  }
  if (r == IO_OK && ferror(f)) {
    fprintf(stderr, "%s: error de lectura: %s\n", ruta, strerror(errno));
    r = IO_ERR_ABRIR;
  }
  free(linea);
  *filas = n;
  return r;
}

int leer_particulas(const char *ruta, Particulas *ps) {
  memset(ps, 0, sizeof *ps);
  FILE *f = fopen(ruta, "r");
  if (f == NULL) {
    fprintf(stderr, "%s: no se pudo abrir: %s\n", ruta, strerror(errno));
    return IO_ERR_ABRIR;
  }

  /* Primera pasada: valida y cuenta, sin reservar. Así no hace falta
   * realloc, y un error de formato no deja memoria a medias. */
  int n = 0;
  int r = recorrer(f, ruta, NULL, &n);
  if (r == IO_OK && n == 0) {
    fprintf(stderr, "%s: no tiene ninguna partícula\n", ruta);
    r = IO_ERR_VACIO;
  }

  /* Segunda pasada: guarda. Solo falla si el archivo cambió entre las dos. */
  if (r == IO_OK) {
    rewind(f);
    particulas_reservar(ps, n);
    int n2 = 0;
    r = recorrer(f, ruta, ps, &n2);
    if (r == IO_OK && n2 != n) {
      fprintf(stderr, "%s: cambió durante la lectura\n", ruta);
      r = IO_ERR_FORMATO;
    }
    if (r != IO_OK) {
      particulas_destruir(ps);
    }
  }
  fclose(f);
  return r;
}

int guardar_acc(const char *ruta, const Particulas *ps) {
  int n = ps->n;
  if (n < 0) {
    fprintf(stderr, "%s: n = %d negativo\n", ruta, n);
    return IO_ERR_ARGUMENTO;
  }
  /* Se revisa antes de escribir: un perm malo escribiría fuera del búfer. */
  for (int k = 0; k < n; k++) {
    if (ps->perm[k] < 0 || ps->perm[k] >= n) {
      fprintf(stderr, "%s: perm[%d] = %d fuera de [0, %d)\n", ruta, k,
              ps->perm[k], n);
      return IO_ERR_ARGUMENTO;
    }
  }

  /* Se arma el archivo entero en memoria y se escribe con un solo fwrite. */
  size_t total = (size_t)n * 3;
  double *filas = calloc(total > 0 ? total : 1, sizeof(double));
  if (filas == NULL) {
    abort();
  }
  for (int k = 0; k < n; k++) {
    size_t fila = (size_t)ps->perm[k];
    filas[3 * fila + 0] = ps->ax[k];
    filas[3 * fila + 1] = ps->ay[k];
    filas[3 * fila + 2] = ps->az[k];
  }

  FILE *f = fopen(ruta, "wb");
  if (f == NULL) {
    fprintf(stderr, "%s: no se pudo abrir: %s\n", ruta, strerror(errno));
    free(filas);
    return IO_ERR_ABRIR;
  }
  int r = IO_OK;
  if (fwrite(filas, sizeof(double), total, f) != total) {
    fprintf(stderr, "%s: no se pudo escribir: %s\n", ruta, strerror(errno));
    r = IO_ERR_ESCRIBIR;
  }
  /* fclose vacía el búfer: un disco lleno puede aparecer recién aquí. */
  if (fclose(f) != 0 && r == IO_OK) {
    fprintf(stderr, "%s: no se pudo cerrar: %s\n", ruta, strerror(errno));
    r = IO_ERR_ESCRIBIR;
  }
  free(filas);
  return r;
}
