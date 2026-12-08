/*
 * particulas.c: reserva y liberación de los arreglos de Particulas.
 *
 * Capa 1 (dominio): solo memoria, sin E/S. Particulas es un struct
 * transparente, como Prefijas: quien llama lo tiene (en la pila o adentro de
 * otro struct) y estas funciones solo manejan sus arreglos.
 */
#include "gravitree/dominio.h"

#include <assert.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* calloc de n elementos de tam bytes; sin memoria no hay cómo seguir. */
static void *reservar(int n, size_t tam) {
  void *p = calloc((size_t)n, tam);
  if (p == NULL) {
    abort();
  }
  return p;
}

void particulas_reservar(Particulas *ps, int n) {
  assert(n >= 1);
  memset(ps, 0, sizeof *ps); /* caja en cero */
  ps->n = n;
  ps->x = reservar(n, sizeof(double));
  ps->y = reservar(n, sizeof(double));
  ps->z = reservar(n, sizeof(double));
  ps->vx = reservar(n, sizeof(double));
  ps->vy = reservar(n, sizeof(double));
  ps->vz = reservar(n, sizeof(double));
  ps->ax = reservar(n, sizeof(double));
  ps->ay = reservar(n, sizeof(double));
  ps->az = reservar(n, sizeof(double));
  ps->m = reservar(n, sizeof(double));
  ps->claves = reservar(n, sizeof(uint64_t));
  ps->perm = reservar(n, sizeof(int));
}

void particulas_destruir(Particulas *ps) {
  free(ps->x);
  free(ps->y);
  free(ps->z);
  free(ps->vx);
  free(ps->vy);
  free(ps->vz);
  free(ps->ax);
  free(ps->ay);
  free(ps->az);
  free(ps->m);
  free(ps->claves);
  free(ps->perm);
  /* En cero: una segunda llamada libera NULL, que no hace nada. */
  memset(ps, 0, sizeof *ps);
}
