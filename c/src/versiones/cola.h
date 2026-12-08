/*
 * cola.h: cola de trozos con un contador atómico (v4 pthreads).
 *
 * Capa 4 (versiones), solo para v4. Reparte [0, n) en trozos de `chunk`
 * índices: cada hilo pide el siguiente trozo libre hasta que se agotan. Es el
 * equivalente a mano de schedule(dynamic, chunk) de v3: un hilo que cae en
 * una zona barata termina antes y pide más, así se reparte el desbalance.
 */
#ifndef GRAVITREE_COLA_H
#define GRAVITREE_COLA_H

#include <stdatomic.h>

typedef struct {
  /* Primer índice del próximo trozo. long long: con n cerca de INT_MAX, cada
   * hilo todavía suma un chunk de más al ver la cola vacía y un int podría
   * desbordarse. */
  atomic_llong siguiente;
  int n;
  int chunk;
} ColaTrozos;

/*
 * Deja la cola en [0, n) con trozos de chunk (> 0). La llama un solo hilo
 * antes de repartir; los demás ven los valores nuevos después de cruzar una
 * barrera (o de ser creados).
 */
void cola_reiniciar(ColaTrozos *c, int n, int chunk);

/* Toma el siguiente trozo [*desde, *hasta). Devuelve 0 si ya no quedan. */
int cola_tomar(ColaTrozos *c, int *desde, int *hasta);

#endif /* GRAVITREE_COLA_H */
