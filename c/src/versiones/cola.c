/*
 * cola.c: cola de trozos con un contador atómico (v4 pthreads).
 *
 * Capa 4 (versiones). Ver cola.h.
 */
#include "cola.h"

void cola_reiniciar(ColaTrozos *c, int n, int chunk) {
  atomic_store(&c->siguiente, 0);
  c->n = n;
  c->chunk = chunk;
}

/*
 * atomic_fetch_add lee el contador y le suma chunk en un solo paso
 * indivisible: dos hilos nunca reciben el mismo `desde`, así que cada trozo
 * lo toma uno solo y ningún índice se calcula dos veces, sin mutex. Los
 * trozos salen en orden: [0, c), [c, 2c)... y el último se recorta a n.
 */
int cola_tomar(ColaTrozos *c, int *desde, int *hasta) {
  long long d = atomic_fetch_add(&c->siguiente, (long long)c->chunk);
  if (d >= c->n) {
    return 0; /* agotada: el contador ya pasó de n */
  }
  long long h = d + c->chunk;
  *desde = (int)d;
  *hasta = (int)(h < c->n ? h : c->n);
  return 1;
}
