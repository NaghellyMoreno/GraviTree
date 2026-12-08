/*
 * barrera.h: barrera de hilos con mutex y variable de condición.
 *
 * Capa 4 (versiones), solo para v4 pthreads. macOS no ofrece
 * pthread_barrier_t, así que se arma a mano con lo que sí es POSIX en todas
 * las plataformas del proyecto. Se reutiliza: los mismos `total` hilos la
 * cruzan una y otra vez.
 */
#ifndef GRAVITREE_BARRERA_H
#define GRAVITREE_BARRERA_H

#include <pthread.h>

typedef struct {
  pthread_mutex_t mutex;
  pthread_cond_t cond;
  int total;      /* hilos que tienen que llegar para que se abra */
  int llegados;   /* los que ya llegaron en la generación actual */
  int generacion; /* cuántas veces se abrió: la cambia el último en llegar */
} Barrera;

/* Prepara una barrera para `total` hilos (total >= 1). */
void barrera_iniciar(Barrera *b, int total);

/* Espera a que los `total` hilos lleguen; el último despierta a todos. */
void barrera_esperar(Barrera *b);

/* Libera el mutex y la variable de condición; nadie puede estar esperando. */
void barrera_destruir(Barrera *b);

#endif /* GRAVITREE_BARRERA_H */
