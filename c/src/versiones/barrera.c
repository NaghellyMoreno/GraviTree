/*
 * barrera.c: barrera de hilos con mutex y variable de condición (v4).
 *
 * Capa 4 (versiones). Ver barrera.h: macOS no tiene pthread_barrier_t.
 */
#include "barrera.h"

#include <stdlib.h>

void barrera_iniciar(Barrera *b, int total) {
  if (pthread_mutex_init(&b->mutex, NULL) != 0 ||
      pthread_cond_init(&b->cond, NULL) != 0) {
    abort(); /* sin recursos del sistema: no hay cómo seguir */
  }
  b->total = total;
  b->llegados = 0;
  b->generacion = 0;
}

/*
 * Por qué la generación: cuando el último llega, pone `llegados` en 0 para
 * que la barrera sirva otra vez. Si los que esperan miraran `llegados`, un
 * hilo que despierta tarde podría ver la cuenta de la barrera siguiente (que
 * los más rápidos ya empezaron a llenar) y confundirla con la actual: se
 * quedaría dormido para siempre o pasaría antes de tiempo. La generación, en
 * cambio, solo cambia cuando esta barrera se abre, así que cada hilo espera
 * exactamente a que cambie la que vio al llegar.
 *
 * Por qué un while: pthread_cond_wait puede volver sin que nadie haya hecho
 * broadcast (despertar espurio, lo permite POSIX). Al volver se revisa otra
 * vez la condición y, si la generación no cambió, se sigue esperando.
 */
void barrera_esperar(Barrera *b) {
  pthread_mutex_lock(&b->mutex);
  int mi_generacion = b->generacion;
  b->llegados++;
  if (b->llegados == b->total) {
    /* El último: abre la barrera y la deja lista para la próxima vez. */
    b->llegados = 0;
    b->generacion++;
    pthread_cond_broadcast(&b->cond);
  } else {
    while (b->generacion == mi_generacion) {
      pthread_cond_wait(&b->cond, &b->mutex);
    }
  }
  /* El mutex también ordena la memoria: lo que cada hilo escribió antes de
   * llegar lo ven todos después de salir. */
  pthread_mutex_unlock(&b->mutex);
}

void barrera_destruir(Barrera *b) {
  pthread_cond_destroy(&b->cond);
  pthread_mutex_destroy(&b->mutex);
}
