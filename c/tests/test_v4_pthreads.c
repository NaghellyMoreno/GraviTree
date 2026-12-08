/*
 * test_v4_pthreads.c: pruebas de v4 pthreads.
 *
 *  T1. barrera: con 2, 3 y 8 hilos, 10 000 cruces seguidos. Un contador por
 *      generación comprueba que nadie cruza antes de que lleguen todos y que
 *      nadie llega dos generaciones adelante.
 *
 * Se compila con $(CC) -pthread (objetivo test-v4 del Makefile).
 */
#include "../src/versiones/barrera.h"

#include <pthread.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>

/* Si una barrera o un join se cuelga, SIGALRM termina la prueba con error en
 * vez de dejarla esperando para siempre. */
#define SEGUNDOS_MAX 120

static int fallas = 0;

static void revisar(const char *nombre, int condicion) {
  if (condicion) {
    printf("  ok    %s\n", nombre);
  } else {
    printf("  FALLA %s\n", nombre);
    fallas++;
  }
}

/* ---- T1: barrera ---- */

#define CRUCES 10000

typedef struct {
  Barrera *b;
  int hilos;
  atomic_int *llegados; /* llegados[g]: cuántos llegaron a la generación g */
  atomic_int *errores;
} DatosT1;

/*
 * Cada hilo anota su llegada a la generación g y cruza la barrera. Al salir,
 * todos tienen que haber llegado a g (si no, alguien cruzó antes de tiempo) y
 * nadie puede haber llegado a g + 2 (para eso haría falta cruzar g + 1, que
 * todavía espera a este hilo).
 */
static void *cruzar(void *arg) {
  DatosT1 *d = arg;
  for (int g = 0; g < CRUCES; g++) {
    atomic_fetch_add(&d->llegados[g], 1);
    barrera_esperar(d->b);
    if (atomic_load(&d->llegados[g]) != d->hilos ||
        (g + 2 < CRUCES && atomic_load(&d->llegados[g + 2]) != 0)) {
      atomic_fetch_add(d->errores, 1);
    }
  }
  return NULL;
}

static void prueba_barrera(int hilos) {
  Barrera b;
  barrera_iniciar(&b, hilos);
  atomic_int *llegados = calloc(CRUCES, sizeof(atomic_int));
  atomic_int errores = 0;
  DatosT1 d = {&b, hilos, llegados, &errores};
  pthread_t *t = malloc((size_t)hilos * sizeof(pthread_t));
  for (int k = 0; k < hilos; k++) {
    pthread_create(&t[k], NULL, cruzar, &d);
  }
  for (int k = 0; k < hilos; k++) {
    pthread_join(t[k], NULL);
  }
  int cuentas_bien = 1;
  for (int g = 0; g < CRUCES; g++) {
    cuentas_bien = cuentas_bien && atomic_load(&llegados[g]) == hilos;
  }
  char texto[128];
  snprintf(texto, sizeof texto,
           "T1 barrera, %d hilos, %d cruces: nadie se adelanta (%d errores)",
           hilos, CRUCES, atomic_load(&errores));
  revisar(texto, atomic_load(&errores) == 0 && cuentas_bien);
  free(t);
  free(llegados);
  barrera_destruir(&b);
}

int main(void) {
  alarm(SEGUNDOS_MAX);
  printf("test_v4_pthreads\n");
  prueba_barrera(2);
  prueba_barrera(3);
  prueba_barrera(8);
  if (fallas > 0) {
    printf("test_v4_pthreads: %d fallas\n", fallas);
    return 1;
  }
  printf("test_v4_pthreads: todo bien\n");
  return 0;
}
