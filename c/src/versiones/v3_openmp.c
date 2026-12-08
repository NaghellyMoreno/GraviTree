/*
 * v3_openmp.c: Motor OpenMP de GraviTree (v3).
 *
 * Capa 4 (versiones). Solo reparte rangos [desde, hasta) del dominio entre
 * hilos; el algoritmo está en c/src/dominio/. Sin variables globales: el
 * número de hilos lo guarda OpenMP (omp_set_num_threads).
 *
 * Por ahora: ordenar. Ver docs/ALGORITMO.md, módulo `orden`.
 */
#include "v3_openmp.h"

#include <omp.h>
#include <stdlib.h>
#include <string.h>

/* Columnas de Particulas que se reordenan: posición, velocidad, acc y masa. */
#define N_COLUMNAS 10

/* El radix termina en los arreglos de entrada solo si hace pasadas pares. */
_Static_assert(RADIX_PASADAS % 2 == 0, "el radix debe hacer pasadas pares");

static void *reservar(size_t bytes) {
  void *p = malloc(bytes);
  if (p == NULL) {
    abort(); /* sin memoria: no hay cómo seguir */
  }
  return p;
}

/*
 * Trozo [desde, hasta) del hilo t entre nt hilos: partes casi iguales y
 * contiguas, en el orden de los hilos. Con n < nt, algunos trozos quedan
 * vacíos. Se usa el mismo reparto en todas las fases de una región, así cada
 * hilo trabaja siempre sobre las mismas posiciones.
 */
static void trozo(int n, int t, int nt, int *desde, int *hasta) {
  *desde = (int)((long long)n * t / nt);
  *hasta = (int)((long long)n * (t + 1) / nt);
}

/*
 * Radix sort LSD en paralelo de (claves, orden), 8 pasadas de 8 bits.
 * claves_aux y orden_aux son espacio de trabajo de n elementos. Como las
 * pasadas son pares, el resultado queda en claves y orden.
 *
 * En cada pasada:
 *  1. cada hilo cuenta los dígitos de su trozo (radix_histograma);
 *  2. un solo hilo hace el scan en orden (dígito, hilo): inicio[t][d] es
 *     cuántas claves van antes que las del hilo t con dígito d;
 *  3. cada hilo copia su trozo a esas posiciones (radix_dispersar).
 * El orden (dígito, hilo) y el recorrido en orden de cada trozo hacen la
 * pasada estable: con claves iguales gana el índice menor, como en qsort.
 */
static void radix_paralelo(uint64_t *claves, int *orden, uint64_t *claves_aux,
                           int *orden_aux, int n) {
  int max_hilos = omp_get_max_threads();
  /* Histograma del hilo t: hist[t * RADIX_DIGITOS + d]. */
  int *hist = reservar((size_t)max_hilos * RADIX_DIGITOS * sizeof(int));

#pragma omp parallel
  {
    int nt = omp_get_num_threads();
    int t = omp_get_thread_num();
    int desde, hasta;
    trozo(n, t, nt, &desde, &hasta);
    int *mi_hist = hist + (size_t)t * RADIX_DIGITOS;

    for (int pasada = 0; pasada < RADIX_PASADAS; pasada++) {
      int desplazamiento = pasada * RADIX_BITS;
      /* Pasada par: de los originales a aux; impar: de aux a los originales. */
      int par = pasada % 2 == 0;
      const uint64_t *c_origen = par ? claves : claves_aux;
      const int *o_origen = par ? orden : orden_aux;
      uint64_t *c_destino = par ? claves_aux : claves;
      int *o_destino = par ? orden_aux : orden;

      radix_histograma(c_origen, desplazamiento, desde, hasta, mi_hist);
#pragma omp barrier
#pragma omp single
      {
        int base = 0;
        for (int d = 0; d < RADIX_DIGITOS; d++) {
          for (int u = 0; u < nt; u++) {
            int cuenta = hist[(size_t)u * RADIX_DIGITOS + d];
            hist[(size_t)u * RADIX_DIGITOS + d] = base;
            base += cuenta;
          }
        }
      } /* barrera implícita: nadie dispersa antes de que el scan termine */
      radix_dispersar(c_origen, o_origen, desplazamiento, desde, hasta, mi_hist,
                      c_destino, o_destino);
      /* La pasada siguiente lee lo que escribieron todos los hilos. */
#pragma omp barrier
    }
  }
  free(hist);
}

void openmp_ordenar(Particulas *ps) {
  int n = ps->n;
  /* Secuencial, O(N): mínimo y máximo de cada eje. */
  ps->caja = caja_raiz(ps);

  uint64_t *claves_aux = reservar((size_t)n * sizeof(uint64_t));
  int *orden = reservar((size_t)n * sizeof(int));
  int *orden_aux = reservar((size_t)n * sizeof(int));

  /* 1. Claves Morton: cada hilo, su trozo; orden empieza en la identidad. */
#pragma omp parallel
  {
    int desde, hasta;
    trozo(n, omp_get_thread_num(), omp_get_num_threads(), &desde, &hasta);
    claves_morton(ps, ps->caja, desde, hasta, ps->claves);
    for (int k = desde; k < hasta; k++) {
      orden[k] = k;
    }
  } /* barrera implícita al final de la región */

  /* 2. Radix: ps->claves queda ordenada y orden[k] = posición anterior. */
  radix_paralelo(ps->claves, orden, claves_aux, orden_aux, n);
  free(claves_aux);

  /* 3. Reordenar las columnas y componer perm. */
  double *aux = reservar((size_t)n * sizeof(double));
  double *columnas[N_COLUMNAS] = {ps->x,  ps->y,  ps->z,  ps->vx, ps->vy,
                                  ps->vz, ps->ax, ps->ay, ps->az, ps->m};
#pragma omp parallel
  {
    int desde, hasta;
    trozo(n, omp_get_thread_num(), omp_get_num_threads(), &desde, &hasta);
    for (int c = 0; c < N_COLUMNAS; c++) {
      /* permutar lee cualquier posición de la columna: hay que esperar a que
       * todos terminen de leer antes de sobrescribirla. */
      permutar(columnas[c], orden, desde, hasta, aux);
#pragma omp barrier
      memcpy(columnas[c] + desde, aux + desde,
             (size_t)(hasta - desde) * sizeof(double));
      /* Sin barrera aquí: en la columna siguiente cada hilo vuelve a
       * escribir solo aux[desde, hasta), que es suyo. */
    }

    /* perm nueva = perm anterior seguida del orden de este paso: sigue
     * apuntando a la fila del archivo. Misma idea: leer, esperar, escribir. */
    for (int k = desde; k < hasta; k++) {
      orden_aux[k] = ps->perm[orden[k]];
    }
#pragma omp barrier
    for (int k = desde; k < hasta; k++) {
      ps->perm[k] = orden_aux[k];
    }
  }

  free(aux);
  free(orden);
  free(orden_aux);
}
