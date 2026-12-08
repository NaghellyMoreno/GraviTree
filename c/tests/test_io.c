/*
 * test_io.c: pruebas del constructor de Particulas del dominio.
 *
 * Las de los adaptadores io y tiempos_csv se agregan con ellos.
 */
#include "gravitree/dominio.h"

#include <stdio.h>

static int fallas = 0;

static void revisar(const char *nombre, int condicion) {
  if (condicion) {
    printf("  ok    %s\n", nombre);
  } else {
    printf("  FALLA %s\n", nombre);
    fallas++;
  }
}

/* Verdadero si todos los punteros de ps son NULL y n es 0. */
static int en_cero(const Particulas *ps) {
  return ps->n == 0 && ps->x == NULL && ps->y == NULL && ps->z == NULL &&
         ps->vx == NULL && ps->vy == NULL && ps->vz == NULL && ps->ax == NULL &&
         ps->ay == NULL && ps->az == NULL && ps->m == NULL &&
         ps->claves == NULL && ps->perm == NULL;
}

/* ---- IO6: memoria (se revisa con ASan o con leaks) ---- */

static void test_memoria(void) {
  printf("IO6: reservar y destruir sin fugas\n");
  Particulas ps = {0};
  particulas_reservar(&ps, 17);
  int todo = ps.n == 17 && ps.x && ps.y && ps.z && ps.vx && ps.vy && ps.vz &&
             ps.ax && ps.ay && ps.az && ps.m && ps.claves && ps.perm;
  revisar("IO6: particulas_reservar llena los 12 arreglos", todo);
  int ceros = todo;
  for (int k = 0; ceros && k < 17; k++) {
    ceros = ps.x[k] == 0.0 && ps.vz[k] == 0.0 && ps.ax[k] == 0.0 &&
            ps.m[k] == 0.0 && ps.claves[k] == 0;
  }
  revisar("IO6: los arreglos empiezan en 0", ceros);
  if (todo) {
    ps.x[16] = ps.perm[16] = 1; /* escribir el último no se sale */
  }
  particulas_destruir(&ps);
  revisar("IO6: destruir deja ps en cero", en_cero(&ps));
  particulas_destruir(&ps); /* dos veces: no debe fallar */
  revisar("IO6: destruir dos veces no falla", en_cero(&ps));
}

int main(void) {
  test_memoria();
  if (fallas > 0) {
    printf("test_io: %d fallas\n", fallas);
    return 1;
  }
  printf("test_io: todo bien\n");
  return 0;
}
