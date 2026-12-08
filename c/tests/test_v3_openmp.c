/*
 * test_v3_openmp.c: pruebas del Motor OpenMP (v3).
 *
 * openmp_ordenar se compara con la referencia secuencial del dominio
 * (caja_raiz, claves_morton, ordenar_por_clave y permutar) con 1, 2, 3 y 4
 * hilos. Tiene que dar exactamente lo mismo: la caja, las claves, perm y los
 * 10 arreglos de las partículas.
 *
 * Las partículas se generan con semilla fija (sin io), con splitmix64 y
 * uniforme01 de apoyo/generadores. Sus generar_* no sirven aquí: devuelven
 * las partículas ya ordenadas, y esta prueba necesita el orden del archivo.
 * Se compila con $(OMPCC) -fopenmp (objetivo test-v3 del Makefile).
 */
#include "gravitree/dominio.h"
#include "v3_openmp.h"

#include "apoyo/generadores.h"

#include <omp.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define N_COLUMNAS 10

static int fallas = 0;

static void revisar(const char *nombre, int condicion) {
  if (condicion) {
    printf("  ok    %s\n", nombre);
  } else {
    printf("  FALLA %s\n", nombre);
    fallas++;
  }
}

/* ---- partículas de prueba ---- */

/* Las 10 columnas de ps en un orden fijo, para recorrerlas con un for. */
static void columnas(const Particulas *ps, double *col[N_COLUMNAS]) {
  double *c[N_COLUMNAS] = {ps->x,  ps->y,  ps->z,  ps->vx, ps->vy,
                           ps->vz, ps->ax, ps->ay, ps->az, ps->m};
  memcpy(col, c, sizeof c);
}

/* Copia profunda: v3 trabaja sobre la copia y el original queda intacto. */
static Particulas particulas_copiar(const Particulas *origen) {
  Particulas ps;
  particulas_reservar(&ps, origen->n);
  double *dest[N_COLUMNAS], *orig[N_COLUMNAS];
  columnas(&ps, dest);
  columnas(origen, orig);
  for (int c = 0; c < N_COLUMNAS; c++) {
    memcpy(dest[c], orig[c], origen->n * sizeof(double));
  }
  memcpy(ps.claves, origen->claves, origen->n * sizeof(uint64_t));
  memcpy(ps.perm, origen->perm, origen->n * sizeof(int));
  ps.caja = origen->caja;
  return ps;
}

/*
 * n partículas uniformes en [0, 1)³, en el orden del archivo: perm es la
 * identidad, como la deja io. Cada columna tiene valores distintos para que
 * un error en cualquiera se note. Con `pares`, las filas 2j y 2j+1 son
 * iguales: claves repetidas, para probar el desempate.
 */
static Particulas generar(int n, uint64_t semilla, int pares) {
  Particulas ps; /* reservar deja todo en cero, claves incluidas */
  particulas_reservar(&ps, n);
  double *col[N_COLUMNAS];
  columnas(&ps, col);
  for (int i = 0; i < n; i++) {
    int fuente = pares ? i - i % 2 : i;
    if (fuente != i) {
      for (int c = 0; c < N_COLUMNAS; c++) {
        col[c][i] = col[c][fuente];
      }
    } else {
      for (int c = 0; c < N_COLUMNAS; c++) {
        col[c][i] = uniforme01(&semilla);
      }
    }
    ps.perm[i] = i;
  }
  return ps;
}

/* Referencia: lo mismo que hará ordenar() en la versión secuencial. */
static Particulas ordenar_referencia(const Particulas *archivo) {
  int n = archivo->n;
  Particulas ref = particulas_copiar(archivo);
  ref.caja = caja_raiz(&ref);
  uint64_t *claves = malloc(n * sizeof(uint64_t));
  int *orden = malloc(n * sizeof(int));
  claves_morton(&ref, ref.caja, 0, n, claves);
  ordenar_por_clave(claves, n, orden);
  double *col[N_COLUMNAS], *orig[N_COLUMNAS];
  columnas(&ref, col);
  columnas(archivo, orig);
  for (int c = 0; c < N_COLUMNAS; c++) {
    permutar(orig[c], orden, 0, n, col[c]);
  }
  for (int k = 0; k < n; k++) {
    ref.claves[k] = claves[orden[k]];
    ref.perm[k] = archivo->perm[orden[k]];
  }
  free(claves);
  free(orden);
  return ref;
}

/* 1 si a y b son idénticos: caja, claves, perm y las 10 columnas. */
static int iguales(const Particulas *a, const Particulas *b) {
  int n = a->n;
  if (n != b->n || memcmp(&a->caja, &b->caja, sizeof(Caja)) != 0 ||
      memcmp(a->claves, b->claves, n * sizeof(uint64_t)) != 0 ||
      memcmp(a->perm, b->perm, n * sizeof(int)) != 0) {
    return 0;
  }
  double *ca[N_COLUMNAS], *cb[N_COLUMNAS];
  columnas(a, ca);
  columnas(b, cb);
  for (int c = 0; c < N_COLUMNAS; c++) {
    if (memcmp(ca[c], cb[c], n * sizeof(double)) != 0) {
      return 0;
    }
  }
  return 1;
}

/* ---- pruebas ---- */

/* openmp_ordenar con p hilos da exactamente la referencia secuencial. */
static void prueba_igual_a_secuencial(const char *nombre, int n, int pares) {
  Particulas archivo = generar(n, 42, pares);
  Particulas ref = ordenar_referencia(&archivo);
  for (int p = 1; p <= 4; p++) {
    omp_set_num_threads(p);
    Particulas ps = particulas_copiar(&archivo);
    openmp_ordenar(&ps);
    char texto[128];
    snprintf(texto, sizeof texto, "%s, p = %d: igual a la secuencial", nombre,
             p);
    revisar(texto, iguales(&ps, &ref));
    particulas_destruir(&ps);
  }
  particulas_destruir(&ref);
  particulas_destruir(&archivo);
}

/*
 * Segundo paso: perm se compone con la del paso anterior y sigue apuntando
 * al archivo. Entre los dos pasos las partículas se reflejan (x -> 1 - x,
 * igual en y y z), así que el orden Morton cambia por completo.
 */
static void prueba_dos_pasos(int pares) {
  int n = 2000;
  Particulas archivo = generar(n, 7, pares);
  for (int p = 1; p <= 4; p++) {
    omp_set_num_threads(p);
    Particulas ps = particulas_copiar(&archivo);
    openmp_ordenar(&ps);

    Particulas reflejado = particulas_copiar(&archivo);
    for (int i = 0; i < n; i++) {
      reflejado.x[i] = 1.0 - reflejado.x[i];
      reflejado.y[i] = 1.0 - reflejado.y[i];
      reflejado.z[i] = 1.0 - reflejado.z[i];
    }
    for (int k = 0; k < n; k++) {
      ps.x[k] = 1.0 - ps.x[k];
      ps.y[k] = 1.0 - ps.y[k];
      ps.z[k] = 1.0 - ps.z[k];
    }
    openmp_ordenar(&ps);

    Particulas ref = ordenar_referencia(&reflejado);
    char texto[128];
    snprintf(texto, sizeof texto,
             "dos pasos%s, p = %d: perm sigue apuntando al archivo",
             pares ? " con pares" : "", p);
    revisar(texto, iguales(&ps, &ref));
    particulas_destruir(&ref);
    particulas_destruir(&reflejado);
    particulas_destruir(&ps);
  }
  particulas_destruir(&archivo);
}

/* Un caso que se revisa a mano: la partícula 0 está arriba (clave grande) y
 * la 1 abajo (clave 0), así que se intercambian. Con 4 hilos y n = 2, dos
 * hilos tienen trozos vacíos. */
static void prueba_dos_particulas(void) {
  Particulas archivo = generar(2, 1, 0);
  archivo.x[0] = archivo.y[0] = archivo.z[0] = 0.9; /* clave grande */
  archivo.x[1] = archivo.y[1] = archivo.z[1] = 0.1; /* clave pequeña */
  omp_set_num_threads(4);
  Particulas ps = particulas_copiar(&archivo);
  openmp_ordenar(&ps);
  revisar("n = 2 con 4 hilos: perm = {1, 0}",
          ps.perm[0] == 1 && ps.perm[1] == 0);
  revisar("n = 2 con 4 hilos: x sigue a su partícula",
          ps.x[0] == 0.1 && ps.x[1] == 0.9 && ps.vx[0] == archivo.vx[1]);
  particulas_destruir(&ps);
  particulas_destruir(&archivo);
}

int main(void) {
  printf("test_v3_openmp\n");
  prueba_igual_a_secuencial("uniforme N = 2000", 2000, 0);
  prueba_igual_a_secuencial("pares repetidos N = 2000", 2000, 1);
  prueba_igual_a_secuencial("N = 3 (menos partículas que hilos)", 3, 0);
  prueba_igual_a_secuencial("N = 1", 1, 0);
  prueba_dos_pasos(0);
  prueba_dos_pasos(1);
  prueba_dos_particulas();
  if (fallas > 0) {
    printf("test_v3_openmp: %d fallas\n", fallas);
    return 1;
  }
  printf("test_v3_openmp: todo bien\n");
  return 0;
}
