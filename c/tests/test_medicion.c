/*
 * test_medicion.c: pruebas del acumulado por fase (M6).
 */
#include "gravitree/medicion.h"

#include <stdio.h>
#include <string.h>

static int fallas = 0;

static void revisar(const char *nombre, int condicion) {
  if (condicion) {
    printf("  ok    %s\n", nombre);
  } else {
    printf("  FALLA %s\n", nombre);
    fallas++;
  }
}

/* ---- M6: sumar, leer, reiniciar, nombres y reloj ---- */

static void test_acumulado(void) {
  printf("M6: sumar, leer y reiniciar\n");
  medicion_reiniciar();
  int en_cero = 1;
  for (int f = 0; f < FASE_CANTIDAD; f++)
    en_cero &= medicion_leer((Fase)f) == 0.0;
  revisar("después de reiniciar todo está en 0", en_cero);

  /* Potencias de 2: las sumas son exactas y se comparan con ==. */
  medicion_sumar(FASE_COMUNICACION, 0.25);
  medicion_sumar(FASE_COMUNICACION, 0.5);
  medicion_sumar(FASE_ORDEN, 2.0);
  revisar("comunicacion acumula 0,25 + 0,5",
          medicion_leer(FASE_COMUNICACION) == 0.75);
  revisar("orden vale 2", medicion_leer(FASE_ORDEN) == 2.0);
  revisar("las demás fases siguen en 0",
          medicion_leer(FASE_CONSTRUCCION) == 0.0 &&
              medicion_leer(FASE_RECORRIDO) == 0.0 &&
              medicion_leer(FASE_INTEGRACION) == 0.0);

  medicion_reiniciar();
  revisar("reiniciar vuelve a 0", medicion_leer(FASE_COMUNICACION) == 0.0 &&
                                      medicion_leer(FASE_ORDEN) == 0.0);
}

static void test_nombres(void) {
  printf("M6: nombres de las fases\n");
  /* Los de docs/ALGORITMO.md, en ese orden. */
  const char *esperados[] = {"orden", "construccion", "recorrido",
                             "integracion", "comunicacion"};
  revisar("hay 5 fases", FASE_CANTIDAD == 5);
  for (int f = 0; f < 5; f++) {
    char nombre[64];
    snprintf(nombre, sizeof nombre, "fase %d se llama %s", f, esperados[f]);
    revisar(nombre, strcmp(medicion_nombre((Fase)f), esperados[f]) == 0);
  }
}

static void test_reloj(void) {
  printf("M6: reloj\n");
  double t0 = medicion_reloj();
  /* Trabajo que el compilador no puede quitar. */
  volatile double s = 0.0;
  for (int k = 0; k < 2000000; k++)
    s += k;
  double t1 = medicion_reloj();
  double t2 = medicion_reloj();
  revisar("el reloj avanza con trabajo", t1 > t0 && s > 0.0);
  revisar("el reloj no retrocede", t2 >= t1);
}

int main(void) {
  test_acumulado();
  test_nombres();
  test_reloj();
  if (fallas > 0) {
    printf("test_medicion: %d fallas\n", fallas);
    return 1;
  }
  printf("test_medicion: todo bien\n");
  return 0;
}
