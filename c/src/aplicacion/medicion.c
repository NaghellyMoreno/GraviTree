/*
 * medicion.c: tiempo acumulado por fase de --timing.
 *
 * Capa 2 (aplicación). El acumulado es el único estado privado static del
 * archivo: medicion_sumar no recibe contexto porque la llaman las versiones
 * desde dentro de una llamada al Motor, que tampoco lo tiene.
 */
#include "gravitree/medicion.h"

#include <assert.h>
#include <time.h>

/* Nombres del CSV, en el orden del enum (docs/ALGORITMO.md). */
static const char *const nombres[FASE_CANTIDAD] = {
    "orden", "construccion", "recorrido", "integracion", "comunicacion"};

/* Segundos acumulados por fase desde el último reinicio. */
static double acumulado[FASE_CANTIDAD];

const char *medicion_nombre(Fase fase) {
  assert(fase >= 0 && fase < FASE_CANTIDAD);
  return nombres[fase];
}

void medicion_sumar(Fase fase, double segundos) {
  assert(fase >= 0 && fase < FASE_CANTIDAD);
  acumulado[fase] += segundos;
}

double medicion_leer(Fase fase) {
  assert(fase >= 0 && fase < FASE_CANTIDAD);
  return acumulado[fase];
}

void medicion_reiniciar(void) {
  for (int f = 0; f < FASE_CANTIDAD; f++)
    acumulado[f] = 0.0;
}

double medicion_reloj(void) {
  /* Monótono: no salta si alguien cambia la hora del sistema. */
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}
