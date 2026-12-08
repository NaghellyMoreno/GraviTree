/*
 * simulacion.h: el caso de uso «simular N pasos» y el puerto Salidas.
 *
 * Capa 2 (aplicación). simulacion es la dueña del leapfrog kick–drift–kick:
 * llama al puerto Motor, mide cada llamada como una fase y entrega los
 * resultados por el puerto Salidas. No conoce archivos: io y tiempos_csv son
 * adaptadores, y los conecta main_gravitree (cli.c).
 *
 * Ver docs/ARQUITECTURA.md («El paso de tiempo» y «El puerto Salidas»).
 */
#ifndef GRAVITREE_SIMULACION_H
#define GRAVITREE_SIMULACION_H

#include "gravitree/dominio.h"
#include "gravitree/motor.h"

/*
 * Puerto de salida. Cada función recibe ctx tal cual y devuelve 0, o un
 * código de error que simulacion devuelve sin seguir. Un puntero en NULL
 * significa que esa salida no se pidió: simulacion no la llama, y tampoco
 * hace el reunir ni el cálculo que la acompañan.
 */
typedef struct {
  void *ctx;
  /* Aceleraciones del paso 0, en orden Morton; ps->perm da la fila del
   * archivo de cada una. */
  int (*guardar_acc)(void *ctx, const Particulas *ps);
  /* Una fila de --energy: paso 0 y el final de cada paso. */
  int (*escribir_energia)(void *ctx, int paso, double cinetica,
                          double potencial);
  /* Una fila de --timing; fase es un nombre de medicion_nombre. */
  int (*escribir_tiempo)(void *ctx, int paso, const char *fase,
                         double segundos);
} Salidas;

/*
 * Corre la simulación: iniciar, fuerzas del paso 0, --steps pasos
 * kick–drift–kick, reunir final si existe y cerrar. ps viene de
 * leer_particulas (perm identidad). sal puede ser NULL (sin salidas).
 * Devuelve 0 o el primer código de error de sal; con error, igual cierra el
 * Motor y libera el árbol.
 */
int simulacion_ejecutar(const Motor *m, const Parametros *par, Particulas *ps,
                        const Salidas *sal);

#endif /* GRAVITREE_SIMULACION_H */
