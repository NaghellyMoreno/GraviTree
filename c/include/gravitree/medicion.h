/*
 * medicion.h: tiempo acumulado por fase de --timing.
 *
 * Capa 2 (aplicación). Las versiones registran aquí su comunicación interna
 * con medicion_sumar; simulacion lee el acumulado antes y después de cada
 * llamada al Motor y lo resta de la fase que la contiene.
 *
 * Ver docs/ALGORITMO.md («Qué mide cada fase») y docs/ARQUITECTURA.md
 * («Comunicación interna»).
 */
#ifndef GRAVITREE_MEDICION_H
#define GRAVITREE_MEDICION_H

/* Las fases del CSV de --timing, en el orden de docs/ALGORITMO.md. */
typedef enum {
  FASE_ORDEN,
  FASE_CONSTRUCCION,
  FASE_RECORRIDO,
  FASE_INTEGRACION,
  FASE_COMUNICACION,
  FASE_CANTIDAD /* no es una fase: cuántas hay */
} Fase;

/* Nombre de la fase tal como va en el CSV: "orden", "construccion"... */
const char *medicion_nombre(Fase fase);

/* Suma segundos al acumulado de la fase. */
void medicion_sumar(Fase fase, double segundos);

/* Segundos acumulados en la fase desde el último reinicio. */
double medicion_leer(Fase fase);

/* Pone en 0 el acumulado de todas las fases. */
void medicion_reiniciar(void);

/* Segundos de un reloj monótono (CLOCK_MONOTONIC); solo sirven las
 * diferencias. */
double medicion_reloj(void);

#endif /* GRAVITREE_MEDICION_H */
