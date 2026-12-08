/*
 * integrador.c: las dos medias etapas del leapfrog kick–drift–kick.
 *
 * Capa 1 (dominio): sin E/S ni paralelismo. Ver docs/ALGORITMO.md,
 * `integrador`.
 *
 * El Motor llama kick(ps, dt_medio) y drift(ps, dt) y cada versión los
 * traduce a estas funciones sobre su rango. El orden kick(dt/2), drift(dt),
 * aceleraciones, kick(dt/2) es de simulacion, no de este módulo: así ninguna
 * versión tiene su propio bucle de pasos.
 *
 * Cada iteración lee y escribe solo su i: los hilos se reparten subrangos
 * sin carreras.
 */
#include "gravitree/dominio.h"

void kick(Particulas *ps, double dt_medio, int desde, int hasta) {
  for (int i = desde; i < hasta; i++) {
    ps->vx[i] += ps->ax[i] * dt_medio;
    ps->vy[i] += ps->ay[i] * dt_medio;
    ps->vz[i] += ps->az[i] * dt_medio;
  }
}

void drift(Particulas *ps, double dt, int desde, int hasta) {
  for (int i = desde; i < hasta; i++) {
    ps->x[i] += ps->vx[i] * dt;
    ps->y[i] += ps->vy[i] * dt;
    ps->z[i] += ps->vz[i] * dt;
  }
}
