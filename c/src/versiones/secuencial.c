/*
 * secuencial.c: Motor secuencial de GraviTree (base_c).
 *
 * Capa 4 (versiones). Cada función del Motor llama al dominio sobre el
 * rango completo [0, n). Es la referencia de las versiones paralelas.
 *
 * El Motor no tiene parámetro de contexto, así que theta, eps y los buffers
 * de ordenar viven en un único estado privado static de este archivo (ver
 * CLAUDE.md). Las funciones llevan el prefijo sec_ porque kick y drift ya
 * son nombres del dominio; solo se exporta motor_secuencial.
 */
#include "gravitree/arbol.h"
#include "gravitree/dominio.h"
#include "gravitree/motor.h"
#include "gravitree/versiones.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
  double theta, eps;
  /* Buffers de ordenar para `capacidad` partículas: se reservan en el
   * primer uso y solo crecen, para no hacer malloc en cada paso. */
  int capacidad;
  uint64_t *claves;  /* claves Morton en el orden de entrada */
  int *perm_local;   /* orden de este paso, sobre el orden de entrada */
  double *tmp_campo; /* destino de permutar, antes de copiar de vuelta */
  int *tmp_perm;     /* perm compuesta, antes de copiar de vuelta */
} Estado;

static Estado estado;

/* Libera los buffers y deja el estado en cero; sirve dos veces seguidas. */
static void liberar_buffers(void) {
  free(estado.claves);
  free(estado.perm_local);
  free(estado.tmp_campo);
  free(estado.tmp_perm);
  estado.claves = NULL;
  estado.perm_local = NULL;
  estado.tmp_campo = NULL;
  estado.tmp_perm = NULL;
  estado.capacidad = 0;
}

/* Asegura buffers para n partículas. Sin memoria, aborta como el dominio. */
static void asegurar_buffers(int n) {
  if (n <= estado.capacidad)
    return;
  liberar_buffers(); /* no hace falta conservar nada: se reescriben enteros */
  size_t k = (size_t)n;
  estado.claves = malloc(k * sizeof(uint64_t));
  estado.perm_local = malloc(k * sizeof(int));
  estado.tmp_campo = malloc(k * sizeof(double));
  estado.tmp_perm = malloc(k * sizeof(int));
  if (!estado.claves || !estado.perm_local || !estado.tmp_campo ||
      !estado.tmp_perm)
    abort();
  estado.capacidad = n;
}

static void sec_iniciar(const Parametros *par) {
  estado.theta = par->theta;
  estado.eps = par->eps;
  if (par->p != 1)
    fprintf(stderr, "secuencial: -p %d se ignora, usa 1\n", par->p);
}

/* Reordena un campo en su lugar: campo[k] = campo[perm_local[k]]. */
static void reordenar(double *campo, int n) {
  permutar(campo, estado.perm_local, 0, n, estado.tmp_campo);
  memcpy(campo, estado.tmp_campo, (size_t)n * sizeof(double));
}

static void sec_ordenar(Particulas *ps) {
  int n = ps->n;
  asegurar_buffers(n);

  /* Las claves se calculan aparte porque ps->claves se escribe ya
   * ordenado. */
  ps->caja = caja_raiz(ps);
  claves_morton(ps, ps->caja, 0, n, estado.claves);
  ordenar_por_clave(estado.claves, n, estado.perm_local);

  double *campos[] = {ps->x,  ps->y,  ps->z,  ps->vx, ps->vy,
                      ps->vz, ps->ax, ps->ay, ps->az, ps->m};
  for (size_t c = 0; c < sizeof campos / sizeof campos[0]; c++)
    reordenar(campos[c], n);

  /* permutar es de double: claves y perm van con su propio bucle. */
  for (int k = 0; k < n; k++)
    ps->claves[k] = estado.claves[estado.perm_local[k]];
  /* Composición: perm sigue apuntando a la fila del archivo original. */
  for (int k = 0; k < n; k++)
    estado.tmp_perm[k] = ps->perm[estado.perm_local[k]];
  memcpy(ps->perm, estado.tmp_perm, (size_t)n * sizeof(int));
}

static void sec_construir_arbol(const Particulas *ps, Arbol *a) {
  arbol_construir(a, ps);
}

static void sec_aceleraciones(const Arbol *a, Particulas *ps) {
  acc_rango(a, ps, 0, ps->n, estado.theta, estado.eps, NULL);
}

static void sec_kick(Particulas *ps, double dt_medio) {
  kick(ps, dt_medio, 0, ps->n);
}

static void sec_drift(Particulas *ps, double dt) { drift(ps, dt, 0, ps->n); }

static void sec_cerrar(void) { liberar_buffers(); }

const Motor motor_secuencial = {
    .nombre = "secuencial",
    .iniciar = sec_iniciar,
    .ordenar = sec_ordenar,
    .construir_arbol = sec_construir_arbol,
    .aceleraciones = sec_aceleraciones,
    .kick = sec_kick,
    .drift = sec_drift,
    .reunir = NULL, /* solo MPI y CUDA */
    .cerrar = sec_cerrar,
};
