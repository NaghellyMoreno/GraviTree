/*
 * motor.h: el puerto Motor de GraviTree.
 *
 * Capa 2 (aplicación). simulacion solo llama a estas funciones y es la
 * dueña del leapfrog kick-drift-kick; cada versión (secuencial, OpenMP,
 * pthreads...) entrega un Motor con sus implementaciones.
 *
 * Ver docs/ARQUITECTURA.md («El puerto Motor» y «El paso de tiempo»).
 */
#ifndef GRAVITREE_MOTOR_H
#define GRAVITREE_MOTOR_H

#include "gravitree/dominio.h"

#define PARAM_EXTRA_MAX 16

/* Una opción propia de una versión: --clave valor o --clave=valor. */
typedef struct {
  const char *clave; /* sin los guiones: "schedule", "chunk", "no-ordenar" */
  const char *valor; /* el texto tal cual; "1" si la opción no lleva valor */
} ParamExtra;

/*
 * Parámetros comunes del contrato, con los valores por defecto de
 * docs/ALGORITMO.md.
 */
typedef struct {
  const char *input;                 /* --input, obligatorio */
  int steps;                         /* --steps, 100 */
  double dt;                         /* --dt, 0.001 */
  double eps;                        /* --eps, 0.01 */
  double theta;                      /* --theta, 0.5 */
  int p;                             /* -p, 1 */
  const char *dump_acc;              /* --dump-acc, NULL si no se pide */
  const char *energy;                /* --energy, NULL si no se pide */
  const char *timing;                /* --timing, NULL si no se pide */
  const char *equipo;                /* --equipo, NULL si no se pide */
  int n_extra;                       /* cuántas opciones extra hay */
  ParamExtra extra[PARAM_EXTRA_MAX]; /* opciones propias de la versión */
} Parametros;

/*
 * Valor de la opción extra `clave`, o `por_defecto` si no se pasó.
 * Las versiones leen sus opciones solo con esta función; cli.c llena
 * par->extra. Los textos apuntan a argv: no se copian ni se liberan.
 */
const char *param_extra(const Parametros *par, const char *clave,
                        const char *por_defecto);

typedef struct {
  const char *nombre; /* "openmp", "pthreads"... */
  /* crea hilos, pools, etc.; p sale de par->p (en MPI, del comunicador) */
  void (*iniciar)(const Parametros *par);
  /* claves Morton + orden; en MPI, además redistribuye */
  void (*ordenar)(Particulas *ps);
  /* prefijas y niveles, sobre partículas ya ordenadas */
  void (*construir_arbol)(const Particulas *ps, Arbol *a);
  void (*aceleraciones)(const Arbol *a, Particulas *ps);
  void (*kick)(Particulas *ps, double dt_medio); /* v += a · dt_medio */
  void (*drift)(Particulas *ps, double dt);      /* x += v · dt */
  /* MPI: junta las partículas en el proceso 0; CUDA: las baja de la GPU;
   * NULL en las demás */
  void (*reunir)(Particulas *ps);
  void (*cerrar)(void);
} Motor;

#endif /* GRAVITREE_MOTOR_H */
