/*
 * cli.c: línea de comandos de GraviTree.
 *
 * Capa 3 (adaptadores). Reconoce los parámetros comunes del contrato
 * (docs/ALGORITMO.md) y guarda toda otra opción en par->extra, que las
 * versiones leen solo con param_extra (aplicacion/parametros.c). También
 * main_gravitree, el programa común a todas las versiones.
 */
#include "gravitree/cli.h"

#include "gravitree/io.h"
#include "gravitree/simulacion.h"

#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Valores por defecto de la tabla de parámetros de docs/ALGORITMO.md. */
static void por_defecto(Parametros *par) {
  memset(par, 0, sizeof *par); /* rutas y equipo en NULL, sin extras */
  par->steps = 100;
  par->dt = 0.001;
  par->eps = 0.01;
  par->theta = 0.5;
  par->p = 1;
}

/* Entero de todo el texto, dentro de [minimo, INT_MAX]. */
static int leer_entero(const char *texto, int minimo, int *valor) {
  char *fin;
  errno = 0;
  long v = strtol(texto, &fin, 10);
  if (fin == texto || *fin != '\0' || errno != 0 || v < minimo || v > INT_MAX)
    return 0;
  *valor = (int)v;
  return 1;
}

/* Real finito de todo el texto; si positivo, además > 0, si no, >= 0. */
static int leer_real(const char *texto, int positivo, double *valor) {
  char *fin;
  errno = 0;
  double v = strtod(texto, &fin);
  if (fin == texto || *fin != '\0' || errno != 0 || !isfinite(v))
    return 0;
  if (positivo ? !(v > 0.0) : !(v >= 0.0))
    return 0;
  *valor = v;
  return 1;
}

/* Verdadero si el texto entero es un número: "-5" es un valor, no opción. */
static int es_numero(const char *texto) {
  char *fin;
  strtod(texto, &fin);
  return fin != texto && *fin == '\0';
}

/* Los guiones con que se escribe la opción, para los mensajes. */
static const char *guiones(const char *clave) {
  return strcmp(clave, "p") == 0 ? "-" : "--";
}

/* Los parámetros comunes del contrato, sin guiones. */
static int es_comun(const char *clave) {
  static const char *const comunes[] = {"input",  "steps", "dt",       "eps",
                                        "theta",  "p",     "dump-acc", "energy",
                                        "timing", "equipo"};
  for (size_t k = 0; k < sizeof comunes / sizeof comunes[0]; k++)
    if (strcmp(clave, comunes[k]) == 0)
      return 1;
  return 0;
}

/* Guarda el valor de un parámetro común; 0 si el valor no sirve. */
static int asignar_comun(Parametros *par, const char *clave,
                         const char *valor) {
  if (strcmp(clave, "steps") == 0)
    return leer_entero(valor, 0, &par->steps);
  if (strcmp(clave, "p") == 0)
    return leer_entero(valor, 1, &par->p);
  if (strcmp(clave, "dt") == 0)
    return leer_real(valor, 1, &par->dt);
  if (strcmp(clave, "eps") == 0)
    return leer_real(valor, 0, &par->eps);
  if (strcmp(clave, "theta") == 0)
    return leer_real(valor, 0, &par->theta);

  /* Los demás son textos: una ruta o una etiqueta vacía no sirve. */
  if (valor[0] == '\0')
    return 0;
  if (strcmp(clave, "input") == 0)
    par->input = valor;
  else if (strcmp(clave, "dump-acc") == 0)
    par->dump_acc = valor;
  else if (strcmp(clave, "energy") == 0)
    par->energy = valor;
  else if (strcmp(clave, "timing") == 0)
    par->timing = valor;
  else
    par->equipo = valor;
  return 1;
}

int cli_leer(int argc, char **argv, Parametros *par) {
  por_defecto(par);
  for (int k = 1; k < argc; k++) {
    char *arg = argv[k];
    char *clave;
    if (strncmp(arg, "--", 2) == 0)
      clave = arg + 2;
    else if (strcmp(arg, "-p") == 0 || strncmp(arg, "-p=", 3) == 0)
      clave = arg + 1;
    else {
      fprintf(stderr, "gravitree: argumento inesperado: %s\n", arg);
      return CLI_ERROR;
    }

    /* En --clave=valor se escribe un '\0' sobre el '=': así la clave es un
     * texto propio dentro de argv y no hay que copiarla ni liberarla. */
    char *igual = strchr(clave, '=');
    const char *valor = NULL;
    if (igual != NULL) {
      *igual = '\0';
      valor = igual + 1;
    }
    if (clave[0] == '\0') {
      fprintf(stderr, "gravitree: opción sin nombre: %s\n", arg);
      return CLI_ERROR;
    }

    if (es_comun(clave)) {
      /* Los comunes siempre llevan valor: el siguiente argumento, aunque
       * empiece con '-' (--dt -0.001 llega a leer_real y ahí se rechaza). */
      if (valor == NULL) {
        if (k + 1 >= argc) {
          fprintf(stderr, "gravitree: %s%s necesita un valor\n", guiones(clave),
                  clave);
          return CLI_ERROR;
        }
        valor = argv[++k];
      }
      if (!asignar_comun(par, clave, valor)) {
        fprintf(stderr, "gravitree: valor inválido para %s%s: \"%s\"\n",
                guiones(clave), clave, valor);
        return CLI_ERROR;
      }
      continue;
    }

    /* Extra: el siguiente argumento es su valor salvo que sea otra opción;
     * un número negativo sí es un valor. */
    if (valor == NULL) {
      if (k + 1 < argc && (argv[k + 1][0] != '-' || es_numero(argv[k + 1])))
        valor = argv[++k];
      else
        valor = "1";
    }
    if (par->n_extra >= PARAM_EXTRA_MAX) {
      fprintf(stderr, "gravitree: más de %d opciones extra (--%s)\n",
              PARAM_EXTRA_MAX, clave);
      return CLI_ERROR;
    }
    par->extra[par->n_extra++] = (ParamExtra){clave, valor};
  }

  if (par->input == NULL) {
    fprintf(stderr, "gravitree: falta --input\n");
    return CLI_ERROR;
  }
  return CLI_OK;
}

/* ---- main_gravitree: conecta el puerto Salidas con io y tiempos_csv ---- */

/* Lo que necesitan las Salidas de archivo: rutas, CSV abiertos y las
 * columnas fijas de --timing. */
typedef struct {
  const char *ruta_acc;
  ArchivoCsv energia, tiempos;
  const char *version, *equipo;
  int n, p;
  double theta;
} Archivos;

static int archivo_acc(void *ctx, const Particulas *ps) {
  const Archivos *ar = ctx;
  return guardar_acc(ar->ruta_acc, ps);
}

static int archivo_energia(void *ctx, int paso, double cinetica,
                           double potencial) {
  Archivos *ar = ctx;
  return energia_escribir(&ar->energia, paso, cinetica, potencial);
}

static int archivo_tiempo(void *ctx, int paso, const char *fase,
                          double segundos) {
  Archivos *ar = ctx;
  return tiempos_escribir(&ar->tiempos, ar->version, ar->equipo, ar->n, ar->p,
                          ar->theta, paso, fase, segundos);
}

int main_gravitree(const Motor *m, int argc, char **argv) {
  Parametros par;
  if (cli_leer(argc, argv, &par) != CLI_OK)
    return MAIN_ERR_PARAMETROS;
  Particulas ps;
  if (leer_particulas(par.input, &ps) != IO_OK)
    return MAIN_ERR_EJECUCION;

  Archivos ar = {.ruta_acc = par.dump_acc,
                 .version = m->nombre,
                 .equipo = par.equipo,
                 .n = ps.n,
                 .p = par.p,
                 .theta = par.theta};
  Salidas sal = {.ctx = &ar};
  /* Cada salida se conecta solo si se pidió; las demás quedan en NULL. */
  int r = IO_OK;
  if (par.dump_acc != NULL)
    sal.guardar_acc = archivo_acc;
  if (par.energy != NULL) {
    r = energia_abrir(&ar.energia, par.energy);
    sal.escribir_energia = archivo_energia;
  }
  if (r == IO_OK && par.timing != NULL) {
    r = tiempos_abrir(&ar.tiempos, par.timing);
    sal.escribir_tiempo = archivo_tiempo;
  }
  if (r == IO_OK)
    r = simulacion_ejecutar(m, &par, &ps, &sal);

  /* Se cierra siempre (con f en NULL no hace nada): el cierre vacía el
   * búfer y puede fallar recién ahí. */
  int r_energia = energia_cerrar(&ar.energia);
  int r_tiempos = tiempos_cerrar(&ar.tiempos);
  particulas_destruir(&ps);
  if (r != IO_OK || r_energia != IO_OK || r_tiempos != IO_OK)
    return MAIN_ERR_EJECUCION;
  return MAIN_OK;
}
