/*
 * test_parametros.c: pruebas de param_extra (capa de aplicación).
 *
 * Arma un Parametros a mano, como lo dejaría cli.c, y revisa que
 * param_extra devuelva el valor correcto en cada caso.
 */
#include "gravitree/motor.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int fallas = 0;

/* Compara dos textos; ambos pueden ser NULL. */
static void revisar(const char *nombre, const char *obtenido,
                    const char *esperado) {
  int iguales = (obtenido == NULL || esperado == NULL)
                    ? obtenido == esperado
                    : strcmp(obtenido, esperado) == 0;
  if (iguales) {
    printf("  ok    %s\n", nombre);
  } else {
    printf("  FALLA %s: se esperaba \"%s\" y llegó \"%s\"\n", nombre,
           esperado ? esperado : "(NULL)", obtenido ? obtenido : "(NULL)");
    fallas++;
  }
}

/* Parametros con: --schedule static --chunk=32 --no-ordenar */
static Parametros parametros_de_prueba(void) {
  Parametros par = {0};
  par.n_extra = 3;
  par.extra[0] = (ParamExtra){"schedule", "static"};
  par.extra[1] = (ParamExtra){"chunk", "32"};
  par.extra[2] = (ParamExtra){"no-ordenar", "1"};
  return par;
}

static void test_clave_presente(void) {
  Parametros par = parametros_de_prueba();
  revisar("clave presente (schedule)", param_extra(&par, "schedule", "dynamic"),
          "static");
  revisar("clave presente (chunk)", param_extra(&par, "chunk", "64"), "32");
}

static void test_clave_ausente(void) {
  Parametros par = parametros_de_prueba();
  revisar("clave ausente da el valor por defecto",
          param_extra(&par, "block", "128"), "128");
  revisar("clave ausente con por_defecto NULL",
          param_extra(&par, "block", NULL), NULL);
  Parametros vacio = {0};
  revisar("sin opciones extra da el valor por defecto",
          param_extra(&vacio, "schedule", "dynamic"), "dynamic");
}

static void test_opcion_sin_valor(void) {
  Parametros par = parametros_de_prueba();
  revisar("opción sin valor vale \"1\"", param_extra(&par, "no-ordenar", NULL),
          "1");
}

static void test_no_confunde_prefijos(void) {
  Parametros par = parametros_de_prueba();
  /* "ordenar" no es "no-ordenar", ni "sched" es "schedule". */
  revisar("clave que es parte de otra no cuenta",
          param_extra(&par, "ordenar", "por-defecto"), "por-defecto");
  revisar("prefijo de una clave no cuenta",
          param_extra(&par, "sched", "por-defecto"), "por-defecto");
}

static void test_repetida_gana_la_ultima(void) {
  Parametros par = parametros_de_prueba();
  par.extra[par.n_extra++] = (ParamExtra){"schedule", "dynamic"};
  revisar("clave repetida: gana la última",
          param_extra(&par, "schedule", "static"), "dynamic");
}

int main(void) {
  printf("test_parametros\n");
  test_clave_presente();
  test_clave_ausente();
  test_opcion_sin_valor();
  test_no_confunde_prefijos();
  test_repetida_gana_la_ultima();
  if (fallas > 0) {
    printf("test_parametros: %d falla(s)\n", fallas);
    return EXIT_FAILURE;
  }
  printf("test_parametros: todo bien\n");
  return EXIT_SUCCESS;
}
