/*
 * main_openmp.c: ejecutable de la versión OpenMP (v3).
 *
 * Capa 4 (versiones). Todo el programa está en main_gravitree (cli.c);
 * aquí solo se elige el Motor.
 */
#include "gravitree/cli.h"
#include "gravitree/versiones.h"

int main(int argc, char **argv) {
  return main_gravitree(&motor_openmp, argc, argv);
}
