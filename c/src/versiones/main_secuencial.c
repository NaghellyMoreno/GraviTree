/*
 * main_secuencial.c: ejecutable de la versión secuencial de C.
 *
 * Capa 4 (versiones). Todo el programa está en main_gravitree (cli.c);
 * aquí solo se elige el Motor.
 */
#include "gravitree/cli.h"
#include "gravitree/versiones.h"

int main(int argc, char **argv) {
  return main_gravitree(&motor_secuencial, argc, argv);
}
