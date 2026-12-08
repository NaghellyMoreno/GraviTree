/*
 * cli.h: línea de comandos de GraviTree.
 *
 * Capa 3 (adaptadores). Convierte argv en Parametros con los valores por
 * defecto de docs/ALGORITMO.md (Contrato común). Ante un parámetro inválido
 * escribe el motivo en stderr.
 */
#ifndef GRAVITREE_CLI_H
#define GRAVITREE_CLI_H

#include "gravitree/motor.h"

#define CLI_OK 0
#define CLI_ERROR (-1)

/*
 * Llena par desde argv[1..argc). Acepta --clave valor y --clave=valor; -p
 * es la única opción corta. Toda opción que no sea común va a par->extra,
 * en orden y con la clave sin guiones; si no lleva valor, vale "1". Los
 * textos de par apuntan a argv: no se copian. Por eso, en --clave=valor
 * escribe un '\0' sobre el '=': argv debe ser modificable, como el de main.
 * Devuelve CLI_OK, o CLI_ERROR si falta --input, si un valor no es válido
 * o si hay más de PARAM_EXTRA_MAX opciones extra.
 */
int cli_leer(int argc, char **argv, Parametros *par);

#endif /* GRAVITREE_CLI_H */
