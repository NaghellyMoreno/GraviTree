/*
 * parametros.c: lectura de las opciones propias de cada versión.
 *
 * Capa 2 (aplicación). cli.c llena par->extra; las versiones leen sus
 * opciones solo con param_extra. Ver docs/ARQUITECTURA.md.
 */
#include "gravitree/motor.h"

#include <string.h>

/*
 * Devuelve el valor de la opción extra `clave`, o `por_defecto` si no se
 * pasó. Recorre de atrás hacia adelante para que, si una clave se repite,
 * gane la última. La comparación es exacta: "sched" no es "schedule".
 */
const char *param_extra(const Parametros *par, const char *clave,
                        const char *por_defecto) {
  for (int k = par->n_extra - 1; k >= 0; k--) {
    if (strcmp(par->extra[k].clave, clave) == 0) {
      return par->extra[k].valor;
    }
  }
  return por_defecto;
}
