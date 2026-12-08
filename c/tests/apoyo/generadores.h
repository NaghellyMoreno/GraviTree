/*
 * generadores.h: partículas de prueba con semilla fija, ya ordenadas.
 *
 * Apoyo común de las pruebas (no es dominio ni se mide). Las partículas se
 * generan aquí, sin io, y se ordenan con caja_raiz, claves_morton,
 * ordenar_por_clave y permutar, como lo hará ordenar() en la versión
 * secuencial. Reserva todos los arreglos; las velocidades empiezan en
 * cero y no se permutan (las pruebas que las usan las llenan después de
 * ordenar).
 */
#ifndef GRAVITREE_PRUEBAS_GENERADORES_H
#define GRAVITREE_PRUEBAS_GENERADORES_H

#include "gravitree/dominio.h"

#include <stdint.h>

uint64_t splitmix64(uint64_t *estado);
double uniforme01(uint64_t *estado);

Particulas particulas_crear(int n);
void particulas_liberar(Particulas *ps);

/* Caja, claves y orden Morton: deja ps listo para arbol_construir. */
void ordenar_particulas(Particulas *ps);

/* Uniformes en [0, 1)³, masa 1/N. */
Particulas generar_uniforme(int n, uint64_t semilla);

/* Esfera de Plummer de radio de escala a centrada en (c, c, c), masa 1/N. */
Particulas generar_plummer(int n, uint64_t semilla, double a, double c);

/*
 * n_unicas partículas en posiciones uniformes distintas y n_grupos grupos de
 * tam partículas con coordenadas idénticas. Masa 1/N.
 */
Particulas generar_repetidas(int n_unicas, int n_grupos, int tam,
                             uint64_t semilla);

/* Partículas dadas a mano; masas m (o 1 si m es NULL). */
Particulas desde_puntos(int n, const double (*p)[3], const double *m);

#endif /* GRAVITREE_PRUEBAS_GENERADORES_H */
