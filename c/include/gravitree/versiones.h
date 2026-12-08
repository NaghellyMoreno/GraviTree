/*
 * versiones.h: los Motor que entrega cada versión de C.
 *
 * Capa 4 (versiones). Lo incluyen main y las pruebas; aplicacion no, porque
 * nunca nombra una versión concreta.
 */
#ifndef GRAVITREE_VERSIONES_H
#define GRAVITREE_VERSIONES_H

#include "gravitree/motor.h"

/* c/src/versiones/secuencial.c */
extern const Motor motor_secuencial;

/* c/src/versiones/v3_openmp.c (se compila con $(OMPCC) -fopenmp) */
extern const Motor motor_openmp;

/* c/src/versiones/v4_pthreads.c (se compila con $(CC) -pthread) */
extern const Motor motor_pthreads;

#endif /* GRAVITREE_VERSIONES_H */
