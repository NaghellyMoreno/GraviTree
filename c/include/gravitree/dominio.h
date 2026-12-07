/*
 * dominio.h: tipos del dominio de GraviTree.
 *
 * Capa 1 (dominio): sin E/S ni paralelismo. Este archivo no incluye nada
 * de aplicacion, adaptadores ni versiones.
 *
 * Índices y punteros:
 *  - Las funciones del dominio reciben las partículas como parámetro
 *    (const Particulas *ps). Arbol NO guarda punteros a las partículas.
 *  - i, inicio y cuenta son índices del arreglo ORDENADO POR MORTON, el
 *    orden que deja ordenar(). perm traduce al orden original del archivo:
 *    la partícula en la posición k es la fila perm[k] del archivo.
 *
 * Ver docs/ARQUITECTURA.md («Qué guarda Particulas») y docs/ALGORITMO.md.
 */
#ifndef GRAVITREE_DOMINIO_H
#define GRAVITREE_DOMINIO_H

#include <stdint.h>

/* Cubo raíz del octree: esquina mínima y lado. */
typedef struct {
  double min_x, min_y, min_z;
  double lado;
} Caja;

/*
 * Partículas como estructura de arreglos: un arreglo de n elementos por
 * componente. Todos los arreglos están en orden Morton después de ordenar().
 */
typedef struct {
  int n;                /* número de partículas (en MPI, las locales) */
  double *x, *y, *z;    /* posición */
  double *vx, *vy, *vz; /* velocidad */
  double *ax, *ay, *az; /* aceleración */
  double *m;            /* masa */
  uint64_t *claves;     /* Morton de 63 bits, ordenadas; las escribe ordenar */
  /* perm[k] = índice original de la posición k; la escribe ordenar */
  int *perm;
  /* cubo raíz de este paso; lo escribe ordenar */
  Caja caja;
} Particulas;

/* Se define en arbol.h; aquí solo se declara para poder usar punteros. */
typedef struct Arbol Arbol;

/* ---- caja.c ---- */

/*
 * Cubo mínimo que contiene a las ps->n partículas: esquina en el mínimo de
 * cada eje y lado igual a la mayor extensión, con un margen relativo de
 * 1e-12 para que el máximo quede adentro pese al redondeo. Si todas las
 * partículas coinciden (extensión 0), el lado es 1. Requiere ps->n >= 1.
 */
Caja caja_raiz(const Particulas *ps);

/* ---- morton.c ---- */

#define MORTON_BITS 21 /* bits por eje; la clave usa 3 * 21 = 63 bits */

/* Separa los 21 bits bajos de v dejando dos ceros entre cada uno. */
uint64_t expandir_bits(uint32_t v);

/*
 * claves[i] = clave Morton de la partícula i, para i en [desde, hasta).
 * Bit 3k = bit k de x, bit 3k+1 = bit k de y, bit 3k+2 = bit k de z.
 */
void claves_morton(const Particulas *ps, Caja caja, int desde, int hasta,
                   uint64_t *claves);

/* ---- scan.c ---- */

/*
 * Suma prefija INCLUSIVA local de [desde, hasta):
 * salida[k] = entrada[desde] + ... + entrada[k]. Devuelve el total del
 * bloque (0 si está vacío). entrada y salida pueden ser el mismo arreglo.
 */
double scan_bloque(const double *entrada, double *salida, int desde, int hasta);

/* Le suma base a salida[k] para k en [desde, hasta). */
void scan_desplazar(double *salida, int desde, int hasta, double base);

/* ---- orden.c ---- */

/*
 * perm[k] = índice de la k-ésima clave más pequeña, con qsort. Con claves
 * iguales gana el índice menor (orden estable). Solo la versión secuencial.
 */
void ordenar_por_clave(const uint64_t *claves, int n, int *perm);

#define RADIX_BITS 8                    /* bits por pasada */
#define RADIX_DIGITOS (1 << RADIX_BITS) /* 256 valores de dígito */
#define RADIX_PASADAS 8                 /* 8 pasadas x 8 bits = 64 bits */

/*
 * hist[d] = cuántas claves de [desde, hasta) tienen el dígito
 * (clave >> desplazamiento) & 0xFF igual a d. Pone hist en cero primero.
 */
void radix_histograma(const uint64_t *claves, int desplazamiento, int desde,
                      int hasta, int hist[RADIX_DIGITOS]);

/*
 * Copia cada elemento k de [desde, hasta) a la posición inicio_dig[d] de
 * claves_dest y perm_dest, con d su dígito, y avanza inicio_dig[d]. Recorre
 * el trozo en orden: la pasada es estable. inicio_dig queda modificado.
 */
void radix_dispersar(const uint64_t *claves, const int *perm,
                     int desplazamiento, int desde, int hasta,
                     int inicio_dig[RADIX_DIGITOS], uint64_t *claves_dest,
                     int *perm_dest);

/* destino[k] = origen[perm[k]] para k en [desde, hasta). */
void permutar(const double *origen, const int *perm, int desde, int hasta,
              double *destino);

#endif /* GRAVITREE_DOMINIO_H */
