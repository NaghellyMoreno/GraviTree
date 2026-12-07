/*
 * morton.c: claves Morton (curva Z) de 63 bits, 21 por eje.
 *
 * Capa 1 (dominio): sin E/S ni paralelismo. Ver docs/ALGORITMO.md, `morton`.
 */
#include "gravitree/dominio.h"

/*
 * Bit b de v pasa al bit 3b del resultado, para b = 0..20:
 *   v = ...b2 b1 b0  ->  ...b2 0 0 b1 0 0 b0
 * Los bits de v por encima del 21 se ignoran.
 */
uint64_t expandir_bits(uint32_t v) {
  uint64_t r = 0;
  for (int b = 0; b < MORTON_BITS; b++) {
    uint64_t bit = (v >> b) & 1u;
    r |= bit << (3 * b);
  }
  return r;
}

/*
 * Coordenada entera de 21 bits de un valor dentro de [min, min + lado]:
 * el cubo se divide en 2^21 celdas por eje. El borde superior (t == 2^21)
 * y cualquier redondeo se recortan a la última celda.
 */
static uint32_t coordenada_entera(double valor, double min, double lado) {
  const double celdas = (double)(1u << MORTON_BITS); /* 2^21 */
  double t = (valor - min) / lado * celdas;
  if (t < 0.0)
    return 0;
  if (t >= celdas)
    return (1u << MORTON_BITS) - 1;
  return (uint32_t)t;
}

void claves_morton(const Particulas *ps, Caja caja, int desde, int hasta,
                   uint64_t *claves) {
  for (int i = desde; i < hasta; i++) {
    uint32_t ix = coordenada_entera(ps->x[i], caja.min_x, caja.lado);
    uint32_t iy = coordenada_entera(ps->y[i], caja.min_y, caja.lado);
    uint32_t iz = coordenada_entera(ps->z[i], caja.min_z, caja.lado);
    /* x en los bits 0, 3, 6...; y en 1, 4, 7...; z en 2, 5, 8... */
    claves[i] =
        expandir_bits(ix) | (expandir_bits(iy) << 1) | (expandir_bits(iz) << 2);
  }
}
