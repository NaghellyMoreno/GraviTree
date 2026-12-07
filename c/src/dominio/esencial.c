/*
 * esencial.c: árbol esencial (LET) para la caja de un proceso remoto.
 *
 * Capa 1 (dominio): sin E/S, sin MPI y sin paralelismo. Solo decide qué
 * celdas y hojas del árbol local se envían; enviarlas le toca a la versión.
 * Ver docs/ALGORITMO.md, `esencial`.
 *
 * Por qué basta la caja: sea d = distancia_a_caja(cm, caja). Para toda
 * partícula p de la caja, |p − cm| >= d, así que si lado² < θ²·d², también
 * lado² < θ²·|p − cm|²: cada partícula remota habría aceptado esa celda.
 * Si la caja se solapa con la celda (o contiene su cm), d = 0, nunca se
 * acepta y se baja de nivel: no hace falta una regla de solapamiento. Y las
 * partículas remotas nunca están en las celdas locales, así que la regla
 * de la celda propia de celda_aceptable no aplica aquí.
 *
 * La LET es conservadora: una partícula remota puede aceptar una celda que
 * la caja entera no acepta, y entonces recibe los hijos. Las fuerzas
 * quedan iguales o más precisas que con el árbol global, pero no idénticas
 * bit a bit.
 */
#include "gravitree/arbol.h"
#include "gravitree/dominio.h"

#include <math.h>

void caja_ajustada(const Particulas *ps, int desde, int hasta, CajaEjes *caja) {
  CajaEjes c = {ps->x[desde], ps->y[desde], ps->z[desde],
                ps->x[desde], ps->y[desde], ps->z[desde]};
  for (int i = desde + 1; i < hasta; i++) {
    c.min_x = fmin(c.min_x, ps->x[i]);
    c.min_y = fmin(c.min_y, ps->y[i]);
    c.min_z = fmin(c.min_z, ps->z[i]);
    c.max_x = fmax(c.max_x, ps->x[i]);
    c.max_y = fmax(c.max_y, ps->y[i]);
    c.max_z = fmax(c.max_z, ps->z[i]);
  }
  /* Sin margen: es una cota para distancias, no un cubo para Morton. */
  *caja = c;
}

/* Cuánto se sale p del intervalo [min, max]: max(min − p, 0, p − max). */
static double exceso(double p, double min, double max) {
  return fmax(fmax(min - p, 0.0), p - max);
}

/* Distancia al cuadrado: el criterio compara cuadrados, sin raíz. */
static double distancia2(double x, double y, double z, CajaEjes c) {
  double dx = exceso(x, c.min_x, c.max_x);
  double dy = exceso(y, c.min_y, c.max_y);
  double dz = exceso(z, c.min_z, c.max_z);
  return dx * dx + dy * dy + dz * dz;
}

double distancia_a_caja(double x, double y, double z, CajaEjes caja) {
  return sqrt(distancia2(x, y, z, caja));
}

/*
 * El mismo recorrido sin pila que acc_particula, con la caja en vez de una
 * partícula: aceptar o terminar una hoja salta a siguiente[n], abrir baja
 * a primer_hijo[n]. Las dos listas reparten los tramos del árbol: cubren
 * [0, N_local) exactamente una vez. Con θ = 0 no se acepta nada y llegan
 * todas las hojas.
 *
 * Se cuenta siempre y se escribe solo mientras quede espacio: así la misma
 * función sirve para la pasada que cuenta (cap = 0, punteros NULL) y para
 * la que escribe, sin reservar memoria en el dominio.
 */
void celdas_para_caja(const Arbol *a, CajaEjes caja, double theta, int *celdas,
                      int cap_celdas, int *n_celdas, int *hojas, int cap_hojas,
                      int *n_hojas) {
  int nc = 0, nh = 0;
  double theta2 = theta * theta;
  int n = 0;
  while (n != -1) {
    double lado = a->lado[n];
    double d2 = distancia2(a->cm_x[n], a->cm_y[n], a->cm_z[n], caja);
    if (lado * lado < theta2 * d2) {
      if (nc < cap_celdas)
        celdas[nc] = n;
      nc++;
      n = a->siguiente[n];
    } else if (a->primer_hijo[n] == -1) {
      if (nh < cap_hojas)
        hojas[nh] = n;
      nh++;
      n = a->siguiente[n];
    } else {
      n = a->primer_hijo[n];
    }
  }
  *n_celdas = nc;
  *n_hojas = nh;
}
