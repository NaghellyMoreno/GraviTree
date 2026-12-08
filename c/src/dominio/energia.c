/*
 * energia.c: energía cinética y potencial, por rangos.
 *
 * Capa 1 (dominio): sin E/S ni paralelismo. Ver docs/ALGORITMO.md,
 * `energia`.
 *
 * Coherencia con fuerzas: el potencial de la masa m a distancia r es
 * −m/√(r² + ε²), y su gradiente es exactamente la aceleración
 * m·d/(r² + ε²)^(3/2) del núcleo de fuerzas.c. Por eso se usa el mismo ε,
 * se salta j == i (sin autoenergía) y, si r² + ε² == 0 (ε = 0 y dos
 * partículas en el mismo punto), el término no se suma, igual que la
 * fuerza. Así la energía que se reporta es la que el integrador conserva.
 *
 * Todas las funciones devuelven la suma parcial de [desde, hasta); quien
 * llama suma los rangos.
 */
#include "gravitree/arbol.h"
#include "gravitree/dominio.h"

#include <math.h>

/* Resta a *phi el potencial −m/√(r² + ε²) de la masa m en p sobre x_i. */
static inline void potencial_nucleo(double m, double px, double py, double pz,
                                    double xi, double yi, double zi,
                                    double eps2, double *phi) {
  double dx = px - xi, dy = py - yi, dz = pz - zi;
  double s = dx * dx + dy * dy + dz * dz + eps2;
  if (s == 0.0)
    return;
  *phi -= m / sqrt(s);
}

double cinetica(const Particulas *ps, int desde, int hasta) {
  double suma = 0.0;
  for (int i = desde; i < hasta; i++) {
    double v2 =
        ps->vx[i] * ps->vx[i] + ps->vy[i] * ps->vy[i] + ps->vz[i] * ps->vz[i];
    suma += ps->m[i] * v2;
  }
  return 0.5 * suma;
}

/*
 * Cada i de [desde, hasta) suma sobre TODOS los j != i, no solo j > i. Así
 * cada par se cuenta dos veces (de ahí el ½) y el costo es el doble, pero
 * cada i es independiente: el trabajo se reparte por rangos de i sin
 * carreras ni desbalance (con j > i, las primeras i harían casi todo).
 */
double potencial_directa(const Particulas *ps, int desde, int hasta,
                         double eps) {
  double eps2 = eps * eps;
  double suma = 0.0;
  for (int i = desde; i < hasta; i++) {
    double xi = ps->x[i], yi = ps->y[i], zi = ps->z[i];
    double phi = 0.0;
    for (int j = 0; j < ps->n; j++) {
      if (j == i)
        continue;
      potencial_nucleo(ps->m[j], ps->x[j], ps->y[j], ps->z[j], xi, yi, zi, eps2,
                       &phi);
    }
    suma += ps->m[i] * phi;
  }
  return 0.5 * suma;
}

/*
 * φ_i por el mismo recorrido sin pila que acc_particula: monopolo si
 * celda_aceptable, partícula por partícula en las hojas (saltando j == i)
 * y, si no, bajar al primer hijo. Con θ = 0 las hojas se visitan en orden
 * de inicio, el mismo orden de j que potencial_directa: φ_i coincide bit a
 * bit.
 */
static double phi_particula(const Arbol *a, const Particulas *ps, int i,
                            double theta, double eps2) {
  double xi = ps->x[i], yi = ps->y[i], zi = ps->z[i];
  double phi = 0.0;
  int n = 0;
  while (n != -1) {
    if (celda_aceptable(a, ps, n, i, theta)) {
      potencial_nucleo(a->masa[n], a->cm_x[n], a->cm_y[n], a->cm_z[n], xi, yi,
                       zi, eps2, &phi);
      n = a->siguiente[n];
    } else if (a->primer_hijo[n] == -1) {
      int fin = a->inicio[n] + a->cuenta[n];
      for (int j = a->inicio[n]; j < fin; j++) {
        if (j == i)
          continue;
        potencial_nucleo(ps->m[j], ps->x[j], ps->y[j], ps->z[j], xi, yi, zi,
                         eps2, &phi);
      }
      n = a->siguiente[n];
    } else {
      n = a->primer_hijo[n];
    }
  }
  return phi;
}

double potencial_bh(const Arbol *a, const Particulas *ps, int desde, int hasta,
                    double theta, double eps) {
  double eps2 = eps * eps;
  double suma = 0.0;
  for (int i = desde; i < hasta; i++)
    suma += ps->m[i] * phi_particula(a, ps, i, theta, eps2);
  return 0.5 * suma;
}
