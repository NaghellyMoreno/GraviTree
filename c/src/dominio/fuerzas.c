/*
 * fuerzas.c: aceleraciones por recorrido del árbol sin pila y por suma
 * directa.
 *
 * Capa 1 (dominio): sin E/S ni paralelismo. Ver docs/ALGORITMO.md, `fuerzas`.
 *
 * Todo índice (i, j, inicio) es del arreglo ordenado por Morton. Las
 * aceleraciones quedan en ese orden; volver al orden del archivo con perm
 * le toca a io.
 */
#include "gravitree/arbol.h"
#include "gravitree/dominio.h"

#include <math.h>
#include <stddef.h>

/*
 * Suma a acc la aceleración que la masa m en (px, py, pz) ejerce sobre el
 * punto (xi, yi, zi): m·d / (|d|² + ε²)^(3/2), con d = p − x_i y G = 1.
 * El mismo núcleo, con suavizado, para partículas y monopolos de celda.
 *
 * Con s = |d|² + ε², (s)^(3/2) = s·√s: una raíz y una división, sin pow.
 * Si s == 0 (ε = 0 y dos partículas en el mismo punto) la fuerza no está
 * definida y d = 0: no se suma nada, en vez de 0·∞ = NaN. Con ε > 0 el
 * término ya es 0 porque d = 0.
 */
static inline void nucleo(double m, double px, double py, double pz, double xi,
                          double yi, double zi, double eps2, double acc[3]) {
  double dx = px - xi, dy = py - yi, dz = pz - zi;
  double s = dx * dx + dy * dy + dz * dz + eps2;
  if (s == 0.0)
    return;
  double f = m / (s * sqrt(s));
  acc[0] += f * dx;
  acc[1] += f * dy;
  acc[2] += f * dz;
}

/*
 * Criterio de apertura.
 *
 * 1. Celda propia: si la celda contiene a i, se abre siempre. Dentro de su
 *    celda, i puede estar hasta a lado·√3 del cm; con θ > 1/√3 el criterio
 *    de abajo podría aceptarla e i se atraería a sí misma.
 * 2. lado² < θ²·r², con r la distancia de i al centro de MASA de la celda,
 *    no al centro geométrico: así lo fija el enunciado. Se compara al
 *    cuadrado, sin raíz. Con θ = 0 nunca se cumple (lado > 0).
 *
 * Limitación conocida (Salmon y Warren, 1994): si el cm está cerca de una
 * esquina de la celda, una partícula puede estar cerca de la masa de la
 * celda y aun así aceptarla, y el error no queda acotado. No se corrige:
 * el criterio es el del enunciado.
 */
int celda_aceptable(const Arbol *a, const Particulas *ps, int nodo, int i,
                    double theta) {
  int ini = a->inicio[nodo];
  if (ini <= i && i < ini + a->cuenta[nodo])
    return 0;
  double dx = a->cm_x[nodo] - ps->x[i];
  double dy = a->cm_y[nodo] - ps->y[i];
  double dz = a->cm_z[nodo] - ps->z[i];
  double lado = a->lado[nodo];
  return lado * lado < theta * theta * (dx * dx + dy * dy + dz * dz);
}

/*
 * Recorrido sin pila: siguiente[n] es el primer nodo que no desciende de
 * n, así que aceptar una celda (o terminar una hoja) es saltar a
 * siguiente[n], y abrirla es bajar a primer_hijo[n]. Termina en −1.
 *
 * Una hoja no aceptada se suma partícula por partícula: cubre igual las
 * hojas de una partícula y las de varias del nivel 21. Con θ = 0 no se
 * acepta ninguna celda, se llega a todas las hojas y se suma cada j != i
 * una vez: N − 1 interacciones. Las hojas se visitan en orden de inicio,
 * el mismo orden de j que acc_directa.
 */
void acc_particula(const Arbol *a, const Particulas *ps, int i, double theta,
                   double eps, double acc[3], int *interacciones) {
  double xi = ps->x[i], yi = ps->y[i], zi = ps->z[i];
  double eps2 = eps * eps;
  double suma[3] = {0.0, 0.0, 0.0};
  int cuenta = 0;
  int n = 0;
  while (n != -1) {
    if (celda_aceptable(a, ps, n, i, theta)) {
      nucleo(a->masa[n], a->cm_x[n], a->cm_y[n], a->cm_z[n], xi, yi, zi, eps2,
             suma);
      cuenta++;
      n = a->siguiente[n];
    } else if (a->primer_hijo[n] == -1) {
      int fin = a->inicio[n] + a->cuenta[n];
      for (int j = a->inicio[n]; j < fin; j++) {
        if (j == i)
          continue;
        nucleo(ps->m[j], ps->x[j], ps->y[j], ps->z[j], xi, yi, zi, eps2, suma);
        cuenta++;
      }
      n = a->siguiente[n];
    } else {
      n = a->primer_hijo[n];
    }
  }
  acc[0] = suma[0];
  acc[1] = suma[1];
  acc[2] = suma[2];
  if (interacciones != NULL)
    *interacciones = cuenta;
}

/* Cada iteración lee el árbol y ps y escribe solo su i: los hilos pueden
 * repartirse subrangos (schedule dynamic) sin carreras. */
void acc_rango(const Arbol *a, Particulas *ps, int desde, int hasta,
               double theta, double eps, int *interacciones) {
  for (int i = desde; i < hasta; i++) {
    double acc[3];
    acc_particula(a, ps, i, theta, eps, acc,
                  interacciones != NULL ? &interacciones[i] : NULL);
    ps->ax[i] = acc[0];
    ps->ay[i] = acc[1];
    ps->az[i] = acc[2];
  }
}

void acc_indices(const Arbol *a, Particulas *ps, const int *indices, int desde,
                 int hasta, double theta, double eps, int *interacciones) {
  for (int k = desde; k < hasta; k++) {
    int i = indices[k];
    double acc[3];
    acc_particula(a, ps, i, theta, eps, acc,
                  interacciones != NULL ? &interacciones[i] : NULL);
    ps->ax[i] = acc[0];
    ps->ay[i] = acc[1];
    ps->az[i] = acc[2];
  }
}

void acc_directa(Particulas *ps, int desde, int hasta, double eps) {
  double eps2 = eps * eps;
  for (int i = desde; i < hasta; i++) {
    double xi = ps->x[i], yi = ps->y[i], zi = ps->z[i];
    double suma[3] = {0.0, 0.0, 0.0};
    for (int j = 0; j < ps->n; j++) {
      if (j == i)
        continue;
      nucleo(ps->m[j], ps->x[j], ps->y[j], ps->z[j], xi, yi, zi, eps2, suma);
    }
    ps->ax[i] = suma[0];
    ps->ay[i] = suma[1];
    ps->az[i] = suma[2];
  }
}
