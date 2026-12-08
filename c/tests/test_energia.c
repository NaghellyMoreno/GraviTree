/*
 * test_energia.c: pruebas de cinetica, potencial_directa y potencial_bh.
 *
 * Conjuntos: uniforme (N = 2000, semilla 42), Plummer (a = 0,05, N = 2000)
 * y R2 (1000 únicas y 200 grupos de 5 repetidas), los mismos de
 * test_fuerzas. ε = 0,01 salvo que se diga otra cosa.
 */
#include "gravitree/arbol.h"
#include "gravitree/dominio.h"

#include "apoyo/generadores.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define EPS 0.01

static int fallas = 0;

static void revisar(const char *nombre, int condicion) {
  if (condicion) {
    printf("  ok    %s\n", nombre);
  } else {
    printf("  FALLA %s\n", nombre);
    fallas++;
  }
}

/* |a − b| / |b|; un NaN da infinito para que no pase ninguna cota. */
static double relativo(double a, double b) {
  double e = fabs(a - b) / fabs(b);
  return isnan(e) ? INFINITY : e;
}

typedef struct {
  const char *nombre;
  Particulas ps;
} Conjunto;

static Conjunto conjunto(int k) {
  Conjunto c;
  switch (k) {
  case 0:
    c.nombre = "uniforme";
    c.ps = generar_uniforme(2000, 42);
    break;
  case 1:
    c.nombre = "plummer";
    c.ps = generar_plummer(2000, 42, 0.05, 0.5);
    break;
  default:
    c.nombre = "R2";
    c.ps = generar_repetidas(1000, 200, 5, 43);
    break;
  }
  return c;
}

static Arbol *construir(const Particulas *ps) {
  Arbol *a = arbol_crear(ps->n);
  arbol_construir(a, ps);
  return a;
}

/* ---- P1: dos cuerpos de K2 ---- */

static void test_p1(void) {
  const double p[2][3] = {{-0.5, 0.0, 0.0}, {0.5, 0.0, 0.0}};
  const double m[2] = {0.5, 0.5};
  Particulas ps = desde_puntos(2, p, m);
  for (int k = 0; k < 2; k++)
    ps.vy[k] = ps.x[k] > 0.0 ? 0.5 : -0.5;

  revisar("P1: cinetica = 0,125 exacta", cinetica(&ps, 0, 2) == 0.125);
  revisar("P1: potencial_directa (ε = 0) = −0,25 exacta",
          potencial_directa(&ps, 0, 2, 0.0) == -0.25);
  double esperado = -0.25 / sqrt(1.0 + 1e-4);
  double e = relativo(potencial_directa(&ps, 0, 2, 0.01), esperado);
  char texto[120];
  snprintf(texto, sizeof texto,
           "P1: potencial_directa (ε = 0,01) = −0,25/√(1+1e-4) (error %.1e)",
           e);
  revisar(texto, e <= 1e-15);
  particulas_destruir(&ps);

  /* Dos partículas en el mismo punto: con ε = 0 no se suma (r = 0);
   * con ε > 0 el término es −m²/ε, finito. */
  const double q[2][3] = {{0.3, 0.3, 0.3}, {0.3, 0.3, 0.3}};
  ps = desde_puntos(2, q, m);
  Arbol *a = construir(&ps);
  revisar("P1: mismo punto, ε = 0: potencial_directa = potencial_bh = 0",
          potencial_directa(&ps, 0, 2, 0.0) == 0.0 &&
              potencial_bh(a, &ps, 0, 2, 0.5, 0.0) == 0.0);
  e = relativo(potencial_directa(&ps, 0, 2, 0.01), -0.25 / 0.01);
  revisar("P1: mismo punto, ε = 0,01: potencial = −m²/ε", e <= 1e-15);
  arbol_destruir(a);
  particulas_destruir(&ps);
}

/* ---- P2 y P3: potencial_bh contra potencial_directa ---- */

static void test_p2_p3(void) {
  printf("  P3: conjunto | W directa | W bh (θ = 0,5) | error relativo\n");
  for (int k = 0; k < 3; k++) {
    Conjunto c = conjunto(k);
    Particulas *ps = &c.ps;
    Arbol *a = construir(ps);
    double w_dir = potencial_directa(ps, 0, ps->n, EPS);
    double w0 = potencial_bh(a, ps, 0, ps->n, 0.0, EPS);
    double w5 = potencial_bh(a, ps, 0, ps->n, 0.5, EPS);
    double e0 = relativo(w0, w_dir), e5 = relativo(w5, w_dir);
    printf("        %-8s | %.10f | %.10f | %.2e\n", c.nombre, w_dir, w5, e5);
    char texto[120];
    snprintf(texto, sizeof texto,
             "P2: %s, θ = 0: potencial_bh = potencial_directa (error %.1e)",
             c.nombre, e0);
    revisar(texto, w_dir < 0.0 && e0 <= 1e-12);
    snprintf(texto, sizeof texto, "P3: %s, θ = 0,5: error relativo %.2e < 1e-2",
             c.nombre, e5);
    revisar(texto, e5 < 1e-2);
    arbol_destruir(a);
    particulas_destruir(ps);
  }
}

/* ---- P4: suma por rangos ---- */

static void test_p4(void) {
  Conjunto c = conjunto(0);
  Particulas *ps = &c.ps;
  int n = ps->n;
  uint64_t semilla = 7;
  for (int i = 0; i < n; i++) {
    ps->vx[i] = uniforme01(&semilla) - 0.5;
    ps->vy[i] = uniforme01(&semilla) - 0.5;
    ps->vz[i] = uniforme01(&semilla) - 0.5;
  }
  Arbol *a = construir(ps);
  double t = cinetica(ps, 0, n);
  double w = potencial_directa(ps, 0, n, EPS);
  double b = potencial_bh(a, ps, 0, n, 0.5, EPS);
  const int cortes[5] = {0, 1, n / 3, n - 1, n};
  double peor = 0.0;
  for (int q = 0; q < 5; q++) {
    int k = cortes[q];
    double et = relativo(cinetica(ps, 0, k) + cinetica(ps, k, n), t);
    double ew = relativo(
        potencial_directa(ps, 0, k, EPS) + potencial_directa(ps, k, n, EPS), w);
    double eb = relativo(potencial_bh(a, ps, 0, k, 0.5, EPS) +
                             potencial_bh(a, ps, k, n, 0.5, EPS),
                         b);
    peor = fmax(peor, fmax(et, fmax(ew, eb)));
  }
  char texto[140];
  snprintf(texto, sizeof texto,
           "P4: [0, k) + [k, N) = [0, N) en las tres funciones, k ∈ {0, 1, "
           "N/3, N−1, N} (error %.1e)",
           peor);
  revisar(texto, t > 0.0 && peor <= 1e-14);
  arbol_destruir(a);
  particulas_destruir(ps);
}

/* ---- P5: coherencia entre fuerza y potencial ---- */

/*
 * U_i = m_i·φ_i = 2·potencial_directa(ps, i, i+1, ε) reúne todos los pares
 * de i, así que la fuerza sobre i es −∂U_i/∂x_i = m_i·a_i. Se compara la
 * derivada centrada con h = 1e-6 en los tres ejes, relativa a m_i·|a_i|.
 */
static void test_p5(void) {
  Particulas ps = generar_uniforme(20, 11);
  int n = ps.n;
  acc_directa(&ps, 0, n, EPS);
  const double h = 1e-6;
  double peor = 0.0;
  for (int i = 0; i < n; i++) {
    double *coord[3] = {ps.x, ps.y, ps.z};
    double fuerza[3] = {ps.m[i] * ps.ax[i], ps.m[i] * ps.ay[i],
                        ps.m[i] * ps.az[i]};
    double norma = sqrt(fuerza[0] * fuerza[0] + fuerza[1] * fuerza[1] +
                        fuerza[2] * fuerza[2]);
    for (int c = 0; c < 3; c++) {
      double original = coord[c][i];
      coord[c][i] = original + h;
      double u_mas = 2.0 * potencial_directa(&ps, i, i + 1, EPS);
      coord[c][i] = original - h;
      double u_menos = 2.0 * potencial_directa(&ps, i, i + 1, EPS);
      coord[c][i] = original;
      double derivada = (u_mas - u_menos) / (2.0 * h);
      double e = fabs(-derivada - fuerza[c]) / norma;
      if (!(e <= peor))
        peor = e;
    }
  }
  char texto[140];
  snprintf(texto, sizeof texto,
           "P5: −∂(m_i·φ_i)/∂x_i = m_i·a_i de acc_directa, N = 20, ε = 0,01 "
           "(error %.1e)",
           peor);
  revisar(texto, peor <= 1e-6);
  particulas_destruir(&ps);
}

int main(void) {
  printf("test_energia\n");
  test_p1();
  test_p2_p3();
  test_p4();
  test_p5();
  if (fallas > 0) {
    printf("test_energia: %d fallas\n", fallas);
    return 1;
  }
  printf("test_energia: todo bien\n");
  return 0;
}
