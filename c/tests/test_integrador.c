/*
 * test_integrador.c: pruebas de kick y drift.
 *
 * Las pruebas de la física usan dos cuerpos en órbita circular porque
 * tienen solución exacta: la posición tras un periodo y la energía se
 * conocen sin una referencia numérica. El bucle kick–drift–kick se escribe
 * aquí, como lo hará simulacion; el integrador solo da las medias etapas.
 */
#include "gravitree/dominio.h"

#include "apoyo/generadores.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const double PI = 3.14159265358979323846;

static int fallas = 0;

static void revisar(const char *nombre, int condicion) {
  if (condicion) {
    printf("  ok    %s\n", nombre);
  } else {
    printf("  FALLA %s\n", nombre);
    fallas++;
  }
}

/* ---- K1: valores a mano ---- */

static void test_k1(void) {
  const double p[5][3] = {{0.1, 0.2, 0.3},
                          {0.4, 0.5, 0.6},
                          {0.7, 0.8, 0.9},
                          {0.2, 0.9, 0.4},
                          {0.6, 0.1, 0.8}};
  Particulas ps = desde_puntos(5, p, NULL);
  /* Enteros y potencias de 2: los resultados esperados son exactos. */
  double x0[5], v0[5];
  for (int k = 0; k < 5; k++) {
    ps.x[k] = ps.y[k] = ps.z[k] = 10.0 * k;
    ps.vx[k] = ps.vy[k] = ps.vz[k] = k + 1.0;
    ps.ax[k] = ps.ay[k] = ps.az[k] = 2.0 * k + 1.0;
    x0[k] = ps.x[k];
    v0[k] = ps.vx[k];
  }

  kick(&ps, 0.25, 1, 4);
  int bien = 1;
  for (int k = 0; k < 5; k++) {
    double esperado =
        (k >= 1 && k < 4) ? v0[k] + (2.0 * k + 1.0) * 0.25 : v0[k];
    bien &=
        ps.vx[k] == esperado && ps.vy[k] == esperado && ps.vz[k] == esperado;
    bien &= ps.x[k] == x0[k]; /* kick no toca posiciones */
  }
  revisar("K1: kick(dt_medio = 0,25) en [1, 4); fuera del rango no cambia",
          bien);

  double v1[5];
  for (int k = 0; k < 5; k++)
    v1[k] = ps.vx[k];
  drift(&ps, 0.5, 2, 5);
  bien = 1;
  for (int k = 0; k < 5; k++) {
    double esperado = k >= 2 ? x0[k] + v1[k] * 0.5 : x0[k];
    bien &= ps.x[k] == esperado && ps.y[k] == esperado && ps.z[k] == esperado;
    bien &= ps.vx[k] == v1[k]; /* drift no toca velocidades */
  }
  revisar("K1: drift(dt = 0,5) en [2, 5); fuera del rango no cambia", bien);

  /* Rango vacío: nada cambia. */
  double copia[5];
  memcpy(copia, ps.x, sizeof copia);
  kick(&ps, 1.0, 3, 3);
  drift(&ps, 1.0, 3, 3);
  revisar("K1: rango vacío no cambia nada",
          memcmp(copia, ps.x, sizeof copia) == 0);
  particulas_liberar(&ps);
}

/* ---- K2 y K3: dos cuerpos en órbita circular ---- */

/*
 * m = 0,5 cada uno, separación 1, ε = 0. Cada cuerpo gira a radio 0,5 del
 * centro de masa: m·v²/0,5 = m·m/1² da v = 0,5, ω = 1 y T = 2π.
 * E₀ = 2·½·0,5·0,25 − 0,5·0,5/1 = −0,125.
 */
static Particulas dos_cuerpos(void) {
  const double p[2][3] = {{-0.5, 0.0, 0.0}, {0.5, 0.0, 0.0}};
  const double m[2] = {0.5, 0.5};
  Particulas ps = desde_puntos(2, p, m);
  for (int k = 0; k < 2; k++) {
    ps.vx[k] = ps.vz[k] = 0.0;
    ps.vy[k] = ps.x[k] > 0.0 ? 0.5 : -0.5;
  }
  acc_directa(&ps, 0, 2, 0.0); /* aceleraciones del paso 0 */
  return ps;
}

/* Energía de dos cuerpos a mano, para no depender del módulo energia. */
static double energia_dos(const Particulas *ps) {
  double k = 0.0;
  for (int i = 0; i < 2; i++)
    k +=
        0.5 * ps->m[i] *
        (ps->vx[i] * ps->vx[i] + ps->vy[i] * ps->vy[i] + ps->vz[i] * ps->vz[i]);
  double dx = ps->x[1] - ps->x[0], dy = ps->y[1] - ps->y[0],
         dz = ps->z[1] - ps->z[0];
  return k - ps->m[0] * ps->m[1] / sqrt(dx * dx + dy * dy + dz * dz);
}

/* Un paso kick–drift–kick, como lo hará simulacion. */
static void paso(Particulas *ps, double dt) {
  kick(ps, dt / 2.0, 0, ps->n);
  drift(ps, dt, 0, ps->n);
  acc_directa(ps, 0, ps->n, 0.0);
  kick(ps, dt / 2.0, 0, ps->n);
}

/*
 * Integra una órbita con dt cercano a dt_nominal. El número de pasos es
 * round(2π/dt_nominal) y dt = 2π/pasos: así el tiempo final es T exacto y
 * el error de posición mide solo al integrador, no el truncamiento de T.
 * Devuelve el error de posición; en *max_de deja el máximo de |ΔE/E₀| y en
 * *max_dist la mayor distancia a la posición inicial, que debe llegar al
 * diámetro 1 a media órbita: si nada se mueve, el error también sería 0.
 */
static double distancia(const Particulas *ps, int k, double x, double y,
                        double z) {
  double dx = ps->x[k] - x, dy = ps->y[k] - y, dz = ps->z[k] - z;
  return sqrt(dx * dx + dy * dy + dz * dz);
}

static double orbita(double dt_nominal, double *max_de, double *max_dist) {
  Particulas ps = dos_cuerpos();
  double x0[2] = {ps.x[0], ps.x[1]}, y0[2] = {ps.y[0], ps.y[1]},
         z0[2] = {ps.z[0], ps.z[1]};
  double e0 = energia_dos(&ps);
  long pasos = lround(2.0 * PI / dt_nominal);
  double dt = 2.0 * PI / (double)pasos;
  double peor_de = fabs(e0 + 0.125) / 0.125; /* E₀ = −0,125 */
  double lejos = 0.0;
  for (long s = 0; s < pasos; s++) {
    paso(&ps, dt);
    double de = fabs((energia_dos(&ps) - e0) / e0);
    if (!(de <= peor_de)) /* también guarda un NaN */
      peor_de = de;
    lejos = fmax(lejos, distancia(&ps, 0, x0[0], y0[0], z0[0]));
  }
  double error = 0.0;
  for (int k = 0; k < 2; k++) {
    double e = distancia(&ps, k, x0[k], y0[k], z0[k]);
    if (!(e <= error))
      error = e;
  }
  *max_de = peor_de;
  *max_dist = lejos;
  particulas_liberar(&ps);
  return error;
}

static void test_k2(void) {
  const double dts[3] = {0.002, 0.001, 0.0005};
  double err[3], de[3], lejos[3];
  printf("  K2: dt nominal | pasos | error de posición | máx |ΔE/E₀|\n");
  for (int k = 0; k < 3; k++) {
    err[k] = orbita(dts[k], &de[k], &lejos[k]);
    printf("        %-8g | %5ld | %.3e         | %.3e\n", dts[k],
           lround(2.0 * PI / dts[k]), err[k], de[k]);
  }
  char texto[120];
  snprintf(texto, sizeof texto,
           "K2: dt = 0,001, recorre la órbita (distancia máxima %.6f ≈ 1)",
           lejos[1]);
  revisar(texto, fabs(lejos[1] - 1.0) < 1e-5);
  snprintf(texto, sizeof texto,
           "K2: dt = 0,001, vuelve a la posición inicial (error %.2e < 1e-5)",
           err[1]);
  revisar(texto, err[1] < 1e-5);
  snprintf(texto, sizeof texto, "K2: dt = 0,001, máx |ΔE/E₀| = %.2e < 1e-8",
           de[1]);
  revisar(texto, de[1] < 1e-8);
  double razon = err[0] / err[1];
  snprintf(texto, sizeof texto,
           "K2: segundo orden, error(0,002)/error(0,001) = %.3f ≈ 4", razon);
  revisar(texto, razon > 3.5 && razon < 4.5);
}

static void test_k3(void) {
  Particulas ps = dos_cuerpos();
  double ini[12];
  double *campos[6] = {ps.x, ps.y, ps.z, ps.vx, ps.vy, ps.vz};
  for (int c = 0; c < 6; c++)
    for (int k = 0; k < 2; k++)
      ini[2 * c + k] = campos[c][k];
  for (int s = 0; s < 1000; s++)
    paso(&ps, 0.001);
  /* t = 1: cada cuerpo giró 1 rad y está a 2·0,5·sen(0,5) ≈ 0,48 */
  double ida = fabs(ps.x[0] - ini[0]) + fabs(ps.y[0] - ini[2]);
  revisar("K3: tras 1000 pasos con dt el estado cambió", ida > 0.1);
  for (int s = 0; s < 1000; s++)
    paso(&ps, -0.001);
  double peor = 0.0;
  for (int c = 0; c < 6; c++)
    for (int k = 0; k < 2; k++) {
      double e = fabs(campos[c][k] - ini[2 * c + k]);
      if (!(e <= peor))
        peor = e;
    }
  char texto[120];
  snprintf(texto, sizeof texto,
           "K3: 1000 pasos con dt y 1000 con −dt regresan (error %.2e ≤ "
           "1e-12)",
           peor);
  revisar(texto, peor <= 1e-12);
  particulas_liberar(&ps);
}

int main(void) {
  printf("test_integrador\n");
  test_k1();
  test_k2();
  test_k3();
  if (fallas > 0) {
    printf("test_integrador: %d fallas\n", fallas);
    return 1;
  }
  printf("test_integrador: todo bien\n");
  return 0;
}
