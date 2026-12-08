/*
 * test_fuerzas.c: pruebas de celda_aceptable, acc_particula, acc_rango,
 * acc_indices y acc_directa.
 *
 * Conjuntos: uniforme (N = 2000, semilla 42), Plummer (a = 0,05, N = 2000)
 * y R2 (1000 únicas y 200 grupos de 5 repetidas). ε = 0,01 salvo que se
 * diga otra cosa. El error por partícula es |a_bh − a_dir| / |a_dir|. F8
 * usa además el golden, leído con io y ordenado como los generadores.
 */
#include "gravitree/arbol.h"
#include "gravitree/dominio.h"
#include "gravitree/io.h"

#include "apoyo/estadistica.h"
#include "apoyo/generadores.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define EPS 0.01
#define RUTA_GOLDEN "tests/golden/ic_2000.txt"

static int fallas = 0;

static void revisar(const char *nombre, int condicion) {
  if (condicion) {
    printf("  ok    %s\n", nombre);
  } else {
    printf("  FALLA %s\n", nombre);
    fallas++;
  }
}

/* ---- utilidades ---- */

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

static int todas_finitas(const Particulas *ps) {
  for (int i = 0; i < ps->n; i++) {
    if (!isfinite(ps->ax[i]) || !isfinite(ps->ay[i]) || !isfinite(ps->az[i]))
      return 0;
  }
  return 1;
}

/* ---- F1: dos partículas ---- */

static void test_f1(void) {
  /* d = (1, 2, 2), |d| = 3: los números son exactos */
  const double p[2][3] = {{0.0, 0.0, 0.0}, {1.0, 2.0, 2.0}};
  const double m[2] = {1.0, 2.0};
  const double d[3] = {1.0, 2.0, 2.0};
  const double epsilones[2] = {0.0, 0.01};
  for (int e = 0; e < 2; e++) {
    double eps = epsilones[e];
    Particulas ps = desde_puntos(2, p, m);
    Arbol *a = construir(&ps);
    acc_rango(a, &ps, 0, 2, 0.5, eps, NULL);
    /* k0 y k1: posiciones Morton de las filas 0 y 1 */
    int k0 = ps.perm[0] == 0 ? 0 : 1, k1 = 1 - k0;
    double f = 1.0 / pow(9.0 + eps * eps, 1.5);
    double peor = 0.0, momento = 0.0, escala = 0.0;
    for (int c = 0; c < 3; c++) {
      double a0 = c == 0 ? ps.ax[k0] : c == 1 ? ps.ay[k0] : ps.az[k0];
      double a1 = c == 0 ? ps.ax[k1] : c == 1 ? ps.ay[k1] : ps.az[k1];
      double e0 = m[1] * d[c] * f, e1 = -m[0] * d[c] * f;
      peor =
          fmax(peor, fmax(fabs(a0 - e0) / fabs(e0), fabs(a1 - e1) / fabs(e1)));
      momento += fabs(m[0] * a0 + m[1] * a1);
      escala += fabs(m[0] * a0) + fabs(m[1] * a1);
    }
    char texto[120];
    snprintf(texto, sizeof texto,
             "F1: ε = %g, dos partículas = fórmula (error %.1e)", eps, peor);
    revisar(texto, peor <= 1e-14);
    snprintf(texto, sizeof texto,
             "F1: ε = %g, m0·a0 = −m1·a1 (iguales y opuestas)", eps);
    revisar(texto, escala > 0.0 && momento <= 1e-15 * escala);
    arbol_destruir(a);
    particulas_destruir(&ps);
  }
}

/* ---- F2 y F3: θ = 0 ---- */

static void test_f2_f3(void) {
  for (int k = 0; k < 3; k++) {
    Conjunto c = conjunto(k);
    Particulas *ps = &c.ps;
    int n = ps->n;
    Arbol *a = construir(ps);
    acc_directa(ps, 0, n, EPS);
    double *ref = copiar_acc(ps);
    int *inter = calloc(n, sizeof(int));
    acc_rango(a, ps, 0, n, 0.0, EPS, inter);
    double *err = malloc(n * sizeof(double));
    errores(ps, ref, err);
    double peor = maximo(err, n);
    char texto[120];
    snprintf(texto, sizeof texto,
             "F2: %s, θ = 0 contra acc_directa, máx error %.1e <= 1e-12",
             c.nombre, peor);
    revisar(texto, peor <= 1e-12);
    snprintf(texto, sizeof texto, "F2: %s, sin NaN ni infinitos", c.nombre);
    revisar(texto, todas_finitas(ps));
    int exactas = 1;
    for (int i = 0; i < n; i++) {
      exactas &= inter[i] == n - 1;
    }
    snprintf(texto, sizeof texto,
             "F3: %s, θ = 0 da N − 1 = %d interacciones por partícula",
             c.nombre, n - 1);
    revisar(texto, exactas);
    free(err);
    free(inter);
    free(ref);
    arbol_destruir(a);
    particulas_destruir(ps);
  }

  /* Dos partículas idénticas (d = 0) no se aportan nada, con y sin ε. */
  const double p[2][3] = {{0.3, 0.3, 0.3}, {0.3, 0.3, 0.3}};
  const double epsilones[2] = {0.0, 0.01};
  for (int e = 0; e < 2; e++) {
    Particulas ps = desde_puntos(2, p, NULL);
    Arbol *a = construir(&ps);
    acc_rango(a, &ps, 0, 2, 0.0, epsilones[e], NULL);
    int cero = 1;
    for (int i = 0; i < 2; i++) {
      cero &= ps.ax[i] == 0.0 && ps.ay[i] == 0.0 && ps.az[i] == 0.0;
    }
    ps.ax[0] = ps.ax[1] = 1.0; /* que acc_directa tenga que escribir */
    acc_directa(&ps, 0, 2, epsilones[e]);
    for (int i = 0; i < 2; i++) {
      cero &= ps.ax[i] == 0.0 && ps.ay[i] == 0.0 && ps.az[i] == 0.0;
    }
    char texto[120];
    snprintf(texto, sizeof texto,
             "F2: ε = %g, dos idénticas dan aceleración 0 (sin NaN)",
             epsilones[e]);
    revisar(texto, cero);
    arbol_destruir(a);
    particulas_destruir(&ps);
  }
}

/* ---- F4: regla de la celda propia ---- */

static void test_f4(void) {
  const double thetas[3] = {0.5, 1.0, 10.0};
  for (int k = 0; k < 3; k++) {
    Conjunto c = conjunto(k);
    Particulas *ps = &c.ps;
    Arbol *a = construir(ps);
    for (int t = 0; t < 3; t++) {
      int aceptadas = 0, revisadas = 0;
      for (int i = 0; i < ps->n; i++) {
        /* de la raíz a la hoja de i, por el hijo cuyo tramo contiene a i */
        int nodo = 0;
        for (;;) {
          revisadas++;
          aceptadas += celda_aceptable(a, ps, nodo, i, thetas[t]) != 0;
          int h = a->primer_hijo[nodo];
          if (h == -1)
            break;
          while (!(a->inicio[h] <= i && i < a->inicio[h] + a->cuenta[h]))
            h++;
          nodo = h;
        }
      }
      char texto[120];
      snprintf(texto, sizeof texto,
               "F4: %s, θ = %g, ningún ancestro de i aceptado (%d revisados)",
               c.nombre, thetas[t], revisadas);
      revisar(texto, aceptadas == 0);
    }
    arbol_destruir(a);
    particulas_destruir(ps);
  }

  /*
   * La celda armada de docs/ALGORITMO.md: cubo [0, 1]³, i de masa 0,001 en
   * el origen y otra de masa 1 en (0,99, 0,99, 0,99). Con θ = 0,9 el
   * criterio solo aceptaría la raíz; la regla de la celda propia lo impide.
   */
  Particulas ps;
  particulas_reservar(&ps, 2);
  const double pos[2] = {0.0, 0.99}, masa[2] = {0.001, 1.0};
  for (int i = 0; i < 2; i++) {
    ps.x[i] = ps.y[i] = ps.z[i] = pos[i];
    ps.m[i] = masa[i];
    ps.perm[i] = i;
  }
  ps.caja = (Caja){0.0, 0.0, 0.0, 1.0};
  claves_morton(&ps, ps.caja, 0, 2, ps.claves); /* ya en orden: 0 < clave */
  Arbol *a = construir(&ps);
  double dx = a->cm_x[0], dy = a->cm_y[0], dz = a->cm_z[0];
  double r2 = dx * dx + dy * dy + dz * dz, theta = 0.9;
  printf("        F4: celda armada, lado = %g, r² = %.4f, θ²·r² = %.4f\n",
         a->lado[0], r2, theta * theta * r2);
  revisar("F4: celda armada con lado² < θ²·r² (el caso que importa)",
          a->lado[0] == 1.0 && 1.0 < theta * theta * r2);
  revisar("F4: celda_aceptable es falsa en la celda que contiene a i",
          celda_aceptable(a, &ps, 0, 0, theta) == 0);
  arbol_destruir(a);
  particulas_destruir(&ps);
}

/* ---- F5: error contra θ ---- */

static void test_f5(void) {
  const double thetas[4] = {1.0, 0.7, 0.5, 0.3};
  printf("        F5: conjunto  θ    mediana   p99       máx       "
         "interacciones/partícula\n");
  for (int k = 0; k < 2; k++) {
    Conjunto c = conjunto(k);
    Particulas *ps = &c.ps;
    int n = ps->n;
    Arbol *a = construir(ps);
    acc_directa(ps, 0, n, EPS);
    double *ref = copiar_acc(ps);
    double *err = malloc(n * sizeof(double));
    int *inter = calloc(n, sizeof(int));
    double mediana[4];
    double p99_05 = INFINITY;
    for (int t = 0; t < 4; t++) {
      acc_rango(a, ps, 0, n, thetas[t], EPS, inter);
      errores(ps, ref, err);
      long long total = 0;
      for (int i = 0; i < n; i++)
        total += inter[i];
      double peor = maximo(err, n);
      double p99 = cuantil(err, n, 0.99);
      mediana[t] = cuantil(err, n, 0.5);
      if (thetas[t] == 0.5)
        p99_05 = p99;
      printf("        F5: %-9s %.1f  %.2e  %.2e  %.2e  %.1f\n", c.nombre,
             thetas[t], mediana[t], p99, peor, (double)total / n);
    }
    char texto[120];
    snprintf(texto, sizeof texto,
             "F5: %s, la mediana decrece al bajar θ (1,0 → 0,3)", c.nombre);
    revisar(texto, mediana[0] > mediana[1] && mediana[1] > mediana[2] &&
                       mediana[2] > mediana[3]);
    snprintf(texto, sizeof texto,
             "F5: %s, θ = 0,5: mediana < 5e-3 y p99 < 5e-2", c.nombre);
    revisar(texto, mediana[2] < 5e-3 && p99_05 < 5e-2);
    free(inter);
    free(err);
    free(ref);
    arbol_destruir(a);
    particulas_destruir(ps);
  }
}

/*
 * Prueba de docs/ALGORITMO.md: θ = 0,9 (> 1/√3) contra acc_directa en el
 * conjunto uniforme. Umbral fijado con la primera medición (mediana
 * 2,10e-2, p99 1,32e-1), con margen. Acota el error; la regla de la celda
 * propia la prueba F4: sin ella, esta medición casi no cambia, porque con
 * θ = 0,9 la celda propia rara vez cumple lado² < θ²·r².
 */
static void test_theta_09(void) {
  Conjunto c = conjunto(0);
  Particulas *ps = &c.ps;
  int n = ps->n;
  Arbol *a = construir(ps);
  acc_directa(ps, 0, n, EPS);
  double *ref = copiar_acc(ps);
  double *err = malloc(n * sizeof(double));
  acc_rango(a, ps, 0, n, 0.9, EPS, NULL);
  errores(ps, ref, err);
  double p99 = cuantil(err, n, 0.99), mediana = cuantil(err, n, 0.5);
  char texto[120];
  snprintf(texto, sizeof texto,
           "θ = 0,9: uniforme, mediana %.2e < 3e-2 y p99 %.2e < 2e-1", mediana,
           p99);
  revisar(texto, mediana < 3e-2 && p99 < 2e-1);
  free(err);
  free(ref);
  arbol_destruir(a);
  particulas_destruir(ps);
}

/* ---- F6: conservación del momento en la suma directa ---- */

static void test_f6(void) {
  for (int k = 0; k < 3; k++) {
    Conjunto c = conjunto(k);
    Particulas *ps = &c.ps;
    acc_directa(ps, 0, ps->n, EPS);
    double sx = 0.0, sy = 0.0, sz = 0.0, escala = 0.0;
    for (int i = 0; i < ps->n; i++) {
      double m = ps->m[i];
      sx += m * ps->ax[i];
      sy += m * ps->ay[i];
      sz += m * ps->az[i];
      escala += m * sqrt(ps->ax[i] * ps->ax[i] + ps->ay[i] * ps->ay[i] +
                         ps->az[i] * ps->az[i]);
    }
    double momento = sqrt(sx * sx + sy * sy + sz * sz);
    char texto[120];
    snprintf(texto, sizeof texto, "F6: %s, |Σ m·a| / Σ m·|a| = %.1e <= 1e-12",
             c.nombre, momento / escala);
    revisar(texto, escala > 0.0 && momento <= 1e-12 * escala);
    particulas_destruir(ps);
  }
}

/* ---- F7: subrangos ---- */

static void test_f7(void) {
  Conjunto c = conjunto(1);
  Particulas *ps = &c.ps;
  int n = ps->n;
  Arbol *a = construir(ps);
  int *inter = calloc(n, sizeof(int));
  int *inter_ref = calloc(n, sizeof(int));
  acc_rango(a, ps, 0, n, 0.5, EPS, inter_ref);
  double *ref = copiar_acc(ps);
  const int cortes[6] = {0, 1, n / 3, n / 2, n - 1, n};
  int iguales = 1;
  for (int k = 0; k < 6; k++) {
    for (int i = 0; i < n; i++) { /* basura que se debe sobrescribir */
      ps->ax[i] = ps->ay[i] = ps->az[i] = NAN;
      inter[i] = -1;
    }
    acc_rango(a, ps, 0, cortes[k], 0.5, EPS, inter);
    acc_rango(a, ps, cortes[k], n, 0.5, EPS, inter);
    double *otra = copiar_acc(ps);
    iguales &= memcmp(otra, ref, 3 * (size_t)n * sizeof(double)) == 0 &&
               memcmp(inter, inter_ref, n * sizeof(int)) == 0;
    free(otra);
  }
  revisar("F7: [0, k) + [k, N) = [0, N) bit a bit, k ∈ {0, 1, N/3, N/2, "
          "N−1, N}",
          iguales);
  free(ref);
  free(inter);
  free(inter_ref);
  arbol_destruir(a);
  particulas_destruir(ps);
}

/* ---- F8: acc_indices, acc_rango sobre una lista de índices ---- */

static const double THETAS_F8[3] = {0.0, 0.5, 0.9};

/* acc en NAN e interacciones (si no es NULL) en −1: lo no escrito se nota. */
static void centinelas(Particulas *ps, int *inter) {
  for (int i = 0; i < ps->n; i++) {
    ps->ax[i] = ps->ay[i] = ps->az[i] = NAN;
    if (inter != NULL)
      inter[i] = -1;
  }
}

static int mismo_bit(double a, double b) {
  return memcmp(&a, &b, sizeof(double)) == 0;
}

/*
 * 1 si cada i de indices[desde, hasta) tiene acc e interacciones iguales bit
 * a bit a la referencia (ref como la deja copiar_acc), y todas las demás
 * filas siguen con los centinelas.
 */
static int lista_correcta(const Particulas *ps, const int *inter,
                          const double *ref, const int *inter_ref,
                          const int *indices, int desde, int hasta) {
  int n = ps->n;
  char *en_lista = calloc(n, 1);
  for (int k = desde; k < hasta; k++)
    en_lista[indices[k]] = 1;
  int bien = 1;
  for (int i = 0; i < n && bien; i++) {
    if (en_lista[i]) {
      bien = mismo_bit(ps->ax[i], ref[i]) && mismo_bit(ps->ay[i], ref[n + i]) &&
             mismo_bit(ps->az[i], ref[2 * n + i]) && inter[i] == inter_ref[i];
    } else {
      bien = isnan(ps->ax[i]) && isnan(ps->ay[i]) && isnan(ps->az[i]) &&
             inter[i] == -1;
    }
  }
  free(en_lista);
  return bien;
}

/* Fisher–Yates con splitmix64: la misma permutación en cada corrida. */
static void barajar(int *v, int n, uint64_t semilla) {
  for (int k = n - 1; k > 0; k--) {
    int j = (int)(splitmix64(&semilla) % (uint64_t)(k + 1));
    int t = v[k];
    v[k] = v[j];
    v[j] = t;
  }
}

/* Los 4 casos de F8 sobre un conjunto ya ordenado, con los 3 θ. */
static void f8_conjunto(const char *nombre, Particulas *ps) {
  int n = ps->n;
  Arbol *a = construir(ps);
  int *id = malloc(n * sizeof(int));
  int *perm = malloc(n * sizeof(int));
  int *pares = malloc(n * sizeof(int)); /* posiciones pares, barajadas */
  int n_pares = 0;
  for (int i = 0; i < n; i++) {
    id[i] = perm[i] = i;
    if (i % 2 == 0)
      pares[n_pares++] = i;
  }
  barajar(perm, n, 8);
  barajar(pares, n_pares, 9);
  int *inter = malloc(n * sizeof(int));
  int *inter_ref = malloc(n * sizeof(int));
  const int cortes[5] = {0, n / 10, n / 2 + 7, n - 3, n}; /* uno de 3 */
  int ok_a = 1, ok_b = 1, ok_c = 1, ok_d = 1;

  for (int t = 0; t < 3; t++) {
    double theta = THETAS_F8[t];
    acc_rango(a, ps, 0, n, theta, EPS, inter_ref);
    double *ref = copiar_acc(ps);

    /* a. identidad */
    centinelas(ps, inter);
    acc_indices(a, ps, id, 0, n, theta, EPS, inter);
    ok_a &= lista_correcta(ps, inter, ref, inter_ref, id, 0, n);

    /* b. cada tramo sobre centinelas nuevas: solo escribe su tramo */
    for (int c = 0; c < 4; c++) {
      centinelas(ps, inter);
      acc_indices(a, ps, id, cortes[c], cortes[c + 1], theta, EPS, inter);
      ok_b &= lista_correcta(ps, inter, ref, inter_ref, id, cortes[c],
                             cortes[c + 1]);
    }

    /* c. permutación completa y pares barajados, en dos subrangos */
    const int *listas[2] = {perm, pares};
    const int largos[2] = {n, n_pares};
    for (int l = 0; l < 2; l++) {
      int mitad = largos[l] / 2;
      centinelas(ps, inter);
      acc_indices(a, ps, listas[l], 0, mitad, theta, EPS, inter);
      acc_indices(a, ps, listas[l], mitad, largos[l], theta, EPS, inter);
      ok_c &=
          lista_correcta(ps, inter, ref, inter_ref, listas[l], 0, largos[l]);
    }

    /* d. interacciones NULL y con arreglo: la misma acc */
    centinelas(ps, inter);
    acc_indices(a, ps, pares, 0, n_pares, theta, EPS, inter);
    double *con = copiar_acc(ps);
    centinelas(ps, NULL);
    acc_indices(a, ps, pares, 0, n_pares, theta, EPS, NULL);
    double *sin = copiar_acc(ps);
    ok_d &= memcmp(con, sin, 3 * (size_t)n * sizeof(double)) == 0 &&
            !isnan(con[pares[0]]); /* la prueba sirve: algo se escribió */
    free(con);
    free(sin);
    free(ref);
  }

  char texto[160];
  snprintf(texto, sizeof texto,
           "F8a %s: identidad = acc_rango bit a bit (θ = 0; 0,5; 0,9)", nombre);
  revisar(texto, ok_a);
  snprintf(texto, sizeof texto,
           "F8b %s: 4 tramos desiguales, cada uno escribe solo el suyo",
           nombre);
  revisar(texto, ok_b);
  snprintf(texto, sizeof texto,
           "F8c %s: permutación y pares barajados, el resto sin tocar", nombre);
  revisar(texto, ok_c);
  snprintf(texto, sizeof texto,
           "F8d %s: interacciones NULL o arreglo dan la misma acc", nombre);
  revisar(texto, ok_d);
  free(id);
  free(perm);
  free(pares);
  free(inter);
  free(inter_ref);
  arbol_destruir(a);
}

static void test_f8(void) {
  Particulas golden;
  if (leer_particulas(RUTA_GOLDEN, &golden) != IO_OK) {
    revisar("F8: se leyó el golden", 0);
  } else {
    ordenar_particulas(&golden);
    f8_conjunto("golden", &golden);
    particulas_destruir(&golden);
  }
  for (int k = 1; k <= 2; k++) {
    Conjunto c = conjunto(k);
    f8_conjunto(c.nombre, &c.ps);
    particulas_destruir(&c.ps);
  }
}

int main(void) {
  printf("test_fuerzas\n");
  test_f1();
  test_f2_f3();
  test_f4();
  test_f5();
  test_theta_09();
  test_f6();
  test_f7();
  test_f8();
  if (fallas > 0) {
    printf("test_fuerzas: %d fallas\n", fallas);
    return 1;
  }
  printf("test_fuerzas: todo bien\n");
  return 0;
}
