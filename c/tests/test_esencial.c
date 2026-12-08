/*
 * test_esencial.c: pruebas de caja_ajustada, distancia_a_caja y
 * celdas_para_caja (árbol esencial, LET).
 *
 * E2 simula 4 procesos sin MPI: cada conjunto se parte en 4 tramos Morton
 * contiguos y cada tramo tiene su árbol, construido sobre una vista de
 * Particulas (punteros desplazados, sin copiar) con la caja y las claves
 * globales. Las pseudopartículas se arman aquí, a partir de los índices que
 * devuelve celdas_para_caja: en v2 eso le toca a la versión.
 */
#include "gravitree/arbol.h"
#include "gravitree/dominio.h"

#include "apoyo/estadistica.h"
#include "apoyo/generadores.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define EPS 0.01
#define P 4 /* procesos simulados */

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

static Particulas conjunto(int k, const char **nombre) {
  switch (k) {
  case 0:
    *nombre = "uniforme";
    return generar_uniforme(2000, 42);
  case 1:
    *nombre = "plummer";
    return generar_plummer(2000, 42, 0.05, 0.5);
  default:
    *nombre = "R2";
    return generar_repetidas(1000, 200, 5, 43);
  }
}

/* Tramo k de P: [n·k/P, n·(k+1)/P). */
static int corte(int n, int k) { return (int)((long long)n * k / P); }

/* Vista de las partículas [desde, hasta): comparte la memoria de ps, con su
 * caja y sus claves globales. Sus índices van de 0 a hasta − desde. */
static Particulas vista(const Particulas *ps, int desde, int hasta) {
  Particulas v = *ps;
  v.n = hasta - desde;
  v.x = ps->x + desde;
  v.y = ps->y + desde;
  v.z = ps->z + desde;
  v.ax = ps->ax + desde;
  v.ay = ps->ay + desde;
  v.az = ps->az + desde;
  v.m = ps->m + desde;
  v.claves = ps->claves + desde;
  v.perm = ps->perm + desde;
  v.vx = v.vy = v.vz = NULL;
  return v;
}

static Arbol *construir(const Particulas *ps) {
  Arbol *a = arbol_crear(ps->n);
  arbol_construir(a, ps);
  return a;
}

/* La LET en las dos pasadas: primero cuenta, después reserva y escribe. */
typedef struct {
  int n_celdas, n_hojas;
  int *celdas, *hojas;
} Let;

static Let let_obtener(const Arbol *a, CajaEjes caja, double theta) {
  Let l = {0};
  celdas_para_caja(a, caja, theta, NULL, 0, &l.n_celdas, NULL, 0, &l.n_hojas);
  l.celdas = malloc((l.n_celdas + 1) * sizeof(int)); /* +1: nunca malloc(0) */
  l.hojas = malloc((l.n_hojas + 1) * sizeof(int));
  int nc, nh;
  celdas_para_caja(a, caja, theta, l.celdas, l.n_celdas, &nc, l.hojas,
                   l.n_hojas, &nh);
  if (nc != l.n_celdas || nh != l.n_hojas) /* la 2ª pasada debe coincidir */
    l.n_celdas = l.n_hojas = -1;
  return l;
}

static void let_liberar(Let *l) {
  free(l->celdas);
  free(l->hojas);
}

/* Partículas que manda la LET: celdas + partículas de las hojas. */
static int let_tamano(const Let *l, const Arbol *a) {
  int t = l->n_celdas;
  for (int h = 0; h < l->n_hojas; h++)
    t += a->cuenta[l->hojas[h]];
  return t;
}

/* Los tramos de celdas y hojas cubren [0, n_remoto) exactamente una vez. */
static int let_cubre(const Let *l, const Arbol *a, int n_remoto) {
  int *veces = calloc(n_remoto, sizeof(int));
  int ok = l->n_celdas >= 0;
  for (int lista = 0; ok && lista < 2; lista++) {
    int n = lista == 0 ? l->n_celdas : l->n_hojas;
    const int *nodos = lista == 0 ? l->celdas : l->hojas;
    for (int k = 0; k < n; k++) {
      int ini = a->inicio[nodos[k]], fin = ini + a->cuenta[nodos[k]];
      ok &= ini >= 0 && fin <= n_remoto;
      for (int j = ini; ok && j < fin; j++)
        veces[j]++;
    }
  }
  for (int j = 0; ok && j < n_remoto; j++)
    ok &= veces[j] == 1;
  free(veces);
  return ok;
}

/* Pseudopartículas de la LET de r: (masa, cm) de cada celda y las
 * partículas de cada hoja, en m, x, y, z (tamaño let_tamano). */
static void let_armar(const Let *l, const Arbol *a, const Particulas *vr,
                      double *m, double *x, double *y, double *z) {
  int t = 0;
  for (int k = 0; k < l->n_celdas; k++, t++) {
    int c = l->celdas[k];
    m[t] = a->masa[c];
    x[t] = a->cm_x[c];
    y[t] = a->cm_y[c];
    z[t] = a->cm_z[c];
  }
  for (int k = 0; k < l->n_hojas; k++) {
    int h = l->hojas[k];
    for (int j = a->inicio[h]; j < a->inicio[h] + a->cuenta[h]; j++, t++) {
      m[t] = vr->m[j];
      x[t] = vr->x[j];
      y[t] = vr->y[j];
      z[t] = vr->z[j];
    }
  }
}

/* Suma a ps->a[i] el núcleo de las t pseudopartículas, para i en [i0, i1).
 * Es el núcleo de fuerzas.c (privado allá), escrito de nuevo para la
 * prueba. */
static void sumar_pseudo(Particulas *ps, int i0, int i1, int t, const double *m,
                         const double *x, const double *y, const double *z) {
  for (int i = i0; i < i1; i++) {
    for (int k = 0; k < t; k++) {
      double dx = x[k] - ps->x[i], dy = y[k] - ps->y[i], dz = z[k] - ps->z[i];
      double s = dx * dx + dy * dy + dz * dz + EPS * EPS;
      double f = m[k] / (s * sqrt(s));
      ps->ax[i] += f * dx;
      ps->ay[i] += f * dy;
      ps->az[i] += f * dz;
    }
  }
}

/*
 * Aceleraciones de los P procesos simulados, escritas en ps->ax/ay/az. Por
 * cada tramo k: el árbol local de k y, por cada r != k, la LET de r para la
 * caja ajustada de k. Devuelve por *cubre si toda LET cubrió su tramo una
 * vez, y en razon[k·P + r] el cociente |LET| / N_r.
 */
static void simular(Particulas *ps, double theta, int *cubre, double *razon) {
  int n = ps->n;
  Particulas v[P];
  Arbol *arb[P];
  for (int k = 0; k < P; k++) {
    v[k] = vista(ps, corte(n, k), corte(n, k + 1));
    arb[k] = construir(&v[k]);
  }
  *cubre = 1;
  for (int k = 0; k < P; k++) {
    acc_rango(arb[k], &v[k], 0, v[k].n, theta, EPS, NULL);
    CajaEjes caja;
    caja_ajustada(ps, corte(n, k), corte(n, k + 1), &caja);
    for (int r = 0; r < P; r++) {
      razon[k * P + r] = 0.0;
      if (r == k)
        continue;
      Let l = let_obtener(arb[r], caja, theta);
      *cubre &= let_cubre(&l, arb[r], v[r].n);
      int t = l.n_celdas >= 0 ? let_tamano(&l, arb[r]) : 0;
      razon[k * P + r] = (double)t / v[r].n;
      double *buf = malloc(4 * (size_t)(t + 1) * sizeof(double));
      let_armar(&l, arb[r], &v[r], buf, buf + t, buf + 2 * t, buf + 3 * t);
      sumar_pseudo(ps, corte(n, k), corte(n, k + 1), t, buf, buf + t,
                   buf + 2 * t, buf + 3 * t);
      free(buf);
      let_liberar(&l);
    }
  }
  for (int k = 0; k < P; k++)
    arbol_destruir(arb[k]);
}

/* ---- E1: distancia_a_caja y caja_ajustada ---- */

static void test_e1(void) {
  const CajaEjes c = {0.0, 0.0, 0.0, 1.0, 2.0, 3.0};
  revisar("E1: punto adentro da 0", distancia_a_caja(0.5, 1.0, 1.5, c) == 0.0);
  revisar("E1: punto en la esquina máxima (borde) da 0",
          distancia_a_caja(1.0, 2.0, 3.0, c) == 0.0);
  revisar("E1: frente a la cara x = 1, a 3",
          distancia_a_caja(4.0, 1.0, 1.5, c) == 3.0);
  revisar("E1: frente a la cara z = 0, a 2",
          distancia_a_caja(0.5, 1.0, -2.0, c) == 2.0);
  revisar("E1: frente a una arista (3, 4) da 5",
          distancia_a_caja(4.0, 6.0, 1.5, c) == 5.0);
  revisar("E1: frente a la esquina mínima (2, 3, 6) da 7",
          distancia_a_caja(-2.0, -3.0, -6.0, c) == 7.0);
  revisar("E1: frente a la esquina máxima (2, 3, 6) da 7",
          distancia_a_caja(3.0, 5.0, 9.0, c) == 7.0);

  const double p[4][3] = {
      {0.5, -1.0, 2.0}, {0.25, 3.0, -4.0}, {7.0, 0.0, 0.0}, {-2.0, 1.0, 9.0}};
  Particulas ps = desde_puntos(4, p, NULL);
  CajaEjes todo, uno;
  caja_ajustada(&ps, 0, 4, &todo);
  revisar("E1: caja_ajustada de todas, exacta y sin margen",
          todo.min_x == -2.0 && todo.max_x == 7.0 && todo.min_y == -1.0 &&
              todo.max_y == 3.0 && todo.min_z == -4.0 && todo.max_z == 9.0);
  caja_ajustada(&ps, 2, 3, &uno);
  revisar("E1: caja_ajustada de una partícula es su punto",
          uno.min_x == ps.x[2] && uno.max_x == ps.x[2] &&
              uno.min_y == ps.y[2] && uno.max_y == ps.y[2] &&
              uno.min_z == ps.z[2] && uno.max_z == ps.z[2]);
  particulas_destruir(&ps);
}

/* ---- E2 y cobertura: 4 procesos simulados ---- */

static void test_e2(void) {
  for (int c = 0; c < 3; c++) {
    const char *nombre;
    Particulas ps = conjunto(c, &nombre);
    int n = ps.n;
    double razon[P * P];
    double *err = malloc(n * sizeof(double));
    char texto[160];

    acc_directa(&ps, 0, n, EPS);
    double *ref = copiar_acc(&ps);

    /* θ = 0: todo llega como partículas y el resultado es la suma directa */
    int cubre;
    simular(&ps, 0.0, &cubre, razon);
    errores(&ps, ref, err);
    double peor = maximo(err, n);
    int completas = 1;
    for (int k = 0; k < P * P; k++)
      completas &= k / P == k % P || razon[k] == 1.0;
    snprintf(texto, sizeof texto,
             "E2: %s, θ = 0, 4 procesos = acc_directa (máx error %.1e)", nombre,
             peor);
    revisar(texto, peor <= 1e-12);
    snprintf(texto, sizeof texto,
             "E2: %s, θ = 0, la LET trae todas las partículas remotas", nombre);
    revisar(texto, completas);
    snprintf(texto, sizeof texto,
             "E6: %s, θ = 0, celdas y hojas cubren [0, N_r) una vez", nombre);
    revisar(texto, cubre);

    /* θ = 0,5: comparada con el árbol global */
    Arbol *global = construir(&ps);
    acc_rango(global, &ps, 0, n, 0.5, EPS, NULL);
    errores(&ps, ref, err);
    double p99_g = cuantil(err, n, 0.99), med_g = cuantil(err, n, 0.5);
    arbol_destruir(global);
    simular(&ps, 0.5, &cubre, razon);
    errores(&ps, ref, err);
    double p99_l = cuantil(err, n, 0.99), med_l = cuantil(err, n, 0.5);
    printf("        E2: %s θ = 0,5  global: mediana %.2e p99 %.2e  "
           "4 procesos: mediana %.2e p99 %.2e\n",
           nombre, med_g, p99_g, med_l, p99_l);
    snprintf(texto, sizeof texto,
             "E2: %s, θ = 0,5, mediana y p99 <= 1,1 × los del árbol global",
             nombre);
    revisar(texto, med_l <= 1.1 * med_g && p99_l <= 1.1 * p99_g);
    snprintf(texto, sizeof texto,
             "E6: %s, θ = 0,5, celdas y hojas cubren [0, N_r) una vez", nombre);
    revisar(texto, cubre);

    free(ref);
    free(err);
    particulas_destruir(&ps);
  }
}

/* Cobertura con más θ, incluido uno que acepta casi todo. */
static void test_cobertura(void) {
  const double thetas[3] = {0.3, 1.0, 10.0};
  Particulas ps = generar_plummer(2000, 42, 0.05, 0.5);
  int n = ps.n;
  Particulas v[P];
  Arbol *arb[P];
  for (int k = 0; k < P; k++) {
    v[k] = vista(&ps, corte(n, k), corte(n, k + 1));
    arb[k] = construir(&v[k]);
  }
  for (int t = 0; t < 3; t++) {
    int ok = 1;
    for (int k = 0; k < P; k++) {
      CajaEjes caja;
      caja_ajustada(&ps, corte(n, k), corte(n, k + 1), &caja);
      for (int r = 0; r < P; r++) {
        if (r == k)
          continue;
        Let l = let_obtener(arb[r], caja, thetas[t]);
        ok &= let_cubre(&l, arb[r], v[r].n);
        let_liberar(&l);
      }
    }
    char texto[120];
    snprintf(texto, sizeof texto,
             "E6: plummer, θ = %g, celdas y hojas cubren [0, N_r) una vez",
             thetas[t]);
    revisar(texto, ok);
  }
  for (int k = 0; k < P; k++)
    arbol_destruir(arb[k]);
  particulas_destruir(&ps);
}

/* ---- E3: tamaño de la LET ---- */

static void test_e3(void) {
  Particulas ps = generar_uniforme(20000, 42);
  int n = ps.n;
  Particulas v[P];
  Arbol *arb[P];
  for (int k = 0; k < P; k++) {
    v[k] = vista(&ps, corte(n, k), corte(n, k + 1));
    arb[k] = construir(&v[k]);
  }
  double suma = 0.0, mayor = 0.0;
  int pares = 0, cubre = 1;
  printf("        E3: uniforme N = 20 000, θ = 0,5, |LET| / N_remoto "
         "(fila k = caja, columna r = árbol)\n");
  for (int k = 0; k < P; k++) {
    CajaEjes caja;
    caja_ajustada(&ps, corte(n, k), corte(n, k + 1), &caja);
    printf("        E3: k = %d:", k);
    for (int r = 0; r < P; r++) {
      if (r == k) {
        printf("     -   ");
        continue;
      }
      Let l = let_obtener(arb[r], caja, 0.5);
      cubre &= let_cubre(&l, arb[r], v[r].n);
      double q = (double)let_tamano(&l, arb[r]) / v[r].n;
      printf("  %.4f", q);
      suma += q;
      mayor = fmax(mayor, q);
      pares++;
      let_liberar(&l);
    }
    printf("\n");
  }
  printf("        E3: promedio %.4f, máximo %.4f\n", suma / pares, mayor);
  revisar("E3: LET calculada y cubriendo cada tramo remoto", cubre);
  for (int k = 0; k < P; k++)
    arbol_destruir(arb[k]);
  particulas_destruir(&ps);
}

/* ---- E4: una caja que contiene el cm de la raíz ---- */

static void test_e4(void) {
  Particulas ps = generar_uniforme(2000, 42);
  Arbol *a = construir(&ps);
  double cx = a->cm_x[0], cy = a->cm_y[0], cz = a->cm_z[0];
  const CajaEjes cajas[2] = {
      {cx, cy, cz, cx, cy, cz}, /* el punto mismo */
      {cx - 0.01, cy - 0.01, cz - 0.01, cx + 0.01, cy + 0.01, cz + 0.01}};
  int ok = 1;
  for (int b = 0; b < 2; b++) {
    ok &= distancia_a_caja(cx, cy, cz, cajas[b]) == 0.0;
    Let l = let_obtener(a, cajas[b], 10.0); /* θ grande: aceptaría casi todo */
    ok &= l.n_celdas >= 0;
    for (int k = 0; k < l.n_celdas; k++)
      ok &= l.celdas[k] != 0;
    ok &= l.n_celdas + l.n_hojas > 1; /* se bajó de la raíz */
    let_liberar(&l);
  }
  revisar("E4: con d = 0 la raíz no se acepta, ni con θ = 10", ok);
  arbol_destruir(a);
  particulas_destruir(&ps);
}

/* ---- E5: dos pasadas ---- */

static void test_e5(void) {
  Particulas ps = generar_uniforme(2000, 42);
  int n = ps.n;
  Particulas v1 = vista(&ps, corte(n, 1), corte(n, 2));
  Arbol *a = construir(&v1);
  CajaEjes caja;
  caja_ajustada(&ps, corte(n, 0), corte(n, 1), &caja);

  int nc, nh;
  celdas_para_caja(a, caja, 0.5, NULL, 0, &nc, NULL, 0, &nh);
  printf("        E5: conteo con cap = 0: %d celdas y %d hojas\n", nc, nh);
  revisar("E5: hay al menos 2 celdas y 2 hojas (el caso sirve)",
          nc >= 2 && nh >= 2);
  if (nc < 2 || nh < 2) {
    arbol_destruir(a);
    particulas_destruir(&ps);
    return;
  }

  /* Referencia completa, con el tamaño exacto. */
  int *celdas = malloc(nc * sizeof(int)), *hojas = malloc(nh * sizeof(int));
  int nc2, nh2;
  celdas_para_caja(a, caja, 0.5, celdas, nc, &nc2, hojas, nh, &nh2);
  revisar("E5: la pasada completa devuelve el mismo conteo",
          nc2 == nc && nh2 == nh);

  /* cap = conteo − 1 en buffers de ese tamaño exacto: ASan vigila. */
  int *c_corto = malloc((nc - 1) * sizeof(int));
  int *h_corto = malloc((nh - 1) * sizeof(int));
  int nc3, nh3;
  celdas_para_caja(a, caja, 0.5, c_corto, nc - 1, &nc3, h_corto, nh - 1, &nh3);
  revisar("E5: con cap = conteo − 1 devuelve el conteo completo",
          nc3 == nc && nh3 == nh);
  revisar("E5: con cap = conteo − 1 escribe los conteo − 1 primeros",
          memcmp(c_corto, celdas, (nc - 1) * sizeof(int)) == 0 &&
              memcmp(h_corto, hojas, (nh - 1) * sizeof(int)) == 0);

  /* El mismo corte con centinelas: lo de después de cap queda intacto. */
  int *c_cent = malloc((nc + 1) * sizeof(int));
  int *h_cent = malloc((nh + 1) * sizeof(int));
  for (int k = 0; k <= nc; k++)
    c_cent[k] = -7;
  for (int k = 0; k <= nh; k++)
    h_cent[k] = -7;
  celdas_para_caja(a, caja, 0.5, c_cent, nc - 1, &nc3, h_cent, nh - 1, &nh3);
  revisar("E5: no escribe más allá de cap (centinelas intactos)",
          c_cent[nc - 1] == -7 && c_cent[nc] == -7 && h_cent[nh - 1] == -7 &&
              h_cent[nh] == -7);

  free(c_cent);
  free(h_cent);
  free(c_corto);
  free(h_corto);
  free(celdas);
  free(hojas);
  arbol_destruir(a);
  particulas_destruir(&ps);
}

int main(void) {
  printf("test_esencial\n");
  test_e1();
  test_e2();
  test_cobertura();
  test_e3();
  test_e4();
  test_e5();
  if (fallas > 0) {
    printf("test_esencial: %d fallas\n", fallas);
    return 1;
  }
  printf("test_esencial: todo bien\n");
  return 0;
}
