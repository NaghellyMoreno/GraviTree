/*
 * test_arbol.c: pruebas de la construcción del árbol por niveles.
 *
 * Las partículas se generan aquí con semilla fija (sin io) y se ordenan con
 * caja_raiz, claves_morton, ordenar_por_clave y permutar, como lo hará
 * ordenar() en la versión secuencial.
 */
#include "gravitree/arbol.h"
#include "gravitree/dominio.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int fallas = 0;

static void revisar(const char *nombre, int condicion) {
  if (condicion) {
    printf("  ok    %s\n", nombre);
  } else {
    printf("  FALLA %s\n", nombre);
    fallas++;
  }
}

/* ---- generación y orden de partículas ---- */

static uint64_t splitmix64(uint64_t *estado) {
  uint64_t z = (*estado += 0x9E3779B97F4A7C15ULL);
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

static double uniforme01(uint64_t *estado) {
  return (double)(splitmix64(estado) >> 11) * 0x1.0p-53;
}

static Particulas particulas_crear(int n) {
  Particulas ps = {0};
  ps.n = n;
  ps.x = malloc(n * sizeof(double));
  ps.y = malloc(n * sizeof(double));
  ps.z = malloc(n * sizeof(double));
  ps.m = malloc(n * sizeof(double));
  ps.claves = malloc(n * sizeof(uint64_t));
  ps.perm = malloc(n * sizeof(int));
  return ps;
}

static void particulas_liberar(Particulas *ps) {
  free(ps->x);
  free(ps->y);
  free(ps->z);
  free(ps->m);
  free(ps->claves);
  free(ps->perm);
}

/* Reemplaza *arreglo por su versión permutada. */
static void permutar_en(double **arreglo, const int *perm, int n) {
  double *nuevo = malloc(n * sizeof(double));
  permutar(*arreglo, perm, 0, n, nuevo);
  free(*arreglo);
  *arreglo = nuevo;
}

/* Caja, claves y orden Morton: deja ps listo para arbol_construir. */
static void ordenar_particulas(Particulas *ps) {
  int n = ps->n;
  ps->caja = caja_raiz(ps);
  uint64_t *claves = malloc(n * sizeof(uint64_t));
  claves_morton(ps, ps->caja, 0, n, claves);
  ordenar_por_clave(claves, n, ps->perm);
  for (int k = 0; k < n; k++) {
    ps->claves[k] = claves[ps->perm[k]];
  }
  free(claves);
  permutar_en(&ps->x, ps->perm, n);
  permutar_en(&ps->y, ps->perm, n);
  permutar_en(&ps->z, ps->perm, n);
  permutar_en(&ps->m, ps->perm, n);
}

static Particulas generar_uniforme(int n, uint64_t semilla) {
  Particulas ps = particulas_crear(n);
  for (int i = 0; i < n; i++) {
    ps.x[i] = uniforme01(&semilla);
    ps.y[i] = uniforme01(&semilla);
    ps.z[i] = uniforme01(&semilla);
    ps.m[i] = 1.0 / n;
  }
  ordenar_particulas(&ps);
  return ps;
}

/* Esfera de Plummer de radio de escala a centrada en (c, c, c), por
 * inversión de la masa acumulada; se descarta u > 0,99. */
static Particulas generar_plummer(int n, uint64_t semilla, double a, double c) {
  const double PI = 3.14159265358979323846;
  Particulas ps = particulas_crear(n);
  for (int i = 0; i < n; i++) {
    double u;
    do {
      u = uniforme01(&semilla);
    } while (u > 0.99 || u == 0.0);
    double r = a / sqrt(pow(u, -2.0 / 3.0) - 1.0);
    double cos_t = 2.0 * uniforme01(&semilla) - 1.0;
    double sin_t = sqrt(1.0 - cos_t * cos_t);
    double phi = 2.0 * PI * uniforme01(&semilla);
    ps.x[i] = c + r * sin_t * cos(phi);
    ps.y[i] = c + r * sin_t * sin(phi);
    ps.z[i] = c + r * cos_t;
    ps.m[i] = 1.0 / n;
  }
  ordenar_particulas(&ps);
  return ps;
}

/*
 * n_unicas partículas en posiciones uniformes distintas y n_grupos grupos de
 * tam partículas con coordenadas idénticas, cada grupo en una posición
 * uniforme. Masa 1/N.
 */
static Particulas generar_repetidas(int n_unicas, int n_grupos, int tam,
                                    uint64_t semilla) {
  int n = n_unicas + n_grupos * tam;
  Particulas ps = particulas_crear(n);
  int i = 0;
  for (int u = 0; u < n_unicas + n_grupos; u++) {
    double x = uniforme01(&semilla);
    double y = uniforme01(&semilla);
    double z = uniforme01(&semilla);
    int copias = u < n_unicas ? 1 : tam;
    for (int c = 0; c < copias; c++, i++) {
      ps.x[i] = x;
      ps.y[i] = y;
      ps.z[i] = z;
      ps.m[i] = 1.0 / n;
    }
  }
  ordenar_particulas(&ps);
  return ps;
}

/* Partículas dadas a mano, con masa 1. */
static Particulas desde_puntos(int n, const double (*p)[3]) {
  Particulas ps = particulas_crear(n);
  for (int i = 0; i < n; i++) {
    ps.x[i] = p[i][0];
    ps.y[i] = p[i][1];
    ps.z[i] = p[i][2];
    ps.m[i] = 1.0;
  }
  ordenar_particulas(&ps);
  return ps;
}

static Arbol *construir(const Particulas *ps) {
  Arbol *a = arbol_crear(ps->n);
  arbol_construir(a, ps);
  return a;
}

/* ---- utilidades de revisión ---- */

/* El lado es lado_raiz / 2^nivel exacto: el nivel es la diferencia de
 * exponentes. */
static int nivel_de(const Arbol *a, int nodo) {
  return ilogb(a->lado[0]) - ilogb(a->lado[nodo]);
}

/* Prefijo de la clave en el nivel L: los 3L bits más altos de 63. */
static uint64_t prefijo(uint64_t clave, int nivel) {
  return clave >> (3 * (ARBOL_NIVEL_MAX - nivel));
}

/* Junta los bits 3k + eje de la clave (inverso de expandir_bits). */
static uint32_t compactar(uint64_t clave, int eje) {
  uint32_t v = 0;
  for (int b = 0; b < MORTON_BITS; b++) {
    v |= (uint32_t)((clave >> (3 * b + eje)) & 1u) << b;
  }
  return v;
}

static int es_hoja(const Arbol *a, int nodo) {
  return a->primer_hijo[nodo] == -1;
}

/* ---- casos pequeños ---- */

static void test_a1(void) {
  const double p[1][3] = {{0.3, -0.2, 7.0}};
  Particulas ps = desde_puntos(1, p);
  Arbol *a = construir(&ps);
  revisar("A1: N = 1 da un solo nodo, hoja, cuenta 1, siguiente -1",
          a->n_nodos == 1 && a->primer_hijo[0] == -1 && a->cuenta[0] == 1 &&
              a->inicio[0] == 0 && a->siguiente[0] == -1);
  revisar("A1: masa y cm iguales a la partícula",
          a->n_nodos >= 1 && a->masa[0] == 1.0 && a->cm_x[0] == 0.3 &&
              a->cm_y[0] == -0.2 && a->cm_z[0] == 7.0);
  arbol_destruir(a);
  particulas_liberar(&ps);
}

static void test_a2(void) {
  const double p[2][3] = {{0.9, 0.9, 0.9}, {0.1, 0.1, 0.1}};
  Particulas ps = desde_puntos(2, p);
  Arbol *a = construir(&ps);
  int ok = a->n_nodos == 3 && a->primer_hijo[0] == 1 &&
           a->primer_hijo[1] == -1 && a->primer_hijo[2] == -1 &&
           a->siguiente[0] == -1 && a->siguiente[1] == 2 &&
           a->siguiente[2] == -1;
  revisar("A2: dos octantes opuestos, 3 nodos y siguiente = {-1, 2, -1}", ok);
  revisar("A2: los hijos tienen la partícula de su octante",
          a->n_nodos == 3 && a->cm_x[1] == 0.1 && a->cm_x[2] == 0.9);
  arbol_destruir(a);
  particulas_liberar(&ps);
}

static void test_a3(void) {
  double p[8][3];
  for (int k = 0; k < 8; k++) { /* en desorden: k = 7..0 */
    p[k][0] = ((7 - k) & 1) ? 0.75 : 0.25;
    p[k][1] = ((7 - k) & 2) ? 0.75 : 0.25;
    p[k][2] = ((7 - k) & 4) ? 0.75 : 0.25;
  }
  Particulas ps = desde_puntos(8, (const double (*)[3])p);
  Arbol *a = construir(&ps);
  int ok = a->n_nodos == 9 && a->primer_hijo[0] == 1;
  for (int k = 0; ok && k < 8; k++) {
    int h = 1 + k;
    ok &= a->cuenta[h] == 1 && a->inicio[h] == k && es_hoja(a, h) &&
          (int)(ps.claves[a->inicio[h]] >> 60) == k &&
          a->siguiente[h] == (k < 7 ? h + 1 : -1);
  }
  revisar("A3: una por octante, 9 nodos y 8 hijos en orden de octante", ok);
  arbol_destruir(a);
  particulas_liberar(&ps);
}

static void test_a4(void) {
  const double p[2][3] = {{0.5, 0.25, 0.125}, {0.5, 0.25, 0.125}};
  Particulas ps = desde_puntos(2, p);
  Arbol *a = construir(&ps);
  int ok = a->n_nodos == ARBOL_NIVEL_MAX + 1;
  for (int k = 0; ok && k < ARBOL_NIVEL_MAX; k++) {
    ok &= a->primer_hijo[k] == k + 1 && a->cuenta[k] == 2 &&
          a->siguiente[k] == -1;
  }
  revisar("A4: partículas iguales forman una cadena de 22 nodos", ok);
  int h = ARBOL_NIVEL_MAX;
  revisar("A4: la hoja de nivel 21 tiene cuenta 2 y lado = lado_raiz / 2^21",
          ok && es_hoja(a, h) && a->cuenta[h] == 2 && a->siguiente[h] == -1 &&
              a->lado[h] == ldexp(ps.caja.lado, -ARBOL_NIVEL_MAX));
  revisar("A4: cm de la hoja = la posición repetida",
          ok && a->cm_x[h] == 0.5 && a->cm_y[h] == 0.25 &&
              a->cm_z[h] == 0.125 && a->masa[h] == 2.0);
  arbol_destruir(a);
  particulas_liberar(&ps);
}

static void test_a5(void) {
  /* Las dos primeras fijan la caja [0, 1]^3; las otras dos están a 1e-4 */
  const double p[4][3] = {
      {0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}, {0.2, 0.2, 0.2}, {0.2001, 0.2, 0.2}};
  Particulas ps = desde_puntos(4, p);
  Arbol *a = construir(&ps);
  int un_hijo = 0, hojas_de_1 = 1;
  for (int n = 0; n < a->n_nodos; n++) {
    int h = a->primer_hijo[n];
    if (h != -1 && a->cuenta[h] == a->cuenta[n]) {
      un_hijo++; /* el primer hijo se lleva todo: es hijo único */
    }
    if (es_hoja(a, n)) {
      hojas_de_1 &= a->cuenta[n] == 1;
    }
  }
  printf("        A5: %d nodos con un solo hijo\n", un_hijo);
  revisar("A5: partículas cercanas dejan nodos intermedios de un solo hijo",
          un_hijo >= 2);
  revisar("A5: al final quedan separadas (hojas de cuenta 1)",
          a->n_nodos > 0 && hojas_de_1);
  arbol_destruir(a);
  particulas_liberar(&ps);
}

/* ---- invariantes I1–I8 ---- */

static void invariantes(const Arbol *a, const Particulas *ps,
                        const char *nombre) {
  int n = ps->n, nn = a->n_nodos;
  char texto[160];
  double masa_total = 0.0;
  for (int i = 0; i < n; i++) {
    masa_total += ps->m[i];
  }
  if (nn < 1) {
    snprintf(texto, sizeof texto, "%s: el árbol tiene nodos", nombre);
    revisar(texto, 0);
    return;
  }

  /* I1 */
  snprintf(texto, sizeof texto, "%s I1: raíz con inicio 0, cuenta N, Σm",
           nombre);
  revisar(texto, a->inicio[0] == 0 && a->cuenta[0] == n &&
                     fabs(a->masa[0] - masa_total) <= 1e-12 * masa_total &&
                     a->lado[0] == ps->caja.lado);

  /* I2 e I3 */
  int ok2 = 1, ok3 = 1;
  for (int p = 0; p < nn; p++) {
    int L = nivel_de(a, p);
    int ini = a->inicio[p], fin = ini + a->cuenta[p];
    ok2 &= a->cuenta[p] >= 1 && L >= 0 && L <= ARBOL_NIVEL_MAX &&
           a->lado[p] == ldexp(a->lado[0], -L);
    /* I3: todas comparten el prefijo y el tramo es maximal */
    uint64_t pre = prefijo(ps->claves[ini], L);
    for (int i = ini; i < fin; i++) {
      ok3 &= prefijo(ps->claves[i], L) == pre;
    }
    if (ini > 0) {
      ok3 &= prefijo(ps->claves[ini - 1], L) != pre;
    }
    if (fin < n) {
      ok3 &= prefijo(ps->claves[fin], L) != pre;
    }
    if (es_hoja(a, p)) {
      continue;
    }
    int h = a->primer_hijo[p], k = 0, pos = ini, oct_ant = -1;
    while (pos < fin && k < 8 && h + k < nn) {
      int c = h + k;
      int oct = (int)(prefijo(ps->claves[a->inicio[c]], L + 1) & 7);
      ok2 &= a->inicio[c] == pos && a->lado[c] == a->lado[p] / 2 &&
             oct > oct_ant && a->cuenta[c] >= 1;
      oct_ant = oct;
      pos += a->cuenta[c];
      k++;
    }
    ok2 &= h > p && k >= 1 && k <= 8 && pos == fin;
  }
  snprintf(texto, sizeof texto,
           "%s I2: 1 a 8 hijos contiguos que reparten al padre", nombre);
  revisar(texto, ok2);
  snprintf(texto, sizeof texto,
           "%s I3: prefijo común en cada nodo y tramos maximales", nombre);
  revisar(texto, ok3);

  /* I4 e I5 */
  int *veces = calloc(n, sizeof(int));
  int ok4 = 1, ok5 = 1;
  double tol = 1e-12 * ps->caja.lado;
  for (int p = 0; p < nn; p++) {
    if (!es_hoja(a, p)) {
      continue;
    }
    int L = nivel_de(a, p);
    ok4 &= a->cuenta[p] == 1 || L == ARBOL_NIVEL_MAX;
    /* esquina de la celda: los L bits altos de cada coordenada entera */
    uint64_t c = ps->claves[a->inicio[p]];
    double lado = a->lado[p];
    double min[3] = {ps->caja.min_x, ps->caja.min_y, ps->caja.min_z};
    for (int e = 0; e < 3; e++) {
      min[e] += (double)(compactar(c, e) >> (MORTON_BITS - L)) * lado;
    }
    for (int i = a->inicio[p]; i < a->inicio[p] + a->cuenta[p]; i++) {
      double pos[3] = {ps->x[i], ps->y[i], ps->z[i]};
      veces[i]++;
      for (int e = 0; e < 3; e++) {
        ok5 &= pos[e] >= min[e] - tol && pos[e] <= min[e] + lado + tol;
      }
    }
  }
  for (int i = 0; i < n; i++) {
    ok4 &= veces[i] == 1;
  }
  free(veces);
  snprintf(texto, sizeof texto,
           "%s I4: hojas de cuenta 1 o nivel 21 que particionan [0, N)",
           nombre);
  revisar(texto, ok4);
  snprintf(texto, sizeof texto, "%s I5: cada partícula en la caja de su hoja",
           nombre);
  revisar(texto, ok5);

  /* I6 */
  int ok6 = a->siguiente[0] == -1;
  for (int p = 0; p < nn; p++) {
    int s = a->siguiente[p];
    int fin = a->inicio[p] + a->cuenta[p];
    ok6 &= s == -1 ? fin == n : (s > 0 && s < nn && a->inicio[s] == fin);
  }
  snprintf(texto, sizeof texto, "%s I6: invariante de siguiente", nombre);
  revisar(texto, ok6);

  /* I7 */
  int *visitas = calloc(nn, sizeof(int));
  int nodo = 0, pasos = 0, ultimo_inicio = -1, ok7 = 1;
  while (nodo != -1 && pasos <= nn) {
    visitas[nodo]++;
    pasos++;
    if (!es_hoja(a, nodo)) {
      nodo = a->primer_hijo[nodo];
    } else {
      ok7 &= a->inicio[nodo] > ultimo_inicio;
      ultimo_inicio = a->inicio[nodo];
      nodo = a->siguiente[nodo];
    }
  }
  ok7 &= nodo == -1 && pasos == nn;
  for (int p = 0; p < nn; p++) {
    ok7 &= visitas[p] == 1;
  }
  free(visitas);
  snprintf(texto, sizeof texto,
           "%s I7: recorrido sin pila visita cada nodo una vez", nombre);
  revisar(texto, ok7);

  /* I8 */
  double peor_masa = 0.0, peor_cm = 0.0;
  for (int p = 0; p < nn; p++) {
    double m = 0.0, sx = 0.0, sy = 0.0, sz = 0.0;
    for (int i = a->inicio[p]; i < a->inicio[p] + a->cuenta[p]; i++) {
      m += ps->m[i];
      sx += ps->m[i] * ps->x[i];
      sy += ps->m[i] * ps->y[i];
      sz += ps->m[i] * ps->z[i];
    }
    double dm = fabs(a->masa[p] - m);
    double dc =
        fmax(fabs(a->cm_x[p] - sx / m),
             fmax(fabs(a->cm_y[p] - sy / m), fabs(a->cm_z[p] - sz / m)));
    peor_masa = fmax(peor_masa, dm / masa_total);
    peor_cm = fmax(peor_cm, dc / a->lado[p]);
  }
  printf("        %s I8: máx |Δmasa|/Σm = %.2e, máx |Δcm|/lado = %.2e\n",
         nombre, peor_masa, peor_cm);
  snprintf(texto, sizeof texto, "%s I8: masa y cm = suma directa en cada nodo",
           nombre);
  revisar(texto, peor_masa <= 1e-12 && peor_cm <= 1e-6);
}

static void test_invariantes(void) {
  Particulas u1 = generar_uniforme(2000, 42);
  Arbol *a = construir(&u1);
  invariantes(a, &u1, "uniforme 2000");
  arbol_destruir(a);
  particulas_liberar(&u1);

  Particulas u2 = generar_uniforme(20000, 42);
  a = construir(&u2);
  invariantes(a, &u2, "uniforme 20000");
  arbol_destruir(a);
  particulas_liberar(&u2);

  Particulas pl = generar_plummer(20000, 42, 0.05, 0.5);
  a = construir(&pl);
  invariantes(a, &pl, "plummer 20000");
  arbol_destruir(a);
  particulas_liberar(&pl);

  /* los casos pequeños también deben cumplirlas */
  const double p[4][3] = {
      {0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}, {0.2, 0.2, 0.2}, {0.2, 0.2, 0.2}};
  Particulas pq = desde_puntos(4, p);
  a = construir(&pq);
  invariantes(a, &pq, "pequeño con repetidas");
  arbol_destruir(a);
  particulas_liberar(&pq);
}

/* ---- I9: reuso de la memoria ---- */

static int arboles_iguales(const Arbol *a, const Arbol *b) {
  int n = a->n_nodos;
  if (n != b->n_nodos || n < 1) {
    return 0;
  }
  size_t ti = n * sizeof(int), td = n * sizeof(double);
  return memcmp(a->inicio, b->inicio, ti) == 0 &&
         memcmp(a->cuenta, b->cuenta, ti) == 0 &&
         memcmp(a->primer_hijo, b->primer_hijo, ti) == 0 &&
         memcmp(a->siguiente, b->siguiente, ti) == 0 &&
         memcmp(a->masa, b->masa, td) == 0 &&
         memcmp(a->cm_x, b->cm_x, td) == 0 &&
         memcmp(a->cm_y, b->cm_y, td) == 0 &&
         memcmp(a->cm_z, b->cm_z, td) == 0 && memcmp(a->lado, b->lado, td) == 0;
}

static void test_i9(void) {
  Particulas grande = generar_plummer(20000, 42, 0.05, 0.5);
  Particulas chico = generar_uniforme(2000, 42);
  Arbol *reusado = arbol_crear(10); /* pequeño a propósito: debe crecer */
  arbol_construir(reusado, &grande);
  arbol_construir(reusado, &chico);
  Arbol *nuevo = construir(&chico);
  revisar("I9: 20 000 y luego 2000 = 2000 en un árbol nuevo (bit a bit)",
          arboles_iguales(reusado, nuevo));
  arbol_construir(nuevo, &chico);
  Arbol *otro = construir(&chico);
  revisar("I9: dos construcciones seguidas son idénticas (bit a bit)",
          arboles_iguales(nuevo, otro));
  arbol_destruir(reusado);
  arbol_destruir(nuevo);
  arbol_destruir(otro);
  particulas_liberar(&grande);
  particulas_liberar(&chico);
}

/* ---- R1 y R2: partículas repetidas ---- */

/* Toda hoja con cuenta > 1 está en el nivel 21 y sus claves son iguales.
 * Devuelve cuántas hojas tienen cuenta == tam (o -1 si falla la regla). */
static int hojas_repetidas(const Arbol *a, const Particulas *ps, int tam) {
  int con_tam = 0;
  for (int p = 0; p < a->n_nodos; p++) {
    if (!es_hoja(a, p) || a->cuenta[p] == 1) {
      continue;
    }
    int ini = a->inicio[p];
    if (nivel_de(a, p) != ARBOL_NIVEL_MAX) {
      return -1;
    }
    for (int i = ini; i < ini + a->cuenta[p]; i++) {
      if (ps->claves[i] != ps->claves[ini]) {
        return -1;
      }
    }
    con_tam += a->cuenta[p] == tam;
  }
  return con_tam;
}

static void test_repetidas(void) {
  /* R1: 1000 pares. Cada par es una cadena hasta el nivel 21, así que hay
   * mucho más que la estimación inicial 2N+1 y la capacidad crece varias
   * veces. */
  Particulas r1 = generar_repetidas(0, 1000, 2, 42);
  Arbol *a = construir(&r1);
  printf("        R1: %d nodos, capacidad %d (inicial %d)\n", a->n_nodos,
         a->capacidad, 2 * r1.n + 1);
  invariantes(a, &r1, "R1 pares");
  revisar("R1: más de 4N+2 nodos (varias duplicaciones desde 2N+1)",
          a->n_nodos > 4 * r1.n + 2);
  revisar("R1: hojas con cuenta > 1 en nivel 21 y con la misma clave",
          hojas_repetidas(a, &r1, 2) == 1000);
  /* Desde un árbol mínimo, un solo nivel puede no caber en el doble. */
  Arbol *chico = arbol_crear(1);
  arbol_construir(chico, &r1);
  revisar("R1: desde arbol_crear(1) da lo mismo, bit a bit",
          arboles_iguales(a, chico));
  arbol_destruir(chico);
  arbol_destruir(a);
  particulas_liberar(&r1);

  /* R2: 1000 únicas y 200 grupos de 5. */
  Particulas r2 = generar_repetidas(1000, 200, 5, 43);
  a = construir(&r2);
  printf("        R2: %d nodos\n", a->n_nodos);
  invariantes(a, &r2, "R2 grupos");
  revisar("R2: hojas con cuenta > 1 en nivel 21 y con la misma clave",
          hojas_repetidas(a, &r2, 5) >= 0);
  revisar("R2: exactamente 200 hojas con cuenta 5",
          hojas_repetidas(a, &r2, 5) == 200);
  arbol_destruir(a);
  particulas_liberar(&r2);
}

int main(void) {
  printf("test_arbol\n");
  test_a1();
  test_a2();
  test_a3();
  test_a4();
  test_a5();
  test_invariantes();
  test_i9();
  test_repetidas();
  if (fallas > 0) {
    printf("test_arbol: %d fallas\n", fallas);
    return 1;
  }
  printf("test_arbol: todo bien\n");
  return 0;
}
