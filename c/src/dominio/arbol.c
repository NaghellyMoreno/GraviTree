/*
 * arbol.c: construcción del octree por niveles, sin recursión.
 *
 * Capa 1 (dominio): sin E/S ni paralelismo. Ver docs/ALGORITMO.md,
 * «Construcción del árbol por niveles».
 *
 * Idea: con las partículas ordenadas por Morton, una celda de nivel L es un
 * tramo maximal [inicio, inicio+cuenta) de claves con el mismo prefijo
 * clave >> 3(21−L). Sus hijos son subtramos contiguos, uno por cada valor
 * no vacío del siguiente dígito de 3 bits (el octante).
 *
 * Cada nivel se construye en tres fases. Contar y escribir son bucles sobre
 * un rango [j0, j1) de la frontera en los que cada iteración escribe solo
 * sus posiciones: OpenMP y pthreads reparten subrangos de esas mismas
 * funciones. Reservar es secuencial y barata.
 */
#include "gravitree/arbol.h"

#include <assert.h>
#include <stdlib.h>
#include <string.h>

/* realloc que no vuelve sin memoria: no hay cómo seguir sin ella. */
static void *crecer(void *viejo, size_t n, size_t tam) {
  void *nuevo = realloc(viejo, n * tam);
  if (nuevo == NULL)
    abort();
  return nuevo;
}

/* Arreglos de los nodos con espacio para cap nodos. realloc conserva los
 * nodos ya escritos, y nadie guarda punteros a ellos: se pueden mover. */
static void reservar_nodos(Arbol *a, int cap) {
  a->inicio = crecer(a->inicio, cap, sizeof(int));
  a->cuenta = crecer(a->cuenta, cap, sizeof(int));
  a->masa = crecer(a->masa, cap, sizeof(double));
  a->cm_x = crecer(a->cm_x, cap, sizeof(double));
  a->cm_y = crecer(a->cm_y, cap, sizeof(double));
  a->cm_z = crecer(a->cm_z, cap, sizeof(double));
  a->lado = crecer(a->lado, cap, sizeof(double));
  a->primer_hijo = crecer(a->primer_hijo, cap, sizeof(int));
  a->siguiente = crecer(a->siguiente, cap, sizeof(int));
  a->capacidad = cap;
}

/* Arreglos de la frontera. Un nivel tiene a lo sumo N nodos (cada uno con
 * al menos una partícula y sin compartirlas), así que basta con n_max. */
static void reservar_frontera(Arbol *a, int n_max) {
  a->cortes = crecer(a->cortes, (size_t)9 * n_max, sizeof(int));
  a->n_hijos = crecer(a->n_hijos, n_max, sizeof(int));
  a->desplazamiento = crecer(a->desplazamiento, n_max, sizeof(int));
  a->n_max = n_max;
}

Arbol *arbol_crear(int n_max) {
  Arbol *a = calloc(1, sizeof *a);
  if (a == NULL)
    abort();
  prefijas_crear(&a->pre, n_max);
  /* Estimación inicial: alcanza para distribuciones sin repetidas (unos
   * 1,5 nodos por partícula). Con cadenas hasta el nivel 21 puede haber
   * varias duplicaciones en la primera construcción; después se reutiliza. */
  reservar_nodos(a, 2 * n_max + 1);
  reservar_frontera(a, n_max);
  return a;
}

void arbol_destruir(Arbol *a) {
  if (a == NULL)
    return;
  free(a->inicio);
  free(a->cuenta);
  free(a->masa);
  free(a->cm_x);
  free(a->cm_y);
  free(a->cm_z);
  free(a->lado);
  free(a->primer_hijo);
  free(a->siguiente);
  free(a->cortes);
  free(a->n_hijos);
  free(a->desplazamiento);
  prefijas_destruir(&a->pre);
  free(a);
}

#ifndef NDEBUG
/* Precondición de la construcción: claves no decrecientes. Solo la usa
 * assert; con NDEBUG (binarios medidos) ni se compila. */
static int claves_ordenadas(const Particulas *ps) {
  for (int i = 1; i < ps->n; i++) {
    if (ps->claves[i - 1] > ps->claves[i])
      return 0;
  }
  return 1;
}
#endif

void arbol_preparar(Arbol *a, const Particulas *ps) {
  assert(ps->n >= 1);
  assert(claves_ordenadas(ps));
  if (ps->n > a->n_max) {
    reservar_frontera(a, 2 * a->n_max > ps->n ? 2 * a->n_max : ps->n);
  }
  prefijas_preparar(&a->pre, ps);
}

/*
 * Masa y centro de masa del nodo, que ya tiene inicio y cuenta.
 *
 * Con pocas partículas se suma directo en vez de restar prefijas: la resta
 * P[fin] − P[inicio] tiene un error absoluto del orden de ε_máquina·Σ (la
 * suma de todo lo anterior), que es grande comparado con una celda de poca
 * masa. La suma directa es relativa a la primera partícula, así que con
 * cuenta == 1, o con partículas en el mismo punto, el cm es la posición
 * exacta: una hoja aceptada como una sola masa da el mismo término que la
 * suma directa. Arriba de ARBOL_DIRECTO la celda pesa lo suficiente para
 * que el error de la resta sea despreciable, y cuesta O(1).
 */
static void masa_cm(Arbol *a, const Particulas *ps, int nodo) {
  int ini = a->inicio[nodo], cuenta = a->cuenta[nodo];
  if (cuenta > ARBOL_DIRECTO) {
    double cm[3];
    prefijas_rango(&a->pre, ini, ini + cuenta, &a->masa[nodo], cm);
    a->cm_x[nodo] = cm[0];
    a->cm_y[nodo] = cm[1];
    a->cm_z[nodo] = cm[2];
    return;
  }
  double x0 = ps->x[ini], y0 = ps->y[ini], z0 = ps->z[ini];
  double m = 0.0, sx = 0.0, sy = 0.0, sz = 0.0;
  for (int i = ini; i < ini + cuenta; i++) {
    m += ps->m[i];
    sx += ps->m[i] * (ps->x[i] - x0);
    sy += ps->m[i] * (ps->y[i] - y0);
    sz += ps->m[i] * (ps->z[i] - z0);
  }
  a->masa[nodo] = m;
  a->cm_x[nodo] = x0 + sx / m;
  a->cm_y[nodo] = y0 + sy / m;
  a->cm_z[nodo] = z0 + sz / m;
}

void arbol_escribir_raiz(Arbol *a, const Particulas *ps) {
  a->inicio[0] = 0;
  a->cuenta[0] = ps->n;
  a->lado[0] = ps->caja.lado;
  a->primer_hijo[0] = -1; /* provisional: lo fija escribir_hijos */
  a->siguiente[0] = -1;   /* nada sigue a la raíz */
  masa_cm(a, ps, 0);
  a->n_nodos = 1;
  a->nivel = 0;
  a->frontera = 0;
  a->n_frontera = 1;
}

/*
 * Primer k de [desde, hasta) cuyo dígito (clave >> desp) & 7 es >= oct, o
 * hasta si no hay. Dentro de un nodo todas las claves comparten los bits
 * de arriba, así que ese dígito es no decreciente: sirve la búsqueda binaria.
 */
static int primero_desde_octante(const uint64_t *claves, int desde, int hasta,
                                 int desp, int oct) {
  int lo = desde, hi = hasta;
  while (lo < hi) {
    int medio = lo + (hi - lo) / 2;
    if ((int)((claves[medio] >> desp) & 7) < oct)
      lo = medio + 1;
    else
      hi = medio;
  }
  return lo;
}

void arbol_contar_hijos(Arbol *a, const Particulas *ps, int j0, int j1) {
  if (a->nivel >= ARBOL_NIVEL_MAX) { /* nivel 21: todas son hojas */
    for (int j = j0; j < j1; j++)
      a->n_hijos[j] = 0;
    return;
  }
  /* El octante de un hijo (nivel L+1) es el dígito de 3 bits que sigue al
   * prefijo del padre: (clave >> 3(20−L)) & 7. */
  int desp = 3 * (ARBOL_NIVEL_MAX - 1 - a->nivel);
  for (int j = j0; j < j1; j++) {
    int nodo = a->frontera + j;
    int ini = a->inicio[nodo], fin = ini + a->cuenta[nodo];
    if (fin - ini == 1) {
      a->n_hijos[j] = 0; /* hoja */
      continue;
    }
    /* c[o] = inicio del octante o; c[8] = fin. 7 búsquedas, cada una desde
     * el corte anterior: O(8·log cuenta). Se guardan para escribir. */
    int *c = a->cortes + 9 * j;
    c[0] = ini;
    c[8] = fin;
    for (int o = 1; o < 8; o++)
      c[o] = primero_desde_octante(ps->claves, c[o - 1], fin, desp, o);
    int nh = 0;
    for (int o = 0; o < 8; o++)
      nh += c[o + 1] > c[o]; /* solo hijos no vacíos */
    a->n_hijos[j] = nh;
  }
}

int arbol_reservar_nivel(Arbol *a) {
  /*
   * Suma prefija exclusiva de n_hijos: desplazamiento de los hijos de cada
   * nodo dentro del nivel siguiente. Secuencial y con enteros basta: es una
   * suma por nodo de la frontera (unas 1,5N en todo el árbol), mucho menos
   * que las búsquedas de contar y la masa y el cm de escribir. Es la parte
   * serial de la construcción: v3 y v4 la miden aparte con --medir-reserva
   * (docs/ALGORITMO.md), que imprime en stderr su tiempo y su fracción de
   * construir_arbol. No es una fase del CSV de tiempos.
   */
  int total = 0;
  for (int j = 0; j < a->n_frontera; j++) {
    a->desplazamiento[j] = total;
    total += a->n_hijos[j];
  }
  int necesarios = a->n_nodos + total;
  if (necesarios > a->capacidad) {
    /* Al doble, o más si un nivel solo no cabe en el doble: así hay pocas
     * reservas aunque el árbol sea mucho más grande que la estimación. */
    int cap = 2 * a->capacidad;
    reservar_nodos(a, cap > necesarios ? cap : necesarios);
  }
  assert(necesarios <= a->capacidad); /* O(1): escribir_hijos no se sale */
  a->hijos = a->n_nodos;
  a->n_hijos_nivel = total;
  a->n_nodos = necesarios;
  return total;
}

void arbol_escribir_hijos(Arbol *a, const Particulas *ps, int j0, int j1) {
  for (int j = j0; j < j1; j++) {
    int nodo = a->frontera + j;
    int desde = a->desplazamiento[j];
    int hasta = desde + a->n_hijos[j];
    if (hasta == desde) {
      a->primer_hijo[nodo] = -1; /* hoja: sus cortes no se calcularon */
      continue;
    }
    int primero = a->hijos + desde, ultimo = a->hijos + hasta - 1;
    a->primer_hijo[nodo] = primero;
    const int *c = a->cortes + 9 * j;
    double lado = a->lado[nodo] / 2; /* exacto: dividir por 2 */
    int h = primero;
    for (int o = 0; o < 8; o++) {
      if (c[o + 1] == c[o])
        continue; /* octante vacío: no hay nodo */
      a->inicio[h] = c[o];
      a->cuenta[h] = c[o + 1] - c[o];
      a->lado[h] = lado;
      a->primer_hijo[h] = -1; /* provisional: lo fija el nivel siguiente */
      /* El último hijo continúa donde continuaría el padre, que ya está
       * fijo porque se escribió en el nivel anterior. */
      a->siguiente[h] = h < ultimo ? h + 1 : a->siguiente[nodo];
      masa_cm(a, ps, h);
      h++;
    }
  }
}

void arbol_avanzar_nivel(Arbol *a) {
  a->frontera = a->hijos;
  a->n_frontera = a->n_hijos_nivel;
  a->nivel++;
}

void arbol_construir(Arbol *a, const Particulas *ps) {
  double total[4];
  arbol_preparar(a, ps);
  prefijas_terminos(&a->pre, ps, 0, ps->n);
  prefijas_scan_bloque(&a->pre, 0, ps->n, total); /* un bloque: base 0 */
  arbol_escribir_raiz(a, ps);
  for (;;) {
    arbol_contar_hijos(a, ps, 0, a->n_frontera);
    if (arbol_reservar_nivel(a) == 0)
      break; /* el nivel siguiente queda vacío: todo son hojas */
    arbol_escribir_hijos(a, ps, 0, a->n_frontera);
    arbol_avanzar_nivel(a);
  }
}
