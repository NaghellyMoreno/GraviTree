/*
 * dominio.h: tipos del dominio de GraviTree.
 *
 * Capa 1 (dominio): sin E/S ni paralelismo. Este archivo no incluye nada
 * de aplicacion, adaptadores ni versiones.
 *
 * Índices y punteros:
 *  - Las funciones del dominio reciben las partículas como parámetro
 *    (const Particulas *ps). Arbol NO guarda punteros a las partículas.
 *  - i, inicio y cuenta son índices del arreglo ORDENADO POR MORTON, el
 *    orden que deja ordenar(). perm traduce al orden original del archivo:
 *    la partícula en la posición k es la fila perm[k] del archivo.
 *
 * Ver docs/ARQUITECTURA.md («Qué guarda Particulas») y docs/ALGORITMO.md.
 */
#ifndef GRAVITREE_DOMINIO_H
#define GRAVITREE_DOMINIO_H

#include <stdint.h>

/* Cubo raíz del octree: esquina mínima y lado. */
typedef struct {
  double min_x, min_y, min_z;
  double lado;
} Caja;

/*
 * Partículas como estructura de arreglos: un arreglo de n elementos por
 * componente. Todos los arreglos están en orden Morton después de ordenar().
 */
typedef struct {
  int n;                /* número de partículas (en MPI, las locales) */
  double *x, *y, *z;    /* posición */
  double *vx, *vy, *vz; /* velocidad */
  double *ax, *ay, *az; /* aceleración */
  double *m;            /* masa */
  uint64_t *claves;     /* Morton de 63 bits, ordenadas; las escribe ordenar */
  /* perm[k] = índice original de la posición k; la escribe ordenar */
  int *perm;
  /* cubo raíz de este paso; lo escribe ordenar */
  Caja caja;
} Particulas;

/* Se define en arbol.h; aquí solo se declara para poder usar punteros. */
typedef struct Arbol Arbol;

/* ---- particulas.c ---- */

/*
 * Llena el struct de quien llama: ps->n = n y un arreglo de n elementos,
 * en cero, para x, y, z, vx, vy, vz, ax, ay, az, m, claves y perm. perm no
 * se llena (quien lee el archivo pone la identidad). Requiere n >= 1;
 * sin memoria, aborta. Solo reserva: no hace E/S.
 */
void particulas_reservar(Particulas *ps, int n);

/*
 * Libera los arreglos, no el struct, y deja ps en cero. Se puede llamar
 * dos veces o sobre un struct en cero.
 */
void particulas_destruir(Particulas *ps);

/* ---- caja.c ---- */

/*
 * Cubo mínimo que contiene a las ps->n partículas: esquina en el mínimo de
 * cada eje y lado igual a la mayor extensión, con un margen relativo de
 * 1e-12 para que el máximo quede adentro pese al redondeo. Si todas las
 * partículas coinciden (extensión 0), el lado es 1. Requiere ps->n >= 1.
 */
Caja caja_raiz(const Particulas *ps);

/* ---- morton.c ---- */

#define MORTON_BITS 21 /* bits por eje; la clave usa 3 * 21 = 63 bits */

/* Separa los 21 bits bajos de v dejando dos ceros entre cada uno. */
uint64_t expandir_bits(uint32_t v);

/*
 * claves[i] = clave Morton de la partícula i, para i en [desde, hasta).
 * Bit 3k = bit k de x, bit 3k+1 = bit k de y, bit 3k+2 = bit k de z.
 */
void claves_morton(const Particulas *ps, Caja caja, int desde, int hasta,
                   uint64_t *claves);

/* ---- scan.c ---- */

/*
 * Suma prefija INCLUSIVA local de [desde, hasta):
 * salida[k] = entrada[desde] + ... + entrada[k]. Devuelve el total del
 * bloque (0 si está vacío). entrada y salida pueden ser el mismo arreglo.
 */
double scan_bloque(const double *entrada, double *salida, int desde, int hasta);

/* Le suma base a salida[k] para k en [desde, hasta). */
void scan_desplazar(double *salida, int desde, int hasta, double base);

/* ---- prefijas.c ---- */

/*
 * Sumas prefijas EXCLUSIVAS, en orden Morton, de longitud n+1 con P[0] = 0:
 *   m[k]  = m_0 + ... + m_{k-1}
 *   mx[k] = m_0·(x_0 − cx) + ... (igual en y y z)
 * Los momentos son relativos al centro (cx, cy, cz) de la caja raíz: así los
 * términos son pequeños y la resta de dos prefijas cancela menos.
 * La masa de [i0, i1) es m[i1] − m[i0].
 */
typedef struct {
  int capacidad;            /* partículas que caben (los arreglos tienen +1) */
  double cx, cy, cz;        /* centro de la caja raíz de este paso */
  double *m, *mx, *my, *mz; /* capacidad + 1 elementos cada uno */
} Prefijas;

/* Reserva espacio para n_max partículas (n_max >= 1). */
void prefijas_crear(Prefijas *pre, int n_max);
void prefijas_destruir(Prefijas *pre);

/*
 * Primer paso, secuencial y O(1) salvo si crece: asegura espacio para ps->n,
 * toma el centro de ps->caja y pone P[0] = 0.
 */
void prefijas_preparar(Prefijas *pre, const Particulas *ps);

/* Escribe en P[k+1] los términos de la partícula k, para k en [desde, hasta).
 */
void prefijas_terminos(Prefijas *pre, const Particulas *ps, int desde,
                       int hasta);

/*
 * Suma prefija inclusiva local de los términos de [desde, hasta), con
 * scan_bloque. total[0..3] = totales del bloque en m, mx, my, mz.
 */
void prefijas_scan_bloque(Prefijas *pre, int desde, int hasta, double total[4]);

/* Le suma base[0..3] al bloque [desde, hasta), con scan_desplazar. */
void prefijas_desplazar(Prefijas *pre, int desde, int hasta,
                        const double base[4]);

/* Versión secuencial: preparar, términos y un solo bloque [0, n). */
void prefijas_calcular(Prefijas *pre, const Particulas *ps);

/*
 * Masa y centro de masa de [i0, i1) por diferencia de prefijas, en O(1).
 * Requiere i0 < i1 y masa > 0.
 */
void prefijas_rango(const Prefijas *pre, int i0, int i1, double *masa,
                    double cm[3]);

/* ---- orden.c ---- */

/*
 * perm[k] = índice de la k-ésima clave más pequeña, con qsort. Con claves
 * iguales gana el índice menor (orden estable). Solo la versión secuencial.
 */
void ordenar_por_clave(const uint64_t *claves, int n, int *perm);

#define RADIX_BITS 8                    /* bits por pasada */
#define RADIX_DIGITOS (1 << RADIX_BITS) /* 256 valores de dígito */
#define RADIX_PASADAS 8                 /* 8 pasadas x 8 bits = 64 bits */

/*
 * hist[d] = cuántas claves de [desde, hasta) tienen el dígito
 * (clave >> desplazamiento) & 0xFF igual a d. Pone hist en cero primero.
 */
void radix_histograma(const uint64_t *claves, int desplazamiento, int desde,
                      int hasta, int hist[RADIX_DIGITOS]);

/*
 * Copia cada elemento k de [desde, hasta) a la posición inicio_dig[d] de
 * claves_dest y perm_dest, con d su dígito, y avanza inicio_dig[d]. Recorre
 * el trozo en orden: la pasada es estable. inicio_dig queda modificado.
 */
void radix_dispersar(const uint64_t *claves, const int *perm,
                     int desplazamiento, int desde, int hasta,
                     int inicio_dig[RADIX_DIGITOS], uint64_t *claves_dest,
                     int *perm_dest);

/* destino[k] = origen[perm[k]] para k en [desde, hasta). */
void permutar(const double *origen, const int *perm, int desde, int hasta,
              double *destino);

/* ---- fuerzas.c ---- */

/*
 * Núcleo, con G = 1: la masa m en p acelera a i con m·d / (|d|² + ε²)^(3/2),
 * d = p − x_i. Es el mismo para partículas y para monopolos de celda.
 * Todos los índices son del arreglo ordenado por Morton.
 */

/*
 * Verdadero si la celda nodo se puede usar como una sola masa para i:
 * falso si la celda contiene a i (para cualquier θ); si no, lado² < θ²·r²,
 * con r la distancia de i al centro de masa de la celda. Con θ = 0 nunca.
 */
int celda_aceptable(const Arbol *a, const Particulas *ps, int nodo, int i,
                    double theta);

/*
 * Aceleración de i por recorrido sin pila desde la raíz: acc[0..2]. Si
 * interacciones no es NULL, escribe ahí cuántas celdas aceptadas y
 * partículas sumó. Con θ = 0 son exactamente N − 1.
 */
void acc_particula(const Arbol *a, const Particulas *ps, int i, double theta,
                   double eps, double acc[3], int *interacciones);

/*
 * acc_particula para i en [desde, hasta): escribe ps->ax/ay/az[i] y, si
 * interacciones (longitud ps->n) no es NULL, interacciones[i]. Cada i
 * escribe solo sus posiciones: los hilos se reparten subrangos.
 */
void acc_rango(const Arbol *a, Particulas *ps, int desde, int hasta,
               double theta, double eps, int *interacciones);

/*
 * acc_rango sobre una lista: acc_particula para i = indices[k], con k en
 * [desde, hasta). Escribe ps->ax/ay/az[i] y, si interacciones (longitud
 * ps->n) no es NULL, interacciones[i]. El rango es de la lista; los índices
 * no se repiten, así que cada i escribe solo sus posiciones. La usa v2: en
 * su árbol combinado las partículas locales no son contiguas.
 */
void acc_indices(const Arbol *a, Particulas *ps, const int *indices, int desde,
                 int hasta, double theta, double eps, int *interacciones);

/*
 * Suma directa O(N²) para i en [desde, hasta), sobre las N fuentes y
 * saltando j == i. Escribe ps->ax/ay/az[i]. Es la referencia de las pruebas.
 */
void acc_directa(Particulas *ps, int desde, int hasta, double eps);

/* ---- esencial.c ---- */

/*
 * Árbol esencial (LET) de MPI, como geometría pura: decide qué celdas del
 * árbol local necesita un proceso remoto, sin enviar nada.
 */

/* Caja alineada con los ejes, con lados que pueden ser distintos. */
typedef struct {
  double min_x, min_y, min_z;
  double max_x, max_y, max_z;
} CajaEjes;

/* Caja ajustada a las partículas [desde, hasta), sin margen. desde < hasta.
 */
void caja_ajustada(const Particulas *ps, int desde, int hasta, CajaEjes *caja);

/* Distancia euclídea mínima del punto a la caja; 0 si está adentro. */
double distancia_a_caja(double x, double y, double z, CajaEjes caja);

/*
 * Recorre el árbol local sin pila contra la caja de un proceso remoto, con
 * d = distancia_a_caja(cm, caja). Devuelve dos listas de índices de nodo:
 *  - celdas: aceptadas (lado² < θ²·d²); se envían como (masa, cm).
 *  - hojas: hojas a las que se llegó sin aceptarlas; se envían sus
 *    partículas [inicio, inicio+cuenta).
 * Escribe a lo sumo cap_celdas y cap_hojas índices y deja en *n_celdas y
 * *n_hojas cuántos hacen falta. Con cap = 0 (y punteros NULL) solo cuenta:
 * el llamador reserva y vuelve a llamar.
 */
void celdas_para_caja(const Arbol *a, CajaEjes caja, double theta, int *celdas,
                      int cap_celdas, int *n_celdas, int *hojas, int cap_hojas,
                      int *n_hojas);

/* ---- integrador.c ---- */

/*
 * Medias etapas del leapfrog kick–drift–kick, para i en [desde, hasta).
 * Cada i escribe solo sus posiciones. El bucle de pasos es de simulacion.
 */

/* v += a · dt_medio */
void kick(Particulas *ps, double dt_medio, int desde, int hasta);

/* x += v · dt */
void drift(Particulas *ps, double dt, int desde, int hasta);

/* ---- energia.c ---- */

/*
 * Energías parciales sobre [desde, hasta), con G = 1: cada función devuelve
 * la suma de su rango y quien llama suma los rangos. El potencial usa el
 * mismo núcleo suavizado que fuerzas: φ_i = −Σ_{j≠i} m_j / √(r² + ε²).
 */

/*
 * Con N <= ENERGIA_N_DIRECTA, simulacion calcula el potencial con
 * potencial_directa (exacto, O(N²)); con más, con potencial_bh y el θ de la
 * corrida. Ver docs/ALGORITMO.md, módulo `energia`.
 */
#define ENERGIA_N_DIRECTA 5000

/* Σ ½·m_i·|v_i|² para i en [desde, hasta). */
double cinetica(const Particulas *ps, int desde, int hasta);

/*
 * −½ Σ_{i∈[desde,hasta)} Σ_{j≠i} m_i·m_j / √(r² + ε²), sobre las N fuentes.
 * Con ε = 0 y r = 0 el término no se suma.
 */
double potencial_directa(const Particulas *ps, int desde, int hasta,
                         double eps);

/*
 * ½ Σ_{i∈[desde,hasta)} m_i·φ_i, con φ_i por el mismo recorrido sin pila y
 * el mismo celda_aceptable que acc_particula. Con θ = 0 es igual a
 * potencial_directa.
 */
double potencial_bh(const Arbol *a, const Particulas *ps, int desde, int hasta,
                    double theta, double eps);

#endif /* GRAVITREE_DOMINIO_H */
