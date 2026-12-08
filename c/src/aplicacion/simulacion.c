/*
 * simulacion.c: el leapfrog kick–drift–kick sobre el puerto Motor.
 *
 * Capa 2 (aplicación). Sigue el pseudocódigo de docs/ARQUITECTURA.md («El
 * paso de tiempo»). Solo conoce el dominio, el Motor, medicion y el puerto
 * Salidas: nunca nombra una versión ni abre un archivo.
 */
#include "gravitree/simulacion.h"

#include "gravitree/arbol.h"
#include "gravitree/dominio.h"
#include "gravitree/medicion.h"

#include <stddef.h>

/*
 * Cronómetro de una llamada al Motor. Guarda también la comunicación
 * acumulada al empezar: lo que la versión sume con medicion_sumar durante la
 * llamada es comunicación interna y no cuenta en la fase de la llamada.
 */
typedef struct {
  double t0, c0;
} Marca;

static Marca marcar(void) {
  return (Marca){medicion_reloj(), medicion_leer(FASE_COMUNICACION)};
}

/* Suma la llamada a t: (tiempo − Δc) a su fase y Δc a comunicacion. */
static void anotar(double t[FASE_CANTIDAD], Fase fase, Marca m) {
  double total = medicion_reloj() - m.t0;
  double com = medicion_leer(FASE_COMUNICACION) - m.c0;
  t[fase] += total - com;
  t[FASE_COMUNICACION] += com;
}

/* ordenar → construir_arbol → aceleraciones, cada una en su fase. */
static void fuerzas(const Motor *m, Particulas *ps, Arbol *a,
                    double t[FASE_CANTIDAD]) {
  Marca c = marcar();
  m->ordenar(ps);
  anotar(t, FASE_ORDEN, c);
  c = marcar();
  m->construir_arbol(ps, a);
  anotar(t, FASE_CONSTRUCCION, c);
  c = marcar();
  m->aceleraciones(a, ps);
  anotar(t, FASE_RECORRIDO, c);
}

static void kick_medido(const Motor *m, Particulas *ps, double dt_medio,
                        double t[FASE_CANTIDAD]) {
  Marca c = marcar();
  m->kick(ps, dt_medio);
  anotar(t, FASE_INTEGRACION, c);
}

/* Las aceleraciones del paso 0; sin cronometrar, es solo para verificar. */
static int volcar_acc(const Motor *m, Particulas *ps, const Salidas *sal) {
  if (sal == NULL || sal->guardar_acc == NULL)
    return 0;
  if (m->reunir != NULL)
    m->reunir(ps);
  return sal->guardar_acc(sal->ctx, ps);
}

/*
 * Una fila de energía, sin cronometrar. Se llama después del segundo kick:
 * ahí posiciones y velocidades corresponden al mismo instante. El árbol es
 * el del paso, construido con las posiciones de ahora (el kick no las
 * mueve), salvo si hay reunir.
 */
static int escribir_energia(const Motor *m, const Parametros *par,
                            Particulas *ps, const Arbol *a, const Salidas *sal,
                            int paso) {
  if (sal == NULL || sal->escribir_energia == NULL)
    return 0;
  if (m->reunir != NULL)
    m->reunir(ps);
  int n = ps->n;
  double k = cinetica(ps, 0, n);
  double w;
  if (n <= ENERGIA_N_DIRECTA) {
    w = potencial_directa(ps, 0, n, par->eps);
  } else if (m->reunir != NULL) {
    /*
     * reunir cambió ps, así que el árbol del paso ya no lo describe (en MPI
     * es el árbol local de un proceso): se construye uno temporal de las
     * reunidas, con las claves y la caja que dejó reunir. Tampoco se
     * cronometra.
     */
    Arbol *reunidas = arbol_crear(n);
    arbol_construir(reunidas, ps);
    w = potencial_bh(reunidas, ps, 0, n, par->theta, par->eps);
    arbol_destruir(reunidas);
  } else {
    w = potencial_bh(a, ps, 0, n, par->theta, par->eps);
  }
  return sal->escribir_energia(sal->ctx, paso, k, w);
}

/* Las 5 filas de un paso, en el orden de Fase, y t vuelve a 0. */
static int escribir_tiempos(const Salidas *sal, int paso,
                            double t[FASE_CANTIDAD]) {
  int r = 0;
  if (sal != NULL && sal->escribir_tiempo != NULL)
    for (int f = 0; f < FASE_CANTIDAD && r == 0; f++)
      r = sal->escribir_tiempo(sal->ctx, paso, medicion_nombre((Fase)f), t[f]);
  for (int f = 0; f < FASE_CANTIDAD; f++)
    t[f] = 0.0;
  return r;
}

int simulacion_ejecutar(const Motor *m, const Parametros *par, Particulas *ps,
                        const Salidas *sal) {
  double t[FASE_CANTIDAD] = {0};
  medicion_reiniciar();
  m->iniciar(par);
  Arbol *a = arbol_crear(ps->n);

  /* Paso 0: aceleraciones antes del primer kick. */
  fuerzas(m, ps, a, t);
  int r = volcar_acc(m, ps, sal);
  if (r == 0)
    r = escribir_energia(m, par, ps, a, sal, 0);

  /*
   * Las filas de tiempos de un paso se escriben al empezar el siguiente:
   * el reunir final, que va después del bucle, es parte del último paso.
   */
  for (int paso = 1; paso <= par->steps && r == 0; paso++) {
    r = escribir_tiempos(sal, paso - 1, t);
    if (r != 0)
      break;
    kick_medido(m, ps, par->dt / 2, t);
    Marca c = marcar();
    m->drift(ps, par->dt);
    anotar(t, FASE_INTEGRACION, c);
    fuerzas(m, ps, a, t);
    kick_medido(m, ps, par->dt / 2, t);
    r = escribir_energia(m, par, ps, a, sal, paso);
  }

  if (r == 0) {
    if (m->reunir != NULL) {
      Marca c = marcar();
      m->reunir(ps);
      anotar(t, FASE_COMUNICACION, c);
    }
    r = escribir_tiempos(sal, par->steps, t);
  }

  m->cerrar();
  arbol_destruir(a);
  return r;
}
