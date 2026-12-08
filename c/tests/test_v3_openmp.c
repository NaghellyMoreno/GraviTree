/*
 * test_v3_openmp.c: pruebas del Motor OpenMP (v3) contra el Motor secuencial.
 *
 * motor_secuencial es la referencia, con 1, 2, 3 y 4 hilos. Casi todo debe
 * dar exactamente lo mismo, bit a bit: cada partícula hace las mismas cuentas
 * en el mismo orden y solo cambia qué hilo las hace.
 *
 * La excepción son las sumas prefijas del árbol. Con p > 1 se suman por
 * bloques (un scan por hilo y después la base de cada bloque), en otro orden
 * que la secuencial, y la suma en coma flotante no es asociativa. Cambian en
 * los últimos dígitos la masa y el cm de las celdas de más de ARBOL_DIRECTO
 * partículas y, con θ > 0, las aceleraciones que las usan. Ahí se acepta un
 * error relativo de TOL_SUMAS; la estructura del árbol, que solo depende de
 * las claves, sigue siendo idéntica. Con p = 1 hay un solo bloque y todo es
 * bit a bit.
 *
 *  O1. ordenar: caja, claves, perm y las 10 columnas (uniforme, pares
 *      repetidos, y N = 3 y N = 1, con más hilos que partículas).
 *  O2. dos pasos con la nube reflejada entre ellos: perm se compone y sigue
 *      apuntando a la fila del archivo.
 *  O3. un paso completo (ordenar, árbol, aceleraciones, kick y drift) con
 *      θ = 0 (bit a bit: no se acepta ninguna celda, así que la masa y el cm
 *      no se usan) y θ = 0,5, en uniforme, pares repetidos y Plummer.
 *  O4. iniciar fija p hilos y lee --schedule y --chunk con param_extra.
 *  O5. construir_arbol contra arbol_construir: misma estructura bit a bit y
 *      masa y cm dentro de TOL_SUMAS (bit a bit con p = 1), también con
 *      grupos repetidos que obligan a crecer la memoria del árbol.
 *  O6. el ejecutable con --medir-reserva imprime en stderr la línea
 *      reserva_nivel,…,construccion,…,fraccion,… con la fracción en (0, 1);
 *      sin la opción, no la imprime; con un valor distinto de "1"
 *      ("0", "no" o "2") termina con código 2 y no la imprime.
 *
 * Las partículas se generan con semilla fija (sin io), con splitmix64 y
 * uniforme01 de apoyo/generadores, en el orden del archivo (perm identidad).
 * Se compila con $(OMPCC) -fopenmp (objetivo test-v3 del Makefile).
 */
#include "gravitree/arbol.h"
#include "gravitree/dominio.h"
#include "gravitree/motor.h"
#include "gravitree/versiones.h"

#include "apoyo/generadores.h"

#include <math.h>
#include <omp.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <sys/wait.h>

#define N_COLUMNAS 10
#define EPS 0.01
#define DT 0.001
/*
 * Error relativo aceptado cuando cambia el orden de las sumas prefijas. Una
 * suma de N términos acumula un error del orden de N·ε_máquina ≈ 2000 ·
 * 1,1e-16 ≈ 2e-13 relativo a la suma total; 1e-12 deja margen sin esconder
 * un error real, que se vería como 1e-3 o más.
 */
#define TOL_SUMAS 1e-12

static int fallas = 0;

static void revisar(const char *nombre, int condicion) {
  if (condicion) {
    printf("  ok    %s\n", nombre);
  } else {
    printf("  FALLA %s\n", nombre);
    fallas++;
  }
}

/* ---- partículas de prueba ---- */

/* Las 10 columnas de ps en un orden fijo, para recorrerlas con un for. */
static void columnas(const Particulas *ps, double *col[N_COLUMNAS]) {
  double *c[N_COLUMNAS] = {ps->x,  ps->y,  ps->z,  ps->vx, ps->vy,
                           ps->vz, ps->ax, ps->ay, ps->az, ps->m};
  memcpy(col, c, sizeof c);
}

/* Copia profunda: cada motor trabaja sobre su copia. */
static Particulas particulas_copiar(const Particulas *origen) {
  Particulas ps;
  particulas_reservar(&ps, origen->n);
  double *dest[N_COLUMNAS], *orig[N_COLUMNAS];
  columnas(&ps, dest);
  columnas(origen, orig);
  for (int c = 0; c < N_COLUMNAS; c++) {
    memcpy(dest[c], orig[c], origen->n * sizeof(double));
  }
  memcpy(ps.claves, origen->claves, origen->n * sizeof(uint64_t));
  memcpy(ps.perm, origen->perm, origen->n * sizeof(int));
  ps.caja = origen->caja;
  return ps;
}

/*
 * n partículas en [0, 1)³ en el orden del archivo: perm es la identidad, como
 * la deja io. Cada columna tiene valores distintos para que un error en
 * cualquiera se note; las masas, entre 0,5/n y 1,5/n. Con `pares`, las filas
 * 2j y 2j+1 son iguales: claves repetidas, para probar el desempate.
 */
static Particulas generar(int n, uint64_t semilla, int pares) {
  Particulas ps; /* reservar deja todo en cero, claves incluidas */
  particulas_reservar(&ps, n);
  double *col[N_COLUMNAS];
  columnas(&ps, col);
  for (int i = 0; i < n; i++) {
    int fuente = pares ? i - i % 2 : i;
    for (int c = 0; c < N_COLUMNAS; c++) {
      col[c][i] = fuente != i ? col[c][fuente] : uniforme01(&semilla);
    }
    if (fuente == i) {
      ps.m[i] = (0.5 + ps.m[i]) / n;
    }
    ps.perm[i] = i;
  }
  return ps;
}

/* Plummer de apoyo/generadores, con velocidades para que kick y drift
 * tengan trabajo (los generadores las dejan en cero). */
static Particulas generar_plummer_con_v(int n, uint64_t semilla) {
  Particulas ps = generar_plummer(n, semilla, 0.1, 0.0);
  for (int i = 0; i < n; i++) {
    ps.vx[i] = uniforme01(&semilla) - 0.5;
    ps.vy[i] = uniforme01(&semilla) - 0.5;
    ps.vz[i] = uniforme01(&semilla) - 0.5;
  }
  return ps;
}

/* 1 si a y b son idénticos: caja, claves, perm y las 10 columnas. */
static int iguales(const Particulas *a, const Particulas *b) {
  int n = a->n;
  if (n != b->n || memcmp(&a->caja, &b->caja, sizeof(Caja)) != 0 ||
      memcmp(a->claves, b->claves, n * sizeof(uint64_t)) != 0 ||
      memcmp(a->perm, b->perm, n * sizeof(int)) != 0) {
    return 0;
  }
  double *ca[N_COLUMNAS], *cb[N_COLUMNAS];
  columnas(a, ca);
  columnas(b, cb);
  for (int c = 0; c < N_COLUMNAS; c++) {
    if (memcmp(ca[c], cb[c], n * sizeof(double)) != 0) {
      return 0;
    }
  }
  return 1;
}

/* max |a − b| / max |b| de una columna; 0 si las dos son cero. */
static double error_columna(const double *a, const double *b, int n) {
  double dif = 0.0, escala = 0.0;
  for (int i = 0; i < n; i++) {
    dif = fmax(dif, fabs(a[i] - b[i]));
    escala = fmax(escala, fabs(b[i]));
  }
  return escala > 0.0 ? dif / escala : dif;
}

/*
 * 1 si a y b tienen el mismo orden (caja, claves, perm y masas bit a bit) y
 * posición, velocidad y aceleración dentro de TOL_SUMAS. Para θ > 0 y p > 1.
 */
static int cercanos(const Particulas *a, const Particulas *b) {
  int n = a->n;
  if (n != b->n || memcmp(&a->caja, &b->caja, sizeof(Caja)) != 0 ||
      memcmp(a->claves, b->claves, n * sizeof(uint64_t)) != 0 ||
      memcmp(a->perm, b->perm, n * sizeof(int)) != 0 ||
      memcmp(a->m, b->m, n * sizeof(double)) != 0) {
    return 0;
  }
  double *ca[N_COLUMNAS], *cb[N_COLUMNAS];
  columnas(a, ca);
  columnas(b, cb);
  for (int c = 0; c < N_COLUMNAS; c++) {
    if (!(error_columna(ca[c], cb[c], n) <= TOL_SUMAS)) {
      return 0;
    }
  }
  return 1;
}

/* ---- motores ---- */

static Parametros parametros(int p, double theta) {
  Parametros par = {0};
  par.input = "prueba";
  par.steps = 1;
  par.dt = DT;
  par.eps = EPS;
  par.theta = theta;
  par.p = p;
  return par;
}

/* Lo que hace simulacion en un paso, sin el primer medio kick. */
static void paso(const Motor *mo, Particulas *ps, Arbol *a) {
  mo->ordenar(ps);
  mo->construir_arbol(ps, a);
  mo->aceleraciones(a, ps);
  mo->kick(ps, DT / 2);
  mo->drift(ps, DT);
}

/* Copia de `archivo` con un paso de `mo` (o solo ordenar). */
static Particulas correr(const Motor *mo, const Parametros *par,
                         const Particulas *archivo, int solo_ordenar) {
  Particulas ps = particulas_copiar(archivo);
  mo->iniciar(par);
  if (solo_ordenar) {
    mo->ordenar(&ps);
  } else {
    Arbol *a = arbol_crear(ps.n);
    paso(mo, &ps, a);
    arbol_destruir(a);
  }
  mo->cerrar();
  return ps;
}

/* ---- pruebas ---- */

/* O1 y O3: motor_openmp con p = 1..4 igual a motor_secuencial. */
static void prueba_igual_a_secuencial(const char *nombre,
                                      const Particulas *archivo, double theta,
                                      int solo_ordenar) {
  Parametros par_sec = parametros(1, theta);
  Particulas ref = correr(&motor_secuencial, &par_sec, archivo, solo_ordenar);
  for (int p = 1; p <= 4; p++) {
    Parametros par = parametros(p, theta);
    Particulas ps = correr(&motor_openmp, &par, archivo, solo_ordenar);
    /* Bit a bit salvo cuando se usan las sumas prefijas por bloques: hace
     * falta un paso con árbol, θ > 0 y más de un bloque. */
    int exacto = solo_ordenar || theta == 0.0 || p == 1;
    char texto[160];
    snprintf(texto, sizeof texto, "%s, p = %d: %s", nombre, p,
             exacto ? "igual a la secuencial" : "secuencial ± TOL_SUMAS");
    revisar(texto, exacto ? iguales(&ps, &ref) : cercanos(&ps, &ref));
    particulas_destruir(&ps);
  }
  particulas_destruir(&ref);
}

static void prueba_ordenar(void) {
  struct {
    const char *nombre;
    int n, pares;
  } casos[] = {{"O1 ordenar, uniforme N = 2000", 2000, 0},
               {"O1 ordenar, pares repetidos N = 2000", 2000, 1},
               {"O1 ordenar, N = 3 (menos partículas que hilos)", 3, 0},
               {"O1 ordenar, N = 1", 1, 0}};
  for (size_t k = 0; k < sizeof casos / sizeof casos[0]; k++) {
    Particulas archivo = generar(casos[k].n, 42, casos[k].pares);
    prueba_igual_a_secuencial(casos[k].nombre, &archivo, 0.5, 1);
    particulas_destruir(&archivo);
  }
}

/*
 * O2: entre dos llamadas a ordenar la nube se refleja (x -> 1 - x, igual en
 * y y z), así que el orden Morton cambia por completo. Con 1 a 4 hilos, perm
 * tiene que quedar igual que en la secuencial después de los dos pasos.
 */
static void prueba_dos_pasos(int pares) {
  Particulas archivo = generar(2000, 7, pares);
  Particulas res[5];
  for (int p = 0; p <= 4; p++) { /* p = 0: la secuencial */
    const Motor *mo = p == 0 ? &motor_secuencial : &motor_openmp;
    Parametros par = parametros(p == 0 ? 1 : p, 0.5);
    res[p] = particulas_copiar(&archivo);
    mo->iniciar(&par);
    mo->ordenar(&res[p]);
    for (int k = 0; k < res[p].n; k++) {
      res[p].x[k] = 1.0 - res[p].x[k];
      res[p].y[k] = 1.0 - res[p].y[k];
      res[p].z[k] = 1.0 - res[p].z[k];
    }
    mo->ordenar(&res[p]);
    mo->cerrar();
  }
  for (int p = 1; p <= 4; p++) {
    char texto[128];
    snprintf(texto, sizeof texto,
             "O2 dos pasos%s, p = %d: perm sigue apuntando al archivo",
             pares ? " con pares" : "", p);
    revisar(texto, iguales(&res[p], &res[0]));
  }
  for (int p = 0; p <= 4; p++) {
    particulas_destruir(&res[p]);
  }
  particulas_destruir(&archivo);
}

static void prueba_paso_completo(void) {
  Particulas uniforme = generar(2000, 42, 0);
  Particulas pares = generar(2000, 42, 1);
  Particulas plummer = generar_plummer_con_v(2000, 5);
  double thetas[] = {0.0, 0.5};
  for (int k = 0; k < 2; k++) {
    char nombre[96];
    snprintf(nombre, sizeof nombre, "O3 paso, uniforme, θ = %.1f", thetas[k]);
    prueba_igual_a_secuencial(nombre, &uniforme, thetas[k], 0);
    snprintf(nombre, sizeof nombre, "O3 paso, pares, θ = %.1f", thetas[k]);
    prueba_igual_a_secuencial(nombre, &pares, thetas[k], 0);
    snprintf(nombre, sizeof nombre, "O3 paso, Plummer, θ = %.1f", thetas[k]);
    prueba_igual_a_secuencial(nombre, &plummer, thetas[k], 0);
  }
  particulas_destruir(&plummer);
  particulas_destruir(&pares);
  particulas_destruir(&uniforme);
}

/* 1 si los dos árboles tienen los mismos nodos: lo que solo depende de las
 * claves (inicio, cuenta, lado, primer_hijo y siguiente), bit a bit. */
static int misma_estructura(const Arbol *a, const Arbol *b) {
  size_t k = (size_t)a->n_nodos;
  return a->n_nodos == b->n_nodos &&
         memcmp(a->inicio, b->inicio, k * sizeof(int)) == 0 &&
         memcmp(a->cuenta, b->cuenta, k * sizeof(int)) == 0 &&
         memcmp(a->primer_hijo, b->primer_hijo, k * sizeof(int)) == 0 &&
         memcmp(a->siguiente, b->siguiente, k * sizeof(int)) == 0 &&
         memcmp(a->lado, b->lado, k * sizeof(double)) == 0;
}

/* Mayor error de masa (relativo a la del nodo) y de cm (relativo al lado de
 * la raíz) entre dos árboles con la misma estructura. */
static double error_masa_cm(const Arbol *a, const Arbol *b) {
  double err = 0.0;
  for (int k = 0; k < a->n_nodos; k++) {
    err = fmax(err, fabs(a->masa[k] - b->masa[k]) / b->masa[k]);
    err = fmax(err, fabs(a->cm_x[k] - b->cm_x[k]) / b->lado[0]);
    err = fmax(err, fabs(a->cm_y[k] - b->cm_y[k]) / b->lado[0]);
    err = fmax(err, fabs(a->cm_z[k] - b->cm_z[k]) / b->lado[0]);
  }
  return err;
}

/* O5: construir_arbol de v3 contra arbol_construir del dominio, sobre las
 * partículas ya ordenadas por la secuencial. */
static void prueba_arbol(const char *nombre, const Particulas *archivo) {
  Parametros par_sec = parametros(1, 0.5);
  Particulas ps = correr(&motor_secuencial, &par_sec, archivo, 1);
  Arbol *ref = arbol_crear(ps.n);
  arbol_construir(ref, &ps);
  for (int p = 1; p <= 4; p++) {
    Parametros par = parametros(p, 0.5);
    /* Capacidad para 1 partícula: obliga a crecer la memoria, como en el
     * primer paso de una simulación con partículas repetidas. */
    Arbol *a = arbol_crear(1);
    motor_openmp.iniciar(&par);
    motor_openmp.construir_arbol(&ps, a);
    motor_openmp.cerrar();
    int estructura = misma_estructura(a, ref);
    double err = estructura ? error_masa_cm(a, ref) : INFINITY;
    char texto[160];
    snprintf(texto, sizeof texto,
             "O5 árbol, %s, p = %d: %d nodos, estructura igual, masa y cm "
             "%s (error %.1e)",
             nombre, p, ref->n_nodos, p == 1 ? "bit a bit" : "± TOL_SUMAS",
             err);
    revisar(texto, estructura && (p == 1 ? err == 0.0 : err <= TOL_SUMAS));
    arbol_destruir(a);
  }
  arbol_destruir(ref);
  particulas_destruir(&ps);
}

static void prueba_arboles(void) {
  Particulas uniforme = generar(2000, 42, 0);
  Particulas pares = generar(2000, 42, 1);
  Particulas plummer = generar_plummer_con_v(2000, 5);
  /* 500 únicas y 100 grupos de 5 idénticas: cadenas hasta el nivel 21. */
  Particulas repetidas = generar_repetidas(500, 100, 5, 9);
  Particulas tres = generar(3, 42, 0);
  Particulas una = generar(1, 42, 0);
  prueba_arbol("uniforme N = 2000", &uniforme);
  prueba_arbol("pares repetidos", &pares);
  prueba_arbol("Plummer", &plummer);
  prueba_arbol("grupos de 5 repetidas", &repetidas);
  prueba_arbol("N = 3", &tres);
  prueba_arbol("N = 1", &una);
  particulas_destruir(&una);
  particulas_destruir(&tres);
  particulas_destruir(&repetidas);
  particulas_destruir(&plummer);
  particulas_destruir(&pares);
  particulas_destruir(&uniforme);
}

/* O4: lo que iniciar deja fijado en OpenMP. */
static void revisar_iniciar(const char *nombre, Parametros *par,
                            omp_sched_t tipo, int chunk) {
  motor_openmp.iniciar(par);
  omp_sched_t tipo_leido;
  int chunk_leido;
  omp_get_schedule(&tipo_leido, &chunk_leido);
  char texto[128];
  snprintf(texto, sizeof texto, "O4 %s: %d hilos, schedule y chunk", nombre,
           par->p);
  revisar(texto, omp_get_max_threads() == par->p && tipo_leido == tipo &&
                     chunk_leido == chunk);
  motor_openmp.cerrar();
}

static void prueba_iniciar(void) {
  Parametros par = parametros(3, 0.5);
  revisar_iniciar("por defecto (dynamic, 64)", &par, omp_sched_dynamic, 64);

  par.p = 2;
  par.n_extra = 2;
  par.extra[0] = (ParamExtra){"schedule", "static"};
  par.extra[1] = (ParamExtra){"chunk", "10"};
  revisar_iniciar("--schedule static --chunk 10", &par, omp_sched_static, 10);

  par.n_extra = 3; /* si una opción se repite, gana la última */
  par.extra[2] = (ParamExtra){"schedule", "dynamic"};
  revisar_iniciar("--schedule repetido", &par, omp_sched_dynamic, 10);
}

/* ---- O6: --medir-reserva en el ejecutable ---- */

#define BINARIO_V3 "build/omp/gravitree_openmp"
#define RUTA_GOLDEN "tests/golden/ic_2000.txt"
#define PREFIJO_RESERVA "reserva_nivel,"

/*
 * Corre el ejecutable con el golden y las opciones `extra`. Lee su stderr
 * (stdout va a /dev/null), cuenta en *veces las líneas que empiezan con
 * PREFIJO_RESERVA y guarda la última en `linea` ("" si no hay). Devuelve el
 * código de salida, o -1 si no se pudo correr.
 */
static int correr_v3(const char *extra, char *linea, size_t tam, int *veces) {
  char orden[512];
  snprintf(orden, sizeof orden,
           "%s --input %s --steps 2 -p 2 %s 2>&1 >/dev/null", BINARIO_V3,
           RUTA_GOLDEN, extra);
  linea[0] = '\0';
  *veces = 0;
  FILE *f = popen(orden, "r");
  if (f == NULL) {
    return -1;
  }
  char buf[512];
  while (fgets(buf, sizeof buf, f) != NULL) {
    if (strncmp(buf, PREFIJO_RESERVA, strlen(PREFIJO_RESERVA)) == 0) {
      snprintf(linea, tam, "%s", buf);
      (*veces)++;
    }
  }
  int s = pclose(f);
  return WIFEXITED(s) ? WEXITSTATUS(s) : -1;
}

/*
 * Con --medir-reserva, cerrar imprime una línea
 *   reserva_nivel,<s>,construccion,<s>,fraccion,<reserva/construccion>
 * en stderr. reserva_nivel es parte de construir_arbol, así que la fracción
 * está en (0, 1). Sin la opción no se mide nada y la línea no aparece. Con
 * un valor ("0", "no", "2") el programa termina con código 2 antes de medir.
 */
static void prueba_medir_reserva(void) {
  char linea[512];
  int veces;
  int codigo = correr_v3("--medir-reserva", linea, sizeof linea, &veces);
  revisar("O6 --medir-reserva: termina con código 0", codigo == 0);
  revisar("O6 --medir-reserva: una línea reserva_nivel en stderr", veces == 1);

  double reserva = 0.0, construccion = 0.0, fraccion = 0.0;
  int leidos = sscanf(linea, "reserva_nivel,%lf,construccion,%lf,fraccion,%lf",
                      &reserva, &construccion, &fraccion);
  revisar("O6 formato reserva_nivel,<s>,construccion,<s>,fraccion,<f>",
          leidos == 3);
  printf("        reserva %.3e s, construcción %.3e s, fracción %.3f\n",
         reserva, construccion, fraccion);
  revisar("O6 reserva > 0 y fracción en (0, 1)",
          leidos == 3 && reserva > 0.0 && fraccion > 0.0 && fraccion < 1.0);
  revisar("O6 fracción = reserva / construccion",
          leidos == 3 && construccion > 0.0 &&
              fabs(fraccion - reserva / construccion) <= 1e-12);

  codigo = correr_v3("", linea, sizeof linea, &veces);
  revisar("O6 sin la opción: código 0 y ninguna línea reserva_nivel",
          codigo == 0 && veces == 0);

  /* Solo vale la forma sin valor ("1"): otro valor es un parámetro inválido,
   * como un --schedule desconocido. */
  const char *invalidas[] = {"--medir-reserva 0", "--medir-reserva no",
                             "--medir-reserva 2"};
  for (size_t k = 0; k < sizeof invalidas / sizeof invalidas[0]; k++) {
    codigo = correr_v3(invalidas[k], linea, sizeof linea, &veces);
    char texto[128];
    snprintf(texto, sizeof texto,
             "O6 %s: código 2 y ninguna línea reserva_nivel", invalidas[k]);
    revisar(texto, codigo == 2 && veces == 0);
  }
}

int main(void) {
  printf("test_v3_openmp\n");
  prueba_ordenar();
  prueba_dos_pasos(0);
  prueba_dos_pasos(1);
  prueba_paso_completo();
  prueba_iniciar();
  prueba_arboles();
  prueba_medir_reserva();
  if (fallas > 0) {
    printf("test_v3_openmp: %d fallas\n", fallas);
    return 1;
  }
  printf("test_v3_openmp: todo bien\n");
  return 0;
}
