/*
 * test_io.c: pruebas de los adaptadores io y tiempos_csv, y del constructor
 * de Particulas del dominio.
 *
 * Los archivos temporales van en una carpeta propia bajo build/tmp,
 * que se borra al terminar. Los mensajes de stderr se capturan en un
 * archivo para revisar el número de línea que reporta leer_particulas.
 */
#include "gravitree/dominio.h"
#include "gravitree/io.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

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

/* ---- archivos temporales ---- */

#define CARPETA_PRUEBAS "build/tmp"

static char carpeta[512];

/* Ruta de un archivo dentro de la carpeta temporal. */
static const char *ruta_tmp(char *buf, size_t tam, const char *nombre) {
  snprintf(buf, tam, "%s/%s", carpeta, nombre);
  return buf;
}

static void escribir_texto(const char *ruta, const char *texto) {
  FILE *f = fopen(ruta, "w");
  if (f == NULL) {
    perror(ruta);
    exit(1);
  }
  fputs(texto, f);
  fclose(f);
}

/* Lee un archivo entero en un búfer terminado en '\0' (hay que liberarlo). */
static char *leer_todo(const char *ruta, long *tam) {
  FILE *f = fopen(ruta, "rb");
  if (f == NULL) {
    *tam = -1;
    return NULL;
  }
  fseek(f, 0, SEEK_END);
  *tam = ftell(f);
  fseek(f, 0, SEEK_SET);
  char *buf = malloc((size_t)*tam + 1);
  size_t leidos = fread(buf, 1, (size_t)*tam, f);
  buf[leidos] = '\0';
  fclose(f);
  return buf;
}

/*
 * Corre leer_particulas con stderr redirigido a un archivo y deja en
 * mensaje lo que imprimió. Así se revisa el número de línea reportado.
 */
static int leer_capturando(const char *ruta, Particulas *ps, char *mensaje,
                           size_t tam) {
  char ruta_err[600];
  ruta_tmp(ruta_err, sizeof ruta_err, "stderr.txt");
  fflush(stderr);
  int copia = dup(fileno(stderr));
  if (freopen(ruta_err, "w", stderr) == NULL) {
    exit(1);
  }
  int r = leer_particulas(ruta, ps);
  fflush(stderr);
  dup2(copia, fileno(stderr));
  close(copia);
  clearerr(stderr);
  long n;
  char *texto = leer_todo(ruta_err, &n);
  snprintf(mensaje, tam, "%s", texto ? texto : "");
  free(texto);
  remove(ruta_err);
  return r;
}

/* Verdadero si todos los punteros de ps son NULL y n es 0. */
static int en_cero(const Particulas *ps) {
  return ps->n == 0 && ps->x == NULL && ps->y == NULL && ps->z == NULL &&
         ps->vx == NULL && ps->vy == NULL && ps->vz == NULL && ps->ax == NULL &&
         ps->ay == NULL && ps->az == NULL && ps->m == NULL &&
         ps->claves == NULL && ps->perm == NULL;
}

/* Cuenta las líneas de un texto y revisa cuántas comas tiene cada una. */
static void revisar_csv(const char *nombre, const char *texto,
                        const char *cabecera, int filas, int columnas) {
  char buf[200];
  size_t largo = strlen(cabecera);
  snprintf(buf, sizeof buf, "%s: cabecera exacta", nombre);
  revisar(buf, strncmp(texto, cabecera, largo) == 0 && texto[largo] == '\n');

  int lineas = 0, columnas_bien = 1, sin_comillas = 1;
  const char *p = texto;
  while (*p != '\0') {
    const char *fin = strchr(p, '\n');
    if (fin == NULL) {
      fin = p + strlen(p);
    }
    int comas = 0;
    for (const char *c = p; c < fin; c++) {
      comas += *c == ',';
      if (*c == '"' || *c == ' ') {
        sin_comillas = 0;
      }
    }
    if (comas != columnas - 1) {
      columnas_bien = 0;
    }
    lineas++;
    p = *fin == '\n' ? fin + 1 : fin;
  }
  snprintf(buf, sizeof buf, "%s: %d filas además de la cabecera", nombre,
           filas);
  revisar(buf, lineas == filas + 1);
  snprintf(buf, sizeof buf, "%s: %d columnas en cada fila", nombre, columnas);
  revisar(buf, columnas_bien);
  snprintf(buf, sizeof buf, "%s: sin comillas ni espacios", nombre);
  revisar(buf, sin_comillas);
}

/* ---- IO1: el golden ---- */

static void test_golden(void) {
  printf("IO1: lectura del golden\n");
  Particulas ps = {0};
  int r = leer_particulas(RUTA_GOLDEN, &ps);
  revisar("IO1: devuelve IO_OK", r == IO_OK);
  if (r != IO_OK) {
    return;
  }
  revisar("IO1: N = 2000", ps.n == 2000);

  double suma = 0.0;
  for (int k = 0; k < ps.n; k++) {
    suma += ps.m[k];
  }
  revisar("IO1: Σm = 1 (1e-12)", fabs(suma - 1.0) <= 1e-12);

  /* Literales copiados del archivo: el compilador los redondea igual. */
  revisar("IO1: primera fila igual al texto",
          ps.x[0] == 0.77395604855596334 && ps.y[0] == 0.43887843975205232 &&
              ps.z[0] == 0.85859791991138246 && ps.vx[0] == 0.0 &&
              ps.vy[0] == 0.0 && ps.vz[0] == 0.0 &&
              ps.m[0] == 0.00050000000000000001);
  int u = ps.n - 1;
  revisar("IO1: última fila igual al texto",
          ps.x[u] == 0.81593106219924949 && ps.y[u] == 0.86123734201845425 &&
              ps.z[u] == 0.8188438849424412 && ps.vx[u] == 0.0 &&
              ps.vy[u] == 0.0 && ps.vz[u] == 0.0 &&
              ps.m[u] == 0.00050000000000000001);

  int identidad = 1, acc_cero = 1;
  for (int k = 0; k < ps.n; k++) {
    identidad &= ps.perm[k] == k;
    acc_cero &= ps.ax[k] == 0.0 && ps.ay[k] == 0.0 && ps.az[k] == 0.0;
  }
  revisar("IO1: perm es la identidad", identidad);
  revisar("IO1: ax, ay, az en 0", acc_cero);
  revisar("IO1: claves reservadas", ps.claves != NULL);
  particulas_destruir(&ps);
}

/* ---- IO2: formato flexible y errores ---- */

static void test_formato(void) {
  printf("IO2: comentarios, espacios y errores\n");
  char ruta[600], mensaje[1024];

  /* Comentarios, vacías, solo espacios, tabuladores y CRLF. */
  ruta_tmp(ruta, sizeof ruta, "flexible.txt");
  escribir_texto(ruta, "# cabecera\n"
                       "\n"
                       "   \t  \n"
                       "  # comentario con sangría\n"
                       "1 2 3 4 5 6 0.5\n"
                       "\t-1.5e-3   2e+10\t3  4 5 6   0.25  \n"
                       "7 8 9 10 11 12 0.25\r\n"
                       "\n");
  Particulas ps = {0};
  int r = leer_particulas(ruta, &ps);
  revisar("IO2: archivo flexible devuelve IO_OK", r == IO_OK);
  if (r == IO_OK) {
    revisar("IO2: N = 3", ps.n == 3);
    revisar("IO2: fila con tabuladores bien leída",
            ps.x[1] == -1.5e-3 && ps.y[1] == 2e+10 && ps.m[1] == 0.25);
    revisar("IO2: fila con CRLF bien leída",
            ps.x[2] == 7.0 && ps.vz[2] == 12.0 && ps.m[2] == 0.25);
    revisar("IO2: perm identidad",
            ps.perm[0] == 0 && ps.perm[1] == 1 && ps.perm[2] == 2);
  }
  particulas_destruir(&ps);
  remove(ruta);

  /* Seis columnas en la línea física 4 (contando comentarios y vacías). */
  ruta_tmp(ruta, sizeof ruta, "seis.txt");
  escribir_texto(ruta, "# x y z vx vy vz m\n"
                       "1 2 3 4 5 6 7\n"
                       "\n"
                       "1 2 3 4 5 6\n"
                       "1 2 3 4 5 6 7\n");
  r = leer_capturando(ruta, &ps, mensaje, sizeof mensaje);
  revisar("IO2: 6 columnas da IO_ERR_FORMATO", r == IO_ERR_FORMATO);
  char esperado[700];
  snprintf(esperado, sizeof esperado, "%s:4:", ruta);
  revisar("IO2: el mensaje empieza con ruta:4:",
          strncmp(mensaje, esperado, strlen(esperado)) == 0);
  revisar("IO2: tras el error ps queda en cero", en_cero(&ps));
  remove(ruta);

  /* Ocho columnas y un texto que no es número. */
  ruta_tmp(ruta, sizeof ruta, "ocho.txt");
  escribir_texto(ruta, "1 2 3 4 5 6 7 8\n");
  r = leer_capturando(ruta, &ps, mensaje, sizeof mensaje);
  revisar("IO2: 8 columnas da IO_ERR_FORMATO", r == IO_ERR_FORMATO);
  remove(ruta);

  ruta_tmp(ruta, sizeof ruta, "texto.txt");
  escribir_texto(ruta, "1 2 3 4 5 6 7\n1 2 tres 4 5 6 7\n");
  r = leer_capturando(ruta, &ps, mensaje, sizeof mensaje);
  revisar("IO2: un texto no numérico da IO_ERR_FORMATO", r == IO_ERR_FORMATO);
  revisar("IO2: y nombra la línea 2", strstr(mensaje, ":2:") != NULL);
  remove(ruta);

  ruta_tmp(ruta, sizeof ruta, "pegado.txt");
  escribir_texto(ruta, "1 2 3 4 5 6 7x\n");
  r = leer_capturando(ruta, &ps, mensaje, sizeof mensaje);
  revisar("IO2: un número con basura pegada da IO_ERR_FORMATO",
          r == IO_ERR_FORMATO);
  remove(ruta);

  /* Solo comentarios: N = 0. */
  ruta_tmp(ruta, sizeof ruta, "vacio.txt");
  escribir_texto(ruta, "# nada\n\n   \n");
  r = leer_capturando(ruta, &ps, mensaje, sizeof mensaje);
  revisar("IO2: sin partículas da IO_ERR_VACIO", r == IO_ERR_VACIO);
  revisar("IO2: y ps queda en cero", en_cero(&ps));
  remove(ruta);

  /* Archivo que no existe. */
  ruta_tmp(ruta, sizeof ruta, "no_existe.txt");
  r = leer_capturando(ruta, &ps, mensaje, sizeof mensaje);
  revisar("IO2: archivo inexistente da IO_ERR_ABRIR", r == IO_ERR_ABRIR);
  revisar("IO2: el mensaje nombra la ruta", strstr(mensaje, ruta) != NULL);
  revisar("IO2: y ps queda en cero", en_cero(&ps));
}

/* ---- IO3: ida y vuelta con %.17g ---- */

static void test_ida_vuelta(void) {
  printf("IO3: ida y vuelta con %%.17g\n");
  /* Valores difíciles: periódicos, extremos, subnormales y −0. */
  const double valores[] = {1.0 / 3.0,
                            0.1,
                            M_PI,
                            -2.0 / 7.0,
                            DBL_MAX,
                            DBL_MIN,
                            5e-324,
                            -0.0,
                            1e-300,
                            -1e300,
                            0.0,
                            6.02214076e23,
                            1.0 + DBL_EPSILON,
                            -DBL_TRUE_MIN,
                            123456789.125,
                            1.0 / 49.0,
                            0.00050000000000000001,
                            nextafter(1.0, 0.0),
                            -3.0,
                            2.5,
                            1e-17};
  const int total = (int)(sizeof valores / sizeof valores[0]);
  const int n = 3; /* 3 filas × 7 columnas = 21 valores */
  char ruta[600];
  ruta_tmp(ruta, sizeof ruta, "ida_vuelta.txt");
  FILE *f = fopen(ruta, "w");
  if (f == NULL) {
    perror(ruta);
    exit(1);
  }
  for (int k = 0; k < n * 7; k++) {
    fprintf(f, "%.17g%c", valores[k % total], k % 7 == 6 ? '\n' : ' ');
  }
  fclose(f);

  Particulas ps = {0};
  int r = leer_particulas(ruta, &ps);
  revisar("IO3: devuelve IO_OK", r == IO_OK && ps.n == n);
  if (r == IO_OK) {
    int iguales = 1;
    for (int i = 0; i < n; i++) {
      const double leido[7] = {ps.x[i],  ps.y[i],  ps.z[i], ps.vx[i],
                               ps.vy[i], ps.vz[i], ps.m[i]};
      for (int c = 0; c < 7; c++) {
        iguales &= memcmp(&leido[c], &valores[(i * 7 + c) % total],
                          sizeof(double)) == 0;
      }
    }
    revisar("IO3: los 21 double iguales bit a bit (incluido −0)", iguales);
  }
  particulas_destruir(&ps);
  remove(ruta);
}

/* ---- IO4: guardar_acc en el orden original ---- */

static void test_guardar_acc(void) {
  printf("IO4: guardar_acc deshace el orden\n");
  /* perm[k] = fila del archivo de la posición k; su inversa es inv. */
  const int n = 6;
  const int perm[6] = {3, 0, 5, 1, 4, 2};
  const int inv[6] = {1, 3, 5, 0, 4, 2}; /* inv[perm[k]] = k */
  Particulas ps = {0};
  particulas_reservar(&ps, n);
  if (ps.perm == NULL || ps.ax == NULL || ps.ay == NULL || ps.az == NULL) {
    revisar("IO4: particulas_reservar dejó los arreglos", 0);
    return;
  }
  for (int k = 0; k < n; k++) {
    ps.perm[k] = perm[k];
    /* La aceleración codifica la fila original: fila r → (r, r+0.25, −r). */
    ps.ax[k] = perm[k];
    ps.ay[k] = perm[k] + 0.25;
    ps.az[k] = -perm[k] - 1.0 / 3.0;
  }

  char ruta[600];
  ruta_tmp(ruta, sizeof ruta, "acc.bin");
  int r = guardar_acc(ruta, &ps);
  revisar("IO4: devuelve IO_OK", r == IO_OK);

  struct stat st;
  revisar("IO4: tamaño = N·3·8 bytes",
          stat(ruta, &st) == 0 && st.st_size == (off_t)n * 3 * 8);

  double leido[6][3];
  FILE *f = fopen(ruta, "rb");
  size_t cuantos = f ? fread(leido, sizeof(double), (size_t)n * 3, f) : 0;
  if (f) {
    fclose(f);
  }
  revisar("IO4: se leen N×3 double", cuantos == (size_t)n * 3);
  int bien = cuantos == (size_t)n * 3;
  for (int fila = 0; bien && fila < n; fila++) {
    int k = inv[fila];
    bien = leido[fila][0] == ps.ax[k] && leido[fila][1] == ps.ay[k] &&
           leido[fila][2] == ps.az[k] && leido[fila][0] == fila;
  }
  revisar("IO4: la fila r tiene la aceleración de la posición inv[r]", bien);
  remove(ruta);

  /* perm fuera de rango: error sin escribir fuera del búfer. */
  ps.perm[2] = n;
  ruta_tmp(ruta, sizeof ruta, "acc_mala.bin");
  fflush(stderr);
  r = guardar_acc(ruta, &ps);
  revisar("IO4: perm fuera de rango da IO_ERR_ARGUMENTO",
          r == IO_ERR_ARGUMENTO);
  remove(ruta);
  ps.perm[2] = perm[2];

  ruta_tmp(ruta, sizeof ruta, "no/existe/acc.bin");
  r = guardar_acc(ruta, &ps);
  revisar("IO4: carpeta inexistente da IO_ERR_ABRIR", r == IO_ERR_ABRIR);
  particulas_destruir(&ps);
}

/* ---- IO5: CSV de tiempos y de energía ---- */

static void test_csv(void) {
  printf("IO5: CSV de tiempos y de energía\n");
  const char *fases[5] = {"orden", "construccion", "recorrido", "integracion",
                          "comunicacion"};
  char ruta[600];
  long tam;

  ruta_tmp(ruta, sizeof ruta, "tiempos.csv");
  ArchivoCsv csv = {0};
  int r = tiempos_abrir(&csv, ruta);
  for (int paso = 0; paso < 3; paso++) {
    for (int k = 0; k < 5; k++) {
      r |= tiempos_escribir(&csv, "secuencial", "pc1-karen", 2000, 4, 0.5, paso,
                            fases[k], 0.1 * (k + 1));
    }
  }
  r |= tiempos_cerrar(&csv);
  revisar("tiempos: todo devuelve IO_OK", r == IO_OK);
  revisar("tiempos: cerrar deja f en NULL", csv.f == NULL);
  char *texto = leer_todo(ruta, &tam);
  if (texto != NULL) {
    revisar_csv("tiempos", texto, "version,equipo,N,p,theta,paso,fase,segundos",
                15, 8);
    revisar("tiempos: primera fila exacta con %.17g",
            strstr(texto, "\nsecuencial,pc1-karen,2000,4,0.5,0,orden,"
                          "0.10000000000000001\n") != NULL);
    /* El último valor se vuelve a leer igual: 0.1 * 5. */
    const char *ultima = strrchr(texto, ',');
    revisar("tiempos: segundos vuelve al mismo double",
            ultima != NULL && strtod(ultima + 1, NULL) == 0.1 * 5);
  }
  free(texto);
  remove(ruta);

  /* Equipo NULL: campo vacío entre dos comas. */
  ruta_tmp(ruta, sizeof ruta, "tiempos_null.csv");
  r = tiempos_abrir(&csv, ruta);
  r |= tiempos_escribir(&csv, "secuencial", NULL, 10, 1, 0.0, 7, "recorrido",
                        2.5);
  r |= tiempos_cerrar(&csv);
  texto = leer_todo(ruta, &tam);
  revisar("tiempos: equipo NULL devuelve IO_OK", r == IO_OK);
  if (texto != NULL) {
    revisar_csv("tiempos NULL", texto,
                "version,equipo,N,p,theta,paso,fase,segundos", 1, 8);
    revisar("tiempos: equipo NULL deja el campo vacío",
            strstr(texto, "\nsecuencial,,10,1,0,7,recorrido,2.5\n") != NULL);
  }
  free(texto);
  remove(ruta);

  /* Energía: 4 pasos, total = cinética + potencial. */
  ruta_tmp(ruta, sizeof ruta, "energia.csv");
  r = energia_abrir(&csv, ruta);
  for (int paso = 0; paso < 4; paso++) {
    r |= energia_escribir(&csv, paso, 0.25 + paso, -1.0 / 3.0);
  }
  r |= energia_cerrar(&csv);
  revisar("energía: todo devuelve IO_OK", r == IO_OK);
  texto = leer_todo(ruta, &tam);
  if (texto != NULL) {
    revisar_csv("energía", texto, "paso,cinetica,potencial,total", 4, 4);
    char esperada[200];
    snprintf(esperada, sizeof esperada, "\n0,0.25,%.17g,%.17g\n", -1.0 / 3.0,
             0.25 + (-1.0 / 3.0));
    revisar("energía: primera fila exacta", strstr(texto, esperada) != NULL);
  }
  free(texto);
  remove(ruta);

  /* Un texto con coma o espacio correría las columnas: se rechaza. */
  ruta_tmp(ruta, sizeof ruta, "tiempos_malo.csv");
  r = tiempos_abrir(&csv, ruta);
  int r_coma = tiempos_escribir(&csv, "secuencial", "pc1,karen", 10, 1, 0.5, 0,
                                "orden", 1.0);
  int r_espacio = tiempos_escribir(&csv, "secuencial", "pc1 karen", 10, 1, 0.5,
                                   0, "orden", 1.0);
  int r_comilla = tiempos_escribir(&csv, "secuencial", "pc1", 10, 1, 0.5, 0,
                                   "\"orden\"", 1.0);
  r |= tiempos_cerrar(&csv);
  revisar("tiempos: coma, espacio o comillas dan IO_ERR_ARGUMENTO",
          r == IO_OK && r_coma == IO_ERR_ARGUMENTO &&
              r_espacio == IO_ERR_ARGUMENTO && r_comilla == IO_ERR_ARGUMENTO);
  texto = leer_todo(ruta, &tam);
  if (texto != NULL) {
    revisar_csv("tiempos rechazados", texto,
                "version,equipo,N,p,theta,paso,fase,segundos", 0, 8);
  }
  free(texto);
  remove(ruta);

  ruta_tmp(ruta, sizeof ruta, "no/existe/t.csv");
  revisar("tiempos: carpeta inexistente da IO_ERR_ABRIR",
          tiempos_abrir(&csv, ruta) == IO_ERR_ABRIR && csv.f == NULL);
  revisar("energía: carpeta inexistente da IO_ERR_ABRIR",
          energia_abrir(&csv, ruta) == IO_ERR_ABRIR && csv.f == NULL);
}

/* ---- IO6: memoria (se revisa con ASan o con leaks) ---- */

static void test_memoria(void) {
  printf("IO6: reservar y destruir sin fugas\n");
  Particulas ps = {0};
  particulas_reservar(&ps, 17);
  int todo = ps.n == 17 && ps.x && ps.y && ps.z && ps.vx && ps.vy && ps.vz &&
             ps.ax && ps.ay && ps.az && ps.m && ps.claves && ps.perm;
  revisar("IO6: particulas_reservar llena los 12 arreglos", todo);
  int ceros = todo;
  for (int k = 0; ceros && k < 17; k++) {
    ceros = ps.x[k] == 0.0 && ps.vz[k] == 0.0 && ps.ax[k] == 0.0 &&
            ps.m[k] == 0.0 && ps.claves[k] == 0;
  }
  revisar("IO6: los arreglos empiezan en 0", ceros);
  if (todo) {
    ps.x[16] = ps.perm[16] = 1; /* escribir el último no se sale */
  }
  particulas_destruir(&ps);
  revisar("IO6: destruir deja ps en cero", en_cero(&ps));
  particulas_destruir(&ps); /* dos veces: no debe fallar */
  revisar("IO6: destruir dos veces no falla", en_cero(&ps));

  /* Falla a mitad del archivo: 1000 filas buenas y luego una mala. */
  char ruta[600], mensaje[1024];
  ruta_tmp(ruta, sizeof ruta, "a_mitad.txt");
  FILE *f = fopen(ruta, "w");
  if (f == NULL) {
    perror(ruta);
    exit(1);
  }
  for (int k = 0; k < 1000; k++) {
    fprintf(f, "%d 0 0 0 0 0 0.001\n", k);
  }
  fprintf(f, "1 2 3\n");
  for (int k = 0; k < 10; k++) {
    fprintf(f, "%d 0 0 0 0 0 0.001\n", k);
  }
  fclose(f);
  for (int vez = 0; vez < 3; vez++) {
    int r = leer_capturando(ruta, &ps, mensaje, sizeof mensaje);
    if (vez == 0) {
      revisar("IO6: falla a mitad da IO_ERR_FORMATO en la línea 1001",
              r == IO_ERR_FORMATO && strstr(mensaje, ":1001:") != NULL);
      revisar("IO6: y no deja nada reservado", en_cero(&ps));
    }
  }
  remove(ruta);

  /* Leer el golden varias veces sobre el mismo struct, destruyendo entre. */
  int bien = 1;
  for (int vez = 0; vez < 3; vez++) {
    bien &= leer_particulas(RUTA_GOLDEN, &ps) == IO_OK;
    particulas_destruir(&ps);
  }
  revisar("IO6: leer y destruir tres veces", bien && en_cero(&ps));
}

int main(void) {
  /* Carpeta temporal dentro de build/ (make corre desde la raíz), no en un
   * directorio público como /tmp. */
  mkdir(CARPETA_PRUEBAS, 0700);
  snprintf(carpeta, sizeof carpeta, "%s/gravitree_io_XXXXXX", CARPETA_PRUEBAS);
  if (mkdtemp(carpeta) == NULL) {
    perror("mkdtemp");
    return 1;
  }

  test_golden();
  test_formato();
  test_ida_vuelta();
  test_guardar_acc();
  test_csv();
  test_memoria();

  if (rmdir(carpeta) != 0) {
    printf("  FALLA quedaron archivos en %s\n", carpeta);
    fallas++;
  }
  if (fallas > 0) {
    printf("test_io: %d fallas\n", fallas);
    return 1;
  }
  printf("test_io: todo bien\n");
  return 0;
}
