/*
 * test_cli.c: pruebas de la línea de comandos (S6) y del ejecutable
 * secuencial de punta a punta (S7).
 *
 * Cada caso arma un argv a mano, como lo recibiría main, y lo copia a
 * memoria modificable: cli_leer escribe un '\0' sobre el '=' de
 * --clave=valor, y sobre un literal eso sería un error. En los casos de
 * error, stderr se manda a /dev/null para que el mensaje no ensucie la
 * salida de make test; lo que importa es el código que devuelve cli_leer.
 */
#include "gravitree/cli.h"
#include "gravitree/motor.h"

#include <fcntl.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <sys/wait.h>
#include <unistd.h>

#define BINARIO "build/cc/gravitree_secuencial"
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

/* Textos iguales; los dos pueden ser NULL. */
static int iguales(const char *a, const char *b) {
  return (a == NULL || b == NULL) ? a == b : strcmp(a, b) == 0;
}

/*
 * Copia de un argv terminado en NULL en memoria propia y modificable. Vale
 * hasta la siguiente llamada: los Parametros de cada caso apuntan aquí.
 */
static char **copiar_argv(char **lit, int *argc) {
  static char textos[32][64];
  static char *copia[33];
  int n = 0;
  for (; lit[n] != NULL && n < 32; n++) {
    snprintf(textos[n], sizeof textos[n], "%s", lit[n]);
    copia[n] = textos[n];
  }
  copia[n] = NULL;
  *argc = n;
  return copia;
}

static int leer(char **lit, Parametros *par) {
  int argc;
  char **argv = copiar_argv(lit, &argc);
  return cli_leer(argc, argv, par);
}

/* leer con stderr en /dev/null: para los casos que deben fallar. */
static int leer_callado(char **lit, Parametros *par) {
  fflush(stderr);
  int copia = dup(fileno(stderr));
  int nulo = open("/dev/null", O_WRONLY);
  dup2(nulo, fileno(stderr));
  close(nulo);
  int r = leer(lit, par);
  fflush(stderr);
  dup2(copia, fileno(stderr));
  close(copia);
  return r;
}

static void test_por_defecto(void) {
  printf("S6: valores por defecto\n");
  char *argv[] = {"gravitree", "--input", "ic.txt", NULL};
  Parametros par;
  int r = leer(argv, &par);
  revisar("solo --input: CLI_OK", r == CLI_OK);
  if (r != CLI_OK)
    return;
  revisar("input == \"ic.txt\"", iguales(par.input, "ic.txt"));
  revisar("steps 100, dt 0.001, eps 0.01, theta 0.5, p 1",
          par.steps == 100 && par.dt == 0.001 && par.eps == 0.01 &&
              par.theta == 0.5 && par.p == 1);
  revisar("dump-acc, energy, timing y equipo en NULL",
          par.dump_acc == NULL && par.energy == NULL && par.timing == NULL &&
              par.equipo == NULL);
  revisar("sin extras", par.n_extra == 0);
}

static void test_comunes(void) {
  printf("S6: parámetros comunes en las dos formas\n");
  char *argv[] = {"gravitree", "--steps=5",  "--dt",     "0.002",
                  "-p",        "4",          "--eps=0",  "--theta",
                  "0",         "--dump-acc", "acc.bin",  "--energy=e.csv",
                  "--timing",  "t.csv",      "--equipo", "pc1-karen",
                  "--input",   "a.txt",      "--steps",  "7",
                  NULL};
  Parametros par;
  int r = leer(argv, &par);
  revisar("CLI_OK", r == CLI_OK);
  if (r != CLI_OK)
    return;
  revisar("--steps repetido: gana el último (7)", par.steps == 7);
  revisar("--dt 0.002, -p 4, --eps=0, --theta 0",
          par.dt == 0.002 && par.p == 4 && par.eps == 0.0 && par.theta == 0.0);
  revisar("rutas y equipo",
          iguales(par.input, "a.txt") && iguales(par.dump_acc, "acc.bin") &&
              iguales(par.energy, "e.csv") && iguales(par.timing, "t.csv") &&
              iguales(par.equipo, "pc1-karen"));
  revisar("los comunes no van a extra", par.n_extra == 0);
}

static void test_extras(void) {
  printf("S6: opciones extra\n");
  char *argv[] = {
      "gravitree", "--schedule", "static",  "--chunk=32", "--no-ordenar",
      "--input",   "a.txt",      "--chunk", "8",          "--desfase",
      "-5",        "-p",         "2",       NULL};
  Parametros par;
  int r = leer(argv, &par);
  revisar("CLI_OK", r == CLI_OK);
  if (r != CLI_OK)
    return;
  revisar("5 extras, en el orden de llegada",
          par.n_extra == 5 && iguales(par.extra[0].clave, "schedule") &&
              iguales(par.extra[1].clave, "chunk") &&
              iguales(par.extra[2].clave, "no-ordenar") &&
              iguales(par.extra[3].clave, "chunk") &&
              iguales(par.extra[4].clave, "desfase"));
  revisar("--clave valor",
          iguales(param_extra(&par, "schedule", "x"), "static"));
  revisar("--clave=valor guarda la clave sin '=valor'",
          iguales(par.extra[1].clave, "chunk") &&
              iguales(par.extra[1].valor, "32"));
  revisar("sin valor antes de otra opción: \"1\"",
          iguales(param_extra(&par, "no-ordenar", NULL), "1"));
  revisar("clave repetida: gana la última (8)",
          iguales(param_extra(&par, "chunk", NULL), "8"));
  revisar("un número negativo es un valor (-5)",
          iguales(param_extra(&par, "desfase", NULL), "-5"));
  revisar("-p después de un extra se lee como común", par.p == 2);
  /* La última opción no tiene a nadie después: es "1" y no va al índice 5. */
  char *argv2[] = {"gravitree", "--input", "a.txt", "--al-final", NULL};
  r = leer(argv2, &par);
  revisar("sin valor al final de argv: \"1\"",
          r == CLI_OK && par.n_extra == 1 &&
              iguales(param_extra(&par, "al-final", NULL), "1"));
}

/* argv con --input y k extras --e0 .. --e{k-1}; claves en buf. */
static int leer_con_extras(int k, Parametros *par) {
  static char claves[20][8];
  char *argv[24];
  int n = 0;
  argv[n++] = "gravitree";
  argv[n++] = "--input";
  argv[n++] = "a.txt";
  for (int e = 0; e < k; e++) {
    snprintf(claves[e], sizeof claves[e], "--e%d", e);
    argv[n++] = claves[e];
  }
  argv[n] = NULL;
  return leer_callado(argv, par);
}

static void test_limite_extras(void) {
  printf("S6: límite de %d extras\n", PARAM_EXTRA_MAX);
  Parametros par;
  revisar("16 extras: CLI_OK",
          leer_con_extras(16, &par) == CLI_OK && par.n_extra == 16);
  revisar("17 extras: CLI_ERROR", leer_con_extras(17, &par) == CLI_ERROR);
}

/* Un argv que debe dar CLI_ERROR. */
static void revisar_error(const char *nombre, char **argv) {
  Parametros par;
  char texto[120];
  snprintf(texto, sizeof texto, "%s: CLI_ERROR", nombre);
  revisar(texto, leer_callado(argv, &par) == CLI_ERROR);
}

static void test_errores(void) {
  printf("S6: errores\n");
  char *sin_input[] = {"gravitree", "--steps", "3", NULL};
  revisar_error("falta --input", sin_input);
  char *p0[] = {"gravitree", "--input", "a.txt", "-p", "0", NULL};
  revisar_error("-p 0", p0);
  char *pneg[] = {"gravitree", "--input", "a.txt", "-p=-2", NULL};
  revisar_error("-p=-2", pneg);
  char *ptexto[] = {"gravitree", "--input", "a.txt", "-p", "4x", NULL};
  revisar_error("-p 4x", ptexto);
  char *steps_neg[] = {"gravitree", "--input", "a.txt", "--steps", "-1", NULL};
  revisar_error("--steps -1", steps_neg);
  char *dt_texto[] = {"gravitree", "--input", "a.txt", "--dt", "rapido", NULL};
  revisar_error("--dt rapido", dt_texto);
  char *dt_cero[] = {"gravitree", "--input", "a.txt", "--dt", "0", NULL};
  revisar_error("--dt 0", dt_cero);
  char *eps_neg[] = {"gravitree", "--input", "a.txt", "--eps=-0.1", NULL};
  revisar_error("--eps=-0.1", eps_neg);
  char *theta_nan[] = {"gravitree", "--input", "a.txt", "--theta", "nan", NULL};
  revisar_error("--theta nan", theta_nan);
  char *sin_valor[] = {"gravitree", "--input", "a.txt", "--steps", NULL};
  revisar_error("--steps sin valor", sin_valor);
  char *input_vacio[] = {"gravitree", "--input=", NULL};
  revisar_error("--input vacío", input_vacio);
  char *suelto[] = {"gravitree", "--input", "a.txt", "suelto", NULL};
  revisar_error("argumento suelto", suelto);
  char *corta[] = {"gravitree", "--input", "a.txt", "-x", NULL};
  revisar_error("opción corta desconocida -x", corta);
  char *vacia[] = {"gravitree", "--input", "a.txt", "--=3", NULL};
  revisar_error("clave vacía --=3", vacia);
}

/* ---- S7: el ejecutable de punta a punta ---- */

/* Lee un archivo de texto entero (hay que liberarlo); NULL si no existe. */
static char *leer_todo(const char *ruta) {
  FILE *f = fopen(ruta, "rb");
  if (f == NULL)
    return NULL;
  fseek(f, 0, SEEK_END);
  long tam = ftell(f);
  fseek(f, 0, SEEK_SET);
  char *buf = malloc((size_t)tam + 1);
  size_t leidos = fread(buf, 1, (size_t)tam, f);
  buf[leidos] = '\0';
  fclose(f);
  return buf;
}

static int contar_lineas(const char *texto) {
  int n = 0;
  for (const char *c = texto; *c != '\0'; c++)
    n += *c == '\n';
  return n;
}

static long tamano(const char *ruta) {
  struct stat st;
  return stat(ruta, &st) == 0 ? (long)st.st_size : -1;
}

/* Corre el binario con los argumentos dados; devuelve su código de salida.
 * stderr va a /dev/null: los casos de error imprimen a propósito. */
static int correr(const char *argumentos) {
  char orden[1024];
  snprintf(orden, sizeof orden, "%s %s 2>/dev/null", BINARIO, argumentos);
  int s = system(orden);
  return WIFEXITED(s) ? WEXITSTATUS(s) : -1;
}

/* La primera línea de texto empieza con cabecera y sigue un salto. */
static int cabecera(const char *texto, const char *esperada) {
  size_t n = strlen(esperada);
  return texto != NULL && strncmp(texto, esperada, n) == 0 && texto[n] == '\n';
}

/* La línea después de la cabecera, o "" si no hay. */
static const char *primera_fila(const char *texto) {
  const char *salto = texto != NULL ? strchr(texto, '\n') : NULL;
  return salto != NULL ? salto + 1 : "";
}

static void test_s7(void) {
  printf("S7: %s de punta a punta (golden, --steps 10)\n", BINARIO);
  /* Carpeta temporal dentro de build/ (make corre desde la raíz), no en un
   * directorio público como /tmp. */
  mkdir("build/tmp", 0700);
  char carpeta[512];
  snprintf(carpeta, sizeof carpeta, "%s", "build/tmp/gravitree_cli_XXXXXX");
  if (mkdtemp(carpeta) == NULL) {
    revisar("crear la carpeta temporal", 0);
    return;
  }
  char acc[600], energia[600], tiempos[600], args[2048];
  snprintf(acc, sizeof acc, "%s/acc.bin", carpeta);
  snprintf(energia, sizeof energia, "%s/energia.csv", carpeta);
  snprintf(tiempos, sizeof tiempos, "%s/tiempos.csv", carpeta);
  snprintf(args, sizeof args,
           "--input %s --steps 10 --dump-acc %s --energy %s --timing %s "
           "--equipo prueba",
           RUTA_GOLDEN, acc, energia, tiempos);
  revisar("termina con código 0", correr(args) == MAIN_OK);

  revisar("--dump-acc mide N·3·8 = 48000 bytes", tamano(acc) == 2000 * 3 * 8);
  char *e = leer_todo(energia);
  revisar("--energy: cabecera paso,cinetica,potencial,total",
          cabecera(e, "paso,cinetica,potencial,total"));
  revisar("--energy: cabecera + 11 filas (pasos 0..10)",
          e != NULL && contar_lineas(e) == 1 + 11);
  revisar("--energy: la primera fila es del paso 0",
          strncmp(primera_fila(e), "0,", 2) == 0);
  char *t = leer_todo(tiempos);
  revisar("--timing: cabecera version,equipo,N,p,theta,paso,fase,segundos",
          cabecera(t, "version,equipo,N,p,theta,paso,fase,segundos"));
  revisar("--timing: cabecera + 55 filas (11 pasos × 5 fases)",
          t != NULL && contar_lineas(t) == 1 + 55);
  revisar("--timing: primera fila secuencial,prueba,2000,1,0.5,0,orden,",
          strncmp(primera_fila(t), "secuencial,prueba,2000,1,0.5,0,orden,",
                  37) == 0);
  free(e);
  free(t);
  remove(acc);
  remove(energia);
  remove(tiempos);

  /* Sin salidas pedidas no se escribe nada y termina bien. */
  snprintf(args, sizeof args, "--input %s --steps 1", RUTA_GOLDEN);
  revisar("sin --dump-acc, --energy ni --timing: código 0",
          correr(args) == MAIN_OK);
  revisar("falta --input: código 2",
          correr("--steps 1") == MAIN_ERR_PARAMETROS);
  snprintf(args, sizeof args, "--input %s/no-existe.txt", carpeta);
  revisar("--input inexistente: código 1", correr(args) == MAIN_ERR_EJECUCION);
  snprintf(args, sizeof args, "--input %s --steps 1 --timing %s/no/t.csv",
           RUTA_GOLDEN, carpeta);
  revisar("--timing en carpeta inexistente: código 1",
          correr(args) == MAIN_ERR_EJECUCION);
  rmdir(carpeta);
}

int main(void) {
  test_por_defecto();
  test_comunes();
  test_extras();
  test_limite_extras();
  test_errores();
  test_s7();
  if (fallas > 0) {
    printf("test_cli: %d fallas\n", fallas);
    return 1;
  }
  printf("test_cli: todo bien\n");
  return 0;
}
