/*
 * tiempos_csv.c: CSV de tiempos (--timing) y de energía (--energy).
 *
 * Capa 3 (adaptadores). Los dos CSV siguen el mismo patrón: abrir y
 * escribir la cabecera una vez, una fila por llamada, cerrar. El estado (el
 * archivo abierto) va en un ArchivoCsv de quien llama: sin globales.
 * La energía vive aquí porque ARQUITECTURA.md no le da un archivo propio.
 */
#include "gravitree/io.h"

#include <errno.h>
#include <stdio.h>
#include <string.h>

#define CABECERA_TIEMPOS "version,equipo,N,p,theta,paso,fase,segundos"
#define CABECERA_ENERGIA "paso,cinetica,potencial,total"

/* Abre ruta y escribe la cabecera. Si falla, csv->f queda en NULL. */
static int abrir(ArchivoCsv *csv, const char *ruta, const char *cabecera) {
  csv->ruta = ruta;
  csv->f = fopen(ruta, "w");
  if (csv->f == NULL) {
    fprintf(stderr, "%s: no se pudo abrir: %s\n", ruta, strerror(errno));
    return IO_ERR_ABRIR;
  }
  if (fprintf(csv->f, "%s\n", cabecera) < 0) {
    fprintf(stderr, "%s: no se pudo escribir la cabecera\n", ruta);
    fclose(csv->f);
    csv->f = NULL;
    return IO_ERR_ESCRIBIR;
  }
  return IO_OK;
}

/* fclose vacía el búfer: un error de escritura puede aparecer recién aquí. */
static int cerrar(ArchivoCsv *csv) {
  if (csv->f == NULL) {
    return IO_OK;
  }
  int r = fclose(csv->f) == 0 ? IO_OK : IO_ERR_ESCRIBIR;
  if (r != IO_OK) {
    fprintf(stderr, "%s: no se pudo cerrar: %s\n", csv->ruta, strerror(errno));
  }
  csv->f = NULL;
  return r;
}

/*
 * Verdadero si el texto se puede escribir como campo sin comillas: sin
 * coma, comillas ni espacios (incluidos tabuladores y saltos de línea).
 */
static int campo_valido(const char *texto) {
  return texto != NULL && strpbrk(texto, ",\" \t\r\n") == NULL;
}

int tiempos_abrir(ArchivoCsv *csv, const char *ruta) {
  return abrir(csv, ruta, CABECERA_TIEMPOS);
}

int tiempos_escribir(ArchivoCsv *csv, const char *version, const char *equipo,
                     int n, int p, double theta, int paso, const char *fase,
                     double segundos) {
  const char *eq = equipo != NULL ? equipo : "";
  if (csv->f == NULL || !campo_valido(version) || !campo_valido(eq) ||
      !campo_valido(fase)) {
    fprintf(stderr,
            "%s: fila de tiempos inválida (archivo cerrado o texto "
            "con coma, comillas o espacios)\n",
            csv->ruta ? csv->ruta : "(sin ruta)");
    return IO_ERR_ARGUMENTO;
  }
  /* %.17g: el número escrito vuelve al mismo double al leerlo. */
  if (fprintf(csv->f, "%s,%s,%d,%d,%.17g,%d,%s,%.17g\n", version, eq, n, p,
              theta, paso, fase, segundos) < 0) {
    fprintf(stderr, "%s: no se pudo escribir\n", csv->ruta);
    return IO_ERR_ESCRIBIR;
  }
  return IO_OK;
}

int tiempos_cerrar(ArchivoCsv *csv) { return cerrar(csv); }

int energia_abrir(ArchivoCsv *csv, const char *ruta) {
  return abrir(csv, ruta, CABECERA_ENERGIA);
}

int energia_escribir(ArchivoCsv *csv, int paso, double cinetica,
                     double potencial) {
  if (csv->f == NULL) {
    fprintf(stderr, "%s: el CSV de energía no está abierto\n",
            csv->ruta ? csv->ruta : "(sin ruta)");
    return IO_ERR_ARGUMENTO;
  }
  /* El total se calcula aquí: así siempre es la suma de las otras dos. */
  if (fprintf(csv->f, "%d,%.17g,%.17g,%.17g\n", paso, cinetica, potencial,
              cinetica + potencial) < 0) {
    fprintf(stderr, "%s: no se pudo escribir\n", csv->ruta);
    return IO_ERR_ESCRIBIR;
  }
  return IO_OK;
}

int energia_cerrar(ArchivoCsv *csv) { return cerrar(csv); }
