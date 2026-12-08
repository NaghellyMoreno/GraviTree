/*
 * io.h: adaptadores de entrada y salida de GraviTree.
 *
 * Capa 3 (adaptadores). Leen y escriben archivos e imprimen errores en
 * stderr; el dominio nunca incluye este archivo. Formatos en
 * docs/ALGORITMO.md (Contrato común).
 *
 * Todas las funciones devuelven IO_OK (0) o un código negativo, y ante un
 * error escriben en stderr la ruta y la causa.
 */
#ifndef GRAVITREE_IO_H
#define GRAVITREE_IO_H

#include "gravitree/dominio.h"

#include <stdio.h>

#define IO_OK 0
#define IO_ERR_ABRIR (-1)     /* no se pudo abrir el archivo */
#define IO_ERR_FORMATO (-2)   /* una línea no tiene exactamente 7 números */
#define IO_ERR_VACIO (-3)     /* el archivo no tiene ninguna partícula */
#define IO_ERR_ESCRIBIR (-4)  /* falló una escritura o el cierre */
#define IO_ERR_ARGUMENTO (-5) /* argumento inválido (perm fuera de rango) */

/* ---- io.c ---- */

/*
 * Lee un archivo de texto con una partícula por línea: x y z vx vy vz m, en
 * float64. Ignora las líneas cuyo primer carácter no blanco es '#' y las
 * líneas vacías o solo con espacios. Llena ps con particulas_reservar, deja
 * perm[k] = k y ax, ay, az en 0.
 * Si falla, no deja nada reservado y ps queda en cero.
 */
int leer_particulas(const char *ruta, Particulas *ps);

/*
 * Escribe las aceleraciones en el ORDEN ORIGINAL del archivo: la fila
 * perm[k] recibe (ax[k], ay[k], az[k]).
 * Formato: binario de N×3 float64, fila por fila (ax, ay, az de cada
 * partícula), en el orden de bytes nativo y sin cabecera. El archivo mide
 * exactamente N·3·8 bytes. En NumPy: np.fromfile(ruta).reshape(-1, 3).
 */
int guardar_acc(const char *ruta, const Particulas *ps);

/* ---- tiempos_csv.c ---- */

/*
 * Un CSV abierto; lo llenan las funciones *_abrir. ruta apunta al texto de
 * quien llama (no se copia) y solo sirve para los mensajes de error.
 */
typedef struct {
  FILE *f;
  const char *ruta;
} ArchivoCsv;

/*
 * CSV de --timing. Abre ruta y escribe la cabecera
 * version,equipo,N,p,theta,paso,fase,segundos una sola vez.
 */
int tiempos_abrir(ArchivoCsv *csv, const char *ruta);

/*
 * Una fila por cada (paso, fase). Los reales van con %.17g, que vuelve al
 * mismo double al leerlos. Si equipo es NULL, el campo queda vacío. Un
 * texto con coma, comillas o espacios da IO_ERR_ARGUMENTO y no se escribe:
 * correría las columnas.
 */
int tiempos_escribir(ArchivoCsv *csv, const char *version, const char *equipo,
                     int n, int p, double theta, int paso, const char *fase,
                     double segundos);

/* Cierra el archivo; csv->f queda en NULL. */
int tiempos_cerrar(ArchivoCsv *csv);

/* CSV de --energy, con la cabecera paso,cinetica,potencial,total. */
int energia_abrir(ArchivoCsv *csv, const char *ruta);

/* Una fila por paso; total = cinetica + potencial, con %.17g. */
int energia_escribir(ArchivoCsv *csv, int paso, double cinetica,
                     double potencial);

/* Cierra el archivo; csv->f queda en NULL. */
int energia_cerrar(ArchivoCsv *csv);

#endif /* GRAVITREE_IO_H */
