"""medir_escalado: escalado de una versión con p procesos o hilos (fase 6, make bench).

Protocolo de la sección 4 del informe: θ = 0,5, 10 pasos, sin --energy, semilla 42 y la
repetición mediana por el total de los pasos 1 a 10 (el paso 0 es el cálculo inicial).
Corre todas las combinaciones (distribución, p) una vez y luego repite, para que una
deriva del equipo afecte a todos los p por igual. Escribe:

- CARPETA/escalado/<equipo>/<VERSION>/repeticiones/<VERSION>_<dist>_<N>_p<p>_r<rep>.csv:
  cada repetición;
- CARPETA/escalado/<equipo>/<VERSION>/<VERSION>_<equipo>_<dist>_<N>_p<p>.csv: la mediana,
  lo único que leen tools/graficas.py y la web (no leen repeticiones/).

VERSION es el prefijo que ellas entienden (docs/ALGORITMO.md, «Escalado de la fase 6»).

Uso, desde la raíz con el entorno activo:
    python tools/medir_escalado.py VERSION BINARIO --equipo ETIQUETA [-p "1 2 4 8"]
        [-n 200000] [-d uniforme -d cumulos] [--reps 3] [--opciones "--schedule dynamic"]
        [--carpeta resultados] [--datos data]

Salida: 0 si todo corrió, 1 si una corrida falla y 2 si un argumento no sirve.
"""

import argparse
import csv
import re
import shlex
import shutil
import statistics
import subprocess
import sys
from pathlib import Path

VERSIONES = ("base_c", "base_python", "multiprocessing", "mpi", "openmp", "pthreads")
P_DEFECTO = "1 2 4 6 8 12 16"
DISTRIBUCIONES = ("uniforme", "cumulos", "concentrado")
FASES = ("orden", "construccion", "recorrido", "integracion", "comunicacion")
# Palabras del nombre de las que el lector saca la base secuencial o la distribución.
RESERVADAS = {"c", "py", "python", *DISTRIBUCIONES}
PASOS, THETA, SEMILLA = 10, 0.5, 42


def nombre_publicado(version, equipo, dist, n, p):
    return f"{version}_{equipo}_{dist}_{n}_p{p}.csv"


def nombre_crudo(version, dist, n, p, rep):
    return f"{version}_{dist}_{n}_p{p}_r{rep}.csv"


def fases(ruta):
    """Segundos de cada fase sumados sobre los pasos 1 a 10."""
    total = dict.fromkeys(FASES, 0.0)
    with open(ruta, newline="") as f:
        for fila in csv.DictReader(f):
            if int(fila["paso"]) >= 1:
                total[fila["fase"]] += float(fila["segundos"])
    return total


def indice_mediana(totales):
    """Índice de la repetición mediana; con un número par, la menor de las dos del medio."""
    return totales.index(statistics.median_low(totales))


def corridas(dists, ps, reps):
    """(repetición, distribución, p) en el orden en que se corren."""
    return [(r, d, p) for r in range(reps) for d in dists for p in ps]


def leer_ps(texto):
    ps = tuple(int(x) for x in texto.split())  # ValueError si una no es entera
    if not ps or min(ps) < 1:
        raise ValueError(f"-p tiene que ser una lista de enteros >= 1: {texto!r}")
    return ps


def validar_equipo(equipo, ruta_equipos):
    palabras = set(re.split(r"[^a-z0-9]+", equipo.lower()))
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", equipo) or palabras & RESERVADAS:
        raise ValueError(
            f"--equipo {equipo!r}: solo letras, números, _ . - y sin {sorted(RESERVADAS)}"
        )
    with open(ruta_equipos, newline="") as f:  # OSError si no existe
        if equipo not in {fila["equipo"] for fila in csv.DictReader(f)}:
            raise ValueError(
                f"{equipo} no está en {ruta_equipos}: tools/equipo.py --equipo {equipo}"
            )


def entrada(datos, dist, n):
    ruta = datos / f"{dist}_{n}.txt"
    if not ruta.exists():
        datos.mkdir(parents=True, exist_ok=True)
        genera = [sys.executable, str(Path(__file__).with_name("genera.py")), "--dist", dist]
        subprocess.run([*genera, "-n", str(n), "--seed", str(SEMILLA), "--output", str(ruta)],
                       check=True, capture_output=True)  # fmt: skip
    return ruta


def argumentos():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("version", choices=VERSIONES)
    ap.add_argument("binario")
    ap.add_argument("--equipo", required=True, help="etiqueta de resultados/equipos.csv")
    ap.add_argument(
        "-p", default=None, help=f'valores de p (por defecto "{P_DEFECTO}"; bases: "1")'
    )
    ap.add_argument("-n", type=int, default=200_000)
    ap.add_argument("-d", action="append", choices=DISTRIBUCIONES, help="uniforme y cumulos")
    ap.add_argument("--reps", type=int, default=3)
    ap.add_argument("--opciones", default="", help="opciones propias de la versión")
    ap.add_argument("--carpeta", type=Path, default=Path("resultados"))
    ap.add_argument("--datos", type=Path, default=Path("data"))
    return ap


def main(argv=None):
    try:
        a = argumentos().parse_args(argv)
    except SystemExit as e:  # argparse sale con 2 si algo no se entiende (y con 0 en --help)
        return e.code
    try:
        base = a.version.startswith("base_")
        ps = leer_ps(a.p if a.p is not None else "1" if base else P_DEFECTO)
        if base and ps != (1,):
            raise ValueError(f"{a.version} es secuencial: solo -p 1")
        if a.n < 1 or a.reps < 1:
            raise ValueError("-n y --reps tienen que ser >= 1")
        validar_equipo(a.equipo, a.carpeta / "equipos.csv")
    except (ValueError, OSError) as e:
        print(f"medir_escalado: {e}", file=sys.stderr)
        return 2
    dists = tuple(a.d or ("uniforme", "cumulos"))
    publicados = a.carpeta / "escalado" / a.equipo / a.version
    crudos = publicados / "repeticiones"
    crudos.mkdir(parents=True, exist_ok=True)

    totales = {}  # (dist, p) -> [(total, ruta)] de cada repetición
    for rep, dist, p in corridas(dists, ps, a.reps):
        ruta = crudos / nombre_crudo(a.version, dist, a.n, p, rep)
        orden = [a.binario, "--input", str(entrada(a.datos, dist, a.n)), "--steps", str(PASOS),
                 "--theta", str(THETA), "-p", str(p), "--timing", str(ruta),
                 "--equipo", a.equipo, *shlex.split(a.opciones)]  # fmt: skip
        r = subprocess.run(orden, capture_output=True, text=True)
        if r.returncode != 0:
            print(f"medir_escalado: {shlex.join(orden)} terminó con {r.returncode}\n{r.stderr}",
                  file=sys.stderr)  # fmt: skip
            return 1
        totales.setdefault((dist, p), []).append((sum(fases(ruta).values()), ruta))

    for dist in dists:
        t1 = None
        for p in ps:
            reps = totales[(dist, p)]
            mediana = reps[indice_mediana([t for t, _ in reps])]
            nombre = nombre_publicado(a.version, a.equipo, dist, a.n, p)
            shutil.copy(mediana[1], publicados / nombre)
            t1 = mediana[0] if p == 1 else t1
            speedup = f"{t1 / mediana[0]:.2f}" if t1 else "—"
            print(f"{a.version} {dist} N = {a.n} p = {p}: mediana {mediana[0]:.4f} s "
                  f"(de {min(reps)[0]:.4f} a {max(reps)[0]:.4f}), speedup {speedup}")  # fmt: skip
    return 0


if __name__ == "__main__":
    sys.exit(main())
