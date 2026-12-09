"""Gráficas de speedup, eficiencia y fases para el informe, desde los CSV de --timing.

Lee los CSV de tiempos del contrato común (version,equipo,N,p,theta,paso,fase,segundos)
con las mismas reglas que web/resultados.html (web/js/modelo.js):

- La distribución y el lenguaje de la versión secuencial salen del NOMBRE del archivo:
  base_c_… o base_python_…, y una de las palabras uniforme, cumulos o concentrado.
- El tiempo por paso de una fase es el promedio de sus filas con paso >= 1 (el paso 0
  es el cálculo inicial de fuerzas); el tiempo por paso es la suma de las fases.
- Speedup «propia»: T(p = 1) / T(p) de la misma versión. «base»: T de la secuencial de
  su lenguaje (C para OpenMP, pthreads y CUDA; Python para multiprocessing y MPI).

Por cada (equipo, distribución, N, θ) escribe speedup_*.png, eficiencia_*.png y
fases_*.png. Si entre los CSV está equipos.csv, marca los núcleos y los hilos del equipo.

De una carpeta lee sus *.csv y los de escalado/<equipo>/<version>/ (las medianas de
make bench); no lee repeticiones/ ni otras subcarpetas.

Uso:
    python tools/graficas.py resultados --salida docs/informe/figuras [--referencia base]
"""

import argparse
import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # sin ventana: solo archivos
import matplotlib.pyplot as plt  # noqa: E402

BASE = {
    "multiprocessing": "secuencial_python",
    "mpi": "secuencial_python",
    "openmp": "secuencial_c",
    "pthreads": "secuencial_c",
    "cuda": "secuencial_c",
}
FASES = ("orden", "construccion", "recorrido", "integracion", "comunicacion")
DISTRIBUCIONES = ("uniforme", "cumulos", "concentrado")
COLUMNAS = {"version", "equipo", "N", "p", "theta", "paso", "fase", "segundos"}
# Los mismos colores, marcadores y trazos que web/js/graficas.js.
ESTILO = {
    "multiprocessing": ("#0d3440", "o", "-"),
    "mpi": ("#09637E", "s", "--"),
    "openmp": ("#088395", "^", "-"),
    "pthreads": ("#5d9ea3", "D", ":"),
    "cuda": ("#7AB2B2", "*", "-"),
}
COLOR_FASE = dict(zip(FASES, ("#0d3440", "#09637E", "#088395", "#7AB2B2", "#EBF4F6"), strict=True))


def palabras(nombre):
    return [t for t in re.split(r"[^a-z0-9]+", Path(nombre).stem.lower()) if t]


def distribucion_de(nombre):
    return next((t for t in palabras(nombre) if t in DISTRIBUCIONES), "sin indicar")


def version_de(version, nombre):
    """Nombre de la versión; None si no se reconoce o si «secuencial» es ambiguo."""
    v = re.sub(r"^v\d_", "", version.strip().lower())
    if v in BASE:
        return v
    if v != "secuencial":
        return None
    t = palabras(nombre)
    py, c = "python" in t or "py" in t, "c" in t
    if py == c:
        return None
    return "secuencial_python" if py else "secuencial_c"


def archivos_csv(rutas):
    for ruta in map(Path, rutas):
        if ruta.is_dir():
            yield from sorted(ruta.glob("*.csv"))
            yield from sorted(ruta.glob("escalado/*/*/*.csv"))  # escalado/<equipo>/<version>/
        else:
            yield ruta


def leer_tiempos(rutas):
    """Filas de todos los CSV de tiempos; los demás CSV (equipos, verificación) se saltan."""
    filas = []
    for archivo in archivos_csv(rutas):
        with open(archivo, newline="", encoding="utf-8") as f:
            lector = csv.DictReader(line for line in f if not line.startswith("#"))
            if not COLUMNAS <= set(lector.fieldnames or ()):
                continue
            ignoradas = set()
            for r in lector:
                v = version_de(r["version"], archivo.name)
                if v is None or r["fase"] not in FASES:
                    ignoradas.add(r["version"] if v is None else f"fase {r['fase']}")
                    continue
                theta = float(r["theta"]) if r["theta"] else None
                filas.append(
                    {
                        "version": v,
                        "equipo": r["equipo"],
                        "N": int(r["N"]),
                        "theta": theta,
                        "p": int(r["p"]),
                        "paso": int(r["paso"]),
                        "fase": r["fase"],
                        "s": float(r["segundos"]),
                        "dist": distribucion_de(archivo.name),
                    }
                )
        for x in sorted(ignoradas):  # secuencial sin base_c_/base_python_ en el nombre
            print(f"graficas: {archivo.name}: se ignoran las filas de {x}", file=sys.stderr)
    return filas


def leer_equipos(rutas):
    """{equipo: (nucleos, hilos)} de los CSV con columna nucleos."""
    equipos = {}
    for archivo in archivos_csv(rutas):
        with open(archivo, newline="", encoding="utf-8") as f:
            lector = csv.DictReader(f)
            if "nucleos" in (lector.fieldnames or ()):
                for r in lector:
                    equipos[r["equipo"]] = (int(r["nucleos"]), int(r["hilos"] or r["nucleos"]))
    return equipos


def agregar(filas):
    """{(equipo, dist, N, theta, version, p): {"fases": {fase: s por paso}, "total": s}}."""
    grupos = defaultdict(list)
    for r in filas:
        grupos[(r["equipo"], r["dist"], r["N"], r["theta"], r["version"], r["p"])].append(r)
    medidas = {}
    for clave, rs in grupos.items():
        if any(r["paso"] >= 1 for r in rs):
            rs = [r for r in rs if r["paso"] >= 1]
        por_fase = defaultdict(list)
        for r in rs:
            por_fase[r["fase"]].append(r["s"])
        fases = {f: sum(s) / len(s) for f, s in por_fase.items()}
        medidas[clave] = {"fases": fases, "total": sum(fases.values())}
    return medidas


def series(medidas, referencia):
    """{(equipo, dist, N, theta): {version: {"p", "tiempo", "speedup", "eficiencia"}}}.

    Una versión sin su tiempo de referencia no tiene serie (no se inventa el speedup).
    """
    resultado = defaultdict(dict)
    for (*grupo, v, p) in sorted(medidas, key=lambda k: (str(k[:5]), k[5])):
        ref = medidas.get((*grupo, v if referencia == "propia" else BASE.get(v), 1))
        if v not in BASE or ref is None:
            continue
        s = resultado[tuple(grupo)].setdefault(
            v, {"p": [], "tiempo": [], "speedup": [], "eficiencia": []}
        )
        t = medidas[(*grupo, v, p)]["total"]
        s["p"].append(p)
        s["tiempo"].append(t)
        s["speedup"].append(ref["total"] / t)
        s["eficiencia"].append(ref["total"] / t / p)
    return dict(resultado)


def nombre_grupo(grupo):
    equipo, dist, n, theta = grupo
    return f"{equipo}_{dist.replace(' ', '-')}_N{n}_theta{'-' if theta is None else f'{theta:g}'}"


def titulo(grupo):
    equipo, dist, n, theta = grupo
    return f"{equipo} · {dist} · N = {n} · θ = {'—' if theta is None else f'{theta:g}'}"


def grafica_escalado(serie, metrica, grupo, equipo, referencia, ruta):
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    p_max = max(max(s["p"]) for s in serie.values())
    if metrica == "speedup":
        ax.plot([1, p_max], [1, p_max], color="#7AB2B2", ls=(0, (5, 5)), label="ideal")
    else:
        ax.axhline(1, color="#7AB2B2", ls=(0, (5, 5)), label="ideal")
    for v, s in serie.items():
        color, marca, trazo = ESTILO[v]
        ax.plot(s["p"], s[metrica], color=color, marker=marca, ls=trazo, label=v)
    if equipo:  # dónde se acaban los núcleos físicos y los hilos
        nucleos, hilos = equipo
        marcas = {nucleos: "núcleos", hilos: "hilos"}
        if nucleos == hilos:  # sin SMT: una sola línea
            marcas = {nucleos: "núcleos = hilos"}
        for x, texto in marcas.items():
            ax.axvline(x, color="#09637E", alpha=0.4, ls=":")
            ax.annotate(
                texto,
                (x, 1),
                xytext=(4, -4),
                textcoords="offset points",
                xycoords=("data", "axes fraction"),
                va="top",
                color="#09637E",
            )
    contra = "su p = 1" if referencia == "propia" else "la secuencial de su lenguaje"
    ax.set(
        xlabel="procesos o hilos (p)", title=titulo(grupo), ylabel=f"{metrica} (contra {contra})"
    )
    ax.set_ylim(bottom=0)
    ax.grid(alpha=0.3)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(ruta, dpi=150)
    plt.close(fig)


def grafica_fases(medidas, grupo, ruta):
    """Barras apiladas: segundos por paso de cada fase, una barra por versión y p."""
    claves = sorted((k for k in medidas if k[:4] == grupo), key=lambda k: (k[4], k[5]))
    # constrained deja lugar a la leyenda de abajo («outside»), sin tapar las barras.
    fig, ax = plt.subplots(figsize=(6.4, 1.6 + 0.35 * len(claves)), layout="constrained")
    etiquetas = [f"{k[4]} p={k[5]}" for k in claves]
    izquierda = [0.0] * len(claves)
    for fase in FASES:
        anchos = [medidas[k]["fases"].get(fase, 0.0) for k in claves]
        if any(anchos):
            ax.barh(
                etiquetas,
                anchos,
                left=izquierda,
                color=COLOR_FASE[fase],
                edgecolor="#7AB2B2",
                linewidth=0.5,
                label=fase,
            )
            izquierda = [a + b for a, b in zip(izquierda, anchos, strict=True)]
    ax.invert_yaxis()
    ax.set(xlabel="segundos por paso", title=titulo(grupo))
    fig.legend(frameon=False, fontsize="small", ncols=5, loc="outside lower center")
    fig.savefig(ruta, dpi=150)
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("rutas", nargs="+", help="CSV de --timing o carpetas con ellos")
    ap.add_argument("--salida", default="docs/informe/figuras", help="carpeta de las figuras")
    ap.add_argument(
        "--referencia",
        choices=("propia", "base"),
        default="propia",
        help="speedup contra su p = 1 (propia) o contra la secuencial (base)",
    )
    a = ap.parse_args(argv)
    medidas = agregar(leer_tiempos(a.rutas))
    if not medidas:
        print("graficas: no hay CSV de tiempos en " + " ".join(a.rutas), file=sys.stderr)
        return 1
    equipos = leer_equipos(a.rutas)
    por_grupo = series(medidas, a.referencia)
    salida = Path(a.salida)
    salida.mkdir(parents=True, exist_ok=True)
    grupos = sorted({k[:4] for k in medidas}, key=str)
    for grupo in grupos:
        nombre = nombre_grupo(grupo)
        if grupo in por_grupo:
            for metrica in ("speedup", "eficiencia"):
                grafica_escalado(
                    por_grupo[grupo],
                    metrica,
                    grupo,
                    equipos.get(grupo[0]),
                    a.referencia,
                    salida / f"{metrica}_{nombre}.png",
                )
        grafica_fases(medidas, grupo, salida / f"fases_{nombre}.png")
    print(f"graficas: {len(grupos)} grupo{'s' if len(grupos) != 1 else ''} en {salida}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
