"""Resume y dibuja las muestras de bateria.sh.

Uso: python analizar.py datos figuras > resumen_cpu.txt
Para cada corrida, solo mientras corre el programa (las muestras de 1 s antes y después
se descartan), suma la ocupación de las CPU: cuántas CPU estuvieron ocupadas en cada
muestra. media, p10 (percentil 10) y %<p (fracción de muestras con menos de p - 0,5
CPU ocupadas, es decir, con algún hilo parado) resumen esa suma.
"""

import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

DATOS, FIGURAS = Path(sys.argv[1]), Path(sys.argv[2])


def cargar(n):
    with open(DATOS / f"{n}.cpu.csv") as f:
        filas = list(csv.reader(f))
    a = np.array(filas[1:], dtype=float)
    return a[:, 0], a[:, 1:]


def ocupadas(n):
    """Tiempos y CPU ocupadas por muestra mientras corre el programa."""
    t, u = cargar(n)
    m = (t > 1.3) & (t < 1.0 + DURACION[n] - 0.2)
    return t[m], u[m].sum(axis=1)


def fases(n):
    """Segundos promedio por paso de cada fase, sin el paso 0."""
    ruta = DATOS / f"{n}.t.csv"
    if not ruta.exists():
        return {}
    suma = defaultdict(list)
    with open(ruta) as f:
        for r in csv.DictReader(f):
            if int(r["paso"]) > 0:
                suma[r["fase"]].append(float(r["segundos"]))
    return {k: sum(v) / len(v) for k, v in suma.items()}


DURACION = {}
with open(DATOS / "duraciones.txt") as f:
    for linea in f:
        campos = linea.split()
        DURACION[campos[0]] = float(campos[2])

print(
    f"{'corrida':28} {'p':>3} {'s':>6} {'media':>6} {'p10':>5} {'%<p':>4}  recorrido  comunicacion"
)
for n in DURACION:
    p = int(re.search(r"_p(\d+)_", n)[1])
    _, tot = ocupadas(n)
    fa = fases(n)
    rec = f"{fa['recorrido']:9.3f}" if fa else f"{'—':>9}"
    com = f"{fa['comunicacion']:13.3f}" if fa else f"{'—':>13}"
    print(
        f"{n:28} {p:3d} {DURACION[n]:6.1f} {tot.mean():6.2f} {np.percentile(tot, 10):5.2f}"
        f" {(tot < p - 0.5).mean() * 100:4.0f}  {rec}  {com}"
    )

for dist in ("cumulos", "concentrado"):
    nombres = [n for n in DURACION if n.endswith(dist) and not n.startswith("v2doble")]
    fig, ejes = plt.subplots(len(nombres), 1, figsize=(10, 1.6 * len(nombres)))
    for ax, n in zip(ejes, nombres, strict=True):
        t, u = cargar(n)
        ax.imshow(
            u.T,
            aspect="auto",
            origin="lower",
            cmap="Greens",
            vmin=0,
            vmax=1,
            extent=(t[0], t[-1], -0.5, u.shape[1] - 0.5),
            interpolation="nearest",
        )
        ax.set_ylabel("CPU", fontsize=7)
        ax.tick_params(labelsize=7)
        media = ocupadas(n)[1].mean()
        ax.set_title(f"{n}  (ocupación media {media:.2f} CPU)", fontsize=8, loc="left")
    ejes[-1].set_xlabel("tiempo (s)")
    fig.tight_layout()
    fig.savefig(FIGURAS / f"historial_cpu_{dist}.png", dpi=110)
    plt.close(fig)

    # Acercamiento a 6 s del medio de la corrida: static frente a dynamic.
    fig, ejes = plt.subplots(2, 1, figsize=(10, 3.2))
    for ax, n in zip(ejes, [f"v3_static_p6_{dist}", f"v3_dynamic_p6_{dist}"], strict=True):
        t, tot = ocupadas(n)
        centro = t[0] + (t[-1] - t[0]) / 2
        m = (t > centro - 3) & (t < centro + 3)
        ax.plot(t[m] - t[m][0], tot[m], lw=1, color="#2e7d32")
        ax.set_ylim(0, 6.5)
        ax.set_ylabel("CPU ocupadas", fontsize=7)
        ax.tick_params(labelsize=7)
        ax.set_title(n, fontsize=8, loc="left")
    ejes[-1].set_xlabel("tiempo (s), 6 s del medio de la corrida")
    fig.tight_layout()
    fig.savefig(FIGURAS / f"static_vs_dynamic_{dist}.png", dpi=110)
    plt.close(fig)
