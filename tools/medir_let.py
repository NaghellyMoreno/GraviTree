"""medir_let: tamaño de la LET y costo del árbol combinado de v2 con N = 200 000.

No es una prueba: completa «Lo que falta medir» de docs/ALGORITMO.md («Plan de
paralelización de v2»). Usa simular_combinado de tests/python/apoyo.py (p procesos
simulados, sin MPI), la misma de E7, y no hace suma directa.

Por cada distribución (uniforme y Plummer, semilla 42), θ = 0,5 y p ∈ {2, 4, 8}, imprime:
- |LET_k| / N_remoto, con N_remoto = N − n_k: el promedio y el máximo sobre los procesos;
- n_k + |LET_k| por proceso (el tamaño del árbol combinado);
- la razón de interacciones combinado/global por proceso y la total;
- el tiempo de acc_indices de cada proceso frente al de acc_rango global / p.

Uso, desde la raíz con el entorno activo:
    python tools/medir_let.py [-n 200000]
"""

import argparse
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tests" / "python"))

from apoyo import (  # noqa: E402
    construir,
    generar_plummer,
    generar_uniforme,
    simular_combinado,
)

from gravitree.dominio.fuerzas import acc_rango  # noqa: E402

EPS = 0.01
THETA = 0.5
PROCESOS = (2, 4, 8)


def medir(nombre, datos):
    pos, m, claves, caja, _ = datos
    n = len(m)
    acc = np.zeros((n, 3))
    inter_g = np.zeros(n, dtype=np.int64)
    arbol = construir((pos, m, claves, caja))
    t0 = time.perf_counter()
    acc_rango(arbol, pos, m, 0, n, THETA, EPS, acc, inter_g)
    t_global = time.perf_counter() - t0
    print(f"{nombre}: N = {n}, θ = 0,5, acc_rango global {t_global:.2f} s")
    for p in PROCESOS:
        tiempos = []
        _, inter, n_let, n_comb = simular_combinado(datos, THETA, p, EPS, tiempos)
        c = [n * k // p for k in range(p + 1)]
        q = n_let / (n - np.diff(c))
        razon = [inter[c[k] : c[k + 1]].mean() / inter_g[c[k] : c[k + 1]].mean() for k in range(p)]
        print(f"  p = {p}: |LET|/N_remoto promedio {q.mean():.4f}, máximo {q.max():.4f}")
        print(f"    n_k + |LET| {n_comb.tolist()}")
        total = inter.sum() / inter_g.sum()
        print(f"    interacciones comb./global {np.round(razon, 4).tolist()}, total {total:.4f}")
        print(f"    acc_indices por proceso {np.round(tiempos, 3).tolist()} s")
        print(f"    máximo {max(tiempos):.3f} s; acc_rango global / p {t_global / p:.3f} s")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("-n", type=int, default=200_000)
    n = ap.parse_args().n
    simular_combinado(generar_uniforme(200, 1), THETA, 2, EPS)  # compila antes de medir
    medir("uniforme", generar_uniforme(n, 42))
    medir("plummer", generar_plummer(n, 42, 0.05, 0.5))


if __name__ == "__main__":
    main()
