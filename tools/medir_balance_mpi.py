"""medir_balance_mpi: desbalance de la partición por conteo de v2, sin MPI.

No es una prueba: es la medición del análisis de la fase 6 (informe, sección 5). En v2 el
CSV de tiempos es del proceso 0, y la espera de un proceso más lento queda en su fase
`comunicacion` (docs/ALGORITMO.md, «Plan de paralelización de v2»). Para saber si el salto
de `comunicacion` con p = 6 es desbalance, este script calcula el costo del recorrido de
cada proceso sin lanzarlos:

- el costo de una partícula son sus interacciones en acc_rango (la medida de costo del
  dominio), con el árbol global: en el árbol combinado de v2 son exactamente las mismas
  (informe, sección 2, v2);
- el tramo del proceso k son las posiciones [N·k/p, N·(k+1)/p) del orden Morton, las de la
  partición por conteo (python/gravitree/versiones/v2_mpi/particion.py).

Por cada p imprime las interacciones del proceso 0, las del más cargado, la razón
máximo / promedio (1 = balance perfecto) y la fracción de espera del proceso 0,
(máximo − propio) / máximo.

Uso, desde la raíz con el entorno activo (las entradas las genera make bench en data/):
    python tools/medir_balance_mpi.py data/cumulos_200000.txt data/uniforme_200000.txt
"""

import argparse
import sys
from pathlib import Path

import numpy as np

raiz = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(raiz / "python"))
sys.path.insert(0, str(raiz / "tests" / "python"))

from apoyo import construir, ordenar_particulas  # noqa: E402

from gravitree.adaptadores.io_texto import leer_particulas  # noqa: E402
from gravitree.dominio.fuerzas import acc_rango  # noqa: E402

EPS = 0.01
THETA = 0.5
PROCESOS = (1, 2, 4, 6, 8, 12, 16)


def interacciones_por_particula(ruta, theta):
    """Interacciones de cada partícula, en orden Morton."""
    ps = leer_particulas(ruta)
    pos, m, claves, caja, _ = ordenar_particulas(ps.pos, ps.m)
    arbol = construir((pos, m, claves, caja))
    n = len(m)
    acc = np.zeros((n, 3))
    inter = np.zeros(n, dtype=np.int64)
    acc_rango(arbol, pos, m, 0, n, theta, EPS, acc, inter)
    return inter


def costo_por_proceso(inter, p):
    """Suma de interacciones de cada tramo de la partición por conteo."""
    n = len(inter)
    return np.array([inter[n * k // p : n * (k + 1) // p].sum() for k in range(p)])


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("entradas", nargs="+")
    ap.add_argument("--theta", type=float, default=THETA)
    a = ap.parse_args()
    print("entrada,p,inter_proceso0,inter_maximo,proceso_maximo,maximo_sobre_promedio,espera_p0")
    for ruta in a.entradas:
        inter = interacciones_por_particula(ruta, a.theta)
        for p in PROCESOS:
            c = costo_por_proceso(inter, p)
            k = int(np.argmax(c))
            espera = (c[k] - c[0]) / c[k]
            print(f"{Path(ruta).name},{p},{c[0]},{c[k]},{k},{c[k] / c.mean():.3f},{espera:.3f}")


if __name__ == "__main__":
    main()
