"""Condiciones iniciales de GraviTree.

Escribe un archivo con el formato del contrato (docs/ALGORITMO.md):
N filas `x y z vx vy vz m`, comentarios con `#`, float64.

Unidades: G = 1 y masa total 1 (cada partícula pesa 1/N).

Distribuciones:
- uniforme: posiciones uniformes en el cubo unitario [0, 1)^3, en reposo.
- cumulos: dos esferas de Plummer en x = -0.6 y x = +0.6 que se acercan.
- concentrado: una esfera de Plummer muy compacta en el origen, en reposo.

Uso:
    python tools/genera.py --dist uniforme -n 2000 --seed 42 --output tests/golden/ic_2000.txt
"""

import argparse
import sys

import numpy as np

DISTRIBUCIONES = ("uniforme", "cumulos", "concentrado")
SEMILLA = 42

# cumulos
RADIO_CUMULO = 0.1  # radio de escala de Plummer de cada cúmulo
CENTRO_CUMULO = 0.6  # distancia de cada cúmulo al origen sobre el eje x
VEL_CUMULO = 0.3  # rapidez con la que cada cúmulo va hacia el otro

# concentrado
RADIO_CONCENTRADO = 0.05

# Plummer: se descarta el 1 % exterior de la masa para no tener partículas
# a distancias enormes (con u = 0.99 el radio máximo es unas 12 veces a).
U_MAX = 0.99


def direcciones(rng, n):
    """n vectores unitarios con dirección uniforme en la esfera."""
    v = rng.normal(size=(n, 3))
    return v / np.linalg.norm(v, axis=1, keepdims=True)


def plummer(rng, n, a):
    """n posiciones de una esfera de Plummer de radio de escala a, centrada en 0.

    La masa encerrada en r es M(r) = r^3 / (r^2 + a^2)^(3/2). Si u = M(r) es
    uniforme, despejando r = a / sqrt(u^(-2/3) - 1).
    """
    u = U_MAX * (1.0 - rng.random(n))  # en (0, U_MAX]: nunca 0
    r = a / np.sqrt(u ** (-2.0 / 3.0) - 1.0)
    return r[:, None] * direcciones(rng, n)


def generar(dist, n, semilla):
    """Devuelve (pos, vel, m) con formas (n, 3), (n, 3) y (n,), en float64."""
    rng = np.random.default_rng(semilla)
    vel = np.zeros((n, 3))
    m = np.full(n, 1.0 / n)

    if dist == "uniforme":
        pos = rng.random(size=(n, 3))  # [0, 1)^3
    elif dist == "cumulos":
        n_izq = n // 2
        n_der = n - n_izq
        pos = np.vstack([plummer(rng, n_izq, RADIO_CUMULO), plummer(rng, n_der, RADIO_CUMULO)])
        pos[:n_izq, 0] -= CENTRO_CUMULO
        pos[n_izq:, 0] += CENTRO_CUMULO
        vel[:n_izq, 0] = VEL_CUMULO
        vel[n_izq:, 0] = -VEL_CUMULO
    elif dist == "concentrado":
        pos = plummer(rng, n, RADIO_CONCENTRADO)
    else:
        raise ValueError(f"distribución desconocida: {dist} (opciones: {DISTRIBUCIONES})")

    return pos, vel, m


def escribir(ruta, pos, vel, m, descripcion):
    """Escribe el archivo de condiciones iniciales; %.17g conserva cada float64 exacto."""
    datos = np.column_stack([pos, vel, m])
    encabezado = f"GraviTree · {descripcion}\nx y z vx vy vz m"
    np.savetxt(ruta, datos, fmt="%.17g", header=encabezado, comments="# ")


def main(argv=None):
    parser = argparse.ArgumentParser(description="Genera condiciones iniciales de GraviTree.")
    parser.add_argument("--dist", choices=DISTRIBUCIONES, required=True)
    parser.add_argument("-n", type=int, required=True, help="número de partículas")
    parser.add_argument("--seed", type=int, default=SEMILLA)
    parser.add_argument("--output", required=True, help="archivo de salida")
    args = parser.parse_args(argv)

    if args.n < 1:
        parser.error("-n debe ser al menos 1")

    pos, vel, m = generar(args.dist, args.n, args.seed)
    escribir(args.output, pos, vel, m, f"dist={args.dist} n={args.n} seed={args.seed}")


if __name__ == "__main__":
    sys.exit(main())
