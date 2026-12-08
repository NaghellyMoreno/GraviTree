"""Verificación de GraviTree: decide si una versión es correcta.

Compara el --dump-acc de una versión con la suma directa O(N²) calculada aquí con
NumPy, con el mismo núcleo que el dominio (docs/ALGORITMO.md, módulo `fuerzas`).
Si se pasa --energy, revisa además la deriva de energía del CSV.

Umbrales (docs/PLAN_DESARROLLO.md, sección 8):
- θ = 0: error relativo máximo < 1e-10 (< 1e-5 con --float, para CUDA, por la
  precisión mixta de su kernel de fuerzas).
- θ > 0: mediana del error relativo, con un límite según θ (el error aceptable crece
  con θ): < 1e-2 hasta θ = 0,5; < 2e-2 hasta 0,7; < 5e-2 hasta 1. Con θ > 1 es
  informativa.
- --energy: max_t |E_t − E_0| / |E_0| < 1e-3.

Código de salida: 0 si todo pasa, 1 si algo falla y 2 si un archivo no sirve.

Uso:
    python tools/verifica.py --input IC --acc ACC.bin --eps 0.01 --theta 0.5 \
        [--energy ENERGIA.csv] [--float]
"""

import argparse
import os
import sys

import numpy as np

UMBRAL_EXACTO = 1e-10  # θ = 0, float64
UMBRAL_EXACTO_FLOAT = 1e-5  # θ = 0, kernel de fuerzas en precisión mixta (CUDA)
# Límite de la mediana para θ > 0: pares (θ máximo, límite) en orden creciente. Cada θ
# usa el primer par con θ ≤ θ máximo; con θ > 1 la mediana es informativa. Cada límite
# deja al menos 1,5× sobre la mediana de la versión secuencial en las tres
# distribuciones con N = 2000 (docs/PLAN_DESARROLLO.md, sección 8).
LIMITES_MEDIANA = ((0.5, 1e-2), (0.7, 2e-2), (1.0, 5e-2))
UMBRAL_ENERGIA = 1e-3  # deriva máxima de la energía total

# Memoria de cada arreglo temporal de bloque×N×3 float64 en acc_referencia.
MEMORIA_BLOQUE = 64 * 2**20


class ErrorEntrada(Exception):
    """Un archivo no existe o no tiene el formato del contrato."""


def leer_entrada(ruta):
    """(pos, m) del archivo de condiciones iniciales: N filas `x y z vx vy vz m`."""
    datos = np.loadtxt(ruta, comments="#", ndmin=2)
    if datos.size == 0:
        raise ErrorEntrada(f"{ruta}: no tiene partículas")
    if datos.shape[1] != 7:
        raise ErrorEntrada(f"{ruta}: se esperaban 7 columnas y hay {datos.shape[1]}")
    return datos[:, 0:3], datos[:, 6]


def leer_acc(ruta, n):
    """Aceleraciones de --dump-acc: N×3 float64, en el orden original del archivo."""
    esperado = n * 3 * 8
    encontrado = os.path.getsize(ruta)
    if encontrado != esperado:
        raise ErrorEntrada(
            f"{ruta}: se esperaban {esperado} bytes (N = {n} × 3 × 8) "
            f"y el archivo tiene {encontrado}"
        )
    return np.fromfile(ruta, dtype=np.float64).reshape(n, 3)


def leer_total(ruta):
    """Columna `total` del CSV de --energy (paso,cinetica,potencial,total)."""
    with open(ruta) as f:
        cabecera = f.readline().strip().split(",")
    if "total" not in cabecera:
        raise ErrorEntrada(f"{ruta}: la cabecera no tiene la columna total")
    datos = np.loadtxt(ruta, delimiter=",", skiprows=1, ndmin=2)
    if datos.size == 0:
        raise ErrorEntrada(f"{ruta}: no tiene filas")
    return datos[:, cabecera.index("total")]


def acc_referencia(pos, m, eps, bloque=None):
    """Suma directa: a_i = Σ_{j≠i} m_j·d / (|d|² + ε²)^(3/2), con d = x_j − x_i y G = 1.

    Igual que acc_directa del dominio: salta j == i y, si |d|² + ε² = 0, no suma ese j.
    Se calcula por bloques de filas: cada bloque ocupa bloque×N×3, nunca N×N×3. Por
    defecto, el bloque más grande que cabe en MEMORIA_BLOQUE (N = 2000: 1398 filas).
    """
    n = len(m)
    if bloque is None:
        bloque = max(1, MEMORIA_BLOQUE // (n * 3 * 8))
    acc = np.empty((n, 3))
    for i0 in range(0, n, bloque):
        i1 = min(i0 + bloque, n)
        d = pos[None, :, :] - pos[i0:i1, None, :]  # d[i, j] = x_j − x_i, forma (b, N, 3)
        s = np.sum(d * d, axis=2) + eps**2  # |d|² + ε², forma (b, N)
        filas = np.arange(i1 - i0)
        s[filas, i0 + filas] = 0.0  # j == i: se marca con 0 para no sumarlo
        peso = np.zeros_like(s)
        np.divide(m[None, :], s * np.sqrt(s), out=peso, where=s > 0.0)
        acc[i0:i1] = np.sum(peso[:, :, None] * d, axis=1)
    return acc


def errores_relativos(acc, ref):
    """|a − a_ref| / |a_ref| por partícula. Si |a_ref| = 0: 0 si a = a_ref, si no infinito."""
    num = np.linalg.norm(acc - ref, axis=1)
    den = np.linalg.norm(ref, axis=1)
    err = np.where(num <= 0.0, 0.0, np.inf)  # num ≥ 0
    np.divide(num, den, out=err, where=den > 0.0)
    return err


def deriva_energia(total):
    """max_t |E_t − E_0| / |E_0|."""
    if not total[0]:  # E_0 exactamente 0
        raise ErrorEntrada("la energía inicial es 0: la deriva relativa no está definida")
    return float(np.max(np.abs(total - total[0])) / abs(total[0]))


def limite_mediana(theta):
    """Límite de la mediana del error relativo para θ > 0, o None si es informativa (θ > 1)."""
    for theta_max, limite in LIMITES_MEDIANA:
        if theta <= theta_max:
            return limite
    return None


def comprobaciones(err, theta, en_float, deriva=None):
    """Filas (nombre, valor, umbral, pasa). umbral y pasa son None en las informativas."""
    mediana = float(np.median(err))
    p99 = float(np.percentile(err, 99))
    maximo = float(np.max(err))
    if theta <= 0.0:  # main rechaza θ < 0: esto es θ = 0
        umbral = UMBRAL_EXACTO_FLOAT if en_float else UMBRAL_EXACTO
        filas = [
            ("error relativo: mediana", mediana, None, None),
            ("error relativo: p99", p99, None, None),
            ("error relativo: máximo", maximo, umbral, maximo < umbral),
        ]
    else:
        limite = limite_mediana(theta)
        pasa = None if limite is None else mediana < limite
        filas = [
            ("error relativo: mediana", mediana, limite, pasa),
            ("error relativo: p99", p99, None, None),
            ("error relativo: máximo", maximo, None, None),
        ]
    if deriva is not None:
        filas.append(
            ("energía: max |E_t − E_0|/|E_0|", deriva, UMBRAL_ENERGIA, deriva < UMBRAL_ENERGIA)
        )
    return filas


def imprimir(filas):
    print(f"{'comprobación':<34}{'valor':>12}  {'umbral':>9}  resultado")
    for nombre, valor, umbral, pasa in filas:
        texto_umbral = "—" if umbral is None else f"< {umbral:.0e}"
        resultado = "(informativo)" if pasa is None else ("PASA" if pasa else "FALLA")
        print(f"{nombre:<34}{valor:>12.3e}  {texto_umbral:>9}  {resultado}")


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Verifica las salidas de una versión de GraviTree."
    )
    parser.add_argument("--input", required=True, help="condiciones iniciales")
    parser.add_argument("--acc", required=True, help="binario de --dump-acc")
    parser.add_argument("--eps", type=float, required=True, help="suavizado ε de la corrida")
    parser.add_argument("--theta", type=float, required=True, help="θ de la corrida")
    parser.add_argument("--energy", help="CSV de --energy (paso,cinetica,potencial,total)")
    parser.add_argument("--float", action="store_true", help="tolerancia de float (CUDA)")
    args = parser.parse_args(argv)
    if args.eps < 0 or args.theta < 0:
        parser.error("--eps y --theta no pueden ser negativos")

    try:
        pos, m = leer_entrada(args.input)
        acc = leer_acc(args.acc, len(m))
        deriva = deriva_energia(leer_total(args.energy)) if args.energy else None
    except (ErrorEntrada, OSError, ValueError) as e:
        print(f"verifica: error: {e}", file=sys.stderr)
        return 2

    err = errores_relativos(acc, acc_referencia(pos, m, args.eps))
    filas = comprobaciones(err, args.theta, args.float, deriva)
    print(f"verifica: N = {len(m)}, θ = {args.theta}, ε = {args.eps}")
    imprimir(filas)
    return 0 if all(pasa for _, _, _, pasa in filas if pasa is not None) else 1


if __name__ == "__main__":
    sys.exit(main())
