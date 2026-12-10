"""comparar: escalado de pc2-camila con 3 repeticiones (publicado) frente a 5 (esta carpeta).

Imprime, por distribución y versión, el total de los pasos 1 a 10 con p = 1 en las dos
mediciones y el speedup de cada p; después, la dispersión entre repeticiones de cada
combinación: (máximo - mínimo) / mediana. Desde la raíz del repo:
    python3 resultados/escalado_5reps/comparar.py
"""

import re
import statistics
import sys
from pathlib import Path

sys.path.insert(0, "tools")
from medir_escalado import fases  # noqa: E402  (lee el --timing y suma cada fase)

VERSIONES = ["base_c", "openmp", "pthreads", "base_python", "multiprocessing", "mpi"]
PS = [1, 2, 4, 6, 8, 12, 16]
VIEJO = Path("resultados/escalado/pc2-camila")
NUEVO = Path("resultados/escalado_5reps/escalado/pc2-camila")


def total(carpeta, version, dist, p):
    return sum(fases(carpeta / version / f"{version}_pc2-camila_{dist}_200000_p{p}.csv").values())


def speedups():
    for dist in ["uniforme", "cumulos"]:
        print(f"\n{dist}: total con p = 1 (3 reps / 5 reps) y speedup de cada p (3 -> 5)")
        for v in VERSIONES:
            t1v, t1n = total(VIEJO, v, dist, 1), total(NUEVO, v, dist, 1)
            fila = f"  {v:16s} {t1v:6.2f} / {t1n:6.2f} s ({100 * (t1n / t1v - 1):+5.1f} %)"
            for p in [] if v.startswith("base_") else PS[1:]:
                antes, ahora = t1v / total(VIEJO, v, dist, p), t1n / total(NUEVO, v, dist, p)
                fila += f" | p{p} {antes:.2f}->{ahora:.2f}"
            print(fila)


def dispersion():
    print()
    for nombre, carpeta in [("3 reps", VIEJO), ("5 reps", NUEVO)]:
        grupos = {}
        for ruta in carpeta.glob("*/repeticiones/*.csv"):
            clave = re.match(r"(.+)_(uniforme|cumulos)_200000_p(\d+)_r\d+\.csv", ruta.name).groups()
            grupos.setdefault(clave, []).append(sum(fases(ruta).values()))
        disp = sorted((max(t) - min(t)) / statistics.median(t) for t in grupos.values())
        print(f"{nombre}: {len(grupos)} combinaciones; (máx - mín) / mediana: mediana "
              f"{100 * statistics.median(disp):.1f} %, máximo {100 * disp[-1]:.0f} %, "
              f"{sum(d > 0.10 for d in disp)} sobre 10 %")  # fmt: skip


if __name__ == "__main__":
    speedups()
    dispersion()
