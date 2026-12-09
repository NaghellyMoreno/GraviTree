"""Empaqueta los CSV de resultados/ en un .js para web/resultados.html.

Un navegador no deja que una página abierta con file:// lea otros archivos con
fetch, pero sí deja cargar un <script>. Por eso `make web` escribe todos los CSV
dentro de una variable global:

    window.GRAVITREE_DATOS = [{"archivo": "openmp_pc1_uniforme.csv", "texto": "..."}, ...];

El nombre del archivo viaja con el texto porque de él salen la distribución y el
lenguaje de la versión secuencial (ver web/js/modelo.js). Empaqueta los mismos archivos
que lee tools/graficas.py: los *.csv de la carpeta y los de escalado/<equipo>/<version>/,
no los de repeticiones/ ni los de otras subcarpetas. Tampoco los verificacion_<version>.csv
de tools/matriz_verificacion.sh: no son tiempos, y la página los mostraría como avisos.

Uso:
    python tools/web_datos.py resultados web/resultados/datos.js
"""

import argparse
import json
import sys
from pathlib import Path


def empaquetar(carpeta, salida):
    """Escribe `salida` con los CSV de `carpeta` y de sus medianas; devuelve cuántos."""
    carpeta = Path(carpeta)
    sueltos = [a for a in sorted(carpeta.glob("*.csv")) if not a.name.startswith("verificacion_")]
    archivos = sueltos + sorted(carpeta.glob("escalado/*/*/*.csv"))
    datos = [{"archivo": a.name, "texto": a.read_text(encoding="utf-8")} for a in archivos]
    # "</" escapado: el texto nunca puede cerrar el <script> que lo carga.
    contenido = json.dumps(datos, ensure_ascii=False, indent=1).replace("</", "<\\/")
    salida = Path(salida)
    salida.parent.mkdir(parents=True, exist_ok=True)
    salida.write_text(f"window.GRAVITREE_DATOS = {contenido};\n", encoding="utf-8")
    return len(datos)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("carpeta", help="carpeta con los CSV (resultados/)")
    ap.add_argument("salida", help="archivo .js que se escribe")
    a = ap.parse_args(argv)
    n = empaquetar(a.carpeta, a.salida)
    print(f"web: {n} archivo{'s' if n != 1 else ''} CSV en {a.salida}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
