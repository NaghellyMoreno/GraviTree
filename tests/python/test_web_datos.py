"""Pruebas de tools/web_datos.py (empaqueta resultados/*.csv para web/resultados.html)."""

import importlib.util
import json
import subprocess
import sys
from pathlib import Path

RAIZ = Path(__file__).resolve().parents[2]

# tools/ no es un paquete: se carga el archivo directamente.
_spec = importlib.util.spec_from_file_location("web_datos", RAIZ / "tools" / "web_datos.py")
web_datos = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(web_datos)

PREFIJO = "window.GRAVITREE_DATOS = "


def leer(ruta):
    texto = ruta.read_text(encoding="utf-8")
    assert texto.startswith(PREFIJO)
    return json.loads(texto[len(PREFIJO) :].rstrip().rstrip(";"))


def test_empaqueta_todos_los_csv_en_orden(tmp_path):
    (tmp_path / "openmp_pc1_uniforme.csv").write_text(
        "version,equipo\nopenmp,pc1\n", encoding="utf-8"
    )
    (tmp_path / "base_c_pc1_uniforme.csv").write_text("version\nsecuencial\n", encoding="utf-8")
    (tmp_path / "notas.txt").write_text("no es csv", encoding="utf-8")
    salida = tmp_path / "web" / "datos.js"
    n = web_datos.empaquetar(tmp_path, salida)
    assert n == 2
    datos = leer(salida)
    assert [d["archivo"] for d in datos] == ["base_c_pc1_uniforme.csv", "openmp_pc1_uniforme.csv"]
    assert datos[1]["texto"] == "version,equipo\nopenmp,pc1\n"


def test_sin_csv_escribe_lista_vacia(tmp_path):
    salida = tmp_path / "datos.js"
    assert web_datos.empaquetar(tmp_path, salida) == 0
    assert leer(salida) == []


def test_texto_que_cerraria_un_script_queda_escapado(tmp_path):
    (tmp_path / "raro_uniforme.csv").write_text("# </script><b>\n", encoding="utf-8")
    salida = tmp_path / "datos.js"
    web_datos.empaquetar(tmp_path, salida)
    assert "</script>" not in salida.read_text(encoding="utf-8")
    assert leer(salida)[0]["texto"] == "# </script><b>\n"


def test_linea_de_comandos(tmp_path):
    (tmp_path / "pthreads_pc1_cumulos.csv").write_text("version\npthreads\n", encoding="utf-8")
    salida = tmp_path / "datos.js"
    r = subprocess.run(
        [sys.executable, str(RAIZ / "tools" / "web_datos.py"), str(tmp_path), str(salida)],
        capture_output=True,
        text=True,
    )
    assert r.returncode == 0, r.stderr
    assert "1 archivo" in r.stdout
    assert len(leer(salida)) == 1
