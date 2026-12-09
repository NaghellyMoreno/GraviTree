"""Pruebas de tools/medir_escalado.py (escalado de la fase 6, lo que corre make bench)."""

import importlib.util
import os
import shutil
from pathlib import Path

import pytest
from conftest import binario_c

RAIZ = Path(__file__).resolve().parents[2]


def _cargar(nombre):
    # tools/ no es un paquete: se carga el archivo directamente.
    spec = importlib.util.spec_from_file_location(nombre, RAIZ / "tools" / f"{nombre}.py")
    modulo = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(modulo)
    return modulo


escalado = _cargar("medir_escalado")
graficas = _cargar("graficas")

CABECERA = "version,equipo,N,p,theta,paso,fase,segundos\n"


def equipos(carpeta, *filas):
    carpeta.mkdir(parents=True, exist_ok=True)
    texto = "equipo,nucleos,hilos,descripcion\n" + "".join(f + "\n" for f in filas)
    (carpeta / "equipos.csv").write_text(texto, encoding="utf-8")


# ---------- nombres: los que leen graficas.py y la web ----------


def test_es1_nombres_del_publicado_y_de_cada_repeticion():
    nombre = escalado.nombre_publicado("openmp", "pc1-karen", "cumulos", 200000, 4)
    assert nombre == "openmp_pc1-karen_cumulos_200000_p4.csv"
    assert (
        escalado.nombre_crudo("openmp", "cumulos", 200000, 4, 2)
        == "openmp_cumulos_200000_p4_r2.csv"
    )


@pytest.mark.parametrize(
    ("version", "esperada"),
    [("base_c", "secuencial_c"), ("base_python", "secuencial_python"), ("mpi", "mpi")],
)
def test_es2_graficas_reconoce_la_version_y_la_distribucion(version, esperada):
    # La columna version del CSV dice «secuencial»: la base sale del nombre del archivo.
    nombre = escalado.nombre_publicado(version, "pc-camila", "uniforme", 200000, 1)
    columna = "secuencial" if version.startswith("base_") else version
    assert graficas.version_de(columna, nombre) == esperada
    assert graficas.distribucion_de(nombre) == "uniforme"


# ---------- cuentas ----------


def test_es3_fases_suma_los_pasos_1_en_adelante(tmp_path):
    ruta = tmp_path / "t.csv"
    filas = [CABECERA]
    for paso, s in ((0, 100.0), (1, 1.0), (2, 2.0)):
        filas.append(f"openmp,pc,500,2,0.5,{paso},recorrido,{s}\n")
        filas.append(f"openmp,pc,500,2,0.5,{paso},orden,{s / 10}\n")
    ruta.write_text("".join(filas))
    total = escalado.fases(ruta)
    assert total["recorrido"] == pytest.approx(3.0)
    assert total["orden"] == pytest.approx(0.3)
    assert total["comunicacion"] == 0.0  # una fase que no aparece suma 0


def test_es4_mediana_baja_por_el_total():
    assert escalado.indice_mediana([3.0, 1.0, 2.0]) == 2
    assert escalado.indice_mediana([4.0, 1.0, 3.0, 2.0]) == 3  # con un número par, la menor


def test_es5_repite_todo_antes_de_la_siguiente_repeticion():
    orden = escalado.corridas(("uniforme", "cumulos"), (1, 2), 2)
    assert orden[:4] == [
        (0, "uniforme", 1),
        (0, "uniforme", 2),
        (0, "cumulos", 1),
        (0, "cumulos", 2),
    ]
    assert len(orden) == 8 and {r for r, _, _ in orden[4:]} == {1}


# ---------- argumentos que no sirven: código 2 ----------


@pytest.mark.parametrize(
    "argumentos",
    [
        ["cuda", "x"],  # versión que no mide esta herramienta
        ["base_c", "x", "-p", "1 2"],  # las bases solo con p = 1
        ["openmp", "x", "-p", "0 2"],
        ["openmp", "x", "-p", "dos"],
        ["openmp", "x", "-p", ""],
        ["openmp", "x", "--reps", "0"],
        ["openmp", "x", "-d", "plummer"],
        ["openmp", "x", "-n", "0"],
    ],
)
def test_es6_argumentos_invalidos(tmp_path, argumentos):
    equipos(tmp_path, "pc,6,12,x")
    codigo = escalado.main([*argumentos, "--equipo", "pc", "--carpeta", str(tmp_path)])
    assert codigo == 2


@pytest.mark.parametrize("equipo", ["otro", "pc-c", "py-lab", "lab-cumulos", "pc 1"])
def test_es7_equipo_que_no_esta_o_que_confunde_al_lector(tmp_path, equipo):
    equipos(tmp_path, "pc,6,12,x", f"{equipo.replace(' ', '')},6,12,x")
    if equipo == "otro":
        equipos(tmp_path, "pc,6,12,x")  # no está en equipos.csv
    codigo = escalado.main(["openmp", "x", "--equipo", equipo, "--carpeta", str(tmp_path)])
    assert codigo == 2


# ---------- de punta a punta, con la secuencial de C ----------


def correr_secuencial(tmp_path, *extra):
    binario = binario_c("build/cc/gravitree_secuencial")
    carpeta, datos = tmp_path / "resultados", tmp_path / "datos"
    equipos(carpeta, "pc-prueba,6,12,x")
    argumentos = ["base_c", str(binario), "--equipo", "pc-prueba", "-n", "300", "-d", "uniforme"]
    argumentos += ["--reps", "3", "--carpeta", str(carpeta), "--datos", str(datos), *extra]
    return escalado.main(argumentos), carpeta, datos


def test_es8_publica_la_repeticion_mediana(tmp_path, capsys):
    codigo, carpeta, datos = correr_secuencial(tmp_path)
    assert codigo == 0
    assert (datos / "uniforme_300.txt").exists()
    version = carpeta / "escalado" / "pc-prueba" / "base_c"
    crudos = sorted((version / "repeticiones").glob("*.csv"))
    assert [c.name for c in crudos] == [f"base_c_uniforme_300_p1_r{r}.csv" for r in range(3)]
    publicado = version / "base_c_pc-prueba_uniforme_300_p1.csv"
    assert sorted(version.glob("*.csv")) == [publicado]
    totales = [sum(escalado.fases(c).values()) for c in crudos]
    mediana = crudos[escalado.indice_mediana(totales)]
    assert publicado.read_bytes() == mediana.read_bytes()
    # Lo que lee graficas.py: una medida de la base de C con el equipo y el N.
    medidas = graficas.agregar(graficas.leer_tiempos([carpeta]))
    assert list(medidas) == [("pc-prueba", "uniforme", 300, 0.5, "secuencial_c", 1)]
    assert "base_c uniforme N = 300 p = 1" in capsys.readouterr().out


def test_es9_una_corrida_que_falla_da_1_y_no_publica(tmp_path):
    carpeta = tmp_path / "resultados"
    equipos(carpeta, "pc,6,12,x")
    falso = tmp_path / "falla.sh"
    falso.write_text("#!/bin/sh\necho 'se cayó' >&2\nexit 3\n")
    falso.chmod(0o755)
    argumentos = ["openmp", str(falso), "--equipo", "pc", "-n", "300", "-d", "uniforme"]
    argumentos += ["-p", "1", "--carpeta", str(carpeta), "--datos", str(tmp_path / "datos")]
    assert escalado.main(argumentos) == 1
    # Ningún CSV publicado en ningún lado: solo equipos.csv.
    publicados = [r for r in carpeta.rglob("*.csv") if "repeticiones" not in r.parts]
    assert publicados == [carpeta / "equipos.csv"]


@pytest.mark.skipif(shutil.which("gcc") is None, reason="sin gcc para OpenMP")
def test_es10_openmp_con_dos_p(tmp_path):
    binario = binario_c("build/omp/gravitree_openmp")
    carpeta = tmp_path / "resultados"
    equipos(carpeta, "pc,6,12,x")
    argumentos = ["openmp", str(binario), "--equipo", "pc", "-n", "300", "-d", "cumulos"]
    argumentos += [
        "-p",
        "1 2",
        "--reps",
        "1",
        "--carpeta",
        str(carpeta),
        "--datos",
        str(tmp_path / "d"),
    ]
    assert escalado.main(argumentos) == 0
    for p in (1, 2):
        publicado = carpeta / "escalado" / "pc" / "openmp" / f"openmp_pc_cumulos_300_p{p}.csv"
        texto = publicado.read_text().splitlines()
        assert texto[0] == CABECERA.strip()
        assert {fila.split(",")[3] for fila in texto[1:]} == {str(p)}  # la columna p
    assert os.path.isdir(carpeta / "escalado" / "pc" / "openmp" / "repeticiones")
