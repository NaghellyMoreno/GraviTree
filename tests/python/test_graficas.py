"""Pruebas de tools/graficas.py (speedup, eficiencia y fases desde los CSV de --timing)."""

import importlib.util
from pathlib import Path

import pytest

RAIZ = Path(__file__).resolve().parents[2]

# tools/ no es un paquete: se carga el archivo directamente.
_spec = importlib.util.spec_from_file_location("graficas", RAIZ / "tools" / "graficas.py")
graficas = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(graficas)

CABECERA = "version,equipo,N,p,theta,paso,fase,segundos\n"


def csv_tiempos(ruta, version, p, por_fase, pasos=(1, 2), equipo="pc1", n=20000, theta=0.5):
    """Escribe un CSV de --timing: `por_fase` son los segundos de cada fase en cada paso."""
    filas = [CABECERA]
    for paso in pasos:
        for fase, s in por_fase.items():
            filas.append(f"{version},{equipo},{n},{p},{theta},{paso},{fase},{s}\n")
    ruta.write_text("".join(filas), encoding="utf-8")
    return ruta


def test_distribucion_y_version_salen_del_nombre():
    assert graficas.distribucion_de("openmp_pc1_cumulos_50000_p4.csv") == "cumulos"
    assert graficas.distribucion_de("openmp_pc1_50000.csv") == "sin indicar"
    assert graficas.version_de("openmp", "openmp_pc1.csv") == "openmp"
    assert graficas.version_de("secuencial", "base_c_pc1_uniforme.csv") == "secuencial_c"
    assert graficas.version_de("secuencial", "base_python_pc1.csv") == "secuencial_python"
    # Sin c ni python en el nombre no se sabe cuál base es.
    assert graficas.version_de("secuencial", "secuencial_pc1.csv") is None


def test_lee_solo_csv_de_tiempos(tmp_path):
    csv_tiempos(tmp_path / "openmp_pc1_uniforme.csv", "openmp", 2, {"recorrido": 1.0})
    (tmp_path / "equipos.csv").write_text("equipo,nucleos,hilos,descripcion\npc1,6,12,x\n")
    (tmp_path / "verificacion_openmp.csv").write_text(
        "version,distribucion,theta,p\nopenmp,u,0,1\n"
    )
    filas = graficas.leer_tiempos([tmp_path])
    assert len(filas) == 2
    assert {f["dist"] for f in filas} == {"uniforme"}


def test_lee_escalado_por_equipo_y_version_pero_no_las_repeticiones(tmp_path):
    # resultados/escalado/<equipo>/<version>/: la mediana; repeticiones/ y otras carpetas, no.
    carpeta = tmp_path / "escalado" / "pc1" / "openmp"
    (carpeta / "repeticiones").mkdir(parents=True)
    (tmp_path / "medicion_v1").mkdir()
    csv_tiempos(carpeta / "openmp_pc1_uniforme_20000_p2.csv", "openmp", 2, {"recorrido": 1.0})
    csv_tiempos(carpeta / "repeticiones" / "openmp_uniforme_r0.csv", "openmp", 2, {"orden": 9.0})
    csv_tiempos(tmp_path / "medicion_v1" / "mp_cumulos.csv", "multiprocessing", 1, {"orden": 9.0})
    csv_tiempos(tmp_path / "escalado" / "pc1" / "sueltos_cumulos.csv", "mpi", 1, {"orden": 9.0})
    csv_tiempos(tmp_path / "pthreads_pc1_cumulos.csv", "pthreads", 4, {"recorrido": 2.0})
    filas = graficas.leer_tiempos([tmp_path])
    assert {(f["version"], f["fase"], f["dist"]) for f in filas} == {
        ("openmp", "recorrido", "uniforme"),
        ("pthreads", "recorrido", "cumulos"),
    }


def test_agregar_ignora_el_paso_0_y_promedia(tmp_path):
    ruta = tmp_path / "openmp_pc1_uniforme.csv"
    csv_tiempos(ruta, "openmp", 1, {"recorrido": 9.0}, pasos=(0,))
    texto = ruta.read_text() + "openmp,pc1,20000,1,0.5,1,recorrido,1.0\n"
    texto += "openmp,pc1,20000,1,0.5,2,recorrido,3.0\n"
    texto += "openmp,pc1,20000,1,0.5,1,orden,0.5\n"
    ruta.write_text(texto)
    medidas = graficas.agregar(graficas.leer_tiempos([ruta]))
    (m,) = medidas.values()
    assert m["fases"] == {"recorrido": 2.0, "orden": 0.5}
    assert m["total"] == pytest.approx(2.5)


def test_speedup_y_eficiencia_contra_su_p1(tmp_path):
    for p, s in [(1, 8.0), (2, 4.0), (4, 2.5)]:
        csv_tiempos(tmp_path / f"openmp_pc1_uniforme_p{p}.csv", "openmp", p, {"recorrido": s})
    medidas = graficas.agregar(graficas.leer_tiempos([tmp_path]))
    (serie,) = graficas.series(medidas, "propia").values()
    assert serie["openmp"]["p"] == [1, 2, 4]
    assert serie["openmp"]["speedup"] == pytest.approx([1.0, 2.0, 3.2])
    assert serie["openmp"]["eficiencia"] == pytest.approx([1.0, 1.0, 0.8])


def test_speedup_contra_la_base_de_su_lenguaje(tmp_path):
    csv_tiempos(tmp_path / "base_c_pc1_uniforme.csv", "secuencial", 1, {"recorrido": 6.0})
    csv_tiempos(tmp_path / "base_python_pc1_uniforme.csv", "secuencial", 1, {"recorrido": 60.0})
    csv_tiempos(tmp_path / "openmp_pc1_uniforme.csv", "openmp", 2, {"recorrido": 3.0})
    csv_tiempos(tmp_path / "mpi_pc1_uniforme.csv", "mpi", 2, {"recorrido": 20.0})
    medidas = graficas.agregar(graficas.leer_tiempos([tmp_path]))
    (serie,) = graficas.series(medidas, "base").values()
    assert serie["openmp"]["speedup"] == pytest.approx([2.0])
    assert serie["mpi"]["speedup"] == pytest.approx([3.0])
    # Las bases no son series de escalado.
    assert "secuencial_c" not in serie


def test_sin_referencia_no_hay_speedup(tmp_path):
    csv_tiempos(tmp_path / "openmp_pc1_uniforme.csv", "openmp", 2, {"recorrido": 3.0})
    medidas = graficas.agregar(graficas.leer_tiempos([tmp_path]))
    assert graficas.series(medidas, "propia") == {}


def test_main_escribe_las_tres_figuras(tmp_path):
    datos = tmp_path / "resultados"
    datos.mkdir()
    for p, s in [(1, 8.0), (2, 4.0)]:
        csv_tiempos(datos / f"openmp_pc1_uniforme_p{p}.csv", "openmp", p, {"recorrido": s})
    (datos / "equipos.csv").write_text("equipo,nucleos,hilos,descripcion\npc1,6,12,x\n")
    salida = tmp_path / "figuras"
    assert graficas.main([str(datos), "--salida", str(salida)]) == 0
    nombres = sorted(a.name for a in salida.iterdir())
    base = "pc1_uniforme_N20000_theta0.5"
    assert nombres == [f"eficiencia_{base}.png", f"fases_{base}.png", f"speedup_{base}.png"]
    assert all((salida / n).stat().st_size > 0 for n in nombres)


def test_main_sin_datos_devuelve_1(tmp_path):
    assert graficas.main([str(tmp_path), "--salida", str(tmp_path / "f")]) == 1
