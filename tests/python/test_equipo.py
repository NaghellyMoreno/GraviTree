"""Pruebas de tools/equipo.py (escribe la fila del equipo en resultados/equipos.csv)."""

import importlib.util
import platform
from pathlib import Path

import pytest

RAIZ = Path(__file__).resolve().parents[2]

# tools/ no es un paquete: se carga el archivo directamente.
_spec = importlib.util.spec_from_file_location("equipo", RAIZ / "tools" / "equipo.py")
equipo = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(equipo)

CABECERA = "equipo,nucleos,hilos,descripcion"


# ---------- lectura de lo que dice el sistema ----------


def test_e1_lscpu_cuenta_nucleos_e_hilos():
    # 4 hilos en 2 núcleos (SMT), con los comentarios que lscpu traduce al idioma.
    texto = "# Este es el formato analizable\n# Core,Socket\n0,0\n1,0\n0,0\n1,0\n"
    assert equipo.nucleos_lscpu(texto) == (2, 4)


def test_e2_lscpu_dos_sockets_con_los_mismos_ids_de_nucleo():
    # El id de núcleo se repite en cada socket: un núcleo es el par (núcleo, socket).
    texto = "# Core,Socket\n0,0\n1,0\n0,1\n1,1\n"
    assert equipo.nucleos_lscpu(texto) == (4, 4)


def test_e3_lscpu_sin_filas_es_error():
    with pytest.raises(ValueError):
        equipo.nucleos_lscpu("# Core,Socket\n")


def test_e4_modelo_de_cpuinfo():
    texto = "processor\t: 0\nmodel name\t: AMD Ryzen 7 5700X 8-Core Processor\nprocessor\t: 1\n"
    assert equipo.modelo_cpuinfo(texto) == "AMD Ryzen 7 5700X 8-Core Processor"
    assert equipo.modelo_cpuinfo("processor\t: 0\n") == ""  # ARM: no siempre lo trae


def test_e5_sysctl_de_macos():
    texto = "8\n8\nApple M2\n"
    assert equipo.leer_sysctl(texto) == (8, 8, "Apple M2")


# ---------- escritura de equipos.csv ----------


def test_e6_crea_el_archivo_con_cabecera(tmp_path):
    ruta = tmp_path / "resultados" / "equipos.csv"
    equipo.actualizar(ruta, "pc1-karen", 8, 16, "AMD Ryzen 7 5700X")
    assert ruta.read_text(encoding="utf-8") == f"{CABECERA}\npc1-karen,8,16,AMD Ryzen 7 5700X\n"


def test_e7_reemplaza_la_fila_del_equipo_y_conserva_las_demas(tmp_path):
    ruta = tmp_path / "equipos.csv"
    ruta.write_text(f"{CABECERA}\npc1-karen,1,1,vieja\npc2-camila,6,12,Intel\n", encoding="utf-8")
    equipo.actualizar(ruta, "pc1-karen", 8, 16, "AMD")
    assert ruta.read_text(encoding="utf-8") == (
        f"{CABECERA}\npc1-karen,8,16,AMD\npc2-camila,6,12,Intel\n"
    )
    equipo.actualizar(ruta, "pc3", 4, 4, "")
    assert ruta.read_text(encoding="utf-8").endswith("pc2-camila,6,12,Intel\npc3,4,4,\n")


def test_e8_la_descripcion_no_rompe_el_csv(tmp_path):
    # La página separa por comas, sin comillas: una coma en el modelo partiría la fila.
    ruta = tmp_path / "equipos.csv"
    equipo.actualizar(ruta, "pc1", 2, 4, "Intel(R) Core(TM), 2.4GHz\n")
    assert ruta.read_text(encoding="utf-8").splitlines()[1] == "pc1,2,4,Intel(R) Core(TM) 2.4GHz"


@pytest.mark.parametrize("nombre", ["", "pc 1", "pc,1", 'pc"1'])
def test_e9_equipo_invalido(tmp_path, nombre):
    # Mismas reglas que --equipo en el CSV de tiempos: sin coma, comillas ni espacios.
    ruta = tmp_path / "equipos.csv"
    with pytest.raises(ValueError):
        equipo.actualizar(ruta, nombre, 2, 4, "")
    assert not ruta.exists()


@pytest.mark.parametrize("nucleos,hilos", [(0, 4), (4, 2), (-1, 4)])
def test_e10_nucleos_e_hilos_invalidos(tmp_path, nucleos, hilos):
    with pytest.raises(ValueError):
        equipo.actualizar(tmp_path / "equipos.csv", "pc1", nucleos, hilos, "")


def test_e11_no_pisa_un_archivo_con_otra_cabecera(tmp_path):
    ruta = tmp_path / "equipos.csv"
    ruta.write_text("version,equipo,N\nopenmp,pc1,10\n", encoding="utf-8")
    with pytest.raises(ValueError):
        equipo.actualizar(ruta, "pc1", 2, 4, "")
    assert ruta.read_text(encoding="utf-8") == "version,equipo,N\nopenmp,pc1,10\n"


# ---------- línea de comandos ----------


def test_e12_main_con_valores_a_mano_no_detecta(tmp_path, monkeypatch):
    def no_detectar():
        raise AssertionError("no debía detectar")

    monkeypatch.setattr(equipo, "detectar", no_detectar)
    ruta = tmp_path / "equipos.csv"
    codigo = equipo.main(
        [
            "--equipo",
            "pc2-camila",
            "--nucleos",
            "6",
            "--hilos",
            "12",
            "--descripcion",
            "Intel",
            "--salida",
            str(ruta),
        ]
    )
    assert codigo == 0
    assert ruta.read_text(encoding="utf-8") == f"{CABECERA}\npc2-camila,6,12,Intel\n"


def test_e13_main_completa_con_lo_detectado(tmp_path, monkeypatch):
    monkeypatch.setattr(equipo, "detectar", lambda: (8, 16, "AMD"))
    ruta = tmp_path / "equipos.csv"
    assert equipo.main(["--equipo", "pc1", "--hilos", "8", "--salida", str(ruta)]) == 0
    assert ruta.read_text(encoding="utf-8").splitlines()[1] == "pc1,8,8,AMD"


def test_e14_main_con_error_devuelve_2(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(equipo, "detectar", lambda: (8, 16, "AMD"))
    ruta = tmp_path / "equipos.csv"
    assert equipo.main(["--equipo", "pc 1", "--salida", str(ruta)]) == 2
    assert "equipo" in capsys.readouterr().err
    assert not ruta.exists()


@pytest.mark.skipif(platform.system() not in ("Linux", "Darwin"), reason="solo Linux y macOS")
def test_e15_detecta_este_computador():
    nucleos, hilos, modelo = equipo.detectar()
    assert 1 <= nucleos <= hilos
    assert isinstance(modelo, str) and "," not in modelo
