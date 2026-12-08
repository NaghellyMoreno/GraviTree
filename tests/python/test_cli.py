"""Pruebas de adaptadores/cli.py: S6 de c/tests/test_cli.c (la línea de comandos) y S9.

Cada caso arma un argv a mano, como sys.argv (argv[0] es el programa). cli_leer
devuelve Parametros, o None si el argv no sirve (con el motivo en stderr). S7, el
ejecutable de punta a punta, está en test_secuencial.py. S9 prueba escribe de
main_gravitree, que en v2 es False en todos los procesos menos el 0.
"""

import pytest
from conftest import GOLDEN

import gravitree.adaptadores.cli as cli
from gravitree.adaptadores.cli import MAIN_OK, cli_leer, main_gravitree
from gravitree.adaptadores.io_texto import leer_particulas
from gravitree.aplicacion.parametros import PARAM_EXTRA_MAX, param_extra
from gravitree.versiones.secuencial import MotorSecuencial


def test_s6_por_defecto():
    par = cli_leer(["gravitree", "--input", "ic.txt"])
    assert par is not None
    assert par.input == "ic.txt"
    assert (par.steps, par.dt, par.eps, par.theta, par.p) == (100, 0.001, 0.01, 0.5, 1)
    assert par.dump_acc is None and par.energy is None
    assert par.timing is None and par.equipo is None
    assert par.extra == {}


def test_s6_comunes_en_las_dos_formas():
    argv = ["gravitree", "--steps=5", "--dt", "0.002", "-p", "4", "--eps=0", "--theta", "0"]
    argv += ["--dump-acc", "acc.bin", "--energy=e.csv", "--timing", "t.csv"]
    argv += ["--equipo", "pc1-karen", "--input", "a.txt", "--steps", "7"]
    par = cli_leer(argv)
    assert par is not None
    assert par.steps == 7, "--steps repetido: gana el último"
    assert (par.dt, par.p, par.eps, par.theta) == (0.002, 4, 0.0, 0.0)
    assert (par.input, par.dump_acc, par.energy, par.timing, par.equipo) == (
        "a.txt",
        "acc.bin",
        "e.csv",
        "t.csv",
        "pc1-karen",
    )
    assert par.extra == {}, "los comunes no van a extra"
    assert isinstance(par.steps, int) and isinstance(par.p, int)
    assert isinstance(par.dt, float) and isinstance(par.eps, float)


def test_s6_extras():
    argv = ["gravitree", "--schedule", "static", "--chunk=32", "--no-ordenar"]
    argv += ["--input", "a.txt", "--chunk", "8", "--desfase", "-5", "-p", "2"]
    par = cli_leer(argv)
    assert par is not None
    assert list(par.extra) == ["schedule", "chunk", "no-ordenar", "desfase"]
    assert param_extra(par, "schedule", "x") == "static", "--clave valor"
    assert param_extra(par, "no-ordenar", None) == "1", "sin valor antes de otra opción"
    assert param_extra(par, "chunk", None) == "8", "clave repetida: gana la última"
    assert param_extra(par, "desfase", None) == "-5", "un número negativo es un valor"
    assert par.p == 2, "-p después de un extra se lee como común"
    par = cli_leer(["gravitree", "--input", "a.txt", "--al-final"])
    assert par is not None and par.extra == {"al-final": "1"}, "sin valor al final de argv"
    par = cli_leer(["gravitree", "--input", "a.txt", "--clave=a=b"])
    assert par is not None and par.extra == {"clave": "a=b"}, "corta en el primer '='"


def con_extras(k, repetida=False):
    claves = ["--e0"] * k if repetida else [f"--e{e}" for e in range(k)]
    return cli_leer(["gravitree", "--input", "a.txt"] + claves)


def test_s6_limite_de_extras():
    assert PARAM_EXTRA_MAX == 16
    par = con_extras(16)
    assert par is not None and len(par.extra) == 16
    assert con_extras(17) is None
    # Como en C, el límite cuenta opciones, no claves distintas.
    assert con_extras(17, repetida=True) is None


@pytest.mark.parametrize(
    "argv",
    [
        ["--steps", "3"],  # falta --input
        ["--input", "a.txt", "-p", "0"],
        ["--input", "a.txt", "-p=-2"],
        ["--input", "a.txt", "-p", "4x"],
        ["--input", "a.txt", "-p", "4.0"],
        ["--input", "a.txt", "--steps", "-1"],
        ["--input", "a.txt", "--steps", "1_000"],  # int() de Python lo aceptaría
        ["--input", "a.txt", "--steps", "3000000000"],  # más que INT_MAX, como en C
        ["--input", "a.txt", "--dt", "rapido"],
        ["--input", "a.txt", "--dt", "0"],
        ["--input", "a.txt", "--dt", "1e999"],  # infinito
        ["--input", "a.txt", "--eps=-0.1"],
        ["--input", "a.txt", "--theta", "nan"],
        ["--input", "a.txt", "--steps"],  # sin valor
        ["--input="],  # ruta vacía
        ["--input", "a.txt", "suelto"],
        ["--input", "a.txt", "-x"],
        ["--input", "a.txt", "--=3"],
    ],
)
def test_s6_errores(argv, capsys):
    assert cli_leer(["gravitree"] + argv) is None
    assert capsys.readouterr().err.startswith("gravitree: ")


# ---- S9: main_gravitree con escribe=False ----


def correr_s9(tmp_path, monkeypatch, **escribe):
    """main_gravitree con el golden, 2 pasos y las tres salidas pedidas en tmp_path.

    Envuelve simulacion_ejecutar para quedarse con el puerto Salidas que recibe.
    Devuelve (código, salidas, rutas pedidas).
    """
    recibidas = []
    original = cli.simulacion_ejecutar

    def ejecutar(motor, par, ps, sal):
        recibidas.append(sal)
        return original(motor, par, ps, sal)

    monkeypatch.setattr(cli, "simulacion_ejecutar", ejecutar)
    rutas = [tmp_path / "acc.bin", tmp_path / "e.csv", tmp_path / "t.csv"]
    argv = ["gravitree", "--input", str(GOLDEN), "--steps", "2"]
    argv += ["--dump-acc", str(rutas[0]), "--energy", str(rutas[1]), "--timing", str(rutas[2])]
    r = main_gravitree(MotorSecuencial(), argv, **escribe)
    assert len(recibidas) == 1
    return r, recibidas[0], rutas


def test_s9_escribe_false_no_crea_archivos(tmp_path, monkeypatch):
    r, sal, _ = correr_s9(tmp_path, monkeypatch, escribe=False)
    assert r == MAIN_OK, "el mismo código que con escribe=True"
    assert list(tmp_path.iterdir()) == [], "no se crea ningún archivo"
    # Las salidas pedidas quedan conectadas: simulacion hace el reunir en los mismos
    # momentos que el proceso que escribe.
    assert sal.guardar_acc is not None
    assert sal.escribir_energia is not None
    assert sal.escribir_tiempo is not None
    ps = leer_particulas(str(GOLDEN))
    assert sal.guardar_acc(ps) == 0
    assert sal.escribir_energia(0, 1.0, -2.0) == 0
    assert sal.escribir_tiempo(0, "orden", 0.5) == 0
    assert list(tmp_path.iterdir()) == [], "llamarlas tampoco escribe"


@pytest.mark.parametrize("escribe", [{}, {"escribe": True}])
def test_s9_escribe_true_como_hoy(tmp_path, monkeypatch, escribe):
    r, sal, rutas = correr_s9(tmp_path, monkeypatch, **escribe)
    assert r == MAIN_OK
    assert rutas[0].stat().st_size == 2000 * 3 * 8
    assert rutas[1].read_text().splitlines()[0] == "paso,cinetica,potencial,total"
    assert len(rutas[1].read_text().splitlines()) == 1 + 3  # pasos 0, 1 y 2
    assert len(rutas[2].read_text().splitlines()) == 1 + 3 * 5
    assert sal.guardar_acc is not None and sal.escribir_energia is not None
