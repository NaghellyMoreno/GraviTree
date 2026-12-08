"""Pruebas de adaptadores/io_texto.py y adaptadores/tiempos_csv.py: IO1 a IO5 de
c/tests/test_io.c, y la falla a mitad del archivo de IO6.

IO6 (fugas de memoria) no se traduce: en Python libera el recolector. Los archivos
temporales van en tmp_path de pytest; los mensajes de stderr se leen con capsys.
"""

import math
import sys

import numpy as np
import pytest
from conftest import GOLDEN

from gravitree.adaptadores.io_texto import (
    IO_ERR_ABRIR,
    IO_ERR_ARGUMENTO,
    IO_ERR_FORMATO,
    IO_ERR_VACIO,
    IO_OK,
    ErrorIO,
    guardar_acc,
    leer_particulas,
)
from gravitree.adaptadores.tiempos_csv import (
    ArchivoCsv,
    energia_abrir,
    energia_cerrar,
    energia_escribir,
    tiempos_abrir,
    tiempos_cerrar,
    tiempos_escribir,
)

CAB_TIEMPOS = "version,equipo,N,p,theta,paso,fase,segundos"
CAB_ENERGIA = "paso,cinetica,potencial,total"


def leer_con_error(ruta):
    """leer_particulas que debe fallar: devuelve el código de ErrorIO."""
    with pytest.raises(ErrorIO) as info:
        leer_particulas(str(ruta))
    return info.value.codigo


# ---- IO1: el golden ----


def test_io1_golden():
    ps = leer_particulas(str(GOLDEN))
    assert ps.n == 2000
    assert abs(ps.m.sum() - 1.0) <= 1e-12
    # Literales copiados del archivo: Python los redondea igual que strtod.
    assert ps.pos[0].tolist() == [0.77395604855596334, 0.43887843975205232, 0.85859791991138246]
    assert ps.pos[-1].tolist() == [0.81593106219924949, 0.86123734201845425, 0.8188438849424412]
    assert np.all(ps.v == 0.0)
    assert ps.m[0] == 0.00050000000000000001 and ps.m[-1] == 0.00050000000000000001
    assert np.array_equal(ps.perm, np.arange(2000)) and ps.perm.dtype == np.int64
    assert np.all(ps.acc == 0.0)
    assert ps.claves.shape == (2000,) and ps.claves.dtype == np.uint64


# ---- IO2: formato flexible y errores ----


def test_io2_flexible(tmp_path):
    ruta = tmp_path / "flexible.txt"
    ruta.write_bytes(
        b"# cabecera\n"
        b"\n"
        b"   \t  \n"
        b"  # comentario con sangr\xc3\xada\n"
        b"1 2 3 4 5 6 0.5\n"
        b"\t-1.5e-3   2e+10\t3  4 5 6   0.25  \n"
        b"7 8 9 10 11 12 0.25\r\n"
        b"\n"
    )
    ps = leer_particulas(str(ruta))
    assert ps.n == 3
    assert ps.pos[1, 0] == -1.5e-3 and ps.pos[1, 1] == 2e10 and ps.m[1] == 0.25, "tabuladores"
    assert ps.pos[2, 0] == 7.0 and ps.v[2, 2] == 12.0 and ps.m[2] == 0.25, "CRLF"
    assert ps.perm.tolist() == [0, 1, 2]


def test_io2_seis_columnas_nombra_la_linea(tmp_path, capsys):
    # Seis columnas en la línea física 4 (contando comentarios y vacías).
    ruta = tmp_path / "seis.txt"
    ruta.write_text("# x y z vx vy vz m\n1 2 3 4 5 6 7\n\n1 2 3 4 5 6\n1 2 3 4 5 6 7\n")
    assert leer_con_error(ruta) == IO_ERR_FORMATO
    assert capsys.readouterr().err.startswith(f"{ruta}:4:")


@pytest.mark.parametrize(
    "texto",
    [
        "1 2 3 4 5 6 7 8\n",  # ocho columnas
        "1 2 3 4 5 6 7x\n",  # número con basura pegada
        "1 2 3 4 5 6 nan\n",  # no finito
        "1 2 3 4 5 inf 7\n",
        "1 2 3 4 5 6 1_0\n",  # float() de Python lo aceptaría; strtod no
        "1 2 3 4 5 6 #7\n",  # '#' solo es comentario al principio de la línea
    ],
)
def test_io2_formato_invalido(tmp_path, texto, capsys):
    ruta = tmp_path / "malo.txt"
    ruta.write_text(texto)
    assert leer_con_error(ruta) == IO_ERR_FORMATO
    assert f"{ruta}:1:" in capsys.readouterr().err


def test_io2_texto_no_numerico_en_la_linea_2(tmp_path, capsys):
    ruta = tmp_path / "texto.txt"
    ruta.write_text("1 2 3 4 5 6 7\n1 2 tres 4 5 6 7\n")
    assert leer_con_error(ruta) == IO_ERR_FORMATO
    assert ":2:" in capsys.readouterr().err


def test_io2_vacio_e_inexistente(tmp_path, capsys):
    ruta = tmp_path / "vacio.txt"
    ruta.write_text("# nada\n\n   \n")
    assert leer_con_error(ruta) == IO_ERR_VACIO
    ruta = tmp_path / "no_existe.txt"
    capsys.readouterr()
    assert leer_con_error(ruta) == IO_ERR_ABRIR
    assert str(ruta) in capsys.readouterr().err


def test_io6_falla_a_mitad(tmp_path, capsys):
    # 1000 filas buenas y luego una mala: el error nombra la línea 1001.
    ruta = tmp_path / "a_mitad.txt"
    filas = [f"{k} 0 0 0 0 0 0.001\n" for k in range(1000)] + ["1 2 3\n"]
    ruta.write_text("".join(filas + [f"{k} 0 0 0 0 0 0.001\n" for k in range(10)]))
    assert leer_con_error(ruta) == IO_ERR_FORMATO
    assert ":1001:" in capsys.readouterr().err


# ---- IO3: ida y vuelta con %.17g ----


def test_io3_ida_y_vuelta(tmp_path):
    # Valores difíciles: periódicos, extremos, subnormales y −0.
    valores = [
        1.0 / 3.0,
        0.1,
        math.pi,
        -2.0 / 7.0,
        sys.float_info.max,
        sys.float_info.min,
        5e-324,
        -0.0,
        1e-300,
        -1e300,
        0.0,
        6.02214076e23,
        1.0 + sys.float_info.epsilon,
        -5e-324,
        123456789.125,
        1.0 / 49.0,
        0.00050000000000000001,
        math.nextafter(1.0, 0.0),
        -3.0,
        2.5,
        1e-17,
    ]
    ruta = tmp_path / "ida_vuelta.txt"
    lineas = [" ".join("%.17g" % x for x in valores[f * 7 : f * 7 + 7]) for f in range(3)]
    ruta.write_text("\n".join(lineas) + "\n")
    ps = leer_particulas(str(ruta))
    assert ps.n == 3
    leidos = np.concatenate([ps.pos, ps.v, ps.m[:, None]], axis=1).ravel()
    # Bit a bit (distingue 0 de −0).
    assert leidos.view(np.uint64).tolist() == np.array(valores).view(np.uint64).tolist()


# ---- IO4: guardar_acc en el orden original ----


def test_io4_guardar_acc(tmp_path, capsys):
    # perm[k] = fila del archivo de la posición k; la aceleración codifica esa fila.
    perm = np.array([3, 0, 5, 1, 4, 2], dtype=np.int64)
    acc = np.stack([perm, perm + 0.25, -perm - 1.0 / 3.0], axis=1).astype(np.float64)
    ruta = tmp_path / "acc.bin"
    assert guardar_acc(str(ruta), acc, perm) == IO_OK
    assert ruta.stat().st_size == 6 * 3 * 8
    leido = np.fromfile(ruta, dtype=np.float64).reshape(-1, 3)
    for fila in range(6):
        k = int(np.where(perm == fila)[0][0])
        assert leido[fila].tolist() == acc[k].tolist() and leido[fila, 0] == fila

    malo = perm.copy()
    malo[2] = 6
    assert guardar_acc(str(tmp_path / "acc_mala.bin"), acc, malo) == IO_ERR_ARGUMENTO
    assert guardar_acc(str(tmp_path / "no" / "existe" / "acc.bin"), acc, perm) == IO_ERR_ABRIR
    assert "no se pudo abrir" in capsys.readouterr().err


# ---- IO5: CSV de tiempos y de energía ----


def revisar_csv(texto, cabecera, filas, columnas):
    lineas = texto.split("\n")
    assert lineas[-1] == "", "termina en salto de línea"
    lineas = lineas[:-1]
    assert lineas[0] == cabecera
    assert len(lineas) == filas + 1
    assert all(linea.count(",") == columnas - 1 for linea in lineas)
    assert '"' not in texto and " " not in texto


def test_io5_tiempos(tmp_path):
    fases = ["orden", "construccion", "recorrido", "integracion", "comunicacion"]
    ruta = tmp_path / "tiempos.csv"
    csv = ArchivoCsv()
    r = tiempos_abrir(csv, str(ruta))
    for paso in range(3):
        for k, fase in enumerate(fases):
            r |= tiempos_escribir(
                csv, "secuencial", "pc1-karen", 2000, 4, 0.5, paso, fase, 0.1 * (k + 1)
            )
    r |= tiempos_cerrar(csv)
    assert r == IO_OK and csv.f is None
    texto = ruta.read_text()
    revisar_csv(texto, CAB_TIEMPOS, 15, 8)
    assert "\nsecuencial,pc1-karen,2000,4,0.5,0,orden,0.10000000000000001\n" in texto
    assert float(texto.rstrip("\n").rsplit(",", 1)[1]) == 0.1 * 5


def test_io5_tiempos_equipo_none(tmp_path):
    ruta = tmp_path / "tiempos_null.csv"
    csv = ArchivoCsv()
    r = tiempos_abrir(csv, str(ruta))
    r |= tiempos_escribir(csv, "secuencial", None, 10, 1, 0.0, 7, "recorrido", 2.5)
    r |= tiempos_cerrar(csv)
    assert r == IO_OK
    texto = ruta.read_text()
    revisar_csv(texto, CAB_TIEMPOS, 1, 8)
    assert "\nsecuencial,,10,1,0,7,recorrido,2.5\n" in texto


def test_io5_energia(tmp_path):
    ruta = tmp_path / "energia.csv"
    csv = ArchivoCsv()
    r = energia_abrir(csv, str(ruta))
    for paso in range(4):
        r |= energia_escribir(csv, paso, 0.25 + paso, -1.0 / 3.0)
    r |= energia_cerrar(csv)
    assert r == IO_OK
    texto = ruta.read_text()
    revisar_csv(texto, CAB_ENERGIA, 4, 4)
    # Mismo texto que el %.17g de C (escrito a mano, no con el formato de Python).
    assert "\n0,0.25,-0.33333333333333331,-0.083333333333333315\n" in texto


def test_io5_textos_rechazados(tmp_path):
    # Un texto con coma, espacio o comillas correría las columnas: se rechaza.
    ruta = tmp_path / "tiempos_malo.csv"
    csv = ArchivoCsv()
    r = tiempos_abrir(csv, str(ruta))
    malos = [
        tiempos_escribir(csv, "secuencial", "pc1,karen", 10, 1, 0.5, 0, "orden", 1.0),
        tiempos_escribir(csv, "secuencial", "pc1 karen", 10, 1, 0.5, 0, "orden", 1.0),
        tiempos_escribir(csv, "secuencial", "pc1", 10, 1, 0.5, 0, '"orden"', 1.0),
    ]
    r |= tiempos_cerrar(csv)
    assert r == IO_OK and malos == [IO_ERR_ARGUMENTO] * 3
    revisar_csv(ruta.read_text(), CAB_TIEMPOS, 0, 8)


def test_io5_carpeta_inexistente(tmp_path):
    ruta = str(tmp_path / "no" / "existe" / "t.csv")
    csv = ArchivoCsv()
    assert tiempos_abrir(csv, ruta) == IO_ERR_ABRIR and csv.f is None
    assert energia_abrir(csv, ruta) == IO_ERR_ABRIR and csv.f is None
    assert tiempos_cerrar(csv) == IO_OK, "cerrar uno que no se abrió no hace nada"
