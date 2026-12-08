"""E7c: versiones/v2_mpi/esencial_local.py, sin MPI, contra simular_combinado (E7).

Los p procesos se simulan como en MPI: cada proceso r tiene su Esencial, empaca con
let_empacar la LET de su árbol local para la caja ajustada de cada k ≠ r, seguidas en su
buffer de envío (en orden de k), y cada k recibe los bloques en orden de proceso, como
en el Alltoallv. Con combinado_armar y acc_indices, las aceleraciones tienen que ser
iguales BIT A BIT a las de simular_combinado de apoyo.py, la simulación que validó E7:
así el código de la versión queda atado a lo que validó E7.
"""

import numpy as np
import pytest
from apoyo import conjunto, construir, simular_combinado, vista

from gravitree.dominio.esencial import caja_ajustada
from gravitree.dominio.fuerzas import acc_indices
from gravitree.versiones.v2_mpi.esencial_local import (
    COLUMNAS_LET,
    Esencial,
    combinado_armar,
    let_empacar,
)

EPS = 0.01


def simular_esencial_local(datos, theta, p):
    """(acc, |LET| por proceso) de los p procesos simulados con esencial_local."""
    pos, m, _, caja, _ = datos
    n = len(m)
    c = [n * k // p for k in range(p + 1)]
    vistas = [vista(datos, c[r], c[r + 1]) for r in range(p)]
    arboles = [construir(v) for v in vistas]
    cajas = [caja_ajustada(vistas[k][0], 0, c[k + 1] - c[k]) for k in range(p)]
    estados = [Esencial() for _ in range(p)]

    bloques = {}  # (r, k) → (desde, cuántas) en el buffer de envío de r
    for r in range(p):
        desde = 0
        for k in range(p):
            if k != r:
                cuantas = let_empacar(
                    estados[r], arboles[r], vistas[r][0], vistas[r][1], cajas[k], theta, desde
                )
                bloques[r, k] = (desde, cuantas)
                desde += cuantas

    acc = np.full((n, 3), np.nan)
    n_let = np.zeros(p, dtype=np.int64)
    for k in range(p):
        partes = [np.empty((0, COLUMNAS_LET))]
        for r in range(p):
            if r != k:
                desde, cuantas = bloques[r, k]
                partes.append(estados[r].envio[desde : desde + cuantas])
        recibido = np.concatenate(partes)
        n_let[k] = len(recibido)
        n_k = c[k + 1] - c[k]
        arbol, pos_c, m_c, locales = combinado_armar(
            estados[k], vistas[k][0], vistas[k][1], recibido, caja
        )
        acc_c = np.zeros((len(m_c), 3))
        acc_indices(arbol, pos_c, m_c, locales, 0, n_k, theta, EPS, acc_c, None)
        acc[c[k] : c[k + 1]] = acc_c[locales]
    return acc, n_let


@pytest.mark.parametrize("k", [0, 1, 2])
@pytest.mark.parametrize("theta", [0.0, 0.5, 0.9])
@pytest.mark.parametrize("p", [2, 4])
def test_e7c_igual_bit_a_bit_a_simular_combinado(k, theta, p):
    _, datos = conjunto(k)
    acc, n_let = simular_esencial_local(datos, theta, p)
    ref, _, n_let_ref, _ = simular_combinado(datos, theta, p, EPS)
    assert n_let.tolist() == n_let_ref.tolist(), "el mismo |LET| por proceso"
    assert np.array_equal(acc.view(np.int64), ref.view(np.int64)), "acc bit a bit"


def test_e7c_buffers_reusados_entre_pasos():
    """Con el mismo Esencial dos veces (como dos pasos), el segundo resultado no depende
    de lo que quedó del primero: buffers que crecen y se reusan."""
    _, datos = conjunto(1)
    a1, _ = simular_esencial_local(datos, 0.5, 4)
    a2, _ = simular_esencial_local(datos, 0.5, 4)
    assert np.array_equal(a1.view(np.int64), a2.view(np.int64))
