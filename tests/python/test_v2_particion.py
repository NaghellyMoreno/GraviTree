"""MPI-B: la partición exacta por conteo de v2 (versiones/v2_mpi/particion.py), sin MPI.

docs/ALGORITMO.md, «Plan de paralelización de v2», decisión b. Los p procesos se simulan
con hilos: cada uno corre particion_conteo con sus claves, y las colectivas suman (o
juntan) en memoria los arreglos que deja cada hilo, con una barrera, como harían
Allreduce(SUM) y Allgather. Si un hilo hiciera una llamada de más o de menos, la barrera
vence y la prueba falla en vez de colgarse.

La referencia es el orden total (clave, proceso, posición local): el de
np.argsort(kind="stable") de las claves concatenadas en orden de proceso.
"""

import threading

import numpy as np
import pytest

from gravitree.versiones.v2_mpi.particion import (
    BISECCION_MAX,
    contar_menores,
    particion_conteo,
)

PROCESOS = (1, 2, 3, 4, 7)
MAXIMA = np.uint64(2**63 - 1)  # la mayor clave Morton de 63 bits


class Colectivas:
    """Colectivas de p procesos simulados con hilos."""

    def __init__(self, p):
        self.barrera = threading.Barrier(p, timeout=20)
        self.buzon = [None] * p

    def juntar(self, r, x):
        """Allgather: (p, ...) con el arreglo de cada proceso, en orden de proceso."""
        self.buzon[r] = np.array(x, copy=True)
        self.barrera.wait()
        todos = np.stack(self.buzon)
        self.barrera.wait()  # nadie escribe el buzón antes de que todos lo lean
        return todos

    def sumar(self, r, x):
        """Allreduce(SUM)."""
        return self.juntar(r, x).sum(axis=0)


def simular(locales, p):
    """particion_conteo en los p procesos: (cuentas (p, p), iteraciones por proceso)."""
    assert len(locales) == p
    n_total = sum(len(c) for c in locales)
    col = Colectivas(p)
    cuentas = [None] * p
    iteraciones = [None] * p
    errores = []

    def proceso(r):
        claves = locales[r]
        try:
            cuentas[r], iteraciones[r] = particion_conteo(
                claves,
                n_total,
                p,
                r,
                lambda c: col.sumar(r, contar_menores(claves, c)),
                lambda e: col.juntar(r, e),
            )
        except Exception as e:  # noqa: BLE001 (se informa en el hilo principal)
            errores.append(e)
            col.barrera.abort()

    hilos = [threading.Thread(target=proceso, args=(r,)) for r in range(p)]
    for h in hilos:
        h.start()
    for h in hilos:
        h.join()
    if errores:
        raise errores[0]
    return np.array(cuentas), iteraciones


def repartir(claves, p, semilla):
    """Reparte las claves entre p procesos al azar (como antes de redistribuir, donde
    cualquier proceso tiene cualquier clave), cada uno con al menos una, ordenadas."""
    rng = np.random.default_rng(semilla)
    dueno = np.concatenate([np.arange(p), rng.integers(0, p, len(claves) - p)])
    rng.shuffle(dueno)
    return [np.sort(claves[dueno == r]) for r in range(p)]


def revisar(locales, p):
    """Corre la partición y revisa las cuentas y lo que recibe cada destino."""
    cuentas, iteraciones = simular(locales, p)
    n_total = sum(len(c) for c in locales)
    cortes = [n_total * k // p for k in range(p + 1)]

    assert cuentas.shape == (p, p) and np.all(cuentas >= 0)
    assert [int(c.sum()) for c in cuentas] == [len(c) for c in locales], "todo sale"
    assert cuentas.sum(axis=0).tolist() == np.diff(cortes).tolist(), "cuentas exactas"
    assert len(set(iteraciones)) == 1 and iteraciones[0] <= BISECCION_MAX

    todas = np.concatenate(locales)
    orden = np.argsort(todas, kind="stable")
    base = np.concatenate([[0], np.cumsum([len(c) for c in locales])])
    inicio = np.concatenate([np.zeros((p, 1), dtype=np.int64), np.cumsum(cuentas, axis=1)], 1)
    for k in range(p):
        # lo que recibe k, en orden de proceso, como índices de la concatenación
        recibe = np.concatenate(
            [base[q] + np.arange(inicio[q, k], inicio[q, k + 1]) for q in range(p)]
        )
        recibe = recibe[np.argsort(todas[recibe], kind="stable")]  # k ordena lo que recibe
        assert np.array_equal(recibe, orden[cortes[k] : cortes[k + 1]]), f"destino {k}"
    return cuentas, iteraciones[0]


@pytest.mark.parametrize("p", PROCESOS)
def test_mpib_claves_al_azar(p):
    rng = np.random.default_rng(10 + p)
    claves = rng.integers(0, 2**63, 1000, dtype=np.uint64)
    _, it = revisar(repartir(claves, p, p), p)
    print(f"MPI-B: al azar, p = {p}: {it} iteraciones")


@pytest.mark.parametrize("p", PROCESOS)
def test_mpib_pocas_claves_distintas(p):
    """Con 4 valores en 600 claves, casi todo separador cae entre claves iguales,
    repartidas entre varios procesos."""
    claves = np.random.default_rng(20).integers(0, 4, 600).astype(np.uint64)
    revisar(repartir(claves, p, 30 + p), p)


@pytest.mark.parametrize("p", PROCESOS)
def test_mpib_bloque_de_iguales_cruza_varios_tramos(p):
    claves = np.concatenate(
        [np.arange(10), np.full(70, 12345), np.arange(10**6, 10**6 + 20)]
    ).astype(np.uint64)
    revisar(repartir(claves, p, 40 + p), p)


@pytest.mark.parametrize("p", [2, 4])
def test_mpib_separador_justo_en_el_borde_de_un_bloque(p):
    """N = 8: con p = 2 el separador cae justo entre los dos bloques; con p = 4, en medio."""
    claves = np.array([5, 5, 5, 5, 9, 9, 9, 9], dtype=np.uint64)
    locales = [claves[r::p] for r in range(p)]  # cada proceso tiene de los dos bloques
    revisar(locales, p)


@pytest.mark.parametrize("p", PROCESOS)
def test_mpib_claves_0_y_maxima(p):
    rng = np.random.default_rng(50)
    medio = rng.integers(1, 2**63 - 1, 30, dtype=np.uint64)
    claves = np.concatenate([np.zeros(40, np.uint64), medio, np.full(40, MAXIMA)])
    revisar(repartir(claves, p, 60 + p), p)
    revisar(repartir(np.zeros(50, np.uint64), p, 70 + p), p)
    revisar(repartir(np.full(50, MAXIMA), p, 80 + p), p)


def test_mpib_un_proceso_es_la_identidad():
    claves = np.sort(np.random.default_rng(90).integers(0, 2**63, 300, dtype=np.uint64))
    cuentas, it = revisar([claves], 1)
    assert cuentas.tolist() == [[300]] and it == 0


def test_mpib_contar_menores_en_uint64():
    """searchsorted a la izquierda en uint64, también con la clave máxima."""
    claves = np.array([0, 3, 3, 2**63 - 1], dtype=np.uint64)
    candidatos = np.array([0, 3, 4, 2**63 - 1], dtype=np.uint64)
    assert contar_menores(claves, candidatos).tolist() == [0, 1, 3, 3]
    assert contar_menores(claves, candidatos).dtype == np.int64
