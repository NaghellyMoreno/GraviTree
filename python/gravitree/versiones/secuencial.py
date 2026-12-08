"""secuencial: Motor secuencial de GraviTree en Python (base_python). Traducción de secuencial.c.

Capa 4 (versiones). Cada miembro del Motor llama al dominio sobre el rango completo
[0, n). Es la referencia de v1 y v2.

En C el Motor no tiene contexto, y theta, eps y los buffers de ordenar viven en un
`static` privado del archivo. En Python el Motor es un objeto: ese estado va en el
propio objeto (self), y cada MotorSecuencial tiene el suyo.

Ejecutable: python -m gravitree.versiones.secuencial, con los mismos argumentos que
build/cc/gravitree_secuencial.
"""

import sys

import numpy as np

from gravitree.adaptadores.cli import main_gravitree
from gravitree.dominio.arbol import arbol_construir
from gravitree.dominio.caja import caja_raiz
from gravitree.dominio.fuerzas import acc_rango
from gravitree.dominio.integrador import drift, kick
from gravitree.dominio.morton import claves_morton
from gravitree.dominio.orden import ordenar_por_clave, permutar


class MotorSecuencial:
    nombre = "secuencial"
    reunir = None  # solo MPI

    def __init__(self):
        self.theta = 0.5
        self.eps = 0.01
        self._liberar_buffers()

    def _liberar_buffers(self):
        """Deja los buffers de ordenar sin reservar; sirve dos veces seguidas."""
        self.capacidad = 0
        self.claves = None  # claves Morton en el orden de entrada
        self.tmp_campo = None  # destino de permutar para m (N)
        self.tmp_filas = None  # destino de permutar para pos, v y acc (N×3)
        self.tmp_perm = None  # perm compuesta, antes de copiar de vuelta

    def _asegurar_buffers(self, n):
        """Buffers para n partículas: se reservan en el primer uso y solo crecen, para no
        reservar memoria en cada paso. Se usan rebanadas [:n]."""
        if n <= self.capacidad:
            return
        self.claves = np.empty(n, dtype=np.uint64)
        self.tmp_campo = np.empty(n)
        self.tmp_filas = np.empty((n, 3))
        self.tmp_perm = np.empty(n, dtype=np.int64)
        self.capacidad = n

    def iniciar(self, par):
        self.theta = par.theta
        self.eps = par.eps
        if par.p != 1:
            print(f"secuencial: -p {par.p} se ignora, usa 1", file=sys.stderr)

    def ordenar(self, ps):
        """Caja, claves Morton y orden; reordena todos los campos en su lugar.

        Los arreglos de ps se reescriben (campo[:] = ...), nunca se reemplazan: así
        pueden ser vistas de SharedMemory en v1 (ver aplicacion/particulas.py).
        """
        n = ps.n
        self._asegurar_buffers(n)
        claves = self.claves[:n]

        # Las claves se calculan aparte porque ps.claves se escribe ya ordenado.
        ps.caja = caja_raiz(ps.pos)
        claves_morton(ps.pos, ps.caja, 0, n, claves)
        perm_local = ordenar_por_clave(claves)  # reserva en cada paso, como el qsort de C

        # permutar copia filas enteras: pos, v y acc van de una vez cada uno.
        for campo in (ps.pos, ps.v, ps.acc):
            destino = self.tmp_filas[:n]
            permutar(campo, perm_local, 0, n, destino)
            campo[:] = destino
        permutar(ps.m, perm_local, 0, n, self.tmp_campo[:n])
        ps.m[:] = self.tmp_campo[:n]

        permutar(claves, perm_local, 0, n, ps.claves)
        # Composición: perm sigue apuntando a la fila del archivo original.
        permutar(ps.perm, perm_local, 0, n, self.tmp_perm[:n])
        ps.perm[:] = self.tmp_perm[:n]

    def construir_arbol(self, ps, arbol):
        return arbol_construir(arbol, ps.pos, ps.m, ps.claves, ps.caja)

    def aceleraciones(self, arbol, ps):
        acc_rango(arbol, ps.pos, ps.m, 0, ps.n, self.theta, self.eps, ps.acc, None)

    def kick(self, ps, dt_medio):
        kick(ps.v, ps.acc, dt_medio, 0, ps.n)

    def drift(self, ps, dt):
        drift(ps.pos, ps.v, dt, 0, ps.n)

    def cerrar(self):
        self._liberar_buffers()


def main():
    return main_gravitree(MotorSecuencial(), sys.argv)


if __name__ == "__main__":
    sys.exit(main())
