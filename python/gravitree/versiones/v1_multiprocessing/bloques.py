"""bloques: arreglos de NumPy en bloques de SharedMemory, para v1 multiprocessing.

Capa 4 (versiones). El principal crea y libera los bloques (Bloques); los hijos solo se
adjuntan a ellos y leen o escriben sus filas (Adjuntos).

Un bloque se identifica ante los hijos con un descriptor (logico, nombre, forma, dtype):
`logico` es el nombre fijo del arreglo ("pos", "enteros"…) y `nombre` el del bloque de
SharedMemory, que cambia cuando el bloque se reemplaza por uno más grande.

Reglas para no dejar fugas:
- Un bloque que se reemplaza se cierra y se libera (close y unlink) en ese momento.
- liberar_todos hace close y unlink de todos; el Motor lo llama en cerrar.
- Las vistas de NumPy sobre un bloque no se guardan entre llamadas: close falla si queda
  una vista viva (BufferError).
"""

from multiprocessing import shared_memory

import numpy as np


def _liberar(shm):
    shm.close()
    shm.unlink()


class Bloques:
    """Los bloques del principal, uno por nombre lógico."""

    def __init__(self):
        self._shm = {}

    def reservar(self, logico, forma, dtype):
        """Bloque para un arreglo de esa forma; devuelve su descriptor.

        Si el bloque actual no alcanza, crea uno de max(necesario, 2·actual) bytes, para
        que un árbol que crece de a poco no cree un bloque en cada paso, y libera el viejo.
        """
        dtype = np.dtype(dtype)
        necesario = max(int(np.prod(forma)) * dtype.itemsize, 1)  # size = 0 no se admite
        shm = self._shm.get(logico)
        if shm is None or shm.size < necesario:
            tam = max(necesario, 2 * shm.size) if shm is not None else necesario
            nuevo = shared_memory.SharedMemory(create=True, size=tam)
            if shm is not None:
                _liberar(shm)
            self._shm[logico] = shm = nuevo
        return (logico, shm.name, tuple(forma), dtype.str)

    def publicar(self, logico, arreglo):
        """Copia el arreglo a su bloque; devuelve el descriptor."""
        desc = self.reservar(logico, arreglo.shape, arreglo.dtype)
        self.vista(desc)[...] = arreglo
        return desc

    def vista(self, desc):
        """Vista de NumPy sobre el bloque del descriptor; no se guarda."""
        logico, _, forma, dtype = desc
        return np.ndarray(forma, dtype=dtype, buffer=self._shm[logico].buf)

    def nombres(self):
        """Nombre lógico → nombre de SharedMemory de los bloques vivos."""
        return {logico: shm.name for logico, shm in self._shm.items()}

    def liberar_todos(self):
        for shm in self._shm.values():
            _liberar(shm)
        self._shm = {}


class Adjuntos:
    """Los bloques a los que se adjuntó un hijo, uno por nombre lógico.

    Si el principal reemplazó un bloque, el descriptor trae otro nombre: el hijo cierra
    el viejo (el principal ya le hizo unlink) y se adjunta al nuevo.
    """

    def __init__(self):
        self._shm = {}

    def vista(self, desc):
        logico, nombre, forma, dtype = desc
        shm = self._shm.get(logico)
        if shm is None or shm.name != nombre:
            if shm is not None:
                shm.close()
            shm = shared_memory.SharedMemory(name=nombre)
            self._shm[logico] = shm
        return np.ndarray(forma, dtype=dtype, buffer=shm.buf)
