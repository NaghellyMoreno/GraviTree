"""parametros: los parámetros del contrato común y las opciones propias de cada versión.

Capa 2 (aplicación). Traducción del struct Parametros de motor.h y de parametros.c. Los
valores por defecto son los de la tabla de docs/ALGORITMO.md; cli.py los llena desde la
línea de comandos.
"""

from dataclasses import dataclass, field

# Máximo de opciones extra (--clave valor que no son del contrato), como en C.
PARAM_EXTRA_MAX = 16


@dataclass(slots=True)
class Parametros:
    input: str | None = None  # --input, obligatorio
    steps: int = 100  # --steps
    dt: float = 0.001  # --dt
    eps: float = 0.01  # --eps
    theta: float = 0.5  # --theta
    p: int = 1  # -p
    dump_acc: str | None = None  # --dump-acc, None si no se pide
    energy: str | None = None  # --energy
    timing: str | None = None  # --timing
    equipo: str | None = None  # --equipo
    # Opciones propias de la versión, clave sin guiones → texto tal cual. Un dict guarda
    # una sola vez cada clave, con el último valor: «si una opción se repite, gana la
    # última», como en param_extra de C.
    extra: dict[str, str] = field(default_factory=dict)


def param_extra(par, clave, por_defecto):
    """Valor de la opción extra `clave`, o `por_defecto` si no se pasó.

    Las versiones leen sus opciones solo con esta función (no miran argv). La comparación
    es exacta: "sched" no es "schedule".
    """
    return par.extra.get(clave, por_defecto)
