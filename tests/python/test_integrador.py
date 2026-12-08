"""Pruebas de dominio/integrador.py: K1 a K4 de c/tests/test_integrador.c.

Las pruebas de la física usan dos cuerpos porque tienen solución exacta: la posición
tras un periodo y la energía se conocen sin una referencia numérica. El bucle
kick–drift–kick se escribe aquí, como lo hace simulacion; el integrador solo da las
medias etapas.
"""

import numpy as np

from gravitree.dominio.energia import cinetica, potencial_directa
from gravitree.dominio.fuerzas import acc_directa
from gravitree.dominio.integrador import drift, kick

# ---- K1: valores a mano ----


def test_k1_valores_a_mano():
    # Enteros y potencias de 2: los resultados esperados son exactos.
    k = np.arange(5, dtype=np.float64)
    pos = np.repeat(10.0 * k, 3).reshape(5, 3)
    v = np.repeat(k + 1.0, 3).reshape(5, 3)
    acc = np.repeat(2.0 * k + 1.0, 3).reshape(5, 3)
    pos0, v0 = pos.copy(), v.copy()

    kick(v, acc, 0.25, 1, 4)
    esperado = v0.copy()
    esperado[1:4] += acc[1:4] * 0.25
    assert np.array_equal(v, esperado), "kick en [1, 4); fuera del rango no cambia"
    assert np.array_equal(pos, pos0), "kick no toca posiciones"

    v1 = v.copy()
    drift(pos, v, 0.5, 2, 5)
    esperado = pos0.copy()
    esperado[2:5] += v1[2:5] * 0.5
    assert np.array_equal(pos, esperado), "drift en [2, 5); fuera del rango no cambia"
    assert np.array_equal(v, v1), "drift no toca velocidades"

    copia_pos, copia_v = pos.copy(), v.copy()
    kick(v, acc, 1.0, 3, 3)
    drift(pos, v, 1.0, 3, 3)
    assert np.array_equal(pos, copia_pos) and np.array_equal(v, copia_v), "rango vacío"


# ---- dos cuerpos ----


def dos_cuerpos(v_cada_uno):
    """m = 0,5 cada uno, separación 1, ε = 0, velocidades ±v en y; acc del paso 0."""
    pos = np.array([[-0.5, 0.0, 0.0], [0.5, 0.0, 0.0]])
    m = np.array([0.5, 0.5])
    v = np.zeros((2, 3))
    v[:, 1] = np.where(pos[:, 0] > 0.0, v_cada_uno, -v_cada_uno)
    acc = np.zeros((2, 3))
    acc_directa(pos, m, 0, 2, 0.0, acc)
    return pos, v, m, acc


def energia_dos(pos, v, m):
    """Energía de dos cuerpos a mano, para no depender del módulo energia (K2, K3)."""
    k = 0.5 * np.sum(m * np.sum(v * v, axis=1))
    return k - m[0] * m[1] / np.linalg.norm(pos[1] - pos[0])


def paso(pos, v, m, acc, dt):
    """Un paso kick–drift–kick, como lo hace simulacion."""
    kick(v, acc, dt / 2.0, 0, 2)
    drift(pos, v, dt, 0, 2)
    acc_directa(pos, m, 0, 2, 0.0, acc)
    kick(v, acc, dt / 2.0, 0, 2)


# ---- K2 y K3: órbita circular ----


def orbita(dt_nominal):
    """Una órbita circular (v = 0,5, T = 2π, E₀ = −0,125) con dt = 2π/round(2π/dt_nominal).

    Devuelve (error de posición, máx |ΔE/E₀|, distancia máxima a la posición inicial).
    """
    pos, v, m, acc = dos_cuerpos(0.5)
    pos0 = pos.copy()
    e0 = energia_dos(pos, v, m)
    pasos = round(2.0 * np.pi / dt_nominal)
    dt = 2.0 * np.pi / pasos
    peor_de = abs(e0 + 0.125) / 0.125
    lejos = 0.0
    for _ in range(pasos):
        paso(pos, v, m, acc, dt)
        de = abs((energia_dos(pos, v, m) - e0) / e0)
        if not de <= peor_de:  # también guarda un NaN
            peor_de = de
        lejos = max(lejos, np.linalg.norm(pos[0] - pos0[0]))
    return float(np.max(np.linalg.norm(pos - pos0, axis=1))), peor_de, lejos


def test_k2_orbita_circular():
    resultados = {dt: orbita(dt) for dt in (0.002, 0.001, 0.0005)}
    for dt, (err, de, _) in resultados.items():
        print(f"K2: dt {dt}: error de posición {err:.3e}, máx |ΔE/E₀| {de:.3e}")
    err, de, lejos = resultados[0.001]
    assert abs(lejos - 1.0) < 1e-5, "recorre la órbita (distancia máxima ≈ 1)"
    assert err < 1e-5
    assert de < 1e-8
    razon = resultados[0.002][0] / err
    print(f"K2: segundo orden, razón {razon:.3f}")
    assert 3.5 < razon < 4.5


def test_k3_reversibilidad():
    pos, v, m, acc = dos_cuerpos(0.5)
    pos0, v0 = pos.copy(), v.copy()
    for _ in range(1000):
        paso(pos, v, m, acc, 0.001)
    assert abs(pos[0, 0] - pos0[0, 0]) + abs(pos[0, 1] - pos0[0, 1]) > 0.1, "el estado cambió"
    for _ in range(1000):
        paso(pos, v, m, acc, -0.001)
    peor = max(np.max(np.abs(pos - pos0)), np.max(np.abs(v - v0)))
    print(f"K3: ida y vuelta, error {peor:.2e}")
    assert peor <= 1e-12


# ---- K4: órbita excéntrica ----

K4_ORBITAS = 10


def orbitas_excentricas(dt_nominal):
    """e = 0,5 desde el apocentro (separación 1 a 1/3), E₀ = −0,1875, 10 órbitas.

    Devuelve, por órbita, (máx |ΔE/E₀|, separación donde ocurrió, error de posición).
    """
    pos, v, m, acc = dos_cuerpos(np.sqrt(0.5) / 2.0)  # cada uno, la mitad de la relativa
    pos0 = pos.copy()

    def energia():
        return cinetica(v, m, 0, 2) + potencial_directa(pos, m, 0, 2, 0.0)

    e0 = energia()
    periodo = 2.0 * np.pi * (2.0 / 3.0) ** 1.5
    pasos = round(periodo / dt_nominal)
    dt = periodo / pasos
    filas = []
    for _ in range(K4_ORBITAS):
        de, sep = -1.0, 0.0
        for _ in range(pasos):
            paso(pos, v, m, acc, dt)
            d = abs((energia() - e0) / e0)
            if not d <= de:
                de, sep = d, np.linalg.norm(pos[1] - pos[0])
        filas.append((de, sep, float(np.max(np.linalg.norm(pos - pos0, axis=1)))))
    return filas


def test_k4_orbita_excentrica():
    pos, v, m, _ = dos_cuerpos(np.sqrt(0.5) / 2.0)
    e0 = cinetica(v, m, 0, 2) + potencial_directa(pos, m, 0, 2, 0.0)
    assert abs(e0 + 0.1875) <= 1e-15

    dt2 = orbitas_excentricas(0.002)
    dt1 = orbitas_excentricas(0.001)
    for o, ((de1, sep1, err1), (de2, _, _)) in enumerate(zip(dt1, dt2, strict=True)):
        print(
            f"K4: órbita {o + 1}: |ΔE/E₀| {de1:.4e} (sep {sep1:.4f}), posición {err1:.3e}, "
            f"dt = 0,002: {de2:.4e}, razón {de2 / de1:.3f}"
        )
    assert all(err < 1e-3 for _, _, err in dt1)
    assert dt1[-1][0] <= 1.1 * dt1[0][0], "el error de energía no se acumula"
    assert all(s1 < 0.5 and s2 < 0.5 for (_, s1, _), (_, s2, _) in zip(dt1, dt2, strict=True))
    assert all(3.5 < b[0] / a[0] < 4.5 for a, b in zip(dt1, dt2, strict=True))
