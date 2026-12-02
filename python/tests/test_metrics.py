"""Tests of the metrics on synthetic profiles of known position and width."""

import math

import numpy as np
import pytest

from sod1d_post.metrics import (
    discontinuity,
    entropy,
    fitted_exponent,
    internal_energy,
    norms,
    observed_orders,
    wall_heating,
    wave_windows,
)
from sod1d_post.results import Solution

N = 400
FACES = np.linspace(0.0, 1.0, N + 1)
CENTRES = 0.5 * (FACES[:-1] + FACES[1:])
DX = 1.0 / N


def tanh_averages(position: float, delta: float, left: float, right: float) -> np.ndarray:
    """Exact cell averages of right + (left - right) (1 - tanh((x - position) / delta)) / 2."""
    a, b = FACES[:-1], FACES[1:]
    integral = 0.5 * (b - a) - 0.5 * delta * (
        np.log(np.cosh((b - position) / delta)) - np.log(np.cosh((a - position) / delta))
    )
    return right + (left - right) * integral / (b - a)


def test_norms():
    result = norms(np.array([1.0, -2.0, 3.0]), np.array([0.5, 0.25, 0.25]))
    assert result == pytest.approx({"L1": 1.75, "L2": math.sqrt(3.75), "Linf": 3.0})


def test_orders_and_exponents():
    n = np.array([100, 200, 400, 800])
    np.testing.assert_allclose(observed_orders(n, 3.0 * n**-0.75), 0.75)
    assert fitted_exponent(
        [0.1, 0.2, 0.4], [2.0 * t**0.5 for t in (0.1, 0.2, 0.4)]
    ) == pytest.approx(0.5)


@pytest.mark.parametrize("fraction", [0.0, 0.3, 0.5, 0.9])
def test_position_of_a_sharp_jump(fraction):
    """The equal-area position is exact for the averages of a jump, wherever
    it cuts its cell."""
    position = FACES[200] + fraction * DX
    values = np.where(FACES[1:] <= position, 2.0, 0.5)
    cut = 200
    values[cut] = fraction * 2.0 + (1.0 - fraction) * 0.5
    result = discontinuity(FACES, values, (0.3, 0.7), 2.0, 0.5)
    assert result.position == pytest.approx(position, abs=1e-12)
    if fraction == 0.0:
        assert result.width_cells == pytest.approx(0.8)


@pytest.mark.parametrize("left, right", [(1.0, 0.25), (0.25, 1.0)])
def test_smeared_jump(left, right):
    """A tanh profile of thickness delta: position exact, 10-90 % width
    2 artanh(0.8) delta, no overshoot."""
    delta = 5.0 * DX
    values = tanh_averages(0.5123, delta, left, right)
    result = discontinuity(FACES, values, (0.3, 0.7), left, right)
    assert result.position == pytest.approx(0.5123, abs=1e-10)
    assert result.width_cells == pytest.approx(2.0 * math.atanh(0.8) * 5.0, rel=0.02)
    assert result.overshoot == 0.0 and result.undershoot == 0.0


def test_linear_ramp():
    """A ramp from 1 to 0 over 20 cells is 16 cells wide between 90 % and 10 %."""
    values = np.clip((CENTRES[220] - CENTRES) / (20 * DX), 0.0, 1.0)
    result = discontinuity(FACES, values, (0.3, 0.8), 1.0, 0.0)
    assert result.width_cells == pytest.approx(16.0, rel=1e-9)


def test_overshoots():
    """Values beyond the states, 12 cells from the jump, count relative to it."""
    values = tanh_averages(0.5, 3.0 * DX, 1.0, 0.0)
    values[188] += 0.05
    values[212] -= 0.02
    result = discontinuity(FACES, values, (0.3, 0.7), 1.0, 0.0)
    assert result.overshoot == pytest.approx(0.05, abs=1e-3)
    assert result.undershoot == pytest.approx(0.02, abs=1e-3)


def test_overshoots_ignore_the_neighbouring_waves():
    values = tanh_averages(0.5, 2.0 * DX, 1.0, 0.0)
    values[CENTRES < 0.35] = 1.3
    result = discontinuity(FACES, values, (0.3, 0.7), 1.0, 0.0)
    assert result.overshoot == 0.0


def test_bad_discontinuities():
    with pytest.raises(ValueError):
        discontinuity(FACES, np.ones(N), (0.3, 0.7), 1.0, 1.0)
    with pytest.raises(ValueError):
        discontinuity(FACES, np.ones(N), (0.5, 0.5), 1.0, 0.0)


def test_thermodynamics():
    assert internal_energy(1.0, 0.4, 1.4) == pytest.approx(1.0)
    assert entropy(np.array([2.0]), np.array([2.0**1.4]), 1.4) == pytest.approx([0.0], abs=1e-15)


@pytest.mark.parametrize("wall", ["left", "right"])
def test_wall_heating(wall):
    exact = Solution(CENTRES, np.full(N, 2.0), np.zeros(N), np.full(N, 3.0))
    rho, p = exact.rho.copy(), exact.p.copy()
    cell = 0 if wall == "left" else -1
    rho[cell] *= 0.99
    p[cell] *= 0.99 * 1.02
    heating = wall_heating(Solution(CENTRES, rho, exact.u, p), exact, 1.4, wall=wall, cells=2)
    assert heating.energy_excess == pytest.approx(0.02)
    assert heating.density_defect == pytest.approx(-0.01)
    with pytest.raises(ValueError):
        wall_heating(exact, exact, 1.4, wall="top")


def test_wave_windows():
    windows = wave_windows({"a": 0.2, "b": 0.6, "c": 0.7, "outside": 1.5}, (0.0, 1.0))
    assert windows.keys() == {"a", "b", "c"}
    for name, expected in {"a": (0.0, 0.4), "b": (0.4, 0.65), "c": (0.65, 1.0)}.items():
        assert windows[name] == pytest.approx(expected)
