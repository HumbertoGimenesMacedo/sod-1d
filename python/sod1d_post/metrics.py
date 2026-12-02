"""Metrics of the solutions: norms, observed orders, discontinuities, entropy
and wall heating.

The metrics act on cell averages: values v_j in the cells [x_(j-1/2), x_(j+1/2)]
of widths dx_j, given by the faces of the mesh.

Discontinuity between the states v_L (left) and v_R (right), examined in a
window of cells that contains no other wave:

- position (equal areas): the x_d at which the sharp jump from v_L to v_R has
  the same integral over the window as the profile,
  x_d = a + (sum_j dx_j v_j - v_R (b - a)) / (v_L - v_R), with [a, b] the
  window; it is exact for the exact cell averages of a jump;
- width: the distance, in cells, between the outermost points where the
  normalized profile theta_j = (v_j - v_R) / (v_L - v_R) crosses 0.9 and
  0.1, interpolated linearly between the centres; a jump resolved within one
  cell has the width 0.8;
- overshoot and undershoot: how far the profile goes beyond the larger and
  below the smaller of v_L and v_R, relative to |v_L - v_R|, in the cells
  within 2 w + 3 cells of the position, w being the width, so that the
  neighbouring waves do not count.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np

from .results import Solution


def internal_energy(rho: np.ndarray, p: np.ndarray, gamma: float) -> np.ndarray:
    """Specific internal energy e = p / ((gamma - 1) rho)."""
    return np.asarray(p) / ((gamma - 1.0) * np.asarray(rho))


def entropy(rho: np.ndarray, p: np.ndarray, gamma: float) -> np.ndarray:
    """Entropy s = ln(p / rho^gamma), up to the constants of the gas."""
    return np.log(np.asarray(p) / np.asarray(rho) ** gamma)


def norms(errors: np.ndarray, widths: np.ndarray) -> dict[str, float]:
    """Norms L1, L2 and L-infinity of values in cells of the given widths."""
    e = np.abs(np.asarray(errors, dtype=float))
    w = np.asarray(widths, dtype=float)
    return {
        "L1": float(np.sum(w * e)),
        "L2": float(np.sqrt(np.sum(w * e**2))),
        "Linf": float(np.max(e)),
    }


def observed_orders(n_cells: Sequence[float], errors: Sequence[float]) -> np.ndarray:
    """Orders log(e_k / e_(k+1)) / log(N_(k+1) / N_k) of consecutive meshes."""
    n = np.asarray(n_cells, dtype=float)
    e = np.asarray(errors, dtype=float)
    return np.log(e[:-1] / e[1:]) / np.log(n[1:] / n[:-1])


def fitted_exponent(x: Sequence[float], y: Sequence[float]) -> float:
    """Exponent b of the least-squares fit y = c x^b, in logarithms."""
    slope, _ = np.polyfit(np.log(np.asarray(x, dtype=float)), np.log(np.asarray(y)), 1)
    return float(slope)


@dataclass(frozen=True)
class Discontinuity:
    """Position, width and overshoots of a discontinuity."""

    position: float
    width_cells: float
    overshoot: float
    undershoot: float


def discontinuity(
    faces: np.ndarray,
    values: np.ndarray,
    window: tuple[float, float],
    left_value: float,
    right_value: float,
) -> Discontinuity:
    """Metrics of the jump from ``left_value`` to ``right_value`` in ``window``.

    ``faces`` (N + 1,) are the faces of the mesh and ``values`` (N,) the cell
    averages; the window takes the cells whose centres lie in [a, b].
    """
    faces = np.asarray(faces, dtype=float)
    values = np.asarray(values, dtype=float)
    jump = left_value - right_value
    if jump == 0.0:
        raise ValueError("the two states of the discontinuity are equal")
    centres = 0.5 * (faces[:-1] + faces[1:])
    cells = np.flatnonzero((centres >= window[0]) & (centres <= window[1]))
    if cells.size < 2:
        raise ValueError(f"the window {window} holds fewer than two cells")
    first, last = cells[0], cells[-1]
    a, b = faces[first], faces[last + 1]
    widths = np.diff(faces)[first : last + 1]
    v = values[first : last + 1]
    x = centres[first : last + 1]

    position = a + (np.sum(widths * v) - right_value * (b - a)) / jump

    theta = (v - right_value) / jump
    x_high = _first_crossing(x, theta, 0.9)
    x_low = _first_crossing(x[::-1], theta[::-1], 0.1, decreasing=False)
    inside = (x >= min(x_high, x_low)) & (x <= max(x_high, x_low))
    cell = float(np.mean(widths[inside])) if np.any(inside) else float(np.mean(widths))
    width_cells = abs(x_low - x_high) / cell

    near = v[np.abs(x - position) <= (2.0 * width_cells + 3.0) * cell]
    if near.size == 0:
        near = v
    upper, lower = max(left_value, right_value), min(left_value, right_value)
    return Discontinuity(
        position=float(position),
        width_cells=float(width_cells),
        overshoot=float(max(0.0, np.max(near) - upper) / abs(jump)),
        undershoot=float(max(0.0, lower - np.min(near)) / abs(jump)),
    )


def _first_crossing(
    x: np.ndarray, theta: np.ndarray, level: float, decreasing: bool = True
) -> float:
    """First point, scanning x in its order, where theta leaves the side of
    ``level`` it starts on (above if ``decreasing``, below otherwise),
    interpolated linearly; the first point if it already starts beyond it."""
    beyond = theta < level if decreasing else theta > level
    hits = np.flatnonzero(beyond)
    if hits.size == 0:
        return float(x[-1])
    i = hits[0]
    if i == 0:
        return float(x[0])
    fraction = (theta[i - 1] - level) / (theta[i - 1] - theta[i])
    return float(x[i - 1] + fraction * (x[i] - x[i - 1]))


def entropy_error(solution: Solution, exact: Solution, widths: np.ndarray, gamma: float) -> float:
    """L1 norm of the error of the entropy s = ln(p / rho^gamma)."""
    s = entropy(solution.rho, solution.p, gamma)
    s_exact = entropy(exact.rho, exact.p, gamma)
    return norms(s - s_exact, widths)["L1"]


@dataclass(frozen=True)
class WallHeating:
    """Errors of the cells next to a wall, relative to the exact state there.

    ``energy_excess`` is the largest e / e_exact - 1 and ``density_defect``
    the smallest rho / rho_exact - 1 of the cells: wall heating shows as a
    positive excess of internal energy with a negative density defect.
    """

    energy_excess: float
    density_defect: float


def wall_heating(
    solution: Solution, exact: Solution, gamma: float, wall: str = "right", cells: int = 3
) -> WallHeating:
    """Wall heating in the ``cells`` cells next to the ``wall`` ("left" or "right")."""
    if wall not in ("left", "right"):
        raise ValueError("the wall is 'left' or 'right'")
    near = slice(0, cells) if wall == "left" else slice(-cells, None)
    e = internal_energy(solution.rho[near], solution.p[near], gamma)
    e_exact = internal_energy(exact.rho[near], exact.p[near], gamma)
    return WallHeating(
        energy_excess=float(np.max(e / e_exact - 1.0)),
        density_defect=float(np.min(solution.rho[near] / exact.rho[near] - 1.0)),
    )


def wave_windows(positions: dict[str, float], domain: tuple[float, float]) -> dict[str, tuple]:
    """Window of each wave: from the midpoint to the previous wave (or the end
    of the domain) to the midpoint to the next one, for waves at the given
    positions inside the domain."""
    inside = sorted((x, name) for name, x in positions.items() if domain[0] < x < domain[1])
    windows = {}
    for i, (x, name) in enumerate(inside):
        low = domain[0] if i == 0 else 0.5 * (inside[i - 1][0] + x)
        high = domain[1] if i == len(inside) - 1 else 0.5 * (x + inside[i + 1][0])
        windows[name] = (low, high)
    return windows
