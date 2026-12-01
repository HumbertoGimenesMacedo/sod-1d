"""Exact solution of the Riemann problem for the 1D Euler equations of an ideal gas.

Implements the exact Riemann solver of E. F. Toro, *Riemann Solvers and Numerical
Methods for Fluid Dynamics*, 3rd ed., Springer, 2009, chapter 4: the star-region
pressure is the root of the pressure function, found by Newton's method from the
primitive-variable (PVRS) estimate, and the solution is sampled on the
self-similar variable (x - x0) / t.

This Python version is used by the documentation scripts. The solver of the
package itself is written in Fortran (see ROADMAP.md, phase 3); both are checked
against the star-region values of Toro's Table 4.3.
"""

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class State:
    """Primitive state of the gas: density, velocity and pressure."""

    rho: float
    u: float
    p: float


@dataclass(frozen=True)
class WaveStructure:
    """Star-region values and wave speeds of the solution of a Riemann problem.

    For a left (right) rarefaction, ``left_head`` and ``left_tail``
    (``right_head`` and ``right_tail``) are the speeds of its head and tail; for a
    shock, head and tail coincide with the shock speed.
    """

    p_star: float
    u_star: float
    rho_star_left: float
    rho_star_right: float
    left_is_shock: bool
    right_is_shock: bool
    left_head: float
    left_tail: float
    right_head: float
    right_tail: float


def sound_speed(state: State, gamma: float) -> float:
    """Speed of sound a = sqrt(gamma p / rho)."""
    return float(np.sqrt(gamma * state.p / state.rho))


def _pressure_function(p: float, state: State, gamma: float) -> tuple[float, float]:
    """Toro's function f_K(p) and its derivative, for the state K = L or R."""
    a = sound_speed(state, gamma)
    if p > state.p:  # shock
        big_a = 2.0 / ((gamma + 1.0) * state.rho)
        big_b = (gamma - 1.0) / (gamma + 1.0) * state.p
        root = np.sqrt(big_a / (p + big_b))
        f = (p - state.p) * root
        df = root * (1.0 - 0.5 * (p - state.p) / (big_b + p))
    else:  # rarefaction
        ratio = p / state.p
        f = 2.0 * a / (gamma - 1.0) * (ratio ** ((gamma - 1.0) / (2.0 * gamma)) - 1.0)
        df = ratio ** (-(gamma + 1.0) / (2.0 * gamma)) / (state.rho * a)
    return float(f), float(df)


def star_region(
    left: State, right: State, gamma: float, tolerance: float = 1.0e-14, max_iterations: int = 100
) -> tuple[float, float]:
    """Pressure and velocity of the star region."""
    a_left, a_right = sound_speed(left, gamma), sound_speed(right, gamma)
    delta_u = right.u - left.u
    if 2.0 / (gamma - 1.0) * (a_left + a_right) <= delta_u:
        raise ValueError("the initial data generate vacuum")

    # Initial guess: primitive-variable Riemann solver (PVRS), kept positive.
    p_pvrs = 0.5 * (left.p + right.p) - 0.125 * delta_u * (left.rho + right.rho) * (
        a_left + a_right
    )
    p = max(tolerance, p_pvrs)

    for _ in range(max_iterations):
        f_left, df_left = _pressure_function(p, left, gamma)
        f_right, df_right = _pressure_function(p, right, gamma)
        p_new = p - (f_left + f_right + delta_u) / (df_left + df_right)
        p_new = max(tolerance, p_new)
        change = 2.0 * abs(p_new - p) / (p_new + p)
        p = p_new
        if change < tolerance:
            break
    else:
        raise RuntimeError("Newton's method did not converge for the star-region pressure")

    f_left, _ = _pressure_function(p, left, gamma)
    f_right, _ = _pressure_function(p, right, gamma)
    u = 0.5 * (left.u + right.u) + 0.5 * (f_right - f_left)
    return p, u


def wave_structure(left: State, right: State, gamma: float) -> WaveStructure:
    """Star-region values and wave speeds."""
    p_star, u_star = star_region(left, right, gamma)
    g1 = (gamma - 1.0) / (2.0 * gamma)
    g2 = (gamma + 1.0) / (2.0 * gamma)
    g6 = (gamma - 1.0) / (gamma + 1.0)
    a_left, a_right = sound_speed(left, gamma), sound_speed(right, gamma)

    if p_star > left.p:
        ratio = p_star / left.p
        rho_star_left = left.rho * (ratio + g6) / (g6 * ratio + 1.0)
        speed = left.u - a_left * np.sqrt(g2 * ratio + g1)
        left_head = left_tail = float(speed)
        left_is_shock = True
    else:
        rho_star_left = left.rho * (p_star / left.p) ** (1.0 / gamma)
        a_star_left = a_left * (p_star / left.p) ** g1
        left_head, left_tail = left.u - a_left, u_star - a_star_left
        left_is_shock = False

    if p_star > right.p:
        ratio = p_star / right.p
        rho_star_right = right.rho * (ratio + g6) / (g6 * ratio + 1.0)
        speed = right.u + a_right * np.sqrt(g2 * ratio + g1)
        right_head = right_tail = float(speed)
        right_is_shock = True
    else:
        rho_star_right = right.rho * (p_star / right.p) ** (1.0 / gamma)
        a_star_right = a_right * (p_star / right.p) ** g1
        right_head, right_tail = right.u + a_right, u_star + a_star_right
        right_is_shock = False

    return WaveStructure(
        p_star,
        u_star,
        float(rho_star_left),
        float(rho_star_right),
        left_is_shock,
        right_is_shock,
        float(left_head),
        float(left_tail),
        float(right_head),
        float(right_tail),
    )


def sample(xi: np.ndarray, left: State, right: State, gamma: float) -> tuple[np.ndarray, ...]:
    """Density, velocity and pressure at the self-similar coordinates xi = (x - x0) / t."""
    xi = np.asarray(xi, dtype=float)
    w = wave_structure(left, right, gamma)
    a_left, a_right = sound_speed(left, gamma), sound_speed(right, gamma)
    c = 2.0 / (gamma + 1.0)
    h = 0.5 * (gamma - 1.0)

    rho = np.empty_like(xi)
    u = np.empty_like(xi)
    p = np.empty_like(xi)

    # Left of the contact discontinuity.
    lhs = xi <= w.u_star
    untouched = lhs & (xi <= w.left_head)
    star = lhs & (xi > w.left_tail)
    fan = lhs & ~untouched & ~star
    rho[untouched], u[untouched], p[untouched] = left.rho, left.u, left.p
    rho[star], u[star], p[star] = w.rho_star_left, w.u_star, w.p_star
    a_fan = c * (a_left + h * (left.u - xi[fan]))
    u[fan] = c * (a_left + h * left.u + xi[fan])
    rho[fan] = left.rho * (a_fan / a_left) ** (2.0 / (gamma - 1.0))
    p[fan] = left.p * (a_fan / a_left) ** (2.0 * gamma / (gamma - 1.0))

    # Right of the contact discontinuity.
    rhs = ~lhs
    untouched = rhs & (xi >= w.right_head)
    star = rhs & (xi < w.right_tail)
    fan = rhs & ~untouched & ~star
    rho[untouched], u[untouched], p[untouched] = right.rho, right.u, right.p
    rho[star], u[star], p[star] = w.rho_star_right, w.u_star, w.p_star
    a_fan = c * (a_right - h * (right.u - xi[fan]))
    u[fan] = c * (-a_right + h * right.u + xi[fan])
    rho[fan] = right.rho * (a_fan / a_right) ** (2.0 / (gamma - 1.0))
    p[fan] = right.p * (a_fan / a_right) ** (2.0 * gamma / (gamma - 1.0))

    return rho, u, p


def solution(
    x: np.ndarray, t: float, x0: float, left: State, right: State, gamma: float
) -> tuple[np.ndarray, ...]:
    """Density, velocity and pressure at the points x and time t > 0."""
    if t <= 0.0:
        x = np.asarray(x, dtype=float)
        is_left = x < x0
        return (
            np.where(is_left, left.rho, right.rho),
            np.where(is_left, left.u, right.u),
            np.where(is_left, left.p, right.p),
        )
    return sample((np.asarray(x, dtype=float) - x0) / t, left, right, gamma)
