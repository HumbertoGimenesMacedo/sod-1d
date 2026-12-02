"""Themes of the figures of the README, and access to the solver.

GitHub shows the light or the dark version of a figure according to the theme
of the reader, so every figure of the README is drawn twice, with the colors
of each theme: the exact solution in the color of the lines, the solution of
Sod-1D in the accent color (and, when the first order is compared with the
second, the first order in gray), densities in the x-t plane in shades of
blue.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]

THEMES = {
    "light": {
        "background": "#ffffff",
        "text": "#1f2328",
        "grid": "#d8dee4",
        "line": "#08306b",
        "initial": "#8c959f",
        "accent": "#c0392b",
        "first": "#6e7781",
        "fan": "#ffffff",
    },
    "dark": {
        "background": "#0d1117",
        "text": "#e6edf3",
        "grid": "#30363d",
        "line": "#9ecae1",
        "initial": "#8b949e",
        "accent": "#ff7b72",
        "first": "#8b949e",
        "fan": "#ffffff",
    },
}

COLORMAP = "Blues"


def set_style(theme: dict) -> None:
    """Matplotlib parameters shared by every figure of the README."""
    plt.rcParams.update(
        {
            "text.usetex": True,
            "font.family": "serif",
            "font.size": 11,
            "axes.labelsize": 12,
            "axes.titlesize": 12,
            "legend.fontsize": 11,
            "figure.facecolor": theme["background"],
            "axes.facecolor": theme["background"],
            "savefig.facecolor": theme["background"],
            "text.color": theme["text"],
            "axes.labelcolor": theme["text"],
            "axes.edgecolor": theme["text"],
            "xtick.color": theme["text"],
            "ytick.color": theme["text"],
            "axes.grid": False,
            "legend.frameon": False,
        }
    )


def grid(ax, theme: dict) -> None:
    """Light grid lines behind the curves."""
    ax.grid(True, color=theme["grid"], lw=0.5)
    ax.set_axisbelow(True)


def solver():
    """The solver of the post-processing package: sod1d as built by fpm, or the
    executable named by the environment variable SOD1D."""
    try:
        from sod1d_post.studies import Solver, find_solver
    except ImportError:  # the package is not installed: use the copy in python/
        sys.path.insert(0, str(ROOT / "python"))
        from sod1d_post.studies import Solver, find_solver
    return Solver(find_solver(ROOT), ROOT)
