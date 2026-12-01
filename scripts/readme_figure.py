"""Figures of Sod's shock-tube problem for the README.

Draws the exact solution of Sod's problem: the density in the x-t plane, with
the paths of the rarefaction fan, the contact discontinuity and the shock, and
the profiles of density, velocity and pressure. Writes a static figure and an
animation, each in a light and a dark version (GitHub shows the one that
matches the theme of the reader):

    sod_exact_light.png   sod_exact_dark.png
    sod_exact_light.gif   sod_exact_dark.gif

Usage:
    python scripts/readme_figure.py [--output docs/figures]

Requirements: numpy, matplotlib, pillow, and a LaTeX installation with the
cm-super fonts and dvipng (the text is typeset by LaTeX).
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation, PillowWriter

from exact_riemann import State, solution, wave_structure

# Sod's problem.
GAMMA = 1.4
LEFT = State(rho=1.0, u=0.0, p=1.0)
RIGHT = State(rho=0.125, u=0.0, p=0.1)
X0 = 0.5
T_FINAL = 0.2
X_MIN, X_MAX = 0.0, 1.0

COLORMAP = "Blues"
THEMES = {
    "light": {
        "background": "#ffffff",
        "text": "#1f2328",
        "grid": "#d8dee4",
        "line": "#08306b",
        "initial": "#8c959f",
        "accent": "#c0392b",
        "fan": "#ffffff",
    },
    "dark": {
        "background": "#0d1117",
        "text": "#e6edf3",
        "grid": "#30363d",
        "line": "#9ecae1",
        "initial": "#8b949e",
        "accent": "#ff7b72",
        "fan": "#ffffff",
    },
}


def set_style(theme: dict) -> None:
    """Matplotlib parameters shared by every figure."""
    plt.rcParams.update(
        {
            "text.usetex": True,
            "font.family": "serif",
            "font.size": 11,
            "axes.labelsize": 12,
            "legend.fontsize": 10,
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


def density_xt(n_x: int, n_t: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact density at the centers of a uniform x-t grid; returns the edges and the values."""
    x = np.linspace(X_MIN, X_MAX, n_x + 1)
    t = np.linspace(0.0, T_FINAL, n_t + 1)
    x_c, t_c = 0.5 * (x[1:] + x[:-1]), 0.5 * (t[1:] + t[:-1])
    rho = np.empty((n_t, n_x))
    for k, time in enumerate(t_c):
        rho[k], _, _ = solution(x_c, time, X0, LEFT, RIGHT, GAMMA)
    return x, t, rho


class SodFigure:
    """Exact solution of Sod's problem drawn up to a given time."""

    def __init__(self, theme: dict, figsize: tuple[float, float]):
        set_style(theme)
        self.theme = theme
        self.waves = wave_structure(LEFT, RIGHT, GAMMA)
        self.fig = plt.figure(figsize=figsize, layout="constrained")
        grid = self.fig.add_gridspec(2, 3, height_ratios=[1.1, 1.0])
        self.ax_xt = self.fig.add_subplot(grid[0, :])
        self.axes = [self.fig.add_subplot(grid[1, k]) for k in range(3)]
        self._draw_xt()
        self._draw_profiles()

    def _draw_xt(self) -> None:
        ax, theme, waves = self.ax_xt, self.theme, self.waves
        x_edges, self.t_edges, self.rho = density_xt(n_x=800, n_t=400)
        self.t_centers = 0.5 * (self.t_edges[1:] + self.t_edges[:-1])
        cmap = plt.get_cmap(COLORMAP).with_extremes(bad=theme["background"])
        self.image = ax.pcolormesh(
            x_edges,
            self.t_edges,
            self.rho,
            cmap=cmap,
            vmin=0.0,
            vmax=1.0,
            shading="flat",
            rasterized=True,
        )
        colorbar = self.fig.colorbar(self.image, ax=ax, pad=0.01, aspect=16)
        colorbar.set_label(r"$\rho(x,t)$")
        colorbar.outline.set_edgecolor(theme["text"])

        # Paths x = x0 + s t of the characteristics of the fan, the contact and the shock.
        self.paths = []
        for speed in np.linspace(waves.left_head, waves.left_tail, 8):
            (path,) = ax.plot([], [], color=theme["fan"], lw=0.6, alpha=0.6)
            self.paths.append((path, speed))
        (path,) = ax.plot([], [], color=theme["accent"], lw=1.3, ls=(0, (4, 3)))
        self.paths.append((path, waves.u_star))
        (path,) = ax.plot([], [], color=theme["accent"], lw=1.7)
        self.paths.append((path, waves.right_head))

        # Names of the waves, above the panel, at the positions of the waves.
        style = {"ha": "center", "va": "bottom", "fontsize": 11, "clip_on": False}
        top = 1.03  # just above the frame of the panel
        self.labels = [
            (
                ax.text(0.0, top, "rarefaction", transform=ax.get_xaxis_transform(), **style),
                0.5 * (waves.left_head + waves.left_tail),
            ),
            (
                ax.text(
                    0.0,
                    top,
                    "contact",
                    transform=ax.get_xaxis_transform(),
                    color=theme["accent"],
                    **style,
                ),
                waves.u_star,
            ),
            (
                ax.text(
                    0.0,
                    top,
                    "shock",
                    transform=ax.get_xaxis_transform(),
                    color=theme["accent"],
                    **style,
                ),
                waves.right_head,
            ),
        ]

        self.current_time = ax.axhline(T_FINAL, color=theme["text"], lw=0.8, alpha=0.0)
        ax.set_xlim(X_MIN, X_MAX)
        ax.set_ylim(0.0, T_FINAL)
        ax.set_yticks(np.linspace(0.0, T_FINAL, 5))
        ax.yaxis.set_major_formatter("{x:g}")
        ax.set_xlabel(r"$x$")
        ax.set_ylabel(r"$t$")

    def _draw_profiles(self) -> None:
        theme = self.theme
        self.x = np.linspace(X_MIN, X_MAX, 2001)
        initial = solution(self.x, 0.0, X0, LEFT, RIGHT, GAMMA)
        names = [r"$\rho(x,t)$", r"$u(x,t)$", r"$p(x,t)$"]
        limits = [(0.0, 1.1), (-0.05, 1.05), (0.0, 1.1)]
        self.lines = []
        for ax, f0, name, ylim in zip(self.axes, initial, names, limits, strict=True):
            ax.plot(self.x, f0, color=theme["initial"], lw=1.0, ls=(0, (4, 3)), label=r"$t = 0$")
            (line,) = ax.plot([], [], color=theme["line"], lw=1.7, label=" ")
            self.lines.append(line)
            ax.set_xlim(X_MIN, X_MAX)
            ax.set_ylim(*ylim)
            ax.set_xlabel(r"$x$")
            ax.set_ylabel(name)
            ax.grid(True, color=theme["grid"], lw=0.5)
            ax.set_axisbelow(True)
        # One legend for the three panels, below them, so that it never covers a curve.
        handles, _ = self.axes[0].get_legend_handles_labels()
        self.legend = self.fig.legend(
            handles, [r"$t = 0$", " "], loc="outside lower center", ncol=2
        )

    def draw(self, time: float, show_time_line: bool) -> None:
        """Shows the solution up to the time `time`."""
        hidden = np.broadcast_to(self.t_centers[:, None] > time, self.rho.shape)
        self.image.set_array(np.ma.masked_where(hidden, self.rho))
        for path, speed in self.paths:
            path.set_data([X0, X0 + speed * time], [0.0, time])
        for text, speed in self.labels:
            text.set_x(X0 + speed * time)
            # Hidden through the transparency, so the layout of the figure does not change.
            text.set_alpha(1.0 if time >= 0.55 * T_FINAL else 0.0)
        self.current_time.set_ydata([time, time])
        self.current_time.set_alpha(0.8 if show_time_line and time < T_FINAL else 0.0)
        for line, f in zip(self.lines, solution(self.x, time, X0, LEFT, RIGHT, GAMMA), strict=True):
            line.set_data(self.x, f)
        self.legend.get_texts()[1].set_text(rf"$t = {time:.3f}$")


def save_static(path: Path, theme: dict) -> None:
    figure = SodFigure(theme, figsize=(10.0, 6.0))
    figure.draw(T_FINAL, show_time_line=False)
    figure.legend.get_texts()[1].set_text(rf"$t = {T_FINAL:g}$")
    figure.fig.savefig(path, dpi=170)
    plt.close(figure.fig)


def save_animation(
    path: Path, theme: dict, n_frames: int = 72, n_hold: int = 36, fps: int = 24
) -> None:
    figure = SodFigure(theme, figsize=(8.4, 5.1))
    times = np.concatenate(
        [np.linspace(T_FINAL / n_frames, T_FINAL, n_frames), np.full(n_hold, T_FINAL)]
    )
    animation = FuncAnimation(
        figure.fig, lambda time: figure.draw(time, show_time_line=True), frames=times
    )
    animation.save(path, writer=PillowWriter(fps=fps), dpi=110)
    plt.close(figure.fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("docs/figures"),
        help="folder of the figures (default: docs/figures)",
    )
    parser.add_argument("--static-only", action="store_true", help="write only the static figures")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    for name, theme in THEMES.items():
        save_static(args.output / f"sod_exact_{name}.png", theme)
        if not args.static_only:
            save_animation(args.output / f"sod_exact_{name}.gif", theme)
        print(f"wrote the {name} figures to {args.output}")


if __name__ == "__main__":
    main()
