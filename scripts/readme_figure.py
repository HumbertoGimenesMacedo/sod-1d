"""Figure and animation of the top of the README: Sod's problem solved by Sod-1D.

Runs sod1d on Sod's problem (first-order scheme, HLLC flux, 200 cells, 100
snapshots) and draws it against the exact solution: the computed density in
the x-t plane, with the paths of the exact waves (rarefaction fan, contact,
shock) over it, and the profiles of density, velocity and pressure, with the
cell averages of Sod-1D as dots and the exact solution as lines. Writes a
static figure and an animation, each in a light and a dark version (GitHub
shows the one that matches the theme of the reader):

    sod_light.png   sod_dark.png
    sod_light.gif   sod_dark.gif

Usage:
    python scripts/readme_figure.py [--output docs/figures] [--static-only]

Requirements: sod1d built with fpm (or the environment variable SOD1D naming
its executable), the package sod1d_post, numpy, matplotlib, pillow, and a
LaTeX installation with the cm-super fonts and dvipng.
"""

import argparse
import tempfile
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation, PillowWriter

from exact_riemann import State, solution, wave_structure
from readme_theme import COLORMAP, THEMES, grid, set_style, solver

# Sod's problem, as in cases/sod.nml.
GAMMA = 1.4
LEFT = State(rho=1.0, u=0.0, p=1.0)
RIGHT = State(rho=0.125, u=0.0, p=0.1)
X0 = 0.5
T_FINAL = 0.2
X_MIN, X_MAX = 0.0, 1.0

N_CELLS = 200
FLUX = "hllc"
N_SNAPSHOTS = 100
COMPUTED = rf"Sod-1D: HLLC flux, {N_CELLS} cells"


def computed_run(work: Path):
    """Sod's problem solved by sod1d, with N_SNAPSHOTS snapshots."""
    return solver().run(
        "sod.nml",
        work / "sod",
        f"mesh.n_cells={N_CELLS}",
        f"scheme.flux={FLUX}",
        f"output.n_snapshots={N_SNAPSHOTS}",
        exact=False,
    )


class SodFigure:
    """Sod's problem computed by Sod-1D and its exact solution, drawn up to a
    snapshot."""

    def __init__(self, run, theme: dict, figsize: tuple[float, float]):
        set_style(theme)
        self.theme = theme
        self.waves = wave_structure(LEFT, RIGHT, GAMMA)
        self.times = np.array([s.time for s in run.snapshots])
        self.solutions = [run.solution(k) for k in range(len(self.times))]
        self.fig = plt.figure(figsize=figsize, layout="constrained")
        layout = self.fig.add_gridspec(2, 3, height_ratios=[1.1, 1.0])
        self.ax_xt = self.fig.add_subplot(layout[0, :])
        self.axes = [self.fig.add_subplot(layout[1, k]) for k in range(3)]
        self._draw_xt(run.faces())
        self._draw_profiles()

    def _draw_xt(self, faces: np.ndarray) -> None:
        ax, theme, waves = self.ax_xt, self.theme, self.waves
        # Each snapshot fills the band of times closer to it than to the others.
        times = self.times
        self.t_edges = np.concatenate(([0.0], 0.5 * (times[1:] + times[:-1]), [T_FINAL]))
        self.rho = np.array([s.rho for s in self.solutions])
        cmap = plt.get_cmap(COLORMAP).with_extremes(bad=theme["background"])
        self.image = ax.pcolormesh(
            faces,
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

        # Paths x = x0 + s t of the exact characteristics of the fan, of the
        # contact and of the shock, over the computed density.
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
        transform = ax.get_xaxis_transform()
        self.labels = [
            (
                ax.text(0.0, 1.03, "rarefaction", transform=transform, **style),
                0.5 * (waves.left_head + waves.left_tail),
            ),
            (
                ax.text(0.0, 1.03, "contact", transform=transform, color=theme["accent"], **style),
                waves.u_star,
            ),
            (
                ax.text(0.0, 1.03, "shock", transform=transform, color=theme["accent"], **style),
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
        names = [r"$\rho(x,t)$", r"$u(x,t)$", r"$p(x,t)$"]
        limits = [(0.0, 1.1), (-0.05, 1.05), (0.0, 1.1)]
        self.lines, self.dots = [], []
        for ax, name, ylim in zip(self.axes, names, limits, strict=True):
            (line,) = ax.plot([], [], color=theme["line"], lw=1.5)
            (dots,) = ax.plot([], [], ls="none", marker="o", ms=2.3, mew=0.0, color=theme["accent"])
            self.lines.append(line)
            self.dots.append(dots)
            ax.set_xlim(X_MIN, X_MAX)
            ax.set_ylim(*ylim)
            ax.set_xlabel(r"$x$")
            ax.set_ylabel(name)
            grid(ax, theme)
        # One legend for the three panels, below them, so that it never covers a curve.
        self.legend = self.fig.legend(
            [self.lines[0], self.dots[0]],
            ["exact", COMPUTED],
            loc="outside lower center",
            ncol=2,
            markerscale=2.0,
        )

    def draw(self, k: int, show_time_line: bool) -> None:
        """Shows the solution up to snapshot k."""
        time = self.times[k]
        hidden = np.broadcast_to(self.t_edges[:-1, None] >= time, self.rho.shape)
        self.image.set_array(np.ma.masked_where(hidden, self.rho))
        for path, speed in self.paths:
            path.set_data([X0, X0 + speed * time], [0.0, time])
        for text, speed in self.labels:
            text.set_x(X0 + speed * time)
            # Hidden through the transparency, so the layout of the figure does not change.
            text.set_alpha(1.0 if time >= 0.55 * T_FINAL else 0.0)
        self.current_time.set_ydata([time, time])
        self.current_time.set_alpha(0.8 if show_time_line and time < T_FINAL else 0.0)
        exact = solution(self.x, time, X0, LEFT, RIGHT, GAMMA)
        computed = self.solutions[k]
        for line, dots, f, name in zip(
            self.lines, self.dots, exact, ("rho", "u", "p"), strict=True
        ):
            line.set_data(self.x, f)
            dots.set_data(computed.x, computed[name])
        self.legend.get_texts()[0].set_text(rf"exact, $t = {time:.3f}$")


def save_static(run, path: Path, theme: dict) -> None:
    figure = SodFigure(run, theme, figsize=(10.0, 6.0))
    figure.draw(len(figure.times) - 1, show_time_line=False)
    figure.legend.get_texts()[0].set_text(rf"exact, $t = {T_FINAL:g}$")
    figure.fig.savefig(path, dpi=170)
    plt.close(figure.fig)


def save_animation(run, path: Path, theme: dict, n_hold: int = 30, fps: int = 20) -> None:
    """Every other snapshot, then the last one held, which keeps the file small."""
    figure = SodFigure(run, theme, figsize=(8.4, 5.1))
    last = len(figure.times) - 1
    frames = list(range(2, last + 1, 2)) + [last] * n_hold
    animation = FuncAnimation(
        figure.fig, lambda k: figure.draw(k, show_time_line=True), frames=frames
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
    with tempfile.TemporaryDirectory() as work:
        run = computed_run(Path(work))
        for name, theme in THEMES.items():
            save_static(run, args.output / f"sod_{name}.png", theme)
            if not args.static_only:
                save_animation(run, args.output / f"sod_{name}.gif", theme)
            print(f"wrote the {name} figures to {args.output}")


if __name__ == "__main__":
    main()
