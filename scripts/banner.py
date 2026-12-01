"""Banner of the README and social preview image of the repository.

Writes, typeset by LaTeX:

    banner_light.png   banner_dark.png   top of the README (GitHub shows the
                                         one that matches the theme of the reader)
    social_preview.png                   image shown when the repository is
                                         shared (Settings > General > Social preview)

Usage:
    python scripts/banner.py [--output docs/figures]
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from exact_riemann import wave_structure
from readme_figure import COLORMAP, GAMMA, LEFT, RIGHT, T_FINAL, THEMES, X0, density_xt

TITLE = r"\textbf{Sod-1D}"
SUBTITLE = r"Shock tubes and Riemann problems" "\n" r"for the one-dimensional Euler equations"
TAGLINE = r"modern Fortran $\cdot$ finite volumes $\cdot$ exact Riemann solver $\cdot$ verification"
MUTED = {"light": "#57606a", "dark": "#8b949e"}


def draw_emblem(ax, theme: dict) -> None:
    """Density of Sod's problem in the x-t plane, with the paths of the waves."""
    x_edges, t_edges, rho = density_xt(n_x=600, n_t=300)
    ax.pcolormesh(x_edges, t_edges, rho, cmap=COLORMAP, vmin=0.0, vmax=1.0, rasterized=True)
    waves = wave_structure(LEFT, RIGHT, GAMMA)
    t = np.array([0.0, T_FINAL])
    for speed in np.linspace(waves.left_head, waves.left_tail, 8):
        ax.plot(X0 + speed * t, t, color=theme["fan"], lw=0.6, alpha=0.6)
    ax.plot(X0 + waves.u_star * t, t, color=theme["accent"], lw=1.2, ls=(0, (4, 3)))
    ax.plot(X0 + waves.right_head * t, t, color=theme["accent"], lw=1.6)
    ax.set_xlim(x_edges[0], x_edges[-1])
    ax.set_ylim(0.0, T_FINAL)
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_edgecolor(theme["text"])
        spine.set_linewidth(0.8)


def draw(theme_name: str, size: tuple[float, float], layout: dict) -> plt.Figure:
    """Banner with the title and the tagline on the left and the emblem on the right."""
    theme = THEMES[theme_name]
    plt.rcParams.update({"text.usetex": True, "font.family": "serif"})
    fig = plt.figure(figsize=size, facecolor=theme["background"])
    fig.text(
        layout["x"],
        layout["title_y"],
        TITLE,
        fontsize=layout["title_size"],
        color=theme["text"],
        va="center",
    )
    fig.text(
        layout["x"],
        layout["subtitle_y"],
        SUBTITLE,
        fontsize=layout["subtitle_size"],
        color=theme["text"],
        va="center",
        linespacing=1.4,
    )
    fig.text(
        layout["x"],
        layout["tagline_y"],
        TAGLINE,
        fontsize=layout["tagline_size"],
        color=MUTED[theme_name],
        va="center",
    )
    draw_emblem(fig.add_axes(layout["emblem"]), theme)
    return fig


BANNER = {
    "x": 0.045,
    "title_y": 0.70,
    "title_size": 54,
    "subtitle_y": 0.41,
    "subtitle_size": 17,
    "tagline_y": 0.16,
    "tagline_size": 12.5,
    "emblem": [0.635, 0.12, 0.33, 0.76],
}

SOCIAL = {
    "x": 0.07,
    "title_y": 0.80,
    "title_size": 50,
    "subtitle_y": 0.62,
    "subtitle_size": 16,
    "tagline_y": 0.48,
    "tagline_size": 11,
    "emblem": [0.07, 0.08, 0.86, 0.32],
}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("docs/figures"),
        help="folder of the images (default: docs/figures)",
    )
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    for name in ("light", "dark"):
        fig = draw(name, size=(12.0, 3.0), layout=BANNER)
        fig.savefig(args.output / f"banner_{name}.png", dpi=150)
        plt.close(fig)
    # 1280 x 640 pixels, as recommended by GitHub for social previews.
    fig = draw("light", size=(8.0, 4.0), layout=SOCIAL)
    fig.savefig(args.output / "social_preview.png", dpi=160)
    plt.close(fig)
    print(f"wrote the banner and the social preview to {args.output}")


if __name__ == "__main__":
    main()
