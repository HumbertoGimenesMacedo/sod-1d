"""Gallery of the README: problems of the literature solved by Sod-1D.

Runs sod1d with the first-order scheme, with the HLLC flux unless the figure
compares the fluxes, and draws, each in a light and a dark version (GitHub
shows the one that matches the theme of the reader):

    riemann_problems_*.png   density of Sod's problem and of Toro's five tests
                             on 100 cells, against the exact solution
    fluxes_*.png             the contact and the shock of Toro's test 5 with
                             each of the eight fluxes, against the exact
                             solution
    blast_waves_*.png        density of the blast waves of Woodward and
                             Colella and of the problem of Shu and Osher on
                             800 cells, against 12 800 cells
    closed_tube_*.png        density of Sod's problem between two walls in the
                             x-t plane, with the paths of the exact waves
                             until the reflected shock meets the contact

The exact solutions are the point values of scripts/exact_riemann.py, an
implementation independent of the solver.

Usage:
    python scripts/gallery.py [--output docs/figures]

Requirements: sod1d built with fpm (or the environment variable SOD1D naming
its executable), the package sod1d_post, numpy, matplotlib, and a LaTeX
installation with the cm-super fonts and dvipng.
"""

import argparse
import tempfile
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from exact_riemann import State, solution
from readme_theme import COLORMAP, THEMES, grid, set_style, solver

FLUX = "hllc"

#: The Riemann problems of the first figure: case and title.
RIEMANN_PROBLEMS = [
    ("sod.nml", "Sod's problem"),
    ("toro_1.nml", r"Toro's test 1: sonic point"),
    ("toro_2.nml", r"Toro's test 2: near vacuum"),
    ("toro_3.nml", r"Toro's test 3: strong shock"),
    ("toro_4.nml", r"Toro's test 4: colliding shocks"),
    ("toro_5.nml", r"Toro's test 5: contact at rest"),
]
RIEMANN_CELLS = 100
PROFILE_CELLS = 800
REFERENCE_CELLS = 12800

#: The fluxes, by their names in the input: first those that smear contacts,
#: then those that resolve a stationary contact exactly.
FLUXES = {
    "rusanov": "Rusanov",
    "hll": "HLL",
    "steger_warming": "Steger–Warming",
    "van_leer": "van Leer",
    "godunov": "Godunov",
    "roe": "Roe",
    "hllc": "HLLC",
    "ausm_plus": "AUSM+",
}


def exact_density(run, x: np.ndarray) -> np.ndarray:
    """Exact density at the points x and at the final time of a run of a
    Riemann problem."""
    condition = run.configuration["initial_condition"]
    left, right = (State(*condition[side]) for side in ("left", "right"))
    rho, _, _ = solution(
        x,
        run.snapshot().time,
        condition["x0"],
        left,
        right,
        run.configuration["physics"]["gamma"],
    )
    return rho


def riemann_problems(runs, theme: dict) -> plt.Figure:
    """Density of the Riemann problems against the exact solution, one panel
    each."""
    set_style(theme)
    figure, axes = plt.subplots(2, 3, figsize=(10.0, 5.9), layout="constrained")
    for ax, run, (_, title) in zip(axes.ravel(), runs, RIEMANN_PROBLEMS, strict=True):
        faces = run.faces()
        x = np.linspace(faces[0], faces[-1], 4001)
        computed = run.solution()
        (exact,) = ax.plot(x, exact_density(run, x), color=theme["line"], lw=1.4)
        (dots,) = ax.plot(
            computed.x,
            computed.rho,
            ls="none",
            marker="o",
            ms=2.6,
            mew=0.0,
            color=theme["accent"],
        )
        ax.set_xlim(faces[0], faces[-1])
        ax.set_title(title + rf", $t = {run.snapshot().time:g}$")
        ax.set_xlabel(r"$x$")
        grid(ax, theme)
    for ax in axes[:, 0]:
        ax.set_ylabel(r"$\rho(x,t)$")
    figure.legend(
        [exact, dots],
        ["exact", rf"Sod-1D: HLLC flux, {RIEMANN_CELLS} cells"],
        loc="outside lower center",
        ncol=2,
        markerscale=2.0,
    )
    return figure


def fluxes(runs, theme: dict) -> plt.Figure:
    """Density of Toro's test 5 near its contact and its shock with each flux,
    one panel per flux, against the exact solution."""
    set_style(theme)
    figure, axes = plt.subplots(
        2, 4, figsize=(10.0, 5.2), layout="constrained", sharex=True, sharey=True
    )
    window = (0.70, 0.90)
    x = np.linspace(*window, 2001)
    for ax, (flux, title) in zip(axes.ravel(), FLUXES.items(), strict=True):
        run = runs[flux]
        computed = run.solution()
        (exact,) = ax.plot(x, exact_density(run, x), color=theme["line"], lw=1.4)
        (dots,) = ax.plot(
            computed.x,
            computed.rho,
            ls="none",
            marker="o",
            ms=3.2,
            mew=0.0,
            color=theme["accent"],
        )
        ax.set_title(title)
        ax.set_xlim(*window)
        ax.set_ylim(0.0, 6.6)
        ax.set_xticks([0.7, 0.8, 0.9])
        grid(ax, theme)
    for ax in axes[1]:
        ax.set_xlabel(r"$x$")
    for ax in axes[:, 0]:
        ax.set_ylabel(r"$\rho(x,t)$")
    figure.legend(
        [exact, dots],
        ["exact", rf"Sod-1D: {RIEMANN_CELLS} cells, $t = {runs['hllc'].snapshot().time:g}$"],
        loc="outside lower center",
        ncol=2,
        markerscale=2.0,
    )
    return figure


def blast_waves(pairs, theme: dict) -> plt.Figure:
    """Density of the problems without an exact solution against a fine mesh."""
    set_style(theme)
    figure, axes = plt.subplots(1, 2, figsize=(10.0, 3.6), layout="constrained")
    titles = ["Blast waves of Woodward and Colella", "Problem of Shu and Osher"]
    for ax, (run, reference), title in zip(axes, pairs, titles, strict=True):
        fine, computed = reference.solution(), run.solution()
        (line,) = ax.plot(fine.x, fine.rho, color=theme["line"], lw=1.4)
        (coarse,) = ax.plot(computed.x, computed.rho, color=theme["accent"], lw=1.0)
        faces = run.faces()
        ax.set_xlim(faces[0], faces[-1])
        ax.set_title(title + rf", $t = {run.snapshot().time:g}$")
        ax.set_xlabel(r"$x$")
        ax.set_ylabel(r"$\rho(x,t)$")
        grid(ax, theme)
    figure.legend(
        [line, coarse],
        [
            rf"HLLC flux, {REFERENCE_CELLS:,} cells (reference)".replace(",", r"\,"),
            rf"HLLC flux, {PROFILE_CELLS} cells",
        ],
        loc="outside lower center",
        ncol=2,
    )
    return figure


def closed_tube(run, theme: dict) -> plt.Figure:
    """Density in the x-t plane of Sod's problem between two walls, with the
    paths of the exact waves while the exact solution holds."""
    set_style(theme)
    figure, ax = plt.subplots(figsize=(10.0, 4.6), layout="constrained")
    times = np.array([s.time for s in run.snapshots])
    edges = np.concatenate(([times[0]], 0.5 * (times[1:] + times[:-1]), [times[-1]]))
    rho = np.array([run.solution(k).rho for k in range(len(times))])
    image = ax.pcolormesh(
        run.faces(),
        edges,
        rho,
        cmap=COLORMAP,
        vmin=0.0,
        vmax=1.0,
        shading="flat",
        rasterized=True,
    )
    colorbar = figure.colorbar(image, ax=ax, pad=0.01, aspect=16)
    colorbar.set_label(r"$\rho(x,t)$")
    colorbar.outline.set_edgecolor(theme["text"])

    # Paths of the exact waves until the reflected shock meets the contact.
    waves, end = run.riemann, run.metadata["exact_solution"]["valid_until"]
    x0 = waves["x0"]
    for speed in np.linspace(waves["left_wave"]["head_speed"], waves["left_wave"]["tail_speed"], 6):
        ax.plot([x0, x0 + speed * end], [0.0, end], color=theme["fan"], lw=0.6, alpha=0.6)
    contact = waves["contact_speed"]
    ax.plot([x0, x0 + contact * end], [0.0, end], color=theme["accent"], lw=1.3, ls=(0, (4, 3)))
    reflection = waves["reflection"]
    hit = reflection["time"]
    ax.plot([x0, 1.0], [0.0, hit], color=theme["accent"], lw=1.6)
    ax.plot(
        [1.0, 1.0 + reflection["speed"] * (end - hit)], [hit, end], color=theme["accent"], lw=1.6
    )
    ax.axhline(end, color=theme["text"], lw=0.7, ls=(0, (1, 2)))
    ax.text(
        0.02,
        end,
        r"end of the exact solution",
        transform=ax.get_yaxis_transform(),
        ha="left",
        va="bottom",
        fontsize=10,
        color=theme["text"],
        bbox={"facecolor": theme["background"], "edgecolor": "none", "alpha": 0.7, "pad": 1.5},
    )
    ax.set_xlim(run.faces()[0], run.faces()[-1])
    ax.set_ylim(0.0, times[-1])
    ax.set_xlabel(r"$x$")
    ax.set_ylabel(r"$t$")
    ax.set_title(rf"Sod's problem between two walls: Sod-1D, HLLC flux, {run.n_cells} cells")
    return figure


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("docs/figures"),
        help="folder of the figures (default: docs/figures)",
    )
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    sod1d = solver()
    flux = f"scheme.flux={FLUX}"
    with tempfile.TemporaryDirectory() as folder:
        work = Path(folder)
        riemann = [
            sod1d.run(case, work / case, f"mesh.n_cells={RIEMANN_CELLS}", flux, exact=False)
            for case, _ in RIEMANN_PROBLEMS
        ]
        toro_5 = {
            name: sod1d.run(
                "toro_5.nml", work / f"toro_5_{name}", f"scheme.flux={name}", exact=False
            )
            for name in FLUXES
        }
        pairs = [
            tuple(
                sod1d.run(case, work / f"{case}_{n}", f"mesh.n_cells={n}", flux, exact=False)
                for n in (PROFILE_CELLS, REFERENCE_CELLS)
            )
            for case in ("woodward_colella.nml", "shu_osher.nml")
        ]
        closed = sod1d.run(
            "sod_closed.nml", work / "closed", flux, "output.n_snapshots=400", exact=False
        )
        for name, theme in THEMES.items():
            for stem, figure in (
                ("riemann_problems", riemann_problems(riemann, theme)),
                ("fluxes", fluxes(toro_5, theme)),
                ("blast_waves", blast_waves(pairs, theme)),
                ("closed_tube", closed_tube(closed, theme)),
            ):
                figure.savefig(args.output / f"{stem}_{name}.png", dpi=170)
                plt.close(figure)
            print(f"wrote the {name} figures to {args.output}")


if __name__ == "__main__":
    main()
