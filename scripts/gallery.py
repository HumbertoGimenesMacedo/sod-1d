"""Gallery of the README: problems of the literature solved by Sod-1D.

Runs sod1d with the HLLC flux unless the figure compares the fluxes, at
first order (forward Euler) unless it compares the orders, and draws, each in
a light and a dark version (GitHub shows the one that matches the theme of
the reader):

    riemann_problems_*.png   density of Sod's problem and of Toro's five tests
                             on 100 cells, against the exact solution
    fluxes_*.png             the contact and the shock of Toro's test 5 with
                             each of the eight fluxes, against the exact
                             solution
    second_order_*.png       first and second order (MUSCL, SSP-RK3): the
                             contact and the shock of Sod's problem, the
                             convergence on the density wave, and the density
                             and the pressure of Leblanc's shock tube, against
                             the exact solutions
    implicit_*.png           the theta-method with MUSCL and the HLLC flux:
                             Sod's problem by backward Euler and by the
                             trapezoidal rule at the CFL numbers 2 and 10,
                             against the exact solution, and their errors in
                             time on the density wave against the time step
    blast_waves_*.png        density of the blast waves of Woodward and
                             Colella and of the problem of Shu and Osher on
                             800 cells at first and second order, against the
                             second order on 6400 cells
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

#: The second-order scheme: MUSCL in primitive variables with the van Albada
#: and positivity limiters, the HLLC flux and SSP-RK3; and the first-order one.
SECOND_ORDER = (
    "scheme.reconstruction=muscl",
    "scheme.flux=hllc",
    "time.integrator=ssp_rk3",
    "time.cfl=0.45",
)
FIRST_ORDER = (
    "scheme.reconstruction=constant",
    "scheme.flux=hllc",
    "time.integrator=forward_euler",
)
ORDER_LABELS = ("first order: HLLC, forward Euler", "second order: MUSCL, HLLC, SSP-RK3")

#: The theta-method with MUSCL and the HLLC flux, its Jacobian by differences:
#: Sod's problem on IMPLICIT_CELLS cells at the CFL numbers IMPLICIT_CFLS, and
#: the density wave on WAVE_STEP_CELLS cells to t = WAVE_STEP_TIME with the
#: numbers of steps WAVE_STEPS, against SSP-RK3 with WAVE_REFERENCE_STEPS.
IMPLICIT = ("scheme.reconstruction=muscl", "scheme.flux=hllc", "time.integrator=theta")
THETAS = (1.0, 0.5)
THETA_LABELS = (r"$\theta = 1$, backward Euler", r"$\theta = 1/2$, trapezoidal rule")
IMPLICIT_CELLS = 400
IMPLICIT_CFLS = (2, 10)
WAVE_STEP_CELLS = 100
WAVE_STEP_TIME = 0.25
WAVE_STEPS = (10, 20, 40, 80, 160)
WAVE_REFERENCE_STEPS = 4000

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
REFERENCE_CELLS = 6400
SOD_CELLS = 200
WAVE_CELLS = (25, 50, 100, 200, 400)
LEBLANC_CELLS = 900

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


def exact_profiles(run, x: np.ndarray) -> tuple[np.ndarray, ...]:
    """Exact density, velocity and pressure at the points x and at the final
    time of a run of a Riemann problem."""
    condition = run.configuration["initial_condition"]
    left, right = (State(*condition[side]) for side in ("left", "right"))
    return solution(
        x,
        run.snapshot().time,
        condition["x0"],
        left,
        right,
        run.configuration["physics"]["gamma"],
    )


def exact_density(run, x: np.ndarray) -> np.ndarray:
    """Exact density at the points x and at the final time of a run of a
    Riemann problem."""
    return exact_profiles(run, x)[0]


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


def second_order(sod, waves, leblanc, theme: dict) -> plt.Figure:
    """First and second order: the contact and the shock of Sod's problem, the
    errors of the density wave against the number of cells, and the density
    and the pressure of Leblanc's shock tube, against the exact solutions.
    ``sod`` and ``leblanc`` are pairs of runs (first, second order), ``waves``
    pairs of lists of runs on the meshes of WAVE_CELLS."""
    set_style(theme)
    figure, axes = plt.subplots(2, 2, figsize=(10.0, 7.4), layout="constrained")
    colors = (theme["first"], theme["accent"])

    # Sod's problem near the contact and the shock.
    ax = axes[0, 0]
    window = (0.62, 0.9)
    x = np.linspace(*window, 2001)
    (exact,) = ax.plot(x, exact_density(sod[1], x), color=theme["line"], lw=1.4)
    marks = []
    for run, color, marker in zip(sod, colors, ("o", "s"), strict=True):
        computed = run.solution()
        inside = (computed.x >= window[0]) & (computed.x <= window[1])
        (mark,) = ax.plot(
            computed.x[inside],
            computed.rho[inside],
            ls="none",
            marker=marker,
            ms=3.4,
            mew=0.0,
            color=color,
        )
        marks.append(mark)
    ax.set_xlim(*window)
    ax.set_title(rf"Sod's problem, {SOD_CELLS} cells: contact and shock")
    ax.set_xlabel(r"$x$")
    ax.set_ylabel(r"$\rho(x,t)$")
    grid(ax, theme)

    # The density wave: errors against the number of cells.
    ax = axes[0, 1]
    n = np.array(WAVE_CELLS, dtype=float)
    for runs, color, marker in zip(waves, colors, ("o", "s"), strict=True):
        errors = np.array([r.error("rho") for r in runs])
        ax.loglog(n, errors, marker=marker, ms=4.5, color=color, lw=1.2)
    lowest = min(r.error("rho") for r in waves[1])
    for order, offset in ((1.0, 0.35), (2.0, 0.35)):
        anchor = waves[0 if order == 1.0 else 1][0].error("rho") * offset
        ax.loglog(n, anchor * (n / n[0]) ** -order, color=theme["text"], lw=0.8, ls=(0, (4, 3)))
        ax.text(
            n[-1] * 1.08,
            anchor * (n[-1] / n[0]) ** -order,
            rf"slope $-{order:g}$",
            ha="left",
            va="center",
            fontsize=10,
        )
    ax.set_xlim(n[0] / 1.3, n[-1] * 2.2)
    ax.set_ylim(lowest / 4.0, None)
    ax.set_xticks(n, [f"{k:g}" for k in n])
    ax.minorticks_off()
    ax.set_title(r"Density wave after one period: error of $\rho$ in $L^1$")
    ax.set_xlabel(r"number of cells $N$")
    grid(ax, theme)

    # Leblanc's shock tube, density and pressure on logarithmic axes.
    for ax, k, name, symbol in (
        (axes[1, 0], 0, "density", r"$\rho(x,t)$"),
        (axes[1, 1], 2, "pressure", r"$p(x,t)$"),
    ):
        faces = leblanc[1].faces()
        x = np.linspace(faces[0], faces[-1], 9001)
        ax.semilogy(x, exact_profiles(leblanc[1], x)[k], color=theme["line"], lw=1.4)
        for run, color in zip(leblanc, colors, strict=True):
            computed = run.solution()
            ax.semilogy(computed.x, computed[("rho", "u", "p")[k]], color=color, lw=1.1)
        ax.set_xlim(faces[0], faces[-1])
        ax.set_title(rf"Leblanc's shock tube, {LEBLANC_CELLS} cells: {name}")
        ax.set_xlabel(r"$x$")
        ax.set_ylabel(symbol)
        grid(ax, theme)
    figure.legend(
        [exact, *marks],
        ["exact", *ORDER_LABELS],
        loc="outside lower center",
        ncol=3,
        markerscale=2.0,
    )
    return figure


def implicit(sod, steps, distances, theme: dict) -> plt.Figure:
    """The theta-method: the density of Sod's problem by backward Euler and by
    the trapezoidal rule at the CFL numbers of IMPLICIT_CFLS, against the
    exact solution, and the distances of the density wave to its reference
    against the time step. ``sod`` maps (CFL number, theta) to a run,
    ``distances`` theta to the distances at the time steps ``steps``."""
    set_style(theme)
    figure, axes = plt.subplots(1, 3, figsize=(10.0, 3.6), layout="constrained")
    colors = (theme["first"], theme["accent"])
    first = sod[IMPLICIT_CFLS[0], THETAS[0]]
    faces = first.faces()
    x = np.linspace(faces[0], faces[-1], 4001)
    rho = exact_density(first, x)
    for ax, cfl in zip(axes[:2], IMPLICIT_CFLS, strict=True):
        (exact,) = ax.plot(x, rho, color=theme["line"], lw=1.4)
        curves = []
        for theta, color in zip(THETAS, colors, strict=True):
            computed = sod[cfl, theta].solution()
            curves.append(ax.plot(computed.x, computed.rho, color=color, lw=1.1)[0])
        ax.set_xlim(faces[0], faces[-1])
        ax.set_title(rf"Sod's problem, {IMPLICIT_CELLS} cells, CFL {cfl}")
        ax.set_xlabel(r"$x$")
        ax.set_ylabel(r"$\rho(x,t)$")
        grid(ax, theme)

    ax = axes[2]
    dt = np.asarray(steps, dtype=float)
    for theta, color, marker in zip(THETAS, colors, ("o", "s"), strict=True):
        ax.loglog(dt, distances[theta], marker=marker, ms=4.5, color=color, lw=1.2)
    for theta, order in zip(THETAS, (1.0, 2.0), strict=True):
        anchor = 0.4 * distances[theta][-1]
        ax.loglog(dt, anchor * (dt / dt[-1]) ** order, color=theme["text"], lw=0.8, ls=(0, (4, 3)))
        ax.text(
            dt[0] * 1.12,
            anchor * (dt[0] / dt[-1]) ** order,
            rf"slope ${order:g}$",
            ha="left",
            va="center",
            fontsize=10,
        )
    ax.set_xlim(dt[-1] / 1.3, dt[0] * 3.2)
    # The steps are WAVE_STEP_TIME / m = 1/40, ..., 1/640.
    ax.set_xticks(dt, [rf"$1/{round(1.0 / d)}$" for d in dt])
    ax.minorticks_off()
    ax.set_title(r"Density wave: error in time of $\rho$")
    ax.set_xlabel(r"time step $\Delta t$")
    grid(ax, theme)
    figure.legend(
        [exact, *curves],
        ["exact", *THETA_LABELS],
        loc="outside lower center",
        ncol=3,
    )
    return figure


def blast_waves(triples, theme: dict) -> plt.Figure:
    """Density of the problems without an exact solution at first and second
    order against the second order on a fine mesh."""
    set_style(theme)
    figure, axes = plt.subplots(1, 2, figsize=(10.0, 3.8), layout="constrained")
    titles = ["Blast waves of Woodward and Colella", "Problem of Shu and Osher"]
    for ax, (first, second, reference), title in zip(axes, triples, titles, strict=True):
        fine = reference.solution()
        (line,) = ax.plot(fine.x, fine.rho, color=theme["line"], lw=1.4)
        curves = [
            ax.plot(run.solution().x, run.solution().rho, color=color, lw=1.0)[0]
            for run, color in ((first, theme["first"]), (second, theme["accent"]))
        ]
        faces = first.faces()
        ax.set_xlim(faces[0], faces[-1])
        ax.set_title(title + rf", $t = {first.snapshot().time:g}$")
        ax.set_xlabel(r"$x$")
        ax.set_ylabel(r"$\rho(x,t)$")
        grid(ax, theme)
    figure.legend(
        [line, *curves],
        [
            "second order, " + f"{REFERENCE_CELLS:,}".replace(",", r"\,") + " cells (reference)",
            rf"first order, {PROFILE_CELLS} cells",
            rf"second order, {PROFILE_CELLS} cells",
        ],
        loc="outside lower center",
        ncol=3,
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
        orders = (("first", FIRST_ORDER), ("second", SECOND_ORDER))
        triples = [
            (
                *(
                    sod1d.run(
                        case,
                        work / f"{case}_{name}_{PROFILE_CELLS}",
                        f"mesh.n_cells={PROFILE_CELLS}",
                        *options,
                        exact=False,
                    )
                    for name, options in orders
                ),
                sod1d.run(
                    case,
                    work / f"{case}_second_{REFERENCE_CELLS}",
                    f"mesh.n_cells={REFERENCE_CELLS}",
                    *SECOND_ORDER,
                    exact=False,
                ),
            )
            for case in ("woodward_colella.nml", "shu_osher.nml")
        ]
        sod = [
            sod1d.run(
                "sod.nml", work / f"sod_{name}", f"mesh.n_cells={SOD_CELLS}", *options, exact=False
            )
            for name, options in orders
        ]
        waves = [
            [
                sod1d.run(
                    "density_wave.nml",
                    work / f"density_wave_{name}_{n}",
                    f"mesh.n_cells={n}",
                    *options,
                    exact=False,
                )
                for n in WAVE_CELLS
            ]
            for name, options in orders
        ]
        leblanc = [
            sod1d.run(
                "leblanc.nml",
                work / f"leblanc_{name}",
                f"mesh.n_cells={LEBLANC_CELLS}",
                *options,
                *(("time.cfl=0.9",) if name == "first" else ()),
                exact=False,
            )
            for name, options in orders
        ]
        closed = sod1d.run(
            "sod_closed.nml", work / "closed", flux, "output.n_snapshots=400", exact=False
        )
        implicit_sod = {
            (cfl, theta): sod1d.run(
                "sod.nml",
                work / f"sod_theta_{theta}_{cfl}",
                f"mesh.n_cells={IMPLICIT_CELLS}",
                *IMPLICIT,
                f"time.theta={theta}",
                f"time.cfl={cfl}",
                exact=False,
            )
            for cfl in IMPLICIT_CFLS
            for theta in THETAS
        }
        wave = ("density_wave.nml", f"mesh.n_cells={WAVE_STEP_CELLS}", *IMPLICIT[:2])
        final = f"time.t_final={WAVE_STEP_TIME}"
        reference = sod1d.run(
            wave[0],
            work / "wave_reference",
            *wave[1:],
            "time.integrator=ssp_rk3",
            final,
            f"time.dt={WAVE_STEP_TIME / WAVE_REFERENCE_STEPS!r}",
            exact=False,
        ).solution()
        steps = [WAVE_STEP_TIME / m for m in WAVE_STEPS]
        distances = {}
        for theta in THETAS:
            distances[theta] = []
            for m, dt in zip(WAVE_STEPS, steps, strict=True):
                run = sod1d.run(
                    wave[0],
                    work / f"wave_theta_{theta}_{m}",
                    *wave[1:],
                    IMPLICIT[2],
                    f"time.theta={theta}",
                    final,
                    f"time.dt={dt!r}",
                    exact=False,
                )
                distances[theta].append(
                    float(np.sum(run.widths() * np.abs(run.solution().rho - reference.rho)))
                )
        for name, theme in THEMES.items():
            for stem, figure in (
                ("riemann_problems", riemann_problems(riemann, theme)),
                ("fluxes", fluxes(toro_5, theme)),
                ("second_order", second_order(sod, waves, leblanc, theme)),
                ("implicit", implicit(implicit_sod, steps, distances, theme)),
                ("blast_waves", blast_waves(triples, theme)),
                ("closed_tube", closed_tube(closed, theme)),
            ):
                figure.savefig(args.output / f"{stem}_{name}.png", dpi=170)
                plt.close(figure)
            print(f"wrote the {name} figures to {args.output}")


if __name__ == "__main__":
    main()
