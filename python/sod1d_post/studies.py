"""Studies behind the figures and tables of ``docs/verification``, and the
function that regenerates them.

``regenerate`` runs sod1d on the example cases of ``cases/`` with the
overrides of each study, computes the exact solutions on the same meshes and
at the same times with ``sod1d exact``, and writes the figures (``paper``:
PDF, ``report``: PNG), the tables (LaTeX and Markdown) and a README.md that
shows the report figures and the tables.
"""

from __future__ import annotations

import os
import shutil
import subprocess
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from . import __version__
from .figures import (
    compared_convergence,
    compared_profiles,
    compared_work_precision,
    conservation_history,
    contact_width,
    convergence,
    profiles,
    time_convergence,
    work_precision,
    xt_diagram,
    zoom,
)
from .metrics import (
    discontinuity,
    entropy_error,
    fitted_exponent,
    observed_orders,
    wall_heating,
    wave_windows,
)
from .results import VARIABLES, Run, Solution, read_run, read_solution
from .style import FLUX_NAMES, LIMITER_NAMES, Style, save
from .tables import Column, Table, convergence_table, write_table


class SolverError(RuntimeError):
    """A command of sod1d failed."""


@dataclass(frozen=True)
class Solver:
    """The executable of sod1d and the root of the repository, whose cases/
    folder holds the input files."""

    executable: Path
    root: Path

    def run(
        self,
        case: str,
        folder: Path,
        *overrides: str,
        exact: bool = True,
        allow_failure: bool = False,
    ) -> Run:
        """Runs ``cases/<case>`` with the overrides into ``folder`` and, if
        ``exact``, writes the exact solution there too; returns the run. A run
        that fails raises ``SolverError``, unless ``allow_failure``: then its
        record is returned, without the exact solution."""
        path = str(self.root / "cases" / case)
        target = f"output.folder={folder}"
        try:
            self._call("run", path, *overrides, target, "output.log_every=0")
        except SolverError:
            if not allow_failure or not (folder / "run.json").exists():
                raise
            return read_run(folder)
        if exact:
            self._call("exact", path, *overrides, target)
        return read_run(folder)

    def exact(self, case: str, folder: Path, *overrides: str) -> Solution:
        """Exact cell averages of ``cases/<case>`` with the overrides at the
        final time, written to ``folder`` by ``sod1d exact``."""
        self._call("exact", str(self.root / "cases" / case), *overrides, f"output.folder={folder}")
        return read_solution(sorted(folder.glob("exact_*.csv"))[-1])

    def _call(self, *arguments: str) -> None:
        command = [str(self.executable), *arguments]
        done = subprocess.run(command, capture_output=True, text=True, cwd=self.root)
        if done.returncode != 0:
            raise SolverError(f"{' '.join(command)} failed:\n{done.stderr.strip()}")


def find_solver(root: Path) -> Path:
    """The executable of sod1d: the environment variable SOD1D or, failing
    that, the release build of fpm in ``root`` (built if needed)."""
    if os.environ.get("SOD1D"):
        return Path(os.environ["SOD1D"]).resolve()
    fpm = shutil.which("fpm")
    if fpm is None:
        raise SolverError("set SOD1D to the executable of sod1d, or install fpm")
    done = subprocess.run(
        [fpm, "run", "--profile", "release", "--runner", "echo"],
        capture_output=True,
        text=True,
        cwd=root,
    )
    lines = done.stdout.strip().splitlines()
    if done.returncode != 0 or not lines:
        raise SolverError(f"fpm could not build sod1d:\n{done.stderr.strip()}")
    return (root / lines[-1].strip()).resolve()


@dataclass(frozen=True)
class Resolutions:
    """Meshes and snapshots of the studies."""

    sod: tuple[int, ...]
    density_wave: tuple[int, ...]
    contact_cells: int
    contact_snapshots: int
    xt_snapshots: int
    profile_cells: int
    reference_cells: int
    leblanc: tuple[int, ...]
    implicit_cells: int
    implicit_steps: tuple[int, ...]
    implicit_reference_steps: int


#: The studies of docs/verification, and a quick version for the tests.
FULL = Resolutions(
    (100, 200, 400, 800, 1600),
    (50, 100, 200, 400, 800),
    1600,
    40,
    200,
    800,
    12800,
    (450, 900, 1800, 3600),
    100,
    (10, 20, 40, 80, 160),
    4000,
)
QUICK = Resolutions(
    (50, 100, 200), (25, 50, 100), 200, 8, 20, 200, 800, (225, 450), 50, (10, 20, 40), 1000
)

#: The numerical fluxes, by their names in the input: those that smear the
#: contacts and those that resolve a stationary contact exactly.
SMEARING = ("rusanov", "hll", "steger_warming", "van_leer")
RESOLVING = ("godunov", "roe", "hllc", "ausm_plus")
FLUXES = SMEARING + RESOLVING

#: The slope limiters of MUSCL, by their names in the input, the smooth one
#: first.
LIMITERS = ("van_albada", "minmod", "mc", "superbee", "van_leer")

#: The second-order scheme of the studies: MUSCL in primitive variables with
#: the van Albada limiter and the positivity limiter (the defaults), the HLLC
#: flux and SSP-RK3 under the CFL number 0.45; and the first-order scheme it
#: is compared with: the HLLC flux and forward Euler, under the CFL number of
#: the case unless the study sets one.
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

#: The schemes of the studies of the theta-method, solved by Newton's
#: method: first order with the Rusanov flux, whose Jacobian is analytic, and
#: MUSCL with the HLLC flux, whose Jacobian is computed by differences.
IMPLICIT_FIRST = (
    "scheme.reconstruction=constant",
    "scheme.flux=rusanov",
    "time.integrator=theta",
)
IMPLICIT_SECOND = (
    "scheme.reconstruction=muscl",
    "scheme.flux=hllc",
    "time.integrator=theta",
)


@dataclass
class Section:
    """A section of README.md: a heading, a text, figures and tables."""

    heading: str
    text: str
    figures: list[str]
    tables: list[str]


def regenerate(
    solver: Solver,
    work: Path,
    output: Path,
    language: str = "en",
    kinds: Sequence[str] = ("paper", "report"),
    usetex: bool = True,
    quick: bool = False,
) -> list[Path]:
    """Runs every study and writes its figures and tables to ``output``;
    returns the files written."""
    res = QUICK if quick else FULL
    styles = [Style(kind, language, usetex) for kind in kinds]
    output.mkdir(parents=True, exist_ok=True)
    written: list[Path] = []
    sections: list[Section] = []

    def figure(name: str, make: Callable[[Style], object], title: Callable[[Style], str]):
        for style in styles:
            written.append(save(make(style), output / name, style, title(style)))
        return name

    def table(name: str, value: Table) -> str:
        written.extend(write_table(value, output / name))
        return name

    text = Style(language=language).text

    # Sod's problem on a sequence of meshes.
    sod = [solver.run("sod.nml", work / f"sod_{n}", f"mesh.n_cells={n}") for n in res.sod]
    middle = sod[len(sod) // 2]
    t_final = middle.snapshot().time
    sod_case = text("sod")

    figure(
        "sod_profiles",
        lambda s: profiles(
            [(middle.solution(), s.text("cells", n=middle.n_cells))],
            middle.exact(),
            s,
            every=max(1, middle.n_cells // 100),
        ),
        lambda s: s.text("title_profiles", case=sod_case, t=s.number(t_final)),
    )

    positions = middle.wave_positions(t_final)
    compared = [sod[0], middle, sod[-1]]
    figure(
        "sod_zoom",
        lambda s: zoom(
            [(r.solution(), s.text("cells", n=r.n_cells)) for r in compared],
            sod[-1].exact(),
            [
                (
                    "rho",
                    (positions["contact"] - 0.08, positions["contact"] + 0.08),
                    s.text("contact"),
                ),
                (
                    "rho",
                    (positions["right_shock"] - 0.05, positions["right_shock"] + 0.05),
                    s.text("shock"),
                ),
            ],
            s,
        ),
        lambda s: s.text("title_zoom", case=sod_case, t=s.number(t_final)),
    )

    n_sod = [r.n_cells for r in sod]
    errors = {v: [r.error(v) for r in sod] for v in VARIABLES}
    orders = {v: observed_orders(n_sod, errors[v]) for v in VARIABLES}
    figure(
        "sod_convergence",
        lambda s: convergence(
            [(n_sod, errors[v], s.text(f"{v}_symbol")) for v in VARIABLES], s, (0.5, 1.0)
        ),
        lambda s: s.text("title_convergence", case=sod_case),
    )
    figure(
        "sod_work_precision",
        lambda s: work_precision(
            [([r.cpu_seconds for r in sod], errors["rho"], n_sod, "Rusanov")], s
        ),
        lambda s: s.text("title_work_precision", case=sod_case),
    )
    sections.append(
        Section(
            "Sod's problem",
            f"Sod's problem at t = {t_final:g} with the Rusanov flux and forward Euler "
            f"(CFL 0.8) on {n_sod[0]} to {n_sod[-1]} cells, against the exact cell averages. "
            f"From {n_sod[-2]} to {n_sod[-1]} cells the observed orders in L1 are "
            f"{orders['rho'][-1]:.2f} for the density, {orders['u'][-1]:.2f} for the velocity "
            f"and {orders['p'][-1]:.2f} for the pressure; for a first-order scheme they tend "
            "to 1/2, limited by the contact, and to 1, limited by the shock. The zoom shows "
            "the cell averages as steps on three of the meshes, and the last figure the "
            "error of the density against the processor time of the runs.",
            ["sod_profiles", "sod_zoom", "sod_convergence", "sod_work_precision"],
            [table("sod_convergence", convergence_table(n_sod, errors, orders, language))],
        )
    )

    metrics = _sod_metrics(sod, language)
    shock_widths = [row[2] for row in metrics.rows]
    contact_widths = [row[4] for row in metrics.rows]
    sections.append(
        Section(
            "Discontinuities of Sod's problem",
            f"The shock and the contact at t = {t_final:g}, from the density: the position by "
            "equal areas and its error against the exact position, and the width between "
            "the crossings of 10 % and 90 % of the jump, in cells. The shock keeps a width "
            f"of {min(shock_widths):.1f} to {max(shock_widths):.1f} cells on every mesh, "
            "while the contact, which no characteristic steepens, spreads over "
            f"{contact_widths[0]:.0f} to {contact_widths[-1]:.0f} cells, about N^(1/2). The "
            "table also gives the overshoot of velocity and pressure at the shock, relative "
            "to their jumps, the L1 error of the entropy ln(p / rho^gamma) and the "
            "processor time.",
            [],
            [table("sod_metrics", metrics)],
        )
    )

    # Growth of the width of the contact.
    growth = solver.run(
        "sod.nml",
        work / "sod_contact",
        f"mesh.n_cells={res.contact_cells}",
        f"output.n_snapshots={res.contact_snapshots}",
        exact=False,
    )
    times, widths = _contact_widths(growth)
    exponent = fitted_exponent(times, widths)
    figure(
        "sod_contact_width",
        lambda s: contact_width(times, widths, s),
        lambda s: s.text("title_contact_width", case=sod_case),
    )
    sections.append(
        Section(
            "Growth of the contact width",
            f"Width of the contact of Sod's problem on {res.contact_cells} cells at the "
            "snapshots after a quarter of the final time. The first-order scheme spreads "
            "the contact by numerical diffusion, as a heat equation does, so its width "
            f"grows as t^(1/2); the fitted exponent is {exponent:.3f}.",
            ["sod_contact_width"],
            [],
        )
    )

    # Density wave: order of accuracy on a smooth flow.
    waves = [
        solver.run("density_wave.nml", work / f"density_wave_{n}", f"mesh.n_cells={n}")
        for n in res.density_wave
    ]
    n_wave = [r.n_cells for r in waves]
    wave_errors = {"rho": [r.error("rho") for r in waves]}
    wave_orders = {"rho": observed_orders(n_wave, wave_errors["rho"])}
    figure(
        "density_wave_convergence",
        lambda s: convergence([(n_wave, wave_errors["rho"], s.text("rho_symbol"))], s, (1.0,)),
        lambda s: s.text("title_convergence", case=s.text("density_wave")),
    )
    sections.append(
        Section(
            "Density wave",
            "The smooth density wave after one period on the periodic domain, on "
            f"{n_wave[0]} to {n_wave[-1]} cells: the observed order rises to "
            f"{wave_orders['rho'][-1]:.2f}, the first order of the scheme, and the velocity "
            "and the pressure stay uniform to rounding.",
            ["density_wave_convergence"],
            [
                table(
                    "density_wave_convergence",
                    convergence_table(n_wave, wave_errors, wave_orders, language),
                )
            ],
        )
    )

    # Closed tube: reflections, conservation and wall heating.
    closed = solver.run(
        "sod_closed.nml",
        work / "sod_closed",
        f"output.n_snapshots={res.xt_snapshots}",
        exact=False,
    )
    periodic = solver.run(
        "density_wave.nml",
        work / "density_wave_history",
        f"mesh.n_cells={res.density_wave[len(res.density_wave) // 2]}",
        "output.n_snapshots=50",
        exact=False,
    )
    figure(
        "sod_closed_xt",
        lambda s: xt_diagram(closed, s),
        lambda s: s.text("title_xt", case=s.text("sod_closed")),
    )
    figure(
        "conservation",
        lambda s: conservation_history(
            [(closed, s.text("sod_closed")), (periodic, s.text("density_wave"))], s
        ),
        lambda s: s.text("title_conservation"),
    )
    heating = [
        solver.run(
            "sod_closed.nml",
            work / f"sod_closed_{n}",
            f"mesh.n_cells={n}",
            "time.t_final=0.4",
            "output.n_snapshots=1",
        )
        for n in res.sod
    ]
    largest_defect = max(
        abs(d) for r in (closed, periodic) for s in r.snapshots for d in s.conservation["defect"]
    )
    heating_table = _wall_heating_table(heating, language)
    excess = [row[1] for row in heating_table.rows]
    reflection = heating[0].riemann["reflection"]["time"]
    sections.append(
        Section(
            "Closed tube",
            f"Sod's problem between two walls until t = {closed.snapshot().time:g}: the "
            "density in the x-t plane shows the reflections of the shock and of the "
            "rarefaction at the walls and their interactions. The conservation defect "
            "D(t) = T(t) - T(0) + int (F(x_max) - F(x_min)) dt of mass, momentum and energy "
            f"stays below {largest_defect:.1e} at every snapshot, here and with the periodic "
            "density wave: rounding errors. The table gives the cell next to the right wall "
            f"at t = {heating[0].snapshot().time:g}, after the shock reflected there at "
            f"t = {reflection:.3f}: on the finer meshes it has more internal energy and less "
            "density than the exact reflected state, the wall heating of the reflection, "
            f"with an excess of internal energy of {excess[0]:.2f} % on {res.sod[0]} cells "
            f"and {excess[-1]:.2f} % on {res.sod[-1]} cells.",
            ["sod_closed_xt", "conservation"],
            [table("sod_closed_wall_heating", heating_table)],
        )
    )

    # Problems without an exact solution, against a fine mesh.
    for case, name, key, every in (
        ("woodward_colella.nml", "woodward_colella", "woodward_colella", 2),
        ("shu_osher.nml", "shu_osher", "shu_osher", 2),
    ):
        coarse = solver.run(
            case,
            work / f"{name}_{res.profile_cells}",
            f"mesh.n_cells={res.profile_cells}",
            exact=False,
        )
        fine = solver.run(
            case,
            work / f"{name}_{res.reference_cells}",
            f"mesh.n_cells={res.reference_cells}",
            exact=False,
        )
        reference = fine.solution()
        figure(
            name,
            lambda s, coarse=coarse, reference=reference, fine=fine, every=every: profiles(
                [(coarse.solution(), s.text("cells", n=coarse.n_cells))],
                reference,
                s,
                variables=("rho",),
                every=every,
                exact_label=s.text("reference", n=fine.n_cells),
            ),
            lambda s, coarse=coarse, key=key: s.text(
                "title_profiles", case=s.text(key), t=s.number(coarse.snapshot().time)
            ),
        )
    sections.append(
        Section(
            "Problems without an exact solution",
            f"The blast waves of Woodward and Colella and the problem of Shu and Osher on "
            f"{res.profile_cells} cells, against the same scheme on {res.reference_cells} cells "
            "(the line). The first-order scheme smears the contacts and damps the short "
            "waves behind the shock of Shu and Osher.",
            ["woodward_colella", "shu_osher"],
            [],
        )
    )

    flux_sections, flux_runs, toro = _flux_studies(solver, work, res, sod, figure, table, language)
    sections += flux_sections
    sections += _second_order_studies(
        solver,
        work,
        res,
        flux_runs["hllc"],
        {k: toro[k, "hllc"] for k in range(1, 6)},
        figure,
        table,
        language,
    )
    sections += _implicit_studies(solver, work, res, sod, figure, table, language)

    if "report" in kinds:
        written.append(_write_readme(output, sections, quick))
    return written


def _flux_studies(
    solver: Solver,
    work: Path,
    res: Resolutions,
    rusanov: Sequence[Run],
    figure: Callable,
    table: Callable,
    language: str,
) -> tuple[list[Section], dict[str, list[Run]], dict[tuple[int, str], Run]]:
    """The numerical fluxes on Sod's problem and on Toro's five tests; returns
    the sections, the runs of Sod's problem by flux and those of Toro's tests
    by test and flux."""
    text = Style(language=language).text
    sod_case = text("sod")
    runs = {"rusanov": list(rusanov)}
    for flux in FLUXES:
        if flux != "rusanov":
            runs[flux] = [
                solver.run(
                    "sod.nml",
                    work / f"sod_{flux}_{n}",
                    f"mesh.n_cells={n}",
                    f"scheme.flux={flux}",
                    exact=False,
                )
                for n in res.sod
            ]
    n_sod = list(res.sod)

    def name(flux: str) -> str:
        return FLUX_NAMES[flux][1]

    def groups(s: Style, x: Callable[[str], Sequence[float]]):
        return [
            (s.text(key), [(x(f), [r.error("rho") for r in runs[f]], name(f)) for f in fluxes])
            for key, fluxes in (("smearing_fluxes", SMEARING), ("resolving_fluxes", RESOLVING))
        ]

    figure(
        "fluxes_sod_convergence",
        lambda s: compared_convergence(groups(s, lambda f: n_sod), s),
        lambda s: s.text("title_flux_convergence", case=sod_case),
    )
    figure(
        "fluxes_sod_work_precision",
        lambda s: compared_work_precision(groups(s, lambda f: [r.cpu_seconds for r in runs[f]]), s),
        lambda s: s.text("title_flux_cost", case=sod_case),
    )
    flux_table = _flux_table(runs, language)
    finest = {f: runs[f][-1].error("rho") for f in FLUXES}
    widths = {row[0][1]: row[5] for row in flux_table.rows}
    best, worst = min(finest, key=finest.get), max(finest, key=finest.get)
    smearing_widths = [widths[name(f)] for f in SMEARING]
    resolving_widths = [widths[name(f)] for f in RESOLVING]
    sections = [
        Section(
            "Numerical fluxes on Sod's problem",
            f"Sod's problem at t = {runs['rusanov'][-1].snapshot().time:g} with the eight "
            f"numerical fluxes on {n_sod[0]} to {n_sod[-1]} cells (forward Euler, CFL 0.8). "
            "The left panels hold the fluxes that smear contacts (Rusanov, HLL, "
            "Steger–Warming, van Leer), the right ones those that resolve a stationary "
            "contact exactly (Godunov, Roe, HLLC, AUSM+), on the same axes. On "
            f"{n_sod[-1]} cells the L1 error of the density goes from {finest[best]:.2e} "
            f"({name(best)}) to {finest[worst]:.2e} ({name(worst)}). The contact of Sod's "
            "problem moves, so no first-order flux keeps it sharp; there the second group "
            f"spreads it over {_span(resolving_widths)} cells, the first over "
            f"{_span(smearing_widths)}. The table gives the errors on the finest mesh, the "
            f"observed order of the density from {n_sod[-2]} to {n_sod[-1]} cells, the widths "
            "of the contact and of the shock in cells, and the processor time; the second "
            "figure gives the error against the processor time of every run, from the "
            "coarsest mesh (upper left) to the finest. The times are those of single runs "
            "and vary by some tens of percent from one regeneration to the next.",
            ["fluxes_sod_convergence", "fluxes_sod_work_precision"],
            [table("fluxes_sod", flux_table)],
        )
    ]

    toro = {
        (k, f): solver.run(
            f"toro_{k}.nml",
            work / f"toro_{k}_{f}",
            f"scheme.flux={f}",
            exact=False,
            allow_failure=True,
        )
        for k in range(1, 6)
        for f in FLUXES
    }
    failed = [(k, f) for (k, f), r in toro.items() if not r.completed]
    halved = [
        (k, f, r.metadata["halvings"])
        for (k, f), r in toro.items()
        if r.completed and r.metadata["halvings"] > 0
    ]
    worse = [
        (k, f)
        for (k, f), r in toro.items()
        if r.completed and f != "rusanov" and r.error("rho") > toro[k, "rusanov"].error("rho")
    ]
    fifth = {f: toro[5, f].error("rho") for f in FLUXES if toro[5, f].completed}

    no_fix = solver.run(
        "toro_1.nml",
        work / "toro_1_roe_no_fix",
        "scheme.flux=roe",
        "scheme.entropy_fix=0",
        exact=False,
    )
    exact_1 = solver.exact("toro_1.nml", work / "toro_1_exact", "mesh.n_cells=2000")
    exact_5 = solver.exact("toro_5.nml", work / "toro_5_exact", "mesh.n_cells=2000")
    fix = toro[1, "roe"].configuration["scheme"]["entropy_fix"]
    t_1 = toro[1, "roe"].snapshot().time
    t_5 = toro[5, "hll"].snapshot().time
    figure(
        "toro_1_entropy_fix",
        lambda s: zoom(
            [
                (no_fix.solution(), s.text("no_entropy_fix")),
                (toro[1, "roe"].solution(), s.text("entropy_fix", delta=f"${s.number(fix)}$")),
            ],
            exact_1,
            [
                ("rho", (0.15, 0.45), s.text("sonic_density")),
                ("u", (0.15, 0.45), s.text("sonic_velocity")),
            ],
            s,
            legend="below",
        ),
        lambda s: s.text("title_entropy_fix", case=s.text("toro_test", k=1)),
    )
    figure(
        "toro_5_contact",
        lambda s: zoom(
            [(toro[5, "hll"].solution(), name("hll")), (toro[5, "hllc"].solution(), name("hllc"))],
            exact_5,
            [("rho", (0.7, 0.9), s.text("contact_and_shock"))],
            s,
        ),
        lambda s: s.text("title_stationary_contact", case=s.text("toro_test", k=5)),
    )

    failures = "; ".join(
        f"the {name(f)} flux stops in test {k} at step {toro[k, f].metadata['steps'] + 1} "
        f"(t = {toro[k, f].metadata['time']:.2e}), with a density or a pressure that is "
        "not positive even with the step halved 20 times"
        for k, f in failed
    )
    halvings = ", ".join(f"{name(f)} in test {k} ({h} times)" for k, f, h in halved)
    resolving_5 = [fifth[f] for f in RESOLVING if f in fifth]
    smearing_5 = [fifth[f] for f in SMEARING if f in fifth]
    sections.append(
        Section(
            "Toro's tests",
            "Toro's five Riemann problems with every flux, on 100 cells with CFL 0.9 as in "
            "his book (cases/toro_1.nml to toro_5.nml): the L1 error of the density at the "
            "final time. Test 1 has a sonic point in the rarefaction, test 2 two "
            "rarefactions with nearly vacuum between them, tests 3 and 4 strong shocks and "
            "test 5 a nearly stationary contact. "
            + (
                f"Failures: {failures} (Einfeldt et al. showed that linearized fluxes such as "
                "Roe's cannot keep such states positive). "
                if failed
                else ""
            )
            + (f"Halved steps: {halvings}; the other runs halve none. " if halved else "")
            + (
                "Every flux is at least as accurate as Rusanov's in every test. "
                if not worse
                else ""
            )
            + f"In test 5 the fluxes that resolve a stationary contact have errors from "
            f"{min(resolving_5):.3f} to {max(resolving_5):.3f}, the others from "
            f"{min(smearing_5):.3f} to {max(smearing_5):.3f}. The first figure shows the "
            "expansion shock that the Roe flux forms at the sonic point of test 1 without "
            f"the entropy fix, at t = {t_1:g}, and the fix with its default parameter; the "
            f"second, the contact of test 5 at t = {t_5:g} with the HLL flux, which smears "
            "it, and with HLLC, which keeps it within a few cells. The exact solutions are "
            "the cell averages on 2000 cells.",
            ["toro_1_entropy_fix", "toro_5_contact"],
            [table("toro_errors", _toro_table(toro, language))],
        )
    )
    return sections, runs, toro


def _second_order_studies(
    solver: Solver,
    work: Path,
    res: Resolutions,
    first_sod: Sequence[Run],
    first_toro: dict[int, Run],
    figure: Callable,
    table: Callable,
    language: str,
) -> list[Section]:
    """MUSCL with SSP-RK3 against the first-order scheme with the same flux:
    the density wave, Sod's problem (also with every limiter), Leblanc's shock
    tube, Toro's tests and the problems without an exact solution.
    ``first_sod`` are the runs of Sod's problem with the HLLC flux on the
    meshes of the studies, ``first_toro`` those of Toro's tests."""
    text = Style(language=language).text
    pt = language == "pt"
    sections: list[Section] = []

    def run(case: str, name: str, n: int, *overrides: str, **options) -> Run:
        return solver.run(case, work / name, f"mesh.n_cells={n}", *overrides, **options)

    # The density wave: the order on a smooth flow.
    n_wave = list(res.density_wave)
    first_wave = [
        run("density_wave.nml", f"density_wave_first_{n}", n, *FIRST_ORDER, exact=False)
        for n in n_wave
    ]
    limited = {
        limiter: [
            run(
                "density_wave.nml",
                f"density_wave_{limiter}_{n}",
                n,
                *SECOND_ORDER,
                f"scheme.limiter={limiter}",
                exact=False,
            )
            for n in n_wave
        ]
        for limiter in LIMITERS
    }
    # Prescribed steps for the differentiable mode: CFL about 0.29.
    smooth = [
        run(
            "density_wave.nml",
            f"density_wave_differentiable_{n}",
            n,
            *SECOND_ORDER,
            "scheme.mode=differentiable",
            "scheme.smoothing=1e-3",
            f"time.dt={0.125 / n!r}",
            exact=False,
        )
        for n in n_wave
    ]
    wave_series = {"first": first_wave, **limited, "differentiable": smooth}
    wave_errors = {k: [r.error("rho") for r in v] for k, v in wave_series.items()}
    wave_orders = {k: observed_orders(n_wave, e)[-1] for k, e in wave_errors.items()}
    figure(
        "second_order_density_wave",
        lambda s: convergence(
            [
                (n_wave, wave_errors["first"], s.text("first_order")),
                (n_wave, wave_errors["van_albada"], s.text("second_order")),
            ],
            s,
            (1.0, 2.0),
        ),
        lambda s: s.text("title_orders_convergence", case=s.text("density_wave")),
    )
    rows = [
        ((r"primeira ordem", "primeira ordem") if pt else ("first order", "first order"), "first")
    ]
    rows += [(LIMITER_NAMES[k], k) for k in LIMITERS]
    smooth_name = "van Albada, modo diferenciável" if pt else "van Albada, differentiable mode"
    rows.append(((smooth_name, smooth_name), "differentiable"))
    wave_table = Table(
        [
            Column("esquema" if pt else "scheme", "esquema" if pt else "scheme", "text"),
            Column(r"$\|e_\rho\|_1$", "‖e_ρ‖₁", "sci"),
            Column(
                r"ordem de $\rho$" if pt else r"order of $\rho$",
                "ordem de ρ" if pt else "order of ρ",
                "fixed2",
            ),
        ],
        decimal_comma=pt,
    )
    for name, key in rows:
        wave_table.add_row([name, wave_errors[key][-1], wave_orders[key]])
    classic = {k: wave_orders[k] for k in LIMITERS}
    low, high = min(classic, key=classic.get), max(classic, key=classic.get)
    change = abs(wave_errors["differentiable"][-1] / wave_errors["van_albada"][-1] - 1.0)
    sections.append(
        Section(
            "Second order on a smooth flow",
            "The density wave after one period with MUSCL (primitive variables, HLLC flux, "
            "SSP-RK3, CFL 0.45, the van Albada limiter unless named) and with the first-order "
            f"scheme (HLLC flux, forward Euler, CFL 0.8), on {n_wave[0]} to {n_wave[-1]} "
            f"cells. From {n_wave[-2]} to {n_wave[-1]} cells the observed order of the density "
            f"in L1 is {wave_orders['van_albada']:.2f} at second order and "
            f"{wave_orders['first']:.2f} at first order, and on {n_wave[-1]} cells the error "
            f"is {wave_errors['first'][-1] / wave_errors['van_albada'][-1]:.0f} times smaller. "
            "The table gives the error on the finest mesh and the order with each limiter: "
            f"from {classic[low]:.2f} ({LIMITER_NAMES[low][1]}) to {classic[high]:.2f} "
            f"({LIMITER_NAMES[high][1]}); the classic limiters set the slope to zero at the "
            "extrema of the wave, while the smooth van Albada limiter keeps nearly the mean "
            "slope there. In the differentiable mode (smoothing 1e-3, prescribed steps with "
            f"CFL about 0.29) the error on the finest mesh changes by {change:.1e} relative.",
            ["second_order_density_wave"],
            [table("second_order_density_wave", wave_table)],
        )
    )

    # Sod's problem: first and second order, and the variants of MUSCL.
    n_sod = list(res.sod)
    second_sod = [run("sod.nml", f"sod_second_{n}", n, *SECOND_ORDER) for n in n_sod]
    errors = {v: [r.error(v) for r in second_sod] for v in VARIABLES}
    orders = {v: observed_orders(n_sod, errors[v]) for v in VARIABLES}
    first_errors = [r.error("rho") for r in first_sod]
    middle = len(n_sod) // 2
    t_final = second_sod[-1].snapshot().time
    sod_case = text("sod")
    positions = second_sod[-1].wave_positions(t_final)
    figure(
        "second_order_sod_zoom",
        lambda s: zoom(
            [
                (first_sod[middle].solution(), s.text("first_order")),
                (second_sod[middle].solution(), s.text("second_order")),
            ],
            second_sod[-1].exact(),
            [
                (
                    "rho",
                    (positions["contact"] - 0.06, positions["contact"] + 0.06),
                    s.text("contact"),
                ),
                (
                    "rho",
                    (positions["right_shock"] - 0.04, positions["right_shock"] + 0.04),
                    s.text("shock"),
                ),
            ],
            s,
            legend="below",
        ),
        lambda s: (
            s.text("title_orders", case=sod_case, t=s.number(t_final))
            + ", "
            + s.text("cells", n=n_sod[middle])
        ),
    )
    figure(
        "second_order_sod_convergence",
        lambda s: convergence(
            [
                (n_sod, first_errors, s.text("first_order")),
                (n_sod, errors["rho"], s.text("second_order")),
            ],
            s,
            (0.5, 1.0),
        ),
        lambda s: s.text("title_orders_convergence", case=sod_case),
    )
    figure(
        "second_order_sod_work_precision",
        lambda s: work_precision(
            [
                ([r.cpu_seconds for r in first_sod], first_errors, n_sod, s.text("first_order")),
                (
                    [r.cpu_seconds for r in second_sod],
                    errors["rho"],
                    n_sod,
                    s.text("second_order"),
                ),
            ],
            s,
        ),
        lambda s: s.text("title_orders_cost", case=sod_case),
    )
    variants: dict[tuple[str, str], list[Run]] = {}
    finest = n_sod[-2:]
    for limiter in LIMITERS:
        variants[LIMITER_NAMES[limiter]] = (
            second_sod[-2:]
            if limiter == "van_albada"
            else [
                run(
                    "sod.nml",
                    f"sod_{limiter}_{n}",
                    n,
                    *SECOND_ORDER,
                    f"scheme.limiter={limiter}",
                    exact=False,
                )
                for n in finest
            ]
        )
    for variables, english, portuguese in (
        (
            "conservative",
            "van Albada, conservative variables",
            "van Albada, variáveis conservativas",
        ),
        (
            "characteristic",
            "van Albada, characteristic variables",
            "van Albada, variáveis características",
        ),
    ):
        name = portuguese if pt else english
        variants[(name, name)] = [
            run(
                "sod.nml",
                f"sod_{variables}_{n}",
                n,
                *SECOND_ORDER,
                f"scheme.variables={variables}",
                exact=False,
            )
            for n in finest
        ]
    variants_table = _variants_table(variants, "MUSCL", language)
    # Columns of a row: name, errors of rho, u and p, order, widths of the
    # contact and of the shock, processor time.
    contact_of = {row[0][1]: row[5] for row in variants_table.rows}
    velocity_of = {row[0][1]: row[2] for row in variants_table.rows}
    limiter_widths = {k: contact_of[LIMITER_NAMES[k][1]] for k in LIMITERS}
    sharpest = min(limiter_widths, key=limiter_widths.get)
    widest = max(limiter_widths, key=limiter_widths.get)
    names = [row[0][1] for row in variants_table.rows]
    conservative_u = velocity_of[names[-2]] / velocity_of[LIMITER_NAMES["van_albada"][1]]
    characteristic_u = velocity_of[names[-1]] / velocity_of[LIMITER_NAMES["van_albada"][1]]
    first_shock, first_contact = _sod_discontinuities(first_sod[-1])
    second_shock, second_contact = _sod_discontinuities(second_sod[-1])
    # The coarsest mesh on which the second order is at least as accurate as
    # the first order on the finest mesh.
    matching = next((k for k, e in enumerate(errors["rho"]) if e <= first_errors[-1]), None)
    cost = (
        f"MUSCL reaches the error of the first-order scheme on {n_sod[-1]} cells already on "
        f"{n_sod[matching]} cells, in {second_sod[matching].cpu_seconds:.2g} s of processor "
        f"time against {first_sod[-1].cpu_seconds:.2g} s. "
        if matching is not None
        else ""
    )
    sections.append(
        Section(
            "Second order on Sod's problem",
            f"Sod's problem at t = {t_final:g} with MUSCL and with the first-order scheme, both "
            f"with the HLLC flux, on {n_sod[0]} to {n_sod[-1]} cells. On {n_sod[-1]} cells the "
            "L1 error of the density is "
            f"{first_errors[-1] / errors['rho'][-1]:.1f} times smaller at second order; the "
            f"contact spreads over {second_contact.width_cells:.1f} cells instead of "
            f"{first_contact.width_cells:.1f}, and the shock over "
            f"{second_shock.width_cells:.1f} instead of {first_shock.width_cells:.1f}. From "
            f"{n_sod[-2]} to {n_sod[-1]} cells the observed orders are "
            f"{orders['rho'][-1]:.2f} for the density, {orders['u'][-1]:.2f} for the velocity "
            f"and {orders['p'][-1]:.2f} for the pressure: the discontinuities keep them near 1 "
            "and below, at either order, but the constants are much smaller. "
            + cost
            + "The second table gives MUSCL with each limiter and with the other variables "
            f"on the finest mesh: the contact spreads over {limiter_widths[sharpest]:.1f} cells "
            f"with the {LIMITER_NAMES[sharpest][1]} limiter and over "
            f"{limiter_widths[widest]:.1f} with {LIMITER_NAMES[widest][1]}; with the van "
            "Albada limiter, the reconstruction of the conservative variables gives "
            f"{conservative_u:.2f} times the error of the velocity of the primitive variables, "
            f"and that of the characteristic variables {characteristic_u:.2f} times.",
            [
                "second_order_sod_zoom",
                "second_order_sod_convergence",
                "second_order_sod_work_precision",
            ],
            [
                table(
                    "second_order_sod_convergence",
                    convergence_table(n_sod, errors, orders, language),
                ),
                table("second_order_sod_variants", variants_table),
            ],
        )
    )

    # Leblanc's shock tube: positivity near vacuum.
    n_leblanc = list(res.leblanc)
    shown = n_leblanc[1]
    second_lb = [
        run("leblanc.nml", f"leblanc_second_{n}", n, *SECOND_ORDER, exact=n == shown)
        for n in n_leblanc
    ]
    first_lb = [
        run("leblanc.nml", f"leblanc_first_{n}", n, *FIRST_ORDER, "time.cfl=0.9", exact=False)
        for n in n_leblanc
    ]
    shown_second = second_lb[1]
    t_leblanc = shown_second.snapshot().time
    figure(
        "leblanc",
        lambda s: profiles(
            [
                (first_lb[1].solution(), s.text("first_order")),
                (shown_second.solution(), s.text("second_order")),
            ],
            shown_second.exact(),
            s,
            log=("rho", "p"),
            legend="below",
        ),
        lambda s: (
            s.text("title_profiles", case=s.text("leblanc"), t=s.number(t_leblanc))
            + ", "
            + s.text("cells", n=shown)
        ),
    )
    lb_first = [r.error("rho") for r in first_lb]
    lb_second = [r.error("rho") for r in second_lb]
    lb_table = Table(
        [
            Column("$N$", "N", "int"),
            Column(
                r"$\|e_\rho\|_1$, " + ("primeira ordem" if pt else "first order"),
                "‖e_ρ‖₁, " + ("primeira ordem" if pt else "first order"),
                "sci",
            ),
            Column("ordem" if pt else "order", "ordem" if pt else "order", "fixed2"),
            Column(
                r"$\|e_\rho\|_1$, " + ("segunda ordem" if pt else "second order"),
                "‖e_ρ‖₁, " + ("segunda ordem" if pt else "second order"),
                "sci",
            ),
            Column("ordem" if pt else "order", "ordem" if pt else "order", "fixed2"),
        ],
        decimal_comma=pt,
    )
    first_orders = observed_orders(n_leblanc, lb_first)
    second_orders = observed_orders(n_leblanc, lb_second)
    for k, n in enumerate(n_leblanc):
        lb_table.add_row(
            [
                n,
                lb_first[k],
                None if k == 0 else first_orders[k - 1],
                lb_second[k],
                None if k == 0 else second_orders[k - 1],
            ]
        )
    waves = shown_second.riemann
    halvings = sum(r.metadata["halvings"] for r in second_lb)
    smallest = min(r.metadata["positivity"]["smallest_pressure"] for r in second_lb)
    sections.append(
        Section(
            "Leblanc's shock tube",
            "Leblanc's shock tube (cases/leblanc.nml, as in Guermond et al., 2018): a "
            "monatomic gas, gamma = 5/3, on [0, 9] with the jump at x = 3 and the density and "
            "pressure ratios 1e3 and 1e9, at t = "
            f"{t_leblanc:g}. The rarefaction leaves a gas of pressure "
            f"{waves['star']['pressure']:.3g} and density "
            f"{waves['star']['density_left']:.3g} against the contact, which moves at "
            f"{waves['contact_speed']:.3g} into a gas of density "
            f"{waves['star']['density_right']:.3g}, and the shock runs into the nearly empty "
            "right state. The figure gives density and pressure on logarithmic axes, the "
            "first-order scheme with CFL 0.9. With the positivity limiter the second-order "
            f"runs on {n_leblanc[0]} to {n_leblanc[-1]} cells "
            + ("halve no step" if halvings == 0 else f"halve {halvings} steps")
            + f", and the smallest pressure of any run is {smallest:.3g}. From "
            f"{n_leblanc[-2]} to {n_leblanc[-1]} cells the observed order of the density in L1 "
            f"is {first_orders[-1]:.2f} at first order and {second_orders[-1]:.2f} at second "
            "order, limited by the discontinuities, and MUSCL divides the error by "
            f"{min(a / b for a, b in zip(lb_first, lb_second, strict=True)):.1f} to "
            f"{max(a / b for a, b in zip(lb_first, lb_second, strict=True)):.1f}.",
            ["leblanc"],
            [table("leblanc_convergence", lb_table)],
        )
    )

    # The positivity limiter: every reconstruction on Leblanc's problem and on
    # Toro's test 2, with and without it.
    outcomes: dict[tuple[str, str, str, bool], Run] = {}
    for variables in ("primitive", "conservative", "characteristic"):
        for limiter in LIMITERS:
            for positivity in (True, False):
                for case, n in (("leblanc", shown), ("toro_2", 100)):
                    outcomes[variables, limiter, case, positivity] = run(
                        f"{case}.nml",
                        f"{case}_{variables}_{limiter}_{positivity}",
                        n,
                        *SECOND_ORDER,
                        f"scheme.variables={variables}",
                        f"scheme.limiter={limiter}",
                        f"scheme.positivity={'true' if positivity else 'false'}",
                        exact=False,
                        allow_failure=True,
                    )
    sections.append(_positivity_section(outcomes, shown, table, language))

    # Toro's tests at second order.
    second_toro = {
        k: solver.run(
            f"toro_{k}.nml",
            work / f"toro_{k}_second",
            *SECOND_ORDER,
            exact=False,
            allow_failure=True,
        )
        for k in range(1, 6)
    }
    test_word = "teste" if pt else "test"
    toro_table = Table(
        [
            Column(test_word, test_word, "int"),
            Column(
                r"$\|e_\rho\|_1$, " + ("primeira ordem" if pt else "first order"),
                "‖e_ρ‖₁, " + ("primeira ordem" if pt else "first order"),
                "sci",
            ),
            Column(
                r"$\|e_\rho\|_1$, " + ("segunda ordem" if pt else "second order"),
                "‖e_ρ‖₁, " + ("segunda ordem" if pt else "second order"),
                "sci",
            ),
            Column("razão" if pt else "ratio", "razão" if pt else "ratio", "fixed2"),
        ],
        decimal_comma=pt,
    )
    ratios = {}
    for k in range(1, 6):
        first, second = first_toro[k], second_toro[k]
        if first.completed and second.completed:
            ratios[k] = first.error("rho") / second.error("rho")
        toro_table.add_row(
            [
                k,
                first.error("rho") if first.completed else None,
                second.error("rho") if second.completed else None,
                ratios.get(k),
            ]
        )
    toro_halvings = sum(r.metadata["halvings"] for r in second_toro.values() if r.completed)
    toro_failed = [k for k, r in second_toro.items() if not r.completed]
    best, worst = max(ratios, key=ratios.get), min(ratios, key=ratios.get)
    sections.append(
        Section(
            "Toro's tests at second order",
            "Toro's five tests on 100 cells with MUSCL (CFL 0.45) and with the first-order "
            "scheme (CFL 0.9), both with the HLLC flux: the L1 error of the density at the "
            "final time and the ratio of the two. "
            + (
                "Every run ends"
                if not toro_failed
                else "The runs of tests " + ", ".join(map(str, toro_failed)) + " fail"
            )
            + (
                ", without halved steps. "
                if toro_halvings == 0
                else f", with {toro_halvings} halved steps. "
            )
            + f"The second order divides the error by {ratios[best]:.1f} in test {best} and "
            f"by {ratios[worst]:.1f} in test {worst}"
            + (
                ", whose contact at rest the HLLC flux keeps sharp already at first order."
                if worst == 5
                else "."
            ),
            [],
            [table("toro_second_order", toro_table)],
        )
    )

    # Problems without an exact solution, against MUSCL on a fine mesh.
    fine_cells = res.reference_cells // 2
    for case, name in (
        ("woodward_colella.nml", "woodward_colella"),
        ("shu_osher.nml", "shu_osher"),
    ):
        coarse_first = run(
            case, f"{name}_first_{res.profile_cells}", res.profile_cells, *FIRST_ORDER, exact=False
        )
        coarse_second = run(
            case,
            f"{name}_second_{res.profile_cells}",
            res.profile_cells,
            *SECOND_ORDER,
            exact=False,
        )
        fine = run(case, f"{name}_second_{fine_cells}", fine_cells, *SECOND_ORDER, exact=False)
        figure(
            f"second_order_{name}",
            lambda s, coarse_first=coarse_first, coarse_second=coarse_second, fine=fine: profiles(
                [
                    (coarse_first.solution(), s.text("first_order")),
                    (coarse_second.solution(), s.text("second_order")),
                ],
                fine.solution(),
                s,
                variables=("rho",),
                exact_label=s.text("reference_second_order", n=fine.n_cells),
            ),
            lambda s, coarse=coarse_second, name=name: (
                s.text("title_orders", case=s.text(name), t=s.number(coarse.snapshot().time))
                + ", "
                + s.text("cells", n=coarse.n_cells)
            ),
        )
    sections.append(
        Section(
            "Problems without an exact solution, at second order",
            f"The blast waves of Woodward and Colella and the problem of Shu and Osher on "
            f"{res.profile_cells} cells with MUSCL and with the first-order scheme, both with "
            f"the HLLC flux, against MUSCL on {fine_cells} cells (the dark line). The second "
            "order keeps the peaks of the blast waves and most of the short waves behind the "
            "shock of Shu and Osher, which the first order damps.",
            ["second_order_woodward_colella", "second_order_shu_osher"],
            [],
        )
    )
    return sections


def _implicit_studies(
    solver: Solver,
    work: Path,
    res: Resolutions,
    explicit_sod: Sequence[Run],
    figure: Callable,
    table: Callable,
    language: str,
) -> list[Section]:
    """The theta-method solved by Newton's method: its order in time on the
    density wave, backward Euler at large CFL numbers on Sod's problem, the
    trapezoidal rule against backward Euler with MUSCL, and the cost against
    the explicit integrators. ``explicit_sod`` are the runs of Sod's problem
    with the Rusanov flux and forward Euler (CFL 0.8) on the meshes of the
    studies."""
    text = Style(language=language).text
    pt = language == "pt"
    sections: list[Section] = []
    sod_case = text("sod")
    theta_names = {1.0: "1", 0.5: "1/2"}

    def run(case: str, name: str, n: int, *overrides: str, **options) -> Run:
        return solver.run(case, work / name, f"mesh.n_cells={n}", *overrides, **options)

    # The order in time on the density wave, against SSP-RK3 with small steps
    # on the same mesh, so that only the error in time remains.
    n_wave = res.implicit_cells
    t_wave = 0.25
    m_steps = list(res.implicit_steps)
    steps = [t_wave / m for m in m_steps]
    schemes = {"first": IMPLICIT_FIRST, "second": IMPLICIT_SECOND}
    distances: dict[tuple[str, float], list[float]] = {}
    largest_cfl: list[float] = []
    for key, scheme in schemes.items():
        reference = run(
            "density_wave.nml",
            f"implicit_wave_{key}_reference",
            n_wave,
            *scheme,
            "time.integrator=ssp_rk3",
            f"time.t_final={t_wave}",
            f"time.dt={t_wave / res.implicit_reference_steps!r}",
            exact=False,
        ).solution()
        for theta in (1.0, 0.5):
            runs = [
                run(
                    "density_wave.nml",
                    f"implicit_wave_{key}_{theta}_{m}",
                    n_wave,
                    *scheme,
                    f"time.theta={theta}",
                    f"time.t_final={t_wave}",
                    f"time.dt={dt!r}",
                    exact=False,
                )
                for m, dt in zip(m_steps, steps, strict=True)
            ]
            distances[key, theta] = [_distance(r, reference) for r in runs]
            if not largest_cfl:
                largest_cfl = [float(r.metadata["largest_cfl"]) for r in runs]
    orders = {k: observed_orders(m_steps, d) for k, d in distances.items()}
    figure(
        "implicit_time_order",
        lambda s: time_convergence(
            [
                (
                    s.text(f"implicit_{key}_order"),
                    [
                        (steps, distances[key, theta], s.text("theta", theta=theta_names[theta]))
                        for theta in (1.0, 0.5)
                    ],
                )
                for key in schemes
            ],
            s,
        ),
        lambda s: s.text("title_time_order", case=s.text("density_wave")),
    )
    order_word = "ordem" if pt else "order"
    time_tables = []
    for key in schemes:
        time_table = Table(
            [
                Column(r"$\Delta t$", "Δt", "sci"),
                Column("CFL", "CFL", "fixed2"),
                Column(r"$\|d_\rho\|_1$, $\theta = 1$", "‖d_ρ‖₁, θ = 1", "sci"),
                Column(order_word, order_word, "fixed2"),
                Column(r"$\|d_\rho\|_1$, $\theta = 1/2$", "‖d_ρ‖₁, θ = 1/2", "sci"),
                Column(order_word, order_word, "fixed2"),
            ],
            decimal_comma=pt,
        )
        for k, dt in enumerate(steps):
            time_table.add_row(
                [
                    dt,
                    largest_cfl[k],
                    distances[key, 1.0][k],
                    None if k == 0 else orders[key, 1.0][k - 1],
                    distances[key, 0.5][k],
                    None if k == 0 else orders[key, 0.5][k - 1],
                ]
            )
        time_tables.append(table(f"implicit_time_order_{key}", time_table))
    sections.append(
        Section(
            "Order in time of the θ-method",
            "The θ-method, Q^(n+1) = Q^n + Δt [θ L(Q^(n+1)) + (1 - θ) L(Q^n)], "
            "solved by Newton's method to the scaled residual 1e-10: backward Euler for "
            "θ = 1 and the trapezoidal rule for θ = 1/2. The density wave on "
            f"{n_wave} cells to t = {t_wave:g} with {m_steps[0]} to {m_steps[-1]} prescribed "
            f"steps (largest CFL numbers {largest_cfl[0]:.1f} to {largest_cfl[-1]:.2f}), at "
            "first order with the Rusanov flux and the analytic Jacobian and with MUSCL, the "
            "HLLC flux and the Jacobian by differences. The distance in L1 of the density to "
            f"SSP-RK3 with {res.implicit_reference_steps} steps on the same mesh leaves only "
            "the error in time. With the most steps the observed orders are "
            f"{orders['first', 1.0][-1]:.2f} and {orders['second', 1.0][-1]:.2f} for backward "
            f"Euler and {orders['first', 0.5][-1]:.2f} and {orders['second', 0.5][-1]:.2f} for "
            "the trapezoidal rule, which is "
            f"{distances['first', 1.0][-1] / distances['first', 0.5][-1]:.0f} times more "
            "accurate there at first order. Both stay stable at the CFL number "
            f"{largest_cfl[0]:.1f}, above the limits of the explicit integrators (1 at first "
            "order and 0.5 with MUSCL).",
            ["implicit_time_order"],
            time_tables,
        )
    )

    # Sod's problem with backward Euler at large CFL numbers.
    middle = len(explicit_sod) // 2
    explicit = explicit_sod[middle]
    n_sod = explicit.n_cells
    cfls = (1, 2, 5, 10, 20)
    large = {
        cfl: run("sod.nml", f"implicit_sod_{cfl}", n_sod, *IMPLICIT_FIRST, f"time.cfl={cfl}")
        for cfl in cfls
    }
    t_final = explicit.snapshot().time
    shown = (1, 5, 20)
    figure(
        "implicit_sod_profiles",
        lambda s: profiles(
            [(large[c].solution(), s.text("backward_euler_cfl", cfl=c)) for c in shown],
            explicit.exact(),
            s,
            legend="below",
        ),
        lambda s: (
            s.text("title_large_steps", case=sod_case, t=s.number(t_final))
            + ", "
            + s.text("cells", n=n_sod)
        ),
    )
    steps_table = _implicit_table(
        [(("Euler explícito, CFL 0,8" if pt else "forward Euler, CFL 0.8"), explicit)]
        + [
            ((f"Euler implícito, CFL {c}" if pt else f"backward Euler, CFL {c}"), large[c])
            for c in cfls
        ],
        language,
    )
    defect = max(
        abs(d) for r in large.values() for snap in r.snapshots for d in snap.conservation["defect"]
    )
    per_step = [large[c].newton_iterations[0] / large[c].steps for c in cfls]
    most = max(large[c].newton_iterations[1] for c in cfls)
    halved = sum(large[c].metadata["halvings"] for c in cfls)
    monotone = all(_monotone(large[c].solution().rho) for c in cfls)
    sections.append(
        Section(
            "Backward Euler at large steps",
            f"Sod's problem on {n_sod} cells to t = {t_final:g} by backward Euler with the "
            f"Rusanov flux and the analytic Jacobian at the CFL numbers {cfls[0]} to "
            f"{cfls[-1]}, and by forward Euler at CFL 0.8. Every run "
            + ("ends without halved steps" if halved == 0 else f"ends, with {halved} halved steps")
            + f", with positive density and pressure and a conservation defect below "
            f"{defect:.1e}: the step in conservation form, Q^(n+1) = Q* - R(Q*), keeps the "
            "conservation at rounding whatever the Newton residual. Newton's method takes "
            f"{min(per_step):.1f} to {max(per_step):.1f} iterations per step on average and at "
            f"most {most}. The large steps cost accuracy: the error of the density grows from "
            f"{large[cfls[0]].error('rho'):.2e} at CFL {cfls[0]} to "
            f"{large[cfls[-1]].error('rho'):.2e} at CFL {cfls[-1]} (forward Euler: "
            f"{explicit.error('rho'):.2e}), since the waves move {cfls[-1]} cells per step "
            "and the first-order error in time adds to the error in space; the figure shows "
            "the rarefaction and the shock smeared further as the CFL number grows"
            + (", with the density monotone at every CFL number." if monotone else "."),
            ["implicit_sod_profiles"],
            [table("implicit_sod_steps", steps_table)],
        )
    )

    # The trapezoidal rule and backward Euler with MUSCL at large steps.
    theta_cfls = (2, 5, 10)
    pair = {
        (cfl, theta): run(
            "sod.nml",
            f"implicit_sod_muscl_{theta}_{cfl}",
            n_sod,
            *IMPLICIT_SECOND,
            f"time.theta={theta}",
            f"time.cfl={cfl}",
            exact=cfl == theta_cfls[0] and theta == 1.0,
        )
        for cfl in theta_cfls
        for theta in (1.0, 0.5)
    }
    exact = pair[theta_cfls[0], 1.0].exact()
    figure(
        "implicit_theta_profiles",
        lambda s: compared_profiles(
            [
                (
                    s.text("cfl", cfl=c),
                    [
                        (pair[c, theta].solution(), s.text("theta", theta=theta_names[theta]))
                        for theta in (1.0, 0.5)
                    ],
                )
                for c in theta_cfls
            ],
            exact,
            s,
        ),
        lambda s: (
            s.text("title_theta_profiles", case=sod_case, t=s.number(t_final))
            + ", "
            + s.text("cells", n=n_sod)
        ),
    )
    exact_variation = _total_variation(exact.rho)
    theta_table = _implicit_table(
        [
            (
                (
                    f"$\\theta = {theta_names[theta]}$, CFL {c}",
                    f"θ = {theta_names[theta]}, CFL {c}",
                ),
                pair[c, theta],
            )
            for c in theta_cfls
            for theta in (1.0, 0.5)
        ],
        language,
        variation=True,
    )
    excess = {
        key: _total_variation(r.solution().rho) / exact_variation - 1.0 for key, r in pair.items()
    }
    theta_iterations = [r.newton_iterations[0] / r.steps for r in pair.values()]
    theta_halvings = {c: pair[c, 0.5].metadata["halvings"] for c in theta_cfls}
    halved_at = [c for c in theta_cfls if theta_halvings[c] > 0]
    halving_text = (
        "The trapezoidal rule halved its step "
        + " and ".join(
            f"{theta_halvings[c]} time{'s' if theta_halvings[c] > 1 else ''} at CFL {c}"
            for c in halved_at
        )
        + ", where Newton's method failed or a cell lost positivity. "
        if halved_at
        else ""
    )
    sections.append(
        Section(
            "The trapezoidal rule against backward Euler",
            f"Sod's problem on {n_sod} cells with MUSCL, the HLLC flux and the Jacobian by "
            f"differences, by backward Euler (θ = 1) and by the trapezoidal rule "
            f"(θ = 1/2) at the CFL numbers {theta_cfls[0]} to {theta_cfls[-1]}. Both are "
            "A-stable, but only backward Euler is L-stable: the amplification factor of the "
            "trapezoidal rule tends to -1 for the stiff modes, which at large CFL numbers are "
            "the short waves of the discontinuities, so it does not damp them, and they "
            "oscillate behind the shock and at the contact. At CFL "
            f"{theta_cfls[0]} the trapezoidal rule is the more accurate (error of the density "
            f"{pair[theta_cfls[0], 0.5].error('rho'):.2e} against "
            f"{pair[theta_cfls[0], 1.0].error('rho'):.2e}) with a total variation of the "
            f"density {100 * excess[theta_cfls[0], 0.5]:.1f} % above the exact one; at CFL "
            f"{theta_cfls[-1]} the excess is {100 * excess[theta_cfls[-1], 0.5]:.0f} %, while "
            "that of backward Euler stays below "
            f"{100 * max(excess[c, 1.0] for c in theta_cfls):.1f} % (the total variation of a "
            f"monotone profile is the jump of the density, {exact_variation:.3f}) and the "
            "waves are smeared instead. "
            + halving_text
            + "The table also gives the Newton iterations: the Jacobian by differences keeps "
            f"them at {min(theta_iterations):.1f} to {max(theta_iterations):.1f} per step on "
            "average.",
            ["implicit_theta_profiles"],
            [table("implicit_theta_sod", theta_table)],
        )
    )

    # The cost: explicit and implicit integrators on the meshes of Sod's
    # problem.
    n_list = [r.n_cells for r in explicit_sod]
    implicit_first = [
        run("sod.nml", f"implicit_sod_first_{n}", n, *IMPLICIT_FIRST, "time.cfl=5", exact=False)
        for n in n_list
    ]
    explicit_second = [
        run("sod.nml", f"implicit_sod_explicit_second_{n}", n, *SECOND_ORDER, exact=False)
        for n in n_list
    ]
    implicit_second = [
        run(
            "sod.nml",
            f"implicit_sod_second_{n}",
            n,
            *IMPLICIT_SECOND,
            "time.theta=0.5",
            "time.cfl=2",
            exact=False,
        )
        for n in n_list
    ]

    def errors_of(runs: Sequence[Run]) -> list[float]:
        return [r.error("rho") for r in runs]

    figure(
        "implicit_work_precision",
        lambda s: compared_work_precision(
            [
                (
                    s.text("first_order_rusanov"),
                    [
                        (
                            [r.cpu_seconds for r in explicit_sod],
                            errors_of(explicit_sod),
                            s.text("explicit_first_order"),
                        ),
                        (
                            [r.cpu_seconds for r in implicit_first],
                            errors_of(implicit_first),
                            s.text("implicit_backward_euler"),
                        ),
                    ],
                ),
                (
                    s.text("second_order_hllc"),
                    [
                        (
                            [r.cpu_seconds for r in explicit_second],
                            errors_of(explicit_second),
                            s.text("explicit_second_order"),
                        ),
                        (
                            [r.cpu_seconds for r in implicit_second],
                            errors_of(implicit_second),
                            s.text("implicit_trapezoidal"),
                        ),
                    ],
                ),
            ],
            s,
            legend_columns=1,
        ),
        lambda s: s.text("title_implicit_cost", case=sod_case),
    )

    def per_step(runs: Sequence[Run]) -> float:
        return runs[-1].cpu_seconds / runs[-1].steps

    def sooner(explicit: Sequence[Run], implicit: Sequence[Run]) -> bool:
        """Whether, for every implicit run, an explicit run is at least as
        accurate in less processor time."""
        return all(
            any(
                e.error("rho") <= i.error("rho") and e.cpu_seconds < i.cpu_seconds for e in explicit
            )
            for i in implicit
        )

    first_sooner = sooner(explicit_sod, implicit_first)
    second_sooner = sooner(explicit_second, implicit_second)
    first_ratio = per_step(implicit_first) / per_step(explicit_sod)
    second_ratio = per_step(implicit_second) / per_step(explicit_second)
    first_iterations = implicit_first[-1].newton_iterations[0] / implicit_first[-1].steps
    second_iterations = implicit_second[-1].newton_iterations[0] / implicit_second[-1].steps
    sections.append(
        Section(
            "Cost of the implicit steps",
            f"Sod's problem on {n_list[0]} to {n_list[-1]} cells: the error of the density "
            "against the processor time of forward Euler (CFL 0.8) and backward Euler (CFL 5) "
            "at first order with the Rusanov flux, and of SSP-RK3 (CFL 0.45) and the "
            "trapezoidal rule (CFL 2) with MUSCL and the HLLC flux. On "
            f"{n_list[-1]} cells an implicit step costs {first_ratio:.0f} times a step of "
            f"forward Euler at first order ({first_iterations:.1f} Newton iterations per step, "
            "each with a Jacobian, a block-tridiagonal factorization and a residual) and "
            f"{second_ratio:.0f} times a step of SSP-RK3 with MUSCL ({second_iterations:.1f} "
            "iterations, each with 12 evaluations of the fluxes for the Jacobian and a "
            "block-pentadiagonal factorization). "
            + (
                "The larger steps do not make up for it on this problem, whose waves the "
                "steps must follow: at either order the explicit integrator reaches every "
                "error of the implicit one in less time. "
                if first_sooner and second_sooner
                else "The larger steps make up for it only in part on this problem, whose "
                "waves the steps must follow. "
            )
            + "The implicit steps pay where the explicit step is limited by stiffness that "
            "the accuracy does not need, such as small cells, slow flows or the approach to "
            "a steady state.",
            ["implicit_work_precision"],
            [],
        )
    )
    return sections


def _distance(run: Run, reference: Solution, variable: str = "rho") -> float:
    """Distance in L1 of a variable at the end of a run to a solution on the
    same mesh."""
    return float(np.sum(run.widths() * np.abs(run.solution()[variable] - reference[variable])))


def _monotone(values: np.ndarray) -> bool:
    """Whether cell values never change the direction in which they vary."""
    signs = np.sign(np.diff(values))
    signs = signs[signs != 0]
    return bool(np.all(signs == signs[0])) if signs.size else True


def _total_variation(values: np.ndarray) -> float:
    """Total variation sum |v_(j+1) - v_j| of cell values."""
    return float(np.sum(np.abs(np.diff(values))))


def _implicit_table(
    rows: Sequence[tuple[str | tuple[str, str], Run]], language: str, variation: bool = False
) -> Table:
    """Steps, Newton iterations, halvings, errors and processor time of runs,
    one row each, under their names; with ``variation`` the total variation
    of the density instead of the errors of velocity and pressure."""
    pt = language == "pt"
    columns = [
        Column("integrador" if pt else "integrator", "integrador" if pt else "integrator", "text"),
        Column("passos" if pt else "steps", "passos" if pt else "steps", "int"),
        Column(
            "Newton por passo" if pt else "Newton per step",
            "Newton por passo" if pt else "Newton per step",
            "fixed2",
        ),
        Column("máximo" if pt else "most", "máximo" if pt else "most", "int"),
        Column("reduções" if pt else "halvings", "reduções" if pt else "halvings", "int"),
        Column(r"$\|e_\rho\|_1$", "‖e_ρ‖₁", "sci"),
    ]
    if variation:
        columns.append(Column(r"$TV(\rho)$", "TV(ρ)", "fixed3"))
    else:
        columns += [
            Column(r"$\|e_u\|_1$", "‖e_u‖₁", "sci"),
            Column(r"$\|e_p\|_1$", "‖e_p‖₁", "sci"),
        ]
    columns.append(Column("CPU (s)", "CPU (s)", "sci"))
    table = Table(columns, decimal_comma=pt)
    for name, r in rows:
        total, most = r.newton_iterations
        values: list = [
            name,
            r.steps,
            total / r.steps if total > 0 else None,
            most if total > 0 else None,
            r.metadata["halvings"],
            r.error("rho"),
        ]
        if variation:
            values.append(_total_variation(r.solution().rho))
        else:
            values += [r.error("u"), r.error("p")]
        values.append(r.cpu_seconds)
        table.add_row(values)
    return table


def _positivity_section(
    outcomes: dict[tuple[str, str, str, bool], Run],
    leblanc_cells: int,
    table: Callable,
    language: str,
) -> Section:
    """How each reconstruction ends Leblanc's problem and Toro's test 2 with
    and without the positivity limiter: a table and its section."""
    pt = language == "pt"
    variables_names = {
        "primitive": "primitivas" if pt else "primitive",
        "conservative": "conservativas" if pt else "conservative",
        "characteristic": "características" if pt else "characteristic",
    }

    def outcome(run: Run) -> str:
        if run.completed:
            h = run.metadata["halvings"]
            if h == 0:
                return "termina" if pt else "ends"
            return f"termina, {h} reduções" if pt else f"ends, {h} halvings"
        step = run.metadata["steps"] + 1
        return f"falha no passo {step}" if pt else f"fails at step {step}"

    cases = (("leblanc", "Leblanc"), ("toro_2", "Toro 2" if not pt else "Toro 2"))
    with_word, without_word = ("com", "sem") if pt else ("with", "without")
    columns = [
        Column("variáveis" if pt else "variables", "variáveis" if pt else "variables", "text"),
        Column("limitador" if pt else "limiter", "limitador" if pt else "limiter", "text"),
    ]
    for _, title in cases:
        for word in (with_word, without_word):
            header = f"{title}, {word}"
            columns.append(Column(header, header, "text"))
    positivity_table = Table(columns, decimal_comma=pt)
    keys = list(dict.fromkeys((v, lim) for v, lim, _, _ in outcomes))
    for variables, limiter in keys:
        row = [variables_names[variables], LIMITER_NAMES[limiter]]
        for case, _ in cases:
            for positivity in (True, False):
                row.append(outcome(outcomes[variables, limiter, case, positivity]))
        positivity_table.add_row(row)

    limited = [r for (_, _, _, positive), r in outcomes.items() if positive]
    unlimited = {k: r for k, r in outcomes.items() if not k[3]}
    clean = sum(1 for r in limited if r.completed and r.metadata["halvings"] == 0)
    failed = [k for k, r in unlimited.items() if not r.completed]
    robust = [
        v for v in variables_names if all(unlimited[k].completed for k in unlimited if k[0] == v)
    ]
    at_once = sum(1 for k in failed if unlimited[k].metadata["halvings"] == 0)
    return Section(
        "The positivity limiter",
        f"Leblanc's shock tube on {leblanc_cells} cells and Toro's test 2 on 100 cells with "
        "MUSCL in the three sets of variables and with the five limiters (HLLC flux, SSP-RK3, "
        "CFL 0.45), with and without the positivity limiter. With it, "
        + (
            f"all {len(limited)} runs end without halved steps. "
            if clean == len(limited)
            else f"{clean} of the {len(limited)} runs end without halved steps. "
        )
        + f"Without it, {len(failed)} of the {len(unlimited)} runs fail: in the exploratory "
        "mode a step that loses positivity is halved and taken again, up to 20 times, and "
        "the run fails when that does not help; "
        + (
            f"{at_once} of them stop at once, at a step whose reconstruction already has "
            "faces of negative density or pressure, which halving cannot change. "
            if at_once
            else "none stops at once. "
        )
        + (
            "The "
            + " and the ".join(variables_names[v] for v in robust)
            + " variables kept positivity in every run without the limiter: their limiters "
            "bound the face values of density and pressure by the neighbouring averages, "
            "the van Albada limiter nearly."
            if robust
            else "No set of variables kept positivity in every run without the limiter."
        ),
        [],
        [table("positivity_limiter", positivity_table)],
    )


def _sod_metrics(runs: Sequence[Run], language: str) -> Table:
    """Metrics of the shock and of the contact of Sod's problem."""
    pt = language == "pt"
    headers = (
        (
            "choque: erro de posição (células)",
            "choque: largura (células)",
            "contato: erro de posição (células)",
            "contato: largura (células)",
            "sobressinal no choque (u, p)",
            "erro da entropia",
        )
        if pt
        else (
            "shock: position error (cells)",
            "shock: width (cells)",
            "contact: position error (cells)",
            "contact: width (cells)",
            "shock overshoot (u, p)",
            "entropy error",
        )
    )
    columns = [
        Column("$N$", "N", "int"),
        Column(r"$\delta x_s / \Delta x$", headers[0], "fixed2"),
        Column(r"$w_s$", headers[1], "fixed2"),
        Column(r"$\delta x_c / \Delta x$", headers[2], "fixed2"),
        Column(r"$w_c$", headers[3], "fixed2"),
        Column(r"$o_s$", headers[4], "sci"),
        Column(r"$\|e_s\|_1$", headers[5], "sci"),
        Column("CPU (s)", "CPU (s)", "sci"),
    ]
    table = Table(columns, decimal_comma=pt)
    for run in runs:
        t = run.snapshot().time
        faces = run.faces()
        cell = float(np.mean(np.diff(faces)))
        solution, exact = run.solution(), run.exact()
        positions = run.wave_positions(t)
        windows = wave_windows(positions, (faces[0], faces[-1]))
        star = run.riemann["star"]
        right = run.configuration["initial_condition"]["right"]
        shock, contact = _sod_discontinuities(run)
        # Velocity and pressure do not jump at the contact, so only the shock
        # is in their window.
        overshoots = [
            discontinuity(
                faces, solution[variable], windows["right_shock"], before, after
            ).overshoot
            for variable, (before, after) in (
                ("u", (star["velocity"], right[1])),
                ("p", (star["pressure"], right[2])),
            )
        ]
        table.add_row(
            [
                run.n_cells,
                (shock.position - positions["right_shock"]) / cell,
                shock.width_cells,
                (contact.position - positions["contact"]) / cell,
                contact.width_cells,
                max(overshoots),
                entropy_error(solution, exact, run.widths(), run.gamma),
                run.cpu_seconds,
            ]
        )
    return table


def _span(values: Sequence[float]) -> str:
    """The range of ``values`` with one decimal, or one value if the ends agree."""
    low, high = f"{min(values):.1f}", f"{max(values):.1f}"
    return low if low == high else f"{low} to {high}"


def _sod_discontinuities(run: Run):
    """Metrics of the right shock and of the contact of a Riemann problem in
    the density, at the last snapshot."""
    faces = run.faces()
    solution = run.solution()
    windows = wave_windows(run.wave_positions(run.snapshot().time), (faces[0], faces[-1]))
    star = run.riemann["star"]
    right = run.configuration["initial_condition"]["right"]
    shock = discontinuity(
        faces, solution.rho, windows["right_shock"], star["density_right"], right[0]
    )
    contact = discontinuity(
        faces, solution.rho, windows["contact"], star["density_left"], star["density_right"]
    )
    return shock, contact


def _flux_table(runs: dict[str, list[Run]], language: str) -> Table:
    """Errors, observed order of the density, widths of the discontinuities
    and processor time of each flux on the finest mesh of Sod's problem."""
    word = "fluxo" if language == "pt" else "flux"
    return _variants_table({FLUX_NAMES[f]: r for f, r in runs.items()}, word, language)


def _variants_table(runs: dict[tuple[str, str], list[Run]], word: str, language: str) -> Table:
    """Errors, observed order of the density, widths of the discontinuities
    and processor time of each variant of a scheme, named in the first column
    (LaTeX, Markdown) under the header ``word``, on the finest mesh of Sod's
    problem; the order is that of the two finest meshes."""
    pt = language == "pt"
    columns = [
        Column(word, word, "text"),
        Column(r"$\|e_\rho\|_1$", "‖e_ρ‖₁", "sci"),
        Column(r"$\|e_u\|_1$", "‖e_u‖₁", "sci"),
        Column(r"$\|e_p\|_1$", "‖e_p‖₁", "sci"),
        Column(
            r"ordem de $\rho$" if pt else r"order of $\rho$",
            "ordem de ρ" if pt else "order of ρ",
            "fixed2",
        ),
        Column(
            r"$w_c$", "contato: largura (células)" if pt else "contact: width (cells)", "fixed2"
        ),
        Column(r"$w_s$", "choque: largura (células)" if pt else "shock: width (cells)", "fixed2"),
        Column("CPU (s)", "CPU (s)", "sci"),
    ]
    table = Table(columns, decimal_comma=pt)
    for name, series in runs.items():
        coarse, fine = series[-2], series[-1]
        order = observed_orders(
            [coarse.n_cells, fine.n_cells], [coarse.error("rho"), fine.error("rho")]
        )[0]
        shock, contact = _sod_discontinuities(fine)
        table.add_row(
            [
                name,
                fine.error("rho"),
                fine.error("u"),
                fine.error("p"),
                order,
                contact.width_cells,
                shock.width_cells,
                fine.cpu_seconds,
            ]
        )
    return table


def _toro_table(toro: dict[tuple[int, str], Run], language: str) -> Table:
    """L1 errors of the density of each flux in Toro's tests; a failed run
    has a dash."""
    pt = language == "pt"
    flux_word = "fluxo" if pt else "flux"
    test_word = "teste" if pt else "test"
    tests = sorted({k for k, _ in toro})
    fluxes = list(dict.fromkeys(f for _, f in toro))
    columns = [Column(flux_word, flux_word, "text")] + [
        Column(f"{test_word} {k}", f"{test_word} {k}", "sci") for k in tests
    ]
    table = Table(columns, decimal_comma=pt)
    for flux in fluxes:
        table.add_row(
            [FLUX_NAMES[flux]]
            + [toro[k, flux].error("rho") if toro[k, flux].completed else None for k in tests]
        )
    return table


def _contact_widths(run: Run) -> tuple[np.ndarray, np.ndarray]:
    """Widths of the contact at the snapshots after a quarter of the run."""
    faces = run.faces()
    star = run.riemann["star"]
    t_final = run.snapshot().time
    times, widths = [], []
    for k, snapshot in enumerate(run.snapshots):
        if snapshot.time < 0.25 * t_final:
            continue
        windows = wave_windows(run.wave_positions(snapshot.time), (faces[0], faces[-1]))
        metrics = discontinuity(
            faces,
            run.solution(k).rho,
            windows["contact"],
            star["density_left"],
            star["density_right"],
        )
        times.append(snapshot.time)
        widths.append(metrics.width_cells)
    return np.array(times), np.array(widths)


def _wall_heating_table(runs: Sequence[Run], language: str) -> Table:
    """Wall heating at the right wall of the closed tube, in percent."""
    pt = language == "pt"
    columns = [
        Column("$N$", "N", "int"),
        Column(
            r"$e_N / e_N^{\mathrm{exact}} - 1$ (\%)",
            "excesso de energia interna (%)" if pt else "internal energy excess (%)",
            "fixed2",
        ),
        Column(
            r"$\rho_N / \rho_N^{\mathrm{exact}} - 1$ (\%)",
            "déficit de densidade (%)" if pt else "density defect (%)",
            "fixed2",
        ),
    ]
    table = Table(columns, decimal_comma=pt)
    for run in runs:
        heating = wall_heating(run.solution(), run.exact(), run.gamma, wall="right", cells=1)
        table.add_row([run.n_cells, 100.0 * heating.energy_excess, 100.0 * heating.density_defect])
    return table


def _write_readme(output: Path, sections: Sequence[Section], quick: bool) -> Path:
    """README.md of the folder: the report figures and the Markdown tables."""
    lines = [
        "# Verification of sod1d",
        "",
        "<!-- Generated by `python -m sod1d_post regenerate`; do not edit by hand. -->",
        "",
        f"Figures and tables produced by sod1d_post {__version__} from runs of sod1d on the "
        "example cases of [`cases/`](../../cases). The figures are in the report style, and "
        "the tables are also in LaTeX (booktabs) next to them; the command writes the "
        "figures in the paper style (PDF) here as well, which the repository does not keep. "
        "[`docs/post-processing.md`](../post-processing.md) describes the studies and "
        "defines the metrics.",
        "",
    ]
    if quick:
        lines += ["These are the quick versions of the studies, on coarse meshes.", ""]
    for section in sections:
        lines += [f"## {section.heading}", "", section.text, ""]
        for name in section.figures:
            lines += [f"![{name}]({name}.png)", ""]
        for name in section.tables:
            lines += [(output / f"{name}.md").read_text(encoding="utf-8").rstrip(), ""]
    path = output / "README.md"
    path.write_text("\n".join(lines), encoding="utf-8")
    return path
