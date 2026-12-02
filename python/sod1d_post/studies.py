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
    compared_work_precision,
    conservation_history,
    contact_width,
    convergence,
    profiles,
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
from .style import FLUX_NAMES, Style, save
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


#: The studies of docs/verification, and a quick version for the tests.
FULL = Resolutions((100, 200, 400, 800, 1600), (50, 100, 200, 400, 800), 1600, 40, 200, 800, 12800)
QUICK = Resolutions((50, 100, 200), (25, 50, 100), 200, 8, 20, 200, 800)

#: The numerical fluxes, by their names in the input: those that smear the
#: contacts and those that resolve a stationary contact exactly.
SMEARING = ("rusanov", "hll", "steger_warming", "van_leer")
RESOLVING = ("godunov", "roe", "hllc", "ausm_plus")
FLUXES = SMEARING + RESOLVING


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

    sections += _flux_studies(solver, work, res, sod, figure, table, language)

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
) -> list[Section]:
    """The numerical fluxes on Sod's problem and on Toro's five tests."""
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
    return sections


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
    pt = language == "pt"
    flux_word = "fluxo" if pt else "flux"
    columns = [
        Column(flux_word, flux_word, "text"),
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
    for flux, series in runs.items():
        coarse, fine = series[-2], series[-1]
        order = observed_orders(
            [coarse.n_cells, fine.n_cells], [coarse.error("rho"), fine.error("rho")]
        )[0]
        shock, contact = _sod_discontinuities(fine)
        table.add_row(
            [
                FLUX_NAMES[flux],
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
