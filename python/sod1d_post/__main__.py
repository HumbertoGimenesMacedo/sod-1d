"""Command line of sod1d_post.

- ``regenerate``: runs the studies of docs/verification and writes every
  figure and table;
- ``metrics``: prints the errors, the conservation and the metrics of the
  discontinuities of one snapshot of a run;
- ``plot``: draws the profiles of one snapshot of a run against its exact
  solution, when ``sod1d exact`` wrote it in the same folder.
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

from .figures import profiles
from .metrics import discontinuity, wave_windows
from .results import VARIABLES, read_run
from .studies import Solver, SolverError, find_solver, regenerate
from .style import Style, save


def _regenerate(arguments: argparse.Namespace) -> int:
    root = arguments.root.resolve()
    executable = arguments.solver.resolve() if arguments.solver else find_solver(root)
    kinds = ("paper", "report") if arguments.style == "both" else (arguments.style,)
    written = regenerate(
        Solver(executable, root),
        (arguments.work or root / "build" / "post").resolve(),
        (arguments.output or root / "docs" / "verification").resolve(),
        language=arguments.language,
        kinds=kinds,
        usetex=not arguments.no_latex,
        quick=arguments.quick,
    )
    for path in written:
        print(f"wrote {path}")
    return 0


def _metrics(arguments: argparse.Namespace) -> int:
    run = read_run(arguments.folder)
    snapshot = run.snapshot(arguments.snapshot)
    print(f"{arguments.folder}: {run.metadata['status']}, {run.metadata['steps']} steps")
    print(f"snapshot {snapshot.index}: t = {snapshot.time:.6g}, step {snapshot.step}")
    if snapshot.errors is not None:
        for variable in VARIABLES:
            norms = snapshot.errors[variable]
            print(
                f"  error of {variable:>3}: L1 {norms['L1']:.6e}  L2 {norms['L2']:.6e}"
                f"  Linf {norms['Linf']:.6e}"
            )
    if snapshot.conservation is not None:
        defect = ", ".join(f"{d:.3e}" for d in snapshot.conservation["defect"])
        print(f"  conservation defect (mass, momentum, energy): {defect}")
    if run.riemann is not None and snapshot.time > 0.0 and snapshot.time <= run.exact_until:
        faces = run.faces()
        solution = run.solution(arguments.snapshot)
        positions = run.wave_positions(snapshot.time)
        windows = wave_windows(positions, (faces[0], faces[-1]))
        exact = run.exact(arguments.snapshot)
        if exact is None:
            print("  (no exact_<k>.csv in the folder: run sod1d exact for the metrics)")
            return 0
        for name, window in windows.items():
            if "head" in name or "tail" in name:
                continue
            first = exact.rho[(exact.x >= window[0])][0]
            last = exact.rho[(exact.x <= window[1])][-1]
            if math.isclose(first, last):
                continue
            metrics = discontinuity(faces, solution.rho, window, first, last)
            cell = float(faces[1] - faces[0])
            print(
                f"  {name}: position {metrics.position:.6g} (exact {positions[name]:.6g}, "
                f"error {(metrics.position - positions[name]) / cell:+.3f} cells), "
                f"width {metrics.width_cells:.2f} cells, overshoot {metrics.overshoot:.2e}, "
                f"undershoot {metrics.undershoot:.2e}"
            )
    return 0


def _plot(arguments: argparse.Namespace) -> int:
    run = read_run(arguments.folder)
    style = Style(arguments.style, arguments.language, not arguments.no_latex, arguments.columns)
    solution = run.solution(arguments.snapshot)
    figure = profiles(
        [(solution, style.text("cells", n=run.n_cells))],
        run.exact(arguments.snapshot),
        style,
        every=max(1, run.n_cells // 100),
    )
    stem = arguments.output or Path(arguments.folder) / f"profiles_{run.snapshot().index}"
    title = style.text("title_profiles", case=run.metadata["input"], t=style.number(solution.time))
    print(f"wrote {save(figure, stem, style, title)}")
    return 0


def main(argv: list[str] | None = None) -> int:
    """Entry point of ``python -m sod1d_post`` and of ``sod1d-post``."""
    parser = argparse.ArgumentParser(
        prog="sod1d-post", description="Post-processing of the results of sod1d."
    )
    commands = parser.add_subparsers(dest="command", required=True)

    command = commands.add_parser(
        "regenerate", help="run the studies and write every figure and table"
    )
    command.add_argument("--root", type=Path, default=Path.cwd(), help="root of the repository")
    command.add_argument(
        "--solver", type=Path, help="executable of sod1d (default: $SOD1D or the fpm build)"
    )
    command.add_argument("--work", type=Path, help="folder of the runs (default: build/post)")
    command.add_argument(
        "--output", type=Path, help="folder of the figures (default: docs/verification)"
    )
    command.add_argument("--language", choices=("en", "pt"), default="en")
    command.add_argument("--style", choices=("paper", "report", "both"), default="both")
    command.add_argument("--no-latex", action="store_true", help="do not typeset with LaTeX")
    command.add_argument("--quick", action="store_true", help="coarse meshes, for testing")
    command.set_defaults(handler=_regenerate)

    command = commands.add_parser("metrics", help="print the metrics of a snapshot of a run")
    command.add_argument("folder", type=Path, help="results folder of the run")
    command.add_argument("--snapshot", type=int, default=-1, help="snapshot (default: last)")
    command.set_defaults(handler=_metrics)

    command = commands.add_parser("plot", help="profiles of a snapshot against the exact one")
    command.add_argument("folder", type=Path, help="results folder of the run")
    command.add_argument("--snapshot", type=int, default=-1, help="snapshot (default: last)")
    command.add_argument("--output", type=Path, help="file without extension")
    command.add_argument("--language", choices=("en", "pt"), default="en")
    command.add_argument("--style", choices=("paper", "report"), default="report")
    command.add_argument("--columns", type=int, choices=(1, 2), default=2)
    command.add_argument("--no-latex", action="store_true", help="do not typeset with LaTeX")
    command.set_defaults(handler=_plot)

    arguments = parser.parse_args(argv)
    try:
        return arguments.handler(arguments)
    except (SolverError, OSError, ValueError, KeyError) as problem:
        print(f"sod1d-post: {problem}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
