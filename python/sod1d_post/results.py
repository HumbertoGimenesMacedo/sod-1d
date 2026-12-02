"""Reading of the results of sod1d: solutions, metadata of the runs and meshes.

A run of ``sod1d run`` writes, in its results folder, the solutions
``solution_<k>.csv`` at the output times t_k, the metadata ``run.json`` and,
with ``sod1d exact`` in the same folder, the exact solutions ``exact_<k>.csv``
(``docs/output.md``). Every value is in the units of the input.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

#: Primitive variables of the solutions, in the order of the CSV columns.
VARIABLES = ("rho", "u", "p")


@dataclass(frozen=True)
class Solution:
    """Primitive variables of the cell averages at one time.

    ``x`` holds the centres of the N cells and ``rho``, ``u``, ``p`` the
    density, velocity and pressure of the cell averages, each of shape (N,).
    """

    x: np.ndarray
    rho: np.ndarray
    u: np.ndarray
    p: np.ndarray
    time: float = math.nan

    def __getitem__(self, name: str) -> np.ndarray:
        """The variable ``name``: one of ``"rho"``, ``"u"``, ``"p"``."""
        if name not in VARIABLES:
            raise KeyError(f"unknown variable {name!r}; the variables are {VARIABLES}")
        return getattr(self, name)


def read_solution(path: str | Path, time: float = math.nan) -> Solution:
    """Reads a solution written by ``sod1d run`` or ``sod1d exact``."""
    data = np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)
    if data.shape[1] != 4:
        raise ValueError(f"{path}: expected the 4 columns x, rho, u, p")
    return Solution(data[:, 0], data[:, 1], data[:, 2], data[:, 3], time)


def snapshot_label(k: int, n: int) -> str:
    """Label of snapshot k of 0..n in the names of the files: at least four digits."""
    return str(k).zfill(max(4, len(str(n))))


def mesh_faces(mesh: dict) -> np.ndarray:
    """Faces x_0 < ... < x_N of the mesh of a configuration (group ``mesh``).

    The faces are x_j = X(j / N) with X(s) = x_min + L s (uniform spacing) or
    X(s) = x_min + L (s + alpha sin(2 pi s) / (2 pi)) (sine spacing), as in
    ``sod1d_mesh``; the end faces are x_min and x_max exactly.
    """
    n = int(mesh["n_cells"])
    x_min, x_max = float(mesh["x_min"]), float(mesh["x_max"])
    s = np.arange(n + 1) / n
    if mesh.get("spacing", "uniform") == "sine":
        s = s + float(mesh["stretching"]) * np.sin(2.0 * np.pi * s) / (2.0 * np.pi)
    faces = x_min + (x_max - x_min) * s
    faces[0], faces[-1] = x_min, x_max
    return faces


@dataclass(frozen=True)
class Snapshot:
    """A solution written by a run: index k, time t_k, step and diagnostics."""

    index: int
    time: float
    step: int
    file: str
    errors: dict | None
    conservation: dict | None


@dataclass
class Run:
    """A results folder of ``sod1d run``, with its metadata."""

    folder: Path
    metadata: dict
    snapshots: list[Snapshot] = field(default_factory=list)

    @property
    def configuration(self) -> dict:
        """Every parameter of the run, group by group."""
        return self.metadata["configuration"]

    @property
    def gamma(self) -> float:
        """Ratio of specific heats."""
        return float(self.configuration["physics"]["gamma"])

    @property
    def n_cells(self) -> int:
        """Number of cells."""
        return int(self.configuration["mesh"]["n_cells"])

    @property
    def completed(self) -> bool:
        """Whether the run reached its final time."""
        return self.metadata["status"] == "completed"

    @property
    def cpu_seconds(self) -> float:
        """Processor time of the whole run."""
        return float(self.metadata["timings"]["total"]["cpu_seconds"])

    @property
    def steps(self) -> int:
        """Time steps taken."""
        return int(self.metadata["steps"])

    @property
    def newton_iterations(self) -> tuple[int, int]:
        """Newton iterations of the implicit steps: the total and the most in
        one step; zero for the explicit integrators, and for the results of
        versions before 0.3.0, which do not record them."""
        newton = self.metadata.get("newton", {})
        return int(newton.get("iterations", 0)), int(newton.get("largest", 0))

    @property
    def riemann(self) -> dict | None:
        """Wave structure of the exact solution of a Riemann problem, or None."""
        return self.metadata["exact_solution"].get("riemann")

    @property
    def exact_until(self) -> float:
        """Last time at which the exact solution holds (infinite if always)."""
        exact = self.metadata["exact_solution"]
        if not exact["available"]:
            return -math.inf
        return math.inf if exact["valid_until"] is None else float(exact["valid_until"])

    def faces(self) -> np.ndarray:
        """Faces of the mesh, (N + 1,)."""
        return mesh_faces(self.configuration["mesh"])

    def widths(self) -> np.ndarray:
        """Widths of the cells, (N,)."""
        return np.diff(self.faces())

    def snapshot(self, k: int = -1) -> Snapshot:
        """Snapshot k in the order of the record; -1 is the last one."""
        return self.snapshots[k]

    def solution(self, k: int = -1) -> Solution:
        """Computed solution of snapshot k."""
        snapshot = self.snapshot(k)
        return read_solution(self.folder / snapshot.file, snapshot.time)

    def exact(self, k: int = -1) -> Solution | None:
        """Exact cell averages of snapshot k, if ``sod1d exact`` wrote them."""
        snapshot = self.snapshot(k)
        n = int(self.configuration["output"]["n_snapshots"])
        path = self.folder / f"exact_{snapshot_label(snapshot.index, n)}.csv"
        if not path.exists():
            return None
        return read_solution(path, snapshot.time)

    def error(self, variable: str, norm: str = "L1", k: int = -1) -> float:
        """Norm ``norm`` (L1, L2 or Linf) of the error of a variable at snapshot k."""
        errors = self.snapshot(k).errors
        if errors is None:
            raise ValueError(f"{self.folder}: snapshot {k} has no errors")
        return float(errors[variable][norm])

    def wave_positions(self, t: float) -> dict[str, float]:
        """Positions at time t of the waves of the Riemann problem.

        Keys: ``left_head``, ``left_tail`` (or ``left_shock``), ``contact``,
        ``right_tail``, ``right_head`` (or ``right_shock``), and
        ``reflected_shock`` after the reflection of a shock at a wall, which
        replaces the incident shock. Valid until the end of the exact solution.
        """
        waves = self.riemann
        if waves is None:
            raise ValueError(f"{self.folder}: the case is not a Riemann problem")
        x0 = float(waves["x0"])
        positions: dict[str, float] = {}
        for side in ("left", "right"):
            wave = waves[f"{side}_wave"]
            if wave["kind"] == "shock":
                positions[f"{side}_shock"] = x0 + float(wave["speed"]) * t
            else:
                positions[f"{side}_head"] = x0 + float(wave["head_speed"]) * t
                positions[f"{side}_tail"] = x0 + float(wave["tail_speed"]) * t
        if waves["contact_speed"] is not None:
            positions["contact"] = x0 + float(waves["contact_speed"]) * t
        reflection = waves.get("reflection")
        if reflection is not None and t > float(reflection["time"]):
            side = reflection["wall"]
            mesh = self.configuration["mesh"]
            wall = float(mesh["x_max"] if side == "right" else mesh["x_min"])
            positions.pop(f"{side}_shock", None)
            positions["reflected_shock"] = wall + float(reflection["speed"]) * (
                t - float(reflection["time"])
            )
        return positions


def read_run(folder: str | Path) -> Run:
    """Reads the metadata of the results folder of a run."""
    folder = Path(folder)
    with open(folder / "run.json", encoding="utf-8") as stream:
        metadata = json.load(stream)
    snapshots = [
        Snapshot(
            index=int(s["index"]),
            time=float(s["time"]),
            step=int(s["step"]),
            file=s["file"],
            errors=s.get("errors"),
            conservation=s.get("conservation"),
        )
        for s in metadata["snapshots"]
    ]
    return Run(folder, metadata, snapshots)
