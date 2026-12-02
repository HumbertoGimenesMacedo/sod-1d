"""Shared fixtures: a synthetic results folder in the format of sod1d."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

#: Wave structure of Sod's problem (values of the exact solution).
SOD_WAVES = {
    "x0": 0.5,
    "vacuum": False,
    "star": {
        "pressure": 0.30313017805064707,
        "velocity": 0.92745262004895,
        "density_left": 0.42631942817849544,
        "density_right": 0.26557371170530714,
    },
    "contact_speed": 0.92745262004895,
    "left_wave": {
        "kind": "rarefaction",
        "head_speed": -1.1832159566199232,
        "tail_speed": -0.0702728125611826,
    },
    "right_wave": {"kind": "shock", "speed": 1.7521557320301779},
    "reflection": None,
}


def sod_like(x: np.ndarray, t: float, smearing: float) -> np.ndarray:
    """Density, velocity and pressure of a smeared version of Sod's solution:
    plateaus joined by tanh steps of width ``smearing`` at the waves."""
    star = SOD_WAVES["star"]
    contact = 0.5 + SOD_WAVES["contact_speed"] * t
    shock = 0.5 + SOD_WAVES["right_wave"]["speed"] * t
    tail = 0.5 + SOD_WAVES["left_wave"]["tail_speed"] * t

    def step(position, left, right):
        return right + (left - right) * 0.5 * (1.0 - np.tanh((x - position) / smearing))

    rho = np.where(
        x < 0.5 * (contact + shock),
        step(contact, star["density_left"], star["density_right"]),
        step(shock, star["density_right"], 0.125),
    )
    rho = np.where(x < 0.5 * (tail + contact), step(tail, 1.0, star["density_left"]), rho)
    u = np.where(
        x < 0.5 * (tail + contact),
        step(tail, 0.0, star["velocity"]),
        step(shock, star["velocity"], 0.0),
    )
    p = np.where(
        x < 0.5 * (tail + contact),
        step(tail, 1.0, star["pressure"]),
        step(shock, star["pressure"], 0.1),
    )
    return np.vstack([rho, u, p])


def write_csv(path: Path, x: np.ndarray, w: np.ndarray) -> None:
    """Writes a solution in the CSV format of sod1d."""
    np.savetxt(
        path, np.column_stack([x, w.T]), delimiter=",", header="x,rho,u,p", comments="", fmt="%.16E"
    )


@pytest.fixture
def sod_run(tmp_path: Path) -> Path:
    """A results folder with two snapshots of a smeared Sod solution on 200
    cells and the sharp profiles as its exact solution."""
    n = 200
    faces = np.linspace(0.0, 1.0, n + 1)
    x = 0.5 * (faces[:-1] + faces[1:])
    snapshots = []
    for k, t in enumerate((0.1, 0.2)):
        write_csv(tmp_path / f"solution_{k:04d}.csv", x, sod_like(x, t, 4.0 / n))
        write_csv(tmp_path / f"exact_{k:04d}.csv", x, sod_like(x, t, 1.0e-9))
        snapshots.append(
            {
                "index": k,
                "time": t,
                "step": 100 * k,
                "file": f"solution_{k:04d}.csv",
                "conservation": {
                    "totals": [0.5625, 0.1 * k, 1.375],
                    "boundary_flux": [0.0, -0.1 * k, 0.0],
                    "defect": [1.0e-15 * k, 0.0, -2.0e-15 * k],
                },
                "errors": {
                    v: {"L1": 0.01 * (k + 1), "L2": 0.02, "Linf": 0.1} for v in ("rho", "u", "p")
                },
            }
        )
    metadata = {
        "program": "sod1d",
        "version": "0.1.0",
        "input": "cases/sod.nml",
        "status": "completed",
        "steps": 100,
        "configuration": {
            "physics": {"gamma": 1.4},
            "mesh": {
                "spacing": "uniform",
                "stretching": 0.0,
                "x_min": 0.0,
                "x_max": 1.0,
                "n_cells": n,
            },
            "initial_condition": {
                "problem": "riemann",
                "x0": 0.5,
                "left": [1.0, 0.0, 1.0],
                "right": [0.125, 0.0, 0.1],
            },
            "output": {"n_snapshots": 1},
        },
        "snapshots": snapshots,
        "exact_solution": {
            "available": True,
            "valid_until": None,
            "note": "",
            "riemann": SOD_WAVES,
        },
        "timings": {"total": {"wall_seconds": 0.01, "cpu_seconds": 0.009}},
    }
    (tmp_path / "run.json").write_text(json.dumps(metadata), encoding="utf-8")
    return tmp_path
