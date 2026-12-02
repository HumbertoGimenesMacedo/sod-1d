"""Tests of the reading of the results and of the meshes."""

import math

import numpy as np
import pytest

from sod1d_post.results import mesh_faces, read_run, read_solution, snapshot_label


def test_solution_read_back(sod_run):
    solution = read_solution(sod_run / "solution_0001.csv", 0.2)
    assert solution.x.shape == (200,)
    assert solution.time == 0.2
    np.testing.assert_array_equal(solution["rho"], solution.rho)
    with pytest.raises(KeyError):
        solution["e"]


def test_snapshot_labels():
    assert [snapshot_label(7, 100), snapshot_label(7, 10000), snapshot_label(12345, 12345)] == [
        "0007",
        "00007",
        "12345",
    ]


def test_uniform_faces():
    faces = mesh_faces({"x_min": -1.0, "x_max": 3.0, "n_cells": 8})
    np.testing.assert_allclose(faces, np.linspace(-1.0, 3.0, 9), rtol=0, atol=1e-15)


@pytest.mark.parametrize("alpha", [0.5, -0.6])
def test_sine_faces(alpha):
    n = 400
    faces = mesh_faces(
        {"spacing": "sine", "stretching": alpha, "x_min": -1.0, "x_max": 1.0, "n_cells": n}
    )
    assert faces[0] == -1.0 and faces[-1] == 1.0
    np.testing.assert_allclose(faces + faces[::-1], 0.0, atol=1e-15)
    s = (np.arange(n) + 0.5) / n
    np.testing.assert_allclose(
        np.diff(faces), 2.0 / n * (1 + alpha * np.cos(2 * np.pi * s)), rtol=1e-4
    )


def test_run_metadata(sod_run):
    run = read_run(sod_run)
    assert run.completed and run.n_cells == 200 and run.gamma == 1.4
    assert run.cpu_seconds == pytest.approx(0.009)
    assert math.isinf(run.exact_until)
    assert len(run.snapshots) == 2 and run.snapshot().time == 0.2
    assert run.error("rho") == pytest.approx(0.02)
    assert run.exact(0) is not None and run.solution(0).time == 0.1
    np.testing.assert_allclose(run.widths(), 1.0 / 200)


def test_steps_and_newton_iterations(sod_run):
    run = read_run(sod_run)
    # Results of versions before 0.3.0, and explicit runs, have no Newton
    # iterations.
    assert run.steps == 100 and run.newton_iterations == (0, 0)
    run.metadata["newton"] = {"iterations": 312, "largest": 5}
    assert run.newton_iterations == (312, 5)


def test_wave_positions(sod_run):
    run = read_run(sod_run)
    positions = run.wave_positions(0.2)
    assert set(positions) == {"left_head", "left_tail", "contact", "right_shock"}
    assert positions["contact"] == pytest.approx(0.5 + 0.92745262004895 * 0.2)
    assert positions["right_shock"] == pytest.approx(0.5 + 1.7521557320301779 * 0.2)


def test_reflected_shock(sod_run):
    run = read_run(sod_run)
    run.metadata["exact_solution"]["riemann"]["reflection"] = {
        "wall": "right",
        "time": 0.28536276248724923,
        "speed": -1.0101936359910184,
        "state": [0.5093953177438165, 0.0, 0.780386081745511],
    }
    before, after = run.wave_positions(0.28), run.wave_positions(0.4)
    assert "right_shock" in before and "reflected_shock" not in before
    assert "right_shock" not in after
    assert after["reflected_shock"] == pytest.approx(
        1.0 - 1.0101936359910184 * (0.4 - 0.28536276248724923)
    )


def test_missing_exact_solution(sod_run):
    (sod_run / "exact_0001.csv").unlink()
    assert read_run(sod_run).exact() is None
