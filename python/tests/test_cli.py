"""Tests of the command line on a synthetic results folder, and of the
regeneration of the studies with the solver, when it is available."""

import os
from pathlib import Path

import pytest

from sod1d_post.__main__ import main
from sod1d_post.studies import Solver, regenerate

ROOT = Path(__file__).resolve().parents[2]


def test_metrics(sod_run, capsys):
    assert main(["metrics", str(sod_run)]) == 0
    out = capsys.readouterr().out
    assert "snapshot 1: t = 0.2" in out
    assert "contact: position" in out and "right_shock: position" in out


def test_plot(sod_run, tmp_path):
    assert main(["plot", str(sod_run), "--no-latex", "--output", str(tmp_path / "p")]) == 0
    assert (tmp_path / "p.png").exists()


def test_missing_folder(tmp_path, capsys):
    assert main(["metrics", str(tmp_path / "none")]) == 1
    assert "sod1d-post:" in capsys.readouterr().err


@pytest.mark.skipif(not os.environ.get("SOD1D"), reason="set SOD1D to the executable of sod1d")
def test_quick_regeneration(tmp_path):
    written = regenerate(
        Solver(Path(os.environ["SOD1D"]).resolve(), ROOT),
        tmp_path / "work",
        tmp_path / "out",
        kinds=("report",),
        usetex=False,
        quick=True,
    )
    names = {p.name for p in written}
    assert {"sod_profiles.png", "sod_convergence.tex", "sod_metrics.md", "README.md"} <= names
    assert {"fluxes_sod_convergence.png", "fluxes_sod.md", "toro_errors.tex"} <= names
    assert {
        "second_order_density_wave.png",
        "second_order_sod_zoom.png",
        "second_order_sod_variants.md",
        "leblanc.png",
        "leblanc_convergence.tex",
        "toro_second_order.md",
        "second_order_shu_osher.png",
    } <= names
    assert {
        "implicit_time_order.png",
        "implicit_time_order_first.md",
        "implicit_time_order_second.tex",
        "implicit_sod_profiles.png",
        "implicit_sod_steps.md",
        "implicit_theta_profiles.png",
        "implicit_theta_sod.tex",
        "implicit_work_precision.png",
    } <= names
    readme = (tmp_path / "out" / "README.md").read_text()
    assert "## Closed tube" in readme and "sod_closed_xt.png" in readme
    # The Roe flux fails in Toro's test 2; the study reports it and goes on.
    assert "## Toro's tests" in readme and "the Roe flux stops in test 2" in readme
    # Without the positivity limiter some reconstructions fail; the study
    # reports them and goes on.
    assert "## Leblanc's shock tube" in readme and "## The positivity limiter" in readme
    assert "## Order in time of the θ-method" in readme
    assert "## Cost of the implicit steps" in readme
    assert "fails at step" in (tmp_path / "out" / "positivity_limiter.md").read_text()
