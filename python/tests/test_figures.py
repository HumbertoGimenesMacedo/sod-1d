"""The figures are drawn in both styles and languages (without LaTeX, which
the test machines may not have)."""

import numpy as np
import pytest

from sod1d_post import figures
from sod1d_post.metrics import fitted_exponent
from sod1d_post.results import read_run
from sod1d_post.style import Style, save


@pytest.fixture(params=[("paper", "en"), ("report", "pt")])
def style(request):
    return Style(request.param[0], request.param[1], usetex=False)


def written(figure, path, style):
    file = save(figure, path, style, "title")
    assert file.exists() and file.stat().st_size > 1000
    return file


def test_profiles_and_zoom(sod_run, style, tmp_path):
    run = read_run(sod_run)
    written(
        figures.profiles([(run.solution(), "200")], run.exact(), style, every=2),
        tmp_path / "a",
        style,
    )
    written(
        figures.profiles(
            [(run.solution(0), "t1"), (run.solution(), "t2")], None, style, variables=("rho",)
        ),
        tmp_path / "b",
        style,
    )
    written(
        figures.zoom(
            [(run.solution(), "200")], run.exact(), [("rho", (0.6, 0.75), "contact")], style
        ),
        tmp_path / "c",
        style,
    )


def test_convergence_and_cost(style, tmp_path):
    n = np.array([100, 200, 400, 800])
    written(
        figures.convergence([(n, 0.3 * n**-0.6, "rho"), (n, 2.0 / n, "p")], style),
        tmp_path / "a",
        style,
    )
    written(
        figures.work_precision([(1e-6 * n**2, 0.3 * n**-0.6, n, "Rusanov")], style),
        tmp_path / "b",
        style,
    )
    t = np.linspace(0.05, 0.2, 10)
    assert fitted_exponent(t, 30 * np.sqrt(t)) == pytest.approx(0.5)
    written(figures.contact_width(t, 30 * np.sqrt(t), style), tmp_path / "c", style)


def test_xt_and_conservation(sod_run, style, tmp_path):
    run = read_run(sod_run)
    written(figures.xt_diagram(run, style), tmp_path / "a", style)
    written(
        figures.conservation_history([(run, "Sod"), (run, "copy")], style), tmp_path / "b", style
    )


def test_styles():
    with pytest.raises(ValueError):
        Style("poster")
    with pytest.raises(ValueError):
        Style(language="fr")
    assert Style(language="pt").number(0.25) == "0{,}25"
    assert Style(columns=1).width < Style().width
    assert Style("report").suffix == ".png" and Style("paper").suffix == ".pdf"
