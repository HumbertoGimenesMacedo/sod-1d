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
    # Logarithmic axes for the density and the pressure, legend below.
    figure = figures.profiles(
        [(run.solution(0), "t1"), (run.solution(), "t2")],
        run.exact(),
        style,
        log=("rho", "p"),
        legend="below",
    )
    scales = [ax.get_yscale() for ax in figure.axes]
    assert scales == ["log", "linear", "log"]
    assert len(figure.legends) == 1
    written(figure, tmp_path / "d", style)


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


def test_compared_panels(sod_run, style, tmp_path):
    n = np.array([100, 200, 400, 800])
    groups = [
        ("first", [(n, 0.3 * n**-0.6, "A"), (n, 0.2 * n**-0.6, "B")]),
        ("second", [(n, 0.1 * n**-0.6, "C"), (n, 0.15 * n**-0.7, "D")]),
    ]
    for columns in (1, 2):
        panel_style = style.with_columns(columns)
        written(
            figures.compared_convergence(groups, panel_style), tmp_path / f"a{columns}", panel_style
        )
        costs = [(title, [(1e-6 * n**2, e, label) for _, e, label in s]) for title, s in groups]
        written(
            figures.compared_work_precision(costs, panel_style),
            tmp_path / f"b{columns}",
            panel_style,
        )
    run = read_run(sod_run)
    figure = figures.zoom(
        [(run.solution(), "a"), (run.solution(0), "b")],
        run.exact(),
        [("rho", (0.6, 0.75), "contact"), ("u", (0.6, 0.75), "contact")],
        style,
        legend="below",
    )
    assert len(figure.legends) == 1 and not figure.axes[0].get_legend()
    written(figure, tmp_path / "c", style)


def test_time_convergence_and_compared_profiles(sod_run, style, tmp_path):
    steps = 0.25 / np.array([10, 20, 40, 80])
    groups = [
        ("first", [(steps, 2.0 * steps, "A"), (steps, 3.0 * steps**2, "B")]),
        ("second", [(steps, 1.5 * steps, "C"), (steps, 2.0 * steps**2, "D")]),
    ]
    for columns in (1, 2):
        panel_style = style.with_columns(columns)
        figure = figures.time_convergence(groups, panel_style)
        # Each panel has its two series and the two reference slopes.
        assert all(len(ax.get_lines()) == 4 for ax in figure.axes)
        written(figure, tmp_path / f"a{columns}", panel_style)
    run = read_run(sod_run)
    figure = figures.compared_profiles(
        [
            ("CFL 2", [(run.solution(), "a"), (run.solution(0), "b")]),
            ("CFL 5", [(run.solution(), "a")]),
        ],
        run.exact(),
        style,
    )
    assert len(figure.axes) == 2 and len(figure.legends) == 1
    assert len(figure.axes[0].get_lines()) == 3
    written(figure, tmp_path / "b", style)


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
