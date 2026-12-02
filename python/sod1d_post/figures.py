"""Figures of the results: profiles against the exact solution, zooms on the
discontinuities, convergence, x-t diagrams, conservation histories, growth of
the contact width and work-precision diagrams.

Each function returns a matplotlib figure drawn in a ``Style``; ``style.save``
writes it, with the title of a report. Few curves share a panel: the exact
solution and the computed ones, or one curve per mesh.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from fractions import Fraction

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter

from .metrics import fitted_exponent
from .results import VARIABLES, Run, Solution
from .style import (
    EXACT_COLOR,
    MARKERS,
    REFERENCE_COLOR,
    SERIES_COLORS,
    Style,
    decimal_ticks,
    style_context,
)


def _panels(style: Style, n: int, height: float = 2.1):
    """n panels side by side for two columns, stacked for one column; a single
    panel two columns wide is taller."""
    if n == 1 and style.columns == 2:
        height = max(height, 2.8)
    if style.columns == 2 or n == 1:
        figure, axes = plt.subplots(1, n, figsize=(style.width, height), squeeze=False)
    else:
        figure, axes = plt.subplots(n, 1, figsize=(style.width, 0.8 * height * n), squeeze=False)
    figure.set_layout_engine("constrained")
    return figure, list(axes.ravel())


def _plain(style: Style, value: float) -> str:
    """A tick label without powers of ten, with the decimal separator of the
    language."""
    text = f"{value:.6g}"
    if style.language == "pt":
        text = text.replace(".", "{,}" if style.usetex else ",")
    return f"${text}$"


def _plain_log_ticks(axis, values: Sequence[float], style: Style) -> None:
    """Ticks of a logarithmic axis at round values (1, 1.5, 2, 3, 4, 5, 6 or 8
    times a power of ten) inside the range of ``values``, labelled without
    powers of ten."""
    low, high = float(np.min(values)), float(np.max(values))
    candidates = sorted(
        m * 10.0**k
        for k in range(math.floor(math.log10(low)) - 1, math.ceil(math.log10(high)) + 1)
        for m in (1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0)
    )
    ticks = [c for c in candidates if 0.999 * low <= c <= 1.001 * high]
    while len(ticks) > 6:
        ticks = ticks[::2]
    _fixed_ticks(axis, ticks, style)


def _fixed_ticks(axis, ticks: Sequence[float], style: Style) -> None:
    """Major ticks at ``ticks`` with plain labels, and unlabelled minor ticks."""
    axis.set_major_locator(FixedLocator(list(ticks)))
    axis.set_major_formatter(FuncFormatter(lambda value, _: _plain(style, value)))
    axis.set_minor_formatter(NullFormatter())


def _domain(solution: Solution) -> tuple[float, float]:
    """Ends of the domain, from the centres of the first and last cells."""
    x = solution.x
    return float(x[0] - 0.5 * (x[1] - x[0])), float(x[-1] + 0.5 * (x[-1] - x[-2]))


def _slope_text(style: Style, order: float) -> str:
    fraction = Fraction(order).limit_denominator(8)
    text = str(fraction) if abs(float(fraction) - order) < 1e-12 else style.number(order, 2)
    return f"${text}$"


def profiles(
    series: Sequence[tuple[Solution, str]],
    exact: Solution | None,
    style: Style,
    variables: Sequence[str] = VARIABLES,
    every: int = 1,
    exact_label: str | None = None,
) -> plt.Figure:
    """Profiles of ``variables``: the exact solution (or a reference one,
    labelled ``exact_label``) as a line, one computed solution as markers
    (every ``every`` cells) or several as lines."""
    with style_context(style):
        figure, axes = _panels(style, len(variables))
        single = len(series) == 1
        label_exact = exact_label if exact_label is not None else style.text("exact")
        for ax, name in zip(axes, variables, strict=True):
            if exact is not None:
                ax.plot(exact.x, exact[name], color=EXACT_COLOR, lw=0.9, label=label_exact)
            for i, (solution, label) in enumerate(series):
                color = SERIES_COLORS[i % len(SERIES_COLORS)]
                if single:
                    ax.plot(
                        solution.x[::every],
                        solution[name][::every],
                        MARKERS[0],
                        ms=2.4,
                        mfc="none",
                        mec=color,
                        mew=0.6,
                        label=label,
                    )
                else:
                    ax.plot(solution.x, solution[name], color=color, lw=0.9, label=label)
            ax.set_xlabel(style.text("x"))
            ax.set_ylabel(style.text(name))
            ax.set_xlim(*_domain(series[0][0]))
            ax.margins(y=0.08)
            decimal_ticks(ax.xaxis, style)
            decimal_ticks(ax.yaxis, style)
        axes[0].legend(loc="best")
    return figure


def zoom(
    series: Sequence[tuple[Solution, str]],
    exact: Solution | None,
    windows: Sequence[tuple[str, tuple[float, float], str]],
    style: Style,
) -> plt.Figure:
    """Zooms on discontinuities: for each (variable, (a, b), title) a panel of
    the variable on [a, b], with the cell averages as steps."""
    with style_context(style):
        figure, axes = _panels(style, len(windows))
        for ax, (name, (a, b), title) in zip(axes, windows, strict=True):
            if exact is not None:
                ax.plot(
                    exact.x,
                    exact[name],
                    color=EXACT_COLOR,
                    lw=0.9,
                    drawstyle="steps-mid",
                    label=style.text("exact"),
                )
            for i, (solution, label) in enumerate(series):
                ax.plot(
                    solution.x,
                    solution[name],
                    color=SERIES_COLORS[i % len(SERIES_COLORS)],
                    lw=0.9,
                    drawstyle="steps-mid",
                    label=label,
                )
            ax.set_xlim(a, b)
            inside = [s[name][(s.x >= a) & (s.x <= b)] for s, _ in series]
            if exact is not None:
                inside.append(exact[name][(exact.x >= a) & (exact.x <= b)])
            low = min(float(np.min(v)) for v in inside)
            high = max(float(np.max(v)) for v in inside)
            ax.set_ylim(low - 0.08 * (high - low), high + 0.08 * (high - low))
            ax.set_xlabel(style.text("x"))
            ax.set_ylabel(style.text(name))
            ax.set_title(title)
            decimal_ticks(ax.xaxis, style)
            decimal_ticks(ax.yaxis, style)
        axes[0].legend(loc="best")
    return figure


def convergence(
    series: Sequence[tuple[Sequence[float], Sequence[float], str]],
    style: Style,
    slopes: Sequence[float] = (0.5, 1.0),
) -> plt.Figure:
    """Errors against the number of cells, in logarithmic axes, with reference
    lines of the given slopes below the data."""
    with style_context(style):
        figure, (ax,) = _panels(style.with_columns(1), 1, height=2.6)
        lowest = np.inf
        for i, (n_cells, errors, label) in enumerate(series):
            ax.loglog(
                n_cells,
                errors,
                marker=MARKERS[i % len(MARKERS)],
                ms=3.5,
                mfc="none",
                color=SERIES_COLORS[i % len(SERIES_COLORS)],
                label=label,
            )
            lowest = min(lowest, float(np.min(errors)))
        n = np.asarray(series[0][0], dtype=float)
        for j, order in enumerate(slopes):
            anchor = 0.5 * lowest * (n[-1] / n[0]) ** order / (1.6**j)
            ax.loglog(
                n,
                anchor * (n / n[0]) ** (-order),
                ls=(0, (4, 2)) if j == 0 else (0, (1, 1.5)),
                color=REFERENCE_COLOR,
                lw=0.8,
                label=style.text("slope", order=_slope_text(style, order)),
            )
        _fixed_ticks(ax.xaxis, n, style)
        ax.set_xlabel(style.text("n_cells"))
        ax.set_ylabel(style.text("l1_error"))
        # Below the axes, where it cannot hide the data or the references.
        figure.legend(loc="outside lower center", ncol=3)
    return figure


def xt_diagram(run: Run, style: Style, variable: str = "rho") -> plt.Figure:
    """A variable in the x-t plane, from the snapshots of a run, in shades of
    gray (darker for larger values)."""
    with style_context(style):
        figure, (ax,) = _panels(style.with_columns(1), 1, height=3.0)
        times = np.array([s.time for s in run.snapshots])
        values = np.array([run.solution(k)[variable] for k in range(len(run.snapshots))])
        edges = np.concatenate(([times[0]], 0.5 * (times[1:] + times[:-1]), [times[-1]]))
        # Rasterized, so that a PDF of a fine run stays small; the axes and the
        # text remain vector graphics.
        mesh = ax.pcolormesh(
            run.faces(), edges, values, cmap="Greys", shading="flat", rasterized=True
        )
        bar = figure.colorbar(mesh, ax=ax, pad=0.02)
        bar.set_label(style.text(variable))
        bar.outline.set_linewidth(0.6)
        ax.set_xlabel(style.text("x"))
        ax.set_ylabel(style.text("t"))
        decimal_ticks(ax.xaxis, style)
        decimal_ticks(ax.yaxis, style)
    return figure


def conservation_history(series: Sequence[tuple[Run, str]], style: Style) -> plt.Figure:
    """|D_i(t)| of mass, momentum and energy at the snapshots, one panel per
    run, with markers when the snapshots are few; values that are exactly zero
    (at t = 0, and some rounding errors) have no place on the logarithmic axis
    and are left out."""
    names = ("mass", "momentum", "energy")
    with style_context(style):
        figure, axes = _panels(style, len(series), height=2.4)
        for ax, (run, title) in zip(axes, series, strict=True):
            times = np.array([s.time for s in run.snapshots])
            defects = np.abs(np.array([s.conservation["defect"] for s in run.snapshots]))
            few = len(times) <= 60
            for i, name in enumerate(names):
                values = np.where(defects[:, i] > 0.0, defects[:, i], np.nan)
                ax.semilogy(
                    times,
                    values,
                    marker=MARKERS[i] if few else None,
                    ms=2.5,
                    mfc="none",
                    lw=0.7,
                    color=SERIES_COLORS[i],
                    label=style.text(name),
                )
            ax.set_xlabel(style.text("t"))
            ax.set_ylabel(style.text("defect"))
            ax.set_title(title)
            decimal_ticks(ax.xaxis, style)
        # The legend of the panel with the fewest snapshots, whose curves have
        # markers if any has.
        fewest = min(range(len(series)), key=lambda i: len(series[i][0].snapshots))
        handles, labels = axes[fewest].get_legend_handles_labels()
        figure.legend(handles, labels, loc="outside lower center", ncol=3)
    return figure


def contact_width(
    times: Sequence[float], widths: Sequence[float], style: Style, reference: float = 0.5
) -> plt.Figure:
    """Width of the contact against time, in logarithmic axes, with the
    fitted power law and a reference slope."""
    t = np.asarray(times, dtype=float)
    w = np.asarray(widths, dtype=float)
    exponent = fitted_exponent(t, w)
    with style_context(style):
        figure, (ax,) = _panels(style.with_columns(1), 1, height=2.6)
        ax.loglog(t, w, MARKERS[0], ms=3.5, mfc="none", color=SERIES_COLORS[0])
        scale = np.exp(np.mean(np.log(w) - exponent * np.log(t)))
        ax.loglog(
            t,
            scale * t**exponent,
            color=SERIES_COLORS[0],
            lw=0.8,
            label=style.text("fitted_slope", order=f"${style.number(exponent, 3)}$"),
        )
        ax.loglog(
            t,
            0.6 * scale * t[0] ** (exponent - reference) * t**reference,
            ls=(0, (4, 2)),
            color=REFERENCE_COLOR,
            lw=0.8,
            label=style.text("slope", order=_slope_text(style, reference)),
        )
        _plain_log_ticks(ax.xaxis, ax.get_xlim(), style)
        _plain_log_ticks(ax.yaxis, ax.get_ylim(), style)
        ax.set_xlabel(style.text("t"))
        ax.set_ylabel(style.text("contact_width"))
        ax.legend(loc="upper left")
    return figure


def work_precision(
    series: Sequence[tuple[Sequence[float], Sequence[float], Sequence[int], str]],
    style: Style,
) -> plt.Figure:
    """Error against processor time, in logarithmic axes, each point marked
    with its number of cells."""
    with style_context(style):
        figure, (ax,) = _panels(style.with_columns(1), 1, height=2.6)
        for i, (seconds, errors, n_cells, label) in enumerate(series):
            color = SERIES_COLORS[i % len(SERIES_COLORS)]
            ax.loglog(
                seconds,
                errors,
                marker=MARKERS[i % len(MARKERS)],
                ms=3.5,
                mfc="none",
                color=color,
                label=label,
            )
            for x, y, n in zip(seconds, errors, n_cells, strict=True):
                ax.annotate(
                    f"${n}$",
                    (x, y),
                    textcoords="offset points",
                    xytext=(4, 3),
                    fontsize="x-small",
                    color=color,
                )
        ax.set_xlabel(style.text("cpu_time"))
        ax.set_ylabel(style.text("l1_error_rho"))
        ax.margins(x=0.15, y=0.15)
        ax.legend(loc="upper right")
    return figure
