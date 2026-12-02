"""Figures of the results: profiles against the exact solution, zooms on the
discontinuities, convergence in space and in time, x-t diagrams,
conservation histories, growth of the contact width and work-precision
diagrams, alone or compared in panels.

Each function returns a matplotlib figure drawn in a ``Style``; ``style.save``
writes it, with the title of a report. Few curves share a panel: the exact
solution and the computed ones, one curve per mesh, or at most four series.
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


def _panels(style: Style, n: int, height: float = 2.1, share: bool = False):
    """n panels side by side for two columns, stacked for one column; a single
    panel two columns wide is taller. With ``share`` the panels have the same
    axes, and only the outer ones are labelled."""
    if n == 1 and style.columns == 2:
        height = max(height, 2.8)
    if style.columns == 2 or n == 1:
        shape, size = (1, n), (style.width, height)
    else:
        shape, size = (n, 1), (style.width, 0.8 * height * n)
    figure, axes = plt.subplots(*shape, figsize=size, squeeze=False, sharex=share, sharey=share)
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


def _log_ticks(axis, values: Sequence[float], style: Style) -> None:
    """Ticks of a logarithmic axis: the powers of ten if the range of
    ``values`` holds two of them, otherwise round values without powers of
    ten; the minor ticks are not labelled."""
    low, high = float(np.min(values)), float(np.max(values))
    if math.floor(math.log10(high)) - math.ceil(math.log10(low)) >= 1:
        axis.set_minor_formatter(NullFormatter())
    else:
        _plain_log_ticks(axis, (low, high), style)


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
    log: Sequence[str] = (),
    legend: str = "best",
) -> plt.Figure:
    """Profiles of ``variables``: the exact solution (or a reference one,
    labelled ``exact_label``) as a line, one computed solution as markers
    (every ``every`` cells) or several as lines; the variables in ``log``
    have a logarithmic axis, for values over several decades. The legend goes
    to the first panel, at the location ``legend`` of matplotlib, or below
    the panels if ``legend`` is ``"below"``."""
    with style_context(style):
        figure, axes = _panels(style, len(variables), height=2.5 if legend == "below" else 2.1)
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
            if name in log:
                ax.set_yscale("log")
                ax.yaxis.set_minor_formatter(NullFormatter())
            else:
                decimal_ticks(ax.yaxis, style)
        if legend == "below":
            handles, labels = axes[0].get_legend_handles_labels()
            figure.legend(handles, labels, loc="outside lower center", ncol=len(labels))
        else:
            axes[0].legend(loc=legend)
    return figure


def zoom(
    series: Sequence[tuple[Solution, str]],
    exact: Solution | None,
    windows: Sequence[tuple[str, tuple[float, float], str]],
    style: Style,
    legend: str = "best",
) -> plt.Figure:
    """Zooms on discontinuities: for each (variable, (a, b), title) a panel of
    the variable on [a, b], with the cell averages as steps. The legend goes
    to the first panel, at the location ``legend`` of matplotlib, or below
    the panels if ``legend`` is ``"below"``."""
    with style_context(style):
        figure, axes = _panels(style, len(windows), height=2.5 if legend == "below" else 2.1)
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
        if legend == "below":
            handles, labels = axes[0].get_legend_handles_labels()
            figure.legend(handles, labels, loc="outside lower center", ncol=len(labels))
        else:
            axes[0].legend(loc=legend)
    return figure


def _error_lines(ax, series) -> float:
    """Draws (x, errors, label) series in logarithmic axes, with markers;
    returns the smallest error."""
    lowest = np.inf
    for i, (x, errors, label) in enumerate(series):
        ax.loglog(
            x,
            errors,
            marker=MARKERS[i % len(MARKERS)],
            ms=3.5,
            mfc="none",
            color=SERIES_COLORS[i % len(SERIES_COLORS)],
            label=label,
        )
        lowest = min(lowest, float(np.min(errors)))
    return lowest


def convergence(
    series: Sequence[tuple[Sequence[float], Sequence[float], str]],
    style: Style,
    slopes: Sequence[float] = (0.5, 1.0),
) -> plt.Figure:
    """Errors against the number of cells, in logarithmic axes, with reference
    lines of the given slopes below the data."""
    with style_context(style):
        figure, (ax,) = _panels(style.with_columns(1), 1, height=2.6)
        lowest = _error_lines(ax, series)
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


def _compared_panels(
    style: Style, groups, xlabel: str, ylabel: str, decorate=None, legend_columns: int = 2
):
    """One subfigure per (title, series) group, side by side for two columns
    and stacked for one, each with its panel and, below the panel, its own
    legend in ``legend_columns`` columns, which can hide no data; the panels
    share their axes. ``decorate(ax, series)``, if given, draws more lines in
    each panel before its legend. Returns the figure and the axes, with the
    series drawn."""
    two = style.columns == 2
    n = len(groups)
    figure = plt.figure(
        figsize=(style.width, 3.0) if two else (style.width, 2.7 * n), layout="constrained"
    )
    subfigures = np.ravel(figure.subfigures(1, n) if two else figure.subfigures(n, 1))
    axes = []
    for subfigure, (title, series) in zip(subfigures, groups, strict=True):
        ax = subfigure.subplots()
        if axes:
            ax.sharex(axes[0])
            ax.sharey(axes[0])
        _error_lines(ax, series)
        if decorate is not None:
            decorate(ax, series)
        ax.set_title(title)
        ax.set_xlabel(xlabel)
        if axes and two:
            ax.tick_params(labelleft=False)
        else:
            ax.set_ylabel(ylabel)
        subfigure.legend(loc="outside lower center", ncol=legend_columns)
        axes.append(ax)
    return figure, axes


def compared_convergence(
    groups: Sequence[tuple[str, Sequence[tuple[Sequence[float], Sequence[float], str]]]],
    style: Style,
) -> plt.Figure:
    """Errors of the density against the number of cells for groups of
    series, one panel per (title, series), on the same axes so that the
    groups compare."""
    with style_context(style):
        figure, axes = _compared_panels(
            style, groups, style.text("n_cells"), style.text("l1_error_rho")
        )
        _fixed_ticks(axes[0].xaxis, np.asarray(groups[0][1][0][0], dtype=float), style)
        _log_ticks(axes[0].yaxis, _all_errors(groups), style)
    return figure


def time_convergence(
    groups: Sequence[tuple[str, Sequence[tuple[Sequence[float], Sequence[float], str]]]],
    style: Style,
    slopes: Sequence[float] = (1.0, 2.0),
) -> plt.Figure:
    """Distances of the density to a reference solution against the time
    step, for groups of (steps, distances, label) series, one panel per
    (title, series) on the same axes; each reference line of the given slopes
    runs below the series whose fitted slope is the nearest."""
    errors = _all_errors(groups)
    steps = np.asarray(groups[0][1][0][0], dtype=float)

    def references(ax, series) -> None:
        fitted = [fitted_exponent(x, e) for x, e, _ in series]
        for j, order in enumerate(slopes):
            nearest = min(range(len(series)), key=lambda i: abs(fitted[i] - order))
            x, e, _ = series[nearest]
            x = np.asarray(x, dtype=float)
            e = np.asarray(e, dtype=float)
            first = int(np.argmin(x))
            ax.loglog(
                x,
                0.4 * e[first] * (x / x[first]) ** order,
                ls=(0, (4, 2)) if j == 0 else (0, (1, 1.5)),
                color=REFERENCE_COLOR,
                lw=0.8,
                label=style.text("slope", order=_slope_text(style, order)),
            )

    with style_context(style):
        figure, axes = _compared_panels(
            style,
            groups,
            style.text("time_step"),
            style.text("l1_distance_rho"),
            decorate=references,
        )
        _log_ticks(axes[0].xaxis, steps, style)
        _log_ticks(axes[0].yaxis, errors, style)
    return figure


def compared_profiles(
    groups: Sequence[tuple[str, Sequence[tuple[Solution, str]]]],
    exact: Solution | None,
    style: Style,
    variable: str = "rho",
) -> plt.Figure:
    """One variable in panels on the same axes, one per (title, series)
    group, each with the exact solution and the computed solutions as lines;
    one legend below the panels, since the series of every panel have the
    same labels."""
    with style_context(style):
        figure, axes = _panels(style, len(groups), height=2.5, share=True)
        for ax, (title, series) in zip(axes, groups, strict=True):
            if exact is not None:
                ax.plot(
                    exact.x, exact[variable], color=EXACT_COLOR, lw=0.9, label=style.text("exact")
                )
            for i, (solution, label) in enumerate(series):
                ax.plot(
                    solution.x,
                    solution[variable],
                    color=SERIES_COLORS[i % len(SERIES_COLORS)],
                    lw=0.9,
                    label=label,
                )
            ax.set_title(title)
            ax.set_xlim(*_domain(series[0][0]))
            ax.margins(y=0.08)
            decimal_ticks(ax.xaxis, style)
            decimal_ticks(ax.yaxis, style)
        for k, ax in enumerate(axes):
            if style.columns == 2 or k == len(axes) - 1:
                ax.set_xlabel(style.text("x"))
            if style.columns == 1 or k == 0:
                ax.set_ylabel(style.text(variable))
            else:
                ax.tick_params(labelleft=False)
        handles, labels = axes[0].get_legend_handles_labels()
        figure.legend(handles, labels, loc="outside lower center", ncol=len(labels))
    return figure


def _all_errors(groups) -> np.ndarray:
    return np.concatenate(
        [np.asarray(e, dtype=float) for _, series in groups for _, e, _ in series]
    )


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


def compared_work_precision(
    groups: Sequence[tuple[str, Sequence[tuple[Sequence[float], Sequence[float], str]]]],
    style: Style,
    legend_columns: int = 2,
) -> plt.Figure:
    """Error of the density against processor time for groups of (seconds,
    errors, label) series, one panel per (title, series), on the same axes;
    the points run from the coarsest mesh, at the upper left, to the finest.
    Long labels need a legend of one column."""
    with style_context(style):
        figure, axes = _compared_panels(
            style,
            groups,
            style.text("cpu_time"),
            style.text("l1_error_rho"),
            legend_columns=legend_columns,
        )
        seconds = np.concatenate(
            [np.asarray(x, dtype=float) for _, series in groups for x, _, _ in series]
        )
        _log_ticks(axes[0].xaxis, seconds, style)
        _log_ticks(axes[0].yaxis, _all_errors(groups), style)
    return figure
