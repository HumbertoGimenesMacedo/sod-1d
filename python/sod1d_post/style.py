"""Styles of the figures: ``paper`` and ``report``, with text typeset by LaTeX,
labels in English or Portuguese and a restrained palette.

- ``paper``: no title, the width of one or two columns of a journal page,
  saved as vector PDF;
- ``report``: with a title, saved as PNG for documents and web pages.

Every text of a figure comes from ``LABELS``, so that one call of a figure
function gives it in either language; in Portuguese the decimal separator is
the comma.
"""

from __future__ import annotations

from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FuncFormatter  # noqa: E402

#: Widths of one and of two columns, in inches (about 89 mm and 178 mm).
COLUMN_WIDTHS = {1: 3.5, 2: 7.0}

#: The exact solution in near-black, the computed solutions in muted hues and
#: the reference lines in gray.
EXACT_COLOR = "0.1"
SERIES_COLORS = ("#2f5d8a", "#b5523b", "#5b7f4c", "#6c5a8c", "#8c6d31", "#4d8a8a")
REFERENCE_COLOR = "0.55"
MARKERS = ("o", "s", "^", "D", "v", "P")

#: Texts of the figures: (English, Portuguese); ``{}`` fields are filled by
#: ``Style.text``.
LABELS: dict[str, tuple[str, str]] = {
    "x": (r"$x$", r"$x$"),
    "t": (r"$t$", r"$t$"),
    "rho": (r"$\rho(x, t)$", r"$\rho(x, t)$"),
    "u": (r"$u(x, t)$", r"$u(x, t)$"),
    "p": (r"$p(x, t)$", r"$p(x, t)$"),
    "rho_symbol": (r"$\rho$", r"$\rho$"),
    "u_symbol": (r"$u$", r"$u$"),
    "p_symbol": (r"$p$", r"$p$"),
    "exact": ("exact", "exata"),
    "reference": ("reference, {n} cells", "referência, {n} células"),
    "cells": ("{n} cells", "{n} células"),
    "n_cells": (r"number of cells $N$", r"número de células $N$"),
    "l1_error": (r"error in $L^1$", r"erro em $L^1$"),
    "l1_error_rho": (r"error of $\rho$ in $L^1$", r"erro de $\rho$ em $L^1$"),
    "slope": ("slope {order}", "inclinação {order}"),
    "fitted_slope": ("fitted slope {order}", "inclinação ajustada {order}"),
    "cpu_time": ("CPU time (s)", "tempo de CPU (s)"),
    "contact_width": ("width of the contact (cells)", "largura do contato (células)"),
    "defect": (r"$|D_i(t)|$", r"$|D_i(t)|$"),
    "mass": ("mass", "massa"),
    "momentum": ("momentum", "quantidade de movimento"),
    "energy": ("energy", "energia"),
    "contact": ("contact discontinuity", "descontinuidade de contato"),
    "shock": ("shock", "choque"),
    "title_profiles": ("{case}, $t = {t}$", "{case}, $t = {t}$"),
    "title_convergence": ("{case}: convergence in $L^1$", "{case}: convergência em $L^1$"),
    "title_zoom": ("{case}, $t = {t}$: contact and shock", "{case}, $t = {t}$: contato e choque"),
    "title_xt": ("{case}: density in the $x$-$t$ plane", "{case}: densidade no plano $x$-$t$"),
    "title_conservation": ("Conservation defect", "Defeito de conservação"),
    "title_contact_width": (
        "{case}: growth of the contact width",
        "{case}: crescimento da largura do contato",
    ),
    "title_work_precision": ("{case}: error against cost", "{case}: erro contra custo"),
    "sod": ("Sod's problem", "Problema de Sod"),
    "sod_closed": ("Sod's problem between walls", "Problema de Sod entre paredes"),
    "density_wave": ("Density wave", "Onda de densidade"),
    "woodward_colella": ("Woodward-Colella blast waves", "Ondas de explosão de Woodward-Colella"),
    "shu_osher": ("Shu-Osher problem", "Problema de Shu-Osher"),
    "toro_test": ("Toro's test {k}", "Teste {k} de Toro"),
    "title_flux_convergence": (
        r"{case}: error of $\rho$ in $L^1$ with each flux",
        r"{case}: erro de $\rho$ em $L^1$ com cada fluxo",
    ),
    "title_flux_cost": (
        "{case}: error against cost with each flux",
        "{case}: erro contra custo com cada fluxo",
    ),
    "smearing_fluxes": ("fluxes that smear contacts", "fluxos que espalham contatos"),
    "resolving_fluxes": ("fluxes that resolve contacts", "fluxos que resolvem contatos"),
    "sonic_density": ("density near the sonic point", "densidade perto do ponto sônico"),
    "sonic_velocity": ("velocity near the sonic point", "velocidade perto do ponto sônico"),
    "contact_and_shock": ("contact and shock", "contato e choque"),
    "no_entropy_fix": ("Roe, no entropy fix", "Roe, sem correção de entropia"),
    "entropy_fix": ("Roe, entropy fix {delta}", "Roe, correção de entropia {delta}"),
    "title_entropy_fix": (
        "{case}: Roe's flux and the entropy fix",
        "{case}: o fluxo de Roe e a correção de entropia",
    ),
    "title_stationary_contact": (
        "{case}: the nearly stationary contact",
        "{case}: o contato quase estacionário",
    ),
    "first_order": ("first order: HLLC, forward Euler", "primeira ordem: HLLC, Euler explícito"),
    "second_order": ("second order: MUSCL, HLLC, SSP-RK3", "segunda ordem: MUSCL, HLLC, SSP-RK3"),
    "reference_second_order": (
        "reference: second order, {n} cells",
        "referência: segunda ordem, {n} células",
    ),
    "leblanc": ("Leblanc's shock tube", "Tubo de choque de Leblanc"),
    "title_orders": (
        "{case}, $t = {t}$: first and second order",
        "{case}, $t = {t}$: primeira e segunda ordem",
    ),
    "title_orders_convergence": (
        "{case}: first and second order in $L^1$",
        "{case}: primeira e segunda ordem em $L^1$",
    ),
    "title_orders_cost": (
        "{case}: first and second order, error against cost",
        "{case}: primeira e segunda ordem, erro contra custo",
    ),
    "time_step": (r"time step $\Delta t$", r"passo de tempo $\Delta t$"),
    "l1_distance_rho": (
        r"distance of $\rho$ to the reference in $L^1$",
        r"distância de $\rho$ à referência em $L^1$",
    ),
    "theta": (r"$\theta = {theta}$", r"$\theta = {theta}$"),
    "cfl": ("CFL {cfl}", "CFL {cfl}"),
    "backward_euler_cfl": ("backward Euler, CFL {cfl}", "Euler implícito, CFL {cfl}"),
    "implicit_first_order": (
        "first order: Rusanov, analytic Jacobian",
        "primeira ordem: Rusanov, jacobiana analítica",
    ),
    "implicit_second_order": (
        "MUSCL, HLLC, Jacobian by differences",
        "MUSCL, HLLC, jacobiana por diferenças",
    ),
    "explicit_first_order": ("forward Euler, CFL 0.8", "Euler explícito, CFL 0,8"),
    "implicit_backward_euler": ("backward Euler, CFL 5", "Euler implícito, CFL 5"),
    "explicit_second_order": ("SSP-RK3, CFL 0.45", "SSP-RK3, CFL 0,45"),
    "implicit_trapezoidal": ("trapezoidal rule, CFL 2", "regra do trapézio, CFL 2"),
    "first_order_rusanov": ("first order, Rusanov", "primeira ordem, Rusanov"),
    "second_order_hllc": ("MUSCL, HLLC", "MUSCL, HLLC"),
    "title_time_order": (
        r"{case}: order in time of the $\theta$-method",
        r"{case}: ordem no tempo do método $\theta$",
    ),
    "title_large_steps": (
        "{case}, $t = {t}$: backward Euler at large CFL numbers",
        "{case}, $t = {t}$: Euler implícito com números CFL grandes",
    ),
    "title_theta_profiles": (
        r"{case}, $t = {t}$: MUSCL with $\theta = 1$ and $\theta = 1/2$",
        r"{case}, $t = {t}$: MUSCL com $\theta = 1$ e $\theta = 1/2$",
    ),
    "title_implicit_cost": (
        "{case}: explicit and implicit steps, error against cost",
        "{case}: passos explícitos e implícitos, erro contra custo",
    ),
}

#: Names of the numerical fluxes in the figures and in the tables (LaTeX,
#: Markdown), by their names in the input.
FLUX_NAMES: dict[str, tuple[str, str]] = {
    "rusanov": ("Rusanov", "Rusanov"),
    "hll": ("HLL", "HLL"),
    "hllc": ("HLLC", "HLLC"),
    "roe": ("Roe", "Roe"),
    "godunov": ("Godunov", "Godunov"),
    "steger_warming": ("Steger--Warming", "Steger–Warming"),
    "van_leer": ("van Leer", "van Leer"),
    "ausm_plus": ("AUSM+", "AUSM+"),
}

#: Names of the slope limiters of MUSCL in the figures and in the tables
#: (LaTeX, Markdown), by their names in the input.
LIMITER_NAMES: dict[str, tuple[str, str]] = {
    "van_albada": ("van Albada", "van Albada"),
    "minmod": ("minmod", "minmod"),
    "mc": ("MC", "MC"),
    "superbee": ("superbee", "superbee"),
    "van_leer": ("van Leer", "van Leer"),
}


@dataclass(frozen=True)
class Style:
    """Style of a figure: ``kind`` "paper" or "report", ``language`` "en" or
    "pt", text typeset by LaTeX if ``usetex``, and the number of ``columns``
    (1 or 2) of the width."""

    kind: str = "paper"
    language: str = "en"
    usetex: bool = True
    columns: int = 2

    def __post_init__(self) -> None:
        if self.kind not in ("paper", "report"):
            raise ValueError("the kind of style is 'paper' or 'report'")
        if self.language not in ("en", "pt"):
            raise ValueError("the language is 'en' or 'pt'")
        if self.columns not in COLUMN_WIDTHS:
            raise ValueError("a figure has the width of 1 or 2 columns")

    @property
    def width(self) -> float:
        """Width of the figure, in inches."""
        return COLUMN_WIDTHS[self.columns]

    @property
    def suffix(self) -> str:
        """Extension of the files: .pdf for papers, .png for reports."""
        return ".pdf" if self.kind == "paper" else ".png"

    def text(self, key: str, **fields: object) -> str:
        """Text ``key`` of ``LABELS`` in the language of the style."""
        english, portuguese = LABELS[key]
        return (english if self.language == "en" else portuguese).format(**fields)

    def number(self, value: float, digits: int = 6) -> str:
        """A number with ``digits`` significant digits and the decimal separator
        of the language, for use inside math mode."""
        text = f"{value:.{digits}g}"
        return text.replace(".", "{,}") if self.language == "pt" else text

    def with_columns(self, columns: int) -> Style:
        """The same style with another width."""
        return Style(self.kind, self.language, self.usetex, columns)


def _rc(style: Style) -> dict:
    size = 9 if style.kind == "paper" else 10
    return {
        "text.usetex": style.usetex,
        "text.latex.preamble": r"\usepackage{amsmath}",
        "font.family": "serif",
        "font.serif": ["Computer Modern Roman", "DejaVu Serif"],
        "mathtext.fontset": "cm",
        "font.size": size,
        "axes.titlesize": size,
        "axes.labelsize": size,
        "legend.fontsize": size - 1,
        "xtick.labelsize": size - 1,
        "ytick.labelsize": size - 1,
        "axes.linewidth": 0.6,
        "lines.linewidth": 1.0,
        "lines.markersize": 3.0,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.minor.width": 0.4,
        "ytick.minor.width": 0.4,
        "legend.frameon": False,
        "figure.dpi": 100,
        "savefig.dpi": 200,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.03,
    }


@contextmanager
def style_context(style: Style):
    """Context in which the figures follow ``style``."""
    with plt.rc_context(_rc(style)):
        yield


def decimal_ticks(axis, style: Style) -> None:
    """Writes the tick labels of a linear axis with the decimal separator of
    the language (only Portuguese changes them)."""
    if style.language != "pt":
        return

    def label(value: float, _position: int) -> str:
        text = f"{value:.6g}".replace(".", "{,}")
        return f"${text}$" if style.usetex else text.replace("{,}", ",")

    axis.set_major_formatter(FuncFormatter(label))


def save(figure, stem: str | Path, style: Style, title: str | None = None) -> Path:
    """Saves a figure as ``stem`` with the extension of the style; a report
    gets the title. Returns the path of the file."""
    path = Path(stem).with_suffix(style.suffix)
    path.parent.mkdir(parents=True, exist_ok=True)
    with style_context(style):
        if style.kind == "report" and title:
            figure.suptitle(title)
        figure.savefig(path)
    plt.close(figure)
    return path
