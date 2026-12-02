"""Tables of errors, orders and metrics, in LaTeX (booktabs) and in Markdown.

A ``Table`` holds columns of numbers, or of names, with their kind of
formatting and renders them as a LaTeX ``tabular`` with the rules of the
booktabs package (``\\toprule``, ``\\midrule``, ``\\bottomrule``) or as a
Markdown table. Missing values (None), such as the order of the coarsest mesh,
are written as a dash.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path

#: A value of a table: a number, a name (or a pair of names, in LaTeX and in
#: Markdown), or None for a dash.
Value = float | int | str | tuple[str, str] | None


@dataclass(frozen=True)
class Column:
    """A column: its header in LaTeX and in Markdown, and how its values are
    written: ``"int"``, ``"sci"`` (three significant digits with a power of
    ten), ``"fixed2"`` or ``"fixed3"`` (decimals), or ``"text"``: a name,
    aligned to the left, given as one string or as a pair (LaTeX, Markdown)."""

    latex: str
    markdown: str
    kind: str = "sci"


@dataclass
class Table:
    """Rows of numbers under a list of columns."""

    columns: list[Column]
    rows: list[list[Value]] = field(default_factory=list)
    decimal_comma: bool = False

    def add_row(self, values: Sequence[Value]) -> None:
        """Appends a row, with one value per column."""
        if len(values) != len(self.columns):
            raise ValueError(f"a row has {len(self.columns)} values, not {len(values)}")
        self.rows.append(list(values))

    def latex(self) -> str:
        """The table as a LaTeX tabular with booktabs rules."""
        lines = [
            r"\begin{tabular}{" + "".join(_align(c) for c in self.columns) + "}",
            r"\toprule",
            " & ".join(c.latex for c in self.columns) + r" \\",
            r"\midrule",
        ]
        for row in self.rows:
            cells = [
                _latex_value(v, c.kind, self.decimal_comma)
                for v, c in zip(row, self.columns, strict=True)
            ]
            lines.append(" & ".join(cells) + r" \\")
        lines += [r"\bottomrule", r"\end{tabular}"]
        return "\n".join(lines) + "\n"

    def markdown(self) -> str:
        """The table in Markdown, with the numbers aligned to the right."""
        lines = [
            "| " + " | ".join(c.markdown for c in self.columns) + " |",
            "|" + "|".join(":---" if c.kind == "text" else "---:" for c in self.columns) + "|",
        ]
        for row in self.rows:
            cells = [
                _markdown_value(v, c.kind, self.decimal_comma)
                for v, c in zip(row, self.columns, strict=True)
            ]
            lines.append("| " + " | ".join(cells) + " |")
        return "\n".join(lines) + "\n"


def _align(column: Column) -> str:
    return "l" if column.kind == "text" else "r"


def _split(value: float) -> tuple[str, int]:
    """Mantissa with three significant digits and exponent of ten."""
    if value == 0.0:
        return "0", 0
    exponent = math.floor(math.log10(abs(value)))
    mantissa = value / 10.0**exponent
    if round(abs(mantissa), 2) >= 10.0:
        mantissa /= 10.0
        exponent += 1
    return f"{mantissa:.2f}", exponent


def _fixed(value: float, kind: str) -> str:
    return f"{value:.{2 if kind == 'fixed2' else 3}f}"


def _latex_value(value, kind: str, comma: bool) -> str:
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return "---"
    if kind == "text":
        return value[0] if isinstance(value, tuple) else str(value)
    if kind == "int":
        return f"${int(value)}$"
    if kind == "sci":
        mantissa, exponent = _split(float(value))
        text = mantissa if exponent == 0 else rf"{mantissa} \times 10^{{{exponent}}}"
    else:
        text = _fixed(float(value), kind)
    if comma:
        text = text.replace(".", "{,}")
    return f"${text}$"


def _markdown_value(value, kind: str, comma: bool) -> str:
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return "—"
    if kind == "text":
        return value[1] if isinstance(value, tuple) else str(value)
    if kind == "int":
        return str(int(value))
    if kind == "sci":
        mantissa, exponent = _split(float(value))
        text = mantissa if exponent == 0 else f"{mantissa}e{exponent}"
    else:
        text = _fixed(float(value), kind)
    return text.replace(".", ",") if comma else text


def convergence_table(
    n_cells: Sequence[int],
    errors: dict[str, Sequence[float]],
    orders: dict[str, Sequence[float]],
    language: str = "en",
) -> Table:
    """Errors in L1 and observed orders, one row per mesh and two columns per
    variable; the coarsest mesh has no order."""
    symbols = {"rho": r"\rho", "u": "u", "p": "p"}
    names = {"rho": "ρ", "u": "u", "p": "p"}
    order_word = "order" if language == "en" else "ordem"
    columns = [Column("$N$", "N", "int")]
    for name in errors:
        columns.append(Column(rf"$\|e_{{{symbols[name]}}}\|_1$", f"‖e_{names[name]}‖₁", "sci"))
        columns.append(Column(order_word, order_word, "fixed2"))
    table = Table(columns, decimal_comma=language == "pt")
    for k, n in enumerate(n_cells):
        row: list[Value] = [n]
        for name in errors:
            row.append(errors[name][k])
            row.append(None if k == 0 else orders[name][k - 1])
        table.add_row(row)
    return table


def write_table(table: Table, stem: str | Path, markdown: bool = True) -> list[Path]:
    """Writes ``stem.tex`` and, if ``markdown``, ``stem.md``; returns the paths."""
    stem = Path(stem)
    stem.parent.mkdir(parents=True, exist_ok=True)
    paths = [stem.with_suffix(".tex")]
    paths[0].write_text(table.latex(), encoding="utf-8")
    if markdown:
        paths.append(stem.with_suffix(".md"))
        paths[1].write_text(table.markdown(), encoding="utf-8")
    return paths
