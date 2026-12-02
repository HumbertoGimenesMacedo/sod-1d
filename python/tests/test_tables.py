"""Tests of the LaTeX and Markdown tables."""

from sod1d_post.tables import Column, Table, convergence_table, write_table


def test_convergence_table():
    table = convergence_table(
        [100, 200, 400],
        {"rho": [2.2e-2, 1.55e-2, 1.018e-2], "p": [1.97e-2, 1.215e-2, 7.36e-3]},
        {"rho": [0.506, 0.603], "p": [0.69, 0.72]},
    )
    latex = table.latex()
    lines = latex.splitlines()
    assert lines[0] == r"\begin{tabular}{rrrrr}"
    assert [lines[1], lines[3], lines[-2]] == [r"\toprule", r"\midrule", r"\bottomrule"]
    assert lines[4] == r"$100$ & $2.20 \times 10^{-2}$ & --- & $1.97 \times 10^{-2}$ & --- \\"
    assert lines[6].endswith(r"$0.60$ & $7.36 \times 10^{-3}$ & $0.72$ \\")
    markdown = table.markdown().splitlines()
    assert len(markdown) == 5 and markdown[1] == "|---:|---:|---:|---:|---:|"
    assert markdown[2] == "| 100 | 2.20e-2 | — | 1.97e-2 | — |"


def test_portuguese_numbers():
    table = convergence_table([10, 20], {"u": [0.5, 0.25]}, {"u": [1.0]}, language="pt")
    assert "ordem" in table.latex()
    assert r"$5{,}00 \times 10^{-1}$" in table.latex()
    assert "| 20 | 2,50e-1 | 1,00 |" in table.markdown()


def test_rounding_to_the_next_power():
    table = Table([Column("x", "x", "sci")])
    table.add_row([9.996e-3])
    assert r"$1.00 \times 10^{-2}$" in table.latex()


def test_written_files(tmp_path):
    table = Table([Column("$N$", "N", "int"), Column("$w$", "w", "fixed2")])
    table.add_row([4, 1.234])
    paths = write_table(table, tmp_path / "t")
    assert [p.suffix for p in paths] == [".tex", ".md"]
    assert "1.23" in paths[1].read_text()


def test_text_column():
    table = Table([Column("flux", "flux", "text"), Column("$e$", "e", "sci")])
    table.add_row([("Steger--Warming", "Steger–Warming"), 2.5e-3])
    table.add_row(["Roe", None])
    latex = table.latex().splitlines()
    assert latex[0] == r"\begin{tabular}{lr}"
    assert latex[4] == r"Steger--Warming & $2.50 \times 10^{-3}$ \\"
    assert latex[5] == r"Roe & --- \\"
    markdown = table.markdown().splitlines()
    assert markdown[1] == "|:---|---:|"
    assert markdown[2:] == ["| Steger–Warming | 2.50e-3 |", "| Roe | — |"]
