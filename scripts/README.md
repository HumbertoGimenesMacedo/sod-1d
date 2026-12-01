# Scripts

Scripts that produce the figures of the documentation.

| Script | Output |
|---|---|
| `exact_riemann.py` | exact solution of a Riemann problem (Toro, chapter 4), as a module and from the command line |
| `readme_figure.py` | figure and animation of the README (`docs/figures/sod_exact_*`) |
| `banner.py` | banner of the README and social preview image (`docs/figures/banner_*`, `social_preview.png`) |

## Requirements

- Python 3.11 or later with numpy, matplotlib and pillow;
- a LaTeX installation with the cm-super fonts and dvipng (the text of the
  figures is typeset by LaTeX).

## Usage

From the root of the repository:

```sh
# exact solution of Sod's problem at t = 0.2 on 400 cells, written to sod.csv
python scripts/exact_riemann.py --left 1 0 1 --right 0.125 0 0.1 --time 0.2 --output sod.csv

python scripts/readme_figure.py                     # figures and animations of the README
python scripts/readme_figure.py --static-only       # figures only
python scripts/banner.py                            # banner and social preview
```

`python scripts/exact_riemann.py --help` lists the options of the exact solver:
the left and right states (density, velocity, pressure), the time, the ratio of
specific heats, the position of the discontinuity, the interval and the number
of cells. The CSV file has the columns `x, rho, u, p` at the centers of the
cells, with 17 significant digits.

The exact solver reproduces the star-region values of Toro's Table 4.3 and
agrees with the independent `sodshock` package to round-off.
