# Scripts

Scripts that produce the figures of the documentation.

| Script | Output |
|---|---|
| `exact_riemann.py` | exact solution of a Riemann problem (Toro, chapter 4), as a module and from the command line |
| `readme_figure.py` | figure and animation at the top of the README: Sod's problem solved by Sod-1D against the exact solution (`docs/figures/sod_*`) |
| `gallery.py` | gallery of the README: Sod's problem and Toro's five tests against the exact solutions, the eight fluxes on Toro's test 5, the first and the second order on Sod's problem, the density wave and Leblanc's shock tube, the blast waves of Woodward and Colella and the problem of Shu and Osher at both orders, and the closed tube (`docs/figures/riemann_problems_*`, `fluxes_*`, `second_order_*`, `blast_waves_*`, `closed_tube_*`) |
| `readme_theme.py` | colors of the light and dark versions of the figures, shared by the scripts, and access to the solver |
| `banner.py` | banner of the README and social preview image (`docs/figures/banner_*`, `social_preview.png`) |

Every figure has a light and a dark version, and GitHub shows the one that
matches the theme of the reader.

## Requirements

- Python 3.11 or later with numpy, matplotlib and pillow;
- a LaTeX installation with the cm-super fonts and dvipng (the text of the
  figures is typeset by LaTeX);
- for `readme_figure.py` and `gallery.py`, which run the solver: sod1d built
  with fpm (or the environment variable `SOD1D` naming its executable) and
  the package `sod1d_post` of [`python/`](../python), installed or not.

## Usage

From the root of the repository:

```sh
# exact solution of Sod's problem at t = 0.2 on 400 cells, written to sod.csv
python scripts/exact_riemann.py --left 1 0 1 --right 0.125 0 0.1 --time 0.2 --output sod.csv

fpm build --profile release                         # the solver that the next two scripts run
python scripts/readme_figure.py                     # figure and animation at the top of the README
python scripts/readme_figure.py --static-only       # figure only
python scripts/gallery.py                           # gallery of the README, a few minutes
python scripts/banner.py                            # banner and social preview
```

`python scripts/exact_riemann.py --help` lists the options of the exact solver:
the left and right states (density, velocity, pressure), the time, the ratio of
specific heats, the position of the discontinuity, the interval and the number
of cells. The CSV file has the columns `x, rho, u, p` at the centers of the
cells, with 17 significant digits.

The exact solver reproduces the star-region values of Toro's Table 4.3 and
agrees with the independent `sodshock` package to round-off.
