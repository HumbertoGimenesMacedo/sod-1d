# Post-processing

The Python package `sod1d_post`, in [`python/`](../python), reads the results
of sod1d ([docs/output.md](output.md)), computes metrics of the solutions,
draws figures for papers and reports and writes LaTeX tables. One command
regenerates every figure and table of [`docs/verification`](verification).

## Contents

- [Installation](#installation)
- [Commands](#commands)
- [Regenerating the verification](#regenerating-the-verification)
- [Styles of the figures](#styles-of-the-figures)
- [Metrics](#metrics)
- [Using the package](#using-the-package)
- [Tests](#tests)

## Installation

The package needs Python 3.11 or later, numpy and matplotlib; the text of the
figures is typeset by LaTeX (with the cm-super fonts and dvipng), and
`--no-latex` draws it without LaTeX. From the root of the repository:

```sh
pip install -e python              # or: export PYTHONPATH=python
```

## Commands

```sh
fpm run -- run cases/sod.nml       # results in results/sod
fpm run -- exact cases/sod.nml     # exact solution in the same folder
python -m sod1d_post metrics results/sod
python -m sod1d_post plot results/sod --language pt
```

| Command | Action |
|---|---|
| `metrics FOLDER [--snapshot K]` | prints the errors and the conservation defect of snapshot K (the last by default) and, for a Riemann problem whose exact solution is in the folder, the position, width and overshoots of each discontinuity |
| `plot FOLDER [--snapshot K] [--output FILE] [--style paper\|report] [--language en\|pt] [--columns 1\|2] [--no-latex]` | profiles of density, velocity and pressure against the exact solution |
| `regenerate [--solver PATH] [--output DIR] [--work DIR] [--style paper\|report\|both] [--language en\|pt] [--no-latex] [--quick]` | runs the studies of the verification and writes their figures and tables |

After `pip install -e python` the same commands are also available as
`sod1d-post`.

## Regenerating the verification

```sh
python -m sod1d_post regenerate
```

runs sod1d on the cases of [`cases/`](../cases), with the overrides of each
study, and `sod1d exact` on the same meshes and times, in `build/post`; then
it writes to `docs/verification` the figures in the report style (PNG), the
same figures in the paper style (PDF, which the repository does not keep), the
tables in LaTeX and in Markdown, and `README.md`, which shows them. The
executable is `--solver PATH`, or the environment variable `SOD1D`, or else
the release build of fpm, which the command builds if needed. The studies
take some minutes, most of them in the second-order references on 6400
cells:

| Study | Runs | Output |
|---|---|---|
| Sod's problem | 100 to 1600 cells, $t = 0.2$ | profiles, zoom on the contact and the shock, convergence in $L^1$, error against processor time, metrics of the discontinuities |
| Growth of the contact width | 1600 cells, 40 snapshots | width of the contact against time |
| Density wave | 50 to 800 cells, one period | convergence in $L^1$ |
| Closed tube | 400 cells to $t = 2$, 200 snapshots; 100 to 1600 cells at $t = 0.4$ | density in the $x$-$t$ plane, conservation defect, wall heating |
| Woodward–Colella, Shu–Osher | 800 cells against 12800 cells | density profiles |
| Numerical fluxes on Sod's problem | the eight fluxes, 100 to 1600 cells | convergence in $L^1$ and error against processor time, in two panels of four fluxes; errors, orders, widths of the discontinuities and processor time on the finest mesh |
| Toro's tests | the eight fluxes, 100 cells, CFL 0.9 | $L^1$ errors of the density (a dash for a run that stops); Roe's flux with and without the entropy fix in test 1; HLL and HLLC at the contact of test 5 |
| Second order on a smooth flow | the density wave, 50 to 800 cells, at first order and with MUSCL and each limiter, and in the differentiable mode | convergence at both orders; error on the finest mesh and observed order of each scheme |
| Second order on Sod's problem | 100 to 1600 cells at both orders, with the HLLC flux; on the two finest meshes, MUSCL with each limiter and with the conservative and characteristic variables | zoom on the contact and the shock, convergence and error against processor time at both orders; convergence table; errors, orders, widths and processor time of each variant |
| Leblanc's shock tube | 450 to 3600 cells at both orders | density, velocity and pressure on 900 cells, density and pressure on logarithmic axes; convergence table |
| The positivity limiter | Leblanc's shock tube (900 cells) and Toro's test 2 (100 cells) with every set of variables and every limiter, with and without the limiter | how each run ends: without halved steps, with halvings, or failing at a step |
| Toro's tests at second order | the five tests on 100 cells with MUSCL (CFL 0.45) | errors of the density at both orders and their ratio |
| Woodward–Colella and Shu–Osher at second order | 800 cells at both orders against MUSCL on 6400 cells | density profiles |
| Order in time of the θ-method | the density wave on 100 cells to $t = 0.25$ with 10 to 160 prescribed steps, by backward Euler and the trapezoidal rule, at first order (analytic Jacobian) and with MUSCL (Jacobian by differences), against SSP-RK3 with 4000 steps on the same mesh | distance of the density to the reference against the time step, in two panels; distances and observed orders |
| Backward Euler at large steps | Sod's problem on 400 cells at CFL 1 to 20, first order with the Rusanov flux, and forward Euler at CFL 0.8 | profiles at CFL 1, 5 and 20; steps, Newton iterations, halvings, errors and processor time |
| The trapezoidal rule against backward Euler | Sod's problem on 400 cells with MUSCL and the HLLC flux at CFL 2, 5 and 10 | density in three panels; steps, Newton iterations, halvings, error and total variation of the density, processor time |
| Cost of the implicit steps | Sod's problem on 100 to 1600 cells: forward and backward Euler at first order, SSP-RK3 and the trapezoidal rule with MUSCL | error against processor time, in two panels |

`--quick` runs the same studies on coarse meshes, for the tests.

## Styles of the figures

| Style | Use | Title | File |
|---|---|---|---|
| `paper` | articles | none (the caption of the article holds it) | vector PDF |
| `report` | reports, web pages | above the figure | PNG, 200 dpi |

Both have the width of one column (3.5 in) or of two (7 in) of a journal page,
text typeset by LaTeX in the size of the captions, the exact or reference
solution in near-black, the computed solutions in a few muted hues, reference
lines in gray and the $x$-$t$ diagrams in shades of gray. Every text comes in
English or Portuguese (`--language pt`), with the decimal comma in
Portuguese.

## Metrics

The metrics act on cell averages $v_j$ in the cells
$[x_{j-1/2}, x_{j+1/2}]$ of widths $\Delta x_j$.

Norms and orders: the norms $\|e\|_1 = \sum_{j=1}^{N} \Delta x_j |e_j|$,
$\|e\|_2$ and $\|e\|_\infty$ of the errors, as in `run.json`, and the observed
order between meshes of $N_k$ and $N_{k+1}$ cells,

$$
r_k = \frac{\log\bigl(e_k / e_{k+1}\bigr)}{\log\bigl(N_{k+1} / N_k\bigr)}.
$$

A discontinuity between the states $v_L$ and $v_R$ is examined in a window
$[a, b]$ that holds no other wave: from the midpoint to the previous wave to
the midpoint to the next one, at their exact positions (`wave_windows`).

- Position, by equal areas: the jump from $v_L$ to $v_R$ at $x_d$ has the
  same integral over the window as the profile,
  $$
  x_d = a + \frac{\sum_{j} \Delta x_j\, v_j - v_R\,(b - a)}{v_L - v_R}.
  $$
  It is exact for the exact cell averages of a jump.
- Width: with $\theta_j = (v_j - v_R)/(v_L - v_R)$, the distance in cells
  between the outermost points where $\theta$ crosses $0.9$ and $0.1$,
  interpolated linearly between the centres of the cells. A jump that falls
  on a face has the width $0.8$; a profile
  $\frac12\bigl(1 - \tanh((x - x_d)/\delta)\bigr)$ has
  $2\,\mathrm{artanh}(0.8)\,\delta \approx 2.20\,\delta$.
- Overshoot and undershoot: how far the profile goes above
  $\max(v_L, v_R)$ and below $\min(v_L, v_R)$, relative to $|v_L - v_R|$, in
  the cells within $2w + 3$ cells of $x_d$, $w$ being the width.

Other metrics:

- entropy error: the $L^1$ norm of the error of $s = \ln(p/\rho^\gamma)$;
- wall heating, in the cells next to a wall: the largest excess
  $e/e^{\mathrm{exact}} - 1$ of the internal energy $e = p/((\gamma-1)\rho)$
  and the smallest defect $\rho/\rho^{\mathrm{exact}} - 1$ of the density;
- growth of the contact width: the exponent $\beta$ of the least-squares fit
  $w(t) = c\, t^\beta$ of the widths at the snapshots; the numerical diffusion
  of a first-order scheme gives $\beta = 1/2$.

## Using the package

```python
from sod1d_post.results import read_run
from sod1d_post.metrics import discontinuity, wave_windows
from sod1d_post.figures import profiles
from sod1d_post.style import Style, save

run = read_run("results/sod")             # run.json, snapshots, mesh
solution, exact = run.solution(), run.exact()
positions = run.wave_positions(solution.time)
windows = wave_windows(positions, (run.faces()[0], run.faces()[-1]))
star = run.riemann["star"]
contact = discontinuity(run.faces(), solution.rho, windows["contact"],
                        star["density_left"], star["density_right"])
print(contact.position, contact.width_cells)

style = Style("paper", "en", columns=2)
save(profiles([(solution, "400 cells")], exact, style), "sod_profiles", style)
```

| Module | Contents |
|---|---|
| `results` | `read_solution`, `read_run`, `Run` (configuration, snapshots, solutions, exact solutions, faces, errors, wave positions, steps and Newton iterations), `mesh_faces` |
| `metrics` | `norms`, `observed_orders`, `fitted_exponent`, `discontinuity`, `wave_windows`, `entropy`, `entropy_error`, `internal_energy`, `wall_heating` |
| `figures` | `profiles` (with logarithmic axes for chosen variables), `zoom`, `convergence`, `xt_diagram`, `conservation_history`, `contact_width`, `work_precision`, `compared_convergence`, `compared_work_precision`, `time_convergence` (errors against the time step), `compared_profiles` (one variable in panels) |
| `style` | `Style`, `save`, the palette, the labels in English and Portuguese, and the names of the fluxes and of the limiters |
| `tables` | `Table`, `Column`, `convergence_table`, `write_table` (LaTeX with booktabs, and Markdown) |
| `studies` | `Solver`, `find_solver`, `regenerate` |

## Tests

```sh
pip install -e "python[test]"
pytest python
SOD1D=$(fpm run --profile release --runner echo | tail -1) pytest python
```

The metrics are checked on synthetic profiles of known position and width
(sharp jumps cutting a cell anywhere, tanh profiles, linear ramps, profiles
with overshoots), the figures are drawn in both styles and languages, and the
tables are compared line by line. With `SOD1D` set to the executable of
sod1d, a quick regeneration of the verification runs as well.
