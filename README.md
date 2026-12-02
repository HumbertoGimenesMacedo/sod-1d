<div align="center">

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/banner_dark.png">
  <img alt="Sod-1D: shock tubes and Riemann problems for the one-dimensional Euler equations" src="docs/figures/banner_light.png" width="100%">
</picture>

[![CI](https://github.com/HumbertoGimenesMacedo/sod-1d/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/HumbertoGimenesMacedo/sod-1d/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)
[![Fortran 2018](https://img.shields.io/badge/Fortran-2018-734f96?logo=fortran&logoColor=white)](https://fortran-lang.org)
[![Build: fpm](https://img.shields.io/badge/build-fpm-6e40c9)](https://fpm.fortran-lang.org)
[![Python 3.11+](https://img.shields.io/badge/post--processing-Python%203.11%2B-3776ab?logo=python&logoColor=white)](python)
[![Status: in development](https://img.shields.io/badge/status-in%20development-orange)](ROADMAP.md)

[Gallery](#gallery) · [Quick start](#quick-start) · [Usage](#usage) · [Features](#features-and-roadmap) · [Verification](#verification) · [Documentation](#documentation)

</div>

**Sod-1D** is a finite-volume solver for the one-dimensional Euler equations
of gas dynamics, written in modern Fortran. It solves shock tubes and Riemann
problems, in open and closed tubes, with eight numerical fluxes, from
Godunov's exact Riemann solver to HLLC, Roe and AUSM+, at first order or at
second order with MUSCL reconstruction, slope limiters, a
positivity-preserving limiter and strong-stability-preserving Runge–Kutta
methods, and it compares every result with the exact solution given by its
own exact Riemann solver. A Python package measures the shocks and contacts
and draws the figures of the verification. Implicit integration, two gases
and a discrete adjoint come next, phase by phase, as the
[roadmap](ROADMAP.md) describes.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/figures/sod_dark.gif">
    <img alt="Sod's problem solved by Sod-1D against the exact solution: density in the x-t plane and profiles of density, velocity and pressure" src="docs/figures/sod_light.gif" width="100%">
  </picture>
</p>

<p align="center"><em>Sod's problem solved by Sod-1D (first-order scheme, HLLC flux, 200 cells)
against the exact solution. Top: the computed density in the x–t plane, with the paths of the
exact waves over it: the rarefaction fan (white), the contact (dashed) and the shock. Bottom:
density, velocity and pressure; the dots are the cell averages computed by Sod-1D, the lines the
exact solution.</em></p>

## Highlights

- **Exact solutions.** The exact Riemann solver of Toro [3, ch. 4], with one
  ratio of specific heats per side, the reflection of a shock at a wall and
  exact cell averages, checked against Toro's tables and an independent
  package.
- **Eight numerical fluxes.** Rusanov, HLL, HLLC, Roe with Harten's entropy
  fix, Godunov, Steger–Warming, van Leer and AUSM+; all but Godunov's have
  smooth versions for differentiation, and four have analytic Jacobians.
- **Second order.** MUSCL reconstruction of the primitive, conservative or
  characteristic variables with five slope limiters, a positivity-preserving
  limiter and the SSP-RK2 and SSP-RK3 methods: order 2 on smooth flows,
  sharper contacts and shocks, and positive densities and pressures on the
  near vacuum of Leblanc's shock tube.
- **Implicit steps.** The θ-method, backward Euler or the trapezoidal rule,
  solved by Newton's method with analytic Jacobians or Jacobians by colored
  differences and a block LU factorization: steps far above the CFL limit,
  conservative to rounding.
- **A robust solver.** Uniform and sine meshes; transmissive, reflective,
  periodic and Dirichlet boundaries; adaptive or prescribed time steps;
  conservation to rounding error; positivity guarded at every stage;
  checkpoints with bit-for-bit restarts.
- **Verification built in.** Every run reports its errors against the exact
  solution; the test suites run Toro's five tests with every flux; one command
  regenerates every figure and table of the [verification](docs/verification).
- **Ready for a discrete adjoint.** A differentiable mode, with smooth
  operations and prescribed steps, and pure kernels with documented
  derivatives.
- **Plain input, open output.** Namelist files validated in full, with every
  problem reported at once; CSV solutions and JSON metadata.

## Contents

- [Gallery](#gallery)
- [The Sod shock-tube problem](#the-sod-shock-tube-problem)
- [Quick start](#quick-start)
- [Usage](#usage)
- [Features and roadmap](#features-and-roadmap)
- [Verification](#verification)
- [Documentation](#documentation)
- [Repository layout](#repository-layout)
- [References](#references)
- [Citing Sod-1D](#citing-sod-1d)
- [Contributing](#contributing)
- [License](#license)
- [Author](#author)

## Gallery

Every figure of this page is computed by Sod-1D and drawn by
[`scripts/gallery.py`](scripts/gallery.py) and
[`scripts/readme_figure.py`](scripts/readme_figure.py); the exact solutions
come from [`scripts/exact_riemann.py`](scripts/exact_riemann.py), an
implementation independent of the solver.

### Riemann problems against their exact solutions

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/figures/riemann_problems_dark.png">
    <img alt="Density of Sod's problem and of Toro's five tests computed by Sod-1D against the exact solutions" src="docs/figures/riemann_problems_light.png" width="100%">
  </picture>
</p>

<p align="center"><em>Density of Sod's problem and of the five tests with which Toro compares
numerical methods [3], on 100 cells as in his book, with the HLLC flux (dots), against the exact
solutions (lines). The first-order scheme spreads the contacts over several cells and the shocks
over two or three; the density stays positive in the near vacuum of test 2, and the contact at
rest of test 5 stays sharp.</em></p>

### Eight numerical fluxes

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/figures/fluxes_dark.png">
    <img alt="The contact and the shock of Toro's test 5 computed with eight numerical fluxes against the exact solution" src="docs/figures/fluxes_light.png" width="100%">
  </picture>
</p>

<p align="center"><em>The contact, nearly at rest at x = 0.8, and the shock of Toro's test 5,
on 100 cells, with each flux. Top row: fluxes that carry mass through a contact at rest and
smear it. Bottom row: Godunov, Roe, HLLC and AUSM+, which resolve a stationary contact exactly
and keep it within a few cells. The errors of every flux in the five tests are in
<a href="docs/numerical-fluxes.md#tests-and-results">docs/numerical-fluxes.md</a>.</em></p>

### First and second order

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/figures/second_order_dark.png">
    <img alt="First and second order against the exact solutions: the contact and the shock of Sod's problem, the convergence on a smooth density wave, and the density and pressure of Leblanc's shock tube" src="docs/figures/second_order_light.png" width="100%">
  </picture>
</p>

<p align="center"><em>The first-order scheme (gray) and MUSCL with SSP-RK3 (red), both with the
HLLC flux, against the exact solutions (lines). Top left: the contact and the shock of Sod's
problem on 200 cells; MUSCL keeps the contact within less than half as many cells. Top right:
the smooth density wave after one period, whose error falls as N⁻¹ at first order and as N⁻²
at second order. Bottom: Leblanc's shock tube [9] on 900 cells, density and pressure on
logarithmic axes; across its pressure ratio of 10⁹ the positivity-preserving limiter keeps both
positive. The methods are described in <a href="docs/reconstruction.md">docs/reconstruction.md</a>.</em></p>

### Implicit steps

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/figures/implicit_dark.png">
    <img alt="Sod's problem by backward Euler and by the trapezoidal rule at the CFL numbers 2 and 10 against the exact solution, and the errors in time of both on a smooth density wave" src="docs/figures/implicit_light.png" width="100%">
  </picture>
</p>

<p align="center"><em>The θ-method with MUSCL and the HLLC flux, each step solved by Newton's
method with the Jacobian by colored differences. Left and middle: Sod's problem on 400 cells
at CFL 2 and 10, four and twenty times the explicit limit of MUSCL, by backward Euler (gray) and by the
trapezoidal rule (red), against the exact solution. Backward Euler damps the short waves and
smears the discontinuities; the trapezoidal rule, second order in time, is sharper at CFL 2 and
oscillates at CFL 10, where its amplification factor for the stiff modes is near −1. Right: the
error in time on the smooth density wave falls as Δt for backward Euler and as Δt² for the
trapezoidal rule. The method is described in <a href="docs/implicit.md">docs/implicit.md</a>.</em></p>

### Blast waves and a shock meeting an entropy wave

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/figures/blast_waves_dark.png">
    <img alt="Density of the blast waves of Woodward and Colella and of the problem of Shu and Osher on 800 cells at first and second order against the second order on 6400 cells" src="docs/figures/blast_waves_light.png" width="100%">
  </picture>
</p>

<p align="center"><em>Two problems without an exact solution, on 800 cells at first order (gray)
and at second order (red), against the second order on 6400 cells: the interacting blast waves of
Woodward and Colella [7] and the shock of Shu and Osher [8], which turns an entropy wave into
short waves behind it. The first-order scheme rounds the peaks and damps the short waves; MUSCL
keeps the peaks and most of the short waves.</em></p>

### Waves in a closed tube

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/figures/closed_tube_dark.png">
    <img alt="Density in the x-t plane of Sod's problem between two walls, with the paths of the exact waves" src="docs/figures/closed_tube_light.png" width="100%">
  </picture>
</p>

<p align="center"><em>Sod's problem between two reflecting walls, to t = 2: the computed
density in the x–t plane, with the paths of the exact waves over it until the shock reflected at
the right wall meets the contact, at t = 0.4068, where the exact solution ends. The waves then
keep crossing and reflecting at the walls.</em></p>

More comparisons, with every flux, the observed orders of convergence, the
widths of shocks and contacts, conservation histories and the cost of each
scheme, are in [`docs/verification`](docs/verification).

## The Sod shock-tube problem

A tube filled with an ideal gas is divided by a diaphragm into two regions at
rest, with different densities and pressures. When the diaphragm is removed at
$t = 0$, the flow is governed by the one-dimensional Euler equations

$$
\frac{\partial 𝐪(x,t)}{\partial t} + \frac{\partial 𝐅(𝐪(x,t))}{\partial x} = 𝟎_{ℝ^3},
$$

where, for a state $𝐪 = [\rho,\ \rho u,\ E]^T$ (density, momentum and
total energy per unit volume),

$$
𝐅(𝐪) = \left[\rho u,\ \rho u^2 + p,\ u\,(E + p)\right]^T,
\qquad
p = (\gamma - 1)\left(E - \tfrac{1}{2}\rho u^2\right).
$$

Sod's problem [1] takes $\gamma = 1.4$ and the initial states

$$
\left[\rho(x,0),\ u(x,0),\ p(x,0)\right] =
\begin{cases}
[1,\ 0,\ 1], & x < 0.5,\\
[0.125,\ 0,\ 0.1], & x > 0.5.
\end{cases}
$$

The solution has three waves: a rarefaction moving to the left, a contact
discontinuity and a shock moving to the right. Between them lie two constant
states with pressure $p^\ast \approx 0.30313$ and velocity
$u^\ast \approx 0.92745$ [3, Table 4.3]. It is the standard first test of a
solver for compressible flow: it shows whether a scheme captures the shock and
the contact without oscillations and reproduces the rarefaction.

## Quick start

Requirements:

- a Fortran 2018 compiler (tested with gfortran 13 and 14 on Linux and with
  the gfortran of MSYS2 on Windows);
- the [Fortran Package Manager](https://fpm.fortran-lang.org) (fpm) 0.12 or
  later;
- for the post-processing and the scripts: Python 3.11 or later with numpy
  and matplotlib, and LaTeX for the text of the figures.

```sh
git clone https://github.com/HumbertoGimenesMacedo/sod-1d.git
cd sod-1d
pip install fpm                      # or another installation method of fpm
fpm build --profile release
fpm test                             # the Fortran test suites
fpm run -- run cases/sod.nml         # Sod's problem, results in results/sod
pip install -e python                # the post-processing package
python -m sod1d_post plot results/sod   # add --no-latex without LaTeX
```

## Usage

### Input files

A simulation is described by an input file of Fortran namelists, documented
in [`docs/input.md`](docs/input.md). Every parameter has a default, and the
defaults are Sod's problem; [`cases/sod.nml`](cases/sod.nml) writes them out:

```fortran
&physics           gamma = 1.4 /
&mesh              x_min = 0.0, x_max = 1.0, n_cells = 400 /
&initial_condition problem = "riemann", x0 = 0.5,
                   left = 1.0, 0.0, 1.0, right = 0.125, 0.0, 0.1 /
&boundary          left = "transmissive", right = "transmissive" /
&scheme            flux = "rusanov", reconstruction = "constant" /
&time              integrator = "forward_euler", cfl = 0.8, t_final = 0.2 /
&output            folder = "results/sod" /
```

The folder [`cases/`](cases) also has Sod's problem between two walls, the
five tests of Toro [3], Leblanc's shock tube [9], the blast waves of Woodward
and Colella [7], the problem of Shu and Osher [8], a smooth density wave and
the shock tube of the original course project in SI units. Any parameter can
be changed on the command line, for example the flux, among the eight of
[`docs/numerical-fluxes.md`](docs/numerical-fluxes.md), or the scheme, to the
second order of [`docs/reconstruction.md`](docs/reconstruction.md):

```sh
fpm run -- run cases/toro_5.nml scheme.flux=hllc mesh.n_cells=200
fpm run -- run cases/sod.nml scheme.reconstruction=muscl scheme.flux=hllc time.integrator=ssp_rk3 time.cfl=0.45
```

### Commands

| Command | What it does |
|---|---|
| `sod1d check case.nml` | reads and validates the input, and prints the complete configuration |
| `sod1d exact case.nml` | writes the cell averages of the exact solution at the output times |
| `sod1d run case.nml` | solves the case and writes the solutions, the metadata of the run and, if requested, checkpoints |
| `sod1d run case.nml --restart folder/checkpoint.bin` | continues a run from a checkpoint, bit for bit |

With fpm, each command is written `fpm run -- <command> ...`. If the input
has problems, all of them are listed with the parameter, its value and the
rule, or with the line of the file:

```text
sod1d: case.nml: line 1: unknown group &phyiscs; the groups are &physics, &mesh, &initial_condition, &boundary, &scheme, &time, &output
sod1d: case.nml: time.cfl = 1.5: must lie in (0, 1.0] for this integrator and reconstruction
```

<details>
<summary>The output of <code>exact</code> and <code>run</code></summary>

With reflective boundaries the shock reflects at the wall, and the exact
solution holds until the reflected shock meets the contact:

```sh
fpm run -- exact cases/sod.nml boundary.left=reflective boundary.right=reflective time.t_final=0.4
```

```text
Exact solution of cases/sod.nml, to t = 0.4
star region: p* = 0.30313, u* = 0.927453, rho*_L = 0.426319, rho*_R = 0.265574
left rarefaction, head speed -1.18322, tail speed -0.0702728
contact discontinuity, speed 0.927453
right shock, speed 1.75216
the shock reaches the right wall at t = 0.285363; reflected shock speed -1.01019, state behind it rho = 0.509395, u = 0, p = 0.780386
exact until t = 0.406819, when the reflected shock meets the contact discontinuity
wrote results/sod/exact_0000.csv (t = 0.0, 400 cells)
wrote results/sod/exact_0001.csv (t = 0.4, 400 cells)
```

A run writes, in the results folder, the solution at the output times
(`solution_0000.csv`, ...), the metadata of the run (`run.json`:
configuration, errors against the exact solution, conservation, positivity
and timings) and, if requested, checkpoints; [`docs/output.md`](docs/output.md)
describes them:

```sh
fpm run -- run cases/sod.nml
```

```text
sod1d 0.3.0: cases/sod.nml
riemann, 400 cells (uniform), rusanov flux, constant reconstruction, forward_euler, CFL 0.8, to t = 0.2 (exploratory mode)
step 100  t = 0.093633 (46.82%)  dt = 0.000912193  CFL = 0.8  min rho = 0.125  min p = 0.1
step 200  t = 0.184863 (92.43%)  dt = 0.000912427  CFL = 0.8  min rho = 0.125  min p = 0.1
completed: 217 steps, t = 0.2, 0.0239 s; results in results/sod
```

</details>

### Post-processing

The Python package [`sod1d_post`](python), described in
[`docs/post-processing.md`](docs/post-processing.md), reads the results,
measures the discontinuities and draws figures for papers and reports, in
English or Portuguese:

```sh
python -m sod1d_post metrics results/sod     # errors, conservation, shock and contact
python -m sod1d_post plot results/sod        # profiles against the exact solution
python -m sod1d_post regenerate              # every figure and table of docs/verification
```

The figures of this page are reproduced by `python scripts/readme_figure.py`
and `python scripts/gallery.py`, the banner by `python scripts/banner.py`
(see [`scripts/README.md`](scripts/README.md)).

## Features and roadmap

The solver is built in phases, one pull request each, following the
[roadmap](ROADMAP.md).

| Component | Contents | Status |
|---|---|---|
| Physical core | ideal-gas equation of state, Euler flux, Jacobian, eigenvectors, smooth operations | ✅ phase 1 |
| Input | namelist input files, validation, command-line overrides, `sod1d check` | ✅ phase 2 |
| Exact solutions | exact Riemann solver [3, ch. 4] with one ratio of specific heats per side, cell averages, shock reflection at a wall, shock-tube relation [5], `sod1d exact` | ✅ phase 3 |
| First-order solver | uniform and sine meshes; transmissive, reflective, periodic and Dirichlet boundaries; Rusanov flux [11]; forward Euler with adaptive or prescribed steps; errors against the exact solutions, conservation and positivity diagnostics; CSV and JSON output, checkpoints and restart; `sod1d run` | ✅ phase 4, v0.1.0 |
| Post-processing | Python package `sod1d_post`: figures for papers and reports, LaTeX tables; positions and widths of shocks and contacts, overshoots, entropy errors, wall heating, work–precision diagrams; one command regenerates the [verification](docs/verification) | ✅ phase 5 |
| Numerical fluxes | Godunov [10], HLL [14] with the wave speeds of [15], HLLC [16, 17], Roe [12] with Harten's entropy fix [13], Steger–Warming [18], van Leer [19], AUSM+ [20], all but Godunov's differentiable with smoothing, analytic Jacobians of four of them; Toro's five tests with every flux ([docs/numerical-fluxes.md](docs/numerical-fluxes.md)) | ✅ phase 6 |
| Second order | MUSCL [21] of the primitive, conservative or characteristic variables; the van Albada [22], minmod and superbee [28], MC [29] and van Leer [30] limiters; the positivity-preserving limiter [24, 25]; SSP-RK2 and SSP-RK3 [23, 31]; Leblanc's shock tube [9] ([docs/reconstruction.md](docs/reconstruction.md)) | ✅ phase 7, v0.2.0 |
| Implicit integration | θ-method (backward Euler, trapezoidal rule [32]) solved by Newton's method [33], with analytic Jacobians or Jacobians by colored differences [34], a block LU factorization of banded block matrices, and the linearized θ-method ([docs/implicit.md](docs/implicit.md)) | ✅ phase 8, v0.3.0 |
| Classic schemes | Harten [13], Lax–Wendroff, MacCormack, Beam–Warming | phase 9, v0.4.0 |
| Two gases | gases with different ratios of specific heats, conservative and quasi-conservative formulations [26, 27] | phase 10, v0.5.0 |
| Verification and documentation | test campaign, theory notes, API documentation | phase 11, v1.0.0 |

## Verification

Every run compares its solution with the exact one when the problem has one,
and records the conservation of mass, momentum and energy and the positivity
of density and pressure in its metadata. The exact solver itself is checked
against the star regions tabulated by Toro [3, Table 4.3] and, for Leblanc's
problem, by Guermond et al. [9], against the independent package sodshock,
against the jump conditions across every wave, also with two gases, and
against the closed forms of the shock-tube relations [5].

| Check | Result |
|---|---|
| Conservation, closed tube to t = 2 and periodic density wave | defect below 2.3·10⁻¹⁴ at every snapshot |
| Sod's problem, Rusanov flux, 800 → 1600 cells | observed orders in L¹: ρ 0.63, u 0.76, p 0.78, between the ½ set by the contact and the 1 set by the shock |
| Smooth density wave | observed order rising to 0.97 at first order; 2.16 with MUSCL and the van Albada limiter (1.91 to 2.04 with the other limiters), 400 → 800 cells |
| Sod's problem, MUSCL and HLLC, 1600 cells | L¹ error of ρ 4.8 times smaller than at first order with the same flux; the contact spread over 10 cells instead of 37 |
| Leblanc's shock tube [9] and Toro's test 2, MUSCL | with the positivity-preserving limiter all 30 combinations of variables and limiters end without halved steps; without it 14 fail |
| Toro's five tests, every flux | every run ends, but Roe's in test 2 (negative pressure, as for any linearized flux); no flux is less accurate than Rusanov's |
| θ-method, density wave, 10 → 160 steps | observed orders in time 0.99 for backward Euler and 2.00 for the trapezoidal rule, with the analytic Jacobian and with the differences |
| Backward Euler, Sod's problem, CFL 1 to 20 | Newton's method converges quadratically, in 3 to 4 iterations per step on average; no halved step, monotone density, conservation defect below 2.2·10⁻¹⁴ |
| Stationary contact | exact for Godunov, Roe, HLLC and AUSM+ |
| Test suites | Fortran (test-drive) with gfortran 13 and 14 on Linux and Windows, debug and release; Python (pytest), run with the solver |

The figures and tables behind these numbers are in
[`docs/verification`](docs/verification), regenerated by one command of the
post-processing package. The campaign of phase 11 adds Lax's problem [2], the
tests of Liska and Wendroff [6], shock tubes with two gases [26, 27] and the
pressure ratios 5 to 100 of the original course project;
the criteria (norms, expected rates, conservation, positivity) are listed in
the [roadmap](ROADMAP.md#verification-criteria).

## Documentation

| Guide | Contents |
|---|---|
| [`docs/input.md`](docs/input.md) | input files, every parameter, validation, units, the differentiable mode |
| [`docs/output.md`](docs/output.md) | solutions, run metadata, checkpoints and restart |
| [`docs/numerical-fluxes.md`](docs/numerical-fluxes.md) | the eight fluxes, smoothing, Jacobians, results on Toro's tests |
| [`docs/reconstruction.md`](docs/reconstruction.md) | the second order: MUSCL, slope limiters, the positivity-preserving limiter, SSP Runge–Kutta methods |
| [`docs/implicit.md`](docs/implicit.md) | the implicit steps: the θ-method, Newton's method, the Jacobians, the block LU factorization |
| [`docs/post-processing.md`](docs/post-processing.md) | the Python package: metrics, figures, tables, the regeneration |
| [`docs/verification`](docs/verification) | figures and tables of the current schemes |
| [`ROADMAP.md`](ROADMAP.md) | the phases, their decisions and the verification criteria |
| [`CONTRIBUTING.md`](CONTRIBUTING.md) | workflow, conventions of the code, tests and documentation |
| [`CHANGELOG.md`](CHANGELOG.md) | the changes of each version |
| [`scripts/README.md`](scripts/README.md) | the exact Riemann solver in Python and the figures of this page |

## Repository layout

```
app/       command-line program
src/       modules of the solver: base/ (kinds, strings, messages, units,
           smooth operations, quadrature, timers), physics/ (equation of
           state, flux and eigensystem), config/ (configuration and
           validation), io/ (input and output files, metadata, checkpoints),
           exact/ (exact solutions), fv/ (mesh, state, boundary conditions,
           initial data, numerical fluxes and their Jacobians, limiters,
           reconstruction, positivity limiter, spatial operator, time step,
           time integrators), diag/ (diagnostics), solver/ (the simulation)
cases/     example input files
test/      test suites (test-drive) and, in data/, reference solutions
python/    post-processing package sod1d_post and its tests (pytest)
scripts/   exact Riemann solver in Python and the scripts of the figures
docs/      documentation, figures, the verification and the bibliography
legacy/    the original MATLAB code (CC-299, 2023)
```

## References

<details>
<summary>The 34 works cited on this page</summary>

The shock-tube problem and its exact solution:

1. G. A. Sod, A survey of several finite difference methods for systems of nonlinear hyperbolic conservation laws, *J. Comput. Phys.* 27(1), 1–31, 1978. [doi:10.1016/0021-9991(78)90023-2](https://doi.org/10.1016/0021-9991(78)90023-2)
2. P. D. Lax, Weak solutions of nonlinear hyperbolic equations and their numerical computation, *Commun. Pure Appl. Math.* 7(1), 159–193, 1954. [doi:10.1002/cpa.3160070112](https://doi.org/10.1002/cpa.3160070112)
3. E. F. Toro, *Riemann Solvers and Numerical Methods for Fluid Dynamics: A Practical Introduction*, 3rd ed., Springer, 2009. [doi:10.1007/b79761](https://doi.org/10.1007/b79761)
4. R. J. LeVeque, *Finite Volume Methods for Hyperbolic Problems*, Cambridge University Press, 2002. [doi:10.1017/CBO9780511791253](https://doi.org/10.1017/CBO9780511791253)
5. J. D. Anderson Jr., *Modern Compressible Flow: With Historical Perspective*, 3rd ed., McGraw-Hill, 2003 (ch. 7: shock tubes and reflected shocks).

Test problems:

6. R. Liska and B. Wendroff, Comparison of several difference schemes on 1D and 2D test problems for the Euler equations, *SIAM J. Sci. Comput.* 25(3), 995–1017, 2003. [doi:10.1137/S1064827502402120](https://doi.org/10.1137/S1064827502402120)
7. P. Woodward and P. Colella, The numerical simulation of two-dimensional fluid flow with strong shocks, *J. Comput. Phys.* 54(1), 115–173, 1984. [doi:10.1016/0021-9991(84)90142-6](https://doi.org/10.1016/0021-9991(84)90142-6)
8. C.-W. Shu and S. Osher, Efficient implementation of essentially non-oscillatory shock-capturing schemes, II, *J. Comput. Phys.* 83(1), 32–78, 1989. [doi:10.1016/0021-9991(89)90222-2](https://doi.org/10.1016/0021-9991(89)90222-2)
9. J.-L. Guermond, M. Nazarov, B. Popov and I. Tomas, Second-order invariant domain preserving approximation of the Euler equations using convex limiting, *SIAM J. Sci. Comput.* 40(5), A3211–A3239, 2018 (data and exact solution of Leblanc's shock tube). [doi:10.1137/17M1149961](https://doi.org/10.1137/17M1149961)

Numerical methods:

10. S. K. Godunov, A difference method for numerical calculation of discontinuous solutions of the equations of hydrodynamics, *Mat. Sb. (N.S.)* 47(89)(3), 271–306, 1959 (in Russian). [mathnet.ru/eng/sm4873](https://www.mathnet.ru/eng/sm4873)
11. V. V. Rusanov, The calculation of the interaction of non-stationary shock waves and obstacles, *USSR Comput. Math. Math. Phys.* 1(2), 304–320, 1962 (translated from *Zh. Vychisl. Mat. Mat. Fiz.* 1(2), 267–279, 1961). [doi:10.1016/0041-5553(62)90062-9](https://doi.org/10.1016/0041-5553(62)90062-9)
12. P. L. Roe, Approximate Riemann solvers, parameter vectors, and difference schemes, *J. Comput. Phys.* 43(2), 357–372, 1981. [doi:10.1016/0021-9991(81)90128-5](https://doi.org/10.1016/0021-9991(81)90128-5)
13. A. Harten, High resolution schemes for hyperbolic conservation laws, *J. Comput. Phys.* 49(3), 357–393, 1983. [doi:10.1016/0021-9991(83)90136-5](https://doi.org/10.1016/0021-9991(83)90136-5)
14. A. Harten, P. D. Lax and B. van Leer, On upstream differencing and Godunov-type schemes for hyperbolic conservation laws, *SIAM Rev.* 25(1), 35–61, 1983. [doi:10.1137/1025002](https://doi.org/10.1137/1025002)
15. B. Einfeldt, C.-D. Munz, P. L. Roe and B. Sjögreen, On Godunov-type methods near low densities, *J. Comput. Phys.* 92, 273–295, 1991. [doi:10.1016/0021-9991(91)90211-3](https://doi.org/10.1016/0021-9991(91)90211-3)
16. E. F. Toro, M. Spruce and W. Speares, Restoration of the contact surface in the HLL-Riemann solver, *Shock Waves* 4(1), 25–34, 1994. [doi:10.1007/BF01414629](https://doi.org/10.1007/BF01414629)
17. P. Batten, N. Clarke, C. Lambert and D. M. Causon, On the choice of wavespeeds for the HLLC Riemann solver, *SIAM J. Sci. Comput.* 18(6), 1553–1570, 1997. [doi:10.1137/S1064827593260140](https://doi.org/10.1137/S1064827593260140)
18. J. L. Steger and R. F. Warming, Flux vector splitting of the inviscid gasdynamic equations with application to finite-difference methods, *J. Comput. Phys.* 40(2), 263–293, 1981. [doi:10.1016/0021-9991(81)90210-2](https://doi.org/10.1016/0021-9991(81)90210-2)
19. B. van Leer, Flux-vector splitting for the Euler equations, *Lecture Notes in Physics* 170, 507–512, Springer, 1982. [doi:10.1007/3-540-11948-5_66](https://doi.org/10.1007/3-540-11948-5_66)
20. M.-S. Liou, A sequel to AUSM: AUSM+, *J. Comput. Phys.* 129(2), 364–382, 1996. [doi:10.1006/jcph.1996.0256](https://doi.org/10.1006/jcph.1996.0256)
21. B. van Leer, Towards the ultimate conservative difference scheme. V. A second-order sequel to Godunov's method, *J. Comput. Phys.* 32(1), 101–136, 1979. [doi:10.1016/0021-9991(79)90145-1](https://doi.org/10.1016/0021-9991(79)90145-1)
22. G. D. van Albada, B. van Leer and W. W. Roberts Jr., A comparative study of computational methods in cosmic gas dynamics, *Astron. Astrophys.* 108, 76–84, 1982.
23. S. Gottlieb, C.-W. Shu and E. Tadmor, Strong stability-preserving high-order time discretization methods, *SIAM Rev.* 43(1), 89–112, 2001. [doi:10.1137/S003614450036757X](https://doi.org/10.1137/S003614450036757X)
24. B. Perthame and C.-W. Shu, On positivity preserving finite volume schemes for Euler equations, *Numer. Math.* 73(1), 119–130, 1996. [doi:10.1007/s002110050187](https://doi.org/10.1007/s002110050187)
25. X. Zhang and C.-W. Shu, On positivity-preserving high order discontinuous Galerkin schemes for compressible Euler equations on rectangular meshes, *J. Comput. Phys.* 229(23), 8918–8934, 2010. [doi:10.1016/j.jcp.2010.08.016](https://doi.org/10.1016/j.jcp.2010.08.016)

Two gases:

26. R. Abgrall, How to prevent pressure oscillations in multicomponent flow calculations: a quasi conservative approach, *J. Comput. Phys.* 125(1), 150–160, 1996. [doi:10.1006/jcph.1996.0085](https://doi.org/10.1006/jcph.1996.0085)
27. K.-M. Shyue, An efficient shock-capturing algorithm for compressible multicomponent problems, *J. Comput. Phys.* 142(1), 208–242, 1998. [doi:10.1006/jcph.1998.5930](https://doi.org/10.1006/jcph.1998.5930)

Limiters and time integration:

28. P. L. Roe, Characteristic-based schemes for the Euler equations, *Annu. Rev. Fluid Mech.* 18, 337–365, 1986. [doi:10.1146/annurev.fl.18.010186.002005](https://doi.org/10.1146/annurev.fl.18.010186.002005)
29. B. van Leer, Towards the ultimate conservative difference scheme. IV. A new approach to numerical convection, *J. Comput. Phys.* 23(3), 276–299, 1977. [doi:10.1016/0021-9991(77)90095-X](https://doi.org/10.1016/0021-9991(77)90095-X)
30. B. van Leer, Towards the ultimate conservative difference scheme. II. Monotonicity and conservation combined in a second-order scheme, *J. Comput. Phys.* 14(4), 361–370, 1974. [doi:10.1016/0021-9991(74)90019-9](https://doi.org/10.1016/0021-9991(74)90019-9)
31. C.-W. Shu and S. Osher, Efficient implementation of essentially non-oscillatory shock-capturing schemes, *J. Comput. Phys.* 77(2), 439–471, 1988. [doi:10.1016/0021-9991(88)90177-5](https://doi.org/10.1016/0021-9991(88)90177-5)

Implicit time integration:

32. G. Dahlquist, A special stability problem for linear multistep methods, *BIT* 3(1), 27–43, 1963. [doi:10.1007/BF01963532](https://doi.org/10.1007/BF01963532)
33. C. T. Kelley, *Iterative Methods for Linear and Nonlinear Equations*, SIAM, 1995. [doi:10.1137/1.9781611970944](https://doi.org/10.1137/1.9781611970944)
34. A. R. Curtis, M. J. D. Powell and J. K. Reid, On the estimation of sparse Jacobian matrices, *IMA J. Appl. Math.* 13(1), 117–119, 1974. [doi:10.1093/imamat/13.1.117](https://doi.org/10.1093/imamat/13.1.117)

[`docs/references.bib`](docs/references.bib) holds these and the other works
cited in the roadmap, in BibTeX format.

</details>

## Citing Sod-1D

If you use Sod-1D in your work, please cite it, together with the original
works of the methods you use. The "Cite this repository" button of GitHub,
generated from [CITATION.cff](CITATION.cff), gives the citation in APA and
BibTeX. In LaTeX, add one of the entries below to your `.bib` file and cite it
with `\cite{Macedo_Sod1D}`.

<details>
<summary>BibLaTeX and BibTeX entries</summary>

With biblatex:

```bibtex
@software{Macedo_Sod1D,
  author  = {Macedo, Humberto Gimenes},
  title   = {{Sod-1D}: a finite-volume solver for the one-dimensional {E}uler equations},
  url     = {https://github.com/HumbertoGimenesMacedo/sod-1d},
  license = {MIT},
  year    = {2026}
}
```

With BibTeX:

```bibtex
@misc{Macedo_Sod1D,
  author       = {Macedo, Humberto Gimenes},
  title        = {{Sod-1D}: a finite-volume solver for the one-dimensional {E}uler equations},
  howpublished = {\url{https://github.com/HumbertoGimenesMacedo/sod-1d}},
  year         = {2026}
}
```

</details>

From release v1.0.0 the citation will also carry a DOI from Zenodo.

## Contributing

The workflow, the coding conventions of the Fortran code, the tests and the
documentation comments are described in [CONTRIBUTING.md](CONTRIBUTING.md).
Questions, bug reports and suggestions are welcome as
[issues](https://github.com/HumbertoGimenesMacedo/sod-1d/issues).

## License

Sod-1D is free software, distributed under the [MIT License](LICENSE).
Copyright © 2023–2026 Humberto Gimenes Macedo.

In short, the license allows anyone to use, copy, modify, merge, publish,
distribute, sublicense and sell copies of the software, on the condition that
the copyright notice and the permission notice are kept in all copies or
substantial portions of it. The software is provided "as is", without warranty
of any kind. This summary is only a guide: the text of [LICENSE](LICENSE) is
the one that applies.

- The original MATLAB code in [`legacy/matlab`](legacy/matlab) is covered by
  the same license.
- The test suite uses [test-drive](https://github.com/fortran-lang/test-drive)
  (Sebastian Ehlert), licensed under Apache-2.0 or MIT, which fpm downloads
  when the tests are built; it is not distributed with this repository.

## Author

**Humberto Gimenes Macedo**, Institute of Mathematics, Statistics and
Scientific Computing (IMECC), University of Campinas (UNICAMP), Brazil.
ORCID: [0000-0002-0858-6283](https://orcid.org/0000-0002-0858-6283).
