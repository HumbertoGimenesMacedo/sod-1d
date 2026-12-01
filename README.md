# sod1d

[![CI](https://github.com/HumbertoGimenesMacedo/sod-1d/actions/workflows/ci.yml/badge.svg)](https://github.com/HumbertoGimenesMacedo/sod-1d/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

A finite-volume solver for the one-dimensional Euler equations of gas dynamics,
written in modern Fortran: shock tubes and Riemann problems, approximate
Riemann solvers and flux splittings, explicit and implicit time integration,
and verification against exact solutions.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/figures/sod_exact_dark.gif">
    <img alt="Sod's shock tube: density in the x-t plane and profiles of density, velocity and pressure" src="docs/figures/sod_exact_light.gif" width="100%">
  </picture>
</p>

<p align="center"><em>Sod's shock tube, exact solution. Top: density in the x–t plane, with the
rarefaction fan, the contact discontinuity and the shock. Bottom: density, velocity and pressure
(dashed: initial state). The solution computed by sod1d will be shown here against the exact one
as the solver is built.</em></p>

## Status

sod1d is a rewrite of a MATLAB code written in 2023 for the course CC-299,
which is kept unchanged in [`legacy/matlab`](legacy/matlab). The development
follows the [roadmap](ROADMAP.md), one phase per pull request.

## Planned features

- Euler equations of an ideal gas in finite-volume form, on uniform or
  non-uniform meshes, with Dirichlet, transmissive, reflective and periodic
  boundaries.
- Numerical fluxes: Rusanov, HLL, HLLC, Roe with Harten's entropy fix,
  Steger–Warming, van Leer and AUSM+.
- MUSCL reconstruction in conservative, primitive or characteristic variables,
  with the van Albada, minmod, MC, superbee and van Leer limiters.
- Time integration: forward Euler, SSP Runge–Kutta methods of orders 2 and 3,
  and an implicit θ-method solved by Newton's method.
- The classic schemes of the original code: Harten, Lax–Wendroff, MacCormack
  and Beam–Warming.
- An exact Riemann solver, Toro's test problems, the Woodward–Colella blast
  wave and the Shu–Osher problem.
- Verification by convergence studies, conservation and regression tests.
- Figures and LaTeX tables for papers and reports.
- A design prepared for discrete adjoint computations: smooth versions of the
  non-differentiable operations, prescribed time steps and analytic Jacobians.

## Building and testing

Requirements: a Fortran 2018 compiler (tested with gfortran 13 and 14) and the
[Fortran Package Manager](https://fpm.fortran-lang.org) (fpm) 0.12 or later.

```sh
pip install fpm        # or any other installation method of fpm
fpm build
fpm test
fpm run -- --version
```

The CI also compiles with the standard-conformance flags
`--flag "-std=f2018"` (gfortran 13) and `--flag "-std=f2023"` (gfortran 14).

## Repository layout

```
app/       command-line program
src/       modules of the solver
test/      test suites (test-drive)
scripts/   scripts of the documentation, such as the figure above
docs/      documentation and figures
legacy/    the original MATLAB code
```

## Contributing

Coding conventions, workflow and testing are described in
[CONTRIBUTING.md](CONTRIBUTING.md).

## Citing

If you use sod1d, please cite it with the metadata in
[CITATION.cff](CITATION.cff) (GitHub shows a "Cite this repository" button).

## License

[MIT](LICENSE).
