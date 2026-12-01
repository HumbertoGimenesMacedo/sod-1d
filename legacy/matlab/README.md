# Legacy MATLAB implementation

This folder keeps the original MATLAB code, written in 2023 for the course
CC-299. It is preserved unchanged for reference and for regression comparisons
with the Fortran rewrite. The state of the repository before the rewrite is
also marked by the git tag `v0-matlab`.

## What it does

The code solves the shock-tube (Riemann) problem for the one-dimensional Euler
equations of an ideal gas (`gamma = 1.4`):

- tube of length 2000 m, diaphragm near the middle, final time 1 s;
- right state: standard atmosphere at rest (`rho = 1.225 kg/m^3`,
  `p = 101325 Pa`, `T = 288.15 K`);
- left state: at rest, same temperature, `p_L = r * p_R` with pressure ratios
  `r` in {5, 10, 20, 50, 100};
- variables are made dimensionless with `rho_ref = 1.225`,
  `u_ref = sqrt(gamma p_atm / rho_atm)` and `p_ref = rho_ref u_ref^2`;
- 2998 interior grid points (1998 for the implicit Harten scheme).

Schemes available in `solveShockProblem.m` (selected in `main.m`):
Lax-Wendroff, MacCormack, Beam-Warming (explicit and implicit),
Steger-Warming (explicit and implicit), van Leer, AUSM+ (Liou), Roe and
Harten (explicit and implicit), most of them in first- and second-order
versions.

## How to run

1. Open MATLAB in this folder.
2. Create the output folders `First Order (Outputs)` and
   `Second Order (Outputs)`.
3. Choose the schemes, orders and pressure ratios in the loops of `main.m` and
   run it.

The figures are written with `export_fig` (MATLAB File Exchange), which is not
included here.

## Missing files

`generateImages.m` reads the analytic solution from
`Analytic Solution/3000_d_pressure_ratio_<r>.txt` (columns: `x`, `rho`, `u`,
`p`). These files, and the program that generated them, were never committed.
The Fortran rewrite has its own exact Riemann solver instead.

## Known limitations

These are the reasons for the rewrite; they are documented here so that the
legacy results are interpreted correctly.

- Boundary conditions keep the initial states fixed in the first and last
  two or three grid points, so the results are valid only while no wave
  reaches the ends of the tube.
- The time step is computed once, from the initial state, with a CFL number
  tuned by hand for each scheme and pressure ratio.
- The time loop stops at the last time level that does not exceed 1 s, so the
  final time is not exactly 1 s.
- The initial discontinuity is not at the middle of the tube: it lies between
  `x = 999.0 m` and `x = 999.7 m` for 2998 interior points, and between
  `x = 998.5 m` and `x = 999.5 m` for 1998 interior points (about one cell to
  the left of `x = 1000 m`).
- The implicit Harten scheme assembles a dense matrix of order `3 (M - 4)` and
  solves it with `linsolve`, although the system is block tridiagonal.
- The Roe scheme has no entropy fix.
- `generateImages.m` overrides its arguments with hard-coded values
  (`Second Order Implicit Harten Scheme`, pressure ratio 100), so it always
  plots the same run.
