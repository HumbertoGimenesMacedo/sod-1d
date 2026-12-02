# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and the project follows [semantic versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.1.0] - 2026-12-02

The first complete solver: first-order finite volumes for shock tubes and
Riemann problems, open and closed, verified against the exact solutions.

### Added

- fpm project skeleton: package `sod1d`, version module, command-line program
  with `--help` and `--version`, and a test-drive test suite.
- Continuous integration with gfortran 13 (`-std=f2018`) and gfortran 14
  (`-std=f2023`) in the debug and release profiles, formatting checks
  (fprettify, ruff) and validation of the citation metadata.
- Repository configuration: `.gitignore`, `.editorconfig`, `.gitattributes`,
  `.fprettify.rc`, `ruff.toml`.
- Project documents: README, CONTRIBUTING, ROADMAP, this changelog, LICENSE
  (MIT) and CITATION.cff.
- Figure and animation of the exact solution of Sod's problem for the README,
  produced by `scripts/readme_figure.py` with an exact Riemann solver in Python.
- Command line of the Python exact solver (`scripts/exact_riemann.py`), which
  solves any Riemann problem and writes the solution to a CSV file.
- README front page: banner (`scripts/banner.py`), the Sod problem, features
  and their status, how to run a case, verification, references with DOIs,
  how to cite (BibTeX), license and author; social preview image.
- `docs/references.bib` with the references of the project.
- Plan of the remaining shock-tube work in the roadmap: exact solutions with
  one ratio of specific heats per side, shock reflection at a wall and the
  shock-tube relation (phase 3); closed tubes (phase 4); solution metrics and
  work-precision diagrams (phase 5); Godunov's flux (phase 6); a
  positivity-preserving limiter and the severe problems of Leblanc and Toro
  (phase 7); two gases (new phase 10, release v0.5.0). The later phases were
  renumbered.
- Windows job in the CI, with the gfortran and fpm of MSYS2.
- References of the new phases in the README and in `docs/references.bib`.
- Physical core (phase 1): working precision `wp` (`sod1d_kinds`); smooth
  absolute value, maximum and minimum with their derivatives
  (`sod1d_smooth_ops`); ideal-gas equation of state with the conversions
  between conservative and primitive variables, their Jacobians, the speed of
  sound and the total enthalpy (`sod1d_eos_ideal_gas`); flux, flux Jacobian,
  eigenvalues and left and right eigenvectors of the Euler equations
  (`sod1d_euler_physics`).
- Tests of the physical core: bounds and derivatives of the smooth operations,
  round trips of the conversions, Jacobians against central differences,
  homogeneity of the flux, A R = R Lambda and L R = I on nine states (from Sod,
  Lax, Toro and Leblanc), with shared helpers in `test/test_utils.f90`.
- Input (phase 2): configuration in namelist groups with the defaults of Sod's
  problem (`sod1d_config`), reading with a scan that reports unknown, repeated
  and unclosed groups and text outside the groups by line, writing of the
  complete configuration (`sod1d_config_io`), validation that reports every
  problem at once, command-line overrides `group.name=value`, reference scales
  for input in SI units (`sod1d_nondim`), string utilities with the shortest
  decimal form of reals (`sod1d_strings`) and a message list
  (`sod1d_messages`).
- Command `sod1d check FILE [GROUP.NAME=VALUE ...]`.
- Example cases `cases/sod.nml` and `cases/cc299_ratio_10.nml` (the course
  project in SI units), checked in the CI.
- Reference of the input files, `docs/input.md`.
- Exact solutions (phase 3): exact Riemann solver with one ratio of specific
  heats per side and the vacuum case (`sod1d_exact_riemann`); shock tube with
  open, closed and fixed ends, with the reflection of the shock at a wall and
  the time until which the solution is exact (`sod1d_shock_reflection`); exact
  cell averages by Gauss-Legendre quadrature on the smooth pieces of each cell
  (`sod1d_quadrature`, `sod1d_exact_averages`); the shock-tube relation, its
  inverse and the relations of the reflected shock
  (`sod1d_shock_tube_relation`).
- Command `sod1d exact FILE [GROUP.NAME=VALUE ...]`, CSV files of solutions
  (`sod1d_csv`) and creation of the results folder (`sod1d_filesystem`, with a
  C helper).
- Reference solutions from `sodshock` and from `scripts/exact_riemann.py` in
  `test/data/`, with their provenance.
- First complete solver (phase 4): uniform and sine meshes (`sod1d_mesh`,
  option `mesh.stretching`); the state with ghost cells (`sod1d_state`);
  transmissive, reflective, periodic and Dirichlet boundaries
  (`sod1d_boundary`); exact initial cell averages of the Riemann problem, the
  blast waves of Woodward and Colella, the problem of Shu and Osher and a
  smooth density wave (`sod1d_initial_conditions`); the Rusanov flux, with its
  smooth version for the differentiable mode (`sod1d_numerical_flux`); the
  semi-discrete operator with the fluxes through the ends
  (`sod1d_spatial_operator`); adaptive or prescribed steps that land exactly on
  the output times, and the positivity check (`sod1d_time_step_control`).
- Diagnostics of a run (`sod1d_diagnostics`): totals, norms of the errors
  weighted by the widths of the cells, smallest density and pressure; the
  conservation defect, zero to rounding whatever the boundaries; the exact
  solution of a case, when one is known (`sod1d_exact_solution`).
- The simulation (`sod1d_simulation`): forward Euler, halving of the steps
  that lose positivity in the exploratory mode and stop in the differentiable
  mode, snapshots at the output times, errors against the exact solution,
  progress messages (`sod1d_logger`), wall-clock and processor times of the
  run and of its parts (`sod1d_timer`).
- Command `sod1d run FILE [--restart CHECKPOINT] [GROUP.NAME=VALUE ...]`, with
  the metadata of the run in `run.json` (`sod1d_json`, `sod1d_metadata`) and
  checkpoints from which a run continues bit for bit (`sod1d_checkpoint`,
  `sod1d_run_record`, option `output.checkpoint_every`), written under a
  temporary name and renamed (`replace_file`, in the C helper).
- Example cases `cases/sod_closed.nml`, `cases/woodward_colella.nml`,
  `cases/shu_osher.nml` and `cases/density_wave.nml`; the CI runs every case,
  validates its `run.json` and restarts a run from its checkpoint.
- Description of the results, `docs/output.md`.
- Tests of the solver: free stream on uniform and sine meshes; conservation to
  rounding with periodic boundaries and of mass and energy between walls;
  mirror symmetry; $L^1$ convergence on Sod's problem and first order on the
  density wave; the closed tube against the exact solution until the reflected
  shock meets the contact; landing on the output times; a restarted run equal
  bit for bit to the continuous one; positivity on Toro's test 2; the
  differentiable mode; input in SI units; the failures of a run.

### Changed

- The commands of the program are in the module `sod1d_cli` of `app/`.
- The original MATLAB code was moved, unchanged, to `legacy/matlab`, with a
  README describing its use and its known limitations.
- The CI runs on pushes to `main` only; the `master` branch no longer exists.
- `sod1d exact` builds the mesh of the case, uniform or sine, and gives the
  exact solution of the density wave; for the problems without an exact
  solution it says so.

### Fixed

- Roadmap: with reflective walls, momentum is not conserved (the walls exert
  pressure forces); the test of phase 4 checks the momentum balance instead.
- Strings with both quotes and apostrophes (an output folder `it's "here"`)
  are written to input files as valid Fortran constants, with the double
  quotes doubled.

[Unreleased]: https://github.com/HumbertoGimenesMacedo/sod-1d/compare/v0.1.0...HEAD
[0.1.0]: https://github.com/HumbertoGimenesMacedo/sod-1d/compare/v0-matlab...v0.1.0
