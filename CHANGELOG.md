# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and the project follows [semantic versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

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

### Changed

- The commands of the program are in the module `sod1d_cli` of `app/`.
- The original MATLAB code was moved, unchanged, to `legacy/matlab`, with a
  README describing its use and its known limitations.
- The CI runs on pushes to `main` only; the `master` branch no longer exists.

### Fixed

- Roadmap: with reflective walls, momentum is not conserved (the walls exert
  pressure forces); the test of phase 4 checks the momentum balance instead.

[Unreleased]: https://github.com/HumbertoGimenesMacedo/sod-1d/compare/v0-matlab...HEAD
