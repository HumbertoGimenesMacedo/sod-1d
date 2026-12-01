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

### Changed

- The original MATLAB code was moved, unchanged, to `legacy/matlab`, with a
  README describing its use and its known limitations.

[Unreleased]: https://github.com/HumbertoGimenesMacedo/sod-1d/compare/v0-matlab...HEAD
