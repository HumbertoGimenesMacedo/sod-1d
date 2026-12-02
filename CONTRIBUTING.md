# Contributing

This document describes how sod1d is developed: the workflow, the conventions
of the Fortran code, the tests and the documentation.

## Workflow

- `main` holds the reviewed code; every change goes through a pull request.
- Each phase of the [roadmap](ROADMAP.md) is developed in its own branch,
  named `phase-<n>/<topic>`, and has a GitHub milestone. Changes outside the
  phases use branches named `<kind>/<topic>`, such as `docs/front-page` or
  `fix/<bug>`.
- Each commit makes one logical change and has a message with a short summary
  line in the imperative mood ("Add the HLL flux"), a blank line, and a body
  that explains what changed and why.
- A pull request describes what was done, why, and which tests cover it; it is
  merged after review and after the CI passes, without squashing, so that the
  history keeps the individual steps.
- Every pull request updates `CHANGELOG.md` under "Unreleased".

## Versions

The project follows [semantic versioning](https://semver.org). The version is
written in `fpm.toml` and in `src/base/sod1d_version.f90`; a test checks that
both agree. Releases are tagged `v<major>.<minor>.<patch>`.

## Building and testing

```sh
fpm build
fpm test
```

The CI runs the tests on Linux with gfortran 13 (`-std=f2018`) and gfortran 14
(`-std=f2023`), and on Windows with the gfortran and fpm of MSYS2
(`-std=f2018`), each in the debug profile (with run-time checks and
floating-point traps) and in the release profile. To reproduce the debug runs:

```sh
fpm test --profile debug --flag "-std=f2018 -fcheck=all -ffpe-trap=invalid,zero,overflow"
```

Tests use [test-drive](https://github.com/fortran-lang/test-drive). Each module
`src/.../sod1d_<name>.f90`, or each group of closely related modules, has a
test module `test/test_<name>.f90` with a `collect_<name>` subroutine,
registered in `test/main.f90`; the complete runs are tested in
`test/test_simulation.f90`. Tests are of three kinds:

- unit tests of single procedures;
- verification tests against exact solutions and expected convergence rates;
- regression tests against stored results, whose provenance (case, commit,
  compiler and flags) is recorded next to the data in `test/data/`, or in the
  comment of the test for a few numbers.

## Fortran conventions

Language:

- Fortran 2018; features specific to Fortran 2023 only when every compiler of
  the CI accepts them.
- `implicit none (type, external)` in every program unit.
- `intent` on every dummy argument; `pure` or `elemental` wherever possible.
- No global mutable state: module variables are parameters or are private and
  set once.
- `allocatable` instead of `pointer` unless aliasing is required.
- Library code never calls `stop`; errors are returned through a status
  argument or reported by a dedicated error routine.
- Input and output happen only in the input and output modules.
- C is used only for what standard Fortran cannot do (creating folders,
  renaming files), in small files of `src/io/` called through `bind(c)`
  interfaces; the C code follows C99 and POSIX, with the equivalent calls on
  Windows.

Organization:

- One module per file; the file has the name of the module.
- Module names start with `sod1d_`; derived types end with `_t`.
- Entities are `private` by default and exported explicitly with `public`.
- Numerical kernels (fluxes, reconstruction, limiters, Jacobians) are plain
  procedures acting on arrays of reals, without polymorphism, so that an
  automatic-differentiation tool can process them. Abstract types are used to
  organize the solver, not inside the kernels.

Numerics:

- Real kind `wp` (`real64`); literal constants carry the kind (`0.5_wp`).
- The solver works with dimensionless variables; conversions happen only at
  input and output.
- No magic numbers: tolerances and parameters are named constants or input
  parameters.
- A value that may be NaN is tested with `ieee_is_nan` or `ieee_is_finite`
  before any relational operator: comparing a NaN raises the invalid exception,
  which the debug profile traps, and `.and.` does not short-circuit, so
  `ok .and. x <= 1` still compares `x`. Use nested `if`s.

Compilers:

- Arrays of a derived type with an allocatable character component, such as
  `string_t`, are enlarged with `append_string` (or element by element), never
  with `list = [list, item]`, which loses the strings with gfortran 13.

Style:

- Lines of at most 100 characters, 4-space indentation, lower-case keywords;
  `fprettify -r src app test` applies the rules of `.fprettify.rc`, and the CI
  checks them.
- Names in English, describing the mathematical object (`flux_jacobian_left`,
  not `fjl`).

## Documentation comments

Procedures, types and modules are documented with comments read by
[FORD](https://github.com/Fortran-FOSS-Programmers/ford): a block of lines
starting with `!>` placed immediately before the entity, or, for arguments and
components, a comment starting with `!!` at the end of their declaration. The
comments state what the entity computes, the meaning and the dimensions of its
arguments, and the reference for the method when there is one.

```fortran
!> Physical flux of the Euler equations, F(q) = [rho u, rho u^2 + p, u (E + p)].
pure function euler_flux(q, gamma) result(flux)
    real(wp), intent(in) :: q(3)    !! conservative variables [rho, rho u, E]
    real(wp), intent(in) :: gamma   !! ratio of specific heats
    real(wp) :: flux(3)
```

## Python

The post-processing package `sod1d_post` lives in `python/`, with its tests
in `python/tests` (pytest), and the documentation scripts in `scripts/`. Both
follow the rules of `ruff.toml`; the CI runs `ruff check scripts python`,
`ruff format --check scripts python`, the tests of the package with the
release build of sod1d, and a quick regeneration of the verification.

- The package reads only the documented outputs of sod1d (`docs/output.md`);
  a quantity it needs is added to the outputs, not recomputed from internals.
- Figures take a `Style` and every text from `style.LABELS`, in English and
  Portuguese; tests draw them without LaTeX.
- After a change of the solver that changes its results, regenerate the
  verification (`python -m sod1d_post regenerate`) and commit
  `docs/verification` with it.
