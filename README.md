<div align="center">

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/banner_dark.png">
  <img alt="Sod-1D: shock tubes and Riemann problems for the one-dimensional Euler equations" src="docs/figures/banner_light.png" width="100%">
</picture>

[![CI](https://github.com/HumbertoGimenesMacedo/sod-1d/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/HumbertoGimenesMacedo/sod-1d/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)
[![Fortran 2018](https://img.shields.io/badge/Fortran-2018-734f96?logo=fortran&logoColor=white)](https://fortran-lang.org)
[![Build: fpm](https://img.shields.io/badge/build-fpm-6e40c9)](https://fpm.fortran-lang.org)
[![Status: in development](https://img.shields.io/badge/status-in%20development-orange)](ROADMAP.md)

</div>

**Sod-1D** is a finite-volume solver for the one-dimensional Euler equations of
gas dynamics, written in modern Fortran and under active development. It is
being built to solve shock-tube and Riemann problems, in open and closed tubes
and with one or two gases, with Godunov's method, approximate Riemann solvers
and flux-vector splittings, MUSCL reconstruction with positivity preservation,
and explicit and implicit time integration, with every scheme verified against
exact solutions and with discrete operators prepared for a future discrete
adjoint.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/figures/sod_exact_dark.gif">
    <img alt="Sod's shock tube: density in the x-t plane and profiles of density, velocity and pressure" src="docs/figures/sod_exact_light.gif" width="100%">
  </picture>
</p>

<p align="center"><em>Exact solution of Sod's problem. Top: density in the x–t plane, with the
rarefaction fan, the contact discontinuity and the shock. Bottom: density, velocity and pressure
(dashed: initial state). The solution computed by Sod-1D will be shown against it as the solver
is built.</em></p>

## Contents

- [The Sod shock-tube problem](#the-sod-shock-tube-problem)
- [Features](#features)
- [Getting started](#getting-started)
- [Running a case](#running-a-case)
- [Verification](#verification)
- [Repository layout](#repository-layout)
- [References](#references)
- [Citing Sod-1D](#citing-sod-1d)
- [Contributing](#contributing)
- [License](#license)
- [Author](#author)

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

## Features

The solver is built in phases, one pull request each, following the
[roadmap](ROADMAP.md).

| Component | Contents | Status |
|---|---|---|
| Physical core | ideal-gas equation of state, Euler flux, Jacobian, eigenvectors, smooth operations | available (phase 1) |
| Input | namelist input files, validation, command-line overrides, `sod1d check` | available (phase 2) |
| Exact solutions | exact Riemann solver [3, ch. 4] with one ratio of specific heats per side, cell averages, shock reflection at a wall, shock-tube relation [5], `sod1d exact` | available (phase 3) |
| First-order solver | uniform and sine meshes; transmissive, reflective, periodic and Dirichlet boundaries; Rusanov flux [11]; forward Euler with adaptive or prescribed steps; errors against the exact solutions, conservation and positivity diagnostics; CSV and JSON output, checkpoints and restart; `sod1d run` | available (phase 4, v0.1.0) |
| Post-processing | Python package `sod1d_post`: figures for papers and reports in English or Portuguese, LaTeX tables; positions and widths of shocks and contacts, overshoots, entropy errors, wall heating, work–precision diagrams; one command regenerates the [verification](docs/verification) | available (phase 5) |
| Numerical fluxes | Godunov [10], HLL [14] with the wave speeds of [15], HLLC [16, 17], Roe [12] with Harten's entropy fix [13], Steger–Warming [18], van Leer [19], AUSM+ [20], all but Godunov's differentiable with smoothing, analytic Jacobians of four of them; Toro's five tests with every flux ([docs/numerical-fluxes.md](docs/numerical-fluxes.md)) | available (phase 6) |
| Second order | MUSCL [21], van Albada [22] and classic limiters, positivity-preserving limiter [24, 25], SSP Runge–Kutta [23] | planned (phase 7, v0.2.0) |
| Implicit integration | θ-method solved by Newton's method, block-banded LU | planned (phase 8, v0.3.0) |
| Classic schemes | Harten [13], Lax–Wendroff, MacCormack, Beam–Warming | planned (phase 9, v0.4.0) |
| Two gases | gases with different ratios of specific heats, conservative and quasi-conservative formulations [26, 27] | planned (phase 10, v0.5.0) |
| Verification and documentation | test campaign, theory notes, API documentation | planned (phase 11, v1.0.0) |

## Getting started

Requirements:

- a Fortran 2018 compiler (tested with gfortran 13 and 14 on Linux and with
  the gfortran of MSYS2 on Windows);
- the [Fortran Package Manager](https://fpm.fortran-lang.org) (fpm) 0.12 or later;
- for the post-processing and the scripts: Python 3.11 or later with numpy
  and matplotlib, and LaTeX for the text of the figures.

```sh
git clone https://github.com/HumbertoGimenesMacedo/sod-1d.git
cd sod-1d
pip install fpm        # or another installation method of fpm
fpm build
fpm test
fpm run -- run cases/sod.nml
```

## Running a case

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

The command `check` reads and validates an input file and prints the complete
configuration; any parameter can be changed from the command line:

```sh
fpm run -- check cases/sod.nml mesh.n_cells=800 time.cfl=0.5
```

If the input has problems, all of them are listed with the parameter, its
value and the rule, or with the line of the file:

```text
sod1d: case.nml: line 1: unknown group &phyiscs; the groups are &physics, &mesh, &initial_condition, &boundary, &scheme, &time, &output
sod1d: case.nml: time.cfl = 1.5: must lie in (0, 1.0] for this integrator and reconstruction
```

The command `exact` writes the cell averages of the exact solution on the mesh
of the case, at the output times, to `exact_0000.csv`, `exact_0001.csv`, ... in
the results folder. With reflective boundaries the shock reflects at the wall,
and the solution is exact until the reflected shock meets the contact:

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

The command `run` solves the case and writes, in the results folder, the
solution at the output times (`solution_0000.csv`, ...), the metadata of the
run (`run.json`: configuration, errors against the exact solution,
conservation, positivity and timings) and, if requested, checkpoints from
which the run continues with `--restart`; [`docs/output.md`](docs/output.md)
describes them:

```sh
fpm run -- run cases/sod.nml
```

```text
sod1d 0.1.0: cases/sod.nml
riemann, 400 cells (uniform), rusanov flux, constant reconstruction, forward_euler, CFL 0.8, to t = 0.2 (exploratory mode)
step 100  t = 0.093633 (46.82%)  dt = 0.000912193  CFL = 0.8  min rho = 0.125  min p = 0.1
step 200  t = 0.184863 (92.43%)  dt = 0.000912427  CFL = 0.8  min rho = 0.125  min p = 0.1
completed: 217 steps, t = 0.2, 0.0239 s; results in results/sod
```

The folder [`cases/`](cases) also has Sod's problem between two walls, the
blast waves of Woodward and Colella [7], the problem of Shu and Osher [8], a
smooth density wave, the five tests of Toro [3] and the shock tube of the
original course project in SI units. The flux is chosen in `&scheme` or on
the command line, among the eight of
[`docs/numerical-fluxes.md`](docs/numerical-fluxes.md):

```sh
fpm run -- run cases/toro_5.nml scheme.flux=hllc
```

The later phases add reconstructions, limiters and integrators to the same
input.

The Python package [`sod1d_post`](python), described in
[`docs/post-processing.md`](docs/post-processing.md), reads these results,
measures the discontinuities and draws figures for papers and reports:

```sh
pip install -e python
python -m sod1d_post metrics results/sod     # errors, conservation, shock and contact
python -m sod1d_post plot results/sod        # profiles against the exact solution
python -m sod1d_post regenerate              # every figure and table of docs/verification
```

The same exact solution, as point values, is computed by the Python script
`scripts/exact_riemann.py`, on which the figures of this page are based:

```sh
python scripts/exact_riemann.py --left 1 0 1 --right 0.125 0 0.1 --time 0.2 --output sod_exact.csv
```

The figures are reproduced by `python scripts/readme_figure.py` and
`python scripts/banner.py`.

## Verification

The exact solution itself is checked against the star regions tabulated by
Toro [3, Table 4.3] and, for Leblanc's problem, by Guermond et al. [9], against
the independent package sodshock, against the jump conditions across every
wave, also with two gases, and against the closed forms of the shock-tube
relations [5].

The figures and tables of the current schemes are in
[`docs/verification`](docs/verification), regenerated by one command of the
post-processing package.

Every scheme is tested against exact or reference solutions on the classic
problems of the literature: Sod's problem [1], Lax's problem [2], the tests of
Toro [3, chs. 4 and 6] and of Liska and Wendroff [6], an isolated stationary
contact, the Woodward–Colella blast wave [7], the Shu–Osher problem [8],
Leblanc's shock tube [9], a smooth density wave for the order of accuracy, a
closed tube with the reflections of the waves at its ends, shock tubes with two
gases [26, 27], and the pressure ratios 5 to 100 of the original course
project, whose shock Mach numbers are compared with the shock-tube
relation [5]. Besides errors and convergence rates, the comparisons measure the
widths of the shock and of the contact, overshoots, entropy errors and the cost
of each scheme (error against CPU time). The criteria (norms, expected
convergence rates, conservation, positivity) are listed in the
[roadmap](ROADMAP.md#verification-criteria).

## Repository layout

```
app/       command-line program
src/       modules of the solver: base/ (kinds, strings, messages, units,
           smooth operations, quadrature, timers), physics/ (equation of
           state, flux and eigensystem), config/ (configuration and
           validation), io/ (input and output files, metadata, checkpoints),
           exact/ (exact solutions), fv/ (mesh, state, boundary conditions,
           initial data, numerical fluxes and their Jacobians, spatial
           operator, time step), diag/ (diagnostics), solver/ (the simulation)
cases/     example input files
test/      test suites (test-drive) and, in data/, reference solutions
python/    post-processing package sod1d_post and its tests (pytest)
scripts/   exact Riemann solver in Python and the scripts of the figures
docs/      documentation, figures, the verification and the bibliography
legacy/    the original MATLAB code (CC-299, 2023)
```

## References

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

[`docs/references.bib`](docs/references.bib) holds these and the other works
cited in the roadmap, in BibTeX format.

## Citing Sod-1D

If you use Sod-1D in your work, please cite it, together with the original
works of the methods you use. The "Cite this repository" button of GitHub,
generated from [CITATION.cff](CITATION.cff), gives the citation in APA and
BibTeX. In LaTeX, add one of the entries below to your `.bib` file and cite it
with `\cite{Macedo_Sod1D}`.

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
