# Roadmap

This document is the development plan of sod1d. Each phase is developed in its
own branch and merged through a pull request after review; the pull request
lists what was done, why, and which tests cover it. Each phase has a GitHub
milestone with the same name.

Notation: $N$ cells, $n_g$ ghost cells on each side, cell averages
$\mathbf q_j(t) \in \mathbb R^3$, $\mathbf Q(t) = [\mathbf q_1(t), \dots, \mathbf q_N(t)] \in \mathbb R^{3 \times N}$,
primitive variables $\mathbf w = [\rho, u, p]^T$, and the semi-discrete system

$$
\frac{\mathrm d \mathbf Q(t)}{\mathrm d t} = \mathcal L_{\boldsymbol\mu}(\mathbf Q(t)),
$$

where $\boldsymbol\mu$ collects the parameters (ratio of specific heats,
initial states, scheme parameters).

## Status

| Phase | Content | Release |
|---|---|---|
| 0 | Repository setup | |
| 1 | Physical core | |
| 2 | Input | |
| 3 | Exact Riemann solver | |
| 4 | First complete solver (first order) | v0.1.0 |
| 5 | Post-processing | |
| 6 | Numerical fluxes | |
| 7 | Second order | v0.2.0 |
| 8 | Implicit time integration | v0.3.0 |
| 9 | Classic schemes of the CC-299 code | v0.4.0 |
| 10 | Verification campaign, documentation | v1.0.0 |
| 11 | Moving mesh (optional) | |
| 12 | Discrete adjoint (future project) | |

## Technical decisions

- Fortran 2018, compiled with `-std=f2018` (gfortran 13) and `-std=f2023`
  (gfortran 14); features specific to Fortran 2023 only when every compiler of
  the CI accepts them.
- Build with fpm; unit tests with test-drive; formatting with fprettify.
- Finite-volume formulation with a cell width $\Delta x_j$ per cell; uniform
  mesh by default.
- Dimensionless variables inside the solver; input in physical or
  dimensionless units.
- Output: CSV written with 17 significant digits (`ES24.16E3`), metadata in
  JSON; checkpoints in binary stream files.
- Numerical kernels are plain procedures without polymorphism, so that an
  automatic-differentiation tool can process them; abstract types are used for
  orchestration only.
- A *differentiable mode*, set in the input, guarantees a differentiable run:
  prescribed time steps, smoothing parameters $\varepsilon > 0$, smooth fluxes
  and limiters only, stop on loss of positivity, Newton-solved implicit steps.
  The input validation rejects incompatible combinations.

## Phases

### Phase 0: repository setup

- Legacy MATLAB code moved to `legacy/matlab/` with its history and a README;
  legacy state tagged `v0-matlab`.
- fpm skeleton, `.gitignore`, `.editorconfig`, `.gitattributes`, LICENSE,
  CITATION.cff, CHANGELOG, README, CONTRIBUTING and this roadmap.
- CI: gfortran 13 and 14, debug and release profiles, formatting checks,
  citation metadata validation.
- README figure and animation of the exact solution of Sod's problem
  (`scripts/readme_figure.py`); they gain the solution of sod1d in phase 10.

Acceptance: `fpm build` and `fpm test` pass in the CI.

### Phase 1: physical core

- `smooth_ops`: smooth absolute value $|z|_\varepsilon = \sqrt{z^2 + \varepsilon^2}$,
  smooth maximum $\max_\varepsilon(a, b) = (a + b + |a - b|_\varepsilon)/2$,
  smooth minimum, and their derivatives.
- `eos_ideal_gas`: conversion $\mathcal P$ from conservative to primitive
  variables, its inverse, speed of sound $a(\rho, p)$.
- `euler_physics`: flux $\mathbf F(\mathbf q)$, Jacobian
  $\partial \mathbf F / \partial \mathbf q$, eigenvalues and left and right
  eigenvectors.

Tests: $\mathcal P(\mathcal P^{-1}(\mathbf w)) = \mathbf w$; Jacobian against
finite differences; $\mathbf A(\mathbf q) \mathbf R(\mathbf q) = \mathbf R(\mathbf q) \boldsymbol\Lambda(\mathbf q)$
and $\mathbf L(\mathbf q) \mathbf R(\mathbf q) = \mathbf I$ with
$\mathbf A(\mathbf q) = \partial \mathbf F / \partial \mathbf q$; homogeneity
$\mathbf F(\mathbf q) = \mathbf A(\mathbf q) \mathbf q$; smooth operations
converge to the exact ones as $\varepsilon \to 0$.

### Phase 2: input

- `config`: namelist groups `&physics`, `&mesh`, `&initial_condition`,
  `&boundary`, `&scheme`, `&time`, `&output` read into `simulation_config`,
  with documented defaults; the groups gain options as the phases advance.
- Validation with clear messages ($\gamma > 1$, $\rho > 0$, $p > 0$, CFL
  within the limit of the integrator, invalid combinations, rules of the
  differentiable mode).
- Parameters overridable from the command line (convergence studies).
- `nondim`: conversion to and from dimensionless variables.

Tests: valid and invalid input files; every expected error is detected.

### Phase 3: exact Riemann solver

- `exact_riemann` (Toro, *Riemann Solvers and Numerical Methods for Fluid
  Dynamics*, ch. 4): pressure function, Newton iteration with adaptive initial
  guess, vacuum detection, sampling at $(x - x_0)/t$.
- `quadrature`: cell averages of the exact solution.
- Command `sod1d exact`, writing the exact solution in the format of the
  numerical output.

Tests: star-region values of the five tests of Toro's chapter 4 (Table 4.3);
comparison with the independent `sodshock` package and with the Python solver
of `scripts/`, with reference data and their provenance stored in
`test/data/`; Galilean invariance (adding a uniform velocity $U$ to both
states shifts the solution by $U t$ and adds $U$ to the velocity).

### Phase 4: first complete solver (first order)

- `mesh` (uniform, or non-uniform from a given stretching function), `state`
  (ghost cells), `boundary` (Dirichlet, transmissive, reflective, periodic).
- `initial_conditions`: Riemann problem with volume fractions in the cell
  containing $x_0$ (so that the initial data are differentiable with respect to
  $x_0$), Woodward-Colella blast wave, Shu-Osher, smooth density wave.
- `spatial_operator` with constant reconstruction and the Rusanov flux.
- `time_step_control`: adaptive CFL or prescribed $\Delta t^n$; the last step
  lands exactly on the final time. Forward Euler.
- `diagnostics` (norms weighted by $\Delta x_j$, conservation, positivity),
  `io_csv`, `metadata`, `checkpoint` (also used to restart a run), `logger`,
  `timer`, `simulation`, and the command `sod1d run`.

Tests: conservation of mass, momentum and energy to round-off with periodic
and reflective boundaries; mirror symmetry; on Sod's problem, $L^1$ convergence
rates close to 1/2 for $\rho$ and close to 1 for $p$ and $u$; a restarted run
reproduces the continuous run bit for bit.

### Phase 5: post-processing

- Python package `sod1d_post`: reading of CSV and JSON; styles `paper` (no
  title, one- or two-column width, vector PDF) and `report` (with title); text
  rendered with LaTeX; labels in English or Portuguese; restrained palette.
- Figures: numerical against exact profiles, comparison of schemes, zoom on the
  contact and the shock, log-log convergence with reference slopes, $x$-$t$
  diagram, conservation history.
- LaTeX tables (booktabs) of errors and rates; one command regenerates every
  figure and table.

Tests: pytest.

### Phase 6: numerical fluxes

- HLL in branch-free form, HLLC, Roe with Harten's entropy fix, Steger-Warming,
  van Leer, AUSM+; each flux is flagged as differentiable or not.
- Smoothing parameter $\varepsilon$ defined per wave field.
- Jacobians $\partial \hat{\mathbf F} / \partial \mathbf q_L$ and
  $\partial \hat{\mathbf F} / \partial \mathbf q_R$: analytic for Rusanov, HLL,
  Steger-Warming and van Leer; for Roe, HLLC and AUSM+ the choice between hand
  derivation and automatic differentiation is made in this phase.

Tests: consistency $\hat{\mathbf F}(\mathbf q, \mathbf q) = \mathbf F(\mathbf q)$;
upwinding in supersonic flow with $\varepsilon = 0$; Jacobians against finite
differences; isolated stationary contact (exact for Roe and HLLC with
$\varepsilon = 0$; the diffusion introduced by $\varepsilon > 0$ is measured);
Toro's numerical tests 1 to 5 with every flux (Toro, chapter 6; there, test 1
is a modified Sod problem whose rarefaction contains a sonic point).

### Phase 7: second order

- `limiters`: van Albada (default, smooth), minmod, MC, superbee, van Leer.
- `reconstruction`: MUSCL in conservative, primitive (default) or
  characteristic variables, valid for variable $\Delta x_j$.
- Positivity check of the reconstructed states: fall back to first order in the
  exploratory mode, stop in the differentiable mode.
- SSP-RK2 and SSP-RK3.

Tests: exact reconstruction of linear data, also on non-uniform meshes;
smooth wave with order close to 2 in $L^1$; convergence rates on Riemann
problems; total variation in time (the van Albada limiter is not strictly TVD
in this scheme).

### Phase 8: implicit time integration

- $\theta$-method solved by Newton's method:
  $\mathbf R(\mathbf Q^{n+1}, \mathbf Q^n) = \mathbf Q^{n+1} - \mathbf Q^n - \Delta t^n [\theta \mathcal L_{\boldsymbol\mu}(\mathbf Q^{n+1}) + (1 - \theta) \mathcal L_{\boldsymbol\mu}(\mathbf Q^n)] = \mathbf 0_{\mathbb R^{3 \times N}}$.
  Its adjoint needs only $\partial \mathbf R / \partial \mathbf Q^{n+1}$ and
  $\partial \mathbf R / \partial \mathbf Q^n$. The linearized version (one Newton
  iteration per step) is a cheap option outside the differentiable mode,
  because its adjoint would need second derivatives of $\mathcal L_{\boldsymbol\mu}$.
- Jacobian of the residual assembled from the flux and reconstruction
  Jacobians, or by finite differences with coloring (5 colors for MUSCL, since
  the residual of cell $i$ depends only on cells $i-2, \dots, i+2$).
- `block_banded`: block LU (3 x 3 blocks) for banded block matrices of variable
  bandwidth.

Tests: quadratic convergence of Newton's method; second order in time for
$\theta = 1/2$; agreement with the explicit solution for small $\Delta t$;
stability on Sod's problem with CFL > 1; block LU against a dense solve.

### Phase 9: classic schemes of the CC-299 code

- Harten (first and second order, explicit and implicit), Lax-Wendroff,
  MacCormack and Beam-Warming, reusing the mesh, boundary and output modules.
  The implicit Steger-Warming scheme of the legacy code becomes the
  $\theta$-method with the Steger-Warming flux.
- Reproduction of the legacy results: the MATLAB code is run in GNU Octave
  (only its file output adapted) on a small case, and a case of the new code
  imitates its mesh, fixed time step and final time; the difference must be
  at round-off level.

### Phase 10: verification campaign, documentation, v1.0.0

- Every case with every scheme on meshes $N, 2N, \dots, 2^k N$: Sod, the
  CC-299 cases (pressure ratios 5 to 100), Lax, Toro 1 to 5, stationary
  contact, Woodward-Colella, Shu-Osher, smooth wave. Fine-mesh reference
  solutions for Woodward-Colella and Shu-Osher, stored with their provenance.
- `docs/`: theory notes in LaTeX (formulation, finite volumes, reconstruction,
  fluxes, time integration, boundary conditions, exact solution, verification)
  and API documentation generated by FORD and published on GitHub Pages.
- Final README with installation, example, convergence table, and the Sod
  figure and animation showing the solution of sod1d against the exact one.
- Release v1.0.0 with a DOI from Zenodo.

### Phase 11 (optional): moving mesh

Mesh redistribution by equidistribution with a fixed number of cells
(Tang and Tang, SIAM J. Numer. Anal. 41, 2003).

### Phase 12 (future): discrete adjoint

A separate project, with binomial checkpointing. The table below lists what
the earlier phases prepare for it.

| Item | Phase |
|---|---|
| `smooth_ops` with $\varepsilon$ per wave field | 1 |
| differentiable mode validated at input | 2 |
| $\mathcal L_{\boldsymbol\mu}$ as a pure function; prescribed $\Delta t^n$; volume-fraction initial data; checkpoints | 4 |
| differentiability flags and Jacobians of the fluxes | 6 |
| stop on loss of positivity | 7 |
| Newton-solved $\theta$-method | 8 |
| kernels without polymorphism | all |

## Verification criteria

- Comparisons with the exact solution use its cell averages, and the norms are
  weighted by the cell widths, $\|\mathbf e\|_1 = \sum_{j=1}^{N} \Delta x_j |e_j|$.
- On Riemann problems the expected $L^1$ rates are about 1 for $p$ and $u$
  (the shock limits them to first order) and about $n/(n+1)$ for $\rho$ for a
  scheme of formal order $n$ (limited by the contact discontinuity). These are
  reference values, not strict bounds: compressive limiters change the rate at
  the contact.
- Regression data are tied to the compiler and flags that produced them;
  across compilers the tolerance is relative, of order $10^{-12}$.
