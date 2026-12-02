# Roadmap

This document is the development plan of sod1d. Each phase is developed in its
own branch and merged through a pull request after review; the pull request
lists what was done, why, and which tests cover it. Each phase has a GitHub
milestone with the same name.

Notation: $N$ cells, $n_g$ ghost cells on each side, $m$ equations ($m = 3$
for one gas, $m = 4$ for two gases), cell averages $𝐪_j(t) \in ℝ^m$,
$𝐐(t) = [𝐪_1(t), \dots, 𝐪_N(t)] \in ℝ^{m \times N}$, primitive variables
$𝐰 = [\rho, u, p]^T$ for one gas, and the semi-discrete system

$$
\frac{\mathrm d 𝐐(t)}{\mathrm d t} = \mathcal L_{𝛍}(𝐐(t)),
$$

where $𝛍$ collects the parameters (ratios of specific heats,
initial states, scheme parameters).

## Scope

The phases cover the shock tube completely: open and closed tubes, one or two
gases, the exact solutions and the classic shock-tube relation, robustness on
severe problems, and a quantitative comparison of the schemes (accuracy,
resolution of discontinuities and cost). Flows with a variable cross-section
(quasi-one-dimensional nozzles) are outside the scope.

## Status

| Phase | Content | Release | State |
|---|---|---|---|
| 0 | Repository setup | | done |
| 1 | Physical core | | done |
| 2 | Input | | done |
| 3 | Exact solutions: Riemann problem, shock reflection, shock-tube relation | | done |
| 4 | First complete solver (first order), open and closed tubes | v0.1.0 | done |
| 5 | Post-processing and solution metrics | | done |
| 6 | Numerical fluxes, including Godunov's | | done |
| 7 | Second order and positivity preservation | v0.2.0 | done |
| 8 | Implicit time integration | v0.3.0 | done |
| 9 | Classic schemes of the CC-299 code | v0.4.0 | next |
| 10 | Two gases | v0.5.0 | planned |
| 11 | Verification campaign, documentation | v1.0.0 | planned |
| 12 | Moving mesh (optional) | | planned |
| 13 | Discrete adjoint (future project) | | planned |

## Technical decisions

- Fortran 2018, compiled with `-std=f2018` (gfortran 13) and `-std=f2023`
  (gfortran 14); features specific to Fortran 2023 only when every compiler of
  the CI accepts them. The CI runs on Linux and on Windows (gfortran and fpm of
  MSYS2).
- Build with fpm; unit tests with test-drive; formatting with fprettify.
- Finite-volume formulation with a cell width $\Delta x_j$ per cell; uniform
  mesh by default.
- The finite-volume framework (mesh, ghost cells, reconstruction, time
  integration, output) works on states with $m$ components; the physics
  (equation of state, flux, eigensystem, wave speeds) lives in kernels per
  model: one gas ($m = 3$) and two gases ($m = 4$, phase 10). The model is
  selected by a flag, so the kernels stay plain procedures.
- The exact solutions accept one ratio of specific heats per side from
  phase 3 on, as the two-gas model requires.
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
- CI: gfortran 13 and 14 on Linux and gfortran of MSYS2 on Windows, debug and
  release profiles, formatting checks, citation metadata validation.
- README figure and animation of the exact solution of Sod's problem
  (`scripts/readme_figure.py`); they gain the solution of sod1d in phase 11.

Acceptance: `fpm build` and `fpm test` pass in the CI.

### Phase 1: physical core

Kernels of the single-gas model ($m = 3$).

- `smooth_ops`: smooth absolute value $|z|_\varepsilon = \sqrt{z^2 + \varepsilon^2}$,
  smooth maximum $\max_\varepsilon(a, b) = (a + b + |a - b|_\varepsilon)/2$,
  smooth minimum, and their derivatives.
- `eos_ideal_gas`: conversion $\mathcal P$ from conservative to primitive
  variables, its inverse, speed of sound $a(\rho, p)$.
- `euler_physics`: flux $𝐅(𝐪)$, Jacobian
  $\partial 𝐅 / \partial 𝐪$, eigenvalues and left and right
  eigenvectors.

Tests: $\mathcal P(\mathcal P^{-1}(𝐰)) = 𝐰$; Jacobian against
finite differences; $𝐀(𝐪) 𝐑(𝐪) = 𝐑(𝐪) 𝚲(𝐪)$
and $𝐋(𝐪) 𝐑(𝐪) = 𝐈$ with
$𝐀(𝐪) = \partial 𝐅 / \partial 𝐪$; homogeneity
$𝐅(𝐪) = 𝐀(𝐪) 𝐪$; smooth operations
converge to the exact ones as $\varepsilon \to 0$.

### Phase 2: input

- `config` and `config_io`: namelist groups `&physics`, `&mesh`,
  `&initial_condition`, `&boundary`, `&scheme`, `&time`, `&output` read into
  `simulation_config_t`, with the defaults of Sod's problem documented in
  `docs/input.md`; the groups gain options as the phases advance. A scan of
  the file reports unknown, repeated and unclosed groups and text outside the
  groups, with their line numbers. The configuration is written back as an
  input file that reads to the same configuration.
- Validation with clear messages ($\gamma > 1$, $\rho > 0$, $p > 0$, CFL
  within the limit of the integrator, invalid combinations, rules of the
  differentiable mode); every problem is reported at once.
- Parameters overridable from the command line as `group.name=value`
  (convergence studies).
- `nondim`: reference scales and conversion to and from dimensionless
  variables; input in dimensionless or SI units.
- Command `sod1d check`, which validates an input file and prints the
  complete configuration.

Tests: defaults, every validation rule, reading of valid and malformed files,
overrides of numbers, arrays and strings, configurations written and read
back, the example cases of `cases/`, the shortest decimal form of reals and
the reference scales.

### Phase 3: exact solutions

- `exact_riemann` (Toro, *Riemann Solvers and Numerical Methods for Fluid
  Dynamics*, ch. 4): pressure function with one ratio of specific heats per
  side, $\gamma_L$ and $\gamma_R$; Newton iteration kept positive, from
  Toro's adaptive initial guess; the vacuum generated between two strong
  rarefactions; sampling at $(x - x_0)/t$.
- `quadrature` and `exact_averages`: cell averages of the exact solution, with
  each cell split at the fronts of the waves and each piece integrated by the
  8-point Gauss-Legendre rule, exact inside the fans for $\gamma = 1.4$ and
  $5/3$.
- `shock_reflection`: shock tube with open, closed (wall) and fixed ends. A
  shock that reaches a wall reflects: the reflected shock solves the Riemann
  problem between the state behind the incident shock and its mirror image
  (same density and pressure, opposite velocity). The ends are examined in the
  order of time, and the solution is exact until the first event it does not
  cover: the reflected shock meets the contact, the head of a rarefaction
  reaches a wall, or a wave reaches a fixed end.
- `shock_tube_relation`: the classic shock-tube relation (Anderson, *Modern
  Compressible Flow*, ch. 7), which gives the diaphragm pressure ratio
  $p_4/p_1$ as a function of the shock Mach number $M_s$ for a driver gas (4)
  and a driven gas (1) with their own ratios of specific heats and speeds of
  sound; its inverse $M_s(p_4/p_1)$ by safeguarded Newton; the largest Mach
  number of a pair of gases; the pressure ratio and the Mach number of the
  reflected shock.
- Command `sod1d exact`, writing the exact cell averages on the mesh of the
  case at the output times, in the CSV format of the numerical output; a C
  helper creates the results folder.

Tests: star regions of Toro's tests 1 to 4 within half a unit of the last
digit of Table 4.3, and of test 5 when its data are the unrounded star states
of tests 3 and 4, from which Toro computed it; Leblanc's problem to 15 digits
against Guermond, Nazarov, Popov and Tomas; point values against the
independent `sodshock` package and the Python solver of `scripts/`, with
reference data and their provenance in `test/data/`; Galilean invariance; the
Rankine-Hugoniot conditions across every shock and the isentropic relations
across every rarefaction, also with $\gamma_L \neq \gamma_R$; the vacuum; the
reflected state at rest with the closed forms of $p_5/p_2$ and of the
reflected Mach number, for one and two gases; mass and energy conserved and
momentum changed by the wall forces in a closed tube; the integral form of the
conservation laws for the cell averages; $M_s(p_4/p_1)$ against the shock
speed of the Riemann problem, for one gas and for helium driving air, and the
Mach numbers of the pressure ratios 5 to 100 of the CC-299 cases.

### Phase 4: first complete solver (first order), open and closed tubes

- `mesh` (uniform, or non-uniform from a given stretching function: the sine
  stretching $X(s) = x_{\min} + L\,(s + \alpha \sin(2\pi s)/(2\pi))$),
  `state` (ghost cells), `boundary` (Dirichlet, transmissive, reflective
  wall, periodic).
- `initial_conditions`: Riemann problem with volume fractions in the cell
  containing $x_0$ (so that the initial data are differentiable with respect to
  $x_0$), Woodward-Colella blast wave, Shu-Osher, smooth density wave.
- Closed tube: Sod's problem between two walls, run past the reflections of the
  waves at the ends.
- `spatial_operator` with constant reconstruction and the Rusanov flux, written
  for states with $m$ components.
- `time_step_control`: adaptive CFL or prescribed $\Delta t^n$; the last step
  lands exactly on the final time. Forward Euler.
- `diagnostics` (norms weighted by $\Delta x_j$, errors against the exact
  solution when there is one, conservation, positivity), `timer` (wall-clock
  and CPU time of the run and of its main parts), `io_csv`, `metadata` (case,
  scheme, errors and times in JSON), `checkpoint` (also used to restart a run),
  `logger`, `simulation`, and the command `sod1d run`.

Tests: conservation of mass, momentum and energy to round-off with periodic
boundaries; with walls, mass and energy conserved to round-off and momentum
changed only by the pressure forces on the walls; mirror symmetry; on Sod's
problem, $L^1$ convergence rates tending to 1/2 for $\rho$ and to 1 for $p$
and $u$ (0.64, 0.76 and 0.80 from 400 to 800 cells); first order on the
density wave; the closed tube against the exact solution of phase 3 until the
reflected shock meets the contact (at $t \approx 0.4068$ for Sod's problem on
$[0, 1]$); a restarted run reproduces the continuous run bit for bit.

### Phase 5: post-processing and solution metrics

- Python package `sod1d_post`: reading of CSV and JSON; styles `paper` (no
  title, one- or two-column width, vector PDF) and `report` (with title); text
  rendered with LaTeX; labels in English or Portuguese; restrained palette.
- Figures: numerical against exact profiles, comparison of schemes, zoom on the
  contact and the shock, log-log convergence with reference slopes, $x$-$t$
  diagram (with the reflections in a closed tube), conservation history.
- Metrics of a solution: positions of the shock and of the contact, and their
  widths in cells; growth of the contact width in time; overshoots and
  undershoots at the discontinuities; entropy error and wall heating (the
  spurious rise of internal energy, with a density undershoot, at a wall or at
  a contact).
- Work-precision diagrams: error against CPU time, from the times recorded by
  the solver.
- LaTeX tables (booktabs) of errors, rates and metrics; one command regenerates
  every figure and table.

Tests: pytest; the metrics are checked on synthetic profiles of known position
and width.

Done as planned; the solver gained the outputs the package needs, the
conservation of each snapshot and the wave structure of the exact solution in
`run.json`, so that the package reads only documented outputs. The
definitions of the metrics are in `docs/post-processing.md`.

### Phase 6: numerical fluxes

- Godunov's flux (Godunov, *Mat. Sb.* 47, 1959), from the exact Riemann solver
  of phase 3; it is not differentiable and serves as the reference flux of the
  comparisons.
- HLL in branch-free form, HLLC, Roe with Harten's entropy fix, Steger-Warming,
  van Leer, AUSM+; each flux is flagged as differentiable or not.
- Wave-speed estimates of HLL and HLLC under which the first-order scheme
  preserves the positivity of density and pressure (Einfeldt, Munz, Roe and
  Sjögreen, *J. Comput. Phys.* 92, 1991).
- Smoothing parameter $\varepsilon$ defined per wave field.
- Jacobians $\partial \hat{𝐅} / \partial 𝐪_L$ and
  $\partial \hat{𝐅} / \partial 𝐪_R$: analytic for Rusanov, HLL,
  Steger-Warming and van Leer; for Roe, HLLC and AUSM+ the choice between hand
  derivation and automatic differentiation is made in this phase.

Tests: consistency $\hat{𝐅}(𝐪, 𝐪) = 𝐅(𝐪)$;
upwinding in supersonic flow with $\varepsilon = 0$; Jacobians against finite
differences; isolated stationary contact (exact for Godunov, and for Roe and
HLLC with $\varepsilon = 0$; the diffusion introduced by $\varepsilon > 0$ is
measured); Toro's numerical tests 1 to 5 with every flux (Toro, chapter 6;
there, test 1 is a modified Sod problem whose rarefaction contains a sonic
point); on Toro's test 2 (two strong rarefactions, close to vacuum), density
and pressure stay positive with Godunov, HLL and HLLC, and the failures of the
other fluxes are documented.

Done, with these decisions and results:

- One smoothing parameter for every field: each eigenvalue or wave speed is
  smoothed on its own, with the same $\varepsilon$, and the acoustic fields of
  the Roe flux also have Harten's fix, $\delta = \delta_0 (|\tilde u| + \tilde a)$
  with $\delta_0$ = `scheme.entropy_fix` (default 0.1). A smaller
  $\varepsilon$ for the contact field is left to the sensitivity studies of
  phase 13.
- Jacobians: analytic for Rusanov, HLL, Steger-Warming and van Leer; those of
  Roe, HLLC and AUSM+ will come from automatic differentiation in phase 13,
  checked against the analytic ones, since by hand they need the derivatives
  of the averages, wave strengths, eigenvectors, entropy fix and star states.
- The stationary contact is exact for Godunov, Roe, HLLC and AUSM+ with
  $\varepsilon = 0$; with $\varepsilon > 0$ the Roe and HLLC fluxes carry the
  mass flux $\varepsilon (\rho_L - \rho_R) / 2$.
- Toro's tests (`cases/toro_1.nml` to `toro_5.nml`, 100 cells, CFL 0.9): every
  flux is at least as accurate as Rusanov's; in test 2 all fluxes but Roe's
  keep density and pressure positive without halved steps, and the Roe flux
  stops at step 10 (Einfeldt et al. showed that no linearized flux is
  positive in general); AUSM+ halves 9 steps in test 3. The errors are kept
  as reference values of the tests.
- `docs/numerical-fluxes.md` gives the formulas, and `docs/verification`
  compares the fluxes on Sod's problem and Toro's tests.

### Phase 7: second order and positivity preservation

- `limiters`: van Albada (default, smooth), minmod, MC, superbee, van Leer.
- `reconstruction`: MUSCL in conservative, primitive (default) or
  characteristic variables, valid for variable $\Delta x_j$.
- `positivity`: positivity-preserving limiter (Perthame and Shu, *Numer.
  Math.* 73, 1996; Zhang and Shu, *J. Comput. Phys.* 229, 2010). The slope of
  each cell is scaled toward the cell average so that the reconstructed states
  keep density and pressure above small thresholds; with a time step under
  which the first-order scheme preserves positivity, the cell averages stay
  admissible. In the differentiable mode the scaling factor uses the smooth
  minimum, which never exceeds the minimum and therefore never weakens the
  limiting.
- Loss of positivity of a cell average, possible only if that time-step
  condition is violated: the step is repeated with half the time step in the
  exploratory mode, and the run stops in the differentiable mode.
- SSP-RK2 and SSP-RK3, convex combinations of forward Euler steps, which keep
  the positivity of each step.

Tests: exact reconstruction of linear data, also on non-uniform meshes;
smooth wave with order close to 2 in $L^1$, with and without the positivity
limiter; convergence rates on Riemann problems; total variation in time (the
van Albada limiter is not strictly TVD in this scheme); Leblanc's shock tube
($\gamma = 5/3$ on $[0, 9]$, $x_0 = 3$, final time 6, left and right states
$[\rho, u, p] = [1,\ 0,\ (\gamma - 1) 10^{-1}]$ and
$[10^{-3},\ 0,\ (\gamma - 1) 10^{-10}]$, as in Guermond, Nazarov, Popov and
Tomas, *SIAM J. Sci. Comput.* 40, 2018) and Toro's test 2 run to the final
time with positive density and pressure.

Done, with these decisions and results:

- MUSCL reconstructs the primitive variables by default, also the
  conservative or the characteristic ones; the slopes come from the
  distances between cell centres, so linear data are exact on any mesh. Two
  ghost cells per side, with widths from the other end (periodic) or mirrored
  (the other conditions).
- The van Albada limiter is the default, and the only one of the
  differentiable mode. Its parameter is $e^2 = \Delta x_j W_j^2$ (slopes;
  $\Delta x_j^3 W_j^2$ for differences) with a scale $W_j$ of each variable
  in the cell ($\rho$, $a$, $p$ for the primitive variables), so the limiter
  does not depend on the size of the variable. Without the scale,
  $e^2 = \Delta x_j$ left the gas behind the contact of Leblanc's shock tube,
  of density $4 \cdot 10^{-3}$, nearly unlimited: its density fell to 0.0018
  on 900 cells, and to 0.0035 with the scale.
- The positivity limiter scales the slope of a cell in two steps (density,
  then pressure, by its concavity) toward bounds $\min(10^{-13}, \bar\rho)$
  and $\min(10^{-13}, \bar p)$, with the ratios capped at 2 so that the
  smooth minima of the differentiable mode have no cancellation; with
  $\theta = 1$ it leaves the states bit for bit. Its guarantee needs the cell
  average to be the mean of the face states, exact for the conservative and
  characteristic variables and up to $O(\Delta x^2)$ for the primitive ones.
  With it, every set of variables with every limiter ran Leblanc's shock tube
  and Toro's test 2 without halved steps; without it 14 of these 30 runs
  failed, none with the primitive variables.
- The spatial operator evaluates fluxes only on positive face states; when
  the reconstruction of $𝐐^n$ has faces that are not positive, the
  run stops at once, since halving the step cannot change them.
- SSP-RK2 and SSP-RK3 in the form of Shu and Osher; the fluxes through the
  ends follow the stages, so conservation holds to rounding. The CFL limit is
  1/2 with MUSCL for every integrator, and `time.cfl` is checked only for
  adaptive steps.
- Results ([docs/verification](docs/verification/README.md)): observed order
  2.16 on the density wave with van Albada (1.91 to 2.04 with the classic
  limiters), the same in the differentiable mode; on Sod's problem with 1600
  cells the error of the density is 4.8 times smaller than at first order
  with the same flux, the contact spread over 10 cells instead of 37; on
  Leblanc's shock tube the error is 3.9 to 7.1 times smaller from 450 to
  3600 cells; on Toro's tests 1.05 (test 5, whose contact at rest HLLC already
  keeps sharp) to 2.1 times. `docs/reconstruction.md` gives the formulas.

### Phase 8: implicit time integration

- $\theta$-method solved by Newton's method:
  $𝐑(𝐐^{n+1}, 𝐐^n) = 𝐐^{n+1} - 𝐐^n - \Delta t^n [\theta \mathcal L_{𝛍}(𝐐^{n+1}) + (1 - \theta) \mathcal L_{𝛍}(𝐐^n)] = 𝟎_{ℝ^{m \times N}}$.
  Its adjoint needs only $\partial 𝐑 / \partial 𝐐^{n+1}$ and
  $\partial 𝐑 / \partial 𝐐^n$. The linearized version (one Newton
  iteration per step) is a cheap option outside the differentiable mode,
  because its adjoint would need second derivatives of $\mathcal L_{𝛍}$.
- Jacobian of the residual assembled from the flux and reconstruction
  Jacobians, or by finite differences with coloring (5 colors for MUSCL, since
  the residual of cell $i$ depends only on cells $i-2, \dots, i+2$).
- `block_banded`: block LU ($m \times m$ blocks) for banded block matrices of
  variable bandwidth.

Tests: quadratic convergence of Newton's method; second order in time for
$\theta = 1/2$; agreement with the explicit solution for small $\Delta t$;
stability on Sod's problem with CFL > 1; block LU against a dense solve.

Done, with these decisions and results:

- `time.integrator = "theta"` with `time.theta` in $[1/2, 1]$, where the
  method is A-stable: no CFL limit, and a prescribed step is accepted at any
  CFL number. Newton's method starts from $𝐐^n$, damps its corrections
  by halving (at most 10 times) while an iterate is not admissible, and stops
  when $\max_{j,c} |R_{c,j}| / W_c$ is at most `time.newton_tolerance`
  ($10^{-10}$), with $𝐖 = [\max \rho, \max(|m| + \rho a), \max E]^T$ from
  $𝐐^n$. The last iterate $𝐐^\ast$ gives the step in conservation form
  $𝐐^{n+1} = 𝐐^\ast - 𝐑(𝐐^\ast)$, whose fluxes through the ends
  are those of $\mathcal L_{𝛍}(𝐐^\ast)$ and $\mathcal L_{𝛍}(𝐐^n)$, so
  the conservation defect stays at rounding whatever the residual. A step
  whose iterations fail is halved in the exploratory mode, as a step that
  loses positivity; the differentiable mode stops and says why.
- The linearized θ-method (`time.linearized`) takes the first Newton
  iterate, with linearized fluxes through the ends, which keeps it
  conservative; it is second order for $\theta = 1/2$ (a Rosenbrock method)
  and refused in the differentiable mode.
- The Jacobian is assembled face by face from the derivatives of the face
  fluxes, so that its columns telescope as $\mathcal L_{𝛍}$ does:
  analytic for constant reconstruction with Rusanov, HLL, Steger–Warming and
  van Leer, and by forward differences of the face fluxes with coloring for
  every scheme. A face flux depends on $2 n_g$ consecutive cells, so $2 n_g$
  colors suffice (4 for MUSCL instead of the 5 that differences of the
  residuals need), with colors of their own for the last $N \bmod 2 n_g$
  cells of a periodic domain. `time.jacobian = "auto"` takes the analytic
  one where it exists.
- `block_banded` stores a block matrix inside its envelope, with the corners
  of periodic boundaries in the last rows and columns, and factors it by a
  block Doolittle LU without pivoting between blocks; the diagonal blocks
  are inverted by Gauss–Jordan elimination with partial pivoting, and a
  singular one is reported.
- `run.json` records the Newton iterations (`newton`), and the checkpoints
  (format 3) carry them, so a restart reproduces the run bit for bit.
- Results ([docs/verification](docs/verification/README.md)): on the
  density wave the observed orders in time are 0.99 for backward Euler and
  2.00 for the trapezoidal rule, with the analytic Jacobian and with the
  differences; Newton's method converges quadratically and takes 3.0 to 4.0
  iterations per step on Sod's problem at first order up to CFL 20 (at most
  5), with no halved step, a monotone density and a conservation defect
  below $2.2 \cdot 10^{-14}$; with MUSCL the trapezoidal rule is the more
  accurate at CFL 2 and oscillates at CFL 5 and 10, where backward Euler
  stays within 6.5 % of the total variation of a monotone profile. On Sod's
  problem the explicit integrators reach every error sooner: on 1600 cells
  an implicit step costs 23 times a step of forward Euler at first order and
  57 times one of SSP-RK3 with MUSCL (ratios of processor times, which vary
  from run to run). `docs/implicit.md` gives the formulas.

### Phase 9: classic schemes of the CC-299 code

- Harten (first and second order, explicit and implicit), Lax-Wendroff,
  MacCormack and Beam-Warming, reusing the mesh, boundary and output modules.
  The implicit Steger-Warming scheme of the legacy code becomes the
  $\theta$-method with the Steger-Warming flux.
- Reproduction of the legacy results: the MATLAB code is run in GNU Octave
  (only its file output adapted) on a small case, and a case of the new code
  imitates its mesh, fixed time step and final time; the difference must be
  at round-off level.

### Phase 10: two gases

- Model with $m = 4$: the Euler equations and a fourth equation that
  identifies the gas, each gas with its own ratio of specific heats. Two
  formulations:
  - conservative: the partial density $\rho Y$ of the first gas, with the
    ratio of specific heats of the mixture computed from the mass fraction
    $Y$; it produces spurious pressure oscillations at the interface between
    the gases, which are measured;
  - quasi-conservative ($\gamma$-model; Abgrall, *J. Comput. Phys.* 125, 1996;
    Shyue, *J. Comput. Phys.* 142, 1998): transport of $1/(\gamma - 1)$ in
    non-conservative form, discretized consistently with the energy equation,
    so that uniform pressure and velocity stay uniform across the interface.
- Kernels of the two-gas model (equation of state, flux, eigensystem, wave
  speeds); the fluxes of phase 6 that extend to it (Godunov with
  $\gamma_L \neq \gamma_R$, Rusanov, HLL, HLLC), the reconstruction and the
  positivity limiter of phase 7; mesh, boundaries, time integration and output
  are reused.
- Cases: an interface between two gases advected at uniform pressure and
  velocity, a helium-air shock tube, a shock-interface interaction, and the
  shock-tube relation with a helium driver.

Tests: the advected interface keeps pressure and velocity uniform to round-off
with the $\gamma$-model; the helium-air shock tube against the exact solution
with $\gamma_L \neq \gamma_R$; the shock-interface interaction against the
exact solution of the Riemann problem formed when the shock reaches the
interface, until the next wave interaction; with the same gas on both sides,
the two-gas model reproduces the single-gas results to round-off.

### Phase 11: verification campaign, documentation, v1.0.0

- Every case with every scheme on meshes $N, 2N, \dots, 2^k N$: Sod, Lax, Toro
  1 to 5, Leblanc, the stationary contact, Woodward-Colella, Shu-Osher, the
  smooth wave, the closed tube and the two-gas cases. Fine-mesh reference
  solutions for the cases without an exact solution (Woodward-Colella,
  Shu-Osher, the closed tube after the first wave interactions), stored with
  their provenance.
- Shock-tube study: the shock Mach number measured from the computed shock
  position, against the shock-tube relation of phase 3, for the pressure
  ratios 5 to 100 of the CC-299 cases and for air and helium drivers.
- The metrics of phase 5 for every scheme: errors and rates, widths of the
  shock and of the contact, overshoots, entropy and wall-heating errors, and
  work-precision diagrams.
- `docs/`: theory notes in LaTeX (formulation, finite volumes, reconstruction,
  fluxes, positivity, time integration, boundary conditions, exact solutions,
  two gases, verification) and API documentation generated by FORD and
  published on GitHub Pages.
- Final README with installation, example, convergence table, and the Sod
  figure and animation showing the solution of sod1d against the exact one.
- Release v1.0.0 with a DOI from Zenodo.

### Phase 12 (optional): moving mesh

Mesh redistribution by equidistribution with a fixed number of cells
(Tang and Tang, SIAM J. Numer. Anal. 41, 2003).

### Phase 13 (future): discrete adjoint

A separate project, with binomial checkpointing. The table below lists what
the earlier phases prepare for it.

| Item | Phase |
|---|---|
| `smooth_ops` with $\varepsilon$ per wave field | 1 |
| differentiable mode validated at input | 2 |
| $\mathcal L_{𝛍}$ as a pure function; prescribed $\Delta t^n$; volume-fraction initial data; checkpoints | 4 |
| differentiability flags and Jacobians of the fluxes | 6 |
| positivity limiter with the smooth minimum; stop on loss of positivity | 7 |
| Newton-solved $\theta$-method | 8 |
| kernels without polymorphism | all |

## Verification criteria

- Comparisons with the exact solution use its cell averages, and the norms are
  weighted by the cell widths, $\|𝐞\|_1 = \sum_{j=1}^{N} \Delta x_j |e_j|$.
- On Riemann problems the expected $L^1$ rates are about 1 for $p$ and $u$
  (the shock limits them to first order) and about $n/(n+1)$ for $\rho$ for a
  scheme of formal order $n$ (limited by the contact discontinuity). These are
  reference values, not strict bounds: compressive limiters change the rate at
  the contact.
- Positivity: on Leblanc's problem and on Toro's test 2, density and pressure
  stay above the thresholds of the limiter at every stage of every step.
- Two gases: an isolated interface keeps pressure and velocity uniform to
  round-off with the $\gamma$-model.
- Regression data are tied to the compiler and flags that produced them;
  across compilers the tolerance is relative, of order $10^{-12}$.
