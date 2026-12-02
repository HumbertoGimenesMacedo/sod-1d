# Input files

A simulation of sod1d is described by an input file made of Fortran namelist
groups. Every group and every parameter is optional: what is missing keeps its
default, and the defaults are Sod's problem on $[0, 1]$ with 400 cells, solved
to $t = 0.2$ by the first-order scheme. An empty file is therefore a valid
case, and [`cases/sod.nml`](../cases/sod.nml) writes those defaults out.

The options listed here are those of the solver of version 0.3.0: eight
numerical fluxes (phase 6), the first-order scheme and the second-order MUSCL
scheme with its limiters and strong-stability-preserving Runge–Kutta methods
(phase 7, [docs/reconstruction.md](reconstruction.md)), and the implicit
θ-method solved by Newton's method (phase 8, [docs/implicit.md](implicit.md));
the later phases of the [roadmap](../ROADMAP.md) add the classic schemes of
the legacy code, initial conditions and the two-gas model. The results of a run are described in
[docs/output.md](output.md).

## Contents

- [Format](#format)
- [Checking an input file](#checking-an-input-file)
- [Command-line overrides](#command-line-overrides)
- [Running a case](#running-a-case)
- [Units](#units)
- [Groups and parameters](#groups-and-parameters)
- [Differentiable mode](#differentiable-mode)
- [Exact solution](#exact-solution)

## Format

```fortran
! cases/sod.nml (excerpt)
&mesh
    x_min = 0.0
    x_max = 1.0
    n_cells = 400
/

&initial_condition
    x0 = 0.5
    left = 1.0, 0.0, 1.0        ! density, velocity, pressure
    right = 0.125, 0.0, 0.1
/
```

- A group starts with `&name` and ends with `/`. The groups may come in any
  order, each at most once.
- Parameters are written `name = value` and separated by commas or new lines.
  Arrays are lists of values (`left = 1.0, 0.0, 1.0`); one element can be set
  alone (`left(3) = 0.5`).
- Strings are written between quotes (`flux = "rusanov"`). The names of groups
  and parameters, and the values of the options, are case-insensitive; the
  results folder keeps its case.
- `!` starts a comment, except inside a string.

Before the groups are read, the file is scanned, and these problems are
reported with their line numbers: an unknown group, a group that appears
twice, a group without its closing `/`, and text outside the groups. The
reader also reports unknown parameters and values of the wrong type. Then the
whole configuration is validated, and every problem found is listed at once.

## Checking an input file

```sh
fpm run -- check cases/sod.nml
```

`sod1d check FILE` reads and validates the file. If the input is valid, the
command prints the complete configuration, with every parameter of every
group, as an input file that reads back to the same configuration; otherwise
it lists the problems on the standard error and exits with status 1:

```text
sod1d: case.nml: line 1: unknown group &phyiscs; the groups are &physics, &mesh, &initial_condition, &boundary, &scheme, &time, &output
sod1d: case.nml: time.cfl = 1.5: must lie in (0, 1.0] for this integrator and reconstruction
```

## Command-line overrides

Any parameter can be changed from the command line, after the input file, as
`group.name=value`:

```sh
fpm run -- check cases/sod.nml mesh.n_cells=800 time.cfl=0.5 boundary.left=reflective
```

- The overrides are applied after the file, in their order, so the last one
  wins.
- Strings need no quotes (`output.folder=results/sod_800`).
- Arrays take a list (`initial_condition.right=0.125,0,0.1`); an element is
  written with its index, quoted for the shell because of the parentheses
  (`'initial_condition.left(3)=0.5'`).

With `sod1d check FILE overrides... > resolved.nml`, the configuration of a
case of a convergence study is kept as an input file.

## Running a case

```sh
fpm run -- run cases/sod.nml
fpm run -- run cases/sod.nml mesh.n_cells=800 output.folder=results/sod_800
```

`sod1d run FILE [--restart CHECKPOINT] [GROUP.NAME=VALUE ...]` reads and
validates the input as `check` does, with the same overrides, and runs the
case: it writes the solution at the output times, the metadata of the run
(`run.json`) and, if requested, checkpoints, all described in
[docs/output.md](output.md). With `--restart CHECKPOINT` it continues a run
saved in a checkpoint, with the same results as a run that was never
interrupted. A problem that stops the run (the largest number of steps
reached, a prescribed step above the CFL limit, a loss of positivity that the
mode does not correct) is written to the standard error, and the program exits
with status 1.

## Units

By default the input is dimensionless. With `units = "si"` in `&physics`,
lengths are in metres, times in seconds, densities in kg/m³, velocities in
m/s and pressures in Pa. The solver works with dimensionless variables built
from a reference length $L$, density $\rho_{\mathrm{ref}}$ and pressure
$p_{\mathrm{ref}}$:

$$
u_{\mathrm{ref}} = \sqrt{p_{\mathrm{ref}} / \rho_{\mathrm{ref}}}, \qquad
t_{\mathrm{ref}} = L / u_{\mathrm{ref}},
$$

and lengths, times, densities, velocities and pressures are divided by $L$,
$t_{\mathrm{ref}}$, $\rho_{\mathrm{ref}}$, $u_{\mathrm{ref}}$ and
$p_{\mathrm{ref}}$. The Euler equations and the ideal-gas law keep their form,
with the same ratio of specific heats. A reference value left at 0 takes its
default: the length of the domain, and the density and the pressure of the
left state. Results are written in the units of the input.
[`cases/cc299_ratio_10.nml`](../cases/cc299_ratio_10.nml) is an example in SI
units.

The smoothing parameter of `&scheme` is always dimensionless.

## Groups and parameters

### `&physics`

| Parameter | Type | Default | Description |
|---|---|---|---|
| `gamma` | real | `1.4` | ratio of specific heats, $\gamma > 1$ |
| `units` | string | `"dimensionless"` | units of the input: `"dimensionless"` or `"si"` |
| `length_ref` | real | `0.0` | reference length $L$ (m); 0: length of the domain; only with `"si"` |
| `density_ref` | real | `0.0` | reference density (kg/m³); 0: left density; only with `"si"` |
| `pressure_ref` | real | `0.0` | reference pressure (Pa); 0: left pressure; only with `"si"` |

### `&mesh`

| Parameter | Type | Default | Description |
|---|---|---|---|
| `spacing` | string | `"uniform"` | distribution of the cells: `"uniform"` or `"sine"` |
| `stretching` | real | `0.0` | amplitude $\alpha$ of the sine spacing, in $(-1, 1)$; only with `"sine"` |
| `x_min` | real | `0.0` | left end of the domain |
| `x_max` | real | `1.0` | right end of the domain, `x_max > x_min` |
| `n_cells` | integer | `400` | number of cells, at least 1 |

The faces of the cells are $x_j = X(j/N)$, $j = 0, \dots, N$, with
$L = x_{\max} - x_{\min}$ and

$$
X(s) = x_{\min} + L\, s \quad \text{(uniform)}, \qquad
X(s) = x_{\min} + L \left(s + \frac{\alpha}{2\pi} \sin(2\pi s)\right) \quad \text{(sine)}.
$$

The width of the sine cells is close to $(L/N)\,(1 + \alpha \cos(2\pi s))$: for
$\alpha > 0$ the cells at the centre of the domain are smaller than those at
the ends by the factor $(1 - \alpha)/(1 + \alpha)$, and for $\alpha < 0$ they
are larger. Both meshes are symmetric about the centre, and their end faces
are $x_{\min}$ and $x_{\max}$ exactly.

### `&initial_condition`

| Parameter | Type | Default | Description |
|---|---|---|---|
| `problem` | string | `"riemann"` | kind of initial data, below |
| `x0` | real | `0.5` | position of the discontinuity (`"riemann"` and `"shu_osher"`), inside the domain |
| `left` | real(3) | `1.0, 0.0, 1.0` | state left of `x0` (`"riemann"`): density, velocity, pressure |
| `right` | real(3) | `0.125, 0.0, 0.1` | state right of `x0` (`"riemann"`): density, velocity, pressure |

Densities and pressures must be positive. The problems, with
$L = x_{\max} - x_{\min}$ and the states written $[\rho, u, p]$:

| `problem` | Initial data | Standard case |
|---|---|---|
| `"riemann"` | `left` for $x < x_0$, `right` for $x > x_0$ | Sod's problem (the defaults), $t = 0.2$ |
| `"woodward_colella"` | $\rho = 1$, $u = 0$, and $p = 1000$ for $x < x_{\min} + L/10$, $p = 0.01$ in the middle, $p = 100$ for $x > x_{\min} + 9L/10$ [Woodward and Colella, 1984] | $[0, 1]$, reflective ends, $t = 0.038$ |
| `"shu_osher"` | $[3.857143, 2.629369, 10.33333]$ for $x < x_0$, $[1 + 0.2 \sin(5x), 0, 1]$ for $x > x_0$ [Shu and Osher, 1989] | $[-5, 5]$, $x_0 = -4$, $t = 1.8$ |
| `"density_wave"` | $\rho = 1 + 0.2 \sin(2\pi (x - x_{\min})/L)$, $u = 1$, $p = 1$ | periodic ends; after $t = L$ the wave is back in place |

Each cell takes the exact cell average of the conservative variables of the
initial data. A cell cut by a discontinuity takes the states weighted by the
fractions of the cell on each side, so the initial data are a continuous
function of `x0`, differentiable except where `x0` falls on a cell face; the
averages of the sines are computed in closed form. The cases
[`woodward_colella.nml`](../cases/woodward_colella.nml),
[`shu_osher.nml`](../cases/shu_osher.nml) and
[`density_wave.nml`](../cases/density_wave.nml) set up the standard cases, and
[`toro_1.nml`](../cases/toro_1.nml) to [`toro_5.nml`](../cases/toro_5.nml)
the five Riemann problems with which Toro compares numerical fluxes, on 100
cells with the CFL number 0.9. [`leblanc.nml`](../cases/leblanc.nml) is
Leblanc's shock tube [Guermond et al., 2018]: $\gamma = 5/3$ on $[0, 9]$, the
jump at $x_0 = 3$ between $[1, 0, (\gamma - 1) 10^{-1}]$ and
$[10^{-3}, 0, (\gamma - 1) 10^{-10}]$, to $t = 6$, solved at second order with
the positivity limiter.

### `&boundary`

| Parameter | Type | Default | Description |
|---|---|---|---|
| `left` | string | `"transmissive"` | condition at `x_min` |
| `right` | string | `"transmissive"` | condition at `x_max` |

The conditions are `"transmissive"` (the state of the last cell is copied
outside, so that waves leave the domain with little reflection), `"reflective"`
(a solid wall: the
state is mirrored with the opposite velocity), `"dirichlet"` (the initial state
of that side is kept outside) and `"periodic"`, which must be set at both
ends.

### `&scheme`

| Parameter | Type | Default | Description |
|---|---|---|---|
| `mode` | string | `"exploratory"` | `"exploratory"` or `"differentiable"` |
| `flux` | string | `"rusanov"` | numerical flux: `"rusanov"`, `"hll"`, `"hllc"`, `"roe"`, `"godunov"`, `"steger_warming"`, `"van_leer"` or `"ausm_plus"` ([docs/numerical-fluxes.md](numerical-fluxes.md)) |
| `reconstruction` | string | `"constant"` | reconstruction in each cell: `"constant"` (first order) or `"muscl"` (linear, second order; [docs/reconstruction.md](reconstruction.md)) |
| `variables` | string | `"primitive"` | variables reconstructed by MUSCL: `"primitive"` ($\rho$, $u$, $p$), `"conservative"` ($\rho$, $\rho u$, $E$) or `"characteristic"` (the wave fields of the Euler equations) |
| `limiter` | string | `"van_albada"` | slope limiter of MUSCL: `"van_albada"` (smooth), `"minmod"`, `"mc"`, `"superbee"` or `"van_leer"` |
| `positivity` | logical | `.true.` | positivity-preserving limiter of MUSCL, which keeps the density and the pressure of the face states above $\min(10^{-13}, \bar\rho_j)$ and $\min(10^{-13}, \bar p_j)$ |
| `smoothing` | real | `0.0` | parameter $\varepsilon$ of the smooth absolute value, maximum and minimum of the fluxes and of the positivity limiter; 0: exact operations |
| `entropy_fix` | real | `0.1` | parameter $\delta_0$ of Harten's entropy fix of the Roe flux, in $[0, 1]$: the absolute values of the acoustic eigenvalues below $\delta = \delta_0 (\lvert\tilde u\rvert + \tilde a)$ are replaced by a parabola ([docs/numerical-fluxes.md](numerical-fluxes.md#roe)); 0: no fix |

### `&time`

| Parameter | Type | Default | Description |
|---|---|---|---|
| `integrator` | string | `"forward_euler"` | time integrator: `"forward_euler"`, `"ssp_rk2"` or `"ssp_rk3"` (strong-stability-preserving Runge–Kutta methods of orders 2 and 3), or `"theta"`, the implicit θ-method ([docs/implicit.md](implicit.md)) |
| `t_final` | real | `0.2` | final time, positive |
| `cfl` | real | `0.8` | CFL number of the adaptive time step, in $(0, 1]$ with constant reconstruction and in $(0, 0.5]$ with MUSCL, any positive number with `"theta"`; not used when `dt > 0` |
| `dt` | real | `0.0` | prescribed time step; 0: adaptive, from `cfl` |
| `max_steps` | integer | `1000000` | largest number of time steps of the run, counted from $t = 0$ |
| `theta` | real | `1.0` | $\theta$ of the θ-method, in $[1/2, 1]$: 1 is backward Euler, 1/2 the trapezoidal rule |
| `newton_tolerance` | real | `1e-10` | Newton's method stops when $\max_{j,c} \lvert R_{c,j} \rvert / W_c$ is at most this, in $(0, 1)$ |
| `newton_max_iterations` | integer | `25` | most Newton iterations of a step, at least 1 |
| `linearized` | logical | `.false.` | one Newton iteration per step (the linearized θ-method); not in the differentiable mode |
| `jacobian` | string | `"auto"` | Jacobian of Newton's method: `"analytic"` (constant reconstruction with the fluxes `rusanov`, `hll`, `steger_warming` and `van_leer`), `"finite_differences"` (every scheme) or `"auto"`, the analytic one where it exists |

The parameters of the θ-method are checked whatever the integrator, so that
a case can switch to it from the command line (`time.integrator=theta`).

The CFL number of a step $\Delta t$ is
$\nu = \Delta t \max_j (|u_j| + a_j)/\Delta x_j$, with the speed of sound
$a_j$ of cell $j$. Its limit is 1 with constant reconstruction and 1/2 with
MUSCL, whatever the explicit integrator: the Runge–Kutta methods are convex
combinations of forward Euler steps, which keep the properties of a forward
Euler step under the same limit. The θ-method has no limit: for
$\theta \ge 1/2$ it is A-stable, and the CFL number only sets the accuracy. The adaptive step has $\nu$ = `cfl`, so the
default `cfl = 0.8` must be lowered for MUSCL (to 0.45, say); a prescribed
step whose CFL number exceeds the limit stops the run, and `cfl` is then not
checked. In both cases a step that would pass an output time
$t_k$ is shortened to end on it, so the snapshots are at the $t_k$ exactly and
the run ends exactly at `t_final`; a step that would stop short of $t_k$ by
less than $10^{-9}$ of its length is stretched to $t_k$ instead, so that the
rounding errors of the accumulated time never leave a tiny last step.

In the exploratory mode, a step at a stage of which some cell has a density
or a pressure that is not positive, or an implicit step whose Newton
iterations fail (no convergence within `newton_max_iterations`, a singular
matrix or states that are not positive), is halved and taken again, at most
20 times; the number of halvings is reported in `run.json`. The
differentiable mode stops the run instead. A reconstruction whose face states are not
positive (possible with MUSCL without the positivity limiter, near vacuum)
stops the run at once if it is that of the state at the start of the step,
which halving cannot change, and counts as a loss of positivity at the later
stages.

### `&output`

| Parameter | Type | Default | Description |
|---|---|---|---|
| `folder` | string | `""` | results folder; empty: `results/` followed by the name of the input file without its extension |
| `n_snapshots` | integer | `1` | the solution is written at $t_k = k\, t_{\mathrm{final}} / n$, $k = 0, \dots, n$, with $n$ = `n_snapshots` |
| `log_every` | integer | `100` | time steps between progress lines; 0: none |
| `checkpoint_every` | integer | `0` | time steps between checkpoints, also written at the end of the run; 0: none |

[docs/output.md](output.md) describes the files written in the folder and the
restart from a checkpoint.

## Differentiable mode

With `mode = "differentiable"` in `&scheme`, the run is guaranteed to be a
differentiable function of its parameters, as a future discrete adjoint
requires. The validation then demands:

- `smoothing > 0`, so that the absolute values, maxima and minima of the
  scheme are replaced by their smooth versions;
- `dt > 0`, so that the time steps are prescribed instead of computed from the
  solution;
- a differentiable flux: every flux but `"godunov"`, which follows the
  branches of the exact Riemann solver;
- with MUSCL, the smooth limiter `"van_albada"`; the other limiters are made
  of absolute values, minima and maxima, and are refused. The positivity
  limiter uses smooth minima with the same `smoothing`.

- with the θ-method, Newton's method to `newton_tolerance`, not the
  linearized steps: the step of the linearized θ-method contains the Jacobian
  of $\mathbf L$, so its derivatives need second derivatives of
  $\mathbf L$, while the solution of Newton's method is defined by
  $\mathbf R(\mathbf Q^{n+1}) = \mathbf 0_{\mathbb R^{3N}}$, whose
  derivatives need only first ones.

A run in this mode stops if a density or a pressure is not positive after a
stage, or if Newton's method fails, instead of halving the step as the
exploratory mode does, since a step that depends on the solution would make
the result non-differentiable.

## Exact solution

```sh
fpm run -- exact cases/sod.nml
```

`sod1d exact FILE` reads the same input and writes the cell averages of the
exact solution on the mesh of the case, at the output times $t_k$ of
`&output`, to `exact_0000.csv`, `exact_0001.csv`, ... in the results folder
(columns `x,rho,u,p`, with 17 significant digits). It also prints the wave
structure: the star region, the kind and the speeds of the waves and, in a
closed tube, the reflection of the shock. `sod1d run` compares its solution
with the same exact solution, when there is one, and writes the norms of the
errors in `run.json`.

The exact solution is known for the Riemann problem in a tube and for the
density wave with periodic boundaries, whose profile is carried without change
at the velocity 1; no exact solution is known for the problems of Woodward and
Colella and of Shu and Osher. For the Riemann problem the boundary conditions
decide which exact solution is computed:

- `"transmissive"` ends are open: the waves leave the tube and the solution is
  that of the Riemann problem at every time;
- `"reflective"` ends are walls: the gas next to a wall must be at rest
  initially, and a shock that reaches a wall reflects;
- `"dirichlet"` ends are fixed: the solution is exact until the first wave
  reaches them;
- `"periodic"` boundaries have no exact solution of the Riemann problem.

The solution is exact until the reflected shock meets the contact
discontinuity, the head of a rarefaction reaches a wall, or a wave reaches a
fixed end; the command refuses a final time beyond that moment and names the
event. For Sod's problem between two walls on $[0, 1]$ this happens at
$t \approx 0.4068$.
