# Input files

A simulation of sod1d is described by an input file made of Fortran namelist
groups. Every group and every parameter is optional: what is missing keeps its
default, and the defaults are Sod's problem on $[0, 1]$ with 400 cells, solved
to $t = 0.2$ by the first-order scheme. An empty file is therefore a valid
case, and [`cases/sod.nml`](../cases/sod.nml) writes those defaults out.

The options listed here are those of the first solver (v0.1.0); the later
phases of the [roadmap](../ROADMAP.md) add fluxes, reconstructions, limiters,
integrators, initial conditions and the two-gas model.

## Contents

- [Format](#format)
- [Checking an input file](#checking-an-input-file)
- [Command-line overrides](#command-line-overrides)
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
| `spacing` | string | `"uniform"` | distribution of the cells: `"uniform"` |
| `x_min` | real | `0.0` | left end of the domain |
| `x_max` | real | `1.0` | right end of the domain, `x_max > x_min` |
| `n_cells` | integer | `400` | number of cells, at least 1 |

### `&initial_condition`

| Parameter | Type | Default | Description |
|---|---|---|---|
| `problem` | string | `"riemann"` | kind of initial data: `"riemann"`, two constant states |
| `x0` | real | `0.5` | position of the discontinuity, inside the domain |
| `left` | real(3) | `1.0, 0.0, 1.0` | state left of `x0`: density, velocity, pressure |
| `right` | real(3) | `0.125, 0.0, 0.1` | state right of `x0`: density, velocity, pressure |

Densities and pressures must be positive. The cell that contains `x0` takes
the exact cell average of the initial data: the conservative states weighted
by the fractions of the cell on each side. The initial data are then a
continuous function of `x0`, differentiable except where `x0` falls on a cell
face.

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
| `flux` | string | `"rusanov"` | numerical flux: `"rusanov"` |
| `reconstruction` | string | `"constant"` | reconstruction in each cell: `"constant"` (first order) |
| `smoothing` | real | `0.0` | parameter $\varepsilon$ of the smooth absolute value, maximum and minimum; 0: exact operations |

### `&time`

| Parameter | Type | Default | Description |
|---|---|---|---|
| `integrator` | string | `"forward_euler"` | time integrator: `"forward_euler"` |
| `t_final` | real | `0.2` | final time, positive |
| `cfl` | real | `0.8` | CFL number of the adaptive time step, in $(0, 1]$ for the first-order scheme |
| `dt` | real | `0.0` | prescribed time step; 0: adaptive, from `cfl` |
| `max_steps` | integer | `1000000` | largest number of time steps |

The last step is shortened so that the run ends exactly at `t_final`.

### `&output`

| Parameter | Type | Default | Description |
|---|---|---|---|
| `folder` | string | `""` | results folder; empty: `results/` followed by the name of the input file without its extension |
| `n_snapshots` | integer | `1` | the solution is written at $t_k = k\, t_{\mathrm{final}} / n$, $k = 0, \dots, n$, with $n$ = `n_snapshots` |
| `log_every` | integer | `100` | time steps between progress lines; 0: none |

## Differentiable mode

With `mode = "differentiable"` in `&scheme`, the run is guaranteed to be a
differentiable function of its parameters, as a future discrete adjoint
requires. The validation then demands:

- `smoothing > 0`, so that the absolute values, maxima and minima of the
  scheme are replaced by their smooth versions;
- `dt > 0`, so that the time steps are prescribed instead of computed from the
  solution.

The later phases add their own rules (only differentiable fluxes and limiters,
implicit steps solved by Newton's method); a loss of positivity stops a run in
this mode instead of being corrected.

## Exact solution

```sh
fpm run -- exact cases/sod.nml
```

`sod1d exact FILE` reads the same input and writes the cell averages of the
exact solution on the mesh of the case, at the output times $t_k$ of
`&output`, to `exact_0000.csv`, `exact_0001.csv`, ... in the results folder
(columns `x,rho,u,p`, with 17 significant digits). It also prints the wave
structure: the star region, the kind and the speeds of the waves and, in a
closed tube, the reflection of the shock.

The boundary conditions decide which exact solution is computed:

- `"transmissive"` ends are open: the waves leave the tube and the solution is
  that of the Riemann problem at every time;
- `"reflective"` ends are walls: the gas next to a wall must be at rest
  initially, and a shock that reaches a wall reflects;
- `"dirichlet"` ends are fixed: the solution is exact until the first wave
  reaches them;
- `"periodic"` boundaries have no exact solution here.

The solution is exact until the reflected shock meets the contact
discontinuity, the head of a rarefaction reaches a wall, or a wave reaches a
fixed end; the command refuses a final time beyond that moment and names the
event. For Sod's problem between two walls on $[0, 1]$ this happens at
$t \approx 0.4068$.
