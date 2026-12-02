# Results of a run

`sod1d run FILE` writes its results to the folder given by `output.folder`
(by default `results/` followed by the name of the input file without its
extension), which it creates if needed:

| File | Contents |
|---|---|
| `solution_0000.csv`, `solution_0001.csv`, ... | cell averages at the output times $t_k$ |
| `run.json` | metadata of the run: configuration, counters, errors, conservation, timings |
| `checkpoint.bin` | state from which the run can continue, if `output.checkpoint_every > 0` |

Every value is in the units of the input (see [the input files](input.md#units)).

## Contents

- [Solutions](#solutions)
- [Metadata](#metadata)
- [Checkpoints and restart](#checkpoints-and-restart)
- [Progress messages](#progress-messages)

## Solutions

The solution is written at the output times

$$
t_k = \frac{k}{n}\, t_{\mathrm{final}}, \qquad k = 0, 1, \dots, n,
$$

with $n$ = `output.n_snapshots`; the time steps are shortened to land on each
$t_k$ exactly. Snapshot $k$ is the file `solution_<k>.csv`, with $k$ written
with at least four digits. Its columns are the centre of each cell and the
primitive variables of the cell average of the conservative variables:

```text
x,rho,u,p
1.2500000000000000E-003,1.0000000000000000E+000,0.0000000000000000E+000,1.0000000000000000E+000
...
```

The numbers have 17 significant digits, enough to read back the computed
values exactly. `sod1d exact` writes the exact solution in the same format, so
that the two can be compared line by line.

## Metadata

`run.json` describes the run in JSON. Numbers keep every digit; a value that
does not exist or is not finite is `null`.

| Member | Contents |
|---|---|
| `program`, `version` | `"sod1d"` and its version |
| `input` | the input file |
| `date` | start of the run, ISO 8601 with the offset from UTC |
| `status` | `"completed"` if the run reached `t_final`, `"failed"` otherwise |
| `messages` | the problems that stopped the run (empty if completed) |
| `configuration` | every parameter of every group, as `sod1d check` prints them |
| `reference_scales` | `length`, `density`, `pressure`, `velocity`, `time` of the dimensionless variables |
| `mesh` | number of `cells`, `smallest_width` and `largest_width` |
| `restart` | `null`, or the `checkpoint` the run continued, with its `step` and `time` |
| `steps`, `time` | time steps taken and time reached |
| `halvings` | steps halved to keep density and pressure positive at every stage, or because Newton's method failed (exploratory mode) |
| `largest_cfl` | largest CFL number of the steps |
| `newton` | Newton iterations of the implicit steps: their total (`iterations`) and the most in one step (`largest`); zero for the explicit integrators |
| `snapshots` | one object per solution written: `index` $k$, `time` $t_k$, `step`, `file`, its `conservation` and its `errors` |
| `exact_solution` | whether the case has one (`available`), `valid_until` (`null`: at every time), a `note` and, for the Riemann problem, its waves (`riemann`) |
| `conservation` | totals of mass, momentum and energy: `initial_totals`, `final_totals`, `boundary_flux`, `defect` |
| `positivity` | `smallest_density` and `smallest_pressure` of the cell averages of the whole run, at every stage of the steps |
| `timings` | wall-clock and processor seconds of the run (`total`) and of its parts: `setup`, `spatial_operator`, `output` |

### Errors

When the case has an exact solution (the Riemann problem in a tube with open,
closed or fixed ends, and the density wave with periodic boundaries; see
[the input files](input.md#exact-solution)), each snapshot written before the
end of its validity has the norms of the errors of $\rho$, $u$ and $p$:

```json
"errors": {
  "rho": {
    "L1": 0.010180062633017087,
    "L2": 0.018500407341036078,
    "Linf": 0.08595424528938633
  },
  "u": {
    ...
```

For the values $e_j$ of the error in the cells of widths $\Delta x_j$,

$$
\lVert e \rVert_1 = \sum_{j=1}^{N} \Delta x_j\, |e_j|, \qquad
\lVert e \rVert_2 = \Bigl(\sum_{j=1}^{N} \Delta x_j\, e_j^2\Bigr)^{1/2}, \qquad
\lVert e \rVert_\infty = \max_{1 \le j \le N} |e_j|,
$$

where $e_j$ is the difference between the primitive variable of the computed
cell average and that of the exact cell average. Snapshots after the end of
the validity, and those of cases without an exact solution, have
`"errors": null`.

### Waves of the exact solution

For the Riemann problem, `exact_solution.riemann` holds the wave structure,
from which the positions of the waves follow at any time before
`valid_until`:

| Member | Contents |
|---|---|
| `x0` | initial position of the discontinuity |
| `vacuum` | whether the two rarefactions are separated by a vacuum |
| `star` | `pressure`, `velocity`, `density_left` and `density_right` of the star region (`null` with a vacuum) |
| `contact_speed` | speed of the contact discontinuity (`null` with a vacuum) |
| `left_wave`, `right_wave` | `{"kind": "shock", "speed": ...}` or `{"kind": "rarefaction", "head_speed": ..., "tail_speed": ...}` |
| `reflection` | `null`, or the reflection of a shock at a wall: the `wall` (`"left"` or `"right"`), the `time` the shock reaches it, the `speed` of the reflected shock and the `state` $[\rho, u, p]$ behind it |

The contact is at $x_0 + u^\ast t$, a shock of speed $S$ at $x_0 + S t$, and
the reflected shock at $x_{\mathrm{wall}} + S_r (t - t_r)$.

### Conservation

With the totals $T(t) = \sum_{j=1}^{N} \Delta x_j\, 𝐪_j(t)$ of mass,
momentum and energy, `boundary_flux` is the time integral of the numerical
fluxes through the ends, $\int_0^t \bigl(𝐅(x_{\max}, s) - 𝐅(x_{\min}, s)\bigr)\, ds$,
and the defect is

$$
D(t) = T(t) - T(0) + \int_0^t \bigl(𝐅(x_{\max}, s) - 𝐅(x_{\min}, s)\bigr)\, ds.
$$

The scheme is conservative, so $D(t)$ vanishes up to rounding errors whatever
the boundary conditions. With periodic boundaries the fluxes through the ends
cancel; with walls, the fluxes of mass and energy through them are zero, and
the momentum flux is the force of the pressure on the walls. The member
`conservation` of the run holds these quantities at the end, and that of
each snapshot holds its `totals`, `boundary_flux` and `defect` at $t_k$, the
history of the conservation.

## Checkpoints and restart

With `output.checkpoint_every = m > 0`, the run writes `checkpoint.bin` every
$m$ steps and at its end, also when it stops on a problem (for example when it
reaches `time.max_steps`). A checkpoint holds the configuration, the cell
averages, the counters and the accumulated quantities of the run; each one
replaces the previous one, and it is written under a temporary name first, so
that a run interrupted while writing keeps the previous checkpoint.

```sh
fpm run -- run cases/sod.nml --restart results/sod/checkpoint.bin
```

`--restart` continues the run saved in the checkpoint. The continued run gives
the same results, bit for bit, as a run that was never interrupted, and its
`run.json` lists the snapshots of both parts. The configuration of the restart
must be that of the checkpoint, except for `time.t_final`, `time.max_steps`
and the group `&output`: a run can thus be extended to a later final time, or
given more steps. The snapshot $k$ is at $k\, t_{\mathrm{final}} / n$ of the
configuration in use, so keeping $t_{\mathrm{final}} / n$ unchanged continues
the numbering of the earlier snapshots. The checkpoint must come from the same
kind of machine, since it is written in its byte order, and from a version
of sod1d with the same format of checkpoints (format 3 since version 0.3.0,
which added the Newton iterations; the format 2 of version 0.2.0 had none,
and the format 1 of version 0.1.0 had no conservation in the snapshots).

## Progress messages

The run writes to the standard output a description of the case, a progress
line every `output.log_every` steps and a summary at the end:

```text
sod1d 0.3.0: cases/sod.nml
riemann, 400 cells (uniform), rusanov flux, constant reconstruction, forward_euler, CFL 0.8, to t = 0.2 (exploratory mode)
step 100  t = 0.093633 (46.82%)  dt = 0.000912193  CFL = 0.8  min rho = 0.125  min p = 0.1
step 200  t = 0.184863 (92.43%)  dt = 0.000912427  CFL = 0.8  min rho = 0.125  min p = 0.1
completed: 217 steps, t = 0.2, 0.0239 s; results in results/sod
```

With MUSCL the description names the variables, the limiter and whether the
positivity limiter is on:

```text
riemann, 900 cells (uniform), hllc flux, muscl reconstruction (primitive variables, van_albada limiter, positivity limiter), ssp_rk3, CFL 0.45, to t = 6.0 (exploratory mode)
```

With the θ-method it gives $\theta$, the tolerance of Newton's method (or
`linearized`) and the Jacobian:

```text
riemann, 400 cells (uniform), rusanov flux, constant reconstruction, theta (theta = 1.0, Newton to 1.0e-10, analytic Jacobian), CFL 5.0, to t = 0.2 (exploratory mode)
```

Problems that stop the run are written to the standard error, and the program
exits with status 1:

```text
sod1d: case.nml: time.max_steps = 50 reached at t = 0.0479922, before time.t_final = 0.2
```
