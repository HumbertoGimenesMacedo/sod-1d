# Second order: reconstruction, limiters and time integration

The first-order scheme gives each face the averages of its two cells. With
`reconstruction = "muscl"` each cell carries a linear profile instead, so
that the states on the two sides of a face are second-order accurate where
the flow is smooth; slope limiters keep the profiles free of oscillations at
discontinuities, a positivity-preserving limiter keeps density and pressure
of the face states positive near vacuum, and the strong-stability-preserving
Runge–Kutta methods advance the cells with the same properties as forward
Euler steps. This page gives the formulas, the choices made, and how the
scheme does on the test problems.

The code is in
[`src/fv/sod1d_reconstruction.f90`](../src/fv/sod1d_reconstruction.f90),
[`src/fv/sod1d_limiters.f90`](../src/fv/sod1d_limiters.f90),
[`src/fv/sod1d_positivity.f90`](../src/fv/sod1d_positivity.f90) and
[`src/fv/sod1d_time_integrators.f90`](../src/fv/sod1d_time_integrators.f90);
the time loop is in
[`src/solver/sod1d_simulation.f90`](../src/solver/sod1d_simulation.f90).

## Contents

- [Overview](#overview)
- [The scheme](#the-scheme)
- [MUSCL reconstruction](#muscl-reconstruction)
- [Slope limiters](#slope-limiters)
- [Positivity limiter](#positivity-limiter)
- [Time integration](#time-integration)
- [The differentiable mode](#the-differentiable-mode)
- [Tests and results](#tests-and-results)
- [Choosing the parameters](#choosing-the-parameters)
- [References](#references)

## Overview

```fortran
&scheme
    flux = "hllc"
    reconstruction = "muscl"     ! "constant" (first order, the default) or "muscl"
    variables = "primitive"      ! "primitive" (default), "conservative" or "characteristic"
    limiter = "van_albada"       ! "van_albada" (default), "minmod", "mc", "superbee" or "van_leer"
    positivity = .true.          ! the positivity-preserving limiter (default)
/
&time
    integrator = "ssp_rk3"       ! "forward_euler" (default), "ssp_rk2" or "ssp_rk3"
    cfl = 0.45                   ! at most 0.5 with MUSCL
/
```

| Parameter | Values | Default |
|---|---|---|
| `scheme.reconstruction` | `"constant"`, `"muscl"` | `"constant"` |
| `scheme.variables` | `"primitive"`, `"conservative"`, `"characteristic"` | `"primitive"` |
| `scheme.limiter` | `"van_albada"`, `"minmod"`, `"mc"`, `"superbee"`, `"van_leer"` | `"van_albada"` |
| `scheme.positivity` | `.true.`, `.false.` | `.true.` |
| `time.integrator` | `"forward_euler"`, `"ssp_rk2"`, `"ssp_rk3"` | `"forward_euler"` |
| `time.cfl` | $(0, 1]$ with constant reconstruction, $(0, 0.5]$ with MUSCL | 0.8 |

The variables, the limiter and the positivity limiter act only with MUSCL;
every flux and every integrator work with both reconstructions.
[`cases/leblanc.nml`](../cases/leblanc.nml) runs at second order, and any
case can, from the command line:

```sh
fpm run -- run cases/sod.nml scheme.reconstruction=muscl scheme.flux=hllc time.integrator=ssp_rk3 time.cfl=0.45
```

## The scheme

For the averages $\mathbf q_j(t)$ of $N$ cells of widths $\Delta x_j$, the
semi-discrete scheme is

$$
\frac{\mathrm d \mathbf q_j(t)}{\mathrm d t} = \mathbf L_j(\mathbf Q(t))
= -\frac{\hat{\mathbf F}\left(\mathbf q^-_{j+1/2}, \mathbf q^+_{j+1/2}\right)
- \hat{\mathbf F}\left(\mathbf q^-_{j-1/2}, \mathbf q^+_{j-1/2}\right)}{\Delta x_j},
$$

where $\mathbf q^-_{j+1/2}$ is the state that cell $j$ gives to its right
face and $\mathbf q^+_{j+1/2}$ the state that cell $j + 1$ gives to its left
face, and $\hat{\mathbf F}$ is one of the numerical fluxes of
[docs/numerical-fluxes.md](numerical-fluxes.md). Constant reconstruction
gives $\mathbf q^-_{j+1/2} = \mathbf q_j$ and
$\mathbf q^+_{j+1/2} = \mathbf q_{j+1}$, MUSCL the values of a linear profile
in each cell. The states are needed in the cells $0$ to $N + 1$, the
neighbours of the two ends, so MUSCL uses two ghost cells on each side; the
boundary conditions fill them as before, and their widths are those of the
cells at the other end with periodic boundaries and the mirror images of the
cells inside with the others.

The operator evaluates the fluxes only on face states of positive density and
pressure; otherwise it reports them, and the run stops or halves its step
(see [Time integration](#time-integration)).

## MUSCL reconstruction

The reconstruction of van Leer [van Leer, 1979] gives a variable $w$ of each
cell the profile

$$
w(x) = w_j + s_j (x - x_j), \qquad x_{j-1/2} \le x \le x_{j+1/2},
$$

in four steps.

Step 1: the one-sided slopes, from the distances between the centres of the
cells, $h_{j+1/2} = \tfrac12 (\Delta x_j + \Delta x_{j+1})$:

$$
a_j = \frac{w_j - w_{j-1}}{h_{j-1/2}}, \qquad b_j = \frac{w_{j+1} - w_j}{h_{j+1/2}} .
$$

Step 2: the limited slope $s_j = \varphi(a_j, b_j)$ of one of the
[limiters](#slope-limiters).

Step 3: the face values

$$
w^+_{j-1/2} = w_j - \tfrac12 \Delta x_j\, s_j, \qquad w^-_{j+1/2} = w_j + \tfrac12 \Delta x_j\, s_j .
$$

Step 4: the conversion to conservative states, and the
[positivity limiter](#positivity-limiter).

Every limiter has $\varphi(a, a) = a$, so linear data are reconstructed
exactly, on uniform and non-uniform meshes alike: the average of a linear
function over a cell is its value at the centre, and the two one-sided slopes
are then equal.

The variables reconstructed are chosen by `variables`:

- `"primitive"` (the default): $\mathbf w = [\rho, u, p]^T$, each limited on
  its own and converted to conservative states at the faces. Velocity and
  pressure are constant across a contact, so their slopes vanish there and
  the contact does not disturb them.
- `"conservative"`: $\mathbf w = \mathbf q = [\rho, \rho u, E]^T$. The two
  face states of a cell average to $\mathbf q_j$ exactly, but the momentum
  and the energy jump at a contact, and their limited slopes perturb velocity
  and pressure there.
- `"characteristic"`: with the left and right eigenvectors
  $\mathbf L(\mathbf q_j)$ and $\mathbf R(\mathbf q_j)$ of the Jacobian
  $\left. \partial \mathbf F / \partial \mathbf q \right|_{\mathbf q_j}$
  ($3 \times 3$ matrices, $\mathbf L = \mathbf R^{-1}$), the differences are
  split into the three wave fields, limited field by field and brought back:

  $$
  \boldsymbol\alpha_j = \mathbf L(\mathbf q_j) \frac{\mathbf q_j - \mathbf q_{j-1}}{h_{j-1/2}}, \qquad
  \boldsymbol\beta_j = \mathbf L(\mathbf q_j) \frac{\mathbf q_{j+1} - \mathbf q_j}{h_{j+1/2}}, \qquad
  \mathbf s_j = \mathbf R(\mathbf q_j)\, \varphi(\boldsymbol\alpha_j, \boldsymbol\beta_j),
  $$

  with $\varphi$ taken component by component. The profile is linear in
  $\mathbf q$, so the face states average to $\mathbf q_j$; the cost is two
  matrices per cell.

## Slope limiters

With $\operatorname{minmod}$ the argument of least magnitude if all have the
same sign and zero otherwise, and $\operatorname{maxmod}$ the one of largest
magnitude:

| Limiter | `limiter =` | $\varphi(a, b)$ | Smooth |
|---|---|---|---|
| van Albada [van Albada, van Leer and Roberts, 1982] | `"van_albada"` | $\dfrac{(a + b)(a b + e^2)}{a^2 + b^2 + 2 e^2}$ | yes |
| minmod [Roe, 1986] | `"minmod"` | $\operatorname{minmod}(a, b)$ | no |
| MC, monotonized central [van Leer, 1977] | `"mc"` | $\operatorname{minmod}\left(2a, \tfrac12 (a + b), 2b\right)$ | no |
| superbee [Roe, 1986] | `"superbee"` | $\operatorname{maxmod}\left(\operatorname{minmod}(2a, b), \operatorname{minmod}(a, 2b)\right)$ | no |
| van Leer [van Leer, 1974] | `"van_leer"` | $\dfrac{a \lvert b \rvert + \lvert a \rvert b}{\lvert a \rvert + \lvert b \rvert}$ | no |

- Every limiter is symmetric in $a$ and $b$ and has $\varphi(a, a) = a$.
- The four classic limiters vanish at extrema, where $a b \le 0$, and lie in
  the region of Sweby [Sweby, 1984]: with them the scheme for a scalar law is
  total-variation diminishing under the CFL number 1/2. From the most
  dissipative to the most compressive: minmod, van Leer, MC, superbee.
- The van Albada limiter is smooth, the limiter of the differentiable mode.
  It does not vanish at an extremum, but there
  $\lvert \varphi(a, b) \rvert \le \tfrac12 \lvert a + b \rvert$, so it is not
  strictly total-variation diminishing.
- The parameter of the van Albada limiter is, for the variable $w$ in cell $j$,

  $$
  e^2 = \Delta x_j\, W_j^2,
  $$

  with the dimensionless widths (the domain has length 1 unless
  `physics.length_ref` sets another length) and a scale $W_j$ of the variable
  in the cell: $[\rho_j, a_j, p_j]$ for the primitive variables,
  $[\rho_j, \rho_j a_j, E_j]$ for the conservative ones, and $\rho_j$ for the
  characteristic amplitudes, whose eigenvectors have the first component 1;
  $a_j$ is the speed of sound. Written for the differences $w_j - w_{j-1}$
  instead of the slopes, this is $e^2 = \Delta x_j^3 W_j^2$. At a smooth
  extremum the slopes are
  $O(\Delta x_j)$, much smaller than $e$, and the limiter gives nearly their
  mean, which keeps the second order there; at a discontinuity they are
  $O(1/\Delta x_j)$, much larger than $e$, and it limits them. The slope is
  homogeneous of degree 1 in $(a, b, W_j)$, so the limiter does not depend on
  the size of the variable: a parameter without the scale,
  $e^2 = \Delta x_j$, made it act like the unlimited central slope in the gas
  of density $4 \cdot 10^{-3}$ and pressure $5 \cdot 10^{-4}$ behind the
  contact of Leblanc's shock tube, where the density fell to 0.0018 instead
  of 0.004 on 900 cells; with the scale it falls to 0.0035, as with the
  minmod limiter.

## Positivity limiter

The limiter of Perthame and Shu [Perthame and Shu, 1996] and Zhang and Shu
[Zhang and Shu, 2010] moves the two face states of a cell, $\mathbf q_L$
and $\mathbf q_R$, toward its average $\bar{\mathbf q}$,

$$
\mathbf q_L \leftarrow \bar{\mathbf q} + \theta (\mathbf q_L - \bar{\mathbf q}), \qquad
\mathbf q_R \leftarrow \bar{\mathbf q} + \theta (\mathbf q_R - \bar{\mathbf q}),
$$

with $\theta \in [0, 1]$ chosen in two steps so that the density and the
pressure of the faces are at least
$\varepsilon_\rho = \min(10^{-13}, \bar\rho)$ and
$\varepsilon_p = \min(10^{-13}, \bar p)$.

Step 1, density: along the segment from $\bar{\mathbf q}$ to a face state the
density is linear, so

$$
\theta_\rho = \min\left(1, r_L, r_R\right), \qquad r_f = \frac{\bar\rho - \varepsilon_\rho}{\bar\rho - \rho_f},
$$

bounds it below by $\varepsilon_\rho$; a face with $\rho_f \ge \bar\rho$ needs
no limiting, and the ratios are capped at 2.

Step 2, pressure: with positive density, the pressure
$p(\mathbf q) = (\gamma - 1)\left(E - \tfrac12 (\rho u)^2 / \rho\right)$ is a
concave function of $\mathbf q$, so along a segment it lies above its chord;
after step 1,

$$
\theta_p = \min\left(1, r_L, r_R\right), \qquad r_f = \frac{\bar p - \varepsilon_p}{\bar p - p(\mathbf q_f)},
$$

bounds it below by $\varepsilon_p$.

A cell whose faces already satisfy both bounds has $\theta = 1$ and keeps its
face states bit for bit: the limiter changes nothing away from vacuum.

Why it suffices: when the average of a cell is the mean of its two face
states, $\mathbf q_j = \tfrac12 (\mathbf q^+_{j-1/2} + \mathbf q^-_{j+1/2})$,
a forward Euler step with $\lambda_j = \Delta t / \Delta x_j$ can be written,
adding and subtracting
$\hat{\mathbf F}(\mathbf q^+_{j-1/2}, \mathbf q^-_{j+1/2})$, as

$$
\mathbf q_j^{n+1} =
\tfrac12 \left[ \mathbf q^+_{j-1/2} - 2\lambda_j \left( \hat{\mathbf F}(\mathbf q^+_{j-1/2}, \mathbf q^-_{j+1/2}) - \hat{\mathbf F}(\mathbf q^-_{j-1/2}, \mathbf q^+_{j-1/2}) \right) \right]
+ \tfrac12 \left[ \mathbf q^-_{j+1/2} - 2\lambda_j \left( \hat{\mathbf F}(\mathbf q^-_{j+1/2}, \mathbf q^+_{j+1/2}) - \hat{\mathbf F}(\mathbf q^+_{j-1/2}, \mathbf q^-_{j+1/2}) \right) \right] .
$$

Each bracket is a first-order step of a cell whose average is a face state,
with the step $2 \Delta t$. With a flux that keeps the first-order scheme
positive under a CFL condition (Godunov, HLL and HLLC with the speeds of
Einfeldt et al., Rusanov) and positive face states, both brackets are
positive under half the CFL number of that condition, and so is their mean:
hence the limit 1/2 of MUSCL. The mean holds
exactly for the conservative and the characteristic variables, whose
profiles are linear in $\mathbf q$ and which the limiter scales with one
$\theta$; for the primitive variables it holds up to $O(\Delta x^2)$, through
the conversion at the faces, so there the bound is not a theorem. In the
tests every reconstruction with the positivity limiter kept density and
pressure positive without halved steps (see
[Tests and results](#tests-and-results)).

## Time integration

The strong-stability-preserving Runge–Kutta methods of Shu and Osher
[Shu and Osher, 1988; Gottlieb, Shu and Tadmor, 2001] are convex
combinations of forward Euler steps:

$$
\mathbf Q^{(0)} = \mathbf Q^n, \qquad
\mathbf Q^{(i)} = \alpha_i \mathbf Q^n + (1 - \alpha_i)\left(\mathbf Q^{(i-1)} + \Delta t\, \mathbf L(\mathbf Q^{(i-1)})\right), \quad i = 1, \dots, s, \qquad
\mathbf Q^{n+1} = \mathbf Q^{(s)},
$$

| Integrator | `integrator =` | Order | Stages $s$ | $\alpha_1, \dots, \alpha_s$ |
|---|---|---|---|---|
| forward Euler | `"forward_euler"` | 1 | 1 | $0$ |
| SSP-RK2 (Heun) | `"ssp_rk2"` | 2 | 2 | $0, \tfrac12$ |
| SSP-RK3 | `"ssp_rk3"` | 3 | 3 | $0, \tfrac34, \tfrac13$ |

- A property of the forward Euler step under a CFL number, such as a bounded
  total variation or positive densities and pressures, holds for every stage
  and so for the whole step, under the same CFL number. The CFL limit is
  therefore that of the reconstruction: 1 for constant reconstruction and 1/2
  for MUSCL, with every integrator.
- The adaptive step is $\Delta t = \nu / \max_j \left((|u_j| + a_j)/\Delta x_j\right)$
  with $\nu$ = `cfl`, computed from $\mathbf Q^n$. A prescribed step `dt` is
  checked against the limit at every step, and `cfl` is then not used.
- The fluxes through the ends of the domain follow the same combination,
  $\boldsymbol\Phi^{(0)} = \mathbf 0_{\mathbb R^3}$ and
  $\boldsymbol\Phi^{(i)} = (1 - \alpha_i)\left(\boldsymbol\Phi^{(i-1)} + \Delta t \left(\hat{\mathbf F}_{N+1/2} - \hat{\mathbf F}_{1/2}\right)(\mathbf Q^{(i-1)})\right)$,
  so that the totals change by exactly $-\boldsymbol\Phi^{(s)}$ and the
  conservation defect of [docs/output.md](output.md) stays at rounding.
- Every stage is checked: if a cell average, or a face state of the
  reconstruction of a stage, has a density or a pressure that is not
  positive, the exploratory mode halves the step and takes it again, at most
  20 times. Face states of $\mathbf Q^n$ that are not positive stop the run
  at once, since halving the step cannot change them.
- With MUSCL, forward Euler is first order in time; SSP-RK2 and SSP-RK3 cost
  two and three evaluations of $\mathbf L$ per step.

## The differentiable mode

With `mode = "differentiable"` the result must be a differentiable function
of the parameters (see [docs/input.md](input.md#differentiable-mode)):

- MUSCL accepts only the van Albada limiter, whose slope is a smooth
  function of the two one-sided slopes and of the scale; the classic limiters
  are made of minima, maxima and absolute values, and are refused.
- The minima of the positivity limiter are smooth minima with the same
  `smoothing` $\varepsilon$; a smooth minimum never exceeds the minimum, so
  the limiting is never weaker than with exact minima. Away from vacuum the
  ratios are capped at 2, so $\theta = 1 - O(\varepsilon^2)$ and the face
  states move by $O(\varepsilon^2)$ times the slope.
- The steps are prescribed (`dt > 0`), and a stage that loses positivity
  stops the run instead of halving the step.

On the density wave the differentiable mode, with $\varepsilon = 10^{-3}$
and prescribed steps of CFL number about 0.29, has the same observed order
as the exploratory mode, with errors within $10^{-4}$ of them in relative
terms.

## Tests and results

The unit tests of
[`test/test_reconstruction.f90`](../test/test_reconstruction.f90) check the
limiters (symmetry, linear data, extrema, values), the exact reconstruction
of linear data on uniform and sine meshes in the three sets of variables,
that density and pressure multiplied by $10^{-3}$ or $10^3$ multiply the face
states by the same factor with every limiter and every set of variables,
that the positivity limiter leaves admissible states alone and restores the
bounds of states near vacuum, and that its smooth version is never weaker.
[`test/test_second_order.f90`](../test/test_second_order.f90) runs complete
cases:

- the density wave on 100 to 400 cells: observed order of the density
  between 1.9 and 2.3, the same errors bit for bit without the positivity
  limiter, and the same order in the differentiable mode;
- a contact moving through a gas of uniform pressure: velocity and pressure
  uniform to rounding in primitive variables, and a total variation of the
  density that does not grow with the four classic limiters and grows by
  less than 0.1 % with the van Albada limiter;
- Sod's problem: the errors on 400 cells as reference values, less than half
  of those of the first-order scheme, and the observed orders;
- Toro's test 2 and Leblanc's shock tube without halved steps, also with the
  conservative variables; without the positivity limiter, Leblanc's problem
  fails with the conservative variables and stops at once with the
  characteristic variables and the MC limiter;
- the conservation defect at rounding through the stages, and a restart from
  a checkpoint that reproduces the run bit for bit.

The [verification](verification/README.md) compares the second order with
the first on the density wave (with each limiter and in the differentiable
mode), on Sod's problem (zoom, convergence, cost, limiters and variables), on
Leblanc's shock tube, on Toro's tests and on the problems of Woodward and
Colella and of Shu and Osher, and gives, for every set of variables and
every limiter, the outcome of Leblanc's shock tube and Toro's test 2 with and
without the positivity limiter. MUSCL there has the primitive variables, the
van Albada limiter unless named, the HLLC flux, SSP-RK3 and CFL 0.45, the
first order the HLLC flux and forward Euler:

| Problem | Result |
|---|---|
| Density wave, 400 → 800 cells | observed order of $\rho$ in $L^1$: 2.16 with van Albada, 1.91 (minmod) to 2.04 (van Leer) with the others, 0.99 at first order; on 800 cells the error is 305 times smaller |
| Sod's problem, 1600 cells | error of $\rho$ in $L^1$ 4.8 times smaller than at first order; the contact spread over 10.4 cells instead of 37.2 (3.0 with superbee, 14.9 with minmod); MUSCL on 400 cells is as accurate as the first order on 1600, in less processor time |
| Leblanc's shock tube, 450 to 3600 cells | no halved step; error of $\rho$ 3.9 to 7.1 times smaller than at first order |
| Leblanc's shock tube and Toro's test 2, 15 reconstructions | with the positivity limiter all 30 runs end without halved steps; without it 14 fail, none with the primitive variables |
| Toro's tests, 100 cells | error of $\rho$ 1.05 (test 5) to 2.1 (test 1) times smaller than at first order |

## Choosing the parameters

- For accuracy: MUSCL with the HLLC flux and SSP-RK3 under the CFL number
  0.45, the primitive variables and the van Albada limiter (the defaults of
  `variables` and `limiter`).
- The limiter: superbee keeps contacts the sharpest and MC is close to it
  with less steepening of smooth waves; minmod is the most dissipative; van
  Albada is the only smooth one, required by the differentiable mode.
- The variables: primitive variables keep velocity and pressure undisturbed
  at contacts and, in the tests, kept positivity even without the positivity
  limiter; the characteristic variables cost about twice as much; the
  conservative variables are the simplest but the least robust near vacuum.
- Keep `positivity = .true.`: it costs about a tenth of the time of a run
  and changes nothing where the flow is far from vacuum.

## References

- S. Gottlieb, C.-W. Shu and E. Tadmor, Strong stability-preserving
  high-order time discretization methods, *SIAM Rev.* 43(1), 89–112, 2001.
  [doi:10.1137/S003614450036757X](https://doi.org/10.1137/S003614450036757X)
- J.-L. Guermond, M. Nazarov, B. Popov and I. Tomas, Second-order invariant
  domain preserving approximation of the Euler equations using convex
  limiting, *SIAM J. Sci. Comput.* 40(5), A3211–A3239, 2018.
  [doi:10.1137/17M1149961](https://doi.org/10.1137/17M1149961)
- B. Perthame and C.-W. Shu, On positivity preserving finite volume schemes
  for Euler equations, *Numer. Math.* 73(1), 119–130, 1996.
  [doi:10.1007/s002110050187](https://doi.org/10.1007/s002110050187)
- P. L. Roe, Characteristic-based schemes for the Euler equations, *Annu.
  Rev. Fluid Mech.* 18, 337–365, 1986.
  [doi:10.1146/annurev.fl.18.010186.002005](https://doi.org/10.1146/annurev.fl.18.010186.002005)
- C.-W. Shu and S. Osher, Efficient implementation of essentially
  non-oscillatory shock-capturing schemes, *J. Comput. Phys.* 77(2),
  439–471, 1988.
  [doi:10.1016/0021-9991(88)90177-5](https://doi.org/10.1016/0021-9991(88)90177-5)
- P. K. Sweby, High resolution schemes using flux limiters for hyperbolic
  conservation laws, *SIAM J. Numer. Anal.* 21(5), 995–1011, 1984.
  [doi:10.1137/0721062](https://doi.org/10.1137/0721062)
- E. F. Toro, *Riemann Solvers and Numerical Methods for Fluid Dynamics: A
  Practical Introduction*, 3rd ed., Springer, 2009.
  [doi:10.1007/b79761](https://doi.org/10.1007/b79761)
- G. D. van Albada, B. van Leer and W. W. Roberts Jr., A comparative study of
  computational methods in cosmic gas dynamics, *Astron. Astrophys.* 108,
  76–84, 1982.
- B. van Leer, Towards the ultimate conservative difference scheme. II.
  Monotonicity and conservation combined in a second-order scheme, *J.
  Comput. Phys.* 14(4), 361–370, 1974.
  [doi:10.1016/0021-9991(74)90019-9](https://doi.org/10.1016/0021-9991(74)90019-9)
- B. van Leer, Towards the ultimate conservative difference scheme. IV. A
  new approach to numerical convection, *J. Comput. Phys.* 23(3), 276–299,
  1977. [doi:10.1016/0021-9991(77)90095-X](https://doi.org/10.1016/0021-9991(77)90095-X)
- B. van Leer, Towards the ultimate conservative difference scheme. V. A
  second-order sequel to Godunov's method, *J. Comput. Phys.* 32(1),
  101–136, 1979. [doi:10.1016/0021-9991(79)90145-1](https://doi.org/10.1016/0021-9991(79)90145-1)
- X. Zhang and C.-W. Shu, On positivity-preserving high order discontinuous
  Galerkin schemes for compressible Euler equations on rectangular meshes,
  *J. Comput. Phys.* 229(23), 8918–8934, 2010.
  [doi:10.1016/j.jcp.2010.08.016](https://doi.org/10.1016/j.jcp.2010.08.016)
