# Implicit time integration: the θ-method and Newton's method

The explicit integrators take steps under a CFL limit, 1 at first order and
1/2 with MUSCL. With `integrator = "theta"` each step solves a nonlinear
system instead, by Newton's method with the Jacobian of the semi-discrete
operator, and the step is limited only by the accuracy wanted. This page
gives the method, the Jacobians, the linear algebra, the choices made, and
how the method does on the test problems.

The code is in
[`src/fv/sod1d_theta_method.f90`](../src/fv/sod1d_theta_method.f90) (the
step and Newton's method),
[`src/fv/sod1d_residual_jacobian.f90`](../src/fv/sod1d_residual_jacobian.f90)
(the Jacobians) and
[`src/linalg/sod1d_block_banded.f90`](../src/linalg/sod1d_block_banded.f90)
(the block LU factorization); the time loop is in
[`src/solver/sod1d_simulation.f90`](../src/solver/sod1d_simulation.f90).

## Contents

- [Overview](#overview)
- [The θ-method](#the-θ-method)
- [Newton's method](#newtons-method)
- [The linearized steps](#the-linearized-steps)
- [The Jacobian](#the-jacobian)
- [The block LU factorization](#the-block-lu-factorization)
- [The differentiable mode](#the-differentiable-mode)
- [Tests and results](#tests-and-results)
- [Choosing the parameters](#choosing-the-parameters)
- [References](#references)

## Overview

```fortran
&time
    integrator = "theta"
    theta = 1.0                  ! 1: backward Euler (default), 0.5: trapezoidal rule
    cfl = 5.0                    ! any positive number
    newton_tolerance = 1e-10     ! of the scaled residual (default)
    newton_max_iterations = 25   ! per step (default)
    linearized = .false.         ! .true.: one Newton iteration per step
    jacobian = "auto"            ! "auto" (default), "analytic" or "finite_differences"
/
```

| Parameter | Values | Default |
|---|---|---|
| `time.integrator` | `"theta"` (and the explicit ones) | `"forward_euler"` |
| `time.theta` | $[1/2, 1]$ | 1 |
| `time.cfl` | $(0, \infty)$ with `"theta"` | 0.8 |
| `time.newton_tolerance` | $(0, 1)$ | $10^{-10}$ |
| `time.newton_max_iterations` | $\geq 1$ | 25 |
| `time.linearized` | `.true.`, `.false.` | `.false.` |
| `time.jacobian` | `"auto"`, `"analytic"`, `"finite_differences"` | `"auto"` |

The θ-method works with every flux, every reconstruction and every boundary
condition. `"auto"` takes the analytic Jacobian where it exists (constant
reconstruction with the fluxes `rusanov`, `hll`, `steger_warming` and
`van_leer`) and the Jacobian by differences otherwise. Any case runs
implicitly from the command line:

```sh
fpm run -- run cases/sod.nml time.integrator=theta time.cfl=5
fpm run -- run cases/sod.nml scheme.reconstruction=muscl scheme.flux=hllc time.integrator=theta time.theta=0.5 time.cfl=1
```

## The θ-method

For the semi-discrete scheme $\mathrm d\mathbf Q(t)/\mathrm dt = \mathbf L(\mathbf Q(t))$
of [docs/reconstruction.md](reconstruction.md#the-scheme), with
$\mathbf Q(t) = [\mathbf q_1(t), \dots, \mathbf q_N(t)]^T \in \mathbb R^{3N}$,
a step from $\mathbf Q^n$ to $\mathbf Q^{n+1}$ solves

$$
\mathbf R(\mathbf Q^{n+1}) = \mathbf 0_{\mathbb R^{3N}}, \qquad
\mathbf R(\mathbf Q) = \mathbf Q - \mathbf Q^n - \Delta t \left[\theta\, \mathbf L(\mathbf Q) + (1 - \theta)\, \mathbf L(\mathbf Q^n)\right],
$$

with $\mathbf R : \mathbb R^{3N} \to \mathbb R^{3N}$.

| $\theta$ | Method | Order | Stability |
|---|---|---|---|
| 1 | backward Euler | 1 | A-stable and L-stable |
| 1/2 | trapezoidal rule (Crank–Nicolson) | 2 | A-stable, not L-stable |
| $(1/2, 1)$ | θ-method | 1 | A-stable |

- On the linear test equation $y'(t) = \lambda\, y(t)$ a step multiplies
  $y$ by
  $r(z) = \dfrac{1 + (1 - \theta) z}{1 - \theta z}$, $z = \lambda \Delta t$,
  and $|r(z)| \le 1$ on the whole half-plane $\operatorname{Re} z \le 0$
  when $\theta \ge 1/2$: the method is A-stable [Dahlquist, 1963], so the
  step has no stability limit, and `cfl` sets only the accuracy.
- As $z \to -\infty$, $r(z) \to -(1 - \theta)/\theta$: 0 for backward
  Euler, which damps the stiff modes (L-stability), and $-1$ for the
  trapezoidal rule, which keeps them with alternating signs [Hairer and
  Wanner, 1996]. With large CFL numbers the stiff modes are the short waves
  at the discontinuities.
- A θ-step is a forward Euler step of length $(1 - \theta)\Delta t$
  followed by a backward Euler step of length $\theta \Delta t$. Backward
  Euler keeps the bounds that forward Euler keeps under its CFL limit (the
  total variation of a scalar conservation law, for instance) at any step
  [Gottlieb, Shu and Tadmor, 2001], so the θ-method keeps them while
  $(1 - \theta)\Delta t$ stays under the explicit limit: at any step for
  backward Euler, and up to twice the explicit limit for the trapezoidal
  rule, CFL 2 at first order and 1 with MUSCL. Above it the trapezoidal
  rule may oscillate, as the [verification](#tests-and-results) shows.
- The adaptive step is computed from $\mathbf Q^n$ as for the explicit
  integrators; a prescribed step `dt` is not checked against any limit.

## Newton's method

Newton's method starts from $\mathbf Q^{(0)} = \mathbf Q^n$ and, for
$k = 0, 1, \dots$, solves the linear system

$$
\left(\mathbf I_{3N} - \theta \Delta t\, \left.\frac{\partial \mathbf L}{\partial \mathbf Q}\right|_{\mathbf Q^{(k)}}\right) \boldsymbol\delta^{(k)} = -\mathbf R(\mathbf Q^{(k)}),
\qquad
\mathbf Q^{(k+1)} = \mathbf Q^{(k)} + \lambda_k\, \boldsymbol\delta^{(k)},
$$

with $\mathbf I_{3N} - \theta\Delta t\, \partial\mathbf L/\partial\mathbf Q|_{\mathbf Q^{(k)}} = \partial \mathbf R/\partial \mathbf Q|_{\mathbf Q^{(k)}} \in \mathbb R^{3N \times 3N}$.

- Damping: $\lambda_k = 1$, halved at most 10 times while $\mathbf Q^{(k+1)}$
  has a cell of density or pressure that is not positive.
- Convergence: the iterations stop at the first iterate whose scaled
  residual is at most $\varepsilon_N$ = `newton_tolerance`,

  $$
  \max_{j = 1, \dots, N}\ \max_{c = 1, 2, 3} \frac{\left|R_{c,j}(\mathbf Q^{(k)})\right|}{W_c} \le \varepsilon_N,
  \qquad
  \mathbf W = \left[\max_j \rho_j,\ \max_j \left(|m_j| + \rho_j a_j\right),\ \max_j E_j\right]^T,
  $$

  with $\mathbf W$ from $\mathbf Q^n$ and $R_{c,j}$ the component $c$ of
  cell $j$; the momentum is scaled by the acoustic impedance $\rho a$, so
  that a gas at rest has a scale too. With the analytic Jacobian the
  convergence is quadratic; the first iterate needs no evaluation of
  $\mathbf L$, since $\mathbf R(\mathbf Q^n) = -\Delta t\, \mathbf L(\mathbf Q^n)$
  is known.
- The step in conservation form: the last iterate $\mathbf Q^\ast$ gives

  $$
  \mathbf Q^{n+1} = \mathbf Q^\ast - \mathbf R(\mathbf Q^\ast)
  = \mathbf Q^n + \Delta t \left[\theta\, \mathbf L(\mathbf Q^\ast) + (1 - \theta)\, \mathbf L(\mathbf Q^n)\right],
  $$

  which differs from $\mathbf Q^\ast$ by at most the tolerance times
  $\mathbf W$, and whose fluxes through the ends of the domain are those of
  $\mathbf L(\mathbf Q^\ast)$ and $\mathbf L(\mathbf Q^n)$:
  $\boldsymbol\Phi = \Delta t \left[\theta \left(\hat{\mathbf F}_{N+1/2} - \hat{\mathbf F}_{1/2}\right)(\mathbf Q^\ast) + (1 - \theta)\left(\hat{\mathbf F}_{N+1/2} - \hat{\mathbf F}_{1/2}\right)(\mathbf Q^n)\right]$.
  The totals change by exactly $-\boldsymbol\Phi$, whatever the Newton
  residual, so the conservation defect of [docs/output.md](output.md) stays
  at rounding.
- Failures: Newton's method fails if it does not reach the tolerance within
  `newton_max_iterations`, if the matrix is singular to working precision,
  or if no damping keeps the iterate admissible. The exploratory mode then
  halves the step and takes it again, at most 20 times, as it does for the
  explicit integrators; the differentiable mode stops the run, with a
  message that says which failure it was.
- `run.json` records the Newton iterations of the run, their total and the
  most in one step (`newton`).

## The linearized steps

With `linearized = .true.` the step is the first Newton iterate,

$$
\left(\mathbf I_{3N} - \theta \Delta t\, \left.\frac{\partial \mathbf L}{\partial \mathbf Q}\right|_{\mathbf Q^n}\right) \boldsymbol\delta = \Delta t\, \mathbf L(\mathbf Q^n),
\qquad
\mathbf Q^{n+1} = \mathbf Q^n + \boldsymbol\delta,
$$

one Jacobian and one linear solve per step, and no evaluation of
$\mathbf L$ besides that of $\mathbf Q^n$. It is a Rosenbrock method: second
order for $\theta = 1/2$, first order for $\theta = 1$, and it keeps the
linear stability of the θ-method, since on linear problems it is the
θ-method. Its fluxes through the ends are linearized too,

$$
\boldsymbol\Phi = \Delta t \left[\left(\hat{\mathbf F}_{N+1/2} - \hat{\mathbf F}_{1/2}\right)(\mathbf Q^n)
+ \theta \sum\limits_{j=1}^{N} \left(\left.\frac{\partial \hat{\mathbf F}_{N+1/2}}{\partial \mathbf q_j}\right|_{\mathbf Q^n} - \left.\frac{\partial \hat{\mathbf F}_{1/2}}{\partial \mathbf q_j}\right|_{\mathbf Q^n}\right) \boldsymbol\delta_j\right],
$$

whose only nonzero terms are those of the cells $1$ to $g$ and $N - g + 1$
to $N$, on which the end fluxes depend; the step is conservative to
rounding because the Jacobian telescopes as $\mathbf L$ does (next
section). The step is not admissible-preserving by
construction: a step that gives a cell of density or pressure that is not
positive is halved in the exploratory mode.

## The Jacobian

The Jacobian is built face by face. With
$\mathbf L_i = -\left(\hat{\mathbf F}_{i+1/2} - \hat{\mathbf F}_{i-1/2}\right)/\Delta x_i$,

$$
\frac{\partial \mathbf L_i}{\partial \mathbf q_j} = -\frac{1}{\Delta x_i}\left(\frac{\partial \hat{\mathbf F}_{i+1/2}}{\partial \mathbf q_j} - \frac{\partial \hat{\mathbf F}_{i-1/2}}{\partial \mathbf q_j}\right) \in \mathbb R^{3 \times 3},
$$

so the derivative of each face flux enters the two rows of its cells, and
the columns telescope as $\mathbf L$ does:

$$
\sum_{i=1}^{N} \Delta x_i \frac{\partial \mathbf L_i}{\partial \mathbf q_j}
= -\left(\frac{\partial \hat{\mathbf F}_{N+1/2}}{\partial \mathbf q_j} - \frac{\partial \hat{\mathbf F}_{1/2}}{\partial \mathbf q_j}\right),
\qquad j = 1, \dots, N.
$$

- The flux through the face $f+1/2$ depends on the cells $f - g + 1$ to
  $f + g$, with $g$ the number of ghost cells (1 for constant
  reconstruction, 2 for MUSCL), so $\mathbf L_i$ depends on the cells
  $i - g$ to $i + g$: the Jacobian is a block matrix of $3 \times 3$ blocks
  with half-bandwidth $g$, block tridiagonal at first order and block
  pentadiagonal with MUSCL.
- A ghost cell stands for the cell it copies
  ([`sod1d_boundary`](../src/fv/sod1d_boundary.f90)): cell 1 or $N$ at a
  transmissive end, the mirror cell with the momentum reversed at a wall
  (the derivative is multiplied by $\operatorname{diag}(1, -1, 1)$), the
  cell at the other end with periodic boundaries, which adds corner blocks,
  and nothing for a Dirichlet state.
- Analytic: with constant reconstruction,
  $\hat{\mathbf F}_{f+1/2} = \hat{\mathbf F}(\mathbf q_f, \mathbf q_{f+1})$
  and its derivatives $\partial \hat{\mathbf F}/\partial \mathbf q_L$ and
  $\partial \hat{\mathbf F}/\partial \mathbf q_R$ exist in closed form for
  the fluxes of Rusanov, HLL, Steger–Warming and van Leer
  ([`sod1d_flux_jacobians`](../src/fv/sod1d_flux_jacobians.f90), with the
  smooth operations of the differentiable mode).
- By differences, for every scheme: two cells on which one face flux
  depends are at most $2g - 1$ apart, so cells at least $2g$ apart can be
  perturbed together and one evaluation of the fluxes gives the derivatives
  of every face flux with respect to all of them [Curtis, Powell and Reid,
  1974]. The cell $j$ has the color $j \bmod 2g$, and with periodic
  boundaries the last $r = N \bmod 2g$ cells get colors of their own, so
  that the colors also hold across the ends. Component $c$ of the cells of
  one color is perturbed by
  $h_{c,j} = \sqrt{\varepsilon}\, \max\left(|q_{c,j}|, 10^{-3} W_c\right)$,
  with $\varepsilon$ the machine epsilon [Kelley, 1995], forward, or
  backward if the forward step gives face states that are not positive.
  The Jacobian costs $3 \cdot 2g$ evaluations of the fluxes (6 at first
  order, 12 with MUSCL), $3r$ more with periodic boundaries, and is exact
  to $O(\sqrt{\varepsilon})$.

## The block LU factorization

The matrix $\mathbf A = \mathbf I_{3N} - \theta\Delta t\, \partial\mathbf L/\partial\mathbf Q$
of $N \times N$ blocks $\mathbf A_{ik} \in \mathbb R^{3 \times 3}$ is stored
inside its envelope: block row $i$ from the column $c_i$ on, block column
$k$ from the row $r_k$ on, with $c_i = r_i = \max(1, i - g)$ for a band; with
periodic boundaries the last $g$ rows start at column 1 and the last $g$
columns at row 1, which holds the corners. The factorization
$\mathbf A = \mathbf L\mathbf U$, with $\mathbf L$ block lower triangular with
identity diagonal blocks and $\mathbf U$ block upper triangular with
diagonal blocks $\mathbf D_i$, is computed row by row (Doolittle):

$$
\mathbf L_{ik} = \left(\mathbf A_{ik} - \sum\limits_{p=\max(c_i, r_k)}^{k-1} \mathbf L_{ip} \mathbf U_{pk}\right)\mathbf D_k^{-1}, \quad c_i \le k \le i - 1,
$$

$$
\mathbf U_{pi} = \mathbf A_{pi} - \sum\limits_{q=\max(c_p, r_i)}^{p-1} \mathbf L_{pq} \mathbf U_{qi}, \quad r_i \le p \le i - 1, \qquad
\mathbf D_i = \mathbf A_{ii} - \sum\limits_{q=\max(c_i, r_i)}^{i-1} \mathbf L_{iq} \mathbf U_{qi},
$$

for $i = 1, \dots, N$: the sums run over the indices where both factors lie
in the envelope.

- The fill stays inside the envelope, so $\mathbf L$ and $\mathbf U$
  overwrite $\mathbf A$; the cost is $O(N g^2)$ products of $3 \times 3$
  blocks, plus as much for the corners of a periodic matrix.
- There is no pivoting between blocks, which would widen the band. The
  diagonal blocks $\mathbf D_i$ are inverted by Gauss–Jordan elimination
  with partial pivoting, and the factorization fails (and Newton's method
  with it) if a pivot is not larger than $10^{-14}$ times the largest entry
  of the block. For small steps $\mathbf A$ is close to the identity; at
  large steps the failures of the verification were losses of positivity,
  not singular matrices.
- The solution of $\mathbf A \boldsymbol\delta = \mathbf b$ is a forward
  substitution with $\mathbf L$, by rows, and a backward substitution with
  $\mathbf U$, by columns.

## The differentiable mode

With `mode = "differentiable"` the θ-method solves every step by Newton's
method to `newton_tolerance`; the linearized steps are refused. The
solution of Newton's method is the zero of $\mathbf R$, whose derivatives
with respect to the parameters follow from those of $\mathbf R$ by the
implicit function theorem, with the same matrix
$\partial\mathbf R/\partial\mathbf Q$ as the iterations; the linearized step
contains $\partial\mathbf L/\partial\mathbf Q|_{\mathbf Q^n}$, whose
derivatives need second derivatives of $\mathbf L$. The steps are
prescribed, and a step whose Newton iterations fail stops the run instead of
being halved.

## Tests and results

[`test/test_block_banded.f90`](../test/test_block_banded.f90) checks the
block matrices against dense ones: bands of half-widths 1 to 3, with and
without blocks of the envelope left zero, periodic bands with their corners,
the refusal of blocks outside the envelope, singular diagonal blocks and
Schur complements, and the inversion of small matrices that need pivoting.
[`test/test_implicit.f90`](../test/test_implicit.f90) checks:

- the analytic Jacobians against the differences, to $10^{-6}$ of their
  largest entry, for the four fluxes with transmissive, reflective,
  periodic, Dirichlet and mixed boundaries, with the Jacobians of the end
  fluxes and the telescoping of the columns;
- the colored differences against single ones, column by column, with MUSCL
  and with constant reconstruction on 7 to 14 cells, and the zeros outside
  the band, corners included;
- the quadratic convergence of Newton's method on a step of Sod's problem at
  CFL 5 ($r_k \le 10\, r_{k-1}^2$), the conservation of the step and the
  stopping rule;
- the orders in time 1 and 2 of backward Euler and of the trapezoidal rule,
  by Newton's method and by the linearized steps, with constant
  reconstruction and with MUSCL;
- Sod's problem at CFL 10 without halved steps, positive and conservative to
  rounding, and a prescribed step above the explicit limit;
- the linearized steps, conservative to rounding; the differentiable mode;
  a restart that reproduces the run bit for bit, Newton iterations
  included; and the failures of Newton's method, halved in the exploratory
  mode and reported in the differentiable mode.

The [verification](verification/README.md) runs the θ-method on the density
wave and on Sod's problem:

| Problem | Result |
|---|---|
| Density wave, 100 cells, 10 → 160 steps (CFL 5.8 → 0.36) | observed orders in time 0.99 for backward Euler and 2.00 for the trapezoidal rule, at first order with the analytic Jacobian and with MUSCL and the differences; with 160 steps the trapezoidal rule is 608 times more accurate at first order |
| Sod's problem, backward Euler, Rusanov flux, 400 cells, CFL 1 to 20 | 3.0 to 4.0 Newton iterations per step on average, at most 5; no halved step; a monotone density; conservation defect below $2.2 \cdot 10^{-14}$; error of $\rho$ in $L^1$ from $1.38 \cdot 10^{-2}$ at CFL 1 to $3.86 \cdot 10^{-2}$ at CFL 20, against $1.02 \cdot 10^{-2}$ for forward Euler at CFL 0.8 |
| Sod's problem, MUSCL and HLLC, 400 cells, CFL 2, 5 and 10 | at CFL 2 the trapezoidal rule has the error $1.94 \cdot 10^{-3}$ (backward Euler $8.08 \cdot 10^{-3}$) and a total variation of $\rho$ 5.2 % above the exact one, 101 % at CFL 10, where backward Euler stays within 6.5 %; 3.9 to 7.8 Newton iterations per step with the differences |
| Sod's problem, 100 to 1600 cells, cost | on 1600 cells an implicit step costs 23 times a step of forward Euler at first order and 57 times one of SSP-RK3 with MUSCL; at either order the explicit integrator reaches every error of the implicit one sooner |

## Choosing the parameters

- Backward Euler (`theta = 1`) is the robust choice for large steps: it
  damps the short waves and keeps the profiles nearly monotone at any CFL
  number, at the price of an error in time of first order that smears the
  waves further as the step grows.
- The trapezoidal rule (`theta = 1/2`) is second order in time and the more
  accurate up to about twice the explicit limit; above it, it oscillates at
  the discontinuities.
- Keep `jacobian = "auto"`: the analytic Jacobian is cheaper and exact, the
  differences cover the other schemes with nearly the same iterations.
- `newton_tolerance = 1e-10` costs one or two iterations more than a loose
  tolerance, and the step stays conservative to rounding at any tolerance.
- The linearized steps cost one iteration per step; with the trapezoidal
  rule they keep the second order.
- For an unsteady problem whose waves the step must follow, such as Sod's,
  the explicit integrators are cheaper at equal error. The θ-method pays
  where the explicit step is limited by stiffness that the accuracy does not
  need: small cells, slow flows, the approach to a steady state, and the
  long steps of an adjoint.

## References

- A. R. Curtis, M. J. D. Powell and J. K. Reid, On the estimation of sparse
  Jacobian matrices, *IMA J. Appl. Math.* 13(1), 117–119, 1974.
  [doi:10.1093/imamat/13.1.117](https://doi.org/10.1093/imamat/13.1.117)
- G. Dahlquist, A special stability problem for linear multistep methods,
  *BIT* 3(1), 27–43, 1963.
  [doi:10.1007/BF01963532](https://doi.org/10.1007/BF01963532)
- S. Gottlieb, C.-W. Shu and E. Tadmor, Strong stability-preserving
  high-order time discretization methods, *SIAM Rev.* 43(1), 89–112, 2001.
  [doi:10.1137/S003614450036757X](https://doi.org/10.1137/S003614450036757X)
- E. Hairer and G. Wanner, *Solving Ordinary Differential Equations II:
  Stiff and Differential-Algebraic Problems*, 2nd ed., Springer, 1996.
  [doi:10.1007/978-3-642-05221-7](https://doi.org/10.1007/978-3-642-05221-7)
- C. T. Kelley, *Iterative Methods for Linear and Nonlinear Equations*,
  SIAM, 1995. [doi:10.1137/1.9781611970944](https://doi.org/10.1137/1.9781611970944)
