# Numerical fluxes

The finite-volume scheme of sod1d advances the cell averages with the fluxes
through the faces. The flux through the face between two cells is a function
$\hat{\mathbf F}(\mathbf q_L, \mathbf q_R)$ of the conservative states on its
left and on its right; with the first-order scheme they are the averages of
the two cells. The parameter `flux` of `&scheme` chooses among eight fluxes.
This page gives their formulas, how they are smoothed for the differentiable
mode, their Jacobians, and how each one does on the test problems.

The fluxes are in
[`src/fv/sod1d_numerical_flux.f90`](../src/fv/sod1d_numerical_flux.f90), the
Jacobians in
[`src/fv/sod1d_flux_jacobians.f90`](../src/fv/sod1d_flux_jacobians.f90).

## Contents

- [Overview](#overview)
- [Notation](#notation)
- [Rusanov](#rusanov)
- [HLL](#hll)
- [HLLC](#hllc)
- [Roe](#roe)
- [Godunov](#godunov)
- [Steger–Warming](#stegerwarming)
- [van Leer](#van-leer)
- [AUSM+](#ausm)
- [Smoothing and differentiability](#smoothing-and-differentiability)
- [Jacobians](#jacobians)
- [Tests and results](#tests-and-results)
- [Choosing a flux](#choosing-a-flux)
- [References](#references)

## Overview

| Flux | `flux =` | Stationary contact | Toro's tests | Differentiable | Jacobians |
|---|---|---|---|---|---|
| Rusanov [Rusanov, 1961] | `"rusanov"` (default) | smeared | all five | with $\varepsilon > 0$ | analytic |
| HLL [Harten, Lax and van Leer, 1983] | `"hll"` | smeared | all five | with $\varepsilon > 0$ | analytic |
| HLLC [Toro, Spruce and Speares, 1994] | `"hllc"` | exact | all five | with $\varepsilon > 0$ | automatic differentiation (phase 13) |
| Roe [Roe, 1981] | `"roe"` | exact | stops in test 2 | with $\varepsilon > 0$ | automatic differentiation (phase 13) |
| Godunov [Godunov, 1959] | `"godunov"` | exact | all five | no | none |
| Steger–Warming [Steger and Warming, 1981] | `"steger_warming"` | smeared | all five | with $\varepsilon > 0$ | analytic |
| van Leer [van Leer, 1982] | `"van_leer"` | smeared | all five | yes | analytic |
| AUSM+ [Liou, 1996] | `"ausm_plus"` | exact | all five, test 3 with halved steps | with $\varepsilon > 0$ | automatic differentiation (phase 13) |

- Stationary contact: a contact at rest between the states
  $[\rho_L, 0, p]^T$ and $[\rho_R, 0, p]^T$ (primitive variables). The fluxes
  marked exact give $\hat{\mathbf F} = [0, p, 0]^T$ there with
  $\varepsilon = 0$, so the jump stays sharp; the others carry mass through
  it and smear it.
- Toro's tests: the five Riemann problems of
  [`cases/toro_1.nml`](../cases/toro_1.nml) to
  [`cases/toro_5.nml`](../cases/toro_5.nml), on 100 cells with the CFL number
  0.9 (see [Tests and results](#tests-and-results)).
- Differentiable: continuously differentiable ($C^1$) in both states. The
  differentiable mode accepts every flux but Godunov's.

## Notation

The conservative variables, the flux of the Euler equations and the
ideal-gas law are

$$
\mathbf q = [\rho, \rho u, E]^T, \qquad
\mathbf F(\mathbf q) = [\rho u, \rho u^2 + p, u (E + p)]^T, \qquad
p = (\gamma - 1) \left( E - \tfrac12 \rho u^2 \right),
$$

with the speed of sound $a = \sqrt{\gamma p / \rho}$ and the total enthalpy
$H = (E + p) / \rho$. The subscripts $L$ and $R$ mark the quantities of
$\mathbf q_L$ and of $\mathbf q_R$, and $\Delta \mathbf q = \mathbf q_R - \mathbf q_L$.
The averages of Roe are

$$
\tilde u = \frac{\sqrt{\rho_L}\, u_L + \sqrt{\rho_R}\, u_R}{\sqrt{\rho_L} + \sqrt{\rho_R}}, \qquad
\tilde H = \frac{\sqrt{\rho_L}\, H_L + \sqrt{\rho_R}\, H_R}{\sqrt{\rho_L} + \sqrt{\rho_R}}, \qquad
\tilde a = \sqrt{(\gamma - 1) \left( \tilde H - \tfrac12 \tilde u^2 \right)}.
$$

For a smoothing parameter $\varepsilon \ge 0$ (`smoothing` of `&scheme`), the
smooth absolute value, maximum and minimum are

$$
|z|_\varepsilon = \sqrt{z^2 + \varepsilon^2}, \qquad
\max\nolimits_\varepsilon(x, y) = \tfrac12 \left( x + y + |x - y|_\varepsilon \right), \qquad
\min\nolimits_\varepsilon(x, y) = \tfrac12 \left( x + y - |x - y|_\varepsilon \right);
$$

with $\varepsilon = 0$ they are the exact operations. Every absolute value,
maximum and minimum in the formulas below is of this kind, unless it decides
a branch.

## Rusanov

The local Lax–Friedrichs flux: the average of the two physical fluxes minus
a diffusion with the largest speed of the two states,

$$
\hat{\mathbf F}(\mathbf q_L, \mathbf q_R) = \tfrac12 \left( \mathbf F(\mathbf q_L) + \mathbf F(\mathbf q_R) \right)
- \tfrac12\, s\, \Delta \mathbf q, \qquad
s = \max\nolimits_\varepsilon \left( |u_L|_\varepsilon + a_L,\ |u_R|_\varepsilon + a_R \right).
$$

Every field is diffused with the speed $s$ of the fastest one, which makes the
flux the most dissipative of the eight and the most robust.

## HLL

The approximate Riemann solution of Harten, Lax and van Leer has one
intermediate state between two waves of speeds $S_L \le S_R$. The speeds are
those of Einfeldt, Munz, Roe and Sjögreen (1991),

$$
S_L = \min\nolimits_\varepsilon \left( u_L - a_L,\ \tilde u - \tilde a \right), \qquad
S_R = \max\nolimits_\varepsilon \left( u_R + a_R,\ \tilde u + \tilde a \right),
$$

and the flux is written without branches with
$S^- = \min_\varepsilon(S_L, 0)$ and $S^+ = \max_\varepsilon(S_R, 0)$:

$$
\hat{\mathbf F}(\mathbf q_L, \mathbf q_R) =
\frac{S^+ \mathbf F(\mathbf q_L) - S^- \mathbf F(\mathbf q_R) + S^+ S^- \Delta \mathbf q}{S^+ - S^-}.
$$

With $\varepsilon = 0$ it is $\mathbf F(\mathbf q_L)$ if $S_L \ge 0$,
$\mathbf F(\mathbf q_R)$ if $S_R \le 0$, and the flux of the intermediate
state otherwise. Under these speeds the first-order scheme keeps density and
pressure positive [Einfeldt et al., 1991]. They bound the eigenvalues
$u_L - a_L$ and $u_R + a_R$ of the two states, not always the waves of the
solution: in Sod's problem $S_R = \tilde u + \tilde a = 1.152$, while the
shock moves at $1.752$.

## HLLC

HLLC restores the contact in the HLL solution: two intermediate states
$\mathbf q^*_L$ and $\mathbf q^*_R$, separated by a contact of speed

$$
S^* = \frac{p_R - p_L + \rho_L u_L (S_L - u_L) - \rho_R u_R (S_R - u_R)}{\rho_L (S_L - u_L) - \rho_R (S_R - u_R)},
$$

with the speeds $S_L$ and $S_R$ of HLL. For $K = L$ and $K = R$,

$$
\mathbf q^*_K = \rho_K \frac{S_K - u_K}{S_K - S^*}
\left[ 1,\ S^*,\ \frac{E_K}{\rho_K} + (S^* - u_K) \left( S^* + \frac{p_K}{\rho_K (S_K - u_K)} \right) \right]^T .
$$

The jump conditions hold across each of the three waves, so the flux of the
HLLC solution at $x/t = 0$, wherever $0$ lies among the waves, has the form
without branches

$$
\hat{\mathbf F}(\mathbf q_L, \mathbf q_R) = \tfrac12 \left( \mathbf F(\mathbf q_L) + \mathbf F(\mathbf q_R) \right)
- \tfrac12 \left( |S_L|_\varepsilon (\mathbf q^*_L - \mathbf q_L)
+ |S^*|_\varepsilon (\mathbf q^*_R - \mathbf q^*_L)
+ |S_R|_\varepsilon (\mathbf q_R - \mathbf q^*_R) \right),
$$

exact for $\varepsilon = 0$. With these speeds HLLC resolves isolated shocks
and contacts exactly and keeps density and pressure positive
[Batten et al., 1997].

## Roe

Roe's linearization solves the Riemann problem of the matrix of the averages,
with the eigenvalues $\lambda_1 = \tilde u - \tilde a$,
$\lambda_2 = \tilde u$, $\lambda_3 = \tilde u + \tilde a$, the eigenvectors

$$
\mathbf r_1 = [1,\ \tilde u - \tilde a,\ \tilde H - \tilde u \tilde a]^T, \qquad
\mathbf r_2 = [1,\ \tilde u,\ \tfrac12 \tilde u^2]^T, \qquad
\mathbf r_3 = [1,\ \tilde u + \tilde a,\ \tilde H + \tilde u \tilde a]^T,
$$

and the wave strengths, with $\Delta \mathbf q = [\Delta q_1, \Delta q_2, \Delta q_3]^T$,

$$
\alpha_2 = \frac{\gamma - 1}{\tilde a^2} \left( \Delta q_1 (\tilde H - \tilde u^2) + \tilde u\, \Delta q_2 - \Delta q_3 \right), \qquad
\alpha_1 = \frac{\Delta q_1 (\tilde u + \tilde a) - \Delta q_2 - \tilde a\, \alpha_2}{2 \tilde a}, \qquad
\alpha_3 = \Delta q_1 - \alpha_1 - \alpha_2 .
$$

The flux is

$$
\hat{\mathbf F}(\mathbf q_L, \mathbf q_R) = \tfrac12 \left( \mathbf F(\mathbf q_L) + \mathbf F(\mathbf q_R) \right)
- \tfrac12 \sum_{k=1}^{3} \ell_k\, \alpha_k\, \mathbf r_k ,
$$

with $\ell_2 = |\lambda_2|_\varepsilon$ for the contact field and, for the
acoustic fields $k = 1$ and $k = 3$, the entropy fix of Harten (1983),

$$
\ell_k =
\begin{cases}
|\lambda_k|_\varepsilon, & |\lambda_k|_\varepsilon \ge \delta, \\
\dfrac{|\lambda_k|_\varepsilon^2 + \delta^2}{2 \delta}, & |\lambda_k|_\varepsilon < \delta,
\end{cases}
\qquad
\delta = \delta_0 \left( |\tilde u|_\varepsilon + \tilde a \right),
$$

where $\delta_0$ is `entropy_fix` of `&scheme` (default 0.1, in $[0, 1]$; 0
turns the fix off). The parabola meets $|\lambda_k|_\varepsilon$ with the
same slope at $|\lambda_k|_\varepsilon = \delta$, so $\ell_k$ is $C^1$.
Without the fix the flux keeps expansion shocks at the sonic points of
rarefactions, as in Toro's test 1 (figure `toro_1_entropy_fix` of
[`docs/verification`](verification/README.md#toros-tests)).

No linearized flux keeps density and pressure positive in general
[Einfeldt et al., 1991]: in Toro's test 2 the Roe flux gives negative
pressures between the two rarefactions, and the run stops even with the step
halved 20 times.

## Godunov

The physical flux of the exact solution of the Riemann problem between
$\mathbf q_L$ and $\mathbf q_R$ at $x/t = 0$,

$$
\hat{\mathbf F}(\mathbf q_L, \mathbf q_R) = \mathbf F\left( \mathbf q^{\mathrm{RP}}(0;\ \mathbf q_L, \mathbf q_R) \right),
$$

where $\mathbf q^{\mathrm{RP}}(x/t;\ \mathbf q_L, \mathbf q_R)$ is the
self-similar solution given by the exact Riemann solver of phase 3, the same
that computes the exact solutions. A vacuum at $x/t = 0$ carries no flux, and
at a face where the iterations of the solver do not converge the HLL flux
replaces it. The flux follows the branches of the exact solution
(shock or rarefaction on each side, the sampled region), so it is not
differentiable; it is the reference of the comparisons, and the most
expensive flux, with an iterative solution at every face.

## Steger–Warming

A flux-vector splitting, $\mathbf F = \mathbf F^+ + \mathbf F^-$, where
$\mathbf F^+$ carries the waves that move to the right and $\mathbf F^-$
those that move to the left:

$$
\hat{\mathbf F}(\mathbf q_L, \mathbf q_R) = \mathbf F^+(\mathbf q_L) + \mathbf F^-(\mathbf q_R),
$$

$$
\mathbf F^\pm(\mathbf q) = \frac{\rho}{2 \gamma}
\left[
\lambda_1^\pm + 2 (\gamma - 1) \lambda_2^\pm + \lambda_3^\pm,\
(u - a) \lambda_1^\pm + 2 (\gamma - 1) u \lambda_2^\pm + (u + a) \lambda_3^\pm,\
(H - u a) \lambda_1^\pm + (\gamma - 1) u^2 \lambda_2^\pm + (H + u a) \lambda_3^\pm
\right]^T ,
$$

with the eigenvalues $\lambda_1 = u - a$, $\lambda_2 = u$, $\lambda_3 = u + a$
of $\mathbf q$ and $\lambda_k^\pm = \tfrac12 (\lambda_k \pm |\lambda_k|_\varepsilon)$.
With $\varepsilon = 0$ the split fluxes have kinks where an eigenvalue
vanishes: at rest ($u = 0$) and at the sonic points ($|u| = a$).

## van Leer

A flux-vector splitting by the Mach number $M = u / a$ of each state:
$\mathbf F^+(\mathbf q) = \mathbf F(\mathbf q)$ and
$\mathbf F^-(\mathbf q) = \mathbf 0_{\mathbb R^3}$ for $M \ge 1$,
$\mathbf F^+(\mathbf q) = \mathbf 0_{\mathbb R^3}$ and
$\mathbf F^-(\mathbf q) = \mathbf F(\mathbf q)$ for $M \le -1$, and for $|M| < 1$

$$
\mathbf F^\pm(\mathbf q) = \pm \tfrac14 \rho a (M \pm 1)^2
\left[ 1,\ \frac{(\gamma - 1) u \pm 2 a}{\gamma},\ \frac{\left( (\gamma - 1) u \pm 2 a \right)^2}{2 (\gamma^2 - 1)} \right]^T ,
$$

with $\hat{\mathbf F}(\mathbf q_L, \mathbf q_R) = \mathbf F^+(\mathbf q_L) + \mathbf F^-(\mathbf q_R)$.
The polynomials meet the supersonic branches with their first derivatives at
$|M| = 1$, so the flux is $C^1$ without smoothing.

## AUSM+

The advection upstream splitting method of Liou separates the convection of
$\rho\, [1, u, H]^T$ at the speed of the face from the pressure. With the
speed of sound of the face $a_{1/2} = \tfrac12 (a_L + a_R)$, one of the
choices of Liou (1996), and the Mach numbers $M_L = u_L / a_{1/2}$ and
$M_R = u_R / a_{1/2}$, the split Mach numbers and pressures are, with
$\beta = 1/8$ and $\alpha = 3/16$,

$$
\mathcal M^\pm(M) =
\begin{cases}
\tfrac12 (M \pm |M|), & |M| \ge 1, \\
\pm \tfrac14 (M \pm 1)^2 \pm \beta (M^2 - 1)^2, & |M| < 1,
\end{cases}
\qquad
\mathcal P^\pm(M) =
\begin{cases}
\tfrac12 \left( 1 \pm \operatorname{sign}(M) \right), & |M| \ge 1, \\
\tfrac14 (M \pm 1)^2 (2 \mp M) \pm \alpha M (M^2 - 1)^2, & |M| < 1,
\end{cases}
$$

where $|M|$ decides the branch and is exact. The Mach number and the pressure
of the face are $m = \mathcal M^+(M_L) + \mathcal M^-(M_R)$ and
$p_{1/2} = \mathcal P^+(M_L)\, p_L + \mathcal P^-(M_R)\, p_R$, and

$$
\hat{\mathbf F}(\mathbf q_L, \mathbf q_R) = a_{1/2} \left( m^+ \rho_L [1, u_L, H_L]^T + m^- \rho_R [1, u_R, H_R]^T \right) + [0, p_{1/2}, 0]^T,
\qquad m^\pm = \tfrac12 \left( m \pm |m|_\varepsilon \right).
$$

The polynomials are $C^1$ at $|M| = 1$, and $|m|_\varepsilon$ removes the
kink at $m = 0$. In Toro's test 3 the flux needs halved steps to keep the
pressure positive (9 in the exploratory mode); the differentiable mode, which
does not halve steps, stops when that happens.

## Smoothing and differentiability

- Every absolute value, maximum and minimum of the fluxes is replaced by its
  smooth version with the same $\varepsilon$, operation by operation and so
  field by field: each eigenvalue or wave speed is smoothed on its own, and
  the acoustic fields of the Roe flux also have Harten's fix, whose $\delta$
  scales with $|\tilde u|_\varepsilon + \tilde a$.
- With $\varepsilon > 0$ every flux but Godunov's is $C^1$ in
  $(\mathbf q_L, \mathbf q_R)$; Harten's fix and the polynomials of van Leer
  and AUSM+ have continuous first derivatives only.
- The smooth operations satisfy $|z|_\varepsilon \ge |z|$ and
  $|z|_\varepsilon \le |z| + \varepsilon$, so the smoothing adds dissipation
  of order $\varepsilon$. At the stationary contact of the
  [overview](#overview) the Roe and HLLC fluxes carry the mass flux
  $\tfrac12 \varepsilon (\rho_L - \rho_R)$, which is zero with
  $\varepsilon = 0$; the smooth Rusanov flux differs from the exact one by at
  most $\tfrac34 \varepsilon |\Delta q_i|$ in each entry $i$, and is not less
  dissipative.
- The differentiable mode demands `smoothing > 0`, a prescribed `dt > 0` and
  a differentiable flux; `flux = "godunov"` there is refused with a message.
  The smoothing is dimensionless also for cases in SI units, since the solver
  works with dimensionless variables (see [docs/input.md](input.md#units)).

The same $\varepsilon$ for every field was kept for now; whether the contact
field needs a smaller value than the acoustic ones, so that the smoothing
spreads the contacts less, is left to the sensitivity studies of the
discrete adjoint (phase 13 of the [roadmap](../ROADMAP.md)).

## Jacobians

The implicit integration of phase 8 and the discrete adjoint of phase 13 need
the Jacobians of the flux with respect to the two states, the $3 \times 3$
matrices

$$
\left. \frac{\partial \hat{\mathbf F}}{\partial \mathbf q_L} \right|_{(\mathbf q_L, \mathbf q_R)}
\qquad \text{and} \qquad
\left. \frac{\partial \hat{\mathbf F}}{\partial \mathbf q_R} \right|_{(\mathbf q_L, \mathbf q_R)} .
$$

`flux_jacobians` returns them for the four fluxes whose derivatives have few
terms, and reports the others as not available:

- Rusanov: with $\mathbf A(\mathbf q) = \left. \partial \mathbf F / \partial \mathbf q \right|_{\mathbf q}$,

  $$
  \left. \frac{\partial \hat{\mathbf F}}{\partial \mathbf q_L} \right|_{(\mathbf q_L, \mathbf q_R)}
  = \tfrac12 \mathbf A(\mathbf q_L) + \tfrac12 s\, \mathbf I
  - \tfrac12 \Delta \mathbf q \left( \left. \frac{\partial s}{\partial \mathbf q_L} \right|_{(\mathbf q_L, \mathbf q_R)} \right)^T,
  \qquad
  \left. \frac{\partial \hat{\mathbf F}}{\partial \mathbf q_R} \right|_{(\mathbf q_L, \mathbf q_R)}
  = \tfrac12 \mathbf A(\mathbf q_R) - \tfrac12 s\, \mathbf I
  - \tfrac12 \Delta \mathbf q \left( \left. \frac{\partial s}{\partial \mathbf q_R} \right|_{(\mathbf q_L, \mathbf q_R)} \right)^T ,
  $$

  where the gradients of $s$ come from those of $|u|_\varepsilon + a$ and of
  the smooth maximum.
- HLL: the derivatives of the flux at fixed speeds, plus the chain rule
  through $S^+$ and $S^-$, whose gradients come from those of the states and
  of the averages of Roe.
- Steger–Warming and van Leer: the Jacobians of the split fluxes,
  $\left. \partial \mathbf F^+ / \partial \mathbf q \right|_{\mathbf q_L}$ and
  $\left. \partial \mathbf F^- / \partial \mathbf q \right|_{\mathbf q_R}$,
  through the derivatives with respect to $u$ and $a$.

For the Roe, HLLC and AUSM+ fluxes the Jacobians will be computed by
automatic differentiation in phase 13. Derived by hand, the Roe Jacobian
needs the derivatives of the averages, of the wave strengths, of the
eigenvectors and of the entropy fix, and the HLLC Jacobian those of $S^*$ and
of the two star states: long expressions that are easy to get wrong and hard
to maintain. The fluxes are pure functions of their arguments without
branches on the states (apart from the fix and the polynomials, which are
$C^1$), which is what automatic differentiation tools handle best, and the
four analytic Jacobians will verify the differentiated code. Godunov's flux,
not differentiable, has none.

The tests compare the analytic Jacobians with central differences on every
pair of the nine test states that share their ratio of specific heats
(states of the problems of Sod, Lax, Toro and Leblanc, with $\gamma = 1.4$
and $\gamma = 5/3$), with $\varepsilon = 0.01$, to a relative tolerance of
$10^{-6}$ plus a bound of the rounding error of the differences.

## Tests and results

The unit tests of [`test/test_numerical_flux.f90`](../test/test_numerical_flux.f90)
check, for every flux:

- consistency, $\hat{\mathbf F}(\mathbf q, \mathbf q) = \mathbf F(\mathbf q)$,
  on the nine test states, with $\varepsilon = 0$ and $\varepsilon > 0$;
- mirror symmetry: the flux of the mirrored states is the mirrored flux;
- upwinding in supersonic flow: $\mathbf F(\mathbf q_L)$ when both states
  move to the right faster than sound, $\mathbf F(\mathbf q_R)$ when both
  move to the left (with $\varepsilon = 0$; every flux but Rusanov's, which
  diffuses at every speed);
- the stationary contact: exact for Godunov, Roe, HLLC and AUSM+, with mass
  flux for the others, and the mass flux
  $\tfrac12 \varepsilon (\rho_L - \rho_R)$ of Roe and HLLC with
  $\varepsilon > 0$;
- the Godunov flux of Sod's problem, which is the physical flux of the state
  left of the contact;
- the bounds of the speeds of Einfeldt et al. and of the smooth Rusanov flux,
  and the Jacobians.

[`test/test_toro.f90`](../test/test_toro.f90) solves Toro's five tests with
every flux on 100 cells with the CFL number 0.9, as Toro does from chapter 6
of his book [Toro, 2009], and checks that every run ends (but Roe's in test
2), with the errors of the reference to a relative $10^{-8}$; that no flux is
less accurate than Rusanov's; that in test 2 every flux but Roe's keeps
density and pressure positive without halved steps, while Roe's stops with a
message; and that in test 5, whose contact is nearly at rest, the fluxes
that resolve stationary contacts are more than twice as accurate as the
others. The $L^1$ errors of the density:

| flux | test 1 | test 2 | test 3 | test 4 | test 5 |
|:---|---:|---:|---:|---:|---:|
| Rusanov | 2.86e-2 | 1.71e-2 | 2.36e-1 | 1.31 | 2.25e-1 |
| HLL | 1.28e-2 | 1.54e-2 | 1.95e-1 | 8.52e-1 | 1.74e-1 |
| Steger–Warming | 1.81e-2 | 1.64e-2 | 1.99e-1 | 8.72e-1 | 1.83e-1 |
| van Leer | 1.24e-2 | 1.63e-2 | 1.90e-1 | 7.76e-1 | 1.42e-1 |
| Godunov | 1.21e-2 | 1.64e-2 | 1.91e-1 | 7.86e-1 | 3.50e-2 |
| Roe | 1.16e-2 | stops | 1.91e-1 | 7.82e-1 | 6.16e-2 |
| HLLC | 1.26e-2 | 1.57e-2 | 1.91e-1 | 7.85e-1 | 3.78e-2 |
| AUSM+ | 1.27e-2 | 1.65e-2 | 1.85e-1 | 6.26e-1 | 6.31e-2 |

The [verification](verification/README.md) compares the fluxes on Sod's
problem from 100 to 1600 cells (errors, observed orders, widths of the
contact and of the shock, error against processor time) and shows the
entropy fix in test 1 and the stationary contact of test 5.

## Choosing a flux

- `"rusanov"`, the default, is the cheapest and the most robust, and the
  most dissipative: its errors are the largest in every test.
- `"hllc"` resolves contacts, keeps density and pressure positive and is
  differentiable with $\varepsilon > 0$: the usual choice for accuracy.
- `"hll"` keeps positivity and has analytic Jacobians, at the price of
  smeared contacts.
- `"godunov"` is the reference, exact at every face but costly and not
  differentiable.
- `"roe"` is accurate but not positive near vacuum; keep its entropy fix.
- `"ausm_plus"` gave the smallest errors on Sod's problem and in test 4, but
  needs halved steps in test 3.
- `"steger_warming"` and `"van_leer"` split the flux by the sign of the
  waves, with simple analytic Jacobians, which suits implicit schemes; both
  smear contacts, and van Leer's is differentiable without smoothing.

## References

- P. Batten, N. Clarke, C. Lambert and D. M. Causon, On the choice of
  wavespeeds for the HLLC Riemann solver, *SIAM J. Sci. Comput.* 18(6),
  1553–1570, 1997. [doi:10.1137/S1064827593260140](https://doi.org/10.1137/S1064827593260140)
- B. Einfeldt, C.-D. Munz, P. L. Roe and B. Sjögreen, On Godunov-type methods
  near low densities, *J. Comput. Phys.* 92, 273–295, 1991.
  [doi:10.1016/0021-9991(91)90211-3](https://doi.org/10.1016/0021-9991(91)90211-3)
- S. K. Godunov, A difference method for numerical calculation of
  discontinuous solutions of the equations of hydrodynamics, *Mat. Sb.
  (N.S.)* 47(89)(3), 271–306, 1959 (in Russian).
  [mathnet.ru/eng/sm4873](https://www.mathnet.ru/eng/sm4873)
- A. Harten, High resolution schemes for hyperbolic conservation laws,
  *J. Comput. Phys.* 49(3), 357–393, 1983.
  [doi:10.1016/0021-9991(83)90136-5](https://doi.org/10.1016/0021-9991(83)90136-5)
- A. Harten, P. D. Lax and B. van Leer, On upstream differencing and
  Godunov-type schemes for hyperbolic conservation laws, *SIAM Rev.* 25(1),
  35–61, 1983. [doi:10.1137/1025002](https://doi.org/10.1137/1025002)
- M.-S. Liou, A sequel to AUSM: AUSM+, *J. Comput. Phys.* 129(2), 364–382,
  1996. [doi:10.1006/jcph.1996.0256](https://doi.org/10.1006/jcph.1996.0256)
- P. L. Roe, Approximate Riemann solvers, parameter vectors, and difference
  schemes, *J. Comput. Phys.* 43(2), 357–372, 1981.
  [doi:10.1016/0021-9991(81)90128-5](https://doi.org/10.1016/0021-9991(81)90128-5)
- V. V. Rusanov, The calculation of the interaction of non-stationary shock
  waves and obstacles, *USSR Comput. Math. Math. Phys.* 1(2), 304–320, 1962
  (translated from *Zh. Vychisl. Mat. Mat. Fiz.* 1(2), 267–279, 1961).
  [doi:10.1016/0041-5553(62)90062-9](https://doi.org/10.1016/0041-5553(62)90062-9)
- J. L. Steger and R. F. Warming, Flux vector splitting of the inviscid
  gasdynamic equations with application to finite-difference methods,
  *J. Comput. Phys.* 40(2), 263–293, 1981.
  [doi:10.1016/0021-9991(81)90210-2](https://doi.org/10.1016/0021-9991(81)90210-2)
- E. F. Toro, *Riemann Solvers and Numerical Methods for Fluid Dynamics: A
  Practical Introduction*, 3rd ed., Springer, 2009.
  [doi:10.1007/b79761](https://doi.org/10.1007/b79761)
- E. F. Toro, M. Spruce and W. Speares, Restoration of the contact surface in
  the HLL-Riemann solver, *Shock Waves* 4(1), 25–34, 1994.
  [doi:10.1007/BF01414629](https://doi.org/10.1007/BF01414629)
- B. van Leer, Flux-vector splitting for the Euler equations, *Lecture Notes
  in Physics* 170, 507–512, Springer, 1982.
  [doi:10.1007/3-540-11948-5_66](https://doi.org/10.1007/3-540-11948-5_66)
