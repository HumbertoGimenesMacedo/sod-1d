!> Numerical fluxes of the single-gas model.
!>
!> Each flux F(q_L, q_R) approximates the flux through a face between the
!> conservative states q_L and q_R, and is consistent: F(q, q) = F(q). The
!> fluxes take a smoothing parameter eps >= 0: with eps > 0 the absolute values,
!> maxima and minima are replaced by their smooth versions (`sod1d_smooth_ops`),
!> field by field, so that the flux is continuously differentiable in both
!> states; with eps = 0 they are the exact operations.
!>
!> | Flux                 | Reference                                      | Differentiable |
!> |----------------------|------------------------------------------------|----------------|
!> | Rusanov              | Rusanov (1961)                                 | yes, eps > 0   |
!> | HLL                  | Harten, Lax, van Leer (1983); speeds of Einfeldt et al. (1991) | yes, eps > 0 |
!> | HLLC                 | Toro, Spruce, Speares (1994); same speeds      | yes, eps > 0   |
!> | Roe                  | Roe (1981), entropy fix of Harten (1983)       | yes, eps > 0   |
!> | Godunov              | Godunov (1959), exact Riemann solver           | no             |
!> | Steger-Warming       | Steger, Warming (1981)                         | yes, eps > 0   |
!> | van Leer             | van Leer (1982)                                | yes            |
!> | AUSM+                | Liou (1996)                                    | yes, eps > 0   |
!>
!> Differentiable means continuously differentiable (C^1): the entropy fix
!> of Harten and the polynomials of van Leer and AUSM+ have continuous first
!> derivatives only. The Godunov flux follows the branches of the exact
!> Riemann solver and is the reference of the comparisons.
!>
!> The wave speeds of HLL and HLLC are those of Einfeldt, Munz, Roe and
!> Sjogreen (J. Comput. Phys. 92, 1991), S_L = min(u_L - a_L, u~ - a~) and
!> S_R = max(u_R + a_R, u~ + a~) with the averages of Roe, under which the
!> first-order scheme keeps density and pressure positive.
!> docs/numerical-fluxes.md gives the formulas.
module sod1d_numerical_flux
    use sod1d_kinds, only: wp
    use sod1d_smooth_ops, only: smooth_abs, smooth_max, smooth_min
    use sod1d_eos_ideal_gas, only: pressure, sound_speed, primitive_from_conservative
    use sod1d_euler_physics, only: euler_flux
    use sod1d_exact_riemann, only: riemann_solution_t, solve_riemann, &
                                   sample_riemann_conservative, riemann_converged
    implicit none(type, external)
    private

    public :: flux_options_t, flux_kind, flux_is_differentiable, numerical_flux
    public :: rusanov_flux, hll_flux, hllc_flux, roe_flux, godunov_flux
    public :: steger_warming_flux, van_leer_flux, ausm_plus_flux
    public :: einfeldt_speeds, roe_averages

    !> Kinds of numerical fluxes.
    integer, parameter, public :: flux_rusanov = 1, flux_hll = 2, flux_hllc = 3, flux_roe = 4, &
                                  flux_godunov = 5, flux_steger_warming = 6, &
                                  flux_van_leer = 7, flux_ausm_plus = 8

    !> Coefficients of the polynomials of AUSM+ (Liou, 1996).
    real(wp), parameter :: ausm_beta = 0.125_wp, ausm_alpha = 0.1875_wp

    !> The flux of a scheme and its parameters.
    type :: flux_options_t
        integer :: kind = flux_rusanov          !! one of the flux_* constants
        real(wp) :: smoothing = 0.0_wp          !! eps of the smooth operations
        real(wp) :: entropy_fix = 0.1_wp        !! Harten's delta over (|u~| + a~), Roe only
    end type flux_options_t

contains

    !> Kind of flux of a name of the input ("rusanov", "hll", ...); 0 if unknown.
    pure function flux_kind(name) result(kind)
        character(len=*), intent(in) :: name   !! name of the flux
        integer :: kind                        !! flux_* constant

        select case (name)
        case ("rusanov")
            kind = flux_rusanov
        case ("hll")
            kind = flux_hll
        case ("hllc")
            kind = flux_hllc
        case ("roe")
            kind = flux_roe
        case ("godunov")
            kind = flux_godunov
        case ("steger_warming")
            kind = flux_steger_warming
        case ("van_leer")
            kind = flux_van_leer
        case ("ausm_plus")
            kind = flux_ausm_plus
        case default
            kind = 0
        end select
    end function flux_kind

    !> Whether a flux is continuously differentiable in both states (with
    !> eps > 0 where it has smoothed operations).
    pure function flux_is_differentiable(kind) result(differentiable)
        integer, intent(in) :: kind            !! flux_* constant
        logical :: differentiable              !! .false. for the Godunov flux

        differentiable = kind /= flux_godunov .and. kind /= 0
    end function flux_is_differentiable

    !> The flux selected by `options`.
    pure function numerical_flux(q_left, q_right, gamma, options) result(f)
        real(wp), intent(in) :: q_left(3)               !! state on the left of the face
        real(wp), intent(in) :: q_right(3)              !! state on the right of the face
        real(wp), intent(in) :: gamma                   !! ratio of specific heats
        type(flux_options_t), intent(in) :: options     !! flux and parameters
        real(wp) :: f(3)                                !! numerical flux

        associate (eps => options%smoothing)
            select case (options%kind)
            case (flux_hll)
                f = hll_flux(q_left, q_right, gamma, eps)
            case (flux_hllc)
                f = hllc_flux(q_left, q_right, gamma, eps)
            case (flux_roe)
                f = roe_flux(q_left, q_right, gamma, eps, options%entropy_fix)
            case (flux_godunov)
                f = godunov_flux(q_left, q_right, gamma)
            case (flux_steger_warming)
                f = steger_warming_flux(q_left, q_right, gamma, eps)
            case (flux_van_leer)
                f = van_leer_flux(q_left, q_right, gamma)
            case (flux_ausm_plus)
                f = ausm_plus_flux(q_left, q_right, gamma, eps)
            case default
                f = rusanov_flux(q_left, q_right, gamma, eps)
            end select
        end associate
    end function numerical_flux

    !> Rusanov (local Lax-Friedrichs) flux,
    !> F = (F(q_L) + F(q_R)) / 2 - s (q_R - q_L) / 2, s = max(|u_L| + a_L, |u_R| + a_R).
    pure function rusanov_flux(q_left, q_right, gamma, smoothing) result(f)
        real(wp), intent(in) :: q_left(3)       !! state on the left of the face
        real(wp), intent(in) :: q_right(3)      !! state on the right of the face
        real(wp), intent(in) :: gamma           !! ratio of specific heats
        real(wp), intent(in) :: smoothing       !! eps >= 0 of the smooth operations
        real(wp) :: f(3)                        !! numerical flux

        real(wp) :: speed

        speed = smooth_max(smooth_abs(q_left(2)/q_left(1), smoothing) + &
                           sound_speed(q_left(1), pressure(q_left, gamma), gamma), &
                           smooth_abs(q_right(2)/q_right(1), smoothing) + &
                           sound_speed(q_right(1), pressure(q_right, gamma), gamma), smoothing)
        f = 0.5_wp*(euler_flux(q_left, gamma) + euler_flux(q_right, gamma)) - &
            0.5_wp*speed*(q_right - q_left)
    end function rusanov_flux

    !> Averages of Roe: velocity u~, total enthalpy H~ and speed of sound a~,
    !> weighted by the square roots of the densities.
    pure subroutine roe_averages(q_left, q_right, gamma, u, h, a)
        real(wp), intent(in) :: q_left(3)       !! state on the left of the face
        real(wp), intent(in) :: q_right(3)      !! state on the right of the face
        real(wp), intent(in) :: gamma           !! ratio of specific heats
        real(wp), intent(out) :: u              !! average velocity u~
        real(wp), intent(out) :: h              !! average total enthalpy H~
        real(wp), intent(out) :: a              !! average speed of sound a~

        real(wp) :: r_left, r_right

        r_left = sqrt(q_left(1))
        r_right = sqrt(q_right(1))
        u = (q_left(2)/r_left + q_right(2)/r_right)/(r_left + r_right)
        h = ((q_left(3) + pressure(q_left, gamma))/r_left + &
             (q_right(3) + pressure(q_right, gamma))/r_right)/(r_left + r_right)
        a = sqrt((gamma - 1.0_wp)*(h - 0.5_wp*u**2))
    end subroutine roe_averages

    !> Wave speeds of Einfeldt et al., S_L = min(u_L - a_L, u~ - a~) and
    !> S_R = max(u_R + a_R, u~ + a~), with smooth min and max for eps > 0.
    pure subroutine einfeldt_speeds(q_left, q_right, gamma, smoothing, s_left, s_right)
        real(wp), intent(in) :: q_left(3)       !! state on the left of the face
        real(wp), intent(in) :: q_right(3)      !! state on the right of the face
        real(wp), intent(in) :: gamma           !! ratio of specific heats
        real(wp), intent(in) :: smoothing       !! eps >= 0 of the smooth operations
        real(wp), intent(out) :: s_left         !! speed of the left wave S_L
        real(wp), intent(out) :: s_right        !! speed of the right wave S_R

        real(wp) :: u, h, a

        call roe_averages(q_left, q_right, gamma, u, h, a)
        s_left = smooth_min(q_left(2)/q_left(1) - &
                            sound_speed(q_left(1), pressure(q_left, gamma), gamma), &
                            u - a, smoothing)
        s_right = smooth_max(q_right(2)/q_right(1) + &
                             sound_speed(q_right(1), pressure(q_right, gamma), gamma), &
                             u + a, smoothing)
    end subroutine einfeldt_speeds

    !> HLL flux in branch-free form with the speeds of Einfeldt et al.,
    !> F = (S+ F(q_L) - S- F(q_R) + S+ S- (q_R - q_L)) / (S+ - S-),
    !> S- = min(S_L, 0), S+ = max(S_R, 0).
    pure function hll_flux(q_left, q_right, gamma, smoothing) result(f)
        real(wp), intent(in) :: q_left(3)       !! state on the left of the face
        real(wp), intent(in) :: q_right(3)      !! state on the right of the face
        real(wp), intent(in) :: gamma           !! ratio of specific heats
        real(wp), intent(in) :: smoothing       !! eps >= 0 of the smooth operations
        real(wp) :: f(3)                        !! numerical flux

        real(wp) :: s_left, s_right, s_minus, s_plus

        call einfeldt_speeds(q_left, q_right, gamma, smoothing, s_left, s_right)
        s_minus = smooth_min(s_left, 0.0_wp, smoothing)
        s_plus = smooth_max(s_right, 0.0_wp, smoothing)
        f = (s_plus*euler_flux(q_left, gamma) - s_minus*euler_flux(q_right, gamma) + &
             s_plus*s_minus*(q_right - q_left))/(s_plus - s_minus)
    end function hll_flux

    !> HLLC flux with the speeds of Einfeldt et al. and the speed of the contact
    !> S* of Toro, in the form
    !> F = (F(q_L) + F(q_R)) / 2 - (|S_L| (q*_L - q_L) + |S*| (q*_R - q*_L) + |S_R| (q_R - q*_R)) / 2,
    !> which equals the flux of the HLLC solution at x/t = 0 wherever 0 lies
    !> among the waves, and has no branches.
    pure function hllc_flux(q_left, q_right, gamma, smoothing) result(f)
        real(wp), intent(in) :: q_left(3)       !! state on the left of the face
        real(wp), intent(in) :: q_right(3)      !! state on the right of the face
        real(wp), intent(in) :: gamma           !! ratio of specific heats
        real(wp), intent(in) :: smoothing       !! eps >= 0 of the smooth operations
        real(wp) :: f(3)                        !! numerical flux

        real(wp) :: w_left(3), w_right(3), s_left, s_right, s_star, mass_left, mass_right
        real(wp) :: star_left(3), star_right(3)

        call einfeldt_speeds(q_left, q_right, gamma, smoothing, s_left, s_right)
        w_left = primitive_from_conservative(q_left, gamma)
        w_right = primitive_from_conservative(q_right, gamma)
        ! Mass fluxes relative to the outer waves, rho_K (S_K - u_K).
        mass_left = w_left(1)*(s_left - w_left(2))
        mass_right = w_right(1)*(s_right - w_right(2))
        s_star = (w_right(3) - w_left(3) + mass_left*w_left(2) - mass_right*w_right(2))/ &
                 (mass_left - mass_right)
        star_left = star_state(q_left, w_left, s_left, s_star)
        star_right = star_state(q_right, w_right, s_right, s_star)
        f = 0.5_wp*(euler_flux(q_left, gamma) + euler_flux(q_right, gamma)) - &
            0.5_wp*(smooth_abs(s_left, smoothing)*(star_left - q_left) + &
                    smooth_abs(s_star, smoothing)*(star_right - star_left) + &
                    smooth_abs(s_right, smoothing)*(q_right - star_right))
    end function hllc_flux

    !> State of the HLLC solution between the wave of speed s and the contact.
    pure function star_state(q, w, s, s_star) result(q_star)
        real(wp), intent(in) :: q(3), w(3), s, s_star
        real(wp) :: q_star(3)

        q_star = w(1)*(s - w(2))/(s - s_star)* &
                 [1.0_wp, s_star, q(3)/w(1) + (s_star - w(2))*(s_star + w(3)/(w(1)*(s - w(2))))]
    end function star_state

    !> Roe flux, F = (F(q_L) + F(q_R)) / 2 - sum_k |lambda_k| alpha_k r_k / 2,
    !> with the eigenvalues, wave strengths and eigenvectors of the averages of
    !> Roe. For the acoustic fields (k = 1, 3), |lambda_k| below
    !> delta = entropy_fix (|u~| + a~) is replaced by (lambda_k^2 + delta^2) / (2 delta),
    !> the entropy fix of Harten, which keeps the expansion shocks out of the
    !> sonic rarefactions; the contact field has no fix.
    pure function roe_flux(q_left, q_right, gamma, smoothing, entropy_fix) result(f)
        real(wp), intent(in) :: q_left(3)       !! state on the left of the face
        real(wp), intent(in) :: q_right(3)      !! state on the right of the face
        real(wp), intent(in) :: gamma           !! ratio of specific heats
        real(wp), intent(in) :: smoothing       !! eps >= 0 of the smooth operations
        real(wp), intent(in) :: entropy_fix     !! Harten's delta over |u~| + a~
        real(wp) :: f(3)                        !! numerical flux

        real(wp) :: u, h, a, dq(3), alpha(3), lambda(3), r(3, 3), delta
        integer :: k

        call roe_averages(q_left, q_right, gamma, u, h, a)
        dq = q_right - q_left
        alpha(2) = (gamma - 1.0_wp)/a**2*(dq(1)*(h - u**2) + u*dq(2) - dq(3))
        alpha(1) = (dq(1)*(u + a) - dq(2) - a*alpha(2))/(2.0_wp*a)
        alpha(3) = dq(1) - alpha(1) - alpha(2)
        r(:, 1) = [1.0_wp, u - a, h - u*a]
        r(:, 2) = [1.0_wp, u, 0.5_wp*u**2]
        r(:, 3) = [1.0_wp, u + a, h + u*a]
        lambda = smooth_abs([u - a, u, u + a], smoothing)
        delta = entropy_fix*(smooth_abs(u, smoothing) + a)
        do k = 1, 3, 2
            if (lambda(k) < delta) lambda(k) = 0.5_wp*(lambda(k)**2 + delta**2)/delta
        end do
        f = 0.5_wp*(euler_flux(q_left, gamma) + euler_flux(q_right, gamma))
        do k = 1, 3
            f = f - 0.5_wp*lambda(k)*alpha(k)*r(:, k)
        end do
    end function roe_flux

    !> Godunov flux: the physical flux of the exact solution of the Riemann
    !> problem at x/t = 0. Where the exact solver does not converge, the HLL
    !> flux takes its place; a vacuum at x/t = 0 carries no flux.
    pure function godunov_flux(q_left, q_right, gamma) result(f)
        real(wp), intent(in) :: q_left(3)       !! state on the left of the face
        real(wp), intent(in) :: q_right(3)      !! state on the right of the face
        real(wp), intent(in) :: gamma           !! ratio of specific heats
        real(wp) :: f(3)                        !! numerical flux

        type(riemann_solution_t) :: solution
        real(wp) :: q(3)
        integer :: status

        call solve_riemann(primitive_from_conservative(q_left, gamma), &
                           primitive_from_conservative(q_right, gamma), gamma, gamma, &
                           solution, status)
        if (status /= riemann_converged) then
            f = hll_flux(q_left, q_right, gamma, 0.0_wp)
            return
        end if
        q = sample_riemann_conservative(solution, 0.0_wp)
        if (q(1) > 0.0_wp) then
            f = euler_flux(q, gamma)
        else
            f = 0.0_wp
        end if
    end function godunov_flux

    !> Steger-Warming flux-vector splitting, F = F+(q_L) + F-(q_R), with the
    !> split fluxes of the eigenvalues lambda+- = (lambda +- |lambda|) / 2.
    pure function steger_warming_flux(q_left, q_right, gamma, smoothing) result(f)
        real(wp), intent(in) :: q_left(3)       !! state on the left of the face
        real(wp), intent(in) :: q_right(3)      !! state on the right of the face
        real(wp), intent(in) :: gamma           !! ratio of specific heats
        real(wp), intent(in) :: smoothing       !! eps >= 0 of the smooth operations
        real(wp) :: f(3)                        !! numerical flux

        f = steger_warming_split(q_left, gamma, smoothing, 1.0_wp) + &
            steger_warming_split(q_right, gamma, smoothing, -1.0_wp)
    end function steger_warming_flux

    !> Split flux F+ (sign = 1) or F- (sign = -1) of Steger and Warming:
    !> rho / (2 gamma) [l1 + 2 (gamma - 1) l2 + l3, (u - a) l1 + 2 (gamma - 1) u l2 + (u + a) l3,
    !> (H - u a) l1 + (gamma - 1) u^2 l2 + (H + u a) l3], l_k = (lambda_k +- |lambda_k|) / 2.
    pure function steger_warming_split(q, gamma, smoothing, sign) result(f)
        real(wp), intent(in) :: q(3), gamma, smoothing, sign
        real(wp) :: f(3)

        real(wp) :: w(3), a, h, lambda(3), l(3)

        w = primitive_from_conservative(q, gamma)
        a = sound_speed(w(1), w(3), gamma)
        h = a**2/(gamma - 1.0_wp) + 0.5_wp*w(2)**2
        lambda = [w(2) - a, w(2), w(2) + a]
        l = 0.5_wp*(lambda + sign*smooth_abs(lambda, smoothing))
        f = w(1)/(2.0_wp*gamma)*[l(1) + 2.0_wp*(gamma - 1.0_wp)*l(2) + l(3), &
                                 (w(2) - a)*l(1) + 2.0_wp*(gamma - 1.0_wp)*w(2)*l(2) + &
                                 (w(2) + a)*l(3), &
                                 (h - w(2)*a)*l(1) + (gamma - 1.0_wp)*w(2)**2*l(2) + &
                                 (h + w(2)*a)*l(3)]
    end function steger_warming_split

    !> van Leer flux-vector splitting, F = F+(q_L) + F-(q_R), with the split
    !> fluxes of the Mach number M = u / a: F+ = F and F- = 0 for M >= 1, F+ = 0 and
    !> F- = F for M <= -1, and otherwise
    !> F+- = +-rho a (M +- 1)^2 / 4 [1, ((gamma - 1) u +- 2a) / gamma, ((gamma - 1) u +- 2a)^2 / (2 (gamma^2 - 1))].
    pure function van_leer_flux(q_left, q_right, gamma) result(f)
        real(wp), intent(in) :: q_left(3)       !! state on the left of the face
        real(wp), intent(in) :: q_right(3)      !! state on the right of the face
        real(wp), intent(in) :: gamma           !! ratio of specific heats
        real(wp) :: f(3)                        !! numerical flux

        f = van_leer_split(q_left, gamma, 1.0_wp) + van_leer_split(q_right, gamma, -1.0_wp)
    end function van_leer_flux

    !> Split flux F+ (sign = 1) or F- (sign = -1) of van Leer.
    pure function van_leer_split(q, gamma, sign) result(f)
        real(wp), intent(in) :: q(3), gamma, sign
        real(wp) :: f(3)

        real(wp) :: w(3), a, mach, mass, c

        w = primitive_from_conservative(q, gamma)
        a = sound_speed(w(1), w(3), gamma)
        mach = w(2)/a
        if (sign*mach >= 1.0_wp) then
            f = euler_flux(q, gamma)
        else if (sign*mach <= -1.0_wp) then
            f = 0.0_wp
        else
            mass = sign*0.25_wp*w(1)*a*(mach + sign)**2
            c = (gamma - 1.0_wp)*w(2) + sign*2.0_wp*a
            f = mass*[1.0_wp, c/gamma, c**2/(2.0_wp*(gamma**2 - 1.0_wp))]
        end if
    end function van_leer_split

    !> AUSM+ flux of Liou, with the interface speed of sound a = (a_L + a_R) / 2:
    !> F = a (M+ rho_L psi_L + M- rho_R psi_R) + [0, p, 0], psi = [1, u, H], with
    !> the Mach number M = M4+(M_L) + M4-(M_R) of the face, M+- = (M +- |M|) / 2,
    !> and the pressure p = P5+(M_L) p_L + P5-(M_R) p_R.
    pure function ausm_plus_flux(q_left, q_right, gamma, smoothing) result(f)
        real(wp), intent(in) :: q_left(3)       !! state on the left of the face
        real(wp), intent(in) :: q_right(3)      !! state on the right of the face
        real(wp), intent(in) :: gamma           !! ratio of specific heats
        real(wp), intent(in) :: smoothing       !! eps >= 0 of the smooth operations
        real(wp) :: f(3)                        !! numerical flux

        real(wp) :: w_left(3), w_right(3), a, mach_left, mach_right, mach, p, magnitude

        w_left = primitive_from_conservative(q_left, gamma)
        w_right = primitive_from_conservative(q_right, gamma)
        a = 0.5_wp*(sound_speed(w_left(1), w_left(3), gamma) + &
                    sound_speed(w_right(1), w_right(3), gamma))
        mach_left = w_left(2)/a
        mach_right = w_right(2)/a
        mach = ausm_mach(mach_left, 1.0_wp) + ausm_mach(mach_right, -1.0_wp)
        p = ausm_pressure(mach_left, 1.0_wp)*w_left(3) + &
            ausm_pressure(mach_right, -1.0_wp)*w_right(3)
        magnitude = smooth_abs(mach, smoothing)
        f = a*(0.5_wp*(mach + magnitude)*[q_left(1), q_left(2), q_left(3) + w_left(3)] + &
               0.5_wp*(mach - magnitude)*[q_right(1), q_right(2), q_right(3) + w_right(3)])
        f(2) = f(2) + p
    end function ausm_plus_flux

    !> Split Mach number M4+ (sign = 1) or M4- (sign = -1) of AUSM+.
    pure function ausm_mach(mach, sign) result(split)
        real(wp), intent(in) :: mach, sign
        real(wp) :: split

        if (abs(mach) >= 1.0_wp) then
            split = 0.5_wp*(mach + sign*abs(mach))
        else
            split = sign*(0.25_wp*(mach + sign)**2 + ausm_beta*(mach**2 - 1.0_wp)**2)
        end if
    end function ausm_mach

    !> Split pressure P5+ (sign = 1) or P5- (sign = -1) of AUSM+.
    pure function ausm_pressure(mach, sign) result(split)
        real(wp), intent(in) :: mach, sign
        real(wp) :: split

        if (abs(mach) >= 1.0_wp) then
            split = 0.5_wp*(1.0_wp + sign*merge(1.0_wp, -1.0_wp, mach > 0.0_wp))
        else
            split = 0.25_wp*(mach + sign)**2*(2.0_wp - sign*mach) + &
                    sign*ausm_alpha*mach*(mach**2 - 1.0_wp)**2
        end if
    end function ausm_pressure

end module sod1d_numerical_flux
