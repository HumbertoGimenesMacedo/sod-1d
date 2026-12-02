!> Jacobians dF/dq_L and dF/dq_R of the numerical fluxes, derived by hand for
!> the Rusanov, HLL, Steger-Warming and van Leer fluxes.
!>
!> For the Roe, HLLC and AUSM+ fluxes the derivation by hand is long and
!> error-prone (the averages of Roe, the star states and the split
!> polynomials), so their Jacobians, with those of the whole scheme, are left
!> to automatic differentiation of the plain kernels in the phase of the
!> discrete adjoint (ROADMAP.md, phase 13); `flux_jacobians` reports them as
!> not available. The Godunov flux is not differentiable.
!>
!> The derivatives of a state q = [rho, m, E] used throughout:
!>
!>     du/dq = [-u, 1, 0] / rho,   dp/dq = (gamma - 1) [u^2 / 2, -u, 1],
!>     da/dq = gamma / (2 a rho) dp/dq - a / (2 rho) [1, 0, 0],
!>     dH/dq = ([0, 0, 1] + dp/dq) / rho - H / rho [1, 0, 0].
module sod1d_flux_jacobians
    use sod1d_kinds, only: wp
    use sod1d_smooth_ops, only: smooth_abs, smooth_abs_derivative, smooth_max, smooth_min, &
                                smooth_max_partials, smooth_min_partials
    use sod1d_eos_ideal_gas, only: pressure, sound_speed, primitive_from_conservative
    use sod1d_euler_physics, only: euler_flux, euler_flux_jacobian
    use sod1d_numerical_flux, only: flux_options_t, flux_rusanov, flux_hll, &
                                    flux_steger_warming, flux_van_leer, hll_flux, roe_averages
    implicit none(type, external)
    private

    public :: flux_jacobians, has_analytic_jacobians
    public :: rusanov_jacobians, hll_jacobians, steger_warming_jacobians, van_leer_jacobians

contains

    !> Whether `flux_jacobians` has the Jacobians of a kind of flux.
    pure function has_analytic_jacobians(kind) result(available)
        integer, intent(in) :: kind             !! flux_* constant
        logical :: available

        available = any(kind == [flux_rusanov, flux_hll, flux_steger_warming, flux_van_leer])
    end function has_analytic_jacobians

    !> Jacobians of the flux selected by `options`; `available` is .false.
    !> (and the Jacobians zero) for the fluxes without analytic Jacobians.
    pure subroutine flux_jacobians(q_left, q_right, gamma, options, d_left, d_right, available)
        real(wp), intent(in) :: q_left(3)             !! state on the left of the face
        real(wp), intent(in) :: q_right(3)            !! state on the right of the face
        real(wp), intent(in) :: gamma                 !! ratio of specific heats
        type(flux_options_t), intent(in) :: options   !! flux and parameters
        real(wp), intent(out) :: d_left(3, 3)         !! dF/dq_L
        real(wp), intent(out) :: d_right(3, 3)        !! dF/dq_R
        logical, intent(out) :: available             !! whether they were computed

        available = has_analytic_jacobians(options%kind)
        d_left = 0.0_wp
        d_right = 0.0_wp
        select case (options%kind)
        case (flux_rusanov)
            call rusanov_jacobians(q_left, q_right, gamma, options%smoothing, d_left, d_right)
        case (flux_hll)
            call hll_jacobians(q_left, q_right, gamma, options%smoothing, d_left, d_right)
        case (flux_steger_warming)
            call steger_warming_jacobians(q_left, q_right, gamma, options%smoothing, d_left, &
                                          d_right)
        case (flux_van_leer)
            call van_leer_jacobians(q_left, q_right, gamma, d_left, d_right)
        end select
    end subroutine flux_jacobians

    !> Jacobians of the Rusanov flux F = (F_L + F_R) / 2 - s (q_R - q_L) / 2:
    !> dF/dq_L = A_L / 2 + s I / 2 - (q_R - q_L) ds/dq_L / 2 and
    !> dF/dq_R = A_R / 2 - s I / 2 - (q_R - q_L) ds/dq_R / 2.
    pure subroutine rusanov_jacobians(q_left, q_right, gamma, smoothing, d_left, d_right)
        real(wp), intent(in) :: q_left(3), q_right(3), gamma, smoothing
        real(wp), intent(out) :: d_left(3, 3), d_right(3, 3)

        real(wp) :: sigma_left, sigma_right, speed, d_max_left, d_max_right
        real(wp) :: ds_left(3), ds_right(3)

        call speed_and_derivative(q_left, gamma, smoothing, sigma_left, ds_left)
        call speed_and_derivative(q_right, gamma, smoothing, sigma_right, ds_right)
        speed = smooth_max(sigma_left, sigma_right, smoothing)
        call smooth_max_partials(sigma_left, sigma_right, smoothing, d_max_left, d_max_right)
        ds_left = d_max_left*ds_left
        ds_right = d_max_right*ds_right
        d_left = 0.5_wp*euler_flux_jacobian(q_left, gamma) + 0.5_wp*speed*identity() - &
                 0.5_wp*outer(q_right - q_left, ds_left)
        d_right = 0.5_wp*euler_flux_jacobian(q_right, gamma) - 0.5_wp*speed*identity() - &
                  0.5_wp*outer(q_right - q_left, ds_right)
    end subroutine rusanov_jacobians

    !> sigma = |u|_eps + a of a state, and its gradient.
    pure subroutine speed_and_derivative(q, gamma, smoothing, sigma, d_sigma)
        real(wp), intent(in) :: q(3), gamma, smoothing
        real(wp), intent(out) :: sigma, d_sigma(3)

        real(wp) :: u, a, du(3), da(3), dh(3)

        u = q(2)/q(1)
        a = sound_speed(q(1), pressure(q, gamma), gamma)
        sigma = smooth_abs(u, smoothing) + a
        call state_derivatives(q, gamma, du, da, dh)
        d_sigma = smooth_abs_derivative(u, smoothing)*du + da
    end subroutine speed_and_derivative

    !> Jacobians of the HLL flux F = (S+ F_L - S- F_R + S+ S- (q_R - q_L)) / D,
    !> D = S+ - S-, through its explicit dependence on the states and through
    !> the speeds S- = min(S_L, 0) and S+ = max(S_R, 0) of Einfeldt et al.:
    !> dF/dS+ = (F_L + S- (q_R - q_L) - F) / D, dF/dS- = (F - F_R + S+ (q_R - q_L)) / D.
    pure subroutine hll_jacobians(q_left, q_right, gamma, smoothing, d_left, d_right)
        real(wp), intent(in) :: q_left(3), q_right(3), gamma, smoothing
        real(wp), intent(out) :: d_left(3, 3), d_right(3, 3)

        real(wp) :: u, h, a, r_left, r_right, u_left, u_right, a_left, a_right
        real(wp) :: s_left, s_right, s_minus, s_plus, d, f(3), df_plus(3), df_minus(3), dq(3)
        real(wp) :: du_left(3), da_left(3), dh_left(3), du_right(3), da_right(3), dh_right(3)
        real(wp) :: du_avg_left(3), du_avg_right(3), dh_avg_left(3), dh_avg_right(3)
        real(wp) :: da_avg_left(3), da_avg_right(3), d1, d2, e1, e2, dm, dp
        real(wp) :: ds_left_l(3), ds_left_r(3), ds_right_l(3), ds_right_r(3)
        real(wp) :: h_left, h_right

        ! Averages of Roe and their gradients.
        call roe_averages(q_left, q_right, gamma, u, h, a)
        r_left = sqrt(q_left(1))
        r_right = sqrt(q_right(1))
        u_left = q_left(2)/q_left(1)
        u_right = q_right(2)/q_right(1)
        h_left = (q_left(3) + pressure(q_left, gamma))/q_left(1)
        h_right = (q_right(3) + pressure(q_right, gamma))/q_right(1)
        a_left = sound_speed(q_left(1), pressure(q_left, gamma), gamma)
        a_right = sound_speed(q_right(1), pressure(q_right, gamma), gamma)
        call state_derivatives(q_left, gamma, du_left, da_left, dh_left)
        call state_derivatives(q_right, gamma, du_right, da_right, dh_right)
        du_avg_left = (r_left*du_left + (u_left - u)*[0.5_wp/r_left, 0.0_wp, 0.0_wp])/ &
                      (r_left + r_right)
        du_avg_right = (r_right*du_right + (u_right - u)*[0.5_wp/r_right, 0.0_wp, 0.0_wp])/ &
                       (r_left + r_right)
        dh_avg_left = (r_left*dh_left + (h_left - h)*[0.5_wp/r_left, 0.0_wp, 0.0_wp])/ &
                      (r_left + r_right)
        dh_avg_right = (r_right*dh_right + (h_right - h)*[0.5_wp/r_right, 0.0_wp, 0.0_wp])/ &
                       (r_left + r_right)
        da_avg_left = (gamma - 1.0_wp)*(dh_avg_left - u*du_avg_left)/(2.0_wp*a)
        da_avg_right = (gamma - 1.0_wp)*(dh_avg_right - u*du_avg_right)/(2.0_wp*a)

        ! Speeds of Einfeldt et al. and their gradients.
        s_left = smooth_min(u_left - a_left, u - a, smoothing)
        call smooth_min_partials(u_left - a_left, u - a, smoothing, d1, d2)
        ds_left_l = d1*(du_left - da_left) + d2*(du_avg_left - da_avg_left)
        ds_left_r = d2*(du_avg_right - da_avg_right)
        s_right = smooth_max(u_right + a_right, u + a, smoothing)
        call smooth_max_partials(u_right + a_right, u + a, smoothing, e1, e2)
        ds_right_r = e1*(du_right + da_right) + e2*(du_avg_right + da_avg_right)
        ds_right_l = e2*(du_avg_left + da_avg_left)
        s_minus = smooth_min(s_left, 0.0_wp, smoothing)
        call smooth_min_partials(s_left, 0.0_wp, smoothing, dm, d2)
        s_plus = smooth_max(s_right, 0.0_wp, smoothing)
        call smooth_max_partials(s_right, 0.0_wp, smoothing, dp, e2)

        d = s_plus - s_minus
        dq = q_right - q_left
        f = hll_flux(q_left, q_right, gamma, smoothing)
        df_plus = (euler_flux(q_left, gamma) + s_minus*dq - f)/d
        df_minus = (f - euler_flux(q_right, gamma) + s_plus*dq)/d

        d_left = s_plus/d*euler_flux_jacobian(q_left, gamma) - s_plus*s_minus/d*identity() + &
                 outer(df_plus, dp*ds_right_l) + outer(df_minus, dm*ds_left_l)
        d_right = -s_minus/d*euler_flux_jacobian(q_right, gamma) + s_plus*s_minus/d*identity() + &
                  outer(df_plus, dp*ds_right_r) + outer(df_minus, dm*ds_left_r)
    end subroutine hll_jacobians

    !> Jacobians of the Steger-Warming flux: dF/dq_L = dF+/dq (q_L) and
    !> dF/dq_R = dF-/dq (q_R).
    pure subroutine steger_warming_jacobians(q_left, q_right, gamma, smoothing, d_left, &
                                             d_right)
        real(wp), intent(in) :: q_left(3), q_right(3), gamma, smoothing
        real(wp), intent(out) :: d_left(3, 3), d_right(3, 3)

        d_left = steger_warming_split_jacobian(q_left, gamma, smoothing, 1.0_wp)
        d_right = steger_warming_split_jacobian(q_right, gamma, smoothing, -1.0_wp)
    end subroutine steger_warming_jacobians

    !> Jacobian of the split flux F+ (sign = 1) or F- (sign = -1) of Steger and
    !> Warming, F = rho / (2 gamma) G(u, a), from its derivatives with respect
    !> to rho, u and a.
    pure function steger_warming_split_jacobian(q, gamma, smoothing, sign) result(jacobian)
        real(wp), intent(in) :: q(3), gamma, smoothing, sign
        real(wp) :: jacobian(3, 3)

        real(wp) :: w(3), u, a, h, lambda(3), l(3), c(3), g(3), dg_du(3), dg_da(3)
        real(wp) :: du(3), da(3), dh(3), k

        w = primitive_from_conservative(q, gamma)
        u = w(2)
        a = sound_speed(w(1), w(3), gamma)
        h = a**2/(gamma - 1.0_wp) + 0.5_wp*u**2
        lambda = [u - a, u, u + a]
        l = 0.5_wp*(lambda + sign*smooth_abs(lambda, smoothing))
        c = 0.5_wp*(1.0_wp + sign*smooth_abs_derivative(lambda, smoothing))
        k = 2.0_wp*(gamma - 1.0_wp)
        g = [l(1) + k*l(2) + l(3), &
             (u - a)*l(1) + k*u*l(2) + (u + a)*l(3), &
             (h - u*a)*l(1) + 0.5_wp*k*u**2*l(2) + (h + u*a)*l(3)]
        dg_du = [c(1) + k*c(2) + c(3), &
                 l(1) + (u - a)*c(1) + k*(l(2) + u*c(2)) + l(3) + (u + a)*c(3), &
                 (u - a)*l(1) + (h - u*a)*c(1) + k*u*l(2) + 0.5_wp*k*u**2*c(2) + &
                 (u + a)*l(3) + (h + u*a)*c(3)]
        dg_da = [-c(1) + c(3), &
                 -l(1) - (u - a)*c(1) + l(3) + (u + a)*c(3), &
                 (2.0_wp*a/(gamma - 1.0_wp) - u)*l(1) - (h - u*a)*c(1) + &
                 (2.0_wp*a/(gamma - 1.0_wp) + u)*l(3) + (h + u*a)*c(3)]
        call state_derivatives(q, gamma, du, da, dh)
        jacobian = (outer(g, [1.0_wp, 0.0_wp, 0.0_wp]) + w(1)*outer(dg_du, du) + &
                    w(1)*outer(dg_da, da))/(2.0_wp*gamma)
    end function steger_warming_split_jacobian

    !> Jacobians of the van Leer flux: dF/dq_L = dF+/dq (q_L) and
    !> dF/dq_R = dF-/dq (q_R).
    pure subroutine van_leer_jacobians(q_left, q_right, gamma, d_left, d_right)
        real(wp), intent(in) :: q_left(3), q_right(3), gamma
        real(wp), intent(out) :: d_left(3, 3), d_right(3, 3)

        d_left = van_leer_split_jacobian(q_left, gamma, 1.0_wp)
        d_right = van_leer_split_jacobian(q_right, gamma, -1.0_wp)
    end subroutine van_leer_jacobians

    !> Jacobian of the split flux F+ (sign = 1) or F- (sign = -1) of van Leer:
    !> A(q) or 0 for supersonic states, and otherwise the derivative of
    !> f [1, c / gamma, c^2 / (2 (gamma^2 - 1))], f = +-rho (u +- a)^2 / (4 a),
    !> c = (gamma - 1) u +- 2a, through rho, u and a.
    pure function van_leer_split_jacobian(q, gamma, sign) result(jacobian)
        real(wp), intent(in) :: q(3), gamma, sign
        real(wp) :: jacobian(3, 3)

        real(wp) :: w(3), u, a, mach, f, c, df(3), dc(3), du(3), da(3), dh(3), scale

        w = primitive_from_conservative(q, gamma)
        u = w(2)
        a = sound_speed(w(1), w(3), gamma)
        mach = u/a
        if (sign*mach >= 1.0_wp) then
            jacobian = euler_flux_jacobian(q, gamma)
            return
        else if (sign*mach <= -1.0_wp) then
            jacobian = 0.0_wp
            return
        end if
        call state_derivatives(q, gamma, du, da, dh)
        f = sign*w(1)*(u + sign*a)**2/(4.0_wp*a)
        ! Gradients of f and c with respect to q, through rho, u and a.
        df = f/w(1)*[1.0_wp, 0.0_wp, 0.0_wp] + sign*w(1)*(u + sign*a)/(2.0_wp*a)*du + &
             sign*0.25_wp*w(1)*(u + sign*a)/a**2*(sign*2.0_wp*a - (u + sign*a))*da
        c = (gamma - 1.0_wp)*u + sign*2.0_wp*a
        dc = (gamma - 1.0_wp)*du + sign*2.0_wp*da
        scale = 1.0_wp/(2.0_wp*(gamma**2 - 1.0_wp))
        jacobian(1, :) = df
        jacobian(2, :) = (c*df + f*dc)/gamma
        jacobian(3, :) = scale*(c**2*df + 2.0_wp*f*c*dc)
    end function van_leer_split_jacobian

    !> Gradients du/dq, da/dq and dH/dq of a state q = [rho, m, E].
    pure subroutine state_derivatives(q, gamma, du, da, dh)
        real(wp), intent(in) :: q(3), gamma
        real(wp), intent(out) :: du(3), da(3), dh(3)

        real(wp) :: u, p, a, h, dp(3)

        u = q(2)/q(1)
        p = pressure(q, gamma)
        a = sound_speed(q(1), p, gamma)
        h = (q(3) + p)/q(1)
        du = [-u, 1.0_wp, 0.0_wp]/q(1)
        dp = (gamma - 1.0_wp)*[0.5_wp*u**2, -u, 1.0_wp]
        da = gamma/(2.0_wp*a*q(1))*dp - a/(2.0_wp*q(1))*[1.0_wp, 0.0_wp, 0.0_wp]
        dh = ([0.0_wp, 0.0_wp, 1.0_wp] + dp)/q(1) - h/q(1)*[1.0_wp, 0.0_wp, 0.0_wp]
    end subroutine state_derivatives

    !> Outer product x y^T.
    pure function outer(x, y) result(matrix)
        real(wp), intent(in) :: x(3), y(3)
        real(wp) :: matrix(3, 3)

        matrix = spread(x, 2, 3)*spread(y, 1, 3)
    end function outer

    !> The 3 x 3 identity.
    pure function identity() result(matrix)
        real(wp) :: matrix(3, 3)

        integer :: i

        matrix = 0.0_wp
        do i = 1, 3
            matrix(i, i) = 1.0_wp
        end do
    end function identity

end module sod1d_flux_jacobians
