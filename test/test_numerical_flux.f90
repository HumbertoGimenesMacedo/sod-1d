!> Tests for the numerical fluxes and their Jacobians.
module test_numerical_flux
    use sod1d_kinds, only: wp
    use sod1d_eos_ideal_gas, only: conservative_from_primitive, pressure, sound_speed
    use sod1d_euler_physics, only: euler_flux
    use sod1d_numerical_flux, only: flux_options_t, flux_kind, flux_is_differentiable, &
                                    numerical_flux, rusanov_flux, einfeldt_speeds, &
                                    flux_rusanov, flux_hll, flux_hllc, flux_roe, flux_godunov, &
                                    flux_steger_warming, flux_van_leer, flux_ausm_plus
    use sod1d_flux_jacobians, only: flux_jacobians, has_analytic_jacobians
    use testdrive, only: new_unittest, unittest_type, error_type, check, test_failed
    use test_utils, only: check_close, n_test_states, test_state
    implicit none(type, external)
    private

    public :: collect_numerical_flux

    !> Every kind of flux, and their names in the input.
    integer, parameter :: kinds(*) = [flux_rusanov, flux_hll, flux_hllc, flux_roe, &
                                      flux_godunov, flux_steger_warming, flux_van_leer, &
                                      flux_ausm_plus]
    character(len=*), parameter :: names(*) = [character(len=14) :: &
                                               "rusanov", "hll", "hllc", "roe", "godunov", &
                                               "steger_warming", "van_leer", "ausm_plus"]

contains

    !> Collects the tests of this suite.
    subroutine collect_numerical_flux(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

        testsuite = [ &
                    new_unittest("names and differentiability", test_names), &
                    new_unittest("consistency", test_consistency), &
                    new_unittest("mirror symmetry", test_mirror), &
                    new_unittest("upwinding in supersonic flow", test_supersonic), &
                    new_unittest("stationary contact", test_stationary_contact), &
                    new_unittest("Godunov flux of Sod's problem", test_godunov_sod), &
                    new_unittest("speeds of Einfeldt et al.", test_einfeldt_speeds), &
                    new_unittest("smooth Rusanov flux close to the exact one", test_smoothing), &
                    new_unittest("Jacobians against central differences", test_jacobians) &
                    ]
    end subroutine collect_numerical_flux

    !> The test states k and l as conservative states, if they have the same
    !> ratio of specific heats.
    subroutine state_pair(k, l, q_left, q_right, gamma, valid)
        integer, intent(in) :: k, l
        real(wp), intent(out) :: q_left(3), q_right(3), gamma
        logical, intent(out) :: valid

        real(wp) :: w_left(3), w_right(3), gamma_right

        call test_state(k, w_left, gamma)
        call test_state(l, w_right, gamma_right)
        valid = abs(gamma - gamma_right) <= 0.0_wp
        q_left = conservative_from_primitive(w_left, gamma)
        q_right = conservative_from_primitive(w_right, gamma)
    end subroutine state_pair

    !> The names of the input give the kinds, and only the Godunov flux is
    !> not differentiable.
    subroutine test_names(error)
        type(error_type), allocatable, intent(out) :: error

        integer :: i

        do i = 1, size(kinds)
            call check(error, flux_kind(trim(names(i))) == kinds(i) .and. &
                       (flux_is_differentiable(kinds(i)) .neqv. kinds(i) == flux_godunov), &
                       trim(names(i)))
            if (allocated(error)) return
        end do
        call check(error, flux_kind("hlle") == 0, "unknown flux")
    end subroutine test_names

    !> F(q, q) = F(q) for every flux, with and without smoothing.
    subroutine test_consistency(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), parameter :: smoothings(*) = [0.0_wp, 1.0e-3_wp]
        real(wp) :: w(3), q(3), gamma, exact(3)
        integer :: k, i, j

        do k = 1, n_test_states
            call test_state(k, w, gamma)
            q = conservative_from_primitive(w, gamma)
            exact = euler_flux(q, gamma)
            do i = 1, size(kinds)
                do j = 1, size(smoothings)
                    call check_close(error, &
                                     numerical_flux(q, q, gamma, &
                                                    flux_options_t(kinds(i), smoothings(j))), &
                                     exact, 1.0e-13_wp, 1.0e-13_wp*maxval(abs(exact)), &
                                     "F(q, q) of "//trim(names(i)))
                    if (allocated(error)) return
                end do
            end do
        end do
    end subroutine test_consistency

    !> With M = diag(1, -1, 1), the mirror image x -> -x of the flow,
    !> F(M q_R, M q_L) = -M F(q_L, q_R) for every flux.
    subroutine test_mirror(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), parameter :: mirror(3) = [1.0_wp, -1.0_wp, 1.0_wp]
        real(wp) :: q_left(3), q_right(3), gamma, f(3), scale
        type(flux_options_t) :: flux
        logical :: valid
        integer :: k, l, i

        do k = 1, n_test_states
            do l = 1, n_test_states
                call state_pair(k, l, q_left, q_right, gamma, valid)
                if (.not. valid) cycle
                scale = maxval(abs(euler_flux(q_left, gamma))) + &
                        maxval(abs(euler_flux(q_right, gamma)))
                do i = 1, size(kinds)
                    flux = flux_options_t(kinds(i), 1.0e-2_wp)
                    f = numerical_flux(q_left, q_right, gamma, flux)
                    call check_close(error, &
                                     numerical_flux(mirror*q_right, mirror*q_left, gamma, flux), &
                                     -mirror*f, 0.0_wp, 1.0e-12_wp*scale, &
                                     "mirrored flux of "//trim(names(i)))
                    if (allocated(error)) return
                end do
            end do
        end do
    end subroutine test_mirror

    !> When every wave moves to the right (left), the upwind fluxes are F(q_L)
    !> (F(q_R)); the Rusanov flux is not upwind.
    subroutine test_supersonic(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), parameter :: mirror(3) = [1.0_wp, -1.0_wp, 1.0_wp]
        real(wp) :: q_left(3), q_right(3), f(3)
        integer :: i

        q_left = conservative_from_primitive([1.0_wp, 3.0_wp, 1.0_wp], 1.4_wp)
        q_right = conservative_from_primitive([0.8_wp, 2.5_wp, 0.7_wp], 1.4_wp)
        do i = 2, size(kinds)
            f = euler_flux(q_left, 1.4_wp)
            call check_close(error, &
                             numerical_flux(q_left, q_right, 1.4_wp, flux_options_t(kinds(i))), &
                             f, 1.0e-13_wp, 1.0e-13_wp*maxval(abs(f)), &
                             "to the right, "//trim(names(i)))
            if (allocated(error)) return
            f = euler_flux(mirror*q_left, 1.4_wp)
            call check_close(error, &
                             numerical_flux(mirror*q_right, mirror*q_left, 1.4_wp, &
                                            flux_options_t(kinds(i))), &
                             f, 1.0e-13_wp, 1.0e-13_wp*maxval(abs(f)), &
                             "to the left, "//trim(names(i)))
            if (allocated(error)) return
        end do
    end subroutine test_supersonic

    !> A contact at rest between [1, 0, 1] and [0.2, 0, 1]: the Godunov, Roe,
    !> HLLC and AUSM+ fluxes give exactly [0, p, 0] with eps = 0, so the
    !> contact stays sharp; the others carry mass across it. With eps > 0 the
    !> Roe and HLLC fluxes carry the mass flux eps (rho_L - rho_R) / 2.
    subroutine test_stationary_contact(error)
        type(error_type), allocatable, intent(out) :: error

        integer, parameter :: smoothed(2) = [flux_roe, flux_hllc]
        real(wp) :: q_left(3), q_right(3), f(3)
        integer :: i

        q_left = conservative_from_primitive([1.0_wp, 0.0_wp, 1.0_wp], 1.4_wp)
        q_right = conservative_from_primitive([0.2_wp, 0.0_wp, 1.0_wp], 1.4_wp)
        do i = 1, size(kinds)
            f = numerical_flux(q_left, q_right, 1.4_wp, flux_options_t(kinds(i)))
            select case (kinds(i))
            case (flux_godunov, flux_roe, flux_hllc, flux_ausm_plus)
                call check_close(error, f, [0.0_wp, 1.0_wp, 0.0_wp], 0.0_wp, 1.0e-14_wp, &
                                 "exact contact, "//trim(names(i)))
            case default
                if (.not. abs(f(1)) > 1.0e-3_wp) &
                    call test_failed(error, "no mass flux across the contact, "// &
                                     trim(names(i)))
            end select
            if (allocated(error)) return
        end do
        ! The contact field of Roe and HLLC has the speed |0|_eps = eps.
        do i = 1, size(smoothed)
            f = numerical_flux(q_left, q_right, 1.4_wp, flux_options_t(smoothed(i), 1.0e-3_wp))
            call check_close(error, f, [0.5e-3_wp*0.8_wp, 1.0_wp, 0.0_wp], 1.0e-12_wp, &
                             1.0e-14_wp, "smoothed contact, "//trim(names(smoothed(i))))
            if (allocated(error)) return
        end do
    end subroutine test_stationary_contact

    !> At x/t = 0 the solution of Sod's problem is the star state on the left
    !> of the contact, so the Godunov flux is its physical flux.
    subroutine test_godunov_sod(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp) :: q_star(3), q_left(3), q_right(3)

        q_star = conservative_from_primitive([0.42631942817849544_wp, 0.92745262004895_wp, &
                                              0.30313017805064707_wp], 1.4_wp)
        q_left = conservative_from_primitive([1.0_wp, 0.0_wp, 1.0_wp], 1.4_wp)
        q_right = conservative_from_primitive([0.125_wp, 0.0_wp, 0.1_wp], 1.4_wp)
        call check_close(error, &
                         numerical_flux(q_left, q_right, 1.4_wp, flux_options_t(flux_godunov)), &
                         euler_flux(q_star, 1.4_wp), 1.0e-12_wp, 0.0_wp, "flux of the star state")
    end subroutine test_godunov_sod

    !> The speeds of Einfeldt et al. bound the eigenvalue u - a of the left
    !> state and u + a of the right one, up to the rounding of the smooth
    !> minimum and maximum with eps = 0. For Sod's problem S_L is u_L - a_L,
    !> the head of the rarefaction, and S_R is the average u~ + a~ of Roe,
    !> slower than the shock: the speeds bound the eigenvalues of the two
    !> states, not the waves of the solution.
    subroutine test_einfeldt_speeds(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp) :: q_left(3), q_right(3), gamma, s_left, s_right, lambda_left, lambda_right
        real(wp) :: noise
        logical :: valid
        integer :: k, l

        do k = 1, n_test_states
            do l = 1, n_test_states
                call state_pair(k, l, q_left, q_right, gamma, valid)
                if (.not. valid) cycle
                call einfeldt_speeds(q_left, q_right, gamma, 0.0_wp, s_left, s_right)
                lambda_left = q_left(2)/q_left(1) - &
                              sound_speed(q_left(1), pressure(q_left, gamma), gamma)
                lambda_right = q_right(2)/q_right(1) + &
                               sound_speed(q_right(1), pressure(q_right, gamma), gamma)
                noise = 4.0_wp*epsilon(1.0_wp)*(abs(lambda_left) + abs(lambda_right))
                if (s_left > lambda_left + noise .or. s_right < lambda_right - noise) then
                    call test_failed(error, "the speeds do not bound the eigenvalues")
                    return
                end if
            end do
        end do
        call einfeldt_speeds(conservative_from_primitive([1.0_wp, 0.0_wp, 1.0_wp], 1.4_wp), &
                             conservative_from_primitive([0.125_wp, 0.0_wp, 0.1_wp], 1.4_wp), &
                             1.4_wp, 0.0_wp, s_left, s_right)
        ! a_L = sqrt(1.4); u~ = 0 and H~ = (3.5 + 2.8 sqrt(0.125))/(1 + sqrt(0.125))
        call check_close(error, [s_left, s_right], [-sqrt(1.4_wp), &
                                                    sqrt(0.4_wp*(3.5_wp + 2.8_wp*sqrt(0.125_wp))/ &
                                                         (1.0_wp + sqrt(0.125_wp)))], &
                         1.0e-14_wp, 0.0_wp, "speeds of Sod's problem")
    end subroutine test_einfeldt_speeds

    !> The smooth speed of the Rusanov flux exceeds the exact one by at most
    !> 3 eps / 2, so |F_eps - F_0| <= (3 eps / 4) |q_R - q_L|, and the smooth
    !> flux is not less dissipative.
    subroutine test_smoothing(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), parameter :: eps = 1.0e-3_wp
        real(wp) :: q_left(3), q_right(3), gamma, difference(3), bound(3), noise
        logical :: valid
        integer :: k, l

        do k = 1, n_test_states
            do l = 1, n_test_states
                call state_pair(k, l, q_left, q_right, gamma, valid)
                if (.not. valid) cycle
                difference = rusanov_flux(q_left, q_right, gamma, eps) - &
                             rusanov_flux(q_left, q_right, gamma, 0.0_wp)
                bound = 0.75_wp*eps*abs(q_right - q_left)
                noise = 1.0e-14_wp*(maxval(abs(euler_flux(q_left, gamma))) + &
                                    maxval(abs(euler_flux(q_right, gamma))) + &
                                    100.0_wp*maxval(abs(q_right - q_left)))
                if (any(abs(difference) > bound + noise)) then
                    call test_failed(error, "the smooth flux differs by more than 3 eps / 4")
                    return
                end if
                if (any(difference*(q_right - q_left) > noise*abs(q_right - q_left))) then
                    call test_failed(error, "the smooth flux is less dissipative")
                    return
                end if
            end do
        end do
    end subroutine test_smoothing

    !> The analytic Jacobians of the Rusanov, HLL, Steger-Warming and van Leer
    !> fluxes agree with central differences for the pairs of test states,
    !> with eps = 0.01 (van Leer needs no smoothing).
    subroutine test_jacobians(error)
        type(error_type), allocatable, intent(out) :: error

        integer, parameter :: analytic(*) = [flux_rusanov, flux_hll, flux_steger_warming, &
                                             flux_van_leer]
        character(len=*), parameter :: analytic_names(*) = [character(len=14) :: &
                                                            "rusanov", "hll", &
                                                            "steger_warming", "van_leer"]
        type(flux_options_t) :: flux
        real(wp) :: q_left(3), q_right(3), gamma, d_left(3, 3), d_right(3, 3), scale
        real(wp) :: differences(3, 3), noise(3)
        character(len=:), allocatable :: label
        logical :: valid, available
        integer :: k, l, i, j

        do i = 1, size(kinds)
            if (has_analytic_jacobians(kinds(i)) .neqv. any(analytic == kinds(i))) then
                call test_failed(error, "wrong list of analytic Jacobians")
                return
            end if
        end do
        do k = 1, n_test_states
            do l = 1, n_test_states
                call state_pair(k, l, q_left, q_right, gamma, valid)
                if (.not. valid) cycle
                do i = 1, size(analytic)
                    flux = flux_options_t(analytic(i), 1.0e-2_wp)
                    call flux_jacobians(q_left, q_right, gamma, flux, d_left, d_right, available)
                    if (.not. available) then
                        call test_failed(error, "no Jacobians for "//trim(analytic_names(i)))
                        return
                    end if
                    scale = maxval(abs(d_left)) + maxval(abs(d_right))
                    label = " of "//trim(analytic_names(i))//" for the states "// &
                            achar(48 + k)//" and "//achar(48 + l)
                    call difference_jacobian(q_left, q_right, gamma, flux, .true., &
                                             differences, noise)
                    do j = 1, 3
                        call check_close(error, d_left(:, j), differences(:, j), 1.0e-6_wp, &
                                         1.0e-7_wp*scale + noise(j), &
                                         "dF/dq_L(:, "//achar(48 + j)//")"//label)
                        if (allocated(error)) return
                    end do
                    call difference_jacobian(q_left, q_right, gamma, flux, .false., &
                                             differences, noise)
                    do j = 1, 3
                        call check_close(error, d_right(:, j), differences(:, j), 1.0e-6_wp, &
                                         1.0e-7_wp*scale + noise(j), &
                                         "dF/dq_R(:, "//achar(48 + j)//")"//label)
                        if (allocated(error)) return
                    end do
                end do
            end do
        end do
    end subroutine test_jacobians

    !> Central differences of the flux with respect to the left state, or to
    !> the right one if `left` is false.
    !>
    !> The step of component j is 1e-6 times its scale in the varied state:
    !> rho, rho (|u| + a) and E. The flux is a sum of terms of size up to
    !> |F(q_L)| + |F(q_R)| + s (|q_L| + |q_R|), with s the largest speed
    !> |u| + a, so its rounding divided by the step, `noise(j)`, bounds the
    !> rounding error of column j.
    subroutine difference_jacobian(q_left, q_right, gamma, flux, left, jac, noise)
        real(wp), intent(in) :: q_left(3)           !! state on the left of the face
        real(wp), intent(in) :: q_right(3)          !! state on the right of the face
        real(wp), intent(in) :: gamma               !! ratio of specific heats
        type(flux_options_t), intent(in) :: flux    !! numerical flux
        logical, intent(in) :: left                 !! whether the left state varies
        real(wp), intent(out) :: jac(3, 3)          !! entry (i, j) is dF(i)/dq(j)
        real(wp), intent(out) :: noise(3)           !! rounding bound of each column

        real(wp) :: q(3), plus(3), minus(3), scales(3), h, speed, flux_scale
        integer :: j

        if (left) then
            q = q_left
        else
            q = q_right
        end if
        speed = max(abs(q_left(2)/q_left(1)) + &
                    sound_speed(q_left(1), pressure(q_left, gamma), gamma), &
                    abs(q_right(2)/q_right(1)) + &
                    sound_speed(q_right(1), pressure(q_right, gamma), gamma))
        flux_scale = maxval(abs(euler_flux(q_left, gamma))) + &
                     maxval(abs(euler_flux(q_right, gamma))) + &
                     speed*(maxval(abs(q_left)) + maxval(abs(q_right)))
        scales = [q(1), abs(q(2)) + q(1)*sound_speed(q(1), pressure(q, gamma), gamma), q(3)]
        do j = 1, 3
            h = 1.0e-6_wp*scales(j)
            plus = q
            minus = q
            plus(j) = q(j) + h
            minus(j) = q(j) - h
            if (left) then
                jac(:, j) = (numerical_flux(plus, q_right, gamma, flux) - &
                             numerical_flux(minus, q_right, gamma, flux))/(2.0_wp*h)
            else
                jac(:, j) = (numerical_flux(q_left, plus, gamma, flux) - &
                             numerical_flux(q_left, minus, gamma, flux))/(2.0_wp*h)
            end if
            noise(j) = 10.0_wp*epsilon(1.0_wp)*flux_scale/h
        end do
    end subroutine difference_jacobian

end module test_numerical_flux
