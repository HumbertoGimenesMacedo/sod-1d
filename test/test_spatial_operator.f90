!> Tests for the spatial operator and the time-step control.
module test_spatial_operator
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
    use sod1d_kinds, only: wp
    use sod1d_eos_ideal_gas, only: conservative_from_primitive, sound_speed
    use sod1d_mesh, only: mesh_t, build_mesh, spacing_uniform, spacing_sine
    use sod1d_state, only: new_state
    use sod1d_boundary, only: apply_boundary, ghost_widths, boundary_transmissive, &
                              boundary_periodic, boundary_reflective
    use sod1d_numerical_flux, only: flux_options_t, flux_rusanov, flux_hllc, numerical_flux
    use sod1d_reconstruction, only: reconstruction_options_t, reconstruction_muscl, &
                                    muscl => reconstruction_muscl, &
                                    conservative => variables_conservative, &
                                    primitive => variables_primitive, &
                                    characteristic => variables_characteristic
    use sod1d_limiters, only: limiter_minmod, limiter_van_albada
    use sod1d_spatial_operator, only: scheme_options_t, spatial_residual
    use sod1d_time_step_control, only: largest_rate, next_step, admissible, landing_tolerance
    use testdrive, only: new_unittest, unittest_type, error_type, check, test_failed
    use test_utils, only: check_close, n_test_states, test_state
    implicit none(type, external)
    private

    public :: collect_spatial_operator

    real(wp), parameter :: gamma = 1.4_wp
    real(wp), parameter :: no_state(3) = [0.0_wp, 0.0_wp, 0.0_wp]

    !> Constant reconstruction and MUSCL in the three sets of variables, the
    !> last two with and without the positivity limiter.
    type(reconstruction_options_t), parameter :: reconstructions(6) = [ &
                                                 reconstruction_options_t(), &
                                                 reconstruction_options_t(muscl, primitive), &
                                                 reconstruction_options_t(muscl, conservative, &
                                                                          limiter_minmod), &
                                                 reconstruction_options_t(muscl, characteristic), &
                                                 reconstruction_options_t(muscl, primitive, &
                                                                          limiter_van_albada, &
                                                                          .false.), &
                                                 reconstruction_options_t(muscl, characteristic, &
                                                                          limiter_minmod, .false.)]

contains

    !> Collects the tests of this suite.
    subroutine collect_spatial_operator(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

        testsuite = [ &
                    new_unittest("uniform flow has zero residual", test_free_stream), &
                    new_unittest("discrete conservation", test_conservation), &
                    new_unittest("a jump changes only its neighbours", test_locality), &
                    new_unittest("largest signal rate", test_largest_rate), &
                    new_unittest("landing on the output times", test_landing), &
                    new_unittest("admissible states", test_admissible) &
                    ]
    end subroutine collect_spatial_operator

    !> A uniform state gives the same flux at every face, so its residual is
    !> zero exactly, on uniform and sine meshes, with every reconstruction.
    subroutine test_free_stream(error)
        type(error_type), allocatable, intent(out) :: error

        integer, parameter :: kinds(2) = [boundary_transmissive, boundary_periodic]
        type(mesh_t) :: mesh
        type(scheme_options_t) :: scheme
        real(wp), allocatable :: q(:, :)
        real(wp) :: residual(3, 16), end_fluxes(3, 2), state(3)
        integer :: spacing, k, r, g
        logical :: positive

        state = conservative_from_primitive([1.3_wp, -0.7_wp, 2.1_wp], gamma)
        do spacing = spacing_uniform, spacing_sine
            call build_mesh(0.0_wp, 1.0_wp, 16, spacing, &
                            merge(0.0_wp, 0.7_wp, spacing == spacing_uniform), mesh)
            do k = 1, size(kinds)
                do r = 1, size(reconstructions)
                    g = merge(2, 1, reconstructions(r)%kind == reconstruction_muscl)
                    scheme = scheme_options_t(flux_options_t(flux_rusanov, 1.0e-3_wp), &
                                              reconstructions(r))
                    call new_state(spread(state, 2, 16), g, q)
                    call apply_boundary(q, 16, g, kinds(k), kinds(k), no_state, no_state)
                    call spatial_residual(q, 16, g, ghost_widths(mesh%widths, g, kinds(k), &
                                                                 kinds(k)), &
                                          gamma, scheme, residual, end_fluxes, positive)
                    call check(error, positive, "face states not positive")
                    if (allocated(error)) return
                    call check_close(error, residual, spread(no_state, 2, 16), 0.0_wp, 0.0_wp, &
                                     "residual")
                    if (allocated(error)) return
                end do
            end do
        end do
    end subroutine test_free_stream

    !> sum_j dx_j L_j = F(x_min) - F(x_max) for any states and every
    !> reconstruction with positive face states, and with constant
    !> reconstruction the end fluxes are the numerical fluxes of the end cells
    !> and their ghost cells. Without the positivity limiter, MUSCL in
    !> primitive variables gives these states (vacuum next to strong shocks)
    !> faces of negative pressure, which the operator reports, with zero
    !> residual and end fluxes.
    subroutine test_conservation(error)
        type(error_type), allocatable, intent(out) :: error

        integer, parameter :: n = 20
        type(mesh_t) :: mesh
        real(wp), allocatable :: q(:, :)
        real(wp) :: cells(3, n), residual(3, n), end_fluxes(3, 2), w(3), g_ratio, total(3)
        real(wp) :: scale(3)
        integer :: j, r, g
        logical :: positive

        do j = 1, n
            call test_state(1 + mod(j, n_test_states), w, g_ratio)
            cells(:, j) = conservative_from_primitive(w, gamma)
        end do
        call build_mesh(-1.0_wp, 2.0_wp, n, spacing_sine, 0.5_wp, mesh)
        do r = 1, size(reconstructions)
            g = merge(2, 1, reconstructions(r)%kind == reconstruction_muscl)
            call new_state(cells, g, q)
            call apply_boundary(q, n, g, boundary_reflective, boundary_transmissive, no_state, &
                                no_state)
            call spatial_residual(q, n, g, ghost_widths(mesh%widths, g, boundary_reflective, &
                                                        boundary_transmissive), &
                                  gamma, scheme_options_t(flux_options_t(flux_hllc), &
                                                          reconstructions(r)), &
                                  residual, end_fluxes, positive)
            ! The positivity limiter keeps the faces positive, and MUSCL in
            ! primitive variables without it does not; in characteristic
            ! variables with the minmod limiter (the last) they happen to be.
            if (r <= 5) then
                call check(error, positive .eqv. r <= 4, "positivity of the face states")
                if (allocated(error)) return
            end if
            if (.not. positive) then
                call check_close(error, [residual(:, 1), end_fluxes(:, 1)], &
                                 [no_state, no_state], 0.0_wp, 0.0_wp, "nothing computed")
                if (allocated(error)) return
                cycle
            end if
            if (r == 1) then
                call check_close(error, end_fluxes(:, 1), &
                                 numerical_hllc(q(:, 0), q(:, 1)), 0.0_wp, 0.0_wp, &
                                 "flux at x_min")
                if (allocated(error)) return
                call check_close(error, end_fluxes(:, 2), &
                                 numerical_hllc(q(:, n), q(:, n + 1)), 0.0_wp, 0.0_wp, &
                                 "flux at x_max")
                if (allocated(error)) return
            end if
            total = 0.0_wp
            scale = 0.0_wp
            do j = 1, n
                total = total + mesh%widths(j)*residual(:, j)
                scale = scale + mesh%widths(j)*abs(residual(:, j))
            end do
            ! The sum cancels terms of the size of the fluxes: its rounding errors
            ! are of the order of eps sum_j dx_j |L_j|.
            call check_close(error, total, end_fluxes(:, 1) - end_fluxes(:, 2), 0.0_wp, &
                             1.0e-14_wp*maxval(scale), "sum of dx L")
            if (allocated(error)) return
        end do
    end subroutine test_conservation

    !> The HLLC flux, through the dispatcher.
    function numerical_hllc(q_left, q_right) result(f)
        real(wp), intent(in) :: q_left(3), q_right(3)
        real(wp) :: f(3)

        f = numerical_flux(q_left, q_right, gamma, flux_options_t(flux_hllc))
    end function numerical_hllc

    !> A single jump between cells 4 and 5 of a uniform flow changes only the
    !> cells within the stencil: cells 4 and 5 with constant reconstruction,
    !> cells 3 to 6 with MUSCL, whose slopes reach one cell further.
    subroutine test_locality(error)
        type(error_type), allocatable, intent(out) :: error

        integer, parameter :: n = 8
        type(mesh_t) :: mesh
        real(wp), allocatable :: q(:, :)
        real(wp) :: cells(3, n), residual(3, n), end_fluxes(3, 2)
        integer :: r, g, j, reach
        logical :: positive

        cells(:, 1:4) = spread(conservative_from_primitive([1.0_wp, 0.0_wp, 1.0_wp], gamma), &
                               2, 4)
        cells(:, 5:8) = spread(conservative_from_primitive([0.125_wp, 0.0_wp, 0.1_wp], gamma), &
                               2, 4)
        call build_mesh(0.0_wp, 1.0_wp, n, spacing_uniform, 0.0_wp, mesh)
        do r = 1, size(reconstructions)
            g = merge(2, 1, reconstructions(r)%kind == reconstruction_muscl)
            reach = g - 1
            call new_state(cells, g, q)
            call apply_boundary(q, n, g, boundary_transmissive, boundary_transmissive, &
                                no_state, no_state)
            call spatial_residual(q, n, g, ghost_widths(mesh%widths, g, boundary_transmissive, &
                                                        boundary_transmissive), &
                                  gamma, scheme_options_t(flux_options_t(), reconstructions(r)), &
                                  residual, end_fluxes, positive)
            call check(error, positive, "face states not positive")
            if (allocated(error)) return
            do j = 1, n
                if (j >= 4 - reach .and. j <= 5 + reach) then
                    if (j == 4 .or. j == 5) then
                        if (all(abs(residual(:, j)) <= 0.0_wp)) then
                            call test_failed(error, "the cells next to the jump do not change")
                            return
                        end if
                    end if
                else if (any(abs(residual(:, j)) > 0.0_wp)) then
                    call test_failed(error, "a cell away from the jump changes")
                    return
                end if
            end do
        end do
    end subroutine test_locality

    !> max_j (|u_j| + a_j) / dx_j, with the velocity of either sign.
    subroutine test_largest_rate(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp) :: q(3, 3), expected

        q(:, 1) = conservative_from_primitive([1.0_wp, 0.5_wp, 1.0_wp], gamma)
        q(:, 2) = conservative_from_primitive([0.5_wp, -3.0_wp, 0.2_wp], gamma)
        q(:, 3) = conservative_from_primitive([2.0_wp, 0.0_wp, 4.0_wp], gamma)
        expected = max((0.5_wp + sound_speed(1.0_wp, 1.0_wp, gamma))/0.1_wp, &
                       (3.0_wp + sound_speed(0.5_wp, 0.2_wp, gamma))/0.3_wp, &
                       sound_speed(2.0_wp, 4.0_wp, gamma)/0.05_wp)
        call check_close(error, largest_rate(q, [0.1_wp, 0.3_wp, 0.05_wp], gamma), expected, &
                         1.0e-14_wp, 0.0_wp, "rate")
    end subroutine test_largest_rate

    !> A step lands on the output time when the time left is at most
    !> dt (1 + landing_tolerance), and is dt otherwise.
    subroutine test_landing(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp) :: step
        logical :: lands

        call next_step(0.1_wp, 0.05_wp, 0.12_wp, step, lands)
        call check(error, lands, "short step to the target")
        if (allocated(error)) return
        call check_close(error, step, 0.12_wp - 0.1_wp, 0.0_wp, 0.0_wp, "short step")
        if (allocated(error)) return

        call next_step(0.0_wp, 0.05_wp, 0.2_wp, step, lands)
        if (lands) call test_failed(error, "the full step before the target lands")
        if (allocated(error)) return
        call check_close(error, step, 0.05_wp, 0.0_wp, 0.0_wp, "full step")
        if (allocated(error)) return

        ! The time left exceeds dt by less than the tolerance: one step lands.
        call next_step(0.0_wp, 1.0_wp, 1.0_wp + 0.5_wp*landing_tolerance, step, lands)
        call check(error, lands, "stretched step to the target")
        if (allocated(error)) return

        call next_step(0.0_wp, 1.0_wp, 1.0_wp + 2.0_wp*landing_tolerance, step, lands)
        if (lands) call test_failed(error, "the step is stretched beyond the tolerance")
    end subroutine test_landing

    !> Positive density and pressure are admissible; zero or negative values,
    !> NaN and infinities are not, and are detected without exceptions.
    subroutine test_admissible(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp) :: q(3, 2), w(3), g
        integer :: k

        do k = 1, n_test_states
            call test_state(k, w, g)
            q(:, 1) = conservative_from_primitive(w, g)
            q(:, 2) = q(:, 1)
            if (.not. admissible(q, g)) then
                call test_failed(error, "an admissible state is rejected")
                return
            end if
        end do

        q(:, 1) = conservative_from_primitive([1.0_wp, 0.0_wp, 1.0_wp], gamma)
        q(:, 2) = [-1.0e-3_wp, 0.0_wp, 1.0_wp]
        if (admissible(q, gamma)) call test_failed(error, "negative density accepted")
        if (allocated(error)) return
        q(:, 2) = [1.0_wp, 2.0_wp, 1.0_wp]
        if (admissible(q, gamma)) call test_failed(error, "negative pressure accepted")
        if (allocated(error)) return
        q(:, 2) = [1.0_wp, 0.0_wp, ieee_value(1.0_wp, ieee_quiet_nan)]
        if (admissible(q, gamma)) call test_failed(error, "NaN accepted")
        if (allocated(error)) return
        q(:, 2) = [ieee_value(1.0_wp, ieee_positive_inf), 0.0_wp, 1.0_wp]
        if (admissible(q, gamma)) call test_failed(error, "infinity accepted")
    end subroutine test_admissible

end module test_spatial_operator
