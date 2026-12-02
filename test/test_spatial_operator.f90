!> Tests for the spatial operator and the time-step control.
module test_spatial_operator
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
    use sod1d_kinds, only: wp
    use sod1d_eos_ideal_gas, only: conservative_from_primitive, sound_speed
    use sod1d_mesh, only: mesh_t, build_mesh, spacing_uniform, spacing_sine
    use sod1d_state, only: new_state
    use sod1d_boundary, only: apply_boundary, boundary_transmissive, boundary_periodic, &
                              boundary_reflective
    use sod1d_numerical_flux, only: rusanov_flux, flux_options_t, flux_rusanov
    use sod1d_spatial_operator, only: spatial_residual
    use sod1d_time_step_control, only: largest_rate, next_step, admissible, landing_tolerance
    use testdrive, only: new_unittest, unittest_type, error_type, check, test_failed
    use test_utils, only: check_close, n_test_states, test_state
    implicit none(type, external)
    private

    public :: collect_spatial_operator

    real(wp), parameter :: gamma = 1.4_wp
    real(wp), parameter :: no_state(3) = [0.0_wp, 0.0_wp, 0.0_wp]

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
    !> zero exactly, on uniform and sine meshes.
    subroutine test_free_stream(error)
        type(error_type), allocatable, intent(out) :: error

        integer, parameter :: kinds(2) = [boundary_transmissive, boundary_periodic]
        type(mesh_t) :: mesh
        real(wp), allocatable :: q(:, :)
        real(wp) :: residual(3, 16), end_fluxes(3, 2), state(3)
        integer :: spacing, k

        state = conservative_from_primitive([1.3_wp, -0.7_wp, 2.1_wp], gamma)
        do spacing = spacing_uniform, spacing_sine
            call build_mesh(0.0_wp, 1.0_wp, 16, spacing, &
                            merge(0.0_wp, 0.7_wp, spacing == spacing_uniform), mesh)
            do k = 1, size(kinds)
                call new_state(spread(state, 2, 16), 1, q)
                call apply_boundary(q, 16, 1, kinds(k), kinds(k), no_state, no_state)
                call spatial_residual(q, 16, 1, mesh%widths, gamma, &
                                      flux_options_t(flux_rusanov, 1.0e-3_wp), residual, end_fluxes)
                call check_close(error, residual, spread(no_state, 2, 16), 0.0_wp, 0.0_wp, &
                                 "residual")
                if (allocated(error)) return
            end do
        end do
    end subroutine test_free_stream

    !> sum_j dx_j L_j = F(x_min) - F(x_max) for any states, and the end fluxes
    !> are the numerical fluxes through the two ends.
    subroutine test_conservation(error)
        type(error_type), allocatable, intent(out) :: error

        integer, parameter :: n = 20
        type(mesh_t) :: mesh
        real(wp), allocatable :: q(:, :)
        real(wp) :: cells(3, n), residual(3, n), end_fluxes(3, 2), w(3), g, total(3)
        real(wp) :: scale(3)
        integer :: j

        do j = 1, n
            call test_state(1 + mod(j, n_test_states), w, g)
            cells(:, j) = conservative_from_primitive(w, gamma)
        end do
        call build_mesh(-1.0_wp, 2.0_wp, n, spacing_sine, 0.5_wp, mesh)
        call new_state(cells, 1, q)
        call apply_boundary(q, n, 1, boundary_reflective, boundary_transmissive, no_state, &
                            no_state)
        call spatial_residual(q, n, 1, mesh%widths, gamma, flux_options_t(), residual, end_fluxes)
        call check_close(error, end_fluxes(:, 1), rusanov_flux(q(:, 0), q(:, 1), gamma, &
                                                               0.0_wp), &
                         0.0_wp, 0.0_wp, "flux at x_min")
        if (allocated(error)) return
        call check_close(error, end_fluxes(:, 2), rusanov_flux(q(:, n), q(:, n + 1), gamma, &
                                                               0.0_wp), &
                         0.0_wp, 0.0_wp, "flux at x_max")
        if (allocated(error)) return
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
    end subroutine test_conservation

    !> With constant reconstruction, a single jump between cells 3 and 4 of a
    !> uniform flow changes only cells 3 and 4.
    subroutine test_locality(error)
        type(error_type), allocatable, intent(out) :: error

        type(mesh_t) :: mesh
        real(wp), allocatable :: q(:, :)
        real(wp) :: cells(3, 6), residual(3, 6), end_fluxes(3, 2)

        cells(:, 1:3) = spread(conservative_from_primitive([1.0_wp, 0.0_wp, 1.0_wp], gamma), &
                               2, 3)
        cells(:, 4:6) = spread(conservative_from_primitive([0.125_wp, 0.0_wp, 0.1_wp], gamma), &
                               2, 3)
        call build_mesh(0.0_wp, 1.0_wp, 6, spacing_uniform, 0.0_wp, mesh)
        call new_state(cells, 1, q)
        call apply_boundary(q, 6, 1, boundary_transmissive, boundary_transmissive, no_state, &
                            no_state)
        call spatial_residual(q, 6, 1, mesh%widths, gamma, flux_options_t(), residual, end_fluxes)
        call check_close(error, residual(:, [1, 2, 5, 6]), spread(no_state, 2, 4), 0.0_wp, &
                         0.0_wp, "cells away from the jump")
        if (allocated(error)) return
        if (all(abs(residual(:, 3)) <= 0.0_wp) .or. all(abs(residual(:, 4)) <= 0.0_wp)) &
            call test_failed(error, "the cells next to the jump do not change")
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
