!> Tests for the diagnostics.
module test_diagnostics
    use sod1d_kinds, only: wp
    use sod1d_eos_ideal_gas, only: conservative_from_primitive
    use sod1d_diagnostics, only: totals, error_norms, minimum_density_pressure
    use testdrive, only: new_unittest, unittest_type, error_type
    use test_utils, only: check_close
    implicit none(type, external)
    private

    public :: collect_diagnostics

contains

    !> Collects the tests of this suite.
    subroutine collect_diagnostics(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

        testsuite = [ &
                    new_unittest("totals weighted by the widths", test_totals), &
                    new_unittest("error norms weighted by the widths", test_error_norms), &
                    new_unittest("smallest density and pressure", test_minima) &
                    ]
    end subroutine collect_diagnostics

    !> sum_j dx_j q_j for each variable.
    subroutine test_totals(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp) :: q(2, 3)

        q = reshape([1.0_wp, -2.0_wp, 3.0_wp, 4.0_wp, 0.5_wp, 8.0_wp], [2, 3])
        call check_close(error, totals(q, [0.5_wp, 0.25_wp, 0.25_wp]), &
                         [0.5_wp + 0.75_wp + 0.125_wp, -1.0_wp + 1.0_wp + 2.0_wp], &
                         0.0_wp, 0.0_wp, "totals")
    end subroutine test_totals

    !> Errors [1, -2, 3] in cells of widths [0.5, 0.25, 0.25]: L1 = 1.75,
    !> L2 = sqrt(3.75), L-infinity = 3; a second variable with no error.
    subroutine test_error_norms(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp) :: w(2, 3), w_exact(2, 3), norms(3, 2)

        w_exact = reshape([1.0_wp, 7.0_wp, 2.0_wp, 7.0_wp, 3.0_wp, 7.0_wp], [2, 3])
        w = w_exact
        w(1, :) = w(1, :) + [1.0_wp, -2.0_wp, 3.0_wp]
        norms = error_norms(w, w_exact, [0.5_wp, 0.25_wp, 0.25_wp])
        call check_close(error, norms(:, 1), [1.75_wp, sqrt(3.75_wp), 3.0_wp], 1.0e-15_wp, &
                         0.0_wp, "norms of the first variable")
        if (allocated(error)) return
        call check_close(error, norms(:, 2), [0.0_wp, 0.0_wp, 0.0_wp], 0.0_wp, 0.0_wp, &
                         "norms of the second variable")
    end subroutine test_error_norms

    !> The smallest density and the smallest pressure, which may come from
    !> different cells.
    subroutine test_minima(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp) :: q(3, 3)

        q(:, 1) = conservative_from_primitive([0.2_wp, 1.0_wp, 5.0_wp], 1.4_wp)
        q(:, 2) = conservative_from_primitive([3.0_wp, -1.0_wp, 0.01_wp], 1.4_wp)
        q(:, 3) = conservative_from_primitive([1.0_wp, 0.0_wp, 1.0_wp], 1.4_wp)
        call check_close(error, minimum_density_pressure(q, 1.4_wp), [0.2_wp, 0.01_wp], &
                         1.0e-13_wp, 0.0_wp, "minima")
    end subroutine test_minima

end module test_diagnostics
