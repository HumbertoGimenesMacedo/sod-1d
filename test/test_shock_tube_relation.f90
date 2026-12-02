!> Tests for the shock-tube relations.
module test_shock_tube_relation
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use sod1d_kinds, only: wp
    use sod1d_exact_riemann, only: riemann_solution_t, solve_riemann
    use sod1d_shock_tube_relation, only: diaphragm_pressure_ratio, shock_mach_number, &
                                         maximum_shock_mach_number, &
                                         reflected_shock_mach_number, &
                                         reflected_pressure_ratio, relation_solved, &
                                         relation_ratio_below_one
    use testdrive, only: new_unittest, unittest_type, error_type, test_failed, check
    use test_utils, only: check_close
    implicit none(type, external)
    private

    public :: collect_shock_tube_relation

contains

    !> Collects the tests of this suite.
    subroutine collect_shock_tube_relation(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

        testsuite = [ &
                    new_unittest("no shock without a pressure jump", test_unit_ratio), &
                    new_unittest("Mach number inverts the pressure ratio", test_inverse), &
                    new_unittest("same gas, against the Riemann solver", test_same_gas), &
                    new_unittest("helium driving air, against the Riemann solver", &
                                 test_helium_air), &
                    new_unittest("largest Mach number", test_maximum), &
                    new_unittest("limits of the reflected shock", test_reflected_limits) &
                    ]
    end subroutine collect_shock_tube_relation

    !> p4 / p1 = 1 gives M_s = 1, and a ratio below 1 is refused.
    subroutine test_unit_ratio(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp) :: mach
        integer :: status

        call check_close(error, diaphragm_pressure_ratio(1.0_wp, 1.4_wp, 1.4_wp, 1.0_wp), &
                         1.0_wp, 1.0e-15_wp, 0.0_wp, "pressure ratio of a sonic wave")
        if (allocated(error)) return
        call shock_mach_number(1.0_wp, 1.4_wp, 1.4_wp, 1.0_wp, mach, status)
        call check(error, status, relation_solved)
        if (allocated(error)) return
        call check_close(error, mach, 1.0_wp, 1.0e-15_wp, 0.0_wp, "Mach number of p4/p1 = 1")
        if (allocated(error)) return
        call shock_mach_number(0.5_wp, 1.4_wp, 1.4_wp, 1.0_wp, mach, status)
        call check(error, status, relation_ratio_below_one)
    end subroutine test_unit_ratio

    !> shock_mach_number(diaphragm_pressure_ratio(M)) = M up to near the largest
    !> Mach number, for air driving air and for helium driving air.
    subroutine test_inverse(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp) :: mach, recovered, largest, a1_over_a4
        integer :: i, k, status

        do k = 1, 2
            a1_over_a4 = merge(1.0_wp, 0.34_wp, k == 1)
            largest = maximum_shock_mach_number(1.4_wp, merge(1.4_wp, 5.0_wp/3.0_wp, k == 1), &
                                                a1_over_a4)
            do i = 1, 40
                mach = 1.0_wp + (largest - 1.0_wp)*real(i, wp)/41.0_wp
                call shock_mach_number(diaphragm_pressure_ratio(mach, 1.4_wp, &
                                                                merge(1.4_wp, 5.0_wp/3.0_wp, &
                                                                      k == 1), a1_over_a4), &
                                       1.4_wp, merge(1.4_wp, 5.0_wp/3.0_wp, k == 1), &
                                       a1_over_a4, recovered, status)
                call check(error, status, relation_solved)
                if (allocated(error)) return
                call check_close(error, recovered, mach, 1.0e-12_wp, 0.0_wp, "inverse relation")
                if (allocated(error)) return
            end do
        end do
    end subroutine test_inverse

    !> Air at rest on both sides at the same temperature, with the pressure
    !> ratios 5 to 100 of the CC-299 cases: the Mach number of the shock of
    !> the Riemann problem, W / a1, satisfies the relation; its values are
    !> 1.40241, 1.60753, 1.82727, 2.13327 and 2.37105.
    subroutine test_same_gas(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), parameter :: ratios(5) = [5.0_wp, 10.0_wp, 20.0_wp, 50.0_wp, 100.0_wp]
        real(wp), parameter :: expected(5) = [1.402408_wp, 1.607525_wp, 1.827270_wp, &
                                              2.133266_wp, 2.371054_wp]
        type(riemann_solution_t) :: s
        real(wp) :: mach, from_relation
        integer :: k, status

        do k = 1, size(ratios)
            call solve_riemann([ratios(k), 0.0_wp, ratios(k)], [1.0_wp, 0.0_wp, 1.0_wp], &
                               1.4_wp, 1.4_wp, s, status)
            mach = s%right_head/sqrt(1.4_wp)
            call check_close(error, diaphragm_pressure_ratio(mach, 1.4_wp, 1.4_wp, 1.0_wp), &
                             ratios(k), 1.0e-12_wp, 0.0_wp, "pressure ratio of the shock")
            if (allocated(error)) return
            call shock_mach_number(ratios(k), 1.4_wp, 1.4_wp, 1.0_wp, from_relation, status)
            call check_close(error, from_relation, mach, 1.0e-12_wp, 0.0_wp, "Mach number")
            if (allocated(error)) return
            call check_close(error, mach, expected(k), 0.0_wp, 5.0e-7_wp, &
                             "Mach number of the CC-299 case")
            if (allocated(error)) return
        end do
    end subroutine test_same_gas

    !> Helium (gamma = 5/3) driving air: the relation, with the gammas and the
    !> speeds of sound of both gases, against the Riemann solver; for the same
    !> p4 / p1 = 10 the light driver gives a stronger shock than air at the
    !> temperature of the driven gas.
    subroutine test_helium_air(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), parameter :: g4 = 5.0_wp/3.0_wp
        real(wp), parameter :: driver(3) = [0.5_wp, 0.0_wp, 10.0_wp]
        type(riemann_solution_t) :: s
        real(wp) :: a1, a4, mach, from_relation
        integer :: status

        call solve_riemann(driver, [1.0_wp, 0.0_wp, 1.0_wp], g4, 1.4_wp, s, status)
        a1 = sqrt(1.4_wp)
        a4 = sqrt(g4*driver(3)/driver(1))
        mach = s%right_head/a1
        call check_close(error, diaphragm_pressure_ratio(mach, 1.4_wp, g4, a1/a4), 10.0_wp, &
                         1.0e-12_wp, 0.0_wp, "pressure ratio with a helium driver")
        if (allocated(error)) return
        call shock_mach_number(10.0_wp, 1.4_wp, g4, a1/a4, from_relation, status)
        call check_close(error, from_relation, mach, 1.0e-12_wp, 0.0_wp, &
                         "Mach number with a helium driver")
        if (allocated(error)) return
        if (mach <= 1.607525_wp) call test_failed(error, "helium does not drive a stronger shock")
    end subroutine test_helium_air

    !> For air driving air at the same temperature the largest Mach number is
    !> 3 + sqrt(10), where the pressure ratio becomes infinite: there the
    !> bracket of the relation vanishes up to rounding, so the computed ratio
    !> is infinite or enormous.
    subroutine test_maximum(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp) :: largest, ratio

        largest = maximum_shock_mach_number(1.4_wp, 1.4_wp, 1.0_wp)
        call check_close(error, largest, 3.0_wp + sqrt(10.0_wp), 1.0e-15_wp, 0.0_wp, &
                         "largest Mach number of air driving air")
        if (allocated(error)) return
        ratio = diaphragm_pressure_ratio(largest, 1.4_wp, 1.4_wp, 1.0_wp)
        if (ieee_is_finite(ratio)) then
            if (ratio < 1.0e50_wp) then
                call test_failed(error, "the pressure ratio must be unbounded at the limit")
                return
            end if
        end if
        if (ieee_is_finite(diaphragm_pressure_ratio(1.001_wp*largest, 1.4_wp, 1.4_wp, &
                                                    1.0_wp))) then
            call test_failed(error, "the pressure ratio must be infinite beyond the limit")
            return
        end if
        if (diaphragm_pressure_ratio(0.999_wp*largest, 1.4_wp, 1.4_wp, 1.0_wp) < 1.0e6_wp) &
            call test_failed(error, "the pressure ratio must grow without bound near the limit")
    end subroutine test_maximum

    !> Weak shocks: M_r tends to 1 and the pressure rise doubles at the wall,
    !> p5 - p1 = 2 (p2 - p1); strong shocks: p5 / p2 tends to
    !> (3 gamma - 1) / (gamma - 1) = 8 for gamma = 1.4.
    subroutine test_reflected_limits(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), parameter :: small = 1.0e-6_wp
        real(wp) :: p21

        call check_close(error, reflected_shock_mach_number(1.0_wp + small, 1.4_wp), &
                         1.0_wp, 0.0_wp, 4.0_wp*small, "reflected Mach number of a weak shock")
        if (allocated(error)) return
        p21 = 1.0_wp + small
        call check_close(error, (p21*reflected_pressure_ratio(p21, 1.4_wp) - 1.0_wp)/ &
                         (p21 - 1.0_wp), 2.0_wp, 1.0e-5_wp, 0.0_wp, &
                         "pressure rise at the wall for a weak shock")
        if (allocated(error)) return
        call check_close(error, reflected_pressure_ratio(1.0e12_wp, 1.4_wp), 8.0_wp, &
                         1.0e-10_wp, 0.0_wp, "pressure ratio of a strong reflected shock")
    end subroutine test_reflected_limits

end module test_shock_tube_relation
