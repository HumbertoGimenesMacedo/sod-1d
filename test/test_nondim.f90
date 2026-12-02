!> Tests for the reference scales of the dimensionless variables.
module test_nondim
    use sod1d_kinds, only: wp
    use sod1d_nondim, only: reference_scales_t, velocity_scale, time_scale, &
                            primitive_to_dimensionless, primitive_from_dimensionless, &
                            conservative_to_dimensionless, conservative_from_dimensionless
    use sod1d_eos_ideal_gas, only: conservative_from_primitive
    use testdrive, only: new_unittest, unittest_type, error_type
    use test_utils, only: check_close
    implicit none(type, external)
    private

    public :: collect_nondim

    !> Relative tolerance of the identities that hold up to rounding.
    real(wp), parameter :: rtol = 1.0e-14_wp

    !> Scales of the CC-299 cases: tube length, density of the atmosphere and
    !> gamma times its pressure.
    type(reference_scales_t), parameter :: cc299 = reference_scales_t(2000.0_wp, 1.225_wp, &
                                                                      141855.0_wp)

    !> Left state of the CC-299 case with pressure ratio 10, in SI units.
    real(wp), parameter :: w_left(3) = [12.25_wp, 0.0_wp, 1013250.0_wp]

contains

    !> Collects the tests of this suite.
    subroutine collect_nondim(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

        testsuite = [ &
                    new_unittest("default scales leave the variables unchanged", &
                                 test_default_scales), &
                    new_unittest("velocity and time scales", test_derived_scales), &
                    new_unittest("conversions are inverse of each other", test_round_trips), &
                    new_unittest("scaling commutes with the equation of state", &
                                 test_commutes_with_eos) &
                    ]
    end subroutine collect_nondim

    !> With the default scales the conversions are the identity.
    subroutine test_default_scales(error)
        type(error_type), allocatable, intent(out) :: error

        type(reference_scales_t) :: unit_scales
        real(wp), parameter :: w(3) = [0.125_wp, -0.5_wp, 0.1_wp]

        call check_close(error, primitive_to_dimensionless(w, unit_scales), w, 0.0_wp, &
                         0.0_wp, "primitive state with the default scales")
        if (allocated(error)) return
        call check_close(error, conservative_to_dimensionless(w, unit_scales), w, 0.0_wp, &
                         0.0_wp, "conservative state with the default scales")
        if (allocated(error)) return
        call check_close(error, [velocity_scale(unit_scales), time_scale(unit_scales)], &
                         [1.0_wp, 1.0_wp], 0.0_wp, 0.0_wp, "default velocity and time scales")
    end subroutine test_default_scales

    !> u_ref = sqrt(p_ref / rho_ref), the speed of sound of the atmosphere for the
    !> CC-299 scales, and t_ref = L / u_ref.
    subroutine test_derived_scales(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp) :: u_ref

        u_ref = sqrt(1.4_wp*101325.0_wp/1.225_wp)
        call check_close(error, velocity_scale(cc299), u_ref, rtol, 0.0_wp, "velocity scale")
        if (allocated(error)) return
        call check_close(error, time_scale(cc299), 2000.0_wp/u_ref, rtol, 0.0_wp, "time scale")
    end subroutine test_derived_scales

    !> Converting to dimensionless variables and back recovers the state.
    subroutine test_round_trips(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp) :: q(3)

        call check_close(error, primitive_from_dimensionless( &
                         primitive_to_dimensionless(w_left, cc299), cc299), w_left, rtol, &
                         0.0_wp, "primitive state")
        if (allocated(error)) return

        q = conservative_from_primitive(w_left + [0.0_wp, 30.0_wp, 0.0_wp], 1.4_wp)
        call check_close(error, conservative_from_dimensionless( &
                         conservative_to_dimensionless(q, cc299), cc299), q, rtol, 0.0_wp, &
                         "conservative state")
    end subroutine test_round_trips

    !> The conservative state of the dimensionless primitive state is the
    !> dimensionless conservative state: the ideal-gas law keeps its form.
    subroutine test_commutes_with_eos(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp) :: w(3)

        w = w_left + [0.0_wp, 30.0_wp, 0.0_wp]
        call check_close(error, &
                         conservative_from_primitive(primitive_to_dimensionless(w, cc299), &
                                                     1.4_wp), &
                         conservative_to_dimensionless(conservative_from_primitive(w, 1.4_wp), &
                                                       cc299), rtol, 0.0_wp, &
                         "scaling and the conversion to conservative variables")
    end subroutine test_commutes_with_eos

end module test_nondim
