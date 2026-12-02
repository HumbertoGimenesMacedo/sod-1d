!> Tests for the ideal-gas equation of state.
module test_eos_ideal_gas
    use sod1d_kinds, only: wp
    use sod1d_eos_ideal_gas, only: pressure, primitive_from_conservative, &
                                   conservative_from_primitive, primitive_jacobian, &
                                   conservative_jacobian, sound_speed, total_enthalpy
    use testdrive, only: new_unittest, unittest_type, error_type
    use test_utils, only: check_close, central_difference_jacobian, n_test_states, test_state
    implicit none(type, external)
    private

    public :: collect_eos_ideal_gas

    !> Relative tolerance of the identities that hold up to rounding.
    real(wp), parameter :: rtol = 1.0e-13_wp

    !> Tolerance of the comparisons with central differences, relative to the
    !> largest entry of the Jacobian.
    real(wp), parameter :: fd_tol = 1.0e-7_wp

    !> Identity matrix of order 3.
    real(wp), parameter :: identity(3, 3) = reshape([1.0_wp, 0.0_wp, 0.0_wp, &
                                                     0.0_wp, 1.0_wp, 0.0_wp, &
                                                     0.0_wp, 0.0_wp, 1.0_wp], [3, 3])

contains

    !> Collects the tests of this suite.
    subroutine collect_eos_ideal_gas(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

        testsuite = [ &
                    new_unittest("conversions are inverse of each other", test_round_trip), &
                    new_unittest("known conservative state", test_known_state), &
                    new_unittest("primitive Jacobian against central differences", &
                                 test_primitive_jacobian), &
                    new_unittest("conservative Jacobian against central differences", &
                                 test_conservative_jacobian), &
                    new_unittest("Jacobians are inverse of each other", &
                                 test_jacobians_inverse), &
                    new_unittest("speed of sound and total enthalpy", test_sound_enthalpy) &
                    ]
    end subroutine collect_eos_ideal_gas

    !> P(P^(-1)(w)) = w and P^(-1)(P(q)) = q on every test state.
    subroutine test_round_trip(error)
        type(error_type), allocatable, intent(out) :: error

        integer :: k
        real(wp) :: w(3), q(3), gamma

        do k = 1, n_test_states
            call test_state(k, w, gamma)
            q = conservative_from_primitive(w, gamma)

            call check_close(error, primitive_from_conservative(q, gamma), w, rtol, 0.0_wp, &
                             "primitive state recovered from the conservative one")
            if (allocated(error)) return

            call check_close(error, conservative_from_primitive( &
                             primitive_from_conservative(q, gamma), gamma), q, rtol, 0.0_wp, &
                             "conservative state recovered from the primitive one")
            if (allocated(error)) return
        end do
    end subroutine test_round_trip

    !> w = [1, 2, 3] with gamma = 1.4 gives q = [1, 2, 9.5] and p = 3.
    subroutine test_known_state(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp) :: q(3)

        q = conservative_from_primitive([1.0_wp, 2.0_wp, 3.0_wp], 1.4_wp)
        call check_close(error, q, [1.0_wp, 2.0_wp, 9.5_wp], rtol, 0.0_wp, &
                         "conservative state of w = [1, 2, 3]")
        if (allocated(error)) return

        call check_close(error, pressure(q, 1.4_wp), 3.0_wp, rtol, 0.0_wp, &
                         "pressure of q = [1, 2, 9.5]")
    end subroutine test_known_state

    !> dw/dq agrees with central differences of P on every test state.
    subroutine test_primitive_jacobian(error)
        type(error_type), allocatable, intent(out) :: error

        integer :: k
        real(wp) :: w(3), q(3), gamma, jac(3, 3)

        do k = 1, n_test_states
            call test_state(k, w, gamma)
            q = conservative_from_primitive(w, gamma)
            jac = primitive_jacobian(q, gamma)
            call check_close(error, jac, &
                             central_difference_jacobian(primitive_from_conservative, q, gamma), &
                             0.0_wp, fd_tol*max(1.0_wp, maxval(abs(jac))), &
                             "primitive Jacobian")
            if (allocated(error)) return
        end do
    end subroutine test_primitive_jacobian

    !> dq/dw agrees with central differences of P^(-1) on every test state.
    subroutine test_conservative_jacobian(error)
        type(error_type), allocatable, intent(out) :: error

        integer :: k
        real(wp) :: w(3), gamma, jac(3, 3)

        do k = 1, n_test_states
            call test_state(k, w, gamma)
            jac = conservative_jacobian(w, gamma)
            call check_close(error, jac, &
                             central_difference_jacobian(conservative_from_primitive, w, gamma), &
                             0.0_wp, fd_tol*max(1.0_wp, maxval(abs(jac))), &
                             "conservative Jacobian")
            if (allocated(error)) return
        end do
    end subroutine test_conservative_jacobian

    !> (dw/dq) (dq/dw) = I and (dq/dw) (dw/dq) = I on every test state.
    subroutine test_jacobians_inverse(error)
        type(error_type), allocatable, intent(out) :: error

        integer :: k
        real(wp) :: w(3), q(3), gamma, dw_dq(3, 3), dq_dw(3, 3), scale

        do k = 1, n_test_states
            call test_state(k, w, gamma)
            q = conservative_from_primitive(w, gamma)
            dw_dq = primitive_jacobian(q, gamma)
            dq_dw = conservative_jacobian(w, gamma)
            scale = maxval(abs(dw_dq))*maxval(abs(dq_dw))

            call check_close(error, matmul(dw_dq, dq_dw), identity, 0.0_wp, rtol*scale, &
                             "(dw/dq) (dq/dw) differs from the identity")
            if (allocated(error)) return

            call check_close(error, matmul(dq_dw, dw_dq), identity, 0.0_wp, rtol*scale, &
                             "(dq/dw) (dw/dq) differs from the identity")
            if (allocated(error)) return
        end do
    end subroutine test_jacobians_inverse

    !> a^2 = gamma p / rho, and H = (E + p) / rho on every test state.
    subroutine test_sound_enthalpy(error)
        type(error_type), allocatable, intent(out) :: error

        integer :: k
        real(wp) :: w(3), q(3), gamma

        call check_close(error, sound_speed(1.0_wp, 1.0_wp, 1.4_wp), sqrt(1.4_wp), rtol, &
                         0.0_wp, "speed of sound of the left state of Sod's problem")
        if (allocated(error)) return

        do k = 1, n_test_states
            call test_state(k, w, gamma)
            q = conservative_from_primitive(w, gamma)

            call check_close(error, sound_speed(w(1), w(3), gamma)**2, gamma*w(3)/w(1), rtol, &
                             0.0_wp, "square of the speed of sound")
            if (allocated(error)) return

            call check_close(error, total_enthalpy(w(1), w(2), w(3), gamma), &
                             (q(3) + w(3))/q(1), rtol, 0.0_wp, "total enthalpy")
            if (allocated(error)) return
        end do
    end subroutine test_sound_enthalpy

end module test_eos_ideal_gas
