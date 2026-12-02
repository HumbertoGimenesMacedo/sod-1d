!> Tests for the flux and the eigensystem of the Euler equations.
module test_euler_physics
    use sod1d_kinds, only: wp
    use sod1d_eos_ideal_gas, only: conservative_from_primitive
    use sod1d_euler_physics, only: euler_flux, euler_flux_jacobian, euler_eigenvalues, &
                                   euler_right_eigenvectors, euler_left_eigenvectors
    use testdrive, only: new_unittest, unittest_type, error_type, test_failed
    use test_utils, only: check_close, central_difference_jacobian, n_test_states, test_state
    implicit none(type, external)
    private

    public :: collect_euler_physics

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
    subroutine collect_euler_physics(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

        testsuite = [ &
                    new_unittest("flux and eigenvalues of a known state", test_known_state), &
                    new_unittest("flux Jacobian against central differences", &
                                 test_flux_jacobian), &
                    new_unittest("homogeneity F(q) = A(q) q", test_homogeneity), &
                    new_unittest("A R = R Lambda", test_right_eigenvectors), &
                    new_unittest("L R = I", test_left_eigenvectors), &
                    new_unittest("eigenvalues in increasing order", test_eigenvalue_order) &
                    ]
    end subroutine collect_euler_physics

    !> For w = [1, 2, 3] and gamma = 1.4: F = [2, 7, 25] and
    !> lambda = [2 - a, 2, 2 + a] with a = sqrt(4.2).
    subroutine test_known_state(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp) :: q(3), a

        q = conservative_from_primitive([1.0_wp, 2.0_wp, 3.0_wp], 1.4_wp)
        call check_close(error, euler_flux(q, 1.4_wp), [2.0_wp, 7.0_wp, 25.0_wp], rtol, &
                         0.0_wp, "flux of w = [1, 2, 3]")
        if (allocated(error)) return

        a = sqrt(4.2_wp)
        call check_close(error, euler_eigenvalues(q, 1.4_wp), [2.0_wp - a, 2.0_wp, 2.0_wp + a], &
                         rtol, 0.0_wp, "eigenvalues of w = [1, 2, 3]")
    end subroutine test_known_state

    !> dF/dq agrees with central differences of F on every test state.
    subroutine test_flux_jacobian(error)
        type(error_type), allocatable, intent(out) :: error

        integer :: k
        real(wp) :: w(3), q(3), gamma, jac(3, 3)

        do k = 1, n_test_states
            call test_state(k, w, gamma)
            q = conservative_from_primitive(w, gamma)
            jac = euler_flux_jacobian(q, gamma)
            call check_close(error, jac, central_difference_jacobian(euler_flux, q, gamma), &
                             0.0_wp, fd_tol*max(1.0_wp, maxval(abs(jac))), "flux Jacobian")
            if (allocated(error)) return
        end do
    end subroutine test_flux_jacobian

    !> The flux of an ideal gas is homogeneous of degree one: F(q) = A(q) q.
    subroutine test_homogeneity(error)
        type(error_type), allocatable, intent(out) :: error

        integer :: k
        real(wp) :: w(3), q(3), gamma, jac(3, 3)

        do k = 1, n_test_states
            call test_state(k, w, gamma)
            q = conservative_from_primitive(w, gamma)
            jac = euler_flux_jacobian(q, gamma)
            call check_close(error, matmul(jac, q), euler_flux(q, gamma), 0.0_wp, &
                             rtol*maxval(abs(jac))*maxval(abs(q)), "A(q) q differs from F(q)")
            if (allocated(error)) return
        end do
    end subroutine test_homogeneity

    !> A(q) R(q) = R(q) Lambda(q) on every test state.
    subroutine test_right_eigenvectors(error)
        type(error_type), allocatable, intent(out) :: error

        integer :: k, j
        real(wp) :: w(3), q(3), gamma, jac(3, 3), r(3, 3), lambda(3), r_lambda(3, 3)

        do k = 1, n_test_states
            call test_state(k, w, gamma)
            q = conservative_from_primitive(w, gamma)
            jac = euler_flux_jacobian(q, gamma)
            r = euler_right_eigenvectors(q, gamma)
            lambda = euler_eigenvalues(q, gamma)
            do j = 1, 3
                r_lambda(:, j) = r(:, j)*lambda(j)
            end do
            call check_close(error, matmul(jac, r), r_lambda, 0.0_wp, &
                             rtol*maxval(abs(jac))*maxval(abs(r)), "A R differs from R Lambda")
            if (allocated(error)) return
        end do
    end subroutine test_right_eigenvectors

    !> L(q) R(q) = I on every test state.
    subroutine test_left_eigenvectors(error)
        type(error_type), allocatable, intent(out) :: error

        integer :: k
        real(wp) :: w(3), q(3), gamma, l(3, 3), r(3, 3)

        do k = 1, n_test_states
            call test_state(k, w, gamma)
            q = conservative_from_primitive(w, gamma)
            l = euler_left_eigenvectors(q, gamma)
            r = euler_right_eigenvectors(q, gamma)
            call check_close(error, matmul(l, r), identity, 0.0_wp, &
                             rtol*maxval(abs(l))*maxval(abs(r)), "L R differs from I")
            if (allocated(error)) return
        end do
    end subroutine test_left_eigenvectors

    !> u - a < u < u + a, with u the velocity of the state.
    subroutine test_eigenvalue_order(error)
        type(error_type), allocatable, intent(out) :: error

        integer :: k
        real(wp) :: w(3), q(3), gamma, lambda(3)

        do k = 1, n_test_states
            call test_state(k, w, gamma)
            q = conservative_from_primitive(w, gamma)
            lambda = euler_eigenvalues(q, gamma)
            if (.not. (lambda(1) < lambda(2) .and. lambda(2) < lambda(3))) then
                call test_failed(error, "eigenvalues not in increasing order")
                return
            end if
            call check_close(error, lambda(2), w(2), rtol, 0.0_wp, &
                             "middle eigenvalue differs from the velocity")
            if (allocated(error)) return
        end do
    end subroutine test_eigenvalue_order

end module test_euler_physics
