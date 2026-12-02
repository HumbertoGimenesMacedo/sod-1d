!> Tests for the numerical flux.
module test_numerical_flux
    use sod1d_kinds, only: wp
    use sod1d_eos_ideal_gas, only: conservative_from_primitive
    use sod1d_euler_physics, only: euler_flux
    use sod1d_numerical_flux, only: rusanov_flux
    use testdrive, only: new_unittest, unittest_type, error_type, test_failed
    use test_utils, only: check_close, n_test_states, test_state
    implicit none(type, external)
    private

    public :: collect_numerical_flux

contains

    !> Collects the tests of this suite.
    subroutine collect_numerical_flux(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

        testsuite = [ &
                    new_unittest("consistency", test_consistency), &
                    new_unittest("mirror symmetry", test_mirror), &
                    new_unittest("smooth flux close to the exact one", test_smoothing) &
                    ]
    end subroutine collect_numerical_flux

    !> F(q, q) = F(q) exactly, with and without smoothing.
    subroutine test_consistency(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), parameter :: smoothings(*) = [0.0_wp, 1.0e-3_wp, 0.5_wp]
        real(wp) :: w(3), q(3), gamma
        integer :: k, i

        do k = 1, n_test_states
            call test_state(k, w, gamma)
            q = conservative_from_primitive(w, gamma)
            do i = 1, size(smoothings)
                call check_close(error, rusanov_flux(q, q, gamma, smoothings(i)), &
                                 euler_flux(q, gamma), 0.0_wp, 0.0_wp, "F(q, q)")
                if (allocated(error)) return
            end do
        end do
    end subroutine test_consistency

    !> With M = diag(1, -1, 1), the mirror image x -> -x of the flow,
    !> F(M q_R, M q_L) = -M F(q_L, q_R) exactly.
    subroutine test_mirror(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), parameter :: mirror(3) = [1.0_wp, -1.0_wp, 1.0_wp]
        real(wp) :: w_left(3), w_right(3), q_left(3), q_right(3), gamma, gamma_right
        integer :: k, l

        do k = 1, n_test_states
            do l = 1, n_test_states
                call test_state(k, w_left, gamma)
                call test_state(l, w_right, gamma_right)
                if (abs(gamma - gamma_right) > 0.0_wp) cycle
                q_left = conservative_from_primitive(w_left, gamma)
                q_right = conservative_from_primitive(w_right, gamma)
                call check_close(error, rusanov_flux(mirror*q_right, mirror*q_left, gamma, &
                                                     1.0e-2_wp), &
                                 -mirror*rusanov_flux(q_left, q_right, gamma, 1.0e-2_wp), &
                                 0.0_wp, 0.0_wp, "mirrored flux")
                if (allocated(error)) return
            end do
        end do
    end subroutine test_mirror

    !> The smooth speed s_eps exceeds the exact one by at most 3 eps / 2, so
    !> |F_eps - F_0| <= (3 eps / 4) |q_R - q_L| entry by entry, and the smooth
    !> flux is not less dissipative.
    subroutine test_smoothing(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), parameter :: eps = 1.0e-3_wp
        real(wp) :: w_left(3), w_right(3), q_left(3), q_right(3), gamma, gamma_right
        real(wp) :: difference(3), bound(3), noise
        integer :: k, l

        do k = 1, n_test_states
            do l = 1, n_test_states
                call test_state(k, w_left, gamma)
                call test_state(l, w_right, gamma_right)
                if (abs(gamma - gamma_right) > 0.0_wp) cycle
                q_left = conservative_from_primitive(w_left, gamma)
                q_right = conservative_from_primitive(w_right, gamma)
                difference = rusanov_flux(q_left, q_right, gamma, eps) - &
                             rusanov_flux(q_left, q_right, gamma, 0.0_wp)
                bound = 0.75_wp*eps*abs(q_right - q_left)
                ! Rounding errors of the two fluxes, of the size of their terms.
                noise = 1.0e-14_wp*(maxval(abs(euler_flux(q_left, gamma))) + &
                                    maxval(abs(euler_flux(q_right, gamma))) + &
                                    100.0_wp*maxval(abs(q_right - q_left)))
                if (any(abs(difference) > bound + noise)) then
                    call test_failed(error, "the smooth flux differs by more than 3 eps / 4")
                    return
                end if
                ! The extra dissipation has the sign of -(q_R - q_L).
                if (any(difference*(q_right - q_left) > noise*abs(q_right - q_left))) then
                    call test_failed(error, "the smooth flux is less dissipative")
                    return
                end if
            end do
        end do
    end subroutine test_smoothing

end module test_numerical_flux
