!> Tests for the cell averages of the exact solution.
module test_exact_averages
    use sod1d_kinds, only: wp
    use sod1d_eos_ideal_gas, only: conservative_from_primitive
    use sod1d_euler_physics, only: euler_flux
    use sod1d_quadrature, only: gauss_legendre
    use sod1d_shock_reflection, only: tube_solution_t, solve_tube, tube_conservative, &
                                      end_open, tube_solved
    use sod1d_exact_averages, only: exact_cell_averages
    use testdrive, only: new_unittest, unittest_type, error_type
    use test_utils, only: check_close
    implicit none(type, external)
    private

    public :: collect_exact_averages

contains

    !> Collects the tests of this suite.
    subroutine collect_exact_averages(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

        testsuite = [ &
                    new_unittest("initial data with volume fractions", test_initial_data), &
                    new_unittest("integral form of the conservation laws", &
                                 test_conservation), &
                    new_unittest("cells inside a rarefaction fan", test_fan_cells) &
                    ]
    end subroutine collect_exact_averages

    !> At t = 0 the cells keep the states exactly, and the cell containing x0
    !> takes the average of the conservative states weighted by the fractions
    !> of the cell on each side.
    subroutine test_initial_data(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), parameter :: left(3) = [1.0_wp, 0.0_wp, 1.0_wp]
        real(wp), parameter :: right(3) = [0.125_wp, 0.5_wp, 0.1_wp]
        type(tube_solution_t) :: tube
        real(wp) :: faces(0:10), q(3, 10), q_left(3), q_right(3)
        integer :: j

        tube = open_tube(left, right, 1.4_wp, 1.4_wp, 0.43_wp)
        faces = [(0.1_wp*real(j, wp), j=0, 10)]
        call exact_cell_averages(tube, faces, 0.0_wp, q)
        q_left = conservative_from_primitive(left, 1.4_wp)
        q_right = conservative_from_primitive(right, 1.4_wp)
        call check_close(error, q(:, 1:4), spread(q_left, 2, 4), 0.0_wp, 0.0_wp, &
                         "cells on the left")
        if (allocated(error)) return
        call check_close(error, q(:, 6:10), spread(q_right, 2, 5), 0.0_wp, 0.0_wp, &
                         "cells on the right")
        if (allocated(error)) return
        call check_close(error, q(:, 5), 0.3_wp*q_left + 0.7_wp*q_right, 1.0e-14_wp, 0.0_wp, &
                         "cell containing x0")
    end subroutine test_initial_data

    !> Integrating the conservation laws over [0, 1], while the waves stay
    !> inside: the integral of q at time t is its initial integral minus
    !> t (F(w_R) - F(w_L)). Checked on Toro's tests and with two gases.
    subroutine test_conservation(error)
        type(error_type), allocatable, intent(out) :: error

        integer, parameter :: n = 997
        real(wp), parameter :: left(3, 7) = reshape([1.0_wp, 0.0_wp, 1.0_wp, &
                                                     1.0_wp, -2.0_wp, 0.4_wp, &
                                                     1.0_wp, 0.0_wp, 1000.0_wp, &
                                                     1.0_wp, 0.0_wp, 0.01_wp, &
                                                     5.99924_wp, 19.5975_wp, 460.894_wp, &
                                                     0.5_wp, 0.0_wp, 10.0_wp, &
                                                     1.0_wp, 2.0_wp, 1.0_wp], [3, 7])
        real(wp), parameter :: right(3, 7) = reshape([0.125_wp, 0.0_wp, 0.1_wp, &
                                                      1.0_wp, 2.0_wp, 0.4_wp, &
                                                      1.0_wp, 0.0_wp, 0.01_wp, &
                                                      1.0_wp, 0.0_wp, 100.0_wp, &
                                                      5.99242_wp, -6.19633_wp, 46.0950_wp, &
                                                      1.0_wp, 0.0_wp, 1.0_wp, &
                                                      0.2_wp, -2.0_wp, 1.0_wp], [3, 7])
        real(wp), parameter :: gamma_left(7) = [1.4_wp, 1.4_wp, 1.4_wp, 1.4_wp, 1.4_wp, &
                                                5.0_wp/3.0_wp, 1.4_wp]
        real(wp), parameter :: gamma_right(7) = [1.4_wp, 1.4_wp, 1.4_wp, 1.4_wp, 1.4_wp, &
                                                 1.4_wp, 5.0_wp/3.0_wp]
        type(tube_solution_t) :: tube
        real(wp) :: faces(0:n), q(3, n), q_left(3), q_right(3), expected(3), t, fastest
        integer :: j, k

        faces = [(real(j, wp)/real(n, wp), j=0, n)]
        do k = 1, size(gamma_left)
            tube = open_tube(left(:, k), right(:, k), gamma_left(k), gamma_right(k), 0.5_wp)
            fastest = max(abs(tube%riemann%left_head), abs(tube%riemann%right_head))
            t = 0.45_wp/fastest
            call exact_cell_averages(tube, faces, t, q)
            q_left = conservative_from_primitive(left(:, k), gamma_left(k))
            q_right = conservative_from_primitive(right(:, k), gamma_right(k))
            expected = 0.5_wp*(q_left + q_right) - t*(euler_flux(q_right, gamma_right(k)) - &
                                                      euler_flux(q_left, gamma_left(k)))
            call check_close(error, sum(q, dim=2)/real(n, wp), expected, 1.0e-13_wp, &
                             1.0e-13_wp*maxval(abs(expected)), &
                             "integral of the conservative variables")
            if (allocated(error)) return
        end do
    end subroutine test_conservation

    !> The average over a cell inside the fan of Sod's problem agrees with a
    !> composite rule of 64 pieces of 8 points each.
    subroutine test_fan_cells(error)
        type(error_type), allocatable, intent(out) :: error

        type(tube_solution_t) :: tube
        real(wp) :: faces(0:1), q(3, 1), reference(3), nodes(8), weights(8), a, b, h
        integer :: piece, i

        tube = open_tube([1.0_wp, 0.0_wp, 1.0_wp], [0.125_wp, 0.0_wp, 0.1_wp], 1.4_wp, &
                         1.4_wp, 0.5_wp)
        faces = [0.30_wp, 0.45_wp]
        call exact_cell_averages(tube, faces, 0.2_wp, q)

        call gauss_legendre(8, nodes, weights)
        reference = 0.0_wp
        h = (faces(1) - faces(0))/64.0_wp
        do piece = 1, 64
            a = faces(0) + h*real(piece - 1, wp)
            b = a + h
            do i = 1, 8
                reference = reference + 0.5_wp*h*weights(i)* &
                            tube_conservative(tube, 0.5_wp*(a + b) + 0.5_wp*h*nodes(i), 0.2_wp)
            end do
        end do
        reference = reference/(faces(1) - faces(0))
        call check_close(error, q(:, 1), reference, 1.0e-14_wp, 0.0_wp, "average in the fan")
    end subroutine test_fan_cells

    !> Solution of an open tube on [0, 1], which must be found.
    function open_tube(left, right, gamma_left, gamma_right, x0) result(tube)
        real(wp), intent(in) :: left(3), right(3), gamma_left, gamma_right, x0
        type(tube_solution_t) :: tube

        integer :: status

        call solve_tube(left, right, gamma_left, gamma_right, 0.0_wp, 1.0_wp, x0, end_open, &
                        end_open, tube, status)
        if (status /= tube_solved) error stop "the tube could not be solved"
    end function open_tube

end module test_exact_averages
