!> Tests for the boundary conditions and the layout of the state.
module test_boundary
    use sod1d_kinds, only: wp
    use sod1d_state, only: ghost_cells, new_state
    use sod1d_boundary, only: apply_boundary, boundary_transmissive, boundary_reflective, &
                              boundary_periodic, boundary_dirichlet
    use testdrive, only: new_unittest, unittest_type, error_type, check
    use test_utils, only: check_close
    implicit none(type, external)
    private

    public :: collect_boundary

    !> Cells and ghost cells on each side of the states of these tests.
    integer, parameter :: n = 5, g = 2

contains

    !> Collects the tests of this suite.
    subroutine collect_boundary(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

        testsuite = [ &
                    new_unittest("state with ghost cells", test_state_layout), &
                    new_unittest("transmissive", test_transmissive), &
                    new_unittest("reflective", test_reflective), &
                    new_unittest("periodic", test_periodic), &
                    new_unittest("Dirichlet, and the ends are independent", test_dirichlet) &
                    ]
    end subroutine collect_boundary

    !> Cells j = 1..5 with distinct values [j, -10 j, 100 + j].
    subroutine distinct_state(q)
        real(wp), allocatable, intent(out) :: q(:, :)

        real(wp) :: cells(3, n)
        integer :: j

        do j = 1, n
            cells(:, j) = [real(j, wp), -10.0_wp*real(j, wp), 100.0_wp + real(j, wp)]
        end do
        call new_state(cells, g, q)
    end subroutine distinct_state

    !> The state holds the cells in 1..N and zero ghost cells in 1-g..0 and
    !> N+1..N+g; the constant reconstruction needs one ghost cell.
    subroutine test_state_layout(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), allocatable :: q(:, :)
        real(wp) :: expected(3, n)
        integer :: j

        call check(error, ghost_cells("constant"), 1)
        if (allocated(error)) return
        call distinct_state(q)
        call check(error, lbound(q, 2) == 1 - g .and. ubound(q, 2) == n + g .and. &
                   size(q, 1) == 3, "bounds of the state")
        if (allocated(error)) return
        do j = 1, n
            expected(:, j) = [real(j, wp), -10.0_wp*real(j, wp), 100.0_wp + real(j, wp)]
        end do
        call check_close(error, q(:, 1:n), expected, 0.0_wp, 0.0_wp, "cells")
        if (allocated(error)) return
        call check_close(error, [q(:, 1 - g:0), q(:, n + 1:n + g)], spread(0.0_wp, 1, 3*2*g), &
                         0.0_wp, 0.0_wp, "ghost cells")
    end subroutine test_state_layout

    !> The ghost cells copy the cell next to the boundary.
    subroutine test_transmissive(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), allocatable :: q(:, :), interior(:, :)

        call distinct_state(q)
        interior = q(:, 1:n)
        call apply_boundary(q, n, g, boundary_transmissive, boundary_transmissive, &
                            [0.0_wp, 0.0_wp, 0.0_wp], [0.0_wp, 0.0_wp, 0.0_wp])
        call check_close(error, q(:, 1 - g:0), spread(q(:, 1), 2, g), 0.0_wp, 0.0_wp, "left")
        if (allocated(error)) return
        call check_close(error, q(:, n + 1:n + g), spread(q(:, n), 2, g), 0.0_wp, 0.0_wp, &
                         "right")
        if (allocated(error)) return
        call check_close(error, q(:, 1:n), interior, 0.0_wp, 0.0_wp, "cells unchanged")
    end subroutine test_transmissive

    !> Ghost cell k mirrors cell k from the wall, with the momentum reversed.
    subroutine test_reflective(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), allocatable :: q(:, :)
        real(wp) :: mirror(3)
        integer :: k

        call distinct_state(q)
        call apply_boundary(q, n, g, boundary_reflective, boundary_reflective, &
                            [0.0_wp, 0.0_wp, 0.0_wp], [0.0_wp, 0.0_wp, 0.0_wp])
        mirror = [1.0_wp, -1.0_wp, 1.0_wp]
        do k = 1, g
            call check_close(error, q(:, 1 - k), mirror*q(:, k), 0.0_wp, 0.0_wp, "left")
            if (allocated(error)) return
            call check_close(error, q(:, n + k), mirror*q(:, n + 1 - k), 0.0_wp, 0.0_wp, &
                             "right")
            if (allocated(error)) return
        end do
    end subroutine test_reflective

    !> The ghost cells copy the cells at the other end.
    subroutine test_periodic(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), allocatable :: q(:, :)

        call distinct_state(q)
        call apply_boundary(q, n, g, boundary_periodic, boundary_periodic, &
                            [0.0_wp, 0.0_wp, 0.0_wp], [0.0_wp, 0.0_wp, 0.0_wp])
        call check_close(error, q(:, 1 - g:0), q(:, n + 1 - g:n), 0.0_wp, 0.0_wp, "left")
        if (allocated(error)) return
        call check_close(error, q(:, n + 1:n + g), q(:, 1:g), 0.0_wp, 0.0_wp, "right")
    end subroutine test_periodic

    !> The ghost cells take the fixed states; each end follows its own
    !> condition.
    subroutine test_dirichlet(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), allocatable :: q(:, :)
        real(wp), parameter :: fixed_left(3) = [7.0_wp, 8.0_wp, 9.0_wp]

        call distinct_state(q)
        call apply_boundary(q, n, g, boundary_dirichlet, boundary_reflective, fixed_left, &
                            [0.0_wp, 0.0_wp, 0.0_wp])
        call check_close(error, q(:, 1 - g:0), spread(fixed_left, 2, g), 0.0_wp, 0.0_wp, &
                         "left")
        if (allocated(error)) return
        call check_close(error, q(:, n + 1), [1.0_wp, -1.0_wp, 1.0_wp]*q(:, n), 0.0_wp, &
                         0.0_wp, "right")
    end subroutine test_dirichlet

end module test_boundary
