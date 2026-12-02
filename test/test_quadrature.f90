!> Tests for the Gauss-Legendre quadrature.
module test_quadrature
    use sod1d_kinds, only: wp
    use sod1d_quadrature, only: gauss_legendre
    use testdrive, only: new_unittest, unittest_type, error_type, test_failed
    use test_utils, only: check_close
    implicit none(type, external)
    private

    public :: collect_quadrature

contains

    !> Collects the tests of this suite.
    subroutine collect_quadrature(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

        testsuite = [ &
                    new_unittest("nodes and weights", test_nodes_weights), &
                    new_unittest("exact up to degree 2n - 1", test_exactness), &
                    new_unittest("three-point rule", test_three_points) &
                    ]
    end subroutine collect_quadrature

    !> Increasing nodes in (-1, 1), symmetric, positive weights adding up to 2.
    subroutine test_nodes_weights(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), allocatable :: nodes(:), weights(:)
        integer :: n

        do n = 1, 16
            allocate (nodes(n), weights(n))
            call gauss_legendre(n, nodes, weights)
            if (any(nodes <= -1.0_wp) .or. any(nodes >= 1.0_wp) .or. &
                any(nodes(2:) <= nodes(:n - 1)) .or. any(weights <= 0.0_wp)) then
                call test_failed(error, "invalid nodes or weights")
                return
            end if
            call check_close(error, nodes + nodes(n:1:-1), spread(0.0_wp, 1, n), &
                             0.0_wp, 4.0_wp*epsilon(1.0_wp), "symmetry of the nodes")
            if (allocated(error)) return
            call check_close(error, sum(weights), 2.0_wp, 4.0_wp*epsilon(1.0_wp), 0.0_wp, &
                             "sum of the weights")
            if (allocated(error)) return
            deallocate (nodes, weights)
        end do
    end subroutine test_nodes_weights

    !> The n-point rule integrates x^k exactly on [-1, 1] for k <= 2n - 1.
    subroutine test_exactness(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), allocatable :: nodes(:), weights(:)
        real(wp) :: exact
        integer :: n, k

        do n = 1, 12
            allocate (nodes(n), weights(n))
            call gauss_legendre(n, nodes, weights)
            do k = 0, 2*n - 1
                exact = merge(2.0_wp/real(k + 1, wp), 0.0_wp, mod(k, 2) == 0)
                call check_close(error, sum(weights*nodes**k), exact, 0.0_wp, &
                                 16.0_wp*epsilon(1.0_wp), "integral of x^k")
                if (allocated(error)) return
            end do
            deallocate (nodes, weights)
        end do
    end subroutine test_exactness

    !> The three-point rule: nodes 0 and +-sqrt(3/5), weights 8/9 and 5/9.
    subroutine test_three_points(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp) :: nodes(3), weights(3)

        call gauss_legendre(3, nodes, weights)
        call check_close(error, [nodes, weights], [-sqrt(0.6_wp), 0.0_wp, sqrt(0.6_wp), &
                                                   5.0_wp/9.0_wp, 8.0_wp/9.0_wp, &
                                                   5.0_wp/9.0_wp], &
                         4.0_wp*epsilon(1.0_wp), 4.0_wp*epsilon(1.0_wp), "three-point rule")
    end subroutine test_three_points

end module test_quadrature
