!> Gauss-Legendre quadrature.
!>
!> The n-point rule on [-1, 1] integrates polynomials of degree up to 2n - 1
!> exactly. Its nodes are the zeros of the Legendre polynomial P_n, found by
!> Newton's method from the estimates cos(pi (i - 1/4) / (n + 1/2)), and its
!> weights are 2 / ((1 - x_i^2) P_n'(x_i)^2).
module sod1d_quadrature
    use sod1d_kinds, only: wp
    implicit none(type, external)
    private

    public :: gauss_legendre

    !> Largest number of Newton iterations for a node.
    integer, parameter :: max_iterations = 100

contains

    !> Nodes and weights of the n-point Gauss-Legendre rule on [-1, 1], with
    !> the nodes in increasing order.
    pure subroutine gauss_legendre(n, nodes, weights)
        integer, intent(in) :: n                !! number of points, n >= 1
        real(wp), intent(out) :: nodes(n)       !! nodes x_i in (-1, 1)
        real(wp), intent(out) :: weights(n)     !! weights w_i > 0

        real(wp), parameter :: pi = acos(-1.0_wp)
        real(wp) :: x, x_old, p, dp
        integer :: i, iteration

        do i = 1, (n + 1)/2
            x = cos(pi*(real(i, wp) - 0.25_wp)/(real(n, wp) + 0.5_wp))
            do iteration = 1, max_iterations
                call legendre(n, x, p, dp)
                x_old = x
                x = x_old - p/dp
                if (abs(x - x_old) <= 4.0_wp*epsilon(1.0_wp)) exit
            end do
            call legendre(n, x, p, dp)
            nodes(n + 1 - i) = x
            nodes(i) = -x
            weights(i) = 2.0_wp/((1.0_wp - x**2)*dp**2)
            weights(n + 1 - i) = weights(i)
        end do
        if (mod(n, 2) == 1) nodes((n + 1)/2) = 0.0_wp
    end subroutine gauss_legendre

    !> Legendre polynomial P_n and its derivative at x, by the three-term
    !> recurrence.
    pure subroutine legendre(n, x, p, dp)
        integer, intent(in) :: n
        real(wp), intent(in) :: x
        real(wp), intent(out) :: p
        real(wp), intent(out) :: dp

        real(wp) :: p_previous, p_next
        integer :: k

        p_previous = 1.0_wp
        p = x
        if (n == 0) then
            p = 1.0_wp
            dp = 0.0_wp
            return
        end if
        do k = 2, n
            p_next = (real(2*k - 1, wp)*x*p - real(k - 1, wp)*p_previous)/real(k, wp)
            p_previous = p
            p = p_next
        end do
        dp = real(n, wp)*(x*p - p_previous)/(x**2 - 1.0_wp)
    end subroutine legendre

end module sod1d_quadrature
