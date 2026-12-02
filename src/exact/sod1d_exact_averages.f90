!> Cell averages of the exact solution of a shock tube.
!>
!> Each cell is split at the fronts of the solution (heads and tails of the
!> rarefactions, contact discontinuity, shocks), so that the solution is
!> smooth on every piece; each piece is integrated with the 8-point
!> Gauss-Legendre rule. On the constant pieces the rule is exact. Inside a
!> rarefaction fan the conservative variables are powers of a linear function
!> of x, polynomials of degree at most 7 when 2 / (gamma - 1) is an integer
!> (gamma = 1.4 or 5/3), which the rule integrates exactly; for other gammas
!> they are smooth and the error is at the level of rounding.
!>
!> Cell averages, not point values, are the right reference for the cell
!> averages computed by a finite-volume scheme.
module sod1d_exact_averages
    use sod1d_kinds, only: wp
    use sod1d_quadrature, only: gauss_legendre
    use sod1d_shock_reflection, only: tube_solution_t, tube_conservative, tube_breakpoints
    implicit none(type, external)
    private

    public :: exact_cell_averages

    !> Number of points of the Gauss-Legendre rule on each piece.
    integer, parameter :: n_points = 8

contains

    !> Averages of the conservative variables of the exact solution at time t
    !> over the cells [faces(j - 1), faces(j)], j = 1, ..., N.
    pure subroutine exact_cell_averages(tube, faces, t, q)
        type(tube_solution_t), intent(in) :: tube   !! exact solution
        real(wp), intent(in) :: faces(0:)           !! N + 1 increasing faces
        real(wp), intent(in) :: t                   !! time, 0 <= t <= tube%valid_until
        real(wp), intent(out) :: q(:, :)            !! (3, N) averages [rho, m, E]

        real(wp) :: nodes(n_points), weights(n_points), values(3, n_points), integral(3)
        real(wp) :: cell_value(3), a, b, low, high
        real(wp), allocatable :: points(:)
        integer :: j, k, i, first, pieces
        logical :: constant

        call gauss_legendre(n_points, nodes, weights)
        points = tube_breakpoints(tube, t)

        first = 1
        do j = 1, size(q, 2)
            a = faces(j - 1)
            b = faces(j)
            integral = 0.0_wp
            constant = .true.
            pieces = 0
            low = a
            ! Breakpoints are sorted, and so are the cells: skip those before a.
            do while (first <= size(points))
                if (points(first) > a) exit
                first = first + 1
            end do
            k = first
            do
                if (k <= size(points)) then
                    high = min(points(k), b)
                else
                    high = b
                end if
                if (high > low) then
                    do i = 1, n_points
                        values(:, i) = tube_conservative(tube, 0.5_wp*(low + high) + &
                                                         0.5_wp*(high - low)*nodes(i), t)
                    end do
                    if (all_equal(values)) then
                        ! A constant piece contributes its value exactly.
                        integral = integral + (high - low)*values(:, 1)
                        if (pieces == 0) cell_value = values(:, 1)
                        if (pieces > 0) constant = constant .and. &
                                                   all_equal(reshape([cell_value, values(:, 1)], &
                                                                     [3, 2]))
                    else
                        constant = .false.
                        integral = integral + 0.5_wp*(high - low)*matmul(values, weights)
                    end if
                    pieces = pieces + 1
                end if
                low = high
                if (high >= b) exit
                k = k + 1
            end do
            if (constant) then
                q(:, j) = cell_value
            else
                q(:, j) = integral/(b - a)
            end if
        end do
    end subroutine exact_cell_averages

    !> Whether all the columns of `values` are equal to the first one.
    pure function all_equal(values) result(equal)
        real(wp), intent(in) :: values(:, :)
        logical :: equal

        integer :: i

        equal = .true.
        do i = 2, size(values, 2)
            equal = equal .and. all(values(:, i) <= values(:, 1) .and. &
                                    values(:, i) >= values(:, 1))
        end do
    end function all_equal

end module sod1d_exact_averages
