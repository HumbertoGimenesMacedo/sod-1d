!> Boundary conditions: values of the ghost cells.
!>
!> The state of the finite-volume scheme is an array q(m, 1 - g : N + g) of m
!> conservative variables in N cells and g ghost cells on each side, with the
!> momentum in component 2. Before each evaluation of the spatial operator,
!> the ghost cells are set from the cells inside:
!>
!> - transmissive: copies of the cell next to the boundary, so that waves leave
!>   the domain with little reflection;
!> - reflective (solid wall): mirror images of the cells next to the wall, with
!>   the momentum reversed, so that the velocity vanishes at the wall;
!> - periodic: copies of the cells at the other end;
!> - Dirichlet: a fixed state, the initial state of the cell next to the
!>   boundary.
!>
!> Every condition is a linear map of the cells inside, as the discrete adjoint
!> of the scheme will need. The ghost cells also get widths, for the slopes of
!> the reconstruction: those of the cells at the other end with the periodic
!> condition, the mirror images of the cells inside with the others.
module sod1d_boundary
    use sod1d_kinds, only: wp
    implicit none(type, external)
    private

    public :: apply_boundary, ghost_widths

    !> Kinds of boundary conditions.
    integer, parameter, public :: boundary_transmissive = 1, boundary_reflective = 2, &
                                  boundary_periodic = 3, boundary_dirichlet = 4

contains

    !> Sets the ghost cells of `q` from its cells inside.
    pure subroutine apply_boundary(q, n, n_ghost, left_kind, right_kind, left_state, &
                                   right_state)
        integer, intent(in) :: n                        !! number of cells N
        integer, intent(in) :: n_ghost                  !! ghost cells on each side, g
        real(wp), intent(inout) :: q(:, 1 - n_ghost:)   !! (m, 1-g : N+g) state
        integer, intent(in) :: left_kind                !! condition at the left end
        integer, intent(in) :: right_kind               !! condition at the right end
        real(wp), intent(in) :: left_state(:)           !! (m) fixed state of Dirichlet at left
        real(wp), intent(in) :: right_state(:)          !! (m) fixed state of Dirichlet at right

        integer :: k

        do k = 1, n_ghost
            select case (left_kind)
            case (boundary_transmissive)
                q(:, 1 - k) = q(:, 1)
            case (boundary_reflective)
                q(:, 1 - k) = q(:, k)
                q(2, 1 - k) = -q(2, k)
            case (boundary_periodic)
                q(:, 1 - k) = q(:, n + 1 - k)
            case (boundary_dirichlet)
                q(:, 1 - k) = left_state
            end select

            select case (right_kind)
            case (boundary_transmissive)
                q(:, n + k) = q(:, n)
            case (boundary_reflective)
                q(:, n + k) = q(:, n + 1 - k)
                q(2, n + k) = -q(2, n + 1 - k)
            case (boundary_periodic)
                q(:, n + k) = q(:, k)
            case (boundary_dirichlet)
                q(:, n + k) = right_state
            end select
        end do
    end subroutine apply_boundary

    !> Widths of the cells with g ghost cells on each side.
    pure function ghost_widths(widths, n_ghost, left_kind, right_kind) result(all_widths)
        real(wp), intent(in) :: widths(:)          !! (N) widths of the cells, N >= g
        integer, intent(in) :: n_ghost             !! ghost cells on each side, g
        integer, intent(in) :: left_kind           !! condition at the left end
        integer, intent(in) :: right_kind          !! condition at the right end
        real(wp) :: all_widths(1 - n_ghost:size(widths) + n_ghost)  !! (1-g : N+g)

        integer :: n, k

        n = size(widths)
        all_widths(1:n) = widths
        do k = 1, n_ghost
            if (left_kind == boundary_periodic) then
                all_widths(1 - k) = widths(n + 1 - k)
            else
                all_widths(1 - k) = widths(k)
            end if
            if (right_kind == boundary_periodic) then
                all_widths(n + k) = widths(k)
            else
                all_widths(n + k) = widths(n + 1 - k)
            end if
        end do
    end function ghost_widths

end module sod1d_boundary
