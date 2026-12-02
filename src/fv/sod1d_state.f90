!> State of the finite-volume scheme.
!>
!> The state is the array
!>
!>     q(m, 1 - g : N + g)
!>
!> of the cell averages of m conservative variables: q(:, 1:N) are the N cells
!> of the domain, and q(:, 1-g:0) and q(:, N+1:N+g) the g ghost cells on each
!> side, set by the boundary conditions (`sod1d_boundary`) before each
!> evaluation of the spatial operator. The first dimension holds the variables
!> of one cell, so that the kernels of a model read contiguous states; the
!> framework does not depend on m.
module sod1d_state
    use sod1d_kinds, only: wp
    implicit none(type, external)
    private

    public :: ghost_cells, new_state

contains

    !> Number g of ghost cells on each side needed by a reconstruction.
    pure function ghost_cells(reconstruction) result(g)
        character(len=*), intent(in) :: reconstruction  !! name of the reconstruction
        integer :: g                                    !! ghost cells on each side

        select case (reconstruction)
        case ("muscl")
            ! The slopes of the cells 0 and N + 1, the neighbours of the end
            ! faces, need the cells -1 and N + 2.
            g = 2
        case default
            ! Constant reconstruction: the states at a face are the averages of
            ! the two cells that share it.
            g = 1
        end select
    end function ghost_cells

    !> State with the cell averages `cells` in the domain and g ghost cells on
    !> each side, set to zero.
    pure subroutine new_state(cells, n_ghost, q)
        real(wp), intent(in) :: cells(:, :)               !! (m, N) cell averages
        integer, intent(in) :: n_ghost                    !! ghost cells on each side, g
        real(wp), allocatable, intent(out) :: q(:, :)     !! (m, 1-g : N+g) state

        integer :: n

        n = size(cells, 2)
        allocate (q(size(cells, 1), 1 - n_ghost:n + n_ghost))
        q = 0.0_wp
        q(:, 1:n) = cells
    end subroutine new_state

end module sod1d_state
