!> Semi-discrete finite-volume operator of the Euler equations.
!>
!> For the cell averages q_j of N cells of widths dx_j,
!>
!>     dq_j/dt = L_j(Q) = -(F_(j+1/2) - F_(j-1/2)) / dx_j,
!>
!> with the numerical flux F_(j+1/2) between the states on the two sides of
!> the face between cells j and j + 1. With constant reconstruction those
!> states are the averages q_j and q_(j+1), and one ghost cell on each side is
!> enough. The arrays have the m conservative variables as their first
!> dimension (`sod1d_state`); the flux kernel is that of the model (here one
!> gas, m = 3), selected by `flux_options_t`.
!>
!> The operator also returns the fluxes through the two ends of the domain:
!> the totals sum_j dx_j q_j change at the rate F_(1/2) - F_(N+1/2), which
!> the diagnostics use to check conservation to rounding.
module sod1d_spatial_operator
    use sod1d_kinds, only: wp
    use sod1d_numerical_flux, only: flux_options_t, numerical_flux
    implicit none(type, external)
    private

    public :: spatial_residual

contains

    !> L(Q) for the state `q` with its ghost cells set, and the fluxes through
    !> the left and right ends.
    pure subroutine spatial_residual(q, n, n_ghost, widths, gamma, flux, residual, end_fluxes)
        integer, intent(in) :: n                        !! number of cells N
        integer, intent(in) :: n_ghost                  !! ghost cells on each side, g >= 1
        real(wp), intent(in) :: q(:, 1 - n_ghost:)      !! (m, 1-g : N+g) state
        real(wp), intent(in) :: widths(:)               !! (N) widths of the cells
        real(wp), intent(in) :: gamma                   !! ratio of specific heats
        type(flux_options_t), intent(in) :: flux        !! numerical flux and its parameters
        real(wp), intent(out) :: residual(:, :)         !! (m, N) L(Q)
        real(wp), intent(out) :: end_fluxes(:, :)       !! (m, 2) fluxes at x_min and x_max

        real(wp) :: flux_left(size(q, 1)), flux_right(size(q, 1))
        integer :: j

        ! The flux through each face is computed once and used by both cells.
        flux_left = numerical_flux(q(:, 0), q(:, 1), gamma, flux)
        end_fluxes(:, 1) = flux_left
        do j = 1, n
            flux_right = numerical_flux(q(:, j), q(:, j + 1), gamma, flux)
            residual(:, j) = -(flux_right - flux_left)/widths(j)
            flux_left = flux_right
        end do
        end_fluxes(:, 2) = flux_left
    end subroutine spatial_residual

end module sod1d_spatial_operator
