!> Semi-discrete finite-volume operator of the Euler equations.
!>
!> For the cell averages q_j of N cells of widths dx_j,
!>
!>     dq_j/dt = L_j(Q) = -(F_(j+1/2) - F_(j-1/2)) / dx_j,
!>
!> with the numerical flux F_(j+1/2) between the states on the two sides of
!> the face between cells j and j + 1: the state that cell j gives to its
!> right face and the one that cell j + 1 gives to its left face, from the
!> reconstruction (`sod1d_reconstruction`). With constant reconstruction
!> those states are the averages q_j and q_(j+1), and one ghost cell on each
!> side is enough; MUSCL needs two. The arrays have the m conservative
!> variables as their first dimension (`sod1d_state`); the flux kernel is that
!> of the model (here one gas, m = 3), selected by `flux_options_t`.
!>
!> The operator also returns the fluxes through the two ends of the domain:
!> the totals sum_j dx_j q_j change at the rate F_(1/2) - F_(N+1/2), which
!> the diagnostics use to check conservation to rounding. The face fluxes
!> themselves (`face_fluxes`) serve the Jacobians of the implicit steps,
!> which are built face by face so that they telescope as L does.
!>
!> The fluxes are computed only from face states of positive density and
!> pressure. Constant reconstruction gives the averages, and MUSCL with the
!> positivity limiter keeps the faces positive when the averages are; MUSCL
!> without it may not, near vacuum, and the operator then reports the states
!> as not positive instead of evaluating the fluxes.
module sod1d_spatial_operator
    use sod1d_kinds, only: wp
    use sod1d_numerical_flux, only: flux_options_t, numerical_flux
    use sod1d_reconstruction, only: reconstruction_options_t, reconstruct
    use sod1d_time_step_control, only: admissible
    implicit none(type, external)
    private

    !> The spatial scheme: numerical flux and reconstruction.
    type, public :: scheme_options_t
        type(flux_options_t) :: flux                       !! numerical flux
        type(reconstruction_options_t) :: reconstruction   !! reconstruction
    end type scheme_options_t

    public :: spatial_residual, face_fluxes

contains

    !> L(Q) for the state `q` with its ghost cells set, and the fluxes through
    !> the left and right ends; both are zero when a face state is not
    !> positive.
    pure subroutine spatial_residual(q, n, n_ghost, widths, gamma, scheme, residual, end_fluxes, &
                                     positive)
        integer, intent(in) :: n                        !! number of cells N
        integer, intent(in) :: n_ghost                  !! ghost cells on each side, g >= 1
        real(wp), intent(in) :: q(:, 1 - n_ghost:)      !! (m, 1-g : N+g) state
        real(wp), intent(in) :: widths(1 - n_ghost:)    !! (1-g : N+g) widths of the cells
        real(wp), intent(in) :: gamma                   !! ratio of specific heats
        type(scheme_options_t), intent(in) :: scheme    !! flux and reconstruction
        real(wp), intent(out) :: residual(:, :)         !! (m, N) L(Q)
        real(wp), intent(out) :: end_fluxes(:, :)       !! (m, 2) fluxes at x_min and x_max
        logical, intent(out) :: positive                !! whether the face states are positive

        real(wp), allocatable :: fluxes(:, :)
        integer :: j

        allocate (fluxes(size(q, 1), 0:n))
        call face_fluxes(q, n, n_ghost, widths, gamma, scheme, fluxes, positive)
        if (.not. positive) then
            residual = 0.0_wp
            end_fluxes = 0.0_wp
            return
        end if
        do j = 1, n
            residual(:, j) = -(fluxes(:, j) - fluxes(:, j - 1))/widths(j)
        end do
        end_fluxes(:, 1) = fluxes(:, 0)
        end_fluxes(:, 2) = fluxes(:, n)
    end subroutine spatial_residual

    !> The numerical fluxes F_(j+1/2), j = 0, ..., N, for the state `q` with
    !> its ghost cells set; zero when a face state is not positive.
    pure subroutine face_fluxes(q, n, n_ghost, widths, gamma, scheme, fluxes, positive)
        integer, intent(in) :: n                        !! number of cells N
        integer, intent(in) :: n_ghost                  !! ghost cells on each side, g >= 1
        real(wp), intent(in) :: q(:, 1 - n_ghost:)      !! (m, 1-g : N+g) state
        real(wp), intent(in) :: widths(1 - n_ghost:)    !! (1-g : N+g) widths of the cells
        real(wp), intent(in) :: gamma                   !! ratio of specific heats
        type(scheme_options_t), intent(in) :: scheme    !! flux and reconstruction
        real(wp), intent(out) :: fluxes(:, 0:)          !! (m, 0:N) F_(1/2), ..., F_(N+1/2)
        logical, intent(out) :: positive                !! whether the face states are positive

        real(wp), allocatable :: at_left(:, :), at_right(:, :)
        integer :: j

        allocate (at_left(size(q, 1), 0:n + 1), at_right(size(q, 1), 0:n + 1))
        call reconstruct(q, n, n_ghost, widths, gamma, scheme%reconstruction, at_left, at_right)
        positive = admissible(at_right(:, 0:n), gamma) .and. admissible(at_left(:, 1:n + 1), gamma)
        if (.not. positive) then
            fluxes = 0.0_wp
            return
        end if
        ! The flux through each face is computed once and used by both cells.
        do j = 0, n
            fluxes(:, j) = numerical_flux(at_right(:, j), at_left(:, j + 1), gamma, scheme%flux)
        end do
    end subroutine face_fluxes

end module sod1d_spatial_operator
