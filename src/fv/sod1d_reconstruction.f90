!> Reconstruction: from the cell averages q_j to the states that each cell
!> gives to its two faces.
!>
!> Constant reconstruction gives q_j to both faces. MUSCL (van Leer, J.
!> Comput. Phys. 32, 1979) makes a variable w linear in each cell,
!>
!>     w(x) = w_j + s_j (x - x_j),
!>
!> with the slope s_j limited (`sod1d_limiters`) from the one-sided slopes
!> (w_j - w_(j-1)) / h_(j-1/2) and (w_(j+1) - w_j) / h_(j+1/2), where
!> h_(j+1/2) = (dx_j + dx_(j+1)) / 2 is the distance between the centres of
!> the cells; linear data are therefore exact also on non-uniform meshes.
!> The cell gives w_j - s_j dx_j / 2 to its left face and w_j + s_j dx_j / 2
!> to its right face. The variables, and the scales W of the cell that set
!> the parameter e^2 = dx_j W^2 of the van Albada limiter, are
!>
!> - conservative: w = q, with W = [rho_j, rho_j a_j, E_j];
!> - primitive (the default): w = [rho, u, p], converted back at the faces,
!>   with W = [rho_j, a_j, p_j];
!> - characteristic: the differences of q are projected on the left
!>   eigenvectors of the Euler Jacobian at q_j, limited field by field, and
!>   the slope is brought back with the right eigenvectors; their first
!>   component is 1, so every amplitude has the units of a density, W = rho_j.
!>
!> a_j is the speed of sound of the cell. With these scales the limiter is
!> the same in every region of the flow, whatever the size of its density and
!> pressure, as on the near vacuum of Leblanc's shock tube.
!>
!> The positivity limiter (`sod1d_positivity`), on by default, then moves the
!> two face states of each cell toward its average where they would have a
!> density or a pressure below the thresholds.
!>
!> The states are needed for the cells 0 to N + 1, the neighbours of the
!> faces of the domain, so MUSCL needs two ghost cells on each side
!> (`ghost_cells` of `sod1d_state`), with their widths (`ghost_widths` of
!> `sod1d_boundary`).
module sod1d_reconstruction
    use sod1d_kinds, only: wp
    use sod1d_eos_ideal_gas, only: primitive_from_conservative, conservative_from_primitive, &
                                   pressure, sound_speed
    use sod1d_euler_physics, only: euler_left_eigenvectors, euler_right_eigenvectors
    use sod1d_limiters, only: limited_slope, limiter_van_albada
    use sod1d_positivity, only: limit_positivity
    implicit none(type, external)
    private

    integer, parameter, public :: reconstruction_constant = 1
    integer, parameter, public :: reconstruction_muscl = 2

    integer, parameter, public :: variables_conservative = 1
    integer, parameter, public :: variables_primitive = 2
    integer, parameter, public :: variables_characteristic = 3

    !> The reconstruction and its parameters.
    type, public :: reconstruction_options_t
        integer :: kind = reconstruction_constant      !! reconstruction_* constant
        integer :: variables = variables_primitive     !! variables_* constant
        integer :: limiter = limiter_van_albada        !! limiter_* constant
        logical :: positivity = .true.                 !! whether to limit near vacuum
        real(wp) :: smoothing = 0.0_wp                 !! eps of the smooth minimum; 0: exact
    end type reconstruction_options_t

    public :: reconstruction_kind, variables_kind, reconstruct

contains

    !> The reconstruction of a name of the input, or 0 if the name is unknown.
    pure function reconstruction_kind(name) result(kind)
        character(len=*), intent(in) :: name   !! "constant" or "muscl"
        integer :: kind

        select case (name)
        case ("constant")
            kind = reconstruction_constant
        case ("muscl")
            kind = reconstruction_muscl
        case default
            kind = 0
        end select
    end function reconstruction_kind

    !> The variables of a name of the input, or 0 if the name is unknown.
    pure function variables_kind(name) result(kind)
        character(len=*), intent(in) :: name   !! "conservative", "primitive", "characteristic"
        integer :: kind

        select case (name)
        case ("conservative")
            kind = variables_conservative
        case ("primitive")
            kind = variables_primitive
        case ("characteristic")
            kind = variables_characteristic
        case default
            kind = 0
        end select
    end function variables_kind

    !> States of the cells 0 to N + 1 at their left and right faces.
    pure subroutine reconstruct(q, n, n_ghost, widths, gamma, options, at_left, at_right)
        integer, intent(in) :: n                         !! number of cells N
        integer, intent(in) :: n_ghost                   !! ghost cells on each side, g
        real(wp), intent(in) :: q(:, 1 - n_ghost:)       !! (3, 1-g : N+g) state, ghosts set
        real(wp), intent(in) :: widths(1 - n_ghost:)     !! (1-g : N+g) widths of the cells
        real(wp), intent(in) :: gamma                    !! ratio of specific heats
        type(reconstruction_options_t), intent(in) :: options  !! reconstruction
        real(wp), intent(out) :: at_left(:, 0:)          !! (3, 0:N+1) state at x_(j-1/2)
        real(wp), intent(out) :: at_right(:, 0:)         !! (3, 0:N+1) state at x_(j+1/2)

        real(wp), allocatable :: w(:, :)
        real(wp) :: a(3), b(3), slope(3), half, h_left, h_right, scale(3)
        real(wp) :: left_vectors(3, 3), right_vectors(3, 3)
        integer :: j

        if (options%kind /= reconstruction_muscl) then
            at_left = q(:, 0:n + 1)
            at_right = q(:, 0:n + 1)
            return
        end if

        if (options%variables == variables_primitive) then
            allocate (w(3, -1:n + 2))
            do j = -1, n + 2
                w(:, j) = primitive_from_conservative(q(:, j), gamma)
            end do
        end if

        do j = 0, n + 1
            h_left = 0.5_wp*(widths(j - 1) + widths(j))
            h_right = 0.5_wp*(widths(j) + widths(j + 1))
            half = 0.5_wp*widths(j)
            ! The parameter of the van Albada limiter is e^2 = dx W^2 for a
            ! variable of scale W in the cell (`sod1d_limiters`).
            select case (options%variables)
            case (variables_primitive)
                a = (w(:, j) - w(:, j - 1))/h_left
                b = (w(:, j + 1) - w(:, j))/h_right
                scale = [w(1, j), sound_speed(w(1, j), w(3, j), gamma), w(3, j)]
                slope = limited_slope(a, b, options%limiter, widths(j)*scale**2)
                at_left(:, j) = conservative_from_primitive(w(:, j) - half*slope, gamma)
                at_right(:, j) = conservative_from_primitive(w(:, j) + half*slope, gamma)
            case (variables_characteristic)
                ! The right eigenvectors have the first component 1, so the
                ! amplitudes of the three fields have the units of a density.
                left_vectors = euler_left_eigenvectors(q(:, j), gamma)
                right_vectors = euler_right_eigenvectors(q(:, j), gamma)
                a = matmul(left_vectors, q(:, j) - q(:, j - 1))/h_left
                b = matmul(left_vectors, q(:, j + 1) - q(:, j))/h_right
                slope = matmul(right_vectors, &
                               limited_slope(a, b, options%limiter, widths(j)*q(1, j)**2))
                at_left(:, j) = q(:, j) - half*slope
                at_right(:, j) = q(:, j) + half*slope
            case default
                a = (q(:, j) - q(:, j - 1))/h_left
                b = (q(:, j + 1) - q(:, j))/h_right
                scale = [q(1, j), q(1, j)*sound_speed(q(1, j), pressure(q(:, j), gamma), gamma), &
                         q(3, j)]
                slope = limited_slope(a, b, options%limiter, widths(j)*scale**2)
                at_left(:, j) = q(:, j) - half*slope
                at_right(:, j) = q(:, j) + half*slope
            end select
            if (options%positivity) &
                call limit_positivity(q(:, j), gamma, options%smoothing, at_left(:, j), &
                                      at_right(:, j))
        end do
    end subroutine reconstruct

end module sod1d_reconstruction
