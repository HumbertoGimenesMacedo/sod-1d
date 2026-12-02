!> Jacobian of the semi-discrete operator, dL/dQ, and of the fluxes through
!> the ends of the domain, for the Newton iterations of the implicit steps.
!>
!> With L_i = -(F_(i+1/2) - F_(i-1/2)) / dx_i, the Jacobian is assembled face
!> by face: the derivative dF_(f+1/2)/dq_j of the flux through the face f+1/2
!> enters the rows f (with -1/dx_f) and f + 1 (with 1/dx_(f+1)), so the
!> columns telescope exactly as L does, sum_i dx_i dL_i/dq_j = -(dF_(N+1/2)/dq_j
!> - dF_(1/2)/dq_j); the linearized steps stay conservative to rounding.
!>
!> The flux through the face f+1/2 depends on the cells f - g + 1 to f + g,
!> with g the number of ghost cells of the reconstruction (1 for constant
!> reconstruction, 2 for MUSCL), a ghost cell standing for the cell it copies
!> (`sod1d_boundary`): the momentum reversed at a wall, and nothing for a
!> Dirichlet state. The Jacobian is therefore a block matrix of 3 x 3 blocks
!> with half-bandwidth g, plus corner blocks with periodic boundaries
!> (`sod1d_block_banded`). It is computed in one of two ways:
!>
!> - analytic, for constant reconstruction and a flux with analytic
!>   Jacobians (`sod1d_flux_jacobians`): F_(f+1/2) = F^(q_f, q_(f+1)) has the
!>   derivatives dF^/dq_L and dF^/dq_R;
!> - by forward differences with coloring (Curtis, Powell and Reid, IMA J.
!>   Appl. Math. 13, 1974), for every scheme: two cells on which one flux
!>   depends are at most 2 g - 1 apart, so with cells of the same color at
!>   least 2 g apart one evaluation of the fluxes with all of them perturbed
!>   gives the derivatives of every flux. 2 g colors suffice, j mod 2 g; with
!>   periodic boundaries the r = N mod 2 g last cells get colors of their own.
!>   The step of component k of cell j is sqrt(eps) max(|q_kj|, 1e-3 W_k),
!>   with the scales W of `newton_scales`; an evaluation that has face
!>   states that are not positive is repeated with the opposite step.
!>
!> The fluxes through the ends depend only on the cells 1 to g and N - g + 1
!> to N (`boundary_cells`); their Jacobians come with dL/dQ.
module sod1d_residual_jacobian
    use sod1d_kinds, only: wp
    use sod1d_eos_ideal_gas, only: pressure, sound_speed
    use sod1d_block_banded, only: block_band_t, band_envelope, new_block_band, add_block
    use sod1d_boundary, only: apply_boundary, boundary_transmissive, boundary_reflective, &
                              boundary_periodic
    use sod1d_spatial_operator, only: scheme_options_t, face_fluxes
    use sod1d_flux_jacobians, only: flux_jacobians, has_analytic_jacobians
    use sod1d_reconstruction, only: reconstruction_constant
    implicit none(type, external)
    private

    !> Ways to compute the Jacobian.
    integer, parameter, public :: jacobian_analytic = 1, jacobian_differences = 2

    public :: residual_jacobian, analytic_jacobian_available, boundary_cells, colors_of, &
              newton_scales

contains

    !> Whether the analytic Jacobian exists for a scheme.
    pure function analytic_jacobian_available(scheme) result(available)
        type(scheme_options_t), intent(in) :: scheme   !! flux and reconstruction
        logical :: available

        available = scheme%reconstruction%kind == reconstruction_constant .and. &
                    has_analytic_jacobians(scheme%flux%kind)
    end function analytic_jacobian_available

    !> Scales of the conserved variables of a state, [max rho, max (|m| +
    !> rho a), max E] over the cells: the momentum is scaled by the acoustic
    !> impedance, so that a gas at rest has a scale too.
    pure function newton_scales(q, gamma) result(scales)
        real(wp), intent(in) :: q(:, :)     !! (3, N) admissible cell averages
        real(wp), intent(in) :: gamma       !! ratio of specific heats
        real(wp) :: scales(3)

        integer :: j

        scales = 0.0_wp
        do j = 1, size(q, 2)
            scales(1) = max(scales(1), q(1, j))
            scales(2) = max(scales(2), abs(q(2, j)) + &
                            q(1, j)*sound_speed(q(1, j), pressure(q(:, j), gamma), gamma))
            scales(3) = max(scales(3), q(3, j))
        end do
    end function newton_scales

    !> The cells on which the fluxes through the ends depend: 1 to g and
    !> N - g + 1 to N, each once.
    pure function boundary_cells(n, n_ghost) result(cells)
        integer, intent(in) :: n, n_ghost
        integer, allocatable :: cells(:)

        integer :: j

        cells = [(j, j=1, min(n_ghost, n))]
        do j = max(1, n - n_ghost + 1), n
            if (.not. any(cells == j)) cells = [cells, j]
        end do
    end function boundary_cells

    !> Colors of the cells for the differences: cells of the same color are
    !> at least 2 g apart, also across the ends with periodic boundaries.
    pure function colors_of(n, n_ghost, periodic) result(color)
        integer, intent(in) :: n, n_ghost
        logical, intent(in) :: periodic
        integer, allocatable :: color(:)       !! (N) colors 1, 2, ...

        integer :: j, p, r

        allocate (color(n))
        p = 2*n_ghost
        r = 0
        if (periodic) r = mod(n, p)
        do j = 1, n - r
            color(j) = mod(j - 1, p) + 1
        end do
        do j = n - r + 1, n
            color(j) = p + j - (n - r)
        end do
    end function colors_of

    !> dL/dQ at the state `q` (its ghost cells are set here), and the
    !> Jacobians of the fluxes through the ends with respect to the cells of
    !> `boundary_cells`; `ok` is .false. if the flux has no analytic Jacobian
    !> or the differences met face states that are not positive.
    pure subroutine residual_jacobian(q, n, n_ghost, widths, gamma, scheme, left_kind, &
                                      right_kind, left_state, right_state, method, jacobian, &
                                      end_jacobian, ok)
        integer, intent(in) :: n                          !! number of cells N
        integer, intent(in) :: n_ghost                    !! ghost cells on each side, g
        real(wp), intent(in) :: q(:, 1 - n_ghost:)        !! (3, 1-g : N+g) state
        real(wp), intent(in) :: widths(1 - n_ghost:)      !! (1-g : N+g) widths
        real(wp), intent(in) :: gamma                     !! ratio of specific heats
        type(scheme_options_t), intent(in) :: scheme      !! flux and reconstruction
        integer, intent(in) :: left_kind, right_kind      !! boundary conditions
        real(wp), intent(in) :: left_state(3)             !! Dirichlet state at x_min
        real(wp), intent(in) :: right_state(3)            !! Dirichlet state at x_max
        integer, intent(in) :: method                     !! jacobian_* constant
        type(block_band_t), intent(out) :: jacobian       !! dL/dQ, N x N blocks
        real(wp), allocatable, intent(out) :: end_jacobian(:, :, :, :)
        !! (3, 3, size(boundary_cells), 2): dF(x_min)/dq_c and dF(x_max)/dq_c
        logical, intent(out) :: ok                        !! whether it was computed

        real(wp), allocatable :: work(:, :)
        integer, allocatable :: first_column(:), first_row(:), cells(:)
        logical :: periodic

        periodic = left_kind == boundary_periodic .and. right_kind == boundary_periodic
        call band_envelope(n, n_ghost, periodic, first_column, first_row)
        call new_block_band(3, n, first_column, first_row, jacobian)
        cells = boundary_cells(n, n_ghost)
        allocate (end_jacobian(3, 3, size(cells), 2))
        end_jacobian = 0.0_wp
        allocate (work(3, 1 - n_ghost:n + n_ghost))
        work = q
        call apply_boundary(work, n, n_ghost, left_kind, right_kind, left_state, right_state)
        if (method == jacobian_analytic) then
            call analytic(jacobian, end_jacobian, ok)
        else
            call differences(jacobian, end_jacobian, ok)
        end if

    contains

        ! (Internal pure procedures may not change variables of their host,
        ! so the matrices they fill are arguments.)

        !> The analytic Jacobian of the first-order scheme.
        pure subroutine analytic(jac, ends, ok)
            type(block_band_t), intent(inout) :: jac
            real(wp), intent(inout) :: ends(:, :, :, :)
            logical, intent(out) :: ok

            real(wp) :: d_left(3, 3), d_right(3, 3), map_left(3, 3), map_right(3, 3)
            integer :: f, cell_left, cell_right

            do f = 0, n
                call flux_jacobians(work(:, f), work(:, f + 1), gamma, scheme%flux, d_left, &
                                    d_right, ok)
                if (.not. ok) return
                call source_of(f, cell_left, map_left)
                call source_of(f + 1, cell_right, map_right)
                call add_face(jac, ends, f, cell_left, matmul(d_left, map_left))
                call add_face(jac, ends, f, cell_right, matmul(d_right, map_right))
            end do
        end subroutine analytic

        !> The Jacobian by forward differences with coloring.
        pure subroutine differences(jac, ends, ok)
            type(block_band_t), intent(inout) :: jac
            real(wp), intent(inout) :: ends(:, :, :, :)
            logical, intent(out) :: ok

            real(wp), allocatable :: perturbed(:, :), base(:, :), changed(:, :), steps(:, :)
            real(wp) :: scales(3), column(3, 3), map(3, 3)
            integer, allocatable :: color(:), depends(:, :)
            integer :: c, k, j, f, d, attempt

            allocate (perturbed(3, 1 - n_ghost:n + n_ghost), base(3, 0:n), changed(3, 0:n), &
                      steps(3, n), depends(2*n_ghost, 0:n))
            call face_fluxes(work, n, n_ghost, widths, gamma, scheme, base, ok)
            if (.not. ok) return
            scales = newton_scales(work(:, 1:n), gamma)
            do j = 1, n
                steps(:, j) = sqrt(epsilon(1.0_wp))*max(abs(work(:, j)), 1.0e-3_wp*scales)
            end do
            color = colors_of(n, n_ghost, periodic)
            ! The cells on which each flux depends (0 for a Dirichlet state).
            do f = 0, n
                do d = 1, 2*n_ghost
                    call source_of(f - n_ghost + d, depends(d, f), map)
                end do
            end do

            do c = 1, maxval(color)
                if (.not. any(color == c)) cycle
                do k = 1, 3
                    ! Component k of the cells of color c, forward, or backward
                    ! if forward leaves the admissible states.
                    do attempt = 1, 2
                        perturbed = work
                        do j = 1, n
                            if (color(j) == c) perturbed(k, j) = work(k, j) + steps(k, j)
                        end do
                        call apply_boundary(perturbed, n, n_ghost, left_kind, right_kind, &
                                            left_state, right_state)
                        call face_fluxes(perturbed, n, n_ghost, widths, gamma, scheme, changed, ok)
                        if (ok) exit
                        do j = 1, n
                            if (color(j) == c) steps(k, j) = -steps(k, j)
                        end do
                    end do
                    if (.not. ok) return
                    do f = 0, n
                        ! The one cell of color c on which this flux depends.
                        j = 0
                        do d = 1, 2*n_ghost
                            if (depends(d, f) >= 1) then
                                if (color(depends(d, f)) == c) j = depends(d, f)
                            end if
                        end do
                        if (j == 0) cycle
                        column = 0.0_wp
                        column(:, k) = (changed(:, f) - base(:, f))/steps(k, j)
                        call add_face(jac, ends, f, j, column)
                    end do
                end do
            end do
        end subroutine differences

        !> The cell inside that the cell (or ghost cell) j stands for, and the
        !> map from it; cell 0 if it is a Dirichlet state.
        pure subroutine source_of(j, cell, map)
            integer, intent(in) :: j
            integer, intent(out) :: cell
            real(wp), intent(out) :: map(3, 3)

            integer :: kind, k

            map = 0.0_wp
            do k = 1, 3
                map(k, k) = 1.0_wp
            end do
            if (j >= 1 .and. j <= n) then
                cell = j
                return
            end if
            kind = merge(left_kind, right_kind, j < 1)
            select case (kind)
            case (boundary_transmissive)
                cell = merge(1, n, j < 1)
            case (boundary_reflective)
                cell = merge(1 - j, 2*n + 1 - j, j < 1)
                map(2, 2) = -1.0_wp
            case (boundary_periodic)
                cell = merge(j + n, j - n, j < 1)
            case default
                cell = 0
                map = 0.0_wp
            end select
        end subroutine source_of

        !> Adds `block` = a part of dF_(f+1/2)/dq_j to the rows f and f + 1 of
        !> dL/dQ and, at the ends, to the Jacobians of the end fluxes; nothing
        !> for a Dirichlet state (j = 0).
        pure subroutine add_face(jac, ends, f, j, block)
            type(block_band_t), intent(inout) :: jac
            real(wp), intent(inout) :: ends(:, :, :, :)
            integer, intent(in) :: f, j
            real(wp), intent(in) :: block(3, 3)

            integer :: e
            logical :: inside

            if (j < 1) return
            if (f >= 1) call add_block(jac, f, j, -block/widths(f), inside)
            if (f + 1 <= n) call add_block(jac, f + 1, j, block/widths(f + 1), inside)
            if (f == 0 .or. f == n) then
                do e = 1, size(cells)
                    if (cells(e) /= j) cycle
                    if (f == 0) ends(:, :, e, 1) = ends(:, :, e, 1) + block
                    if (f == n) ends(:, :, e, 2) = ends(:, :, e, 2) + block
                end do
            end if
        end subroutine add_face

    end subroutine residual_jacobian

end module sod1d_residual_jacobian
