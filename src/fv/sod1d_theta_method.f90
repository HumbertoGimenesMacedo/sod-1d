!> Implicit steps: the theta-method solved by Newton's method.
!>
!> A step from Q^n to Q^(n+1) solves
!>
!>     R(Q) = Q - Q^n - dt [theta L(Q) + (1 - theta) L(Q^n)] = 0,
!>
!> backward Euler for theta = 1 and the trapezoidal rule (Crank-Nicolson) for
!> theta = 1/2, both A-stable, so the step is not limited by the CFL number
!> for stability. Newton's method starts from Q^(0) = Q^n and iterates
!>
!>     (I - theta dt dL/dQ(Q^(k))) d^(k) = -R(Q^(k)),
!>     Q^(k+1) = Q^(k) + lambda_k d^(k),
!>
!> with lambda_k = 1, halved (at most 10 times) while Q^(k+1) would not be
!> admissible. It stops when the scaled residual max_(j,c) |R_cj| / W_c is at
!> most the tolerance (`newton_scales` of `sod1d_residual_jacobian` gives
!> W). The last iterate Q* then gives
!>
!>     Q^(n+1) = Q^n + dt [theta L(Q*) + (1 - theta) L(Q^n)] = Q* - R(Q*),
!>
!> a step in conservation form, whose fluxes through the ends are those of
!> L(Q*) and L(Q^n): the conservation defect of the diagnostics stays at
!> rounding, while Q^(n+1) differs from Q* by less than the tolerance.
!>
!> The linearized theta-method takes the first Newton iterate as the step,
!> Q^(n+1) = Q^n + d^(0), with (I - theta dt dL/dQ(Q^n)) d^(0) = dt L(Q^n):
!> one Jacobian and one linear solve per step. Its fluxes through the ends
!> are linearized too, dt [F(Q^n) + theta dF/dQ(Q^n) d^(0)], which keeps the
!> conservation at rounding. It is not a differentiable function of the
!> parameters without second derivatives of L, so the differentiable mode
!> refuses it.
module sod1d_theta_method
    use sod1d_kinds, only: wp
    use sod1d_block_banded, only: block_band_t, factor, solve
    use sod1d_boundary, only: apply_boundary
    use sod1d_spatial_operator, only: scheme_options_t, spatial_residual
    use sod1d_residual_jacobian, only: residual_jacobian, boundary_cells, newton_scales, &
                                       jacobian_analytic
    use sod1d_time_step_control, only: admissible
    implicit none(type, external)
    private

    public :: theta_step, scaled_norm

    !> Outcomes of a step.
    integer, parameter, public :: newton_converged = 0, newton_not_converged = 1, &
                                  newton_not_positive = 2, newton_singular = 3, &
                                  newton_no_jacobian = 4

    !> Parameters of the implicit steps.
    type, public :: theta_options_t
        real(wp) :: theta = 1.0_wp                !! theta, in [1/2, 1]
        real(wp) :: tolerance = 1.0e-10_wp        !! of the scaled residual
        integer :: max_iterations = 25            !! Newton iterations of a step
        logical :: linearized = .false.           !! one Newton iteration per step
        integer :: jacobian = jacobian_analytic   !! jacobian_* constant
    end type theta_options_t

    !> What happened in a step.
    type, public :: newton_report_t
        integer :: status = newton_converged      !! newton_* constant
        integer :: iterations = 0                 !! Newton iterations, linear solves
        real(wp), allocatable :: residuals(:)     !! scaled residuals of the iterates
    end type newton_report_t

contains

    !> max_(j,c) |r_cj| / W_c.
    pure function scaled_norm(r, scales) result(norm)
        real(wp), intent(in) :: r(:, :)       !! (3, N)
        real(wp), intent(in) :: scales(3)     !! W, positive
        real(wp) :: norm

        integer :: c

        norm = 0.0_wp
        do c = 1, 3
            norm = max(norm, maxval(abs(r(c, :)))/scales(c))
        end do
    end function scaled_norm

    !> One implicit step of length dt from the state `q` (Q^n, with room for
    !> its ghost cells), whose residual L(Q^n) and end fluxes are given.
    pure subroutine theta_step(q, n, n_ghost, widths, gamma, scheme, left_kind, right_kind, &
                               left_state, right_state, residual_old, end_fluxes_old, dt, &
                               options, q_new, step_flux, report)
        integer, intent(in) :: n                          !! number of cells N
        integer, intent(in) :: n_ghost                    !! ghost cells on each side, g
        real(wp), intent(in) :: q(:, 1 - n_ghost:)        !! (3, 1-g : N+g) Q^n
        real(wp), intent(in) :: widths(1 - n_ghost:)      !! (1-g : N+g) widths
        real(wp), intent(in) :: gamma                     !! ratio of specific heats
        type(scheme_options_t), intent(in) :: scheme      !! flux and reconstruction
        integer, intent(in) :: left_kind, right_kind      !! boundary conditions
        real(wp), intent(in) :: left_state(3)             !! Dirichlet state at x_min
        real(wp), intent(in) :: right_state(3)            !! Dirichlet state at x_max
        real(wp), intent(in) :: residual_old(:, :)        !! (3, N) L(Q^n)
        real(wp), intent(in) :: end_fluxes_old(:, :)      !! (3, 2) fluxes at the ends of Q^n
        real(wp), intent(in) :: dt                        !! time step
        type(theta_options_t), intent(in) :: options      !! theta and Newton's method
        real(wp), intent(out) :: q_new(:, :)              !! (3, N) Q^(n+1)
        real(wp), intent(out) :: step_flux(3)             !! integral of F(x_max) - F(x_min)
        type(newton_report_t), intent(out) :: report      !! outcome

        type(block_band_t) :: matrix
        real(wp), allocatable :: end_jacobian(:, :, :, :), work(:, :), explicit(:, :), r(:, :)
        real(wp), allocatable :: l_work(:, :), delta(:, :), trial(:, :)
        real(wp) :: ends(3, 2), scales(3), theta, lambda, identity(3, 3)
        integer, allocatable :: cells(:)
        integer :: iteration, i, k, c
        logical :: ok, positive

        allocate (work(3, 1 - n_ghost:n + n_ghost), explicit(3, n), r(3, n), l_work(3, n), &
                  delta(3, n), trial(3, n))
        theta = options%theta
        q_new = q(:, 1:n)
        step_flux = 0.0_wp
        allocate (report%residuals(0:options%max_iterations))
        report%residuals = 0.0_wp
        identity = 0.0_wp
        do k = 1, 3
            identity(k, k) = 1.0_wp
        end do
        scales = newton_scales(q(:, 1:n), gamma)
        explicit = q(:, 1:n) + dt*(1.0_wp - theta)*residual_old
        work = q
        cells = boundary_cells(n, n_ghost)

        do iteration = 0, options%max_iterations
            report%iterations = iteration
            if (iteration == 0) then
                l_work = residual_old
                ends = end_fluxes_old
            else
                call apply_boundary(work, n, n_ghost, left_kind, right_kind, left_state, &
                                    right_state)
                call spatial_residual(work, n, n_ghost, widths, gamma, scheme, l_work, ends, &
                                      positive)
                if (.not. positive) then
                    report%status = newton_not_positive
                    return
                end if
            end if
            r = work(:, 1:n) - explicit - dt*theta*l_work
            report%residuals(iteration) = scaled_norm(r, scales)
            if (report%residuals(iteration) <= options%tolerance) then
                ! Converged: the step in conservation form.
                q_new = explicit + dt*theta*l_work
                step_flux = dt*(theta*(ends(:, 2) - ends(:, 1)) + &
                                (1.0_wp - theta)*(end_fluxes_old(:, 2) - end_fluxes_old(:, 1)))
                report%status = merge(newton_converged, newton_not_positive, &
                                      admissible(q_new, gamma))
                return
            end if
            if (iteration == options%max_iterations) then
                report%status = newton_not_converged
                return
            end if

            ! The Newton matrix I - theta dt dL/dQ and the correction.
            call residual_jacobian(work, n, n_ghost, widths, gamma, scheme, left_kind, &
                                   right_kind, left_state, right_state, options%jacobian, &
                                   matrix, end_jacobian, ok)
            if (.not. ok) then
                report%status = newton_no_jacobian
                return
            end if
            matrix%lower = -theta*dt*matrix%lower
            matrix%upper = -theta*dt*matrix%upper
            do i = 1, n
                matrix%diagonal(:, :, i) = identity - theta*dt*matrix%diagonal(:, :, i)
            end do
            call factor(matrix, ok)
            if (.not. ok) then
                report%status = newton_singular
                return
            end if
            delta = -r
            call solve(matrix, delta)
            report%iterations = iteration + 1

            if (options%linearized) then
                ! The first iterate is the step; its fluxes through the ends
                ! are linearized at Q^n.
                q_new = q(:, 1:n) + delta
                step_flux = dt*(end_fluxes_old(:, 2) - end_fluxes_old(:, 1))
                do c = 1, size(cells)
                    step_flux = step_flux + theta*dt* &
                                matmul(end_jacobian(:, :, c, 2) - end_jacobian(:, :, c, 1), &
                                       delta(:, cells(c)))
                end do
                report%status = merge(newton_converged, newton_not_positive, &
                                      admissible(q_new, gamma))
                return
            end if

            ! Damped while the iterate would not be admissible.
            lambda = 1.0_wp
            do k = 0, 10
                trial = work(:, 1:n) + lambda*delta
                if (admissible(trial, gamma)) exit
                lambda = 0.5_wp*lambda
            end do
            if (.not. admissible(trial, gamma)) then
                report%status = newton_not_positive
                return
            end if
            work(:, 1:n) = trial
        end do
    end subroutine theta_step

end module sod1d_theta_method
