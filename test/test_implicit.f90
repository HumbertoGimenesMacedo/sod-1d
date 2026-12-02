!> Tests of the implicit steps: the Jacobians of the semi-discrete operator,
!> Newton's method and the theta-method in the simulation loop.
module test_implicit
    use sod1d_kinds, only: wp
    use sod1d_messages, only: message_list_t
    use sod1d_eos_ideal_gas, only: conservative_from_primitive, sound_speed, pressure
    use sod1d_mesh, only: mesh_t, build_mesh, spacing_uniform, spacing_sine
    use sod1d_boundary, only: apply_boundary, ghost_widths, boundary_transmissive, &
                              boundary_reflective, boundary_periodic, boundary_dirichlet
    use sod1d_numerical_flux, only: flux_options_t, flux_rusanov, flux_hll, flux_hllc, flux_roe, &
                                    flux_steger_warming, flux_van_leer
    use sod1d_reconstruction, only: reconstruction_options_t, reconstruction_constant, &
                                    reconstruction_muscl, variables_primitive, &
                                    variables_characteristic
    use sod1d_limiters, only: limiter_van_albada
    use sod1d_spatial_operator, only: scheme_options_t, spatial_residual
    use sod1d_block_banded, only: block_band_t, block_at
    use sod1d_residual_jacobian, only: residual_jacobian, jacobian_analytic, &
                                       jacobian_differences, boundary_cells, newton_scales, &
                                       colors_of
    use sod1d_theta_method, only: theta_options_t, newton_report_t, theta_step, &
                                  newton_converged
    use sod1d_config, only: simulation_config_t, validate_config
    use sod1d_simulation, only: simulation_options_t, simulation_result_t, run_simulation
    use testdrive, only: new_unittest, unittest_type, error_type, check, test_failed
    use test_utils, only: check_close
    implicit none(type, external)
    private

    public :: collect_implicit

    real(wp), parameter :: gamma = 1.4_wp
    real(wp), parameter :: pi = acos(-1.0_wp)

    !> Folder for the files of these tests, inside the build folder of fpm.
    character(len=*), parameter :: scratch = "build/sod1d_test_implicit"

    !> Pairs of boundary conditions of the Jacobian tests.
    integer, parameter :: boundary_pairs(2, 5) = reshape([ &
                                                         boundary_transmissive, &
                                                         boundary_transmissive, &
                                                         boundary_reflective, &
                                                         boundary_reflective, &
                                                         boundary_periodic, boundary_periodic, &
                                                         boundary_dirichlet, &
                                                         boundary_dirichlet, &
                                                         boundary_reflective, &
                                                         boundary_transmissive], [2, 5])

contains

    !> Collects the tests of this suite.
    subroutine collect_implicit(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

        testsuite = [ &
                    new_unittest("analytic Jacobians against differences", test_analytic), &
                    new_unittest("colored differences against single ones", test_coloring), &
                    new_unittest("colors of the cells", test_colors), &
                    new_unittest("Newton's method converges quadratically", test_newton), &
                    new_unittest("orders in time", test_time_order), &
                    new_unittest("Sod's problem with large steps", test_large_steps), &
                    new_unittest("linearized steps", test_linearized), &
                    new_unittest("differentiable mode", test_differentiable), &
                    new_unittest("restart with the theta-method", test_restart), &
                    new_unittest("failures of Newton's method", test_failures) &
                    ]
    end subroutine collect_implicit

    !> A smooth subsonic state on the cells of a mesh, with u between 0.25 and
    !> 0.45, away from the sonic points and the zeros of the eigenvalues where
    !> the split fluxes have kinks. (A subroutine, since an array assigned from
    !> a function result would lose the lower bound 1 - g.)
    pure subroutine smooth_state(mesh, n_ghost, q)
        type(mesh_t), intent(in) :: mesh
        integer, intent(in) :: n_ghost
        real(wp), allocatable, intent(out) :: q(:, :)     !! (3, 1-g : N+g)

        real(wp) :: x
        integer :: j

        allocate (q(3, 1 - n_ghost:mesh%n + n_ghost))
        q = 0.0_wp
        do j = 1, mesh%n
            x = mesh%centres(j)
            q(:, j) = conservative_from_primitive([1.0_wp + 0.3_wp*sin(2.0_wp*pi*x + 0.4_wp), &
                                                   0.35_wp + 0.1_wp*cos(2.0_wp*pi*x), &
                                                   1.0_wp + 0.2_wp*cos(2.0_wp*pi*x + 1.0_wp)], &
                                                  gamma)
        end do
    end subroutine smooth_state

    !> The dense copy of a block matrix.
    pure function dense_of(a) result(dense)
        type(block_band_t), intent(in) :: a
        real(wp), allocatable :: dense(:, :)

        integer :: i, j

        allocate (dense(3*a%n, 3*a%n))
        do j = 1, a%n
            do i = 1, a%n
                dense(3*i - 2:3*i, 3*j - 2:3*j) = block_at(a, i, j)
            end do
        end do
    end function dense_of

    !> The Dirichlet states of the Jacobian tests.
    pure function fixed_states() result(states)
        real(wp) :: states(3, 2)

        states(:, 1) = conservative_from_primitive([1.1_wp, 0.3_wp, 1.05_wp], gamma)
        states(:, 2) = conservative_from_primitive([0.9_wp, 0.4_wp, 0.95_wp], gamma)
    end function fixed_states

    !> Checks that the columns of a Jacobian telescope as L does:
    !> sum_i dx_i dL_i/dq_j = -(dF(x_max)/dq_j - dF(x_min)/dq_j).
    subroutine check_telescoping(error, jacobian, end_jacobian, widths, n, n_ghost, label)
        type(error_type), allocatable, intent(out) :: error
        real(wp), intent(in) :: jacobian(:, :)              !! (3N, 3N) dense
        real(wp), intent(in) :: end_jacobian(:, :, :, :)    !! (3, 3, cells, 2)
        real(wp), intent(in) :: widths(:)                   !! (N)
        integer, intent(in) :: n, n_ghost
        character(len=*), intent(in) :: label

        real(wp), allocatable :: sums(:, :)
        integer, allocatable :: cells(:)
        integer :: i, e

        cells = boundary_cells(n, n_ghost)
        allocate (sums(3, 3*n))
        sums = 0.0_wp
        do i = 1, n
            sums = sums + widths(i)*jacobian(3*i - 2:3*i, :)
        end do
        do e = 1, size(cells)
            sums(:, 3*cells(e) - 2:3*cells(e)) = sums(:, 3*cells(e) - 2:3*cells(e)) + &
                                                 end_jacobian(:, :, e, 2) - end_jacobian(:, :, e, 1)
        end do
        call check_close(error, sums, 0.0_wp*sums, 0.0_wp, &
                         1.0e-13_wp*maxval(abs(jacobian))*maxval(widths), label//": telescoping")
    end subroutine check_telescoping

    !> The analytic Jacobian of the first-order scheme equals the one by
    !> forward differences to 1e-6 of its largest entry, for the fluxes of
    !> Rusanov, HLL, Steger-Warming and van Leer, on a sine mesh of 9 cells
    !> with transmissive, reflective, periodic, Dirichlet and mixed boundaries;
    !> so do the Jacobians of the fluxes through the ends, and both telescope.
    subroutine test_analytic(error)
        type(error_type), allocatable, intent(out) :: error

        integer, parameter :: n = 9, fluxes(4) = [flux_rusanov, flux_hll, flux_steger_warming, &
                                                  flux_van_leer]
        type(mesh_t) :: mesh
        type(scheme_options_t) :: scheme
        type(block_band_t) :: analytic, differences
        real(wp), allocatable :: q(:, :), widths(:), analytic_ends(:, :, :, :)
        real(wp), allocatable :: difference_ends(:, :, :, :), dense(:, :)
        real(wp) :: states(3, 2)
        integer :: f, b
        logical :: ok
        character(len=:), allocatable :: label

        call build_mesh(0.0_wp, 1.0_wp, n, spacing_sine, 0.3_wp, mesh)
        call smooth_state(mesh, 1, q)
        states = fixed_states()
        do b = 1, size(boundary_pairs, 2)
            widths = ghost_widths(mesh%widths, 1, boundary_pairs(1, b), boundary_pairs(2, b))
            do f = 1, size(fluxes)
                label = "flux "//achar(48 + fluxes(f))//", boundaries "//achar(48 + b)
                scheme = scheme_options_t(flux_options_t(fluxes(f)), reconstruction_options_t())
                call residual_jacobian(q, n, 1, widths, gamma, scheme, boundary_pairs(1, b), &
                                       boundary_pairs(2, b), states(:, 1), states(:, 2), &
                                       jacobian_analytic, analytic, analytic_ends, ok)
                call check(error, ok, label//": analytic Jacobian")
                if (allocated(error)) return
                call residual_jacobian(q, n, 1, widths, gamma, scheme, boundary_pairs(1, b), &
                                       boundary_pairs(2, b), states(:, 1), states(:, 2), &
                                       jacobian_differences, differences, difference_ends, ok)
                call check(error, ok, label//": differences")
                if (allocated(error)) return
                dense = dense_of(analytic)
                call check_close(error, dense_of(differences), dense, 0.0_wp, &
                                 1.0e-6_wp*maxval(abs(dense)), label//": dL/dQ")
                if (allocated(error)) return
                call check_close(error, reshape(difference_ends, [size(difference_ends)]), &
                                 reshape(analytic_ends, [size(analytic_ends)]), 0.0_wp, &
                                 1.0e-6_wp*maxval(abs(analytic_ends)), label//": end fluxes")
                if (allocated(error)) return
                call check_telescoping(error, dense, analytic_ends, mesh%widths, n, 1, &
                                       label//", analytic")
                if (allocated(error)) return
                call check_telescoping(error, dense_of(differences), difference_ends, &
                                       mesh%widths, n, 1, label//", differences")
                if (allocated(error)) return
            end do
        end do
        ! Fluxes without analytic Jacobians are refused.
        scheme = scheme_options_t(flux_options_t(flux_hllc), reconstruction_options_t())
        call residual_jacobian(q, n, 1, widths, gamma, scheme, boundary_transmissive, &
                               boundary_transmissive, states(:, 1), states(:, 2), &
                               jacobian_analytic, analytic, analytic_ends, ok)
        if (ok) call test_failed(error, "the HLLC flux has an analytic Jacobian")
    end subroutine test_analytic

    !> The Jacobian by differences with coloring equals the one by single
    !> differences of L, column by column with the same steps, to 1e-6 of its
    !> largest entry, for MUSCL (primitive variables with HLLC, characteristic
    !> variables with Roe's flux) on 9 to 14 cells and constant reconstruction
    !> with HLLC on 7: the single differences are exactly zero outside the
    !> envelope of the band, corners included, and both telescope.
    subroutine test_coloring(error)
        type(error_type), allocatable, intent(out) :: error

        integer, parameter :: sizes(5) = [13, 14, 10, 9, 11]
        type(mesh_t) :: mesh
        type(scheme_options_t) :: scheme
        type(block_band_t) :: colored
        real(wp), allocatable :: q(:, :), widths(:), ends(:, :, :, :), single(:, :), dense(:, :)
        real(wp), allocatable :: perturbed(:, :), base(:, :), changed(:, :)
        real(wp) :: states(3, 2), base_ends(3, 2), changed_ends(3, 2), scales(3), step
        integer :: s, b, n, g, i, j, k, distance
        logical :: ok, positive
        character(len=:), allocatable :: label

        states = fixed_states()
        do s = 1, 3
            select case (s)
            case (1)
                scheme = scheme_options_t(flux_options_t(flux_hllc), &
                                          reconstruction_options_t(reconstruction_muscl, &
                                                                   variables_primitive, &
                                                                   limiter_van_albada))
            case (2)
                scheme = scheme_options_t(flux_options_t(flux_roe), &
                                          reconstruction_options_t(reconstruction_muscl, &
                                                                   variables_characteristic, &
                                                                   limiter_van_albada))
            case (3)
                scheme = scheme_options_t(flux_options_t(flux_hllc), reconstruction_options_t())
            end select
            g = merge(1, 2, s == 3)
            do b = 1, size(boundary_pairs, 2)
                n = merge(7, sizes(b), s == 3)
                label = "scheme "//achar(48 + s)//", boundaries "//achar(48 + b)
                call build_mesh(0.0_wp, 1.0_wp, n, spacing_sine, -0.2_wp, mesh)
                call smooth_state(mesh, g, q)
                widths = ghost_widths(mesh%widths, g, boundary_pairs(1, b), boundary_pairs(2, b))
                call residual_jacobian(q, n, g, widths, gamma, scheme, boundary_pairs(1, b), &
                                       boundary_pairs(2, b), states(:, 1), states(:, 2), &
                                       jacobian_differences, colored, ends, ok)
                call check(error, ok, label//": colored differences")
                if (allocated(error)) return

                ! Single differences of L, with the steps of the colored ones.
                allocate (single(3*n, 3*n), base(3, n), changed(3, n))
                perturbed = q
                call apply_boundary(perturbed, n, g, boundary_pairs(1, b), boundary_pairs(2, b), &
                                    states(:, 1), states(:, 2))
                call spatial_residual(perturbed, n, g, widths, gamma, scheme, base, base_ends, &
                                      positive)
                scales = newton_scales(q(:, 1:n), gamma)
                do j = 1, n
                    do k = 1, 3
                        step = sqrt(epsilon(1.0_wp))*max(abs(q(k, j)), 1.0e-3_wp*scales(k))
                        perturbed = q
                        perturbed(k, j) = q(k, j) + step
                        call apply_boundary(perturbed, n, g, boundary_pairs(1, b), &
                                            boundary_pairs(2, b), states(:, 1), states(:, 2))
                        call spatial_residual(perturbed, n, g, widths, gamma, scheme, changed, &
                                              changed_ends, positive)
                        single(:, 3*(j - 1) + k) = reshape((changed - base)/step, [3*n])
                    end do
                end do
                dense = dense_of(colored)
                call check_close(error, dense, single, 0.0_wp, 1.0e-6_wp*maxval(abs(single)), &
                                 label//": dL/dQ")
                if (allocated(error)) return
                do j = 1, n
                    do i = 1, n
                        distance = abs(i - j)
                        if (boundary_pairs(1, b) == boundary_periodic) &
                            distance = min(distance, n - distance)
                        if (distance <= g) cycle
                        call check(error, all(single(3*i - 2:3*i, 3*j - 2:3*j) == 0.0_wp), &
                                   label//": a block outside the band is not zero")
                        if (allocated(error)) return
                    end do
                end do
                call check_telescoping(error, dense, ends, mesh%widths, n, g, label)
                if (allocated(error)) return
                deallocate (single, base, changed)
            end do
        end do
    end subroutine test_coloring

    !> Cells of the same color are at least 2 g apart, also across the ends
    !> with periodic boundaries, with 2 g colors and r = N mod 2 g more.
    subroutine test_colors(error)
        type(error_type), allocatable, intent(out) :: error

        integer, allocatable :: color(:)
        integer :: g, n, i, j, distance
        logical :: periodic, separated

        do g = 1, 2
            do n = 1, 17
                do i = 0, 1
                    periodic = i == 1
                    color = colors_of(n, g, periodic)
                    separated = .true.
                    do j = 1, n
                        do distance = 1, 2*g - 1
                            if (j + distance <= n) &
                                separated = separated .and. color(j) /= color(j + distance)
                            if (periodic .and. j + distance > n .and. j + distance - n < j) &
                                separated = separated .and. &
                                            color(j) /= color(j + distance - n)
                        end do
                    end do
                    call check(error, separated, "cells of the same color are too close")
                    if (allocated(error)) return
                    call check(error, maxval(color) == merge(2*g + mod(n, 2*g), &
                                                             min(n, 2*g), periodic), &
                               "number of colors")
                    if (allocated(error)) return
                end do
            end do
        end do
    end subroutine test_colors

    !> One backward Euler step of Sod's problem on 100 cells at the CFL
    !> number 5 with the HLL flux: Newton's method with the analytic Jacobian
    !> converges quadratically to the tolerance 1e-13 (residuals r_k <= 10
    !> r_(k-1)^2 once r_(k-1) <= 1e-2), the step is conservative to rounding,
    !> and Newton's method with the differences converges to the same state;
    !> the iterations stop at the first residual below the tolerance.
    subroutine test_newton(error)
        integer, parameter :: n = 100
        type(error_type), allocatable, intent(out) :: error

        type(mesh_t) :: mesh
        type(scheme_options_t) :: scheme
        type(theta_options_t) :: options
        type(newton_report_t) :: report, report_differences
        real(wp), allocatable :: q(:, :), widths(:), residual(:, :), q_new(:, :), q_other(:, :)
        real(wp) :: ends(3, 2), step_flux(3), other_flux(3), no_state(3), dt, balance(3)
        integer :: j, k
        logical :: positive

        no_state = 0.0_wp
        call build_mesh(0.0_wp, 1.0_wp, n, spacing_uniform, 0.0_wp, mesh)
        allocate (q(3, 0:n + 1), residual(3, n), q_new(3, n), q_other(3, n))
        do j = 1, n
            if (mesh%centres(j) < 0.5_wp) then
                q(:, j) = conservative_from_primitive([1.0_wp, 0.0_wp, 1.0_wp], gamma)
            else
                q(:, j) = conservative_from_primitive([0.125_wp, 0.0_wp, 0.1_wp], gamma)
            end if
        end do
        widths = ghost_widths(mesh%widths, 1, boundary_transmissive, boundary_transmissive)
        call apply_boundary(q, n, 1, boundary_transmissive, boundary_transmissive, no_state, &
                            no_state)
        scheme = scheme_options_t(flux_options_t(flux_hll), reconstruction_options_t())
        call spatial_residual(q, n, 1, widths, gamma, scheme, residual, ends, positive)
        dt = 5.0_wp*mesh%widths(1)/sound_speed(1.0_wp, 1.0_wp, gamma)
        options%tolerance = 1.0e-13_wp

        call theta_step(q, n, 1, widths, gamma, scheme, boundary_transmissive, &
                        boundary_transmissive, no_state, no_state, residual, ends, dt, options, &
                        q_new, step_flux, report)
        call check(error, report%status == newton_converged .and. report%iterations <= 6, &
                   "Newton's method did not converge in 6 iterations")
        if (allocated(error)) return
        do k = 1, report%iterations
            if (report%residuals(k - 1) > 1.0e-2_wp) cycle
            call check(error, report%residuals(k) <= 10.0_wp*report%residuals(k - 1)**2, &
                       "the convergence is not quadratic")
            if (allocated(error)) return
        end do
        do k = 1, 3
            balance(k) = sum(mesh%widths*(q_new(k, :) - q(k, 1:n))) + step_flux(k)
        end do
        call check_close(error, balance, [0.0_wp, 0.0_wp, 0.0_wp], 0.0_wp, 1.0e-15_wp, &
                         "conservation of the step")
        if (allocated(error)) return

        options%jacobian = jacobian_differences
        call theta_step(q, n, 1, widths, gamma, scheme, boundary_transmissive, &
                        boundary_transmissive, no_state, no_state, residual, ends, dt, options, &
                        q_other, other_flux, report_differences)
        call check(error, report_differences%status == newton_converged .and. &
                   report_differences%iterations <= report%iterations + 1, &
                   "Newton's method with the differences")
        if (allocated(error)) return
        call check_close(error, q_other, q_new, 0.0_wp, 1.0e-12_wp, "the same state")
        if (allocated(error)) return

        ! The default tolerance, 1e-10, stops at the first residual below it.
        options = theta_options_t()
        call theta_step(q, n, 1, widths, gamma, scheme, boundary_transmissive, &
                        boundary_transmissive, no_state, no_state, residual, ends, dt, options, &
                        q_other, other_flux, report_differences)
        k = report_differences%iterations
        call check(error, k >= 1, "no iteration")
        if (allocated(error)) return
        call check(error, report_differences%residuals(k) <= options%tolerance .and. &
                   report_differences%residuals(k - 1) > options%tolerance, "stopping rule")
    end subroutine test_newton

    !> Validates and runs a case without files; `messages` receives the
    !> problems that stopped it, if present.
    subroutine run_case(error, config, result, folder, restart_file, messages)
        type(error_type), allocatable, intent(out) :: error
        type(simulation_config_t), intent(in) :: config
        type(simulation_result_t), intent(out) :: result
        character(len=*), intent(in), optional :: folder
        character(len=*), intent(in), optional :: restart_file
        type(message_list_t), intent(out), optional :: messages

        type(simulation_config_t) :: case_config
        type(simulation_options_t) :: options
        type(message_list_t) :: problems

        case_config = config
        case_config%output%log_every = 0
        options%verbose = .false.
        options%write_files = present(folder)
        if (present(folder)) case_config%output%folder = folder
        if (present(restart_file)) options%restart_file = restart_file
        call validate_config(case_config, problems)
        if (problems%count() > 0) then
            call test_failed(error, "invalid test case: "//problems%get(1))
            return
        end if
        call run_simulation(case_config, options, result, problems)
        if (present(messages)) then
            messages = problems
        else if (problems%count() > 0) then
            call test_failed(error, "the run failed: "//problems%get(1))
        end if
    end subroutine run_case

    !> The L1 distance between the densities of two runs on the same mesh.
    pure function density_distance(a, b) result(distance)
        type(simulation_result_t), intent(in) :: a, b
        real(wp) :: distance

        distance = sum(a%mesh%widths*abs(a%q(1, :) - b%q(1, :)))
    end function density_distance

    !> L1 error of the density at the final time.
    pure function density_error(result) result(e)
        type(simulation_result_t), intent(in) :: result
        real(wp) :: e

        e = result%record%snapshots(size(result%record%snapshots))%errors(1, 1)
    end function density_error

    !> The density wave on 40 cells to t = 0.25 with 10, 20 and 40 prescribed
    !> steps, against SSP-RK3 with 2000 steps on the same mesh: the observed
    !> orders in time are close to 1 for theta = 1 and to 2 for theta = 1/2,
    !> with constant reconstruction and the analytic Jacobian and with MUSCL
    !> and the differences, by Newton's method and by the linearized steps.
    subroutine test_time_order(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(simulation_result_t) :: reference, result
        real(wp) :: errors(3), orders(2)
        integer :: s, i, j, k
        real(wp), parameter :: thetas(2) = [1.0_wp, 0.5_wp], expected(2) = [1.0_wp, 2.0_wp]

        do s = 1, 2
            config = simulation_config_t()
            config%initial_condition%problem = "density_wave"
            config%boundary%left = "periodic"
            config%boundary%right = "periodic"
            config%mesh%n_cells = 40
            config%time%t_final = 0.25_wp
            if (s == 2) then
                config%scheme%reconstruction = "muscl"
                config%scheme%flux = "hllc"
            end if
            config%time%integrator = "ssp_rk3"
            config%time%dt = config%time%t_final/2000.0_wp
            call run_case(error, config, reference)
            if (allocated(error)) return
            config%time%integrator = "theta"
            do j = 1, 2
                config%time%linearized = j == 2
                do i = 1, 2
                    config%time%theta = thetas(i)
                    do k = 1, 3
                        config%time%dt = config%time%t_final/(10.0_wp*2**(k - 1))
                        call run_case(error, config, result)
                        if (allocated(error)) return
                        errors(k) = density_distance(result, reference)
                    end do
                    orders = log(errors(1:2)/errors(2:3))/log(2.0_wp)
                    call check(error, all(abs(orders - expected(i)) < 0.15_wp), &
                               "observed orders in time")
                    if (allocated(error)) return
                end do
            end do
        end do
    end subroutine test_time_order

    !> Sod's problem on 200 cells by backward Euler at the CFL number 10 runs
    !> to the end without halved steps, positive, conservative to rounding,
    !> with at most 6 Newton iterations per step, and with an error of the
    !> density less than 3 times that of the explicit scheme at the CFL number
    !> 0.8; a prescribed step at the CFL number 6 is accepted.
    subroutine test_large_steps(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(simulation_result_t) :: result
        real(wp) :: explicit, implicit

        config = simulation_config_t()
        config%mesh%n_cells = 200
        call run_case(error, config, result)
        if (allocated(error)) return
        explicit = density_error(result)

        config%time%integrator = "theta"
        config%time%cfl = 10.0_wp
        call run_case(error, config, result)
        if (allocated(error)) return
        implicit = density_error(result)
        call check(error, result%record%halvings == 0 .and. all(result%minima > 0.0_wp), &
                   "halved steps or not positive")
        if (allocated(error)) return
        call check_close(error, result%defect, [0.0_wp, 0.0_wp, 0.0_wp], 0.0_wp, 1.0e-13_wp, &
                         "conservation defect")
        if (allocated(error)) return
        call check(error, result%record%largest_newton <= 6 .and. &
                   result%record%newton_iterations <= 6*result%record%steps, &
                   "Newton iterations")
        if (allocated(error)) return
        call check(error, implicit > explicit .and. implicit < 3.0_wp*explicit, &
                   "error of the density")
        if (allocated(error)) return

        config%time%dt = 6.0_wp*config%mesh%x_max/(config%mesh%n_cells* &
                                                   sound_speed(1.0_wp, 1.0_wp, gamma))
        call run_case(error, config, result)
        if (allocated(error)) return
        call check(error, result%completed .and. result%record%max_cfl > 6.0_wp, &
                   "a prescribed step above the explicit limit")
    end subroutine test_large_steps

    !> The linearized theta-method (one Newton iteration per step) on Sod's
    !> problem is conservative to rounding: backward Euler at the CFL number 2
    !> with constant reconstruction, whose solution differs from the Newton
    !> solution by less than a tenth of its error, and theta = 1/2 at the CFL
    !> number 1 with MUSCL and the differences, whose error is within 50 % of
    !> that of the Newton solution: the two differ at the shock by about half
    !> the error.
    subroutine test_linearized(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(simulation_result_t) :: newton, linearized
        integer :: s

        do s = 1, 2
            config = simulation_config_t()
            config%mesh%n_cells = 200
            config%time%integrator = "theta"
            config%time%cfl = 2.0_wp
            if (s == 2) then
                config%scheme%reconstruction = "muscl"
                config%scheme%flux = "hllc"
                config%time%theta = 0.5_wp
                config%time%cfl = 1.0_wp
            end if
            call run_case(error, config, newton)
            if (allocated(error)) return
            config%time%linearized = .true.
            call run_case(error, config, linearized)
            if (allocated(error)) return
            call check(error, linearized%record%newton_iterations == linearized%record%steps, &
                       "one Newton iteration per step")
            if (allocated(error)) return
            call check_close(error, linearized%defect, [0.0_wp, 0.0_wp, 0.0_wp], 0.0_wp, &
                             1.0e-13_wp, "conservation defect")
            if (allocated(error)) return
            if (s == 1) then
                call check(error, density_distance(newton, linearized) < &
                           0.1_wp*density_error(newton), "distance to the Newton solution")
            else
                call check(error, abs(density_error(linearized) - density_error(newton)) < &
                           0.5_wp*density_error(newton), "error of the linearized steps")
            end if
            if (allocated(error)) return
        end do
    end subroutine test_linearized

    !> Sod's problem in the differentiable mode with the trapezoidal rule,
    !> MUSCL, the HLLC flux and the differences, at prescribed steps of CFL
    !> number about 1, runs to the end with an error within 2 % of that of
    !> the exploratory mode with the same steps.
    subroutine test_differentiable(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(simulation_result_t) :: result
        real(wp) :: exploratory

        config = simulation_config_t()
        config%mesh%n_cells = 100
        config%scheme%reconstruction = "muscl"
        config%scheme%flux = "hllc"
        config%time%integrator = "theta"
        config%time%theta = 0.5_wp
        config%time%dt = 0.008_wp
        call run_case(error, config, result)
        if (allocated(error)) return
        exploratory = density_error(result)
        config%scheme%mode = "differentiable"
        config%scheme%smoothing = 1.0e-3_wp
        call run_case(error, config, result)
        if (allocated(error)) return
        call check(error, result%completed .and. result%record%halvings == 0, &
                   "the run did not complete")
        if (allocated(error)) return
        call check_close(error, density_error(result), exploratory, 0.02_wp, 0.0_wp, &
                         "error of the differentiable mode")
    end subroutine test_differentiable

    !> A run of backward Euler stopped by time.max_steps and restarted from
    !> its checkpoint ends with the state, the counters (Newton iterations
    !> included) and the accumulated values of the run that was not stopped,
    !> bit for bit.
    subroutine test_restart(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(simulation_result_t) :: continuous, stopped, restarted
        type(message_list_t) :: messages

        config = simulation_config_t()
        config%mesh%n_cells = 100
        config%time%integrator = "theta"
        config%time%cfl = 5.0_wp
        config%output%n_snapshots = 3
        call run_case(error, config, continuous, scratch//"/continuous")
        if (allocated(error)) return

        config%time%max_steps = 7
        config%output%checkpoint_every = 3
        call run_case(error, config, stopped, scratch//"/restarted", messages=messages)
        if (allocated(error)) return
        call check(error, messages%count() == 1 .and. stopped%record%steps == 7, &
                   "the run was not stopped by time.max_steps")
        if (allocated(error)) return

        config%time%max_steps = 1000000
        call run_case(error, config, restarted, scratch//"/restarted", &
                      scratch//"/restarted/checkpoint.bin")
        if (allocated(error)) return
        call check(error, restarted%record%steps == continuous%record%steps .and. &
                   restarted%record%newton_iterations == &
                   continuous%record%newton_iterations .and. &
                   restarted%record%largest_newton == continuous%record%largest_newton .and. &
                   restarted%info%restarted, "counters")
        if (allocated(error)) return
        call check_close(error, restarted%q, continuous%q, 0.0_wp, 0.0_wp, "final state")
        if (allocated(error)) return
        call check_close(error, [restarted%record%t, restarted%record%max_cfl, &
                                 restarted%record%boundary_flux, restarted%record%minima], &
                         [continuous%record%t, continuous%record%max_cfl, &
                          continuous%record%boundary_flux, continuous%record%minima], &
                         0.0_wp, 0.0_wp, "accumulated values")
    end subroutine test_restart

    !> With at most 2 Newton iterations per step, backward Euler at the CFL
    !> number 5 halves its steps in the exploratory mode and runs to the end;
    !> with 1 iteration and prescribed steps in the differentiable mode it
    !> stops at the first step and says why.
    subroutine test_failures(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(simulation_result_t) :: result
        type(message_list_t) :: messages

        config = simulation_config_t()
        config%mesh%n_cells = 100
        config%time%integrator = "theta"
        config%time%cfl = 5.0_wp
        config%time%newton_max_iterations = 2
        call run_case(error, config, result)
        if (allocated(error)) return
        call check(error, result%completed .and. result%record%halvings > 0 .and. &
                   result%record%largest_newton <= 2, "halved steps")
        if (allocated(error)) return

        config%time%newton_max_iterations = 1
        config%time%dt = 0.01_wp
        config%scheme%mode = "differentiable"
        config%scheme%smoothing = 1.0e-3_wp
        call run_case(error, config, result, messages=messages)
        if (allocated(error)) return
        call check(error, result%record%steps == 0 .and. .not. result%completed .and. &
                   messages%count() == 1, "the run did not stop at the first step")
        if (allocated(error)) return
        call check(error, index(messages%get(1), "Newton's method did not reach "// &
                                "time.newton_tolerance = 1.0e-10 in "// &
                                "time.newton_max_iterations = 1 at step 1") > 0, &
                   messages%get(1))
    end subroutine test_failures

end module test_implicit
