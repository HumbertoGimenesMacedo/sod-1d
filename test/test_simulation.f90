!> Tests of complete runs: free stream, conservation, symmetry, convergence
!> against the exact solutions, landing on the output times, restart,
!> positivity, the differentiable mode, the units and the failures.
module test_simulation
    use sod1d_kinds, only: wp
    use sod1d_messages, only: message_list_t
    use sod1d_nondim, only: reference_scales_t, time_scale, conservative_from_dimensionless
    use sod1d_config, only: simulation_config_t, validate_config, reference_scales_of
    use sod1d_eos_ideal_gas, only: conservative_from_primitive
    use sod1d_simulation, only: simulation_options_t, simulation_result_t, run_simulation
    use testdrive, only: new_unittest, unittest_type, error_type, check, test_failed
    use test_utils, only: check_close
    implicit none(type, external)
    private

    public :: collect_simulation

    !> Folder for the files of these tests, inside the build folder of fpm.
    character(len=*), parameter :: scratch = "build/sod1d_test_simulation"

contains

    !> Collects the tests of this suite.
    subroutine collect_simulation(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

        testsuite = [ &
                    new_unittest("uniform flow is preserved", test_free_stream), &
                    new_unittest("periodic boundaries conserve to rounding", &
                                 test_conservation_periodic), &
                    new_unittest("walls conserve mass and energy", test_conservation_walls), &
                    new_unittest("mirror symmetry", test_mirror_symmetry), &
                    new_unittest("Sod's problem: L1 convergence", test_sod_convergence), &
                    new_unittest("density wave: first-order convergence", &
                                 test_density_wave_convergence), &
                    new_unittest("closed tube against the exact solution", test_closed_tube), &
                    new_unittest("steps land on the output times", test_landing), &
                    new_unittest("restart reproduces the run bit for bit", test_restart), &
                    new_unittest("positivity in Toro's test 2", test_positivity), &
                    new_unittest("differentiable mode", test_differentiable), &
                    new_unittest("SI units", test_si_units), &
                    new_unittest("failures are reported", test_failures) &
                    ]
    end subroutine collect_simulation

    !> Sod's problem on n cells, without progress messages.
    function sod_config(n) result(config)
        integer, intent(in) :: n
        type(simulation_config_t) :: config

        config%mesh%n_cells = n
        config%output%log_every = 0
    end function sod_config

    !> Validates and runs a case; without a folder no file is written.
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

    !> L1 errors of rho, u and p at the last snapshot.
    pure function final_l1(result) result(errors)
        type(simulation_result_t), intent(in) :: result
        real(wp) :: errors(3)

        errors = result%record%snapshots(size(result%record%snapshots))%errors(1, :)
    end function final_l1

    !> Observed orders log2(e_coarse / e_fine) of two runs with N and 2N cells.
    pure function rates(coarse, fine) result(orders)
        real(wp), intent(in) :: coarse(3), fine(3)
        real(wp) :: orders(3)

        orders = log(coarse/fine)/log(2.0_wp)
    end function rates

    !> A uniform state stays uniform, on uniform and sine meshes, with periodic
    !> and transmissive boundaries.
    subroutine test_free_stream(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(simulation_result_t) :: result
        real(wp) :: state(3)
        integer :: k

        state = conservative_from_primitive([1.3_wp, 0.7_wp, 2.1_wp], 1.4_wp)
        do k = 1, 2
            config = sod_config(40)
            config%initial_condition%left = [1.3_wp, 0.7_wp, 2.1_wp]
            config%initial_condition%right = [1.3_wp, 0.7_wp, 2.1_wp]
            config%time%t_final = 0.3_wp
            if (k == 1) then
                config%mesh%spacing = "sine"
                config%mesh%stretching = 0.5_wp
                config%boundary%left = "periodic"
                config%boundary%right = "periodic"
            end if
            call run_case(error, config, result)
            if (allocated(error)) return
            call check_close(error, result%q, spread(state, 2, 40), 1.0e-13_wp, 0.0_wp, &
                             "cell averages")
            if (allocated(error)) return
        end do
    end subroutine test_free_stream

    !> With periodic boundaries the fluxes through the ends cancel exactly, and
    !> the totals of mass, momentum and energy keep their values to rounding.
    subroutine test_conservation_periodic(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(simulation_result_t) :: result

        config = sod_config(64)
        config%initial_condition%problem = "density_wave"
        config%boundary%left = "periodic"
        config%boundary%right = "periodic"
        config%mesh%spacing = "sine"
        config%mesh%stretching = -0.4_wp
        config%time%t_final = 0.5_wp
        call run_case(error, config, result)
        if (allocated(error)) return
        call check_close(error, result%boundary_flux, [0.0_wp, 0.0_wp, 0.0_wp], 0.0_wp, &
                         0.0_wp, "flux through the ends")
        if (allocated(error)) return
        call check_close(error, result%final_totals, result%initial_totals, 1.0e-13_wp, &
                         0.0_wp, "totals")
    end subroutine test_conservation_periodic

    !> Between two walls, Sod's problem past the reflections: the fluxes of
    !> mass and energy through the walls vanish exactly, so mass and energy are
    !> conserved to rounding, and the momentum changes only by the forces on
    !> the walls (defect zero to rounding).
    subroutine test_conservation_walls(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(simulation_result_t) :: result

        config = sod_config(100)
        config%boundary%left = "reflective"
        config%boundary%right = "reflective"
        config%time%t_final = 0.6_wp
        call run_case(error, config, result)
        if (allocated(error)) return
        call check_close(error, result%boundary_flux([1, 3]), [0.0_wp, 0.0_wp], 0.0_wp, &
                         0.0_wp, "fluxes of mass and energy through the walls")
        if (allocated(error)) return
        call check_close(error, result%final_totals([1, 3]), result%initial_totals([1, 3]), &
                         1.0e-13_wp, 0.0_wp, "mass and energy")
        if (allocated(error)) return
        call check_close(error, result%defect, [0.0_wp, 0.0_wp, 0.0_wp], 0.0_wp, 1.0e-13_wp, &
                         "defect")
        if (allocated(error)) return
        if (.not. abs(result%final_totals(2)) > 1.0e-3_wp) then
            call test_failed(error, "the walls exert no force")
            return
        end if
        ! The last snapshot records the same totals and fluxes (dimensionless
        ! case: the same units).
        associate (last => result%record%snapshots(size(result%record%snapshots)))
            call check_close(error, [last%totals, last%boundary_flux], &
                             [result%final_totals, result%boundary_flux], 0.0_wp, 0.0_wp, &
                             "totals and fluxes of the last snapshot")
        end associate
    end subroutine test_conservation_walls

    !> The mirror image of Sod's problem (states exchanged) gives the mirror
    !> image of the solution, on uniform and sine meshes (both symmetric).
    subroutine test_mirror_symmetry(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(simulation_result_t) :: result, mirrored
        real(wp) :: reflected(3, 100)
        integer :: k, j

        do k = 1, 2
            config = sod_config(100)
            if (k == 2) then
                config%mesh%spacing = "sine"
                config%mesh%stretching = 0.6_wp
            end if
            call run_case(error, config, result)
            if (allocated(error)) return
            config%initial_condition%left = [0.125_wp, 0.0_wp, 0.1_wp]
            config%initial_condition%right = [1.0_wp, 0.0_wp, 1.0_wp]
            call run_case(error, config, mirrored)
            if (allocated(error)) return
            do j = 1, 100
                reflected(:, j) = [1.0_wp, -1.0_wp, 1.0_wp]*result%q(:, 101 - j)
            end do
            call check_close(error, mirrored%q, reflected, 1.0e-11_wp, 1.0e-13_wp, &
                             "mirrored solution")
            if (allocated(error)) return
        end do
    end subroutine test_mirror_symmetry

    !> L1 errors at t = 0.2 on 200, 400 and 800 cells. With first-order schemes
    !> the error of rho, dominated by the smeared contact, decreases as
    !> N^(-1/2) asymptotically, and those of u and p as N^(-1); at these
    !> resolutions the observed orders are about 0.64, 0.80 and 0.76. The errors
    !> on 400 cells are also compared with the values of version 0.1.0 (the
    !> same with gfortran 13 and 14, in the debug and release profiles), to
    !> detect unintended changes of the scheme.
    subroutine test_sod_convergence(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_result_t) :: result
        real(wp) :: errors(3, 3), orders(3)
        integer :: k

        do k = 1, 3
            call run_case(error, sod_config(100*2**k), result)
            if (allocated(error)) return
            errors(:, k) = final_l1(result)
            if (k == 2) then
                call check_close(error, errors(:, 2), [0.010180062633017087_wp, &
                                                       0.012364417899948675_wp, &
                                                       0.00735892372824497_wp], &
                                 1.0e-8_wp, 0.0_wp, "L1 errors on 400 cells")
                if (allocated(error)) return
            end if
        end do
        orders = rates(errors(:, 2), errors(:, 3))
        if (.not. (orders(1) > 0.5_wp .and. orders(1) < 0.75_wp)) then
            call test_failed(error, "order of rho outside (0.5, 0.75)")
        else if (.not. all(orders(2:3) > 0.7_wp .and. orders(2:3) < 1.05_wp)) then
            call test_failed(error, "order of u or p outside (0.7, 1.05)")
        else if (.not. all(rates(errors(:, 1), errors(:, 2)) > 0.45_wp)) then
            call test_failed(error, "the errors do not decrease from 200 to 400 cells")
        end if
    end subroutine test_sod_convergence

    !> The density wave after one period, on 100, 200 and 400 cells: order
    !> close to 1 for rho, and u and p uniform to rounding.
    subroutine test_density_wave_convergence(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(simulation_result_t) :: result
        real(wp) :: errors(3, 3)
        integer :: k

        do k = 1, 3
            config = sod_config(50*2**k)
            config%initial_condition%problem = "density_wave"
            config%boundary%left = "periodic"
            config%boundary%right = "periodic"
            config%time%t_final = 1.0_wp
            call run_case(error, config, result)
            if (allocated(error)) return
            errors(:, k) = final_l1(result)
            associate (last => result%record%snapshots(size(result%record%snapshots)))
                if (any(last%errors(3, 2:3) > 1.0e-12_wp)) then
                    call test_failed(error, "u or p is not uniform")
                    return
                end if
            end associate
        end do
        associate (order => log(errors(1, 2)/errors(1, 3))/log(2.0_wp))
            if (.not. (order > 0.9_wp .and. order < 1.05_wp)) &
                call test_failed(error, "order of rho outside (0.9, 1.05)")
        end associate
    end subroutine test_density_wave_convergence

    !> Sod's problem between walls: the exact solution of phase 3 holds until
    !> the reflected shock meets the contact, t = 0.406819; the errors are
    !> computed at the snapshots before that time only, and they decrease with
    !> the mesh at t = 0.4.
    subroutine test_closed_tube(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(simulation_result_t) :: result
        real(wp) :: errors(3, 2)
        integer :: k

        do k = 1, 2
            config = sod_config(100*2**k)
            config%boundary%left = "reflective"
            config%boundary%right = "reflective"
            config%time%t_final = 0.6_wp
            config%output%n_snapshots = 3
            call run_case(error, config, result)
            if (allocated(error)) return
            call check_close(error, result%exact%valid_until, 0.406819_wp, 1.0e-6_wp, 0.0_wp, &
                             "end of the exact solution")
            if (allocated(error)) return
            call check(error, size(result%record%snapshots) == 4 .and. &
                       all(result%record%snapshots(1:3)%has_errors) .and. &
                       .not. result%record%snapshots(4)%has_errors, &
                       "errors only before the end of the exact solution")
            if (allocated(error)) return
            errors(:, k) = result%record%snapshots(3)%errors(1, :)
        end do
        if (.not. all(rates(errors(:, 1), errors(:, 2)) > 0.5_wp)) &
            call test_failed(error, "the errors at t = 0.4 do not decrease")
    end subroutine test_closed_tube

    !> The snapshots are at t_k = k t_final / n_snapshots exactly, the run ends
    !> at t_final exactly, and a prescribed step t_final / 150 takes 150 steps.
    subroutine test_landing(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(simulation_result_t) :: result
        real(wp) :: times(8)
        real(wp), allocatable :: recorded(:)
        integer :: k

        config = sod_config(100)
        config%output%n_snapshots = 7
        call run_case(error, config, result)
        if (allocated(error)) return
        times = [(0.2_wp*real(k, wp)/7.0_wp, k=0, 7)]
        times(8) = 0.2_wp
        recorded = result%record%snapshots%time
        call check_close(error, recorded, times, 0.0_wp, 0.0_wp, "times of the snapshots")
        if (allocated(error)) return
        call check_close(error, result%record%t, 0.2_wp, 0.0_wp, 0.0_wp, "final time")
        if (allocated(error)) return

        config = sod_config(100)
        config%time%dt = 0.2_wp/150.0_wp
        call run_case(error, config, result)
        if (allocated(error)) return
        call check(error, result%record%steps, 150, "steps of a prescribed dt")
    end subroutine test_landing

    !> A run stopped by time.max_steps leaves a checkpoint; the run restarted
    !> from it ends with the same state, counters, totals and snapshots as the
    !> run that was not stopped, bit for bit. A checkpoint does not restart a
    !> case with other parameters.
    subroutine test_restart(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(simulation_result_t) :: continuous, stopped, restarted
        type(message_list_t) :: messages
        integer :: k

        config = sod_config(100)
        config%output%n_snapshots = 4
        call run_case(error, config, continuous, scratch//"/continuous")
        if (allocated(error)) return

        config%time%max_steps = 37
        config%output%checkpoint_every = 10
        call run_case(error, config, stopped, scratch//"/restarted", messages=messages)
        if (allocated(error)) return
        call check(error, messages%count() == 1 .and. stopped%record%steps == 37, &
                   "the run was not stopped by time.max_steps")
        if (allocated(error)) return

        config%time%max_steps = 1000000
        call run_case(error, config, restarted, scratch//"/restarted", &
                      scratch//"/restarted/checkpoint.bin")
        if (allocated(error)) return
        call check(error, restarted%record%steps == continuous%record%steps .and. &
                   restarted%record%halvings == continuous%record%halvings .and. &
                   size(restarted%record%snapshots) == 5 .and. restarted%info%restarted, &
                   "counters")
        if (allocated(error)) return
        call check_close(error, restarted%q, continuous%q, 0.0_wp, 0.0_wp, "final state")
        if (allocated(error)) return
        call check_close(error, [restarted%record%t, restarted%record%max_cfl, &
                                 restarted%record%boundary_flux, restarted%record%minima, &
                                 restarted%final_totals], &
                         [continuous%record%t, continuous%record%max_cfl, &
                          continuous%record%boundary_flux, continuous%record%minima, &
                          continuous%final_totals], 0.0_wp, 0.0_wp, "accumulated values")
        if (allocated(error)) return
        do k = 1, 5
            call check_close(error, restarted%record%snapshots(k)%errors, &
                             continuous%record%snapshots(k)%errors, 0.0_wp, 0.0_wp, &
                             "errors of the snapshots")
            if (allocated(error)) return
        end do

        config%mesh%n_cells = 50
        call run_case(error, config, restarted, scratch//"/other", &
                      scratch//"/restarted/checkpoint.bin", messages)
        if (allocated(error)) return
        call check(error, messages%count() == 1, "a checkpoint restarted another mesh")
        if (allocated(error)) return
        call check(error, index(messages%get(1), "&mesh") > 0, messages%get(1))
    end subroutine test_restart

    !> Toro's test 2, two strong rarefactions with a nearly empty region
    !> between them: density and pressure stay positive without halved steps.
    subroutine test_positivity(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(simulation_result_t) :: result

        config = sod_config(200)
        config%initial_condition%left = [1.0_wp, -2.0_wp, 0.4_wp]
        config%initial_condition%right = [1.0_wp, 2.0_wp, 0.4_wp]
        config%time%t_final = 0.15_wp
        call run_case(error, config, result)
        if (allocated(error)) return
        call check(error, result%record%halvings, 0, "halved steps")
        if (allocated(error)) return
        call check(error, all(result%minima > 0.0_wp), "density or pressure not positive")
    end subroutine test_positivity

    !> The differentiable mode takes exactly the prescribed steps, and with a
    !> small smoothing parameter its solution is close to the exact operations.
    subroutine test_differentiable(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(simulation_result_t) :: smooth, exact_ops

        config = sod_config(200)
        config%time%dt = 1.0e-3_wp
        call run_case(error, config, exact_ops)
        if (allocated(error)) return
        config%scheme%mode = "differentiable"
        config%scheme%smoothing = 1.0e-6_wp
        call run_case(error, config, smooth)
        if (allocated(error)) return
        call check(error, smooth%record%steps, 200, "steps")
        if (allocated(error)) return
        call check_close(error, smooth%q, exact_ops%q, 0.0_wp, 1.0e-5_wp, &
                         "solutions with and without smoothing")
    end subroutine test_differentiable

    !> The CC-299 shock tube in SI units gives the solution of the same case
    !> written in dimensionless variables, converted to SI units.
    subroutine test_si_units(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: si, dimensionless
        type(simulation_result_t) :: result_si, result_nd
        type(reference_scales_t) :: scales
        real(wp) :: converted(3, 300)
        integer :: j

        si = sod_config(300)
        si%physics%units = "si"
        si%physics%density_ref = 1.225_wp
        si%physics%pressure_ref = 141855.0_wp
        si%mesh%x_max = 2000.0_wp
        si%initial_condition%x0 = 1000.0_wp
        si%initial_condition%left = [12.25_wp, 0.0_wp, 1013250.0_wp]
        si%initial_condition%right = [1.225_wp, 0.0_wp, 101325.0_wp]
        si%time%t_final = 1.0_wp
        call run_case(error, si, result_si)
        if (allocated(error)) return

        scales = reference_scales_of(si)
        dimensionless = sod_config(300)
        dimensionless%initial_condition%left = [12.25_wp/1.225_wp, 0.0_wp, &
                                                1013250.0_wp/141855.0_wp]
        dimensionless%initial_condition%right = [1.0_wp, 0.0_wp, 101325.0_wp/141855.0_wp]
        dimensionless%time%t_final = 1.0_wp/time_scale(scales)
        call run_case(error, dimensionless, result_nd)
        if (allocated(error)) return

        do j = 1, 300
            converted(:, j) = conservative_from_dimensionless(result_nd%q(:, j), scales)
        end do
        ! Each variable against its own scale: rho_ref, rho_ref u_ref and p_ref.
        call check_close(error, result_si%q(1, :), converted(1, :), 1.0e-9_wp, &
                         1.0e-9_wp*1.225_wp, "density")
        if (allocated(error)) return
        call check_close(error, result_si%q(2, :), converted(2, :), 1.0e-9_wp, &
                         1.0e-9_wp*sqrt(141855.0_wp*1.225_wp), "momentum")
        if (allocated(error)) return
        call check_close(error, result_si%q(3, :), converted(3, :), 1.0e-9_wp, &
                         1.0e-9_wp*141855.0_wp, "energy")
        if (allocated(error)) return
        call check_close(error, result_si%time, 1.0_wp, 1.0e-15_wp, 0.0_wp, "final time")
        if (allocated(error)) return
        ! L1 norm of the density: units of length times density.
        call check_close(error, final_l1(result_si)*[1.0_wp, 1.0_wp, 1.0_wp], &
                         final_l1(result_nd)*[2000.0_wp*1.225_wp, &
                                              2000.0_wp*sqrt(141855.0_wp/1.225_wp), &
                                              2000.0_wp*141855.0_wp], 1.0e-8_wp, 0.0_wp, &
                         "L1 errors")
    end subroutine test_si_units

    !> A run that reaches time.max_steps and a prescribed step above the CFL
    !> limit stop with a message; a missing checkpoint is reported.
    subroutine test_failures(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(simulation_result_t) :: result
        type(message_list_t) :: messages

        config = sod_config(100)
        config%time%max_steps = 3
        call run_case(error, config, result, messages=messages)
        if (allocated(error)) return
        call check(error, messages%count() == 1 .and. .not. result%completed .and. &
                   result%record%steps == 3, "time.max_steps")
        if (allocated(error)) return
        call check(error, index(messages%get(1), "time.max_steps = 3") > 0, messages%get(1))
        if (allocated(error)) return

        config = sod_config(400)
        config%time%dt = 3.0e-3_wp
        call run_case(error, config, result, messages=messages)
        if (allocated(error)) return
        call check(error, messages%count() == 1 .and. result%record%steps == 0, &
                   "prescribed step above the CFL limit")
        if (allocated(error)) return
        call check(error, index(messages%get(1), "CFL number") > 0, messages%get(1))
        if (allocated(error)) return

        config = sod_config(100)
        call run_case(error, config, result, restart_file=scratch//"/none/checkpoint.bin", &
                      messages=messages)
        if (allocated(error)) return
        call check(error, messages%count() == 1, "missing checkpoint")
    end subroutine test_failures

end module test_simulation
