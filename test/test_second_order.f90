!> Tests of the second-order scheme: MUSCL reconstruction with the positivity
!> limiter and the strong-stability-preserving Runge-Kutta methods.
module test_second_order
    use sod1d_kinds, only: wp
    use sod1d_messages, only: message_list_t
    use sod1d_config, only: simulation_config_t, validate_config
    use sod1d_simulation, only: simulation_options_t, simulation_result_t, run_simulation
    use testdrive, only: new_unittest, unittest_type, error_type, check, test_failed
    use test_utils, only: check_close
    implicit none(type, external)
    private

    public :: collect_second_order

    !> The slope limiters, the smooth one first.
    character(len=*), parameter :: limiters(5) = [character(len=10) :: &
                                                  "van_albada", "minmod", "mc", "superbee", &
                                                  "van_leer"]

    !> Folder for the files of these tests, inside the build folder of fpm.
    character(len=*), parameter :: scratch = "build/sod1d_test_second_order"

contains

    !> Collects the tests of this suite.
    subroutine collect_second_order(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

        testsuite = [ &
                    new_unittest("smooth wave: second order", test_smooth_wave), &
                    new_unittest("moving contact: total variation", test_moving_contact), &
                    new_unittest("Sod's problem: errors and orders", test_sod), &
                    new_unittest("positivity: Toro's test 2 and Leblanc", test_positivity), &
                    new_unittest("conservation through the stages", test_conservation), &
                    new_unittest("restart with MUSCL and SSP-RK3", test_restart), &
                    new_unittest("differentiable mode with MUSCL", test_differentiable) &
                    ]
    end subroutine collect_second_order

    !> MUSCL with the HLLC flux, SSP-RK3 and the CFL number 0.45, without
    !> progress messages or files.
    function muscl_config() result(config)
        type(simulation_config_t) :: config

        config%scheme%reconstruction = "muscl"
        config%scheme%flux = "hllc"
        config%time%integrator = "ssp_rk3"
        config%time%cfl = 0.45_wp
        config%output%log_every = 0
    end function muscl_config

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

    !> L1 error of the density at the final time.
    pure function density_error(result) result(e)
        type(simulation_result_t), intent(in) :: result
        real(wp) :: e

        e = result%record%snapshots(size(result%record%snapshots))%errors(1, 1)
    end function density_error

    !> The density wave after one period on 100, 200 and 400 cells: the
    !> observed order of the L1 error of the density lies between 1.9 and 2.3
    !> with the van Albada limiter, with and without the positivity limiter
    !> (which then changes nothing), and also in the differentiable mode with
    !> prescribed steps.
    subroutine test_smooth_wave(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(simulation_result_t) :: result
        real(wp) :: errors(3), unlimited(3), smooth(3), order
        integer :: k, n

        do k = 1, 3
            n = 50*2**k
            config = muscl_config()
            config%initial_condition%problem = "density_wave"
            config%boundary%left = "periodic"
            config%boundary%right = "periodic"
            config%time%t_final = 1.0_wp
            config%time%cfl = 0.4_wp
            config%mesh%n_cells = n
            call run_case(error, config, result)
            if (allocated(error)) return
            errors(k) = density_error(result)
            config%scheme%positivity = .false.
            call run_case(error, config, result)
            if (allocated(error)) return
            unlimited(k) = density_error(result)
            config%scheme%positivity = .true.
            config%scheme%mode = "differentiable"
            config%scheme%smoothing = 1.0e-3_wp
            config%time%dt = 0.125_wp/n
            call run_case(error, config, result)
            if (allocated(error)) return
            smooth(k) = density_error(result)
        end do
        call check_close(error, unlimited, errors, 0.0_wp, 0.0_wp, "without the positivity limiter")
        if (allocated(error)) return
        order = log(errors(2)/errors(3))/log(2.0_wp)
        call check(error, order > 1.9_wp .and. order < 2.3_wp, "observed order")
        if (allocated(error)) return
        order = log(smooth(2)/smooth(3))/log(2.0_wp)
        call check(error, order > 1.9_wp .and. order < 2.3_wp, "observed order, differentiable")
    end subroutine test_smooth_wave

    !> A contact moving at u = 1 through a gas at the pressure 1, in primitive
    !> variables: velocity and pressure stay uniform to rounding, the total
    !> variation of the density does not grow with the four classic limiters
    !> and grows by less than 0.1 % with the van Albada limiter, which is not
    !> strictly total-variation diminishing.
    subroutine test_moving_contact(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(simulation_result_t) :: result
        real(wp) :: variation, initial
        integer :: i, k

        initial = 0.875_wp
        do i = 1, size(limiters)
            do k = 1, 4
                config = muscl_config()
                config%initial_condition%left = [1.0_wp, 1.0_wp, 1.0_wp]
                config%initial_condition%right = [0.125_wp, 1.0_wp, 1.0_wp]
                config%initial_condition%x0 = 0.25_wp
                config%mesh%n_cells = 200
                config%scheme%limiter = limiters(i)
                config%time%t_final = 0.1_wp*k
                call run_case(error, config, result)
                if (allocated(error)) return
                variation = sum(abs(result%q(1, 2:) - result%q(1, :size(result%q, 2) - 1)))
                if (i == 1) then
                    call check(error, variation <= initial*1.001_wp, &
                               "total variation with the van Albada limiter")
                else
                    call check(error, variation <= initial + 1.0e-12_wp, &
                               "total variation with "//trim(limiters(i)))
                end if
                if (allocated(error)) return
                call check_close(error, result%q(2, :)/result%q(1, :), &
                                 spread(1.0_wp, 1, size(result%q, 2)), 0.0_wp, 1.0e-12_wp, &
                                 "velocity")
                if (allocated(error)) return
                call check_close(error, 0.4_wp*(result%q(3, :) - 0.5_wp*result%q(2, :)**2/ &
                                                result%q(1, :)), &
                                 spread(1.0_wp, 1, size(result%q, 2)), 0.0_wp, 1.0e-12_wp, &
                                 "pressure")
                if (allocated(error)) return
            end do
        end do
    end subroutine test_moving_contact

    !> Sod's problem with MUSCL in primitive variables, the van Albada limiter,
    !> the HLLC flux and SSP-RK2: the L1 errors on 400 cells, the same with
    !> gfortran 13 and 14 in both profiles, less than half of those of the
    !> first-order scheme with the same flux (2.7 to 4 times smaller), and the
    !> observed orders from 400 to 800 cells, about 1 for the velocity and the
    !> pressure and a little less for the density.
    subroutine test_sod(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), parameter :: reference(3) = [0.0017035209966928429_wp, &
                                               0.002641961032466173_wp, &
                                               0.0011298165669313763_wp]
        type(simulation_config_t) :: config
        type(simulation_result_t) :: result
        real(wp) :: coarse(3), fine(3), first(3), orders(3)

        config = muscl_config()
        config%time%integrator = "ssp_rk2"
        config%mesh%n_cells = 400
        call run_case(error, config, result)
        if (allocated(error)) return
        coarse = result%record%snapshots(2)%errors(1, :)
        call check_close(error, coarse, reference, 1.0e-8_wp, 0.0_wp, "errors on 400 cells")
        if (allocated(error)) return
        config%mesh%n_cells = 800
        call run_case(error, config, result)
        if (allocated(error)) return
        fine = result%record%snapshots(2)%errors(1, :)
        orders = log(coarse/fine)/log(2.0_wp)
        call check(error, orders(1) > 0.8_wp .and. all(orders(2:) > 0.95_wp), "observed orders")
        if (allocated(error)) return

        config = simulation_config_t()
        config%scheme%flux = "hllc"
        config%mesh%n_cells = 400
        config%output%log_every = 0
        call run_case(error, config, result)
        if (allocated(error)) return
        first = result%record%snapshots(2)%errors(1, :)
        call check(error, all(coarse < first/2.0_wp), "errors against the first order")
    end subroutine test_sod

    !> With the positivity limiter, Toro's test 2 and Leblanc's shock tube run
    !> to the end without halved steps, with positive density and pressure at
    !> every stage, also with the conservative variables; Leblanc's error of
    !> the density is less than a third of that of the first-order scheme.
    !> Without the limiter, the conservative variables lose positivity on
    !> Leblanc's problem even with halved steps, and the characteristic
    !> variables with the MC limiter give faces of negative pressure, which
    !> stop the run at once, since halving the step would not change them.
    subroutine test_positivity(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), parameter :: g53 = 5.0_wp/3.0_wp
        type(simulation_config_t) :: config, leblanc
        type(simulation_result_t) :: result
        type(message_list_t) :: messages
        real(wp) :: second

        config = muscl_config()
        config%mesh%n_cells = 100
        config%initial_condition%left = [1.0_wp, -2.0_wp, 0.4_wp]
        config%initial_condition%right = [1.0_wp, 2.0_wp, 0.4_wp]
        config%time%t_final = 0.15_wp
        call run_case(error, config, result)
        if (allocated(error)) return
        call check(error, result%record%halvings == 0 .and. all(result%minima > 0.0_wp), &
                   "Toro's test 2")
        if (allocated(error)) return

        leblanc = muscl_config()
        leblanc%physics%gamma = g53
        leblanc%mesh%x_max = 9.0_wp
        leblanc%mesh%n_cells = 450
        leblanc%initial_condition%x0 = 3.0_wp
        leblanc%initial_condition%left = [1.0_wp, 0.0_wp, (g53 - 1.0_wp)*1.0e-1_wp]
        leblanc%initial_condition%right = [1.0e-3_wp, 0.0_wp, (g53 - 1.0_wp)*1.0e-10_wp]
        leblanc%time%t_final = 6.0_wp
        call run_case(error, leblanc, result)
        if (allocated(error)) return
        call check(error, result%record%halvings == 0 .and. all(result%minima > 0.0_wp), &
                   "Leblanc's problem")
        if (allocated(error)) return
        second = density_error(result)

        config = leblanc
        config%scheme%variables = "conservative"
        call run_case(error, config, result)
        if (allocated(error)) return
        call check(error, result%record%halvings == 0, "conservative variables")
        if (allocated(error)) return
        config%scheme%positivity = .false.
        call run_case(error, config, result, messages=messages)
        if (allocated(error)) return
        call check(error, result%record%halvings > 0 .and. .not. result%completed, &
                   "conservative variables without the positivity limiter")
        if (allocated(error)) return

        config = leblanc
        config%scheme%variables = "characteristic"
        config%scheme%limiter = "mc"
        config%scheme%positivity = .false.
        call run_case(error, config, result, messages=messages)
        if (allocated(error)) return
        call check(error, result%record%halvings == 0 .and. .not. result%completed, &
                   "characteristic variables without the positivity limiter")
        if (allocated(error)) return
        call check(error, index(messages%get(1), "scheme.positivity") > 0, messages%get(1))
        if (allocated(error)) return

        config = leblanc
        config%scheme%reconstruction = "constant"
        config%time%integrator = "forward_euler"
        config%time%cfl = 0.9_wp
        call run_case(error, config, result)
        if (allocated(error)) return
        call check(error, second < density_error(result)/3.0_wp, "errors against the first order")
    end subroutine test_positivity

    !> The fluxes through the ends of the domain follow the stages of the
    !> Runge-Kutta methods, so the conservation defect stays at rounding: Sod's
    !> problem with SSP-RK3 and the closed tube with SSP-RK2.
    subroutine test_conservation(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(simulation_result_t) :: result
        integer :: k

        do k = 1, 2
            config = muscl_config()
            config%mesh%n_cells = 300
            if (k == 2) then
                config%boundary%left = "reflective"
                config%boundary%right = "reflective"
                config%time%t_final = 0.6_wp
                config%time%integrator = "ssp_rk2"
            end if
            call run_case(error, config, result)
            if (allocated(error)) return
            call check_close(error, result%defect, [0.0_wp, 0.0_wp, 0.0_wp], 0.0_wp, &
                             1.0e-13_wp, "conservation defect")
            if (allocated(error)) return
        end do
    end subroutine test_conservation

    !> A run with MUSCL and SSP-RK3 stopped by time.max_steps and restarted
    !> from its checkpoint ends with the state, the counters and the
    !> accumulated values of the run that was not stopped, bit for bit.
    subroutine test_restart(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(simulation_result_t) :: continuous, stopped, restarted
        type(message_list_t) :: messages

        config = muscl_config()
        config%mesh%n_cells = 100
        config%output%n_snapshots = 3
        call run_case(error, config, continuous, scratch//"/continuous")
        if (allocated(error)) return

        config%time%max_steps = 29
        config%output%checkpoint_every = 10
        call run_case(error, config, stopped, scratch//"/restarted", messages=messages)
        if (allocated(error)) return
        call check(error, messages%count() == 1 .and. stopped%record%steps == 29, &
                   "the run was not stopped by time.max_steps")
        if (allocated(error)) return

        config%time%max_steps = 1000000
        call run_case(error, config, restarted, scratch//"/restarted", &
                      scratch//"/restarted/checkpoint.bin")
        if (allocated(error)) return
        call check(error, restarted%record%steps == continuous%record%steps .and. &
                   restarted%record%halvings == continuous%record%halvings .and. &
                   restarted%info%restarted, "counters")
        if (allocated(error)) return
        call check_close(error, restarted%q, continuous%q, 0.0_wp, 0.0_wp, "final state")
        if (allocated(error)) return
        call check_close(error, [restarted%record%t, restarted%record%max_cfl, &
                                 restarted%record%boundary_flux, restarted%record%minima, &
                                 restarted%final_totals], &
                         [continuous%record%t, continuous%record%max_cfl, &
                          continuous%record%boundary_flux, continuous%record%minima, &
                          continuous%final_totals], 0.0_wp, 0.0_wp, "accumulated values")
    end subroutine test_restart

    !> Sod's problem in the differentiable mode, with the van Albada limiter,
    !> smoothing 1e-3 and prescribed steps, runs to the end, with errors within
    !> 2 % of those of the exploratory mode.
    subroutine test_differentiable(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(simulation_result_t) :: result
        real(wp) :: exploratory(3)

        config = muscl_config()
        config%mesh%n_cells = 200
        call run_case(error, config, result)
        if (allocated(error)) return
        exploratory = result%record%snapshots(2)%errors(1, :)
        config%scheme%mode = "differentiable"
        config%scheme%smoothing = 1.0e-3_wp
        config%time%dt = 4.0e-4_wp
        call run_case(error, config, result)
        if (allocated(error)) return
        call check_close(error, result%record%snapshots(2)%errors(1, :), exploratory, 0.02_wp, &
                         0.0_wp, "errors of the differentiable mode")
    end subroutine test_differentiable

end module test_second_order
