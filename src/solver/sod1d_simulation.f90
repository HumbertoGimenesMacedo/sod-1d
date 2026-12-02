!> Simulation: the time loop of the finite-volume scheme, with the snapshots,
!> the diagnostics, the checkpoints and the metadata of a run.
!>
!> A run
!>
!> 1. builds the mesh and the initial cell averages in the units of the input
!>    and makes them dimensionless (`sod1d_nondim`), or takes the state of a
!>    checkpoint;
!> 2. advances the averages with the time integrator (`sod1d_time_integrators`):
!>    forward Euler, Q^(n+1) = Q^n + dt^n L(Q^n), or a strong-stability-
!>    preserving Runge-Kutta method, whose stages are forward Euler steps
!>    combined with Q^n; the steps are the adaptive or prescribed steps of
!>    `sod1d_time_step_control`, landing exactly on the output times
!>    t_k = k t_final / n_snapshots;
!> 3. checks at each stage that density and pressure stay positive, in the
!>    cells and at the faces of the reconstruction: in the exploratory mode a
!>    step that loses positivity is halved and taken again, at most 20 times;
!>    in the differentiable mode the run stops instead, since a step that
!>    depends on the state would not be a differentiable function of the
!>    parameters. Face states of Q^n that are not positive stop the run at
!>    once: they do not depend on the step;
!> 4. at each output time writes the solution (solution_<k>.csv) and, when the
!>    exact solution is known, the norms of the errors;
!> 5. writes the metadata (run.json) at the end, also when the run fails, and a
!>    checkpoint (checkpoint.bin) every output.checkpoint_every steps and at
!>    the end.
!>
!> The conservation diagnostic is the defect
!>
!>     D(t) = T(t) - T(0) + int_0^t (F(x_max, s) - F(x_min, s)) ds
!>
!> of the totals T of mass, momentum and energy: the scheme is conservative,
!> and the time integral sums the fluxes of the stages with the weights of the
!> integrator, so D vanishes up to rounding errors whatever the boundary
!> conditions.
module sod1d_simulation
    use sod1d_kinds, only: wp
    use sod1d_version, only: version_string
    use sod1d_strings, only: append_string, format_integer, format_real, format_rounded, &
                             snapshot_label
    use sod1d_messages, only: message_list_t
    use sod1d_nondim, only: reference_scales_t, time_scale, conservative_to_dimensionless, &
                            conservative_from_dimensionless
    use sod1d_config, only: simulation_config_t, reference_scales_of, cfl_limit, same_config
    use sod1d_config_io, only: config_to_text, config_from_text
    use sod1d_eos_ideal_gas, only: primitive_from_conservative
    use sod1d_mesh, only: mesh_t, build_mesh, spacing_uniform, spacing_sine
    use sod1d_state, only: ghost_cells, new_state
    use sod1d_boundary, only: apply_boundary, ghost_widths, boundary_transmissive, &
                              boundary_reflective, boundary_periodic, boundary_dirichlet
    use sod1d_initial_conditions, only: initial_averages, problem_riemann, &
                                        problem_woodward_colella, problem_shu_osher, &
                                        problem_density_wave
    use sod1d_spatial_operator, only: scheme_options_t, spatial_residual
    use sod1d_numerical_flux, only: flux_options_t, flux_kind
    use sod1d_reconstruction, only: reconstruction_options_t, reconstruction_kind, &
                                    variables_kind
    use sod1d_limiters, only: limiter_kind
    use sod1d_time_integrators, only: integrator_kind, stage_weights
    use sod1d_theta_method, only: theta_options_t, newton_report_t, theta_step, &
                                  newton_converged, newton_not_converged, newton_singular, &
                                  newton_no_jacobian
    use sod1d_residual_jacobian, only: jacobian_analytic, jacobian_differences, &
                                       analytic_jacobian_available
    use sod1d_time_step_control, only: largest_rate, next_step, admissible, landing_tolerance
    use sod1d_diagnostics, only: totals, error_norms, minimum_density_pressure
    use sod1d_exact_solution, only: exact_solution_t, prepare_exact_solution, exact_averages
    use sod1d_run_record, only: snapshot_record_t, run_record_t, add_snapshot
    use sod1d_checkpoint, only: checkpoint_t, write_checkpoint, read_checkpoint
    use sod1d_metadata, only: run_info_t, write_metadata, iso_date
    use sod1d_csv, only: write_solution_csv
    use sod1d_filesystem, only: make_folders, file_stem
    use sod1d_logger, only: logger_t
    implicit none(type, external)
    private

    public :: simulation_options_t, simulation_result_t, run_simulation

    !> Halvings of a step that loses positivity, in the exploratory mode,
    !> before the run stops.
    integer, parameter :: max_halvings = 20

    !> Indices of the timers, in the order of `timer_names` of `sod1d_metadata`.
    integer, parameter :: timer_total = 1, timer_setup = 2, timer_operator = 3, &
                          timer_output = 4

    !> Options of a run that are not part of the case.
    type :: simulation_options_t
        logical :: write_files = .true.   !! write the snapshots, the metadata and the checkpoints
        logical :: verbose = .true.       !! write the progress messages to the standard output
        character(len=:), allocatable :: input_name    !! input file, for the folder and the metadata
        character(len=:), allocatable :: restart_file  !! checkpoint to continue; none if empty
    end type simulation_options_t

    !> Outcome of a run, in the units of the input.
    type :: simulation_result_t
        logical :: completed = .false.          !! whether the final time was reached
        type(mesh_t) :: mesh                    !! mesh
        real(wp), allocatable :: q(:, :)        !! (3, N) cell averages [rho, m, E] at the end
        real(wp) :: time = 0.0_wp               !! time reached
        type(run_record_t) :: record            !! counters, dimensionless totals, snapshots
        real(wp) :: initial_totals(3) = 0.0_wp  !! totals of mass, momentum and energy at t = 0
        real(wp) :: final_totals(3) = 0.0_wp    !! totals at the end
        real(wp) :: boundary_flux(3) = 0.0_wp   !! time integral of F(x_max) - F(x_min)
        real(wp) :: defect(3) = 0.0_wp          !! final - initial totals + boundary_flux
        real(wp) :: minima(2) = 0.0_wp          !! smallest density and pressure of the run
        type(exact_solution_t) :: exact         !! exact solution of the case
        character(len=:), allocatable :: folder !! results folder; empty if no files are written
        type(run_info_t) :: info                !! metadata: timings, restart, totals
    end type simulation_result_t

contains

    !> Runs the case `config`, which must be valid (`validate_config`). A
    !> problem that stops the run is added to `messages`; the run completed
    !> when there is none.
    subroutine run_simulation(config, options, result, messages)
        type(simulation_config_t), intent(in) :: config      !! configuration of the case
        type(simulation_options_t), intent(in) :: options    !! options of the run
        type(simulation_result_t), intent(out) :: result     !! outcome
        type(message_list_t), intent(out) :: messages        !! problems that stopped the run

        type(reference_scales_t) :: scales
        type(logger_t) :: logger
        type(run_record_t) :: record
        type(run_info_t) :: info
        real(wp), allocatable :: q(:, :), cells(:, :), widths(:), residual(:, :), q_new(:, :)
        real(wp), allocatable :: t_out(:), all_widths(:), work(:, :), stage_residual(:, :)
        real(wp), allocatable :: alpha(:)
        real(wp) :: t_ref, t_final, dt, step, rate, limit, gamma
        type(scheme_options_t) :: scheme
        real(wp) :: end_fluxes(3, 2), stage_fluxes(3, 2), fixed(3, 2), minima(2)
        real(wp) :: stage_minima(2), step_flux(3)
        character(len=:), allocatable :: config_text, folder, text
        integer :: n, n_ghost, n_snapshots, left_kind, right_kind, next, attempt, k, j, i
        integer :: last_checkpoint, status
        logical :: lands, prescribed, differentiable, restarted, positive, stopped, implicit
        logical :: stable
        type(theta_options_t) :: implicit_options
        type(newton_report_t) :: report

        call info%timers(timer_total)%start()
        call info%timers(timer_setup)%start()
        logger%enabled = options%verbose
        info%input_name = "input"
        if (allocated(options%input_name)) info%input_name = options%input_name
        info%date = iso_date()
        folder = ""
        stopped = .false.

        scales = reference_scales_of(config)
        t_ref = time_scale(scales)
        gamma = config%physics%gamma
        scheme%flux = flux_options_t(flux_kind(config%scheme%flux), config%scheme%smoothing, &
                                     config%scheme%entropy_fix)
        scheme%reconstruction = reconstruction_options_t( &
                                kind=reconstruction_kind(config%scheme%reconstruction), &
                                variables=variables_kind(config%scheme%variables), &
                                limiter=limiter_kind(config%scheme%limiter), &
                                positivity=config%scheme%positivity, &
                                smoothing=merge(config%scheme%smoothing, 0.0_wp, &
                                                config%scheme%mode == "differentiable"))
        alpha = stage_weights(integrator_kind(config%time%integrator))
        implicit = config%time%integrator == "theta"
        implicit_options%theta = config%time%theta
        implicit_options%tolerance = config%time%newton_tolerance
        implicit_options%max_iterations = config%time%newton_max_iterations
        implicit_options%linearized = config%time%linearized
        select case (config%time%jacobian)
        case ("analytic")
            implicit_options%jacobian = jacobian_analytic
        case ("finite_differences")
            implicit_options%jacobian = jacobian_differences
        case default
            implicit_options%jacobian = merge(jacobian_analytic, jacobian_differences, &
                                              analytic_jacobian_available(scheme))
        end select
        differentiable = config%scheme%mode == "differentiable"
        prescribed = config%time%dt > 0.0_wp
        dt = config%time%dt/t_ref
        limit = cfl_limit(config)
        t_final = config%time%t_final/t_ref
        n_snapshots = config%output%n_snapshots
        allocate (t_out(n_snapshots))
        do k = 1, n_snapshots
            t_out(k) = t_final*real(k, wp)/real(n_snapshots, wp)
        end do
        t_out(n_snapshots) = t_final

        ! Mesh and initial cell averages in the units of the input; the solver
        ! works with dimensionless values.
        call build_mesh(config%mesh%x_min, config%mesh%x_max, config%mesh%n_cells, &
                        spacing_of(config%mesh%spacing), config%mesh%stretching, result%mesh)
        n = result%mesh%n
        widths = result%mesh%widths/scales%length
        info%n_cells = n
        info%widths = [minval(result%mesh%widths), maxval(result%mesh%widths)]

        allocate (cells(3, n))
        call initial_averages(problem_of(config%initial_condition%problem), &
                              result%mesh%faces, config%initial_condition%x0, &
                              config%initial_condition%left, config%initial_condition%right, &
                              gamma, cells)
        do j = 1, n
            cells(:, j) = conservative_to_dimensionless(cells(:, j), scales)
        end do
        fixed(:, 1) = cells(:, 1)
        fixed(:, 2) = cells(:, n)
        record%initial_totals = totals(cells, widths)
        record%minima = minimum_density_pressure(cells, gamma)

        config_text = config_to_text(config)
        restarted = .false.
        if (allocated(options%restart_file)) restarted = len_trim(options%restart_file) > 0
        if (restarted) then
            call restart()
            if (messages%count() > 0) then
                call info%timers(timer_setup)%stop()
                call info%timers(timer_total)%stop()
                call copy_result()
                return
            end if
        end if

        n_ghost = ghost_cells(config%scheme%reconstruction)
        call new_state(cells, n_ghost, q)
        allocate (residual(3, n), q_new(3, n), stage_residual(3, n))
        work = q
        left_kind = boundary_of(config%boundary%left)
        right_kind = boundary_of(config%boundary%right)
        all_widths = ghost_widths(widths, n_ghost, left_kind, right_kind)

        call prepare_exact_solution(config, result%exact)
        info%exact = result%exact

        if (options%write_files) then
            folder = trim(config%output%folder)
            if (len(folder) == 0) folder = "results/"//file_stem(info%input_name)
            call make_folders(folder, status)
            if (status /= 0) then
                call messages%add("cannot create the folder "//folder//" (error "// &
                                  format_integer(status)//")")
                call info%timers(timer_setup)%stop()
                call info%timers(timer_total)%stop()
                call copy_result()
                return
            end if
        end if
        call info%timers(timer_setup)%stop()

        call describe_run()
        if (.not. restarted) call take_snapshot(0)
        next = 1
        do while (next <= n_snapshots)
            if (t_out(next) > record%t) exit
            next = next + 1
        end do
        last_checkpoint = record%steps

        do while (next <= n_snapshots .and. .not. stopped)
            if (record%steps >= config%time%max_steps) then
                call messages%add("time.max_steps = "//format_integer(config%time%max_steps)// &
                                  " reached at t = "//format_rounded(record%t*t_ref, 6)// &
                                  ", before time.t_final = "//format_real(config%time%t_final))
                exit
            end if

            call info%timers(timer_operator)%start()
            call apply_boundary(q, n, n_ghost, left_kind, right_kind, fixed(:, 1), fixed(:, 2))
            call spatial_residual(q, n, n_ghost, all_widths, gamma, scheme, residual, end_fluxes, &
                                  positive)
            call info%timers(timer_operator)%stop()
            if (.not. positive) then
                ! The face states of q^n do not depend on the step: halving
                ! it cannot help.
                text = "the reconstruction gives a face state with density or pressure not"// &
                       " positive at step "//format_integer(record%steps + 1)//" (t = "// &
                       format_rounded(record%t*t_ref, 6)//")"
                if (.not. scheme%reconstruction%positivity) &
                    text = text//"; the positivity limiter (scheme.positivity = .true.)"// &
                           " prevents it"
                call messages%add(text)
                exit
            end if

            rate = largest_rate(q(:, 1:n), widths, gamma)
            if (prescribed) then
                call next_step(record%t, dt, t_out(next), step, lands)
                ! The theta-method has no limit (huge), which is not multiplied.
                if (limit < huge(1.0_wp)) then
                    stable = .not. step*rate > limit*(1.0_wp + landing_tolerance)
                else
                    stable = .true.
                end if
                if (.not. stable) then
                    call messages%add("the prescribed step time.dt = "// &
                                      format_real(config%time%dt)//" gives the CFL number "// &
                                      format_rounded(step*rate, 6)//" at step "// &
                                      format_integer(record%steps + 1)//" (t = "// &
                                      format_rounded(record%t*t_ref, 6)// &
                                      "), above the limit "//format_real(limit)// &
                                      " of this integrator and reconstruction")
                    exit
                end if
            else
                call next_step(record%t, config%time%cfl/rate, t_out(next), step, lands)
            end if

            ! The stages of the integrator (sod1d_time_integrators), each a
            ! forward Euler step combined with q^n, or the implicit step of the
            ! theta-method; the residual of q^n serves every attempt. A step
            ! that loses positivity at a stage, or whose Newton iterations
            ! fail, is halved in the exploratory mode.
            do attempt = 0, max_halvings
                q_new = q(:, 1:n)
                step_flux = 0.0_wp
                stage_minima = huge(1.0_wp)
                if (implicit) then
                    call info%timers(timer_operator)%start()
                    call theta_step(q, n, n_ghost, all_widths, gamma, scheme, left_kind, &
                                    right_kind, fixed(:, 1), fixed(:, 2), residual, end_fluxes, &
                                    step, implicit_options, q_new, step_flux, report)
                    call info%timers(timer_operator)%stop()
                    positive = report%status == newton_converged
                    if (positive) stage_minima = minimum_density_pressure(q_new, gamma)
                end if
                do i = 1, size(alpha)
                    if (implicit) exit
                    if (i == 1) then
                        stage_residual = residual
                        stage_fluxes = end_fluxes
                    else
                        call info%timers(timer_operator)%start()
                        work(:, 1:n) = q_new
                        call apply_boundary(work, n, n_ghost, left_kind, right_kind, &
                                            fixed(:, 1), fixed(:, 2))
                        call spatial_residual(work, n, n_ghost, all_widths, gamma, scheme, &
                                              stage_residual, stage_fluxes, positive)
                        call info%timers(timer_operator)%stop()
                        if (.not. positive) exit
                    end if
                    q_new = alpha(i)*q(:, 1:n) + (1.0_wp - alpha(i))*(q_new + step*stage_residual)
                    step_flux = (1.0_wp - alpha(i))* &
                                (step_flux + step*(stage_fluxes(:, 2) - stage_fluxes(:, 1)))
                    positive = admissible(q_new, gamma)
                    if (.not. positive) exit
                    stage_minima = min(stage_minima, minimum_density_pressure(q_new, gamma))
                end do
                if (positive .or. differentiable .or. attempt == max_halvings) exit
                step = 0.5_wp*step
                lands = .false.
                record%halvings = record%halvings + 1
            end do
            if (.not. positive) then
                text = "density or pressure not positive after step "
                if (implicit) then
                    select case (report%status)
                    case (newton_not_converged)
                        text = "Newton's method did not reach time.newton_tolerance = "// &
                               format_real(config%time%newton_tolerance)// &
                               " in time.newton_max_iterations = "// &
                               format_integer(config%time%newton_max_iterations)//" at step "
                    case (newton_singular)
                        text = "the Newton matrix is singular at step "
                    case (newton_no_jacobian)
                        text = "the Jacobian met states that are not positive at step "
                    end select
                end if
                text = text//format_integer(record%steps + 1)//" (t = "// &
                       format_rounded(record%t*t_ref, 6)//")"
                if (differentiable) then
                    text = text//"; the differentiable mode does not shorten the steps,"// &
                           " so time.dt must be smaller"
                else
                    text = text//", even with the step halved "//format_integer(max_halvings)// &
                           " times"
                end if
                call messages%add(text)
                exit
            end if

            q(:, 1:n) = q_new
            record%boundary_flux = record%boundary_flux + step_flux
            record%max_cfl = max(record%max_cfl, step*rate)
            record%steps = record%steps + 1
            if (implicit) then
                record%newton_iterations = record%newton_iterations + report%iterations
                record%largest_newton = max(record%largest_newton, report%iterations)
            end if
            if (lands) then
                record%t = t_out(next)
            else
                record%t = record%t + step
            end if
            minima = minimum_density_pressure(q(:, 1:n), gamma)
            record%minima = min(record%minima, stage_minima)

            if (lands) then
                call take_snapshot(next)
                next = next + 1
            end if
            if (config%output%log_every > 0) then
                if (mod(record%steps, config%output%log_every) == 0) &
                    call logger%progress(record%steps, record%t*t_ref, config%time%t_final, &
                                         step*t_ref, step*rate, &
                                         [minima(1)*scales%density, minima(2)*scales%pressure])
            end if
            if (config%output%checkpoint_every > 0) then
                if (mod(record%steps, config%output%checkpoint_every) == 0) &
                    call save_checkpoint()
            end if
        end do

        info%completed = next > n_snapshots .and. messages%count() == 0
        if (config%output%checkpoint_every > 0 .and. record%steps > last_checkpoint .and. &
            .not. stopped) call save_checkpoint()
        info%final_totals = totals(q(:, 1:n), widths)
        call info%timers(timer_total)%stop()
        call copy_result()
        call report_end()
        if (options%write_files .and. .not. stopped) call write_run_metadata()
        result%info = info

    contains

        !> Continues the run from the checkpoint of the options.
        subroutine restart()
            type(checkpoint_t) :: checkpoint
            type(simulation_config_t) :: saved
            type(message_list_t) :: problems
            character(len=:), allocatable :: message, changed, name

            name = trim(options%restart_file)
            call read_checkpoint(name, checkpoint, status, message)
            if (status /= 0) then
                call messages%add(message)
                return
            end if
            call config_from_text(checkpoint%config_text, saved, problems)
            if (problems%count() > 0) then
                call messages%add("cannot restart from "//name// &
                                  ": its configuration does not read back: "//problems%get(1))
                return
            end if
            changed = changed_groups(saved, config)
            if (len(changed) > 0) then
                call messages%add("cannot restart from "//name// &
                                  ": it was written with other parameters in "//changed// &
                                  "; on restart only time.t_final, time.max_steps and the"// &
                                  " group &output may change")
                return
            end if
            if (size(checkpoint%q, 2) /= n) then
                call messages%add("cannot restart from "//name//": it has "// &
                                  format_integer(size(checkpoint%q, 2))//" cells, not "// &
                                  format_integer(n))
                return
            end if
            if (.not. checkpoint%record%t < t_final) then
                call messages%add("cannot restart from "//name//": it is at t = "// &
                                  format_real(checkpoint%record%t*t_ref)// &
                                  ", not before time.t_final = "// &
                                  format_real(config%time%t_final)//", so nothing is left")
                return
            end if
            cells = checkpoint%q
            fixed = checkpoint%fixed_states
            record = checkpoint%record
            info%restarted = .true.
            info%restart_file = name
            info%restart_step = record%steps
            info%restart_time = record%t
        end subroutine restart

        !> Records the solution at the output time t_k and writes it.
        subroutine take_snapshot(index)
            integer, intent(in) :: index

            type(snapshot_record_t) :: snapshot
            real(wp), allocatable :: q_input(:, :), w(:, :), q_exact(:, :), w_exact(:, :)
            character(len=:), allocatable :: name, message
            integer :: i

            call info%timers(timer_output)%start()
            snapshot%index = index
            snapshot%step = record%steps
            if (index == n_snapshots) then
                snapshot%time = config%time%t_final
            else
                snapshot%time = config%time%t_final*real(index, wp)/real(n_snapshots, wp)
            end if

            allocate (q_input(3, n), w(3, n))
            do i = 1, n
                q_input(:, i) = conservative_from_dimensionless(q(:, i), scales)
                w(:, i) = primitive_from_conservative(q_input(:, i), gamma)
            end do
            snapshot%totals = totals(q(:, 1:n), widths)
            snapshot%boundary_flux = record%boundary_flux
            if (result%exact%available .and. snapshot%time <= result%exact%valid_until) then
                allocate (q_exact(3, n), w_exact(3, n))
                call exact_averages(result%exact, result%mesh%faces, snapshot%time, q_exact)
                do i = 1, n
                    w_exact(:, i) = primitive_from_conservative(q_exact(:, i), gamma)
                end do
                snapshot%has_errors = .true.
                snapshot%errors = error_norms(w, w_exact, result%mesh%widths)
            end if
            call add_snapshot(record, snapshot)

            if (options%write_files) then
                name = folder//"/solution_"//snapshot_label(index, n_snapshots)//".csv"
                call write_solution_csv(name, result%mesh%centres, w, status, message)
                if (status /= 0) then
                    call messages%add("cannot write "//name//": "//message)
                    stopped = .true.
                end if
            end if
            call info%timers(timer_output)%stop()
        end subroutine take_snapshot

        !> Writes the checkpoint of the current state.
        subroutine save_checkpoint()
            type(checkpoint_t) :: checkpoint
            character(len=:), allocatable :: message

            last_checkpoint = record%steps
            if (.not. options%write_files) return
            call info%timers(timer_output)%start()
            checkpoint%config_text = config_text
            checkpoint%record = record
            checkpoint%q = q(:, 1:n)
            checkpoint%fixed_states = fixed
            call write_checkpoint(folder//"/checkpoint.bin", checkpoint, status, message)
            if (status /= 0) then
                call messages%add("cannot write the checkpoint "//folder// &
                                  "/checkpoint.bin: "//message)
                stopped = .true.
            end if
            call info%timers(timer_output)%stop()
        end subroutine save_checkpoint

        !> Writes run.json.
        subroutine write_run_metadata()
            character(len=:), allocatable :: message
            integer :: i

            do i = 1, messages%count()
                call append_string(info%messages, messages%get(i))
            end do
            call write_metadata(folder//"/run.json", config, record, info, status, message)
            if (status /= 0) call messages%add("cannot write "//folder//"/run.json: "//message)
        end subroutine write_run_metadata

        !> Copies the outcome, in the units of the input, to the result.
        subroutine copy_result()
            real(wp) :: units(3)
            integer :: i

            result%completed = info%completed
            result%record = record
            result%time = record%t*t_ref
            result%folder = folder
            units = conservative_from_dimensionless([1.0_wp, 1.0_wp, 1.0_wp], scales)* &
                    scales%length
            result%initial_totals = record%initial_totals*units
            result%final_totals = info%final_totals*units
            result%boundary_flux = record%boundary_flux*units
            result%defect = (info%final_totals - record%initial_totals + record%boundary_flux)* &
                            units
            result%minima = [record%minima(1)*scales%density, record%minima(2)*scales%pressure]
            if (allocated(q)) then
                allocate (result%q(3, n))
                do i = 1, n
                    result%q(:, i) = conservative_from_dimensionless(q(:, i), scales)
                end do
            end if
            result%info = info
        end subroutine copy_result

        !> First lines of the progress messages.
        subroutine describe_run()
            character(len=:), allocatable :: line

            call logger%message("sod1d "//version_string//": "//info%input_name)
            line = trim(config%initial_condition%problem)//", "//format_integer(n)//" cells ("// &
                   trim(config%mesh%spacing)//"), "//trim(config%scheme%flux)//" flux, "// &
                   trim(config%scheme%reconstruction)//" reconstruction"
            if (config%scheme%reconstruction == "muscl") then
                line = line//" ("//trim(config%scheme%variables)//" variables, "// &
                       trim(config%scheme%limiter)//" limiter"
                if (config%scheme%positivity) line = line//", positivity limiter"
                line = line//")"
            end if
            line = line//", "//trim(config%time%integrator)
            if (implicit) then
                line = line//" (theta = "//format_real(config%time%theta)//", "
                if (config%time%linearized) then
                    line = line//"linearized"
                else
                    line = line//"Newton to "//format_real(config%time%newton_tolerance)
                end if
                line = line//", "//trim(merge("analytic          ", "finite-difference ", &
                                              implicit_options%jacobian == jacobian_analytic))// &
                       " Jacobian)"
            end if
            line = line//", "
            if (prescribed) then
                line = line//"dt = "//format_real(config%time%dt)
            else
                line = line//"CFL "//format_real(config%time%cfl)
            end if
            call logger%message(line//", to t = "//format_real(config%time%t_final)//" ("// &
                                trim(config%scheme%mode)//" mode)")
            if (info%restarted) call logger%message("continuing "//info%restart_file// &
                                                    " from step "// &
                                                    format_integer(info%restart_step)// &
                                                    ", t = "// &
                                                    format_rounded(info%restart_time*t_ref, 6))
        end subroutine describe_run

        !> Last line of the progress messages.
        subroutine report_end()
            character(len=:), allocatable :: line

            if (info%completed) then
                line = "completed: "
            else
                line = "stopped: "
            end if
            line = line//format_integer(record%steps)//" steps, t = "// &
                   format_rounded(record%t*t_ref, 6)//", "// &
                   format_rounded(info%timers(timer_total)%wall, 3)//" s"
            if (len(folder) > 0) line = line//"; results in "//folder
            call logger%message(line)
        end subroutine report_end

    end subroutine run_simulation

    !> Groups of `current` with parameters that differ from those of `saved`,
    !> other than time.t_final, time.max_steps and the group &output, which a
    !> restart may change: "&mesh, &scheme", or "" when there is none.
    pure function changed_groups(saved, current) result(list)
        type(simulation_config_t), intent(in) :: saved     !! configuration of the checkpoint
        type(simulation_config_t), intent(in) :: current   !! configuration of the restart
        character(len=:), allocatable :: list              !! groups that differ

        character(len=*), parameter :: names(6) = [character(len=18) :: &
                                                   "&physics", "&mesh", "&initial_condition", &
                                                   "&boundary", "&scheme", "&time"]
        type(simulation_config_t) :: mixed
        logical :: differs(6)
        integer :: k

        mixed = current
        mixed%physics = saved%physics
        differs(1) = .not. same_config(mixed, current)
        mixed = current
        mixed%mesh = saved%mesh
        differs(2) = .not. same_config(mixed, current)
        mixed = current
        mixed%initial_condition = saved%initial_condition
        differs(3) = .not. same_config(mixed, current)
        mixed = current
        mixed%boundary = saved%boundary
        differs(4) = .not. same_config(mixed, current)
        mixed = current
        mixed%scheme = saved%scheme
        differs(5) = .not. same_config(mixed, current)
        mixed = current
        mixed%time%integrator = saved%time%integrator
        mixed%time%cfl = saved%time%cfl
        mixed%time%dt = saved%time%dt
        differs(6) = .not. same_config(mixed, current)

        list = ""
        do k = 1, size(names)
            if (.not. differs(k)) cycle
            if (len(list) > 0) list = list//", "
            list = list//trim(names(k))
        end do
    end function changed_groups

    !> Kind of spacing of a mesh.
    pure function spacing_of(name) result(kind)
        character(len=*), intent(in) :: name
        integer :: kind

        kind = spacing_uniform
        if (name == "sine") kind = spacing_sine
    end function spacing_of

    !> Kind of initial data.
    pure function problem_of(name) result(kind)
        character(len=*), intent(in) :: name
        integer :: kind

        select case (name)
        case ("woodward_colella")
            kind = problem_woodward_colella
        case ("shu_osher")
            kind = problem_shu_osher
        case ("density_wave")
            kind = problem_density_wave
        case default
            kind = problem_riemann
        end select
    end function problem_of

    !> Kind of boundary condition.
    pure function boundary_of(name) result(kind)
        character(len=*), intent(in) :: name
        integer :: kind

        select case (name)
        case ("reflective")
            kind = boundary_reflective
        case ("periodic")
            kind = boundary_periodic
        case ("dirichlet")
            kind = boundary_dirichlet
        case default
            kind = boundary_transmissive
        end select
    end function boundary_of

end module sod1d_simulation
