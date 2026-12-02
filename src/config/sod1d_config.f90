!> Configuration of a simulation: one derived type per namelist group of the
!> input file, with the documented defaults, and the validation of a complete
!> configuration.
!>
!> The defaults describe Sod's problem on [0, 1] with 400 cells, solved to
!> t = 0.2 by the first-order scheme, so that an empty input file is a valid
!> case. The options of each group grow as the phases of ROADMAP.md add
!> methods; `docs/input.md` documents every parameter.
!>
!> Values are kept in the units of the input file; `reference_scales_of` gives
!> the scales that make them dimensionless (module `sod1d_nondim`).
module sod1d_config
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
    use sod1d_kinds, only: wp
    use sod1d_strings, only: format_integer, format_real
    use sod1d_messages, only: message_list_t
    use sod1d_nondim, only: reference_scales_t
    implicit none(type, external)
    private

    public :: name_len, path_len
    public :: physics_config_t, mesh_config_t, initial_condition_config_t
    public :: boundary_config_t, scheme_config_t, time_config_t, output_config_t
    public :: simulation_config_t
    public :: group_names
    public :: units_choices, spacing_choices, problem_choices, boundary_choices
    public :: mode_choices, flux_choices, reconstruction_choices, variables_choices
    public :: limiter_choices, integrator_choices, jacobian_choices
    public :: validate_config, reference_scales_of, cfl_limit, same_config

    !> Length of the option names and of the paths.
    integer, parameter :: name_len = 32, path_len = 512

    !> Names of the namelist groups, in the order in which they are written.
    character(len=*), parameter :: group_names(*) = [character(len=17) :: &
                                                     "physics", "mesh", "initial_condition", &
                                                     "boundary", "scheme", "time", "output"]

    !> Accepted values of the options.
    character(len=*), parameter :: units_choices(*) = [character(len=13) :: &
                                                       "dimensionless", "si"]
    character(len=*), parameter :: spacing_choices(*) = [character(len=7) :: "uniform", "sine"]
    character(len=*), parameter :: problem_choices(*) = [character(len=16) :: &
                                                         "riemann", "woodward_colella", &
                                                         "shu_osher", "density_wave"]
    character(len=*), parameter :: boundary_choices(*) = [character(len=12) :: &
                                                          "transmissive", "reflective", &
                                                          "periodic", "dirichlet"]
    character(len=*), parameter :: mode_choices(*) = [character(len=14) :: &
                                                      "exploratory", "differentiable"]
    character(len=*), parameter :: flux_choices(*) = [character(len=14) :: &
                                                      "rusanov", "hll", "hllc", "roe", &
                                                      "godunov", "steger_warming", &
                                                      "van_leer", "ausm_plus"]
    character(len=*), parameter :: reconstruction_choices(*) = [character(len=8) :: &
                                                                "constant", "muscl"]
    character(len=*), parameter :: variables_choices(*) = [character(len=14) :: &
                                                           "primitive", "conservative", &
                                                           "characteristic"]
    character(len=*), parameter :: limiter_choices(*) = [character(len=10) :: &
                                                         "van_albada", "minmod", "mc", &
                                                         "superbee", "van_leer"]
    character(len=*), parameter :: integrator_choices(*) = [character(len=13) :: &
                                                            "forward_euler", "ssp_rk2", &
                                                            "ssp_rk3", "theta"]
    character(len=*), parameter :: jacobian_choices(*) = [character(len=18) :: &
                                                          "auto", "analytic", &
                                                          "finite_differences"]
    !> Fluxes with analytic Jacobians (`sod1d_flux_jacobians`).
    character(len=*), parameter :: analytic_fluxes(*) = [character(len=14) :: &
                                                         "rusanov", "hll", "steger_warming", &
                                                         "van_leer"]

    !> Group `&physics`: gas and units.
    type :: physics_config_t
        real(wp) :: gamma = 1.4_wp                           !! ratio of specific heats
        character(len=name_len) :: units = "dimensionless"  !! "dimensionless" or "si"
        real(wp) :: length_ref = 0.0_wp    !! reference length (si); 0: length of the domain
        real(wp) :: density_ref = 0.0_wp   !! reference density (si); 0: left density
        real(wp) :: pressure_ref = 0.0_wp  !! reference pressure (si); 0: left pressure
    end type physics_config_t

    !> Group `&mesh`: domain and cells.
    type :: mesh_config_t
        character(len=name_len) :: spacing = "uniform"  !! distribution of the cells
        real(wp) :: stretching = 0.0_wp                 !! amplitude of the sine spacing
        real(wp) :: x_min = 0.0_wp                      !! left end of the domain
        real(wp) :: x_max = 1.0_wp                      !! right end of the domain
        integer :: n_cells = 400                        !! number of cells
    end type mesh_config_t

    !> Group `&initial_condition`: initial data.
    type :: initial_condition_config_t
        character(len=name_len) :: problem = "riemann"  !! kind of initial data
        real(wp) :: x0 = 0.5_wp                         !! position of the discontinuity
        real(wp) :: left(3) = [1.0_wp, 0.0_wp, 1.0_wp]      !! left state [rho, u, p]
        real(wp) :: right(3) = [0.125_wp, 0.0_wp, 0.1_wp]   !! right state [rho, u, p]
    end type initial_condition_config_t

    !> Group `&boundary`: conditions at the ends of the domain.
    type :: boundary_config_t
        character(len=name_len) :: left = "transmissive"   !! condition at x_min
        character(len=name_len) :: right = "transmissive"  !! condition at x_max
    end type boundary_config_t

    !> Group `&scheme`: spatial discretization and mode of the run.
    type :: scheme_config_t
        character(len=name_len) :: mode = "exploratory"        !! or "differentiable"
        character(len=name_len) :: flux = "rusanov"            !! numerical flux
        character(len=name_len) :: reconstruction = "constant" !! reconstruction
        character(len=name_len) :: variables = "primitive"     !! variables of MUSCL
        character(len=name_len) :: limiter = "van_albada"      !! slope limiter of MUSCL
        logical :: positivity = .true.  !! positivity limiter of MUSCL
        real(wp) :: smoothing = 0.0_wp  !! smoothing parameter of the smooth operations
        real(wp) :: entropy_fix = 0.1_wp  !! Harten's delta over |u~| + a~ (Roe flux)
    end type scheme_config_t

    !> Group `&time`: time integration.
    type :: time_config_t
        character(len=name_len) :: integrator = "forward_euler"  !! time integrator
        real(wp) :: t_final = 0.2_wp      !! final time
        real(wp) :: cfl = 0.8_wp          !! CFL number of the adaptive time step
        real(wp) :: dt = 0.0_wp           !! prescribed time step; 0: adaptive
        integer :: max_steps = 1000000    !! largest number of time steps
        real(wp) :: theta = 1.0_wp        !! theta of the theta-method, in [1/2, 1]
        real(wp) :: newton_tolerance = 1.0e-10_wp  !! scaled residual of Newton's method
        integer :: newton_max_iterations = 25      !! Newton iterations of a step
        logical :: linearized = .false.            !! one Newton iteration per step
        character(len=name_len) :: jacobian = "auto"  !! Jacobian of Newton's method
    end type time_config_t

    !> Group `&output`: results.
    type :: output_config_t
        character(len=path_len) :: folder = ""  !! results folder; "": results/<input name>
        integer :: n_snapshots = 1   !! solutions written at k t_final / n_snapshots
        integer :: log_every = 100   !! steps between progress lines; 0: none
        integer :: checkpoint_every = 0  !! steps between checkpoints; 0: none
    end type output_config_t

    !> Complete configuration of a simulation.
    type :: simulation_config_t
        type(physics_config_t) :: physics                      !! group &physics
        type(mesh_config_t) :: mesh                            !! group &mesh
        type(initial_condition_config_t) :: initial_condition  !! group &initial_condition
        type(boundary_config_t) :: boundary                    !! group &boundary
        type(scheme_config_t) :: scheme                        !! group &scheme
        type(time_config_t) :: time                            !! group &time
        type(output_config_t) :: output                        !! group &output
    end type simulation_config_t

contains

    !> Checks a complete configuration and adds one message per problem found
    !> to `messages`; the configuration is valid when no message is added.
    pure subroutine validate_config(config, messages)
        type(simulation_config_t), intent(in) :: config   !! configuration to check
        type(message_list_t), intent(inout) :: messages   !! problems found

        call validate_physics(config, messages)
        call validate_mesh(config, messages)
        call validate_initial_condition(config, messages)
        call validate_boundary(config, messages)
        call validate_scheme(config, messages)
        call validate_time(config, messages)
        call validate_output(config, messages)
    end subroutine validate_config

    !> Reference scales of the configuration.
    !>
    !> With units = "dimensionless" the scales are 1. With units = "si" a
    !> reference value of 0 is replaced by its default: the length of the
    !> domain, and the density and the pressure of the left state.
    pure function reference_scales_of(config) result(scales)
        type(simulation_config_t), intent(in) :: config  !! configuration
        type(reference_scales_t) :: scales               !! reference scales

        if (config%physics%units /= "si") return

        scales%length = config%mesh%x_max - config%mesh%x_min
        scales%density = config%initial_condition%left(1)
        scales%pressure = config%initial_condition%left(3)
        if (is_positive(config%physics%length_ref)) scales%length = config%physics%length_ref
        if (is_positive(config%physics%density_ref)) scales%density = config%physics%density_ref
        if (is_positive(config%physics%pressure_ref)) &
            scales%pressure = config%physics%pressure_ref
    end function reference_scales_of

    !> Largest CFL number of the selected reconstruction and time integrator:
    !> 1 for constant reconstruction and 1/2 for MUSCL, under which a forward
    !> Euler step keeps the total variation of a scalar law bounded and, with
    !> the positivity limiter and a positive flux, the density and pressure
    !> positive. The strong-stability-preserving Runge-Kutta methods are convex
    !> combinations of forward Euler steps, so their limit is the same. The
    !> theta-method, A-stable for theta >= 1/2, has no limit: huge(1.0). 0
    !> for an unknown reconstruction or integrator.
    pure function cfl_limit(config) result(limit)
        type(simulation_config_t), intent(in) :: config  !! configuration
        real(wp) :: limit                                !! largest CFL number

        if (.not. any(config%time%integrator == integrator_choices)) then
            limit = 0.0_wp
        else if (config%time%integrator == "theta") then
            limit = huge(1.0_wp)
        else if (config%scheme%reconstruction == "constant") then
            limit = 1.0_wp
        else if (config%scheme%reconstruction == "muscl") then
            limit = 0.5_wp
        else
            limit = 0.0_wp
        end if
    end function cfl_limit

    !> Whether two configurations are equal in every parameter.
    pure function same_config(a, b) result(same)
        type(simulation_config_t), intent(in) :: a  !! first configuration
        type(simulation_config_t), intent(in) :: b  !! second configuration
        logical :: same                             !! .true. if they are equal

        same = same_real(a%physics%gamma, b%physics%gamma) .and. &
               a%physics%units == b%physics%units .and. &
               same_real(a%physics%length_ref, b%physics%length_ref) .and. &
               same_real(a%physics%density_ref, b%physics%density_ref) .and. &
               same_real(a%physics%pressure_ref, b%physics%pressure_ref) .and. &
               a%mesh%spacing == b%mesh%spacing .and. &
               same_real(a%mesh%stretching, b%mesh%stretching) .and. &
               same_real(a%mesh%x_min, b%mesh%x_min) .and. &
               same_real(a%mesh%x_max, b%mesh%x_max) .and. &
               a%mesh%n_cells == b%mesh%n_cells .and. &
               a%initial_condition%problem == b%initial_condition%problem .and. &
               same_real(a%initial_condition%x0, b%initial_condition%x0) .and. &
               all(same_real(a%initial_condition%left, b%initial_condition%left)) .and. &
               all(same_real(a%initial_condition%right, b%initial_condition%right)) .and. &
               a%boundary%left == b%boundary%left .and. &
               a%boundary%right == b%boundary%right .and. &
               a%scheme%mode == b%scheme%mode .and. &
               a%scheme%flux == b%scheme%flux .and. &
               a%scheme%reconstruction == b%scheme%reconstruction .and. &
               a%scheme%variables == b%scheme%variables .and. &
               a%scheme%limiter == b%scheme%limiter .and. &
               (a%scheme%positivity .eqv. b%scheme%positivity) .and. &
               same_real(a%scheme%smoothing, b%scheme%smoothing) .and. &
               same_real(a%scheme%entropy_fix, b%scheme%entropy_fix) .and. &
               a%time%integrator == b%time%integrator .and. &
               same_real(a%time%t_final, b%time%t_final) .and. &
               same_real(a%time%cfl, b%time%cfl) .and. &
               same_real(a%time%dt, b%time%dt) .and. &
               a%time%max_steps == b%time%max_steps .and. &
               same_real(a%time%theta, b%time%theta) .and. &
               same_real(a%time%newton_tolerance, b%time%newton_tolerance) .and. &
               a%time%newton_max_iterations == b%time%newton_max_iterations .and. &
               (a%time%linearized .eqv. b%time%linearized) .and. &
               a%time%jacobian == b%time%jacobian .and. &
               a%output%folder == b%output%folder .and. &
               a%output%n_snapshots == b%output%n_snapshots .and. &
               a%output%log_every == b%output%log_every .and. &
               a%output%checkpoint_every == b%output%checkpoint_every
    end function same_config

    !> Checks of the group &physics.
    pure subroutine validate_physics(config, messages)
        type(simulation_config_t), intent(in) :: config
        type(message_list_t), intent(inout) :: messages

        logical :: ok

        associate (physics => config%physics)
            call check_finite(messages, "physics.gamma", physics%gamma, ok)
            if (ok) then
                if (physics%gamma <= 1.0_wp) &
                    call messages%add(real_item("physics.gamma", physics%gamma)// &
                                      ": must be greater than 1")
            end if
            call check_choice(messages, "physics.units", physics%units, units_choices)
            call check_reference(messages, "physics.length_ref", physics%length_ref, &
                                 physics%units)
            call check_reference(messages, "physics.density_ref", physics%density_ref, &
                                 physics%units)
            call check_reference(messages, "physics.pressure_ref", physics%pressure_ref, &
                                 physics%units)
        end associate
    end subroutine validate_physics

    !> Checks of the group &mesh.
    pure subroutine validate_mesh(config, messages)
        type(simulation_config_t), intent(in) :: config
        type(message_list_t), intent(inout) :: messages

        logical :: min_ok, max_ok, ok

        associate (mesh => config%mesh)
            call check_choice(messages, "mesh.spacing", mesh%spacing, spacing_choices)
            call check_finite(messages, "mesh.stretching", mesh%stretching, ok)
            if (ok) then
                if (abs(mesh%stretching) >= 1.0_wp) then
                    call messages%add(real_item("mesh.stretching", mesh%stretching)// &
                                      ": must lie in (-1, 1)")
                else if (abs(mesh%stretching) > 0.0_wp .and. mesh%spacing /= "sine") then
                    call messages%add(real_item("mesh.stretching", mesh%stretching)// &
                                      ": used only with mesh.spacing = ""sine""")
                end if
            end if
            call check_finite(messages, "mesh.x_min", mesh%x_min, min_ok)
            call check_finite(messages, "mesh.x_max", mesh%x_max, max_ok)
            if (min_ok .and. max_ok) then
                if (mesh%x_max <= mesh%x_min) &
                    call messages%add(real_item("mesh.x_max", mesh%x_max)// &
                                      ": must be greater than mesh.x_min = "// &
                                      format_real(mesh%x_min))
            end if
            if (mesh%n_cells < 1) then
                call messages%add("mesh.n_cells = "//format_integer(mesh%n_cells)// &
                                  ": must be at least 1")
            else if (config%scheme%reconstruction == "muscl" .and. mesh%n_cells < 2) then
                ! The two ghost cells on each side copy or mirror two cells.
                call messages%add("mesh.n_cells = "//format_integer(mesh%n_cells)// &
                                  ": must be at least 2 with MUSCL")
            end if
        end associate
    end subroutine validate_mesh

    !> Checks of the group &initial_condition.
    pure subroutine validate_initial_condition(config, messages)
        type(simulation_config_t), intent(in) :: config
        type(message_list_t), intent(inout) :: messages

        logical :: ok

        associate (ic => config%initial_condition, mesh => config%mesh)
            call check_choice(messages, "initial_condition.problem", ic%problem, &
                              problem_choices)
            call check_finite(messages, "initial_condition.x0", ic%x0, ok)
            ! The range is checked only when the ends of the domain are finite,
            ! and only for the problems that use x0.
            if (ic%problem /= "riemann" .and. ic%problem /= "shu_osher") ok = .false.
            if (ok .and. ieee_is_finite(mesh%x_min) .and. ieee_is_finite(mesh%x_max)) then
                if (.not. (ic%x0 > mesh%x_min .and. ic%x0 < mesh%x_max)) &
                    call messages%add(real_item("initial_condition.x0", ic%x0)// &
                                      ": must lie inside (mesh.x_min, mesh.x_max) = ("// &
                                      format_real(mesh%x_min)//", "// &
                                      format_real(mesh%x_max)//")")
            end if
            call check_state(messages, "initial_condition.left", ic%left)
            call check_state(messages, "initial_condition.right", ic%right)
        end associate
    end subroutine validate_initial_condition

    !> Checks of the group &boundary.
    pure subroutine validate_boundary(config, messages)
        type(simulation_config_t), intent(in) :: config
        type(message_list_t), intent(inout) :: messages

        logical :: left_periodic, right_periodic

        associate (boundary => config%boundary)
            call check_choice(messages, "boundary.left", boundary%left, boundary_choices)
            call check_choice(messages, "boundary.right", boundary%right, boundary_choices)
            left_periodic = boundary%left == "periodic"
            right_periodic = boundary%right == "periodic"
            if (left_periodic .neqv. right_periodic) &
                call messages%add("boundary.left = """//trim(boundary%left)// &
                                  """, boundary.right = """//trim(boundary%right)// &
                                  """: periodic conditions must be set at both ends")
        end associate
    end subroutine validate_boundary

    !> Checks of the group &scheme.
    pure subroutine validate_scheme(config, messages)
        type(simulation_config_t), intent(in) :: config
        type(message_list_t), intent(inout) :: messages

        logical :: ok

        associate (scheme => config%scheme)
            call check_choice(messages, "scheme.mode", scheme%mode, mode_choices)
            call check_choice(messages, "scheme.flux", scheme%flux, flux_choices)
            call check_choice(messages, "scheme.reconstruction", scheme%reconstruction, &
                              reconstruction_choices)
            call check_choice(messages, "scheme.variables", scheme%variables, variables_choices)
            call check_choice(messages, "scheme.limiter", scheme%limiter, limiter_choices)
            if (scheme%mode == "differentiable" .and. scheme%reconstruction == "muscl" .and. &
                scheme%limiter /= "van_albada" .and. any(scheme%limiter == limiter_choices)) &
                call messages%add("scheme.limiter = """//trim(scheme%limiter)//""""// &
                                  ": not differentiable, so it cannot be used in the "// &
                                  "differentiable mode; the van Albada limiter is smooth")
            call check_finite(messages, "scheme.smoothing", scheme%smoothing, ok)
            if (ok) then
                if (scheme%smoothing < 0.0_wp) then
                    call messages%add(real_item("scheme.smoothing", scheme%smoothing)// &
                                      ": must be nonnegative")
                else if (scheme%mode == "differentiable" .and. &
                         scheme%smoothing <= 0.0_wp) then
                    call messages%add(real_item("scheme.smoothing", scheme%smoothing)// &
                                      ": must be positive in the differentiable mode")
                end if
            end if
            if (scheme%mode == "differentiable" .and. scheme%flux == "godunov") &
                call messages%add("scheme.flux = ""godunov"": the Godunov flux is not "// &
                                  "differentiable, so it cannot be used in the "// &
                                  "differentiable mode")
            call check_finite(messages, "scheme.entropy_fix", scheme%entropy_fix, ok)
            if (ok) then
                if (scheme%entropy_fix < 0.0_wp .or. scheme%entropy_fix > 1.0_wp) &
                    call messages%add(real_item("scheme.entropy_fix", scheme%entropy_fix)// &
                                      ": must lie in [0, 1]")
            end if
        end associate
    end subroutine validate_scheme

    !> Checks of the group &time.
    pure subroutine validate_time(config, messages)
        type(simulation_config_t), intent(in) :: config
        type(message_list_t), intent(inout) :: messages

        real(wp) :: limit
        logical :: ok

        associate (time => config%time)
            call check_choice(messages, "time.integrator", time%integrator, &
                              integrator_choices)
            call check_finite(messages, "time.t_final", time%t_final, ok)
            if (ok) then
                if (time%t_final <= 0.0_wp) &
                    call messages%add(real_item("time.t_final", time%t_final)// &
                                      ": must be positive")
            end if
            ! The CFL number sets the adaptive steps; with prescribed steps
            ! (dt > 0) it is not used, and the run checks the CFL number of
            ! each step against the limit instead.
            limit = cfl_limit(config)
            call check_finite(messages, "time.cfl", time%cfl, ok)
            if (ok .and. limit > 0.0_wp .and. .not. time%dt > 0.0_wp) then
                if (limit >= huge(1.0_wp)) then
                    if (time%cfl <= 0.0_wp) &
                        call messages%add(real_item("time.cfl", time%cfl)//": must be positive")
                else if (time%cfl <= 0.0_wp .or. time%cfl > limit) then
                    call messages%add(real_item("time.cfl", time%cfl)//": must lie in (0, "// &
                                      format_real(limit)// &
                                      "] for this integrator and reconstruction")
                end if
            end if
            call check_finite(messages, "time.dt", time%dt, ok)
            if (ok) then
                if (time%dt < 0.0_wp) then
                    call messages%add(real_item("time.dt", time%dt)// &
                                      ": must be nonnegative (0 selects the adaptive step)")
                else if (config%scheme%mode == "differentiable" .and. time%dt <= 0.0_wp) then
                    call messages%add(real_item("time.dt", time%dt)// &
                                      ": must be positive in the differentiable mode,"// &
                                      " which prescribes the time steps")
                end if
            end if
            if (time%max_steps < 1) &
                call messages%add("time.max_steps = "//format_integer(time%max_steps)// &
                                  ": must be at least 1")
            call validate_implicit(config, messages)
        end associate
    end subroutine validate_time

    !> Checks of the parameters of the theta-method, which apply whatever the
    !> integrator, so that a case can switch to it with valid values.
    pure subroutine validate_implicit(config, messages)
        type(simulation_config_t), intent(in) :: config
        type(message_list_t), intent(inout) :: messages

        logical :: ok

        associate (time => config%time)
            call check_finite(messages, "time.theta", time%theta, ok)
            if (ok) then
                if (time%theta < 0.5_wp .or. time%theta > 1.0_wp) &
                    call messages%add(real_item("time.theta", time%theta)// &
                                      ": must lie in [0.5, 1], where the theta-method is"// &
                                      " A-stable")
            end if
            call check_finite(messages, "time.newton_tolerance", time%newton_tolerance, ok)
            if (ok) then
                if (time%newton_tolerance <= 0.0_wp .or. time%newton_tolerance >= 1.0_wp) &
                    call messages%add(real_item("time.newton_tolerance", &
                                                time%newton_tolerance)//": must lie in (0, 1)")
            end if
            if (time%newton_max_iterations < 1) &
                call messages%add("time.newton_max_iterations = "// &
                                  format_integer(time%newton_max_iterations)// &
                                  ": must be at least 1")
            call check_choice(messages, "time.jacobian", time%jacobian, jacobian_choices)
            if (time%integrator /= "theta") return
            if (time%jacobian == "analytic" .and. &
                (config%scheme%reconstruction /= "constant" .or. &
                 .not. any(config%scheme%flux == analytic_fluxes))) &
                call messages%add("time.jacobian = ""analytic"": the analytic Jacobian exists"// &
                                  " for constant reconstruction with the fluxes rusanov, hll,"// &
                                  " steger_warming and van_leer; use ""finite_differences"""// &
                                  " or ""auto""")
            if (time%linearized .and. config%scheme%mode == "differentiable") &
                call messages%add("time.linearized = .true.: the linearized theta-method is"// &
                                  " not differentiable without second derivatives, so it"// &
                                  " cannot be used in the differentiable mode")
        end associate
    end subroutine validate_implicit

    !> Checks of the group &output.
    pure subroutine validate_output(config, messages)
        type(simulation_config_t), intent(in) :: config
        type(message_list_t), intent(inout) :: messages

        associate (output => config%output)
            if (output%n_snapshots < 1) &
                call messages%add("output.n_snapshots = "// &
                                  format_integer(output%n_snapshots)//": must be at least 1")
            if (output%log_every < 0) &
                call messages%add("output.log_every = "//format_integer(output%log_every)// &
                                  ": must be nonnegative (0 disables the progress lines)")
            if (output%checkpoint_every < 0) &
                call messages%add("output.checkpoint_every = "// &
                                  format_integer(output%checkpoint_every)// &
                                  ": must be nonnegative (0 disables the checkpoints)")
        end associate
    end subroutine validate_output

    !> Sets `ok` to whether `x` is finite, adding a message if it is not.
    pure subroutine check_finite(messages, name, x, ok)
        type(message_list_t), intent(inout) :: messages
        character(len=*), intent(in) :: name
        real(wp), intent(in) :: x
        logical, intent(out) :: ok

        ok = ieee_is_finite(x)
        if (.not. ok) call messages%add(real_item(name, x)//": must be finite")
    end subroutine check_finite

    !> Adds a message if `value` is not one of `choices`.
    pure subroutine check_choice(messages, name, value, choices)
        type(message_list_t), intent(inout) :: messages
        character(len=*), intent(in) :: name
        character(len=*), intent(in) :: value
        character(len=*), intent(in) :: choices(:)

        character(len=:), allocatable :: list
        integer :: i

        if (any(choices == value)) return

        list = trim(choices(1))
        do i = 2, size(choices)
            list = list//", "//trim(choices(i))
        end do
        call messages%add(name//" = """//trim(value)//""": must be one of: "//list)
    end subroutine check_choice

    !> Checks a reference value: finite, nonnegative, and given only with
    !> units = "si".
    pure subroutine check_reference(messages, name, value, units)
        type(message_list_t), intent(inout) :: messages
        character(len=*), intent(in) :: name
        real(wp), intent(in) :: value
        character(len=*), intent(in) :: units

        logical :: ok

        call check_finite(messages, name, value, ok)
        if (.not. ok) return
        if (value < 0.0_wp) then
            call messages%add(real_item(name, value)// &
                              ": must be positive (or 0 for its default)")
        else if (value > 0.0_wp .and. units /= "si") then
            call messages%add(real_item(name, value)// &
                              ": reference values are used only with physics.units = ""si""")
        end if
    end subroutine check_reference

    !> Checks a primitive state [rho, u, p]: finite, rho > 0 and p > 0.
    pure subroutine check_state(messages, name, w)
        type(message_list_t), intent(inout) :: messages
        character(len=*), intent(in) :: name
        real(wp), intent(in) :: w(3)

        character(len=*), parameter :: quantity(3) = [character(len=8) :: &
                                                      "density", "velocity", "pressure"]
        integer :: k
        logical :: ok

        do k = 1, 3
            call check_finite(messages, name//"("//format_integer(k)//")", w(k), ok)
            if (.not. ok .or. k == 2) cycle
            if (w(k) <= 0.0_wp) &
                call messages%add(real_item(name//"("//format_integer(k)//")", w(k))// &
                                  ": the "//trim(quantity(k))//" must be positive")
        end do
    end subroutine check_state

    !> Whether two reals are equal; two NaN values count as equal.
    elemental function same_real(a, b) result(same)
        real(wp), intent(in) :: a
        real(wp), intent(in) :: b
        logical :: same

        if (ieee_is_nan(a) .or. ieee_is_nan(b)) then
            same = ieee_is_nan(a) .and. ieee_is_nan(b)
        else
            same = a <= b .and. a >= b
        end if
    end function same_real

    !> Whether `x` is a number greater than 0; .false. for NaN, without
    !> comparing it.
    elemental function is_positive(x) result(positive)
        real(wp), intent(in) :: x
        logical :: positive

        positive = .false.
        if (.not. ieee_is_nan(x)) positive = x > 0.0_wp
    end function is_positive

    !> Text "name = value" of a real parameter.
    pure function real_item(name, x) result(text)
        character(len=*), intent(in) :: name
        real(wp), intent(in) :: x
        character(len=:), allocatable :: text

        text = name//" = "//format_real(x)
    end function real_item

end module sod1d_config
