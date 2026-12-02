!> Tests for the configuration: defaults, reference scales and validation.
module test_config
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use sod1d_kinds, only: wp
    use sod1d_messages, only: message_list_t
    use sod1d_nondim, only: reference_scales_t
    use sod1d_config, only: simulation_config_t, validate_config, reference_scales_of, &
                            cfl_limit, same_config
    use testdrive, only: new_unittest, unittest_type, error_type, test_failed
    use test_utils, only: check_close
    implicit none(type, external)
    private

    public :: collect_config

contains

    !> Collects the tests of this suite.
    subroutine collect_config(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

        testsuite = [ &
                    new_unittest("defaults are Sod's problem and valid", test_defaults), &
                    new_unittest("valid differentiable configuration", test_differentiable), &
                    new_unittest("reference scales", test_reference_scales), &
                    new_unittest("comparison of configurations", test_same_config), &
                    new_unittest("checks of &physics", test_physics_checks), &
                    new_unittest("checks of &mesh", test_mesh_checks), &
                    new_unittest("checks of &initial_condition", test_initial_condition_checks), &
                    new_unittest("checks of &boundary", test_boundary_checks), &
                    new_unittest("checks of &scheme", test_scheme_checks), &
                    new_unittest("checks of &time", test_time_checks), &
                    new_unittest("checks of the implicit steps", test_implicit_checks), &
                    new_unittest("checks of &output", test_output_checks), &
                    new_unittest("every problem is reported", test_all_reported) &
                    ]
    end subroutine collect_config

    !> The default configuration is Sod's problem and passes the validation.
    subroutine test_defaults(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config

        call check_close(error, [config%physics%gamma, config%mesh%x_min, config%mesh%x_max, &
                                 config%initial_condition%x0, config%time%t_final], &
                         [1.4_wp, 0.0_wp, 1.0_wp, 0.5_wp, 0.2_wp], 0.0_wp, 0.0_wp, &
                         "default gamma, domain, x0 and final time")
        if (allocated(error)) return
        call check_close(error, [config%initial_condition%left, config%initial_condition%right], &
                         [1.0_wp, 0.0_wp, 1.0_wp, 0.125_wp, 0.0_wp, 0.1_wp], 0.0_wp, 0.0_wp, &
                         "default states")
        if (allocated(error)) return
        call expect_valid(error, config)
    end subroutine test_defaults

    !> The differentiable mode with a smoothing parameter and a prescribed time
    !> step is valid.
    subroutine test_differentiable(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config

        config%scheme%mode = "differentiable"
        config%scheme%smoothing = 1.0e-3_wp
        config%time%dt = 2.5e-4_wp
        call expect_valid(error, config)
    end subroutine test_differentiable

    !> Scales of 1 without units; with SI units, the given values or the
    !> defaults: the length of the domain and the left density and pressure.
    subroutine test_reference_scales(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(reference_scales_t) :: scales

        scales = reference_scales_of(config)
        call check_close(error, [scales%length, scales%density, scales%pressure], &
                         [1.0_wp, 1.0_wp, 1.0_wp], 0.0_wp, 0.0_wp, "dimensionless input")
        if (allocated(error)) return

        config%physics%units = "si"
        config%mesh%x_max = 2000.0_wp
        config%initial_condition%x0 = 1000.0_wp
        config%initial_condition%left = [12.25_wp, 0.0_wp, 1013250.0_wp]
        config%initial_condition%right = [1.225_wp, 0.0_wp, 101325.0_wp]
        scales = reference_scales_of(config)
        call check_close(error, [scales%length, scales%density, scales%pressure], &
                         [2000.0_wp, 12.25_wp, 1013250.0_wp], 0.0_wp, 0.0_wp, &
                         "default scales of an SI input")
        if (allocated(error)) return
        call expect_valid(error, config)
        if (allocated(error)) return

        config%physics%density_ref = 1.225_wp
        config%physics%pressure_ref = 141855.0_wp
        scales = reference_scales_of(config)
        call check_close(error, [scales%length, scales%density, scales%pressure], &
                         [2000.0_wp, 1.225_wp, 141855.0_wp], 0.0_wp, 0.0_wp, &
                         "given scales of an SI input")
        if (allocated(error)) return
        call check_close(error, cfl_limit(config), 1.0_wp, 0.0_wp, 0.0_wp, &
                         "CFL limit of the first-order scheme with forward Euler")
    end subroutine test_reference_scales

    !> same_config tells equal configurations from different ones.
    subroutine test_same_config(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: a, b

        if (.not. same_config(a, b)) then
            call test_failed(error, "two default configurations differ")
            return
        end if
        b%initial_condition%right(2) = 1.0e-12_wp
        if (same_config(a, b)) then
            call test_failed(error, "configurations with different right states are equal")
            return
        end if
        b = a
        b%output%folder = "results/other"
        if (same_config(a, b)) then
            call test_failed(error, "configurations with different folders are equal")
            return
        end if
        b = a
        b%time%theta = 0.5_wp
        if (same_config(a, b)) then
            call test_failed(error, "configurations with different theta are equal")
            return
        end if
        b = a
        b%time%linearized = .true.
        if (same_config(a, b)) then
            call test_failed(error, "linearized and Newton steps are equal")
            return
        end if
        b = a
        b%time%jacobian = "analytic"
        if (same_config(a, b)) call test_failed(error, &
                                                "configurations with different Jacobians are equal")
    end subroutine test_same_config

    !> gamma > 1 and finite; known units; reference values only with SI units.
    subroutine test_physics_checks(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config

        config%physics%gamma = 1.0_wp
        call expect_message(error, config, "physics.gamma = 1.0: must be greater than 1")
        if (allocated(error)) return
        config = simulation_config_t()
        config%physics%gamma = ieee_value(1.0_wp, ieee_quiet_nan)
        call expect_message(error, config, "physics.gamma = NaN: must be finite")
        if (allocated(error)) return
        config = simulation_config_t()
        config%physics%units = "imperial"
        call expect_message(error, config, "physics.units")
        if (allocated(error)) return
        config = simulation_config_t()
        config%physics%length_ref = 2.0_wp
        call expect_message(error, config, "used only with physics.units")
        if (allocated(error)) return
        config = simulation_config_t()
        config%physics%units = "si"
        config%physics%pressure_ref = -1.0_wp
        call expect_message(error, config, "physics.pressure_ref = -1.0")
    end subroutine test_physics_checks

    !> Known spacing; x_max > x_min; at least one cell.
    subroutine test_mesh_checks(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config

        config%mesh%spacing = "stretched"
        call expect_message(error, config, "mesh.spacing")
        if (allocated(error)) return
        config = simulation_config_t()
        config%mesh%x_max = 0.0_wp
        call expect_message(error, config, "mesh.x_max = 0.0: must be greater than mesh.x_min")
        if (allocated(error)) return
        config = simulation_config_t()
        config%mesh%n_cells = 0
        call expect_message(error, config, "mesh.n_cells = 0")
        if (allocated(error)) return
        config = simulation_config_t()
        config%mesh%stretching = 0.5_wp
        call expect_message(error, config, "used only with mesh.spacing")
        if (allocated(error)) return
        config%mesh%spacing = "sine"
        call expect_valid(error, config)
        if (allocated(error)) return
        config%mesh%stretching = -1.0_wp
        call expect_message(error, config, "mesh.stretching = -1.0: must lie in (-1, 1)")
        if (allocated(error)) return
        ! MUSCL fills its two ghost cells from two cells.
        config = simulation_config_t()
        config%mesh%n_cells = 1
        call expect_valid(error, config)
        if (allocated(error)) return
        config%scheme%reconstruction = "muscl"
        config%time%cfl = 0.5_wp
        call expect_message(error, config, "mesh.n_cells = 1: must be at least 2 with MUSCL")
    end subroutine test_mesh_checks

    !> Known problem; x0 inside the domain; positive density and pressure.
    subroutine test_initial_condition_checks(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config

        config%initial_condition%problem = "blast_wave"
        call expect_message(error, config, "initial_condition.problem")
        if (allocated(error)) return
        config = simulation_config_t()
        config%initial_condition%x0 = 1.0_wp
        call expect_message(error, config, "initial_condition.x0 = 1.0: must lie inside")
        if (allocated(error)) return
        config = simulation_config_t()
        config%initial_condition%left(1) = 0.0_wp
        call expect_message(error, config, "initial_condition.left(1) = 0.0: the density")
        if (allocated(error)) return
        config = simulation_config_t()
        config%initial_condition%right(3) = -0.1_wp
        call expect_message(error, config, "initial_condition.right(3) = -0.1: the pressure")
        if (allocated(error)) return
        config = simulation_config_t()
        config%initial_condition%right(2) = -1.0e3_wp
        call expect_valid(error, config)
        if (allocated(error)) return
        ! x0 is not used by the density wave, so it is not checked.
        config = simulation_config_t()
        config%initial_condition%problem = "density_wave"
        config%initial_condition%x0 = 7.0_wp
        call expect_valid(error, config)
    end subroutine test_initial_condition_checks

    !> Known conditions; periodic conditions at both ends or at none.
    subroutine test_boundary_checks(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config

        config%boundary%right = "wall"
        call expect_message(error, config, "boundary.right")
        if (allocated(error)) return
        config = simulation_config_t()
        config%boundary%left = "periodic"
        call expect_message(error, config, "periodic conditions must be set at both ends")
        if (allocated(error)) return
        config%boundary%right = "periodic"
        call expect_valid(error, config)
        if (allocated(error)) return
        config%boundary%left = "reflective"
        config%boundary%right = "dirichlet"
        call expect_valid(error, config)
    end subroutine test_boundary_checks

    !> Known mode, flux and reconstruction; smoothing nonnegative, and positive
    !> in the differentiable mode.
    subroutine test_scheme_checks(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config

        config%scheme%mode = "fast"
        call expect_message(error, config, "scheme.mode")
        if (allocated(error)) return
        config = simulation_config_t()
        config%scheme%flux = "hlle"
        call expect_message(error, config, "scheme.flux = ""hlle"": must be one of: rusanov, "// &
                            "hll, hllc, roe, godunov, steger_warming, van_leer, ausm_plus")
        if (allocated(error)) return
        config = simulation_config_t()
        config%scheme%entropy_fix = 1.5_wp
        call expect_message(error, config, "scheme.entropy_fix = 1.5: must lie in [0, 1]")
        if (allocated(error)) return
        config = simulation_config_t()
        config%scheme%mode = "differentiable"
        config%scheme%smoothing = 1.0e-3_wp
        config%time%dt = 1.0e-3_wp
        config%scheme%flux = "godunov"
        call expect_message(error, config, "the Godunov flux is not differentiable")
        if (allocated(error)) return
        config = simulation_config_t()
        config%scheme%reconstruction = "weno"
        call expect_message(error, config, "scheme.reconstruction = ""weno"": must be one "// &
                            "of: constant, muscl")
        if (allocated(error)) return
        config = simulation_config_t()
        config%scheme%variables = "entropy"
        call expect_message(error, config, "scheme.variables = ""entropy"": must be one of: "// &
                            "primitive, conservative, characteristic")
        if (allocated(error)) return
        config = simulation_config_t()
        config%scheme%limiter = "koren"
        call expect_message(error, config, "scheme.limiter = ""koren"": must be one of: "// &
                            "van_albada, minmod, mc, superbee, van_leer")
        if (allocated(error)) return
        config = simulation_config_t()
        config%scheme%mode = "differentiable"
        config%scheme%smoothing = 1.0e-3_wp
        config%time%dt = 1.0e-4_wp
        config%time%cfl = 0.4_wp
        config%scheme%reconstruction = "muscl"
        config%scheme%limiter = "minmod"
        call expect_message(error, config, "scheme.limiter = ""minmod"": not differentiable")
        if (allocated(error)) return
        config%scheme%limiter = "van_albada"
        call expect_valid(error, config)
        if (allocated(error)) return
        config = simulation_config_t()
        config%scheme%smoothing = -1.0e-3_wp
        call expect_message(error, config, "scheme.smoothing = -0.001: must be nonnegative")
        if (allocated(error)) return
        config = simulation_config_t()
        config%scheme%mode = "differentiable"
        config%time%dt = 1.0e-3_wp
        call expect_message(error, config, "must be positive in the differentiable mode")
    end subroutine test_scheme_checks

    !> Known integrator; positive final time; CFL number within the limit of
    !> the reconstruction (1, or 1/2 for MUSCL) when the steps are adaptive;
    !> nonnegative time step, positive in the differentiable mode; at least one
    !> step.
    subroutine test_time_checks(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config

        config%time%integrator = "rk4"
        call expect_message(error, config, "time.integrator")
        if (allocated(error)) return
        config = simulation_config_t()
        config%time%t_final = 0.0_wp
        call expect_message(error, config, "time.t_final = 0.0: must be positive")
        if (allocated(error)) return
        config = simulation_config_t()
        config%time%cfl = 1.0_wp + epsilon(1.0_wp)
        call expect_message(error, config, "time.cfl")
        if (allocated(error)) return
        config%time%cfl = 1.0_wp
        call expect_valid(error, config)
        if (allocated(error)) return
        config%time%integrator = "ssp_rk3"
        call expect_valid(error, config)
        if (allocated(error)) return
        ! MUSCL: the limit is 1/2, for every integrator.
        config%scheme%reconstruction = "muscl"
        call expect_message(error, config, "time.cfl = 1.0: must lie in (0, 0.5] for this "// &
                            "integrator and reconstruction")
        if (allocated(error)) return
        config%time%cfl = 0.5_wp
        call expect_valid(error, config)
        if (allocated(error)) return
        ! With prescribed steps the CFL number is not used.
        config%time%cfl = 0.8_wp
        config%time%dt = 1.0e-3_wp
        call expect_valid(error, config)
        if (allocated(error)) return
        config = simulation_config_t()
        config%time%cfl = 0.0_wp
        call expect_message(error, config, "time.cfl = 0.0: must lie in (0, 1.0]")
        if (allocated(error)) return
        config = simulation_config_t()
        config%time%dt = -1.0e-3_wp
        call expect_message(error, config, "time.dt = -0.001: must be nonnegative")
        if (allocated(error)) return
        config = simulation_config_t()
        config%scheme%mode = "differentiable"
        config%scheme%smoothing = 1.0e-3_wp
        call expect_message(error, config, "time.dt = 0.0: must be positive in the differentiable")
        if (allocated(error)) return
        config = simulation_config_t()
        config%time%max_steps = 0
        call expect_message(error, config, "time.max_steps = 0")
    end subroutine test_time_checks

    !> The theta-method: any positive CFL number; theta in [1/2, 1]; a
    !> tolerance in (0, 1); at least one Newton iteration; a known Jacobian,
    !> analytic only for constant reconstruction and the fluxes that have
    !> one; no linearized steps in the differentiable mode. The parameters
    !> are checked whatever the integrator.
    subroutine test_implicit_checks(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config

        config%time%integrator = "theta"
        config%time%cfl = 50.0_wp
        call expect_valid(error, config)
        if (allocated(error)) return
        config%time%cfl = 0.0_wp
        call expect_message(error, config, "time.cfl = 0.0: must be positive")
        if (allocated(error)) return
        config = simulation_config_t()
        config%time%theta = 0.4_wp
        call expect_message(error, config, "time.theta = 0.4: must lie in [0.5, 1]")
        if (allocated(error)) return
        config%time%theta = 0.5_wp
        call expect_valid(error, config)
        if (allocated(error)) return
        config%time%newton_tolerance = 0.0_wp
        call expect_message(error, config, "time.newton_tolerance = 0.0: must lie in (0, 1)")
        if (allocated(error)) return
        config = simulation_config_t()
        config%time%newton_max_iterations = 0
        call expect_message(error, config, "time.newton_max_iterations = 0: must be at least 1")
        if (allocated(error)) return
        config = simulation_config_t()
        config%time%jacobian = "exact"
        call expect_message(error, config, "time.jacobian")
        if (allocated(error)) return

        config = simulation_config_t()
        config%time%integrator = "theta"
        config%time%jacobian = "analytic"
        call expect_valid(error, config)
        if (allocated(error)) return
        config%scheme%flux = "hllc"
        call expect_message(error, config, "time.jacobian = ""analytic"": the analytic Jacobian")
        if (allocated(error)) return
        config%scheme%flux = "rusanov"
        config%scheme%reconstruction = "muscl"
        call expect_message(error, config, "time.jacobian = ""analytic"": the analytic Jacobian")
        if (allocated(error)) return
        config%time%jacobian = "finite_differences"
        call expect_valid(error, config)
        if (allocated(error)) return
        config%time%jacobian = "auto"
        call expect_valid(error, config)
        if (allocated(error)) return

        config%time%linearized = .true.
        call expect_valid(error, config)
        if (allocated(error)) return
        config%scheme%mode = "differentiable"
        config%scheme%smoothing = 1.0e-3_wp
        config%time%dt = 1.0e-3_wp
        call expect_message(error, config, "time.linearized = .true.: the linearized")
        if (allocated(error)) return
        config%time%linearized = .false.
        call expect_valid(error, config)
    end subroutine test_implicit_checks

    !> At least one snapshot; nonnegative interval of the progress lines.
    subroutine test_output_checks(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config

        config%output%n_snapshots = 0
        call expect_message(error, config, "output.n_snapshots = 0")
        if (allocated(error)) return
        config = simulation_config_t()
        config%output%log_every = -1
        call expect_message(error, config, "output.log_every = -1")
        if (allocated(error)) return
        config%output%log_every = 0
        call expect_valid(error, config)
        if (allocated(error)) return
        config%output%checkpoint_every = -2
        call expect_message(error, config, "output.checkpoint_every = -2")
    end subroutine test_output_checks

    !> Problems in several groups are all reported, one message each.
    subroutine test_all_reported(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(message_list_t) :: messages

        config%physics%gamma = 0.5_wp
        config%mesh%n_cells = -3
        config%boundary%left = "periodic"
        config%time%t_final = -1.0_wp
        call validate_config(config, messages)
        if (messages%count() /= 4) call test_failed(error, "expected 4 messages, got "// &
                                                    count_text(messages%count()))
    end subroutine test_all_reported

    !> Fails unless the validation of `config` gives a message containing `text`.
    subroutine expect_message(error, config, text)
        type(error_type), allocatable, intent(out) :: error
        type(simulation_config_t), intent(in) :: config
        character(len=*), intent(in) :: text

        type(message_list_t) :: messages
        integer :: k

        call validate_config(config, messages)
        do k = 1, messages%count()
            if (index(messages%get(k), text) > 0) return
        end do
        call test_failed(error, "no message contains: "//text)
    end subroutine expect_message

    !> Fails if the validation of `config` gives any message.
    subroutine expect_valid(error, config)
        type(error_type), allocatable, intent(out) :: error
        type(simulation_config_t), intent(in) :: config

        type(message_list_t) :: messages

        call validate_config(config, messages)
        if (messages%count() > 0) call test_failed(error, "unexpected message: "// &
                                                   messages%get(1))
    end subroutine expect_valid

    !> Decimal representation of a count.
    pure function count_text(n) result(text)
        integer, intent(in) :: n
        character(len=:), allocatable :: text

        character(len=12) :: buffer

        write (buffer, '(i0)') n
        text = trim(buffer)
    end function count_text

end module test_config
