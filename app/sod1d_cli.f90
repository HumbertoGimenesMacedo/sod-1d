!> Commands of the program sod1d.
!>
!> - `check FILE [GROUP.NAME=VALUE ...]`: reads and validates an input file and
!>   prints the complete configuration.
!> - `exact FILE [GROUP.NAME=VALUE ...]`: writes the cell averages of the exact
!>   solution of the case at the output times.
!> - `run FILE [--restart CHECKPOINT] [GROUP.NAME=VALUE ...]`: runs the case,
!>   from t = 0 or from a checkpoint.
!>
!> On failure a command writes every problem found to the standard error and
!> stops with exit status 1.
module sod1d_cli
    use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
    use sod1d_kinds, only: wp
    use sod1d_version, only: version_string
    use sod1d_strings, only: string_t, append_string, format_integer, format_real, &
                             format_rounded, snapshot_label
    use sod1d_messages, only: message_list_t
    use sod1d_nondim, only: reference_scales_t, velocity_scale, time_scale
    use sod1d_config, only: simulation_config_t, validate_config, reference_scales_of
    use sod1d_config_io, only: read_config, write_config
    use sod1d_eos_ideal_gas, only: primitive_from_conservative
    use sod1d_shock_reflection, only: tube_solution_t, limit_description
    use sod1d_mesh, only: mesh_t, build_mesh, spacing_uniform, spacing_sine
    use sod1d_exact_solution, only: exact_solution_t, prepare_exact_solution, exact_averages, &
                                    exact_tube
    use sod1d_simulation, only: simulation_options_t, simulation_result_t, run_simulation
    use sod1d_filesystem, only: make_folders, file_stem
    use sod1d_csv, only: write_solution_csv
    implicit none(type, external)
    private

    public :: check_command, exact_command, run_command, print_usage, get_argument

contains

    !> Command `check`.
    subroutine check_command()
        character(len=:), allocatable :: filename
        type(simulation_config_t) :: config

        call read_input("check", filename, config)
        write (output_unit, '(a)') "! Configuration of "//filename//", checked by sod1d "// &
            version_string
        if (config%physics%units == "si") call write_scales(reference_scales_of(config))
        write (output_unit, '(a)') ""
        call write_config(output_unit, config)
    end subroutine check_command

    !> Command `exact`: exact cell averages of the case on its mesh at the
    !> times t_k = k t_final / n_snapshots, k = 0, ..., n_snapshots, written to
    !> exact_<k>.csv in the results folder.
    subroutine exact_command()
        character(len=:), allocatable :: filename, folder, name, message
        type(simulation_config_t) :: config
        type(exact_solution_t) :: exact
        type(mesh_t) :: mesh
        real(wp), allocatable :: q(:, :), w(:, :)
        real(wp) :: t
        integer :: status, k, j, n_snapshots

        call read_input("exact", filename, config)

        call prepare_exact_solution(config, exact)
        if (.not. exact%available) call fail(filename, exact%note)
        if (config%time%t_final > exact%valid_until) &
            call fail(filename, "the exact solution of this case is known until t = "// &
                      format_real(exact%valid_until)//", when "//exact%note// &
                      "; time.t_final = "//format_real(config%time%t_final))

        call build_mesh(config%mesh%x_min, config%mesh%x_max, config%mesh%n_cells, &
                        merge(spacing_sine, spacing_uniform, config%mesh%spacing == "sine"), &
                        config%mesh%stretching, mesh)
        allocate (q(3, mesh%n), w(3, mesh%n))

        folder = trim(config%output%folder)
        if (len(folder) == 0) folder = "results/"//file_stem(filename)
        call make_folders(folder, status)
        if (status /= 0) call fail(filename, "cannot create the folder "//folder// &
                                   " (error "//format_integer(status)//")")

        if (exact%kind == exact_tube) then
            call describe(exact%tube, filename, config%time%t_final)
        else
            write (output_unit, '(a)') "Exact solution of "//filename//", to t = "// &
                format_real(config%time%t_final)
            write (output_unit, '(a)') "density wave carried at the velocity 1, "// &
                "exact at every time"
        end if
        n_snapshots = config%output%n_snapshots
        do k = 0, n_snapshots
            t = config%time%t_final*real(k, wp)/real(n_snapshots, wp)
            if (k == n_snapshots) t = config%time%t_final
            call exact_averages(exact, mesh%faces, t, q)
            do j = 1, mesh%n
                w(:, j) = primitive_from_conservative(q(:, j), config%physics%gamma)
            end do
            name = folder//"/exact_"//snapshot_label(k, n_snapshots)//".csv"
            call write_solution_csv(name, mesh%centres, w, status, message)
            if (status /= 0) call fail(filename, "cannot write "//name//": "//message)
            write (output_unit, '(a)') "wrote "//name//" (t = "//short(t)//", "// &
                format_integer(mesh%n)//" cells)"
        end do
    end subroutine exact_command

    !> Command `run`: runs the case, from t = 0 or from the checkpoint given
    !> after --restart.
    subroutine run_command()
        character(len=:), allocatable :: filename, restart_file
        type(simulation_config_t) :: config
        type(simulation_options_t) :: options
        type(simulation_result_t) :: result
        type(message_list_t) :: messages
        integer :: i

        call read_input("run", filename, config, restart_file)
        options%input_name = filename
        if (allocated(restart_file)) options%restart_file = restart_file
        call run_simulation(config, options, result, messages)
        if (messages%count() > 0) then
            do i = 1, messages%count()
                write (error_unit, '(a)') "sod1d: "//filename//": "//messages%get(i)
            end do
            stop 1, quiet = .true.
        end if
    end subroutine run_command

    !> Reads the input file named by the second argument with the overrides
    !> given after it, and validates it; stops on any problem. The option
    !> --restart CHECKPOINT, accepted when `restart_file` is present, may come
    !> anywhere among the overrides.
    subroutine read_input(command, filename, config, restart_file)
        character(len=*), intent(in) :: command
        character(len=:), allocatable, intent(out) :: filename
        type(simulation_config_t), intent(out) :: config
        character(len=:), allocatable, intent(out), optional :: restart_file

        type(string_t), allocatable :: overrides(:)
        type(message_list_t) :: messages
        character(len=:), allocatable :: argument
        integer :: i, n

        n = command_argument_count()
        if (n < 2) then
            write (error_unit, '(a)') "sod1d: the command "//command//" needs an input file"
            call print_usage(error_unit)
            stop 1, quiet = .true.
        end if

        filename = get_argument(2)
        allocate (overrides(0))
        i = 3
        do while (i <= n)
            argument = get_argument(i)
            if (argument == "--restart") then
                if (.not. present(restart_file)) then
                    write (error_unit, '(a)') "sod1d: the option --restart is accepted only "// &
                        "by the command run"
                    stop 1, quiet = .true.
                else if (i == n) then
                    write (error_unit, '(a)') "sod1d: the option --restart needs the name "// &
                        "of a checkpoint"
                    stop 1, quiet = .true.
                end if
                restart_file = get_argument(i + 1)
                i = i + 2
            else
                call append_string(overrides, argument)
                i = i + 1
            end if
        end do

        call read_config(filename, config, messages, overrides)
        if (messages%count() == 0) call validate_config(config, messages)
        if (messages%count() > 0) then
            do i = 1, messages%count()
                write (error_unit, '(a)') "sod1d: "//filename//": "//messages%get(i)
            end do
            stop 1, quiet = .true.
        end if
    end subroutine read_input

    !> Writes the wave structure of the exact solution.
    subroutine describe(tube, filename, t_final)
        type(tube_solution_t), intent(in) :: tube
        character(len=*), intent(in) :: filename
        real(wp), intent(in) :: t_final

        write (output_unit, '(a)') "Exact solution of "//filename//", to t = "// &
            format_real(t_final)
        associate (s => tube%riemann)
            if (s%vacuum) then
                write (output_unit, '(a)') "two rarefactions separated by a vacuum, with "// &
                    "edges moving at "//short(s%left_tail)//" and "//short(s%right_tail)
            else
                write (output_unit, '(a)') "star region: p* = "//short(s%p_star)// &
                    ", u* = "//short(s%u_star)//", rho*_L = "//short(s%rho_star_left)// &
                    ", rho*_R = "//short(s%rho_star_right)
                call describe_wave("left", s%left_shock, s%left_head, s%left_tail)
                write (output_unit, '(a)') "contact discontinuity, speed "//short(s%u_star)
                call describe_wave("right", s%right_shock, s%right_head, s%right_tail)
            end if
        end associate
        if (tube%reflected) then
            write (output_unit, '(a)') "the shock reaches the "// &
                merge("right", "left ", tube%reflection_side > 0)//" wall at t = "// &
                short(tube%reflection_time)//"; reflected shock speed "// &
                short(tube%reflected_speed)//", state behind it rho = "// &
                short(tube%reflected_state(1))//", u = 0, p = "//short(tube%reflected_state(3))
        end if
        if (tube%valid_until <= huge(1.0_wp)) then
            write (output_unit, '(a)') "exact until t = "//short(tube%valid_until)//", when "// &
                limit_description(tube%limit)
        end if
    end subroutine describe

    !> Writes the kind and the speeds of a wave.
    subroutine describe_wave(side, shock, head, tail)
        character(len=*), intent(in) :: side
        logical, intent(in) :: shock
        real(wp), intent(in) :: head, tail

        if (shock) then
            write (output_unit, '(a)') side//" shock, speed "//short(head)
        else
            write (output_unit, '(a)') side//" rarefaction, head speed "//short(head)// &
                ", tail speed "//short(tail)
        end if
    end subroutine describe_wave

    !> Writes the reference scales of an input in SI units as comments.
    subroutine write_scales(scales)
        type(reference_scales_t), intent(in) :: scales

        write (output_unit, '(a)') "! Reference scales: length "//format_real(scales%length)// &
            " m, density "//format_real(scales%density)//" kg/m^3, pressure "// &
            format_real(scales%pressure)//" Pa,"
        write (output_unit, '(a)') "! velocity "//format_real(velocity_scale(scales))// &
            " m/s, time "//format_real(time_scale(scales))//" s"
    end subroutine write_scales

    !> A real rounded to six significant digits, in its shortest form.
    pure function short(x) result(text)
        real(wp), intent(in) :: x
        character(len=:), allocatable :: text

        text = format_rounded(x, 6)
    end function short

    !> Writes a message to the standard error and stops with exit status 1.
    subroutine fail(filename, message)
        character(len=*), intent(in) :: filename
        character(len=*), intent(in) :: message

        write (error_unit, '(a)') "sod1d: "//filename//": "//message
        stop 1, quiet = .true.
    end subroutine fail

    !> Returns the command-line argument at position `position`, without
    !> trailing blanks.
    function get_argument(position) result(argument)
        integer, intent(in) :: position
        character(len=:), allocatable :: argument

        integer :: length

        call get_command_argument(position, length=length)
        allocate (character(len=length) :: argument)
        call get_command_argument(position, value=argument)
    end function get_argument

    !> Writes the usage message to `unit`.
    subroutine print_usage(unit)
        integer, intent(in) :: unit

        write (unit, '(a)') "Usage: sod1d <command> [arguments]"
        write (unit, '(a)') "       sod1d <option>"
        write (unit, '(a)') ""
        write (unit, '(a)') "Commands:"
        write (unit, '(a)') "  check FILE [GROUP.NAME=VALUE ...]"
        write (unit, '(a)') "                   read and validate the input FILE, with the given"
        write (unit, '(a)') "                   parameters replaced, and print the configuration"
        write (unit, '(a)') "  exact FILE [GROUP.NAME=VALUE ...]"
        write (unit, '(a)') "                   write the cell averages of the exact solution of"
        write (unit, '(a)') "                   the case at the output times"
        write (unit, '(a)') "  run FILE [--restart CHECKPOINT] [GROUP.NAME=VALUE ...]"
        write (unit, '(a)') "                   run the case: write the solution at the output"
        write (unit, '(a)') "                   times, the metadata of the run and the requested"
        write (unit, '(a)') "                   checkpoints; with --restart, continue the run"
        write (unit, '(a)') "                   saved in CHECKPOINT"
        write (unit, '(a)') ""
        write (unit, '(a)') "Options:"
        write (unit, '(a)') "  -h, --help       show this message"
        write (unit, '(a)') "  -v, --version    show the version"
        write (unit, '(a)') ""
        write (unit, '(a)') "The input file is described in docs/input.md, the results in"
        write (unit, '(a)') "docs/output.md."
    end subroutine print_usage

end module sod1d_cli
