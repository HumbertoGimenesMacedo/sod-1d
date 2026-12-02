!> Command-line entry point of sod1d.
!>
!> The simulation commands are added as the solver is built (see ROADMAP.md).
!> `sod1d check FILE [GROUP.NAME=VALUE ...]` reads and validates an input file
!> and prints the resulting configuration.
program sod1d
    use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
    use sod1d_version, only: version_string
    use sod1d_strings, only: string_t, format_real
    use sod1d_messages, only: message_list_t
    use sod1d_nondim, only: reference_scales_t, velocity_scale, time_scale
    use sod1d_config, only: simulation_config_t, validate_config, reference_scales_of
    use sod1d_config_io, only: read_config, write_config
    implicit none(type, external)

    character(len=:), allocatable :: command

    if (command_argument_count() == 0) then
        call print_usage(output_unit)
        stop
    end if

    command = get_argument(1)

    select case (command)
    case ("check")
        call check_input()
    case ("-h", "--help")
        call print_usage(output_unit)
    case ("-v", "--version")
        write (output_unit, '(a)') "sod1d "//version_string
    case default
        write (error_unit, '(a)') "sod1d: unknown command or option '"//command//"'"
        call print_usage(error_unit)
        stop 1, quiet = .true.
    end select

contains

    !> Command `check`: reads the input file given as the second argument,
    !> applies the overrides given after it, validates the result and writes it
    !> to the standard output as an input file. On failure, writes every problem
    !> found to the standard error and stops with exit status 1.
    subroutine check_input()
        character(len=:), allocatable :: filename
        type(string_t), allocatable :: overrides(:)
        type(simulation_config_t) :: config
        type(message_list_t) :: messages
        integer :: i, n

        n = command_argument_count()
        if (n < 2) then
            write (error_unit, '(a)') "sod1d: the command check needs an input file"
            call print_usage(error_unit)
            stop 1, quiet = .true.
        end if

        filename = get_argument(2)
        allocate (overrides(n - 2))
        do i = 3, n
            overrides(i - 2)%text = get_argument(i)
        end do

        call read_config(filename, config, messages, overrides)
        if (messages%count() == 0) call validate_config(config, messages)
        if (messages%count() > 0) then
            do i = 1, messages%count()
                write (error_unit, '(a)') "sod1d: "//filename//": "//messages%get(i)
            end do
            stop 1, quiet = .true.
        end if

        write (output_unit, '(a)') "! Configuration of "//filename//", checked by sod1d "// &
            version_string
        if (config%physics%units == "si") call write_scales(reference_scales_of(config))
        write (output_unit, '(a)') ""
        call write_config(output_unit, config)
    end subroutine check_input

    !> Writes the reference scales of an input in SI units as comments.
    subroutine write_scales(scales)
        type(reference_scales_t), intent(in) :: scales

        write (output_unit, '(a)') "! Reference scales: length "//format_real(scales%length)// &
            " m, density "//format_real(scales%density)//" kg/m^3, pressure "// &
            format_real(scales%pressure)//" Pa,"
        write (output_unit, '(a)') "! velocity "//format_real(velocity_scale(scales))// &
            " m/s, time "//format_real(time_scale(scales))//" s"
    end subroutine write_scales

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
        write (unit, '(a)') ""
        write (unit, '(a)') "Options:"
        write (unit, '(a)') "  -h, --help       show this message"
        write (unit, '(a)') "  -v, --version    show the version"
        write (unit, '(a)') ""
        write (unit, '(a)') "The input file is described in docs/input.md."
    end subroutine print_usage

end program sod1d
