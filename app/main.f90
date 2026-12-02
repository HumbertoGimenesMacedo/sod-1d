!> Command-line entry point of sod1d: dispatches to the commands of
!> `sod1d_cli`.
program sod1d
    use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
    use sod1d_version, only: version_string
    use sod1d_cli, only: check_command, exact_command, run_command, print_usage, &
                         get_argument
    implicit none(type, external)

    character(len=:), allocatable :: command

    if (command_argument_count() == 0) then
        call print_usage(output_unit)
        stop
    end if

    command = get_argument(1)

    select case (command)
    case ("check")
        call check_command()
    case ("exact")
        call exact_command()
    case ("run")
        call run_command()
    case ("-h", "--help")
        call print_usage(output_unit)
    case ("-v", "--version")
        write (output_unit, '(a)') "sod1d "//version_string
    case default
        write (error_unit, '(a)') "sod1d: unknown command or option '"//command//"'"
        call print_usage(error_unit)
        stop 1, quiet = .true.
    end select

end program sod1d
