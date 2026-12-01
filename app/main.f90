!> Command-line entry point of sod1d.
!>
!> The simulation commands are added as the solver is built (see ROADMAP.md);
!> for now the program only reports its version and usage.
program sod1d
    use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
    use sod1d_version, only: version_string
    implicit none(type, external)

    character(len=:), allocatable :: command

    if (command_argument_count() == 0) then
        call print_usage(output_unit)
        stop
    end if

    command = get_argument(1)

    select case (command)
    case ("-h", "--help")
        call print_usage(output_unit)
    case ("-v", "--version")
        write (output_unit, '(a)') "sod1d "//version_string
    case default
        write (error_unit, '(a)') "sod1d: unknown option '"//command//"'"
        call print_usage(error_unit)
        stop 1, quiet = .true.
    end select

contains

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

        write (unit, '(a)') "Usage: sod1d [option]"
        write (unit, '(a)') ""
        write (unit, '(a)') "Options:"
        write (unit, '(a)') "  -h, --help       show this message"
        write (unit, '(a)') "  -v, --version    show the version"
    end subroutine print_usage

end program sod1d
