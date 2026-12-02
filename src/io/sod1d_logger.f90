!> Progress messages of a run.
!>
!> A logger writes lines to a unit (the standard output by default) and can be
!> silenced, as the tests do. Numbers are rounded to six significant digits,
!> enough to follow a run; the results keep every digit.
module sod1d_logger
    use, intrinsic :: iso_fortran_env, only: output_unit
    use sod1d_kinds, only: wp
    use sod1d_strings, only: format_integer, format_rounded
    implicit none(type, external)
    private

    public :: logger_t

    !> Destination of the progress messages.
    type :: logger_t
        logical :: enabled = .true.     !! whether the lines are written
        integer :: unit = output_unit   !! unit to write to
    contains
        procedure :: message => logger_message
        procedure :: progress => logger_progress
    end type logger_t

contains

    !> Writes a line of text.
    subroutine logger_message(logger, text)
        class(logger_t), intent(in) :: logger     !! logger
        character(len=*), intent(in) :: text      !! line to write

        if (logger%enabled) write (logger%unit, '(a)') text
    end subroutine logger_message

    !> Writes the progress line of a time step: number of the step, time
    !> reached and fraction of the final time, step, CFL number, and smallest
    !> density and pressure.
    subroutine logger_progress(logger, step, t, t_final, dt, cfl, minima)
        class(logger_t), intent(in) :: logger     !! logger
        integer, intent(in) :: step               !! number of the step
        real(wp), intent(in) :: t                 !! time reached
        real(wp), intent(in) :: t_final           !! final time
        real(wp), intent(in) :: dt                !! length of the step
        real(wp), intent(in) :: cfl               !! CFL number of the step
        real(wp), intent(in) :: minima(2)         !! smallest density and pressure

        character(len=8) :: percent

        if (.not. logger%enabled) return
        write (percent, '(f7.2, "%")') 100.0_wp*t/t_final
        call logger%message("step "//format_integer(step)//"  t = "// &
                            format_rounded(t, 6)//" ("//trim(adjustl(percent))//")  dt = "// &
                            format_rounded(dt, 6)//"  CFL = "//format_rounded(cfl, 6)// &
                            "  min rho = "//format_rounded(minima(1), 6)// &
                            "  min p = "//format_rounded(minima(2), 6))
    end subroutine logger_progress

end module sod1d_logger
