!> Timers of wall-clock and processor time.
!>
!> A timer accumulates the time between each `start` and the following `stop`,
!> so that one timer can measure a part of the run that is entered many times
!> (the spatial operator, the output). The wall-clock time comes from
!> `system_clock` with 64-bit counts, and the processor time from `cpu_time`.
module sod1d_timer
    use, intrinsic :: iso_fortran_env, only: int64
    use sod1d_kinds, only: wp
    implicit none(type, external)
    private

    public :: timer_t

    !> Accumulated wall-clock and processor times.
    type :: timer_t
        real(wp) :: wall = 0.0_wp           !! accumulated wall-clock time, in seconds
        real(wp) :: cpu = 0.0_wp            !! accumulated processor time, in seconds
        integer :: intervals = 0            !! number of completed intervals
        logical, private :: running = .false.
        integer(int64), private :: wall_start = 0_int64
        real(wp), private :: cpu_start = 0.0_wp
    contains
        procedure :: start => timer_start
        procedure :: stop => timer_stop
    end type timer_t

contains

    !> Starts an interval; does nothing if one is already running.
    subroutine timer_start(timer)
        class(timer_t), intent(inout) :: timer  !! timer

        if (timer%running) return
        timer%running = .true.
        call system_clock(timer%wall_start)
        call cpu_time(timer%cpu_start)
    end subroutine timer_start

    !> Ends the running interval and adds its times; does nothing if none is
    !> running.
    subroutine timer_stop(timer)
        class(timer_t), intent(inout) :: timer  !! timer

        integer(int64) :: count, rate
        real(wp) :: cpu

        if (.not. timer%running) return
        call system_clock(count, rate)
        call cpu_time(cpu)
        if (rate > 0_int64) timer%wall = timer%wall + &
                                         real(count - timer%wall_start, wp)/real(rate, wp)
        timer%cpu = timer%cpu + max(cpu - timer%cpu_start, 0.0_wp)
        timer%intervals = timer%intervals + 1
        timer%running = .false.
    end subroutine timer_stop

end module sod1d_timer
