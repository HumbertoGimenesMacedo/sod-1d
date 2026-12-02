!> Time-step control of the explicit schemes.
!>
!> The CFL number of a step of length dt is
!>
!>     nu = dt max_j (|u_j| + a_j) / dx_j,
!>
!> and the adaptive step is the one with nu equal to the CFL number of the
!> input. Whether the step is adaptive or prescribed, it is shortened to land
!> exactly on the next output time (`next_step`), so that the last step ends
!> exactly at the final time.
module sod1d_time_step_control
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use sod1d_kinds, only: wp
    use sod1d_eos_ideal_gas, only: pressure, sound_speed
    implicit none(type, external)
    private

    public :: largest_rate, next_step, admissible

    !> Relative tolerance of the landing on an output time: a step that would
    !> leave less than this fraction of itself before the output time is
    !> stretched to land on it, instead of leaving a step of the size of the
    !> rounding errors of the accumulated time.
    real(wp), parameter, public :: landing_tolerance = 1.0e-9_wp

contains

    !> Largest ratio max_j (|u_j| + a_j) / dx_j over the cells, so that the CFL
    !> number of a step dt is dt times this rate.
    pure function largest_rate(q, widths, gamma) result(rate)
        real(wp), intent(in) :: q(:, :)       !! (3, N) cell averages
        real(wp), intent(in) :: widths(:)     !! (N) widths of the cells
        real(wp), intent(in) :: gamma         !! ratio of specific heats
        real(wp) :: rate                      !! largest signal speed over width

        integer :: j

        rate = 0.0_wp
        do j = 1, size(widths)
            rate = max(rate, (abs(q(2, j)/q(1, j)) + &
                              sound_speed(q(1, j), pressure(q(:, j), gamma), gamma))/widths(j))
        end do
    end function largest_rate

    !> Length of the step from t: `dt`, or the time left to `target` when that
    !> is not longer than dt (1 + landing_tolerance); `lands` tells which.
    pure subroutine next_step(t, dt, target, step, lands)
        real(wp), intent(in) :: t           !! current time
        real(wp), intent(in) :: dt          !! step before the landing, dt > 0
        real(wp), intent(in) :: target      !! next output time, target > t
        real(wp), intent(out) :: step       !! step to take
        logical, intent(out) :: lands       !! whether the step ends at the target

        lands = target - t <= dt*(1.0_wp + landing_tolerance)
        if (lands) then
            step = target - t
        else
            step = dt
        end if
    end subroutine next_step

    !> Whether every cell has a finite state with positive density and
    !> pressure. Non-finite values are detected before any comparison, so that
    !> no floating-point exception is raised.
    pure function admissible(q, gamma) result(positive)
        real(wp), intent(in) :: q(:, :)       !! (3, N) cell averages
        real(wp), intent(in) :: gamma         !! ratio of specific heats
        logical :: positive                   !! .true. if every state is admissible

        integer :: j

        positive = .false.
        do j = 1, size(q, 2)
            if (.not. all(ieee_is_finite(q(:, j)))) return
            if (q(1, j) <= 0.0_wp) return
            if (pressure(q(:, j), gamma) <= 0.0_wp) return
        end do
        positive = .true.
    end function admissible

end module sod1d_time_step_control
