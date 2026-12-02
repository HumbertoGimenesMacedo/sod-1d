!> Exact solution of a shock tube of finite length: the solution of the
!> Riemann problem, with the reflection of the shock at a closed end.
!>
!> Each end of the tube [x_min, x_max] is open (waves leave the tube, as with
!> transmissive boundaries), a wall (reflective boundary) or fixed (the state
!> outside is kept, as with Dirichlet boundaries). The gas next to a wall must
!> be at rest initially.
!>
!> Until a wave reaches an end, the solution is that of the Riemann problem.
!> When a shock reaches a wall it reflects: the reflected shock is the
!> solution of the Riemann problem between the state behind the incident
!> shock and its mirror image (same density and pressure, opposite velocity),
!> and leaves the gas between itself and the wall at rest. The solution stays
!> exact until the first event that this description does not cover:
!>
!> - the reflected shock meets the contact discontinuity;
!> - the head of a rarefaction reaches a wall;
!> - a wave reaches a fixed end;
!> - a second shock reaches a wall.
!>
!> `valid_until` holds the time of that event and `limit` its kind.
module sod1d_shock_reflection
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_positive_inf
    use sod1d_kinds, only: wp
    use sod1d_exact_riemann, only: riemann_solution_t, solve_riemann, sample_riemann, &
                                   riemann_converged
    implicit none(type, external)
    private

    public :: tube_solution_t
    public :: solve_tube, tube_primitive, tube_conservative, tube_breakpoints
    public :: limit_description

    !> Kinds of the ends of the tube.
    integer, parameter, public :: end_open = 1, end_wall = 2, end_fixed = 3

    !> Outcomes of `solve_tube`.
    integer, parameter, public :: tube_solved = 0, tube_moving_gas_at_wall = 1, &
                                  tube_not_converged = 2

    !> Events that end the validity of the solution.
    integer, parameter, public :: limit_none = 0, limit_reflected_meets_contact = 1, &
                                  limit_rarefaction_at_wall = 2, limit_wave_at_fixed_end = 3, &
                                  limit_second_reflection = 4

    !> Exact solution of a shock tube.
    type :: tube_solution_t
        type(riemann_solution_t) :: riemann        !! solution of the Riemann problem
        real(wp) :: x_min = 0.0_wp                 !! left end
        real(wp) :: x_max = 1.0_wp                 !! right end
        real(wp) :: x0 = 0.5_wp                    !! initial discontinuity
        integer :: left_end = end_open             !! kind of the left end
        integer :: right_end = end_open            !! kind of the right end
        logical :: reflected = .false.             !! whether a shock reflects at a wall
        integer :: reflection_side = 0             !! -1: left wall, +1: right wall
        real(wp) :: reflection_time = 0.0_wp       !! time the incident shock reaches it
        real(wp) :: reflected_speed = 0.0_wp       !! speed of the reflected shock
        real(wp) :: reflected_state(3) = 0.0_wp    !! state [rho, 0, p] behind it
        real(wp) :: reflected_gamma = 1.4_wp       !! gamma of the gas behind it
        real(wp) :: valid_until = 0.0_wp           !! end of the validity (may be infinite)
        integer :: limit = limit_none              !! event at valid_until
    end type tube_solution_t

contains

    !> Solves the shock tube with the Riemann data `left`, `right` at `x0` on
    !> [x_min, x_max] and the kinds of its ends.
    pure subroutine solve_tube(left, right, gamma_left, gamma_right, x_min, x_max, x0, &
                               left_end, right_end, tube, status)
        real(wp), intent(in) :: left(3)                 !! left state [rho, u, p]
        real(wp), intent(in) :: right(3)                !! right state [rho, u, p]
        real(wp), intent(in) :: gamma_left              !! gamma of the left gas
        real(wp), intent(in) :: gamma_right             !! gamma of the right gas
        real(wp), intent(in) :: x_min                   !! left end, x_min < x0
        real(wp), intent(in) :: x_max                   !! right end, x0 < x_max
        real(wp), intent(in) :: x0                      !! initial discontinuity
        integer, intent(in) :: left_end                 !! end_open, end_wall or end_fixed
        integer, intent(in) :: right_end                !! end_open, end_wall or end_fixed
        type(tube_solution_t), intent(out) :: tube      !! solution
        integer, intent(out) :: status                  !! tube_solved or a failure

        real(wp) :: infinity, t_left, t_right
        integer :: riemann_status
        logical :: left_is_shock, right_is_shock

        infinity = ieee_value(1.0_wp, ieee_positive_inf)
        tube%x_min = x_min
        tube%x_max = x_max
        tube%x0 = x0
        tube%left_end = left_end
        tube%right_end = right_end
        tube%valid_until = infinity
        tube%limit = limit_none

        if ((left_end == end_wall .and. .not. is_zero(left(2))) .or. &
            (right_end == end_wall .and. .not. is_zero(right(2)))) then
            status = tube_moving_gas_at_wall
            return
        end if

        call solve_riemann(left, right, gamma_left, gamma_right, tube%riemann, riemann_status)
        if (riemann_status /= riemann_converged) then
            status = tube_not_converged
            return
        end if
        status = tube_solved

        ! First front to reach each end and the time it gets there; the two
        ! events are applied in the order of time, the later one only if it
        ! happens while the solution is still exact.
        t_left = infinity
        t_right = infinity
        call first_front(tube%riemann, -1, x_min - x0, t_left, left_is_shock)
        call first_front(tube%riemann, 1, x_max - x0, t_right, right_is_shock)
        if (t_left <= t_right) then
            call end_event(tube, -1, left_end, t_left, left_is_shock)
            if (t_right < tube%valid_until) &
                call end_event(tube, 1, right_end, t_right, right_is_shock)
        else
            call end_event(tube, 1, right_end, t_right, right_is_shock)
            if (t_left < tube%valid_until) &
                call end_event(tube, -1, left_end, t_left, left_is_shock)
        end if
    end subroutine solve_tube

    !> Primitive state of the solution at (x, t), 0 <= t <= valid_until, and the
    !> ratio of specific heats of the gas there.
    pure subroutine tube_primitive(tube, x, t, w, gamma)
        type(tube_solution_t), intent(in) :: tube    !! solution
        real(wp), intent(in) :: x                    !! position
        real(wp), intent(in) :: t                    !! time
        real(wp), intent(out) :: w(3)                !! state [rho, u, p]
        real(wp), intent(out) :: gamma               !! gamma of the gas at x

        real(wp) :: x_reflected

        if (t <= 0.0_wp) then
            if (x < tube%x0) then
                w = tube%riemann%left
                gamma = tube%riemann%gamma_left
            else
                w = tube%riemann%right
                gamma = tube%riemann%gamma_right
            end if
            return
        end if

        if (tube%reflected .and. t > tube%reflection_time) then
            x_reflected = reflected_position(tube, t)
            if ((tube%reflection_side > 0 .and. x >= x_reflected) .or. &
                (tube%reflection_side < 0 .and. x <= x_reflected)) then
                w = tube%reflected_state
                gamma = tube%reflected_gamma
                return
            end if
        end if

        call sample_riemann(tube%riemann, (x - tube%x0)/t, w, gamma)
    end subroutine tube_primitive

    !> Conservative state [rho, rho u, E] of the solution at (x, t).
    pure function tube_conservative(tube, x, t) result(q)
        type(tube_solution_t), intent(in) :: tube    !! solution
        real(wp), intent(in) :: x                    !! position
        real(wp), intent(in) :: t                    !! time
        real(wp) :: q(3)                             !! state [rho, m, E]

        real(wp) :: w(3), gamma

        call tube_primitive(tube, x, t, w, gamma)
        q = [w(1), w(1)*w(2), w(3)/(gamma - 1.0_wp) + 0.5_wp*w(1)*w(2)**2]
    end function tube_conservative

    !> Positions inside (x_min, x_max), in increasing order, where the solution
    !> at time t is discontinuous or not smooth.
    pure function tube_breakpoints(tube, t) result(points)
        type(tube_solution_t), intent(in) :: tube    !! solution
        real(wp), intent(in) :: t                    !! time
        real(wp), allocatable :: points(:)           !! breakpoints

        real(wp) :: candidates(7), swap
        integer :: n, i, j

        n = 0
        if (t <= 0.0_wp) then
            n = 1
            candidates(1) = tube%x0
        else
            candidates(1:5) = tube%x0 + t*[tube%riemann%left_head, tube%riemann%left_tail, &
                                           tube%riemann%u_star, tube%riemann%right_tail, &
                                           tube%riemann%right_head]
            n = 5
            if (tube%reflected .and. t > tube%reflection_time) then
                n = 6
                candidates(6) = reflected_position(tube, t)
            end if
        end if

        ! Keep the points inside the tube, sorted.
        j = 0
        do i = 1, n
            if (candidates(i) > tube%x_min .and. candidates(i) < tube%x_max) then
                j = j + 1
                candidates(j) = candidates(i)
            end if
        end do
        do i = 2, j
            swap = candidates(i)
            n = i - 1
            do while (n >= 1)
                if (candidates(n) <= swap) exit
                candidates(n + 1) = candidates(n)
                n = n - 1
            end do
            candidates(n + 1) = swap
        end do
        points = candidates(1:j)
    end function tube_breakpoints

    !> Description of an event that ends the validity of the solution.
    pure function limit_description(limit) result(text)
        integer, intent(in) :: limit                  !! one of the limit_* constants
        character(len=:), allocatable :: text         !! description

        select case (limit)
        case (limit_reflected_meets_contact)
            text = "the reflected shock meets the contact discontinuity"
        case (limit_rarefaction_at_wall)
            text = "the head of a rarefaction reaches a wall"
        case (limit_wave_at_fixed_end)
            text = "a wave reaches a fixed end"
        case (limit_second_reflection)
            text = "a second shock reaches a wall"
        case default
            text = "none"
        end select
    end function limit_description

    !> Position of the reflected shock at time t > reflection_time.
    pure function reflected_position(tube, t) result(x)
        type(tube_solution_t), intent(in) :: tube
        real(wp), intent(in) :: t
        real(wp) :: x

        if (tube%reflection_side > 0) then
            x = tube%x_max + tube%reflected_speed*(t - tube%reflection_time)
        else
            x = tube%x_min + tube%reflected_speed*(t - tube%reflection_time)
        end if
    end function reflected_position

    !> Time at which the first front reaches the end at signed distance
    !> `distance` from x0 (side -1: left end, +1: right end), and whether that
    !> front is a shock. Waves of zero strength are not fronts.
    pure subroutine first_front(s, side, distance, time, is_shock)
        type(riemann_solution_t), intent(in) :: s
        integer, intent(in) :: side
        real(wp), intent(in) :: distance
        real(wp), intent(inout) :: time
        logical, intent(out) :: is_shock

        real(wp) :: speed
        logical :: has_left_wave, has_contact, has_right_wave

        if (s%vacuum) then
            has_left_wave = .true.
            has_right_wave = .true.
            has_contact = .true.
        else
            has_left_wave = .not. is_zero((s%p_star - s%left(3))/s%left(3))
            has_right_wave = .not. is_zero((s%p_star - s%right(3))/s%right(3))
            has_contact = .not. is_zero((s%rho_star_left - s%rho_star_right)/s%rho_star_left) &
                          .or. .not. is_zero(s%gamma_left - s%gamma_right)
        end if
        is_shock = .false.

        ! The fronts in the order in which they reach the end.
        if (side < 0) then
            if (has_left_wave) then
                speed = s%left_head
                is_shock = s%left_shock
            else if (has_contact) then
                speed = s%u_star
            else if (has_right_wave) then
                speed = s%right_tail
                is_shock = s%right_shock
            else
                return
            end if
            if (speed < 0.0_wp) time = distance/speed
        else
            if (has_right_wave) then
                speed = s%right_head
                is_shock = s%right_shock
            else if (has_contact) then
                speed = s%u_star
            else if (has_left_wave) then
                speed = s%left_tail
                is_shock = s%left_shock
            else
                return
            end if
            if (speed > 0.0_wp) time = distance/speed
        end if
    end subroutine first_front

    !> Effect of the first front reaching an end at time `time`: a reflection,
    !> a limit of the validity, or nothing for an open end.
    pure subroutine end_event(tube, side, end_kind, time, is_shock)
        type(tube_solution_t), intent(inout) :: tube
        integer, intent(in) :: side
        integer, intent(in) :: end_kind
        real(wp), intent(in) :: time
        logical, intent(in) :: is_shock

        if (time > huge(1.0_wp)) return

        select case (end_kind)
        case (end_fixed)
            call set_limit(tube, time, limit_wave_at_fixed_end)
        case (end_wall)
            if (.not. is_shock) then
                call set_limit(tube, time, limit_rarefaction_at_wall)
            else if (tube%reflected) then
                call set_limit(tube, time, limit_second_reflection)
            else
                call reflect(tube, side, time)
            end if
        end select
    end subroutine end_event

    !> Reflection of the shock that reaches the wall on `side` at `time`.
    pure subroutine reflect(tube, side, time)
        type(tube_solution_t), intent(inout) :: tube
        integer, intent(in) :: side
        real(wp), intent(in) :: time

        type(riemann_solution_t) :: wall
        real(wp) :: behind(3), mirror(3), gamma, x_wall, t_meet
        integer :: status

        associate (s => tube%riemann)
            if (side > 0) then
                behind = [s%rho_star_right, s%u_star, s%p_star]
                gamma = s%gamma_right
                x_wall = tube%x_max
            else
                behind = [s%rho_star_left, s%u_star, s%p_star]
                gamma = s%gamma_left
                x_wall = tube%x_min
            end if
            mirror = [behind(1), -behind(2), behind(3)]

            if (side > 0) then
                call solve_riemann(behind, mirror, gamma, gamma, wall, status)
                tube%reflected_speed = wall%left_head
                tube%reflected_state = [wall%rho_star_left, 0.0_wp, wall%p_star]
            else
                call solve_riemann(mirror, behind, gamma, gamma, wall, status)
                tube%reflected_speed = wall%right_head
                tube%reflected_state = [wall%rho_star_right, 0.0_wp, wall%p_star]
            end if
            tube%reflected = .true.
            tube%reflection_side = side
            tube%reflection_time = time
            tube%reflected_gamma = gamma

            ! The reflected shock meets the contact, x0 + u* t = x_wall + S (t - t_w).
            t_meet = (x_wall - tube%reflected_speed*time - tube%x0)/ &
                     (s%u_star - tube%reflected_speed)
            call set_limit(tube, t_meet, limit_reflected_meets_contact)
        end associate
    end subroutine reflect

    !> Lowers the end of the validity to `time`, recording the event.
    pure subroutine set_limit(tube, time, limit)
        type(tube_solution_t), intent(inout) :: tube
        real(wp), intent(in) :: time
        integer, intent(in) :: limit

        if (time < tube%valid_until) then
            tube%valid_until = time
            tube%limit = limit
        end if
    end subroutine set_limit

    !> Whether |x| is below a few rounding errors.
    elemental function is_zero(x) result(zero)
        real(wp), intent(in) :: x
        logical :: zero

        zero = abs(x) <= 4.0_wp*epsilon(1.0_wp)
    end function is_zero

end module sod1d_shock_reflection
