!> Tests for the exact solution of shock tubes with walls and fixed ends.
module test_shock_reflection
    use sod1d_kinds, only: wp
    use sod1d_exact_riemann, only: sample_riemann
    use sod1d_shock_reflection, only: tube_solution_t, solve_tube, tube_primitive, &
                                      tube_breakpoints, end_open, end_wall, end_fixed, &
                                      tube_solved, tube_moving_gas_at_wall, limit_none, &
                                      limit_reflected_meets_contact, &
                                      limit_rarefaction_at_wall, limit_wave_at_fixed_end
    use sod1d_shock_tube_relation, only: reflected_pressure_ratio, reflected_shock_mach_number
    use sod1d_exact_averages, only: exact_cell_averages
    use testdrive, only: new_unittest, unittest_type, error_type, test_failed, check
    use test_utils, only: check_close
    implicit none(type, external)
    private

    public :: collect_shock_reflection

    !> States of Sod's problem, [rho, u, p].
    real(wp), parameter :: sod_left(3) = [1.0_wp, 0.0_wp, 1.0_wp]
    real(wp), parameter :: sod_right(3) = [0.125_wp, 0.0_wp, 0.1_wp]

contains

    !> Collects the tests of this suite.
    subroutine collect_shock_reflection(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

        testsuite = [ &
                    new_unittest("open tube is the Riemann problem", test_open_tube), &
                    new_unittest("reflection in Sod's closed tube", test_sod_closed), &
                    new_unittest("reflection at the left wall", test_left_wall), &
                    new_unittest("reflection with two gases", test_two_gases), &
                    new_unittest("rarefaction reaching a wall first", test_rarefaction_first), &
                    new_unittest("wave reaching a fixed end", test_fixed_end), &
                    new_unittest("gas moving at a wall", test_moving_gas), &
                    new_unittest("conservation in a closed tube", test_closed_conservation), &
                    new_unittest("breakpoints", test_breakpoints) &
                    ]
    end subroutine collect_shock_reflection

    !> Without walls nor fixed ends the solution is that of the Riemann
    !> problem at every time.
    subroutine test_open_tube(error)
        type(error_type), allocatable, intent(out) :: error

        type(tube_solution_t) :: tube
        real(wp) :: w(3), w_riemann(3), gamma, x
        integer :: i

        tube = solved_tube(sod_left, sod_right, 1.4_wp, 1.4_wp, 0.5_wp, end_open, end_open)
        call check(error, tube%limit, limit_none)
        if (allocated(error)) return
        if (tube%reflected .or. tube%valid_until <= huge(1.0_wp)) then
            call test_failed(error, "an open tube has no reflection and no limit")
            return
        end if
        do i = 1, 99
            x = 0.01_wp*real(i, wp) + 1.0e-4_wp
            call tube_primitive(tube, x, 0.3_wp, w, gamma)
            call sample_riemann(tube%riemann, (x - 0.5_wp)/0.3_wp, w_riemann, gamma)
            call check_close(error, w, w_riemann, 0.0_wp, 0.0_wp, "open tube")
            if (allocated(error)) return
        end do
    end subroutine test_open_tube

    !> Sod's problem between two walls on [0, 1]: the shock reaches the right
    !> wall at 0.5 / S; the reflected shock leaves the gas at rest, with the
    !> pressure ratio and the Mach number of the closed forms; the solution is
    !> exact until the reflected shock meets the contact.
    subroutine test_sod_closed(error)
        type(error_type), allocatable, intent(out) :: error

        type(tube_solution_t) :: tube
        real(wp) :: x_contact, x_reflected

        tube = solved_tube(sod_left, sod_right, 1.4_wp, 1.4_wp, 0.5_wp, end_wall, end_wall)
        call check_reflection(error, tube, sod_right, 1.4_wp, 1)
        if (allocated(error)) return
        call check_close(error, tube%reflection_time, 0.5_wp/tube%riemann%right_head, &
                         1.0e-15_wp, 0.0_wp, "time at which the shock reaches the wall")
        if (allocated(error)) return

        call check(error, tube%limit, limit_reflected_meets_contact)
        if (allocated(error)) return
        x_contact = 0.5_wp + tube%riemann%u_star*tube%valid_until
        x_reflected = 1.0_wp + tube%reflected_speed*(tube%valid_until - tube%reflection_time)
        call check_close(error, x_reflected, x_contact, 1.0e-14_wp, 0.0_wp, &
                         "meeting point of the reflected shock and the contact")
        if (allocated(error)) return
        call check_close(error, tube%valid_until, 0.40681917256891487_wp, 1.0e-12_wp, 0.0_wp, &
                         "end of the validity for Sod's problem")
    end subroutine test_sod_closed

    !> The mirror image of Sod's closed tube reflects at the left wall at the
    !> same time, with the same state behind the reflected shock.
    subroutine test_left_wall(error)
        type(error_type), allocatable, intent(out) :: error

        type(tube_solution_t) :: tube, mirror

        tube = solved_tube(sod_left, sod_right, 1.4_wp, 1.4_wp, 0.5_wp, end_wall, end_wall)
        mirror = solved_tube(sod_right, sod_left, 1.4_wp, 1.4_wp, 0.5_wp, end_wall, end_wall)
        call check_reflection(error, mirror, sod_right, 1.4_wp, -1)
        if (allocated(error)) return
        call check_close(error, [mirror%reflection_time, mirror%reflected_speed, &
                                 mirror%reflected_state, mirror%valid_until], &
                         [tube%reflection_time, -tube%reflected_speed, tube%reflected_state, &
                          tube%valid_until], 1.0e-13_wp, 1.0e-15_wp, &
                         "mirror image of the closed tube")
    end subroutine test_left_wall

    !> Helium driving air in a closed tube, with the diaphragm at 0.8 so that
    !> the shock reaches its wall before the fast rarefaction of the helium
    !> reaches the other: the shock reflects in the air, and the closed forms
    !> hold with the gamma of air.
    subroutine test_two_gases(error)
        type(error_type), allocatable, intent(out) :: error

        type(tube_solution_t) :: tube

        tube = solved_tube([0.5_wp, 0.0_wp, 10.0_wp], [1.0_wp, 0.0_wp, 1.0_wp], &
                           5.0_wp/3.0_wp, 1.4_wp, 0.8_wp, end_wall, end_wall)
        call check_reflection(error, tube, [1.0_wp, 0.0_wp, 1.0_wp], 1.4_wp, 1)
        if (allocated(error)) return
        call check_close(error, tube%reflected_gamma, 1.4_wp, 0.0_wp, 0.0_wp, &
                         "gas behind the reflected shock")
    end subroutine test_two_gases

    !> With the diaphragm close to the wall on the high-pressure side, the head
    !> of the rarefaction reaches that wall before the shock reaches the other
    !> one, so the solution is exact only until then and no reflection is
    !> recorded; checked on both sides, since the two ends are examined in the
    !> order of time.
    subroutine test_rarefaction_first(error)
        type(error_type), allocatable, intent(out) :: error

        type(tube_solution_t) :: tube
        integer :: side

        do side = -1, 1, 2
            if (side < 0) then
                tube = solved_tube(sod_left, sod_right, 1.4_wp, 1.4_wp, 0.1_wp, end_wall, &
                                   end_wall)
            else
                tube = solved_tube(sod_right, sod_left, 1.4_wp, 1.4_wp, 0.9_wp, end_wall, &
                                   end_wall)
            end if
            call check(error, tube%limit, limit_rarefaction_at_wall)
            if (allocated(error)) return
            if (tube%reflected) then
                call test_failed(error, "no reflection happens before the limit")
                return
            end if
            call check_close(error, tube%valid_until, 0.1_wp/sqrt(1.4_wp), 1.0e-15_wp, &
                             0.0_wp, "time at which the rarefaction reaches the wall")
            if (allocated(error)) return
        end do
    end subroutine test_rarefaction_first

    !> A fixed end ends the validity when the first wave reaches it.
    subroutine test_fixed_end(error)
        type(error_type), allocatable, intent(out) :: error

        type(tube_solution_t) :: tube

        tube = solved_tube(sod_left, sod_right, 1.4_wp, 1.4_wp, 0.5_wp, end_open, end_fixed)
        call check(error, tube%limit, limit_wave_at_fixed_end)
        if (allocated(error)) return
        call check_close(error, tube%valid_until, 0.5_wp/tube%riemann%right_head, 1.0e-15_wp, &
                         0.0_wp, "time at which the shock reaches the fixed end")
    end subroutine test_fixed_end

    !> The gas next to a wall must be at rest initially.
    subroutine test_moving_gas(error)
        type(error_type), allocatable, intent(out) :: error

        type(tube_solution_t) :: tube
        integer :: status

        call solve_tube([1.0_wp, 0.1_wp, 1.0_wp], sod_right, 1.4_wp, 1.4_wp, 0.0_wp, 1.0_wp, &
                        0.5_wp, end_wall, end_open, tube, status)
        call check(error, status, tube_moving_gas_at_wall)
    end subroutine test_moving_gas

    !> Between two walls mass and energy are conserved, and the momentum
    !> changes by the pressure forces on the walls:
    !> M(t) = (p_L - p_R) t - (p5 - p_R) max(0, t - t_w), where the last term is
    !> present only after a reflection at the right wall at t_w. Checked with
    !> the exact cell averages at four times up to the end of the validity, for
    !> Sod's problem and for helium driving air.
    subroutine test_closed_conservation(error)
        type(error_type), allocatable, intent(out) :: error

        integer, parameter :: n = 1000
        real(wp), parameter :: fractions(4) = [0.25_wp, 0.5_wp, 0.75_wp, 0.99_wp]
        type(tube_solution_t) :: tube
        real(wp) :: faces(0:n), q(3, n), left(3), right(3), gamma_left, gamma_right, t
        real(wp) :: expected(3), x0, wall_force
        integer :: j, k, case

        do j = 0, n
            faces(j) = real(j, wp)/real(n, wp)
        end do

        do case = 1, 2
            if (case == 1) then
                left = sod_left
                right = sod_right
                gamma_left = 1.4_wp
                gamma_right = 1.4_wp
                x0 = 0.5_wp
            else
                left = [0.5_wp, 0.0_wp, 10.0_wp]
                right = [1.0_wp, 0.0_wp, 1.0_wp]
                gamma_left = 5.0_wp/3.0_wp
                gamma_right = 1.4_wp
                x0 = 0.8_wp
            end if
            tube = solved_tube(left, right, gamma_left, gamma_right, x0, end_wall, end_wall)
            if (.not. tube%reflected) then
                call test_failed(error, "the shock must reflect before the end of the validity")
                return
            end if
            do k = 1, size(fractions)
                t = fractions(k)*tube%valid_until
                call exact_cell_averages(tube, faces, t, q)
                wall_force = (left(3) - right(3))*t
                if (t > tube%reflection_time) wall_force = wall_force - &
                                                           (tube%reflected_state(3) - right(3))* &
                                                           (t - tube%reflection_time)
                expected(1) = x0*left(1) + (1.0_wp - x0)*right(1)
                expected(2) = wall_force
                expected(3) = x0*left(3)/(gamma_left - 1.0_wp) + &
                              (1.0_wp - x0)*right(3)/(gamma_right - 1.0_wp)
                call check_close(error, sum(q, dim=2)/real(n, wp), expected, 1.0e-13_wp, &
                                 1.0e-15_wp, "mass, momentum and energy in a closed tube")
                if (allocated(error)) return
            end do
        end do
    end subroutine test_closed_conservation

    !> Breakpoints are sorted and inside the tube; after the reflection they
    !> include the reflected shock.
    subroutine test_breakpoints(error)
        type(error_type), allocatable, intent(out) :: error

        type(tube_solution_t) :: tube
        real(wp), allocatable :: points(:)

        tube = solved_tube(sod_left, sod_right, 1.4_wp, 1.4_wp, 0.5_wp, end_wall, end_wall)
        points = tube_breakpoints(tube, 0.0_wp)
        call check_close(error, points, [0.5_wp], 0.0_wp, 0.0_wp, "breakpoint at t = 0")
        if (allocated(error)) return
        points = tube_breakpoints(tube, 0.35_wp)
        if (any(points(2:) < points(:size(points) - 1)) .or. any(points <= 0.0_wp) .or. &
            any(points >= 1.0_wp)) then
            call test_failed(error, "breakpoints not sorted or outside the tube")
            return
        end if
        call check_close(error, points(size(points)), 1.0_wp + tube%reflected_speed* &
                         (0.35_wp - tube%reflection_time), 1.0e-15_wp, 0.0_wp, &
                         "position of the reflected shock")
    end subroutine test_breakpoints

    !> The reflection at the wall on `side`: gas at rest behind the reflected
    !> shock, p5 / p2 and M_r of the closed forms, with gamma of the gas at rest
    !> state `w1` ahead of the incident shock.
    subroutine check_reflection(error, tube, w1, gamma, side)
        type(error_type), allocatable, intent(out) :: error
        type(tube_solution_t), intent(in) :: tube
        real(wp), intent(in) :: w1(3), gamma
        integer, intent(in) :: side

        real(wp) :: p2, rho2, u2, shock_speed, a1, a2

        if (.not. tube%reflected .or. tube%reflection_side /= side) then
            call test_failed(error, "the shock does not reflect at the expected wall")
            return
        end if
        p2 = tube%riemann%p_star
        u2 = tube%riemann%u_star
        if (side > 0) then
            rho2 = tube%riemann%rho_star_right
            shock_speed = tube%riemann%right_head
        else
            rho2 = tube%riemann%rho_star_left
            shock_speed = -tube%riemann%left_head
            u2 = -u2
        end if
        call check_close(error, tube%reflected_state(2), 0.0_wp, 0.0_wp, 0.0_wp, &
                         "velocity behind the reflected shock")
        if (allocated(error)) return
        call check_close(error, tube%reflected_state(3)/p2, &
                         reflected_pressure_ratio(p2/w1(3), gamma), 1.0e-13_wp, 0.0_wp, &
                         "pressure ratio across the reflected shock")
        if (allocated(error)) return
        a1 = sqrt(gamma*w1(3)/w1(1))
        a2 = sqrt(gamma*p2/rho2)
        call check_close(error, (u2 + side*tube%reflected_speed*(-1.0_wp))/a2, &
                         reflected_shock_mach_number(shock_speed/a1, gamma), 1.0e-13_wp, &
                         0.0_wp, "Mach number of the reflected shock")
    end subroutine check_reflection

    !> Solution of a tube on [0, 1], which must be found.
    function solved_tube(left, right, gamma_left, gamma_right, x0, left_end, right_end) &
        result(tube)
        real(wp), intent(in) :: left(3), right(3), gamma_left, gamma_right, x0
        integer, intent(in) :: left_end, right_end
        type(tube_solution_t) :: tube

        integer :: status

        call solve_tube(left, right, gamma_left, gamma_right, 0.0_wp, 1.0_wp, x0, left_end, &
                        right_end, tube, status)
        if (status /= tube_solved) error stop "the tube could not be solved"
    end function solved_tube

end module test_shock_reflection
