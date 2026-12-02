!> Tests for the exact Riemann solver.
module test_exact_riemann
    use sod1d_kinds, only: wp
    use sod1d_exact_riemann, only: riemann_solution_t, solve_riemann, sample_riemann, &
                                   riemann_converged
    use sod1d_csv, only: read_solution_csv
    use testdrive, only: new_unittest, unittest_type, error_type, test_failed, skip_test
    use test_utils, only: check_close
    implicit none(type, external)
    private

    public :: collect_exact_riemann

    !> Toro's tests 1 to 5 (Table 4.1), as [rho, u, p] left and right.
    real(wp), parameter :: toro_left(3, 5) = reshape([1.0_wp, 0.0_wp, 1.0_wp, &
                                                      1.0_wp, -2.0_wp, 0.4_wp, &
                                                      1.0_wp, 0.0_wp, 1000.0_wp, &
                                                      1.0_wp, 0.0_wp, 0.01_wp, &
                                                      5.99924_wp, 19.5975_wp, 460.894_wp], &
                                                     [3, 5])
    real(wp), parameter :: toro_right(3, 5) = reshape([0.125_wp, 0.0_wp, 0.1_wp, &
                                                       1.0_wp, 2.0_wp, 0.4_wp, &
                                                       1.0_wp, 0.0_wp, 0.01_wp, &
                                                       1.0_wp, 0.0_wp, 100.0_wp, &
                                                       5.99242_wp, -6.19633_wp, 46.0950_wp], &
                                                      [3, 5])

    !> Times of the reference files of Toro's tests.
    real(wp), parameter :: toro_times(5) = [0.25_wp, 0.15_wp, 0.012_wp, 0.035_wp, 0.035_wp]

    !> States with two gases, [rho, u, p] and gamma on each side: a helium
    !> driver, a helium driven gas, two shocks and two rarefactions.
    real(wp), parameter :: gas_left(3, 4) = reshape([0.5_wp, 0.0_wp, 10.0_wp, &
                                                     1.0_wp, 0.0_wp, 10.0_wp, &
                                                     1.0_wp, 2.0_wp, 1.0_wp, &
                                                     1.0_wp, -1.0_wp, 1.0_wp], [3, 4])
    real(wp), parameter :: gas_right(3, 4) = reshape([1.0_wp, 0.0_wp, 1.0_wp, &
                                                      0.138_wp, 0.0_wp, 1.0_wp, &
                                                      0.2_wp, -2.0_wp, 1.0_wp, &
                                                      0.2_wp, 1.0_wp, 1.0_wp], [3, 4])
    real(wp), parameter :: gas_gamma_left(4) = [5.0_wp/3.0_wp, 1.4_wp, 1.4_wp, 1.4_wp]
    real(wp), parameter :: gas_gamma_right(4) = [1.4_wp, 5.0_wp/3.0_wp, 5.0_wp/3.0_wp, &
                                                 5.0_wp/3.0_wp]

contains

    !> Collects the tests of this suite.
    subroutine collect_exact_riemann(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

        testsuite = [ &
                    new_unittest("star region of Toro's tests 1 to 4", test_toro_table), &
                    new_unittest("star region of Toro's test 5", test_toro_test_5), &
                    new_unittest("Leblanc's shock tube", test_leblanc), &
                    new_unittest("Sod's problem against sodshock", test_sodshock), &
                    new_unittest("Toro's tests against the Python solver", test_python), &
                    new_unittest("jump conditions across the waves", test_jump_conditions), &
                    new_unittest("jump conditions with two gases", test_two_gases), &
                    new_unittest("Galilean invariance", test_galilean), &
                    new_unittest("vacuum between two rarefactions", test_vacuum), &
                    new_unittest("continuity of the rarefaction fans", test_fan_continuity) &
                    ]
    end subroutine collect_exact_riemann

    !> p*, u*, rho*_L and rho*_R of Toro's Table 4.3 within half a unit of
    !> their last digit, for tests 1 to 4.
    subroutine test_toro_table(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), parameter :: table(4, 4) = reshape([0.30313_wp, 0.92745_wp, 0.42632_wp, &
                                                      0.26557_wp, &
                                                      0.00189_wp, 0.0_wp, 0.02185_wp, &
                                                      0.02185_wp, &
                                                      460.894_wp, 19.5975_wp, 0.57506_wp, &
                                                      5.99924_wp, &
                                                      46.0950_wp, -6.19633_wp, 5.99242_wp, &
                                                      0.57511_wp], [4, 4])
        integer, parameter :: decimals(4, 4) = reshape([5, 5, 5, 5, 5, 5, 5, 5, 3, 4, 5, 5, &
                                                        4, 5, 5, 5], [4, 4])
        type(riemann_solution_t) :: s
        integer :: k

        do k = 1, 4
            s = solved(toro_left(:, k), toro_right(:, k), 1.4_wp, 1.4_wp)
            call check_table(error, s, table(:, k), decimals(:, k))
            if (allocated(error)) return
        end do
    end subroutine test_toro_table

    !> Test 5 collides the star states of tests 3 and 4. Toro's values agree
    !> with the solution for those states unrounded, computed here from tests
    !> 3 and 4; with the rounded data of Table 4.1, p* and u* differ from the
    !> table by a few units of its last digit.
    subroutine test_toro_test_5(error)
        type(error_type), allocatable, intent(out) :: error

        type(riemann_solution_t) :: s, s3, s4

        s3 = solved(toro_left(:, 3), toro_right(:, 3), 1.4_wp, 1.4_wp)
        s4 = solved(toro_left(:, 4), toro_right(:, 4), 1.4_wp, 1.4_wp)
        s = solved([s3%rho_star_right, s3%u_star, s3%p_star], &
                   [s4%rho_star_left, s4%u_star, s4%p_star], 1.4_wp, 1.4_wp)
        call check_table(error, s, [1691.64_wp, 8.68975_wp, 14.2823_wp, 31.0426_wp], &
                         [2, 5, 4, 4])
    end subroutine test_toro_test_5

    !> Leblanc's shock tube, gamma = 5/3, against the exact solution tabulated
    !> to 15 digits by Guermond, Nazarov, Popov and Tomas (SIAM J. Sci. Comput.
    !> 40, 2018, Table 4): p*, u*, rho*_R, and the speeds of the tail of the
    !> rarefaction and of the shock.
    subroutine test_leblanc(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), parameter :: g = 5.0_wp/3.0_wp
        type(riemann_solution_t) :: s

        s = solved([1.0_wp, 0.0_wp, (g - 1.0_wp)*1.0e-1_wp], &
                   [1.0e-3_wp, 0.0_wp, (g - 1.0_wp)*1.0e-10_wp], g, g)
        call check_close(error, [s%p_star, s%u_star, s%rho_star_right, s%left_tail, &
                                 s%right_head], &
                         [0.515577927650970e-3_wp, 0.621838671391735_wp, &
                          3.99999806043000e-3_wp, 0.495784895188979_wp, &
                          0.829118362533470_wp], 1.0e-14_wp, 0.0_wp, &
                         "star region and wave speeds of Leblanc's problem")
        if (allocated(error)) return
        if (s%left_shock .or. .not. s%right_shock) &
            call test_failed(error, "Leblanc's problem has a left rarefaction and a right shock")
    end subroutine test_leblanc

    !> Point values of Sod's problem at t = 0.2 against the independent package
    !> sodshock (test/data/README.md).
    subroutine test_sodshock(error)
        type(error_type), allocatable, intent(out) :: error

        call compare_with_file(error, "test/data/sod_sodshock.csv", toro_left(:, 1), &
                               toro_right(:, 1), 0.2_wp)
    end subroutine test_sodshock

    !> Point values of Toro's tests against scripts/exact_riemann.py.
    subroutine test_python(error)
        type(error_type), allocatable, intent(out) :: error

        character(len=*), parameter :: prefix = "test/data/toro_test_"
        character(len=1) :: digit
        integer :: k

        do k = 1, 5
            write (digit, '(i1)') k
            call compare_with_file(error, prefix//digit//"_python.csv", toro_left(:, k), &
                                   toro_right(:, k), toro_times(k))
            if (allocated(error)) return
        end do
    end subroutine test_python

    !> Rankine-Hugoniot conditions across the shocks, constant entropy and
    !> Riemann invariant across the rarefactions, on Toro's tests and on
    !> Leblanc's problem.
    subroutine test_jump_conditions(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), parameter :: g = 5.0_wp/3.0_wp
        integer :: k

        do k = 1, 5
            call check_waves(error, solved(toro_left(:, k), toro_right(:, k), 1.4_wp, 1.4_wp))
            if (allocated(error)) return
        end do
        call check_waves(error, solved([1.0_wp, 0.0_wp, (g - 1.0_wp)*1.0e-1_wp], &
                                       [1.0e-3_wp, 0.0_wp, (g - 1.0_wp)*1.0e-10_wp], g, g))
    end subroutine test_jump_conditions

    !> The same conditions with a different gas on each side: helium driving
    !> air, air driving helium, two shocks and two rarefactions.
    subroutine test_two_gases(error)
        type(error_type), allocatable, intent(out) :: error

        type(riemann_solution_t) :: s
        integer :: k

        do k = 1, size(gas_gamma_left)
            s = solved(gas_left(:, k), gas_right(:, k), gas_gamma_left(k), gas_gamma_right(k))
            call check_waves(error, s)
            if (allocated(error)) return
        end do
        s = solved(gas_left(:, 3), gas_right(:, 3), gas_gamma_left(3), gas_gamma_right(3))
        if (.not. (s%left_shock .and. s%right_shock)) &
            call test_failed(error, "the third case must have two shocks")
        s = solved(gas_left(:, 4), gas_right(:, 4), gas_gamma_left(4), gas_gamma_right(4))
        if (s%left_shock .or. s%right_shock) &
            call test_failed(error, "the fourth case must have two rarefactions")
    end subroutine test_two_gases

    !> Adding a velocity U to both states keeps p* and the star densities,
    !> adds U to u* and to every wave speed, and shifts the solution: the state
    !> at xi + U is the state at xi with U added to the velocity.
    subroutine test_galilean(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), parameter :: shift = 0.7_wp
        type(riemann_solution_t) :: s, moved
        real(wp) :: w(3), w_moved(3), gamma, xi
        integer :: k, i

        do k = 1, 2
            if (k == 1) then
                s = solved(toro_left(:, 1), toro_right(:, 1), 1.4_wp, 1.4_wp)
            else
                s = solved(gas_left(:, 1), gas_right(:, 1), gas_gamma_left(1), gas_gamma_right(1))
            end if
            moved = solved(s%left + [0.0_wp, shift, 0.0_wp], s%right + [0.0_wp, shift, 0.0_wp], &
                           s%gamma_left, s%gamma_right)
            call check_close(error, [moved%p_star, moved%rho_star_left, moved%rho_star_right, &
                                     moved%u_star, moved%left_head, moved%left_tail, &
                                     moved%right_tail, moved%right_head], &
                             [s%p_star, s%rho_star_left, s%rho_star_right, s%u_star + shift, &
                              s%left_head + shift, s%left_tail + shift, s%right_tail + shift, &
                              s%right_head + shift], 1.0e-13_wp, 1.0e-14_wp, &
                             "star region and speeds after a change of frame")
            if (allocated(error)) return
            do i = 0, 40
                xi = -2.0_wp + 0.1_wp*real(i, wp) + 1.0e-3_wp
                call sample_riemann(s, xi, w, gamma)
                call sample_riemann(moved, xi + shift, w_moved, gamma)
                call check_close(error, w_moved, w + [0.0_wp, shift, 0.0_wp], 1.0e-12_wp, &
                                 1.0e-13_wp, "sampled state after a change of frame")
                if (allocated(error)) return
            end do
        end do
    end subroutine test_galilean

    !> With u_R - u_L = 8 > 2 a_L/(gamma - 1) + 2 a_R/(gamma - 1), a vacuum forms
    !> between the edges u_L + 2 a_L/(gamma - 1) and u_R - 2 a_R/(gamma - 1).
    subroutine test_vacuum(error)
        type(error_type), allocatable, intent(out) :: error

        type(riemann_solution_t) :: s
        real(wp) :: a, w(3), gamma

        s = solved([1.0_wp, -4.0_wp, 0.4_wp], [1.0_wp, 4.0_wp, 0.4_wp], 1.4_wp, 1.4_wp)
        a = sqrt(1.4_wp*0.4_wp)
        if (.not. s%vacuum) then
            call test_failed(error, "no vacuum detected")
            return
        end if
        call check_close(error, [s%left_head, s%left_tail, s%right_tail, s%right_head], &
                         [-4.0_wp - a, -4.0_wp + 5.0_wp*a, 4.0_wp - 5.0_wp*a, 4.0_wp + a], &
                         1.0e-14_wp, 0.0_wp, "edges of the rarefactions and of the vacuum")
        if (allocated(error)) return
        call sample_riemann(s, 0.1_wp, w, gamma)
        call check_close(error, w, [0.0_wp, 0.1_wp, 0.0_wp], 0.0_wp, 0.0_wp, &
                         "state in the vacuum")
        if (allocated(error)) return
        call sample_riemann(s, s%left_tail - 1.0e-9_wp, w, gamma)
        if (w(1) > 1.0e-30_wp .or. w(3) > 1.0e-30_wp) &
            call test_failed(error, "density and pressure do not vanish at the vacuum edge")
    end subroutine test_vacuum

    !> The fans join the constant states continuously at their heads and tails.
    subroutine test_fan_continuity(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), parameter :: delta = 1.0e-9_wp
        type(riemann_solution_t) :: s
        real(wp) :: w(3), gamma
        integer :: k

        do k = 1, 2
            if (k == 1) then
                s = solved(toro_left(:, 1), toro_right(:, 1), 1.4_wp, 1.4_wp)
                call sample_riemann(s, s%left_head + delta, w, gamma)
                call check_close(error, w, s%left, 0.0_wp, 1.0e-8_wp, "head of the fan")
                if (allocated(error)) return
                call sample_riemann(s, s%left_tail - delta, w, gamma)
                call check_close(error, w, [s%rho_star_left, s%u_star, s%p_star], 0.0_wp, &
                                 1.0e-8_wp, "tail of the fan")
            else
                s = solved(toro_left(:, 4), toro_right(:, 4), 1.4_wp, 1.4_wp)
                call sample_riemann(s, s%right_head - delta, w, gamma)
                call check_close(error, w, s%right, 0.0_wp, 1.0e-6_wp, "head of the right fan")
                if (allocated(error)) return
                call sample_riemann(s, s%right_tail + delta, w, gamma)
                call check_close(error, w, [s%rho_star_right, s%u_star, s%p_star], 0.0_wp, &
                                 1.0e-6_wp, "tail of the right fan")
            end if
            if (allocated(error)) return
        end do
    end subroutine test_fan_continuity

    !> Solution of a Riemann problem, which must converge.
    function solved(left, right, gamma_left, gamma_right) result(s)
        real(wp), intent(in) :: left(3), right(3), gamma_left, gamma_right
        type(riemann_solution_t) :: s

        integer :: status

        call solve_riemann(left, right, gamma_left, gamma_right, s, status)
        if (status /= riemann_converged) error stop "the exact Riemann solver did not converge"
    end function solved

    !> Fails unless p*, u*, rho*_L, rho*_R are within half a unit of the last
    !> digit of the tabulated values.
    subroutine check_table(error, s, table, decimals)
        type(error_type), allocatable, intent(out) :: error
        type(riemann_solution_t), intent(in) :: s
        real(wp), intent(in) :: table(4)
        integer, intent(in) :: decimals(4)

        real(wp) :: computed(4)
        integer :: i

        computed = [s%p_star, s%u_star, s%rho_star_left, s%rho_star_right]
        do i = 1, 4
            call check_close(error, computed(i), table(i), 0.0_wp, &
                             0.5_wp*10.0_wp**(-decimals(i))*(1.0_wp + 1.0e-9_wp), &
                             "star region against Toro's Table 4.3")
            if (allocated(error)) return
        end do
    end subroutine check_table

    !> Compares the point values of a reference file with the solution of the
    !> Riemann problem with x0 = 0.5 at time t; skipped when the file is not in
    !> the working directory.
    subroutine compare_with_file(error, filename, left, right, t)
        type(error_type), allocatable, intent(out) :: error
        character(len=*), intent(in) :: filename
        real(wp), intent(in) :: left(3), right(3), t

        type(riemann_solution_t) :: s
        real(wp), allocatable :: x(:), reference(:, :)
        real(wp) :: w(3), gamma
        character(len=:), allocatable :: message
        logical :: exists
        integer :: status, j

        inquire (file=filename, exist=exists)
        if (.not. exists) then
            call skip_test(error, filename//" is not in the working directory")
            return
        end if
        call read_solution_csv(filename, x, reference, status, message)
        if (status /= 0) then
            call test_failed(error, "cannot read "//filename//": "//message)
            return
        end if

        s = solved(left, right, 1.4_wp, 1.4_wp)
        do j = 1, size(x)
            call sample_riemann(s, (x(j) - 0.5_wp)/t, w, gamma)
            call check_close(error, w, reference(:, j), 1.0e-12_wp, 1.0e-13_wp, filename)
            if (allocated(error)) return
        end do
    end subroutine compare_with_file

    !> Checks the jump conditions across both waves of a solution.
    subroutine check_waves(error, s)
        type(error_type), allocatable, intent(out) :: error
        type(riemann_solution_t), intent(in) :: s

        call check_wave(error, s%left, [s%rho_star_left, s%u_star, s%p_star], s%gamma_left, &
                        s%left_shock, s%left_head, -1.0_wp)
        if (allocated(error)) return
        call check_wave(error, s%right, [s%rho_star_right, s%u_star, s%p_star], &
                        s%gamma_right, s%right_shock, s%right_head, 1.0_wp)
    end subroutine check_waves

    !> Rankine-Hugoniot conditions in the frame of a shock of speed `speed`
    !> (mass, momentum and total enthalpy), or constant entropy p / rho^gamma
    !> and Riemann invariant across a rarefaction: u + 2 a / (gamma - 1) across
    !> the left one, u - 2 a / (gamma - 1) across the right one.
    subroutine check_wave(error, w, w_star, gamma, shock, speed, direction)
        type(error_type), allocatable, intent(out) :: error
        real(wp), intent(in) :: w(3), w_star(3), gamma, speed, direction
        logical, intent(in) :: shock

        real(wp) :: v, v_star, a, a_star

        if (shock) then
            v = w(2) - speed
            v_star = w_star(2) - speed
            call check_close(error, w_star(1)*v_star, w(1)*v, 1.0e-12_wp, 1.0e-14_wp, &
                             "mass flux across a shock")
            if (allocated(error)) return
            call check_close(error, w_star(1)*v_star**2 + w_star(3), w(1)*v**2 + w(3), &
                             1.0e-12_wp, 0.0_wp, "momentum flux across a shock")
            if (allocated(error)) return
            call check_close(error, gamma*w_star(3)/((gamma - 1.0_wp)*w_star(1)) + &
                             0.5_wp*v_star**2, gamma*w(3)/((gamma - 1.0_wp)*w(1)) + &
                             0.5_wp*v**2, 1.0e-12_wp, 0.0_wp, "total enthalpy across a shock")
        else
            a = sqrt(gamma*w(3)/w(1))
            a_star = sqrt(gamma*w_star(3)/w_star(1))
            call check_close(error, w_star(3)/w_star(1)**gamma, w(3)/w(1)**gamma, &
                             1.0e-12_wp, 0.0_wp, "entropy across a rarefaction")
            if (allocated(error)) return
            call check_close(error, w_star(2) - direction*2.0_wp*a_star/(gamma - 1.0_wp), &
                             w(2) - direction*2.0_wp*a/(gamma - 1.0_wp), 1.0e-12_wp, &
                             1.0e-13_wp, "Riemann invariant across a rarefaction")
        end if
    end subroutine check_wave

end module test_exact_riemann
