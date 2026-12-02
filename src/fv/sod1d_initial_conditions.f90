!> Initial cell averages of the test problems, computed exactly.
!>
!> The averages are those of the conservative variables over each cell, so
!> that a cell cut by a discontinuity takes the states weighted by the
!> fractions of the cell on each side; the initial data are then continuous
!> functions of the position of the discontinuity. States are written
!> [rho, u, p].
!>
!> - Riemann problem: `left` for x < x0, `right` for x > x0.
!> - Woodward-Colella blast wave (J. Comput. Phys. 54, 1984), with
!>   L = x_max - x_min: rho = 1, u = 0 and p = 1000 for x < x_min + L/10,
!>   p = 0.01 in the middle, p = 100 for x > x_min + 9L/10.
!> - Shu-Osher (J. Comput. Phys. 83, 1989): [3.857143, 2.629369, 10.33333]
!>   for x < x0, [1 + 0.2 sin(5x), 0, 1] for x > x0 (x in the units of the
!>   input; the standard case has x in [-5, 5] and x0 = -4).
!> - Density wave: rho = 1 + 0.2 sin(2 pi (x - x_min) / L), u = 1, p = 1,
!>   transported without change of shape at the velocity 1; with periodic
!>   boundaries its exact solution is known at every time.
module sod1d_initial_conditions
    use sod1d_kinds, only: wp
    use sod1d_eos_ideal_gas, only: conservative_from_primitive
    implicit none(type, external)
    private

    public :: initial_averages, density_wave_averages

    !> Kinds of initial data.
    integer, parameter, public :: problem_riemann = 1, problem_woodward_colella = 2, &
                                  problem_shu_osher = 3, problem_density_wave = 4

    !> Amplitude of the density perturbations of Shu-Osher and of the density
    !> wave, and wavenumber of Shu-Osher.
    real(wp), parameter :: amplitude = 0.2_wp, shu_osher_wavenumber = 5.0_wp

contains

    !> Cell averages of the conservative variables of the initial data on the
    !> cells [faces(j - 1), faces(j)].
    pure subroutine initial_averages(problem, faces, x0, left, right, gamma, q)
        integer, intent(in) :: problem            !! one of the problem_* constants
        real(wp), intent(in) :: faces(0:)         !! N + 1 faces
        real(wp), intent(in) :: x0                !! discontinuity (Riemann, Shu-Osher)
        real(wp), intent(in) :: left(3)           !! left state (Riemann)
        real(wp), intent(in) :: right(3)          !! right state (Riemann)
        real(wp), intent(in) :: gamma             !! ratio of specific heats
        real(wp), intent(out) :: q(:, :)          !! (3, N) averages [rho, m, E]

        real(wp) :: length, states(3, 3), shu_left(3), a, b, cut, rho_mean
        integer :: j, n

        n = size(q, 2)
        length = faces(n) - faces(0)

        select case (problem)
        case (problem_riemann)
            states(:, 1) = conservative_from_primitive(left, gamma)
            states(:, 2) = conservative_from_primitive(right, gamma)
            call piecewise_constant(faces, [x0], states(:, 1:2), q)
        case (problem_woodward_colella)
            states(:, 1) = conservative_from_primitive([1.0_wp, 0.0_wp, 1000.0_wp], gamma)
            states(:, 2) = conservative_from_primitive([1.0_wp, 0.0_wp, 0.01_wp], gamma)
            states(:, 3) = conservative_from_primitive([1.0_wp, 0.0_wp, 100.0_wp], gamma)
            call piecewise_constant(faces, [faces(0) + 0.1_wp*length, &
                                            faces(0) + 0.9_wp*length], states, q)
        case (problem_shu_osher)
            shu_left = conservative_from_primitive([3.857143_wp, 2.629369_wp, 10.33333_wp], &
                                                   gamma)
            do j = 1, n
                a = faces(j - 1)
                b = faces(j)
                if (b <= x0) then
                    q(:, j) = shu_left
                else
                    ! The part [a, cut] left of x0 is constant; on [cut, b] the
                    ! density 1 + 0.2 sin(5x) has the mean rho_mean.
                    cut = max(x0, a)
                    rho_mean = 1.0_wp + amplitude*(cos(shu_osher_wavenumber*cut) - &
                                                   cos(shu_osher_wavenumber*b))/ &
                               (shu_osher_wavenumber*(b - cut))
                    q(:, j) = ((cut - a)*shu_left + &
                               (b - cut)*[rho_mean, 0.0_wp, 1.0_wp/(gamma - 1.0_wp)])/(b - a)
                end if
            end do
        case (problem_density_wave)
            q = density_wave_averages(faces, 0.0_wp, gamma)
        end select
    end subroutine initial_averages

    !> Cell averages of the density wave at time t: the profile at t = 0
    !> moved by t, periodically in [x_min, x_max].
    pure function density_wave_averages(faces, t, gamma) result(q)
        real(wp), intent(in) :: faces(0:)         !! N + 1 faces
        real(wp), intent(in) :: t                 !! time
        real(wp), intent(in) :: gamma             !! ratio of specific heats
        real(wp) :: q(3, size(faces) - 1)         !! averages [rho, m, E]

        real(wp), parameter :: two_pi = 2.0_wp*acos(-1.0_wp)
        real(wp) :: length, k, rho
        integer :: j, n

        n = size(faces) - 1
        length = faces(n) - faces(0)
        k = two_pi/length
        do j = 1, n
            rho = 1.0_wp + amplitude*(cos(k*(faces(j - 1) - faces(0) - t)) - &
                                      cos(k*(faces(j) - faces(0) - t)))/ &
                  (k*(faces(j) - faces(j - 1)))
            q(:, j) = [rho, rho, 1.0_wp/(gamma - 1.0_wp) + 0.5_wp*rho]
        end do
    end function density_wave_averages

    !> Averages of piecewise constant data: `states(:, i)` between the
    !> increasing breakpoints `points(i - 1)` and `points(i)`, with the ends of
    !> the domain as the outer breakpoints.
    pure subroutine piecewise_constant(faces, points, states, q)
        real(wp), intent(in) :: faces(0:)
        real(wp), intent(in) :: points(:)
        real(wp), intent(in) :: states(:, :)
        real(wp), intent(out) :: q(:, :)

        real(wp) :: low, high
        integer :: j, i

        do j = 1, size(q, 2)
            q(:, j) = 0.0_wp
            do i = 1, size(states, 2)
                low = faces(j - 1)
                high = faces(j)
                if (i > 1) low = max(low, points(i - 1))
                if (i < size(states, 2)) high = min(high, points(i))
                if (high > low) q(:, j) = q(:, j) + (high - low)*states(:, i)
            end do
            q(:, j) = q(:, j)/(faces(j) - faces(j - 1))
            ! A cell not cut by a breakpoint keeps its state exactly.
            do i = 1, size(states, 2)
                if (inside(faces(j - 1), faces(j), points, i)) q(:, j) = states(:, i)
            end do
        end do
    end subroutine piecewise_constant

    !> Whether the cell [a, b] lies entirely in piece i.
    pure function inside(a, b, points, i) result(within)
        real(wp), intent(in) :: a, b, points(:)
        integer, intent(in) :: i
        logical :: within

        within = .true.
        if (i > 1) within = a >= points(i - 1)
        if (i <= size(points)) within = within .and. b <= points(i)
    end function inside

end module sod1d_initial_conditions
