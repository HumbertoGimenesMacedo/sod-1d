!> Exact solution of the Riemann problem for the Euler equations of ideal
!> gases, with one ratio of specific heats on each side of the initial
!> discontinuity (Toro, Riemann Solvers and Numerical Methods for Fluid
!> Dynamics, 3rd ed., ch. 4, written here for gamma_L /= gamma_R).
!>
!> The data are the primitive states w_L = [rho_L, u_L, p_L] for x < x0 and
!> w_R for x > x0. The solution depends on xi = (x - x0) / t only: a left wave
!> (rarefaction or shock), a contact discontinuity moving with u*, and a right
!> wave, around the star region of pressure p* and velocity u*. The pressure
!> p* is the zero of
!>
!>     f(p) = f_L(p) + f_R(p) + u_R - u_L,
!>
!> where f_K is the shock branch (p - p_K) sqrt(A_K / (p + B_K)) for p > p_K,
!> with A_K = 2 / ((gamma_K + 1) rho_K) and B_K = p_K (gamma_K - 1) /
!> (gamma_K + 1), and the rarefaction branch
!> 2 a_K / (gamma_K - 1) ((p / p_K)^((gamma_K - 1) / (2 gamma_K)) - 1)
!> for p <= p_K. The function f is increasing and concave, so Newton's method
!> converges from a positive initial guess when the iterates are kept
!> positive. When 2 a_L / (gamma_L - 1) + 2 a_R / (gamma_R - 1) <= u_R - u_L,
!> the two rarefactions are separated by a vacuum.
!>
!> The procedures assume admissible data: rho > 0, p > 0 and gamma > 1 on both
!> sides.
module sod1d_exact_riemann
    use sod1d_kinds, only: wp
    implicit none(type, external)
    private

    public :: riemann_solution_t
    public :: solve_riemann, sample_riemann, sample_riemann_conservative
    public :: riemann_wave_speeds

    !> Outcomes of `solve_riemann`.
    integer, parameter, public :: riemann_converged = 0, riemann_not_converged = 1

    !> Relative change of p* below which Newton's method stops.
    real(wp), parameter :: tolerance = 1.0e-14_wp

    !> Largest number of Newton iterations.
    integer, parameter :: max_iterations = 100

    !> Wave structure of the solution of a Riemann problem, with its data.
    !>
    !> For a shock, the head and tail speeds are both the shock speed. With a
    !> vacuum, p* = 0, the star densities are 0, `left_tail` and `right_tail`
    !> are the speeds of the edges of the vacuum, and u* is the average of
    !> those speeds.
    type :: riemann_solution_t
        real(wp) :: left(3) = 0.0_wp          !! left state [rho, u, p]
        real(wp) :: right(3) = 0.0_wp         !! right state [rho, u, p]
        real(wp) :: gamma_left = 1.4_wp       !! ratio of specific heats, left gas
        real(wp) :: gamma_right = 1.4_wp      !! ratio of specific heats, right gas
        logical :: vacuum = .false.           !! whether a vacuum is generated
        real(wp) :: p_star = 0.0_wp           !! pressure of the star region
        real(wp) :: u_star = 0.0_wp           !! velocity of the star region
        real(wp) :: rho_star_left = 0.0_wp    !! density between left wave and contact
        real(wp) :: rho_star_right = 0.0_wp   !! density between contact and right wave
        logical :: left_shock = .false.       !! whether the left wave is a shock
        logical :: right_shock = .false.      !! whether the right wave is a shock
        real(wp) :: left_head = 0.0_wp        !! speed of the head of the left wave
        real(wp) :: left_tail = 0.0_wp        !! speed of the tail of the left wave
        real(wp) :: right_tail = 0.0_wp       !! speed of the tail of the right wave
        real(wp) :: right_head = 0.0_wp       !! speed of the head of the right wave
        integer :: iterations = 0             !! Newton iterations used
    end type riemann_solution_t

contains

    !> Solves the Riemann problem with data `left`, `right` (primitive states)
    !> and the ratios of specific heats of the two gases.
    pure subroutine solve_riemann(left, right, gamma_left, gamma_right, solution, status)
        real(wp), intent(in) :: left(3)                       !! left state [rho, u, p]
        real(wp), intent(in) :: right(3)                      !! right state [rho, u, p]
        real(wp), intent(in) :: gamma_left                    !! gamma of the left gas
        real(wp), intent(in) :: gamma_right                   !! gamma of the right gas
        type(riemann_solution_t), intent(out) :: solution     !! wave structure
        integer, intent(out) :: status                        !! riemann_converged or not

        real(wp) :: a_left, a_right, du, p, p_new, f_left, f_right, df_left, df_right
        integer :: iteration

        solution%left = left
        solution%right = right
        solution%gamma_left = gamma_left
        solution%gamma_right = gamma_right
        status = riemann_converged

        a_left = sqrt(gamma_left*left(3)/left(1))
        a_right = sqrt(gamma_right*right(3)/right(1))
        du = right(2) - left(2)

        ! Vacuum generated between two rarefactions.
        if (2.0_wp*a_left/(gamma_left - 1.0_wp) + 2.0_wp*a_right/(gamma_right - 1.0_wp) &
            <= du) then
            solution%vacuum = .true.
            solution%left_head = left(2) - a_left
            solution%left_tail = left(2) + 2.0_wp*a_left/(gamma_left - 1.0_wp)
            solution%right_tail = right(2) - 2.0_wp*a_right/(gamma_right - 1.0_wp)
            solution%right_head = right(2) + a_right
            solution%u_star = 0.5_wp*(solution%left_tail + solution%right_tail)
            return
        end if

        p = initial_pressure(left, right, gamma_left, gamma_right)
        do iteration = 1, max_iterations
            call pressure_function(p, left, gamma_left, f_left, df_left)
            call pressure_function(p, right, gamma_right, f_right, df_right)
            p_new = p - (f_left + f_right + du)/(df_left + df_right)
            if (p_new <= 0.0_wp) p_new = 0.1_wp*p
            solution%iterations = iteration
            if (2.0_wp*abs(p_new - p) <= tolerance*(p_new + p)) then
                p = p_new
                exit
            end if
            p = p_new
            if (iteration == max_iterations) status = riemann_not_converged
        end do

        call pressure_function(p, left, gamma_left, f_left, df_left)
        call pressure_function(p, right, gamma_right, f_right, df_right)
        solution%p_star = p
        solution%u_star = 0.5_wp*(left(2) + right(2)) + 0.5_wp*(f_right - f_left)

        call wave(p, solution%u_star, left, gamma_left, -1.0_wp, solution%left_shock, &
                  solution%rho_star_left, solution%left_head, solution%left_tail)
        call wave(p, solution%u_star, right, gamma_right, 1.0_wp, solution%right_shock, &
                  solution%rho_star_right, solution%right_head, solution%right_tail)
    end subroutine solve_riemann

    !> Primitive state of the solution at xi = (x - x0) / t, and the ratio of
    !> specific heats of the gas there.
    !>
    !> A point on a discontinuity takes the state on its left. In a vacuum the
    !> density and the pressure are 0 and the velocity is taken as xi, which
    !> joins continuously the velocities of the two rarefactions.
    pure subroutine sample_riemann(solution, xi, w, gamma)
        type(riemann_solution_t), intent(in) :: solution  !! wave structure
        real(wp), intent(in) :: xi                        !! similarity variable
        real(wp), intent(out) :: w(3)                     !! state [rho, u, p] at xi
        real(wp), intent(out) :: gamma                    !! gamma of the gas at xi

        associate (s => solution)
            if (s%vacuum) then
                if (xi <= s%left_head) then
                    w = s%left
                    gamma = s%gamma_left
                else if (xi < s%left_tail) then
                    w = fan_state(s%left, s%gamma_left, -1.0_wp, xi)
                    gamma = s%gamma_left
                else if (xi <= s%right_tail) then
                    w = [0.0_wp, xi, 0.0_wp]
                    gamma = merge(s%gamma_left, s%gamma_right, xi <= s%u_star)
                else if (xi < s%right_head) then
                    w = fan_state(s%right, s%gamma_right, 1.0_wp, xi)
                    gamma = s%gamma_right
                else
                    w = s%right
                    gamma = s%gamma_right
                end if
                return
            end if

            if (xi <= s%u_star) then
                gamma = s%gamma_left
                if (xi <= s%left_head) then
                    w = s%left
                else if (.not. s%left_shock .and. xi < s%left_tail) then
                    w = fan_state(s%left, s%gamma_left, -1.0_wp, xi)
                else
                    w = [s%rho_star_left, s%u_star, s%p_star]
                end if
            else
                gamma = s%gamma_right
                if (xi > s%right_head) then
                    w = s%right
                else if (.not. s%right_shock .and. xi > s%right_tail) then
                    w = fan_state(s%right, s%gamma_right, 1.0_wp, xi)
                else
                    w = [s%rho_star_right, s%u_star, s%p_star]
                end if
            end if
        end associate
    end subroutine sample_riemann

    !> Conservative state [rho, rho u, p / (gamma - 1) + rho u^2 / 2] of the
    !> solution at xi, with the gamma of the gas there.
    pure function sample_riemann_conservative(solution, xi) result(q)
        type(riemann_solution_t), intent(in) :: solution  !! wave structure
        real(wp), intent(in) :: xi                        !! similarity variable
        real(wp) :: q(3)                                  !! state [rho, m, E] at xi

        real(wp) :: w(3), gamma

        call sample_riemann(solution, xi, w, gamma)
        q = [w(1), w(1)*w(2), w(3)/(gamma - 1.0_wp) + 0.5_wp*w(1)*w(2)**2]
    end function sample_riemann_conservative

    !> Speeds of the fronts of the solution, in increasing order: head and tail
    !> of the left wave, contact discontinuity (with a vacuum: average of the
    !> speeds of its edges), tail and head of the right wave.
    pure function riemann_wave_speeds(solution) result(speeds)
        type(riemann_solution_t), intent(in) :: solution  !! wave structure
        real(wp) :: speeds(5)                             !! speeds of the fronts

        speeds = [solution%left_head, solution%left_tail, solution%u_star, &
                  solution%right_tail, solution%right_head]
    end function riemann_wave_speeds

    !> Value of the pressure function f_K at p and its derivative.
    pure subroutine pressure_function(p, w, gamma, f, df)
        real(wp), intent(in) :: p          !! pressure, p > 0
        real(wp), intent(in) :: w(3)       !! state [rho_K, u_K, p_K]
        real(wp), intent(in) :: gamma      !! gamma of the gas
        real(wp), intent(out) :: f         !! f_K(p)
        real(wp), intent(out) :: df        !! f_K'(p)

        real(wp) :: a, coefficient_a, coefficient_b, root

        a = sqrt(gamma*w(3)/w(1))
        if (p > w(3)) then
            coefficient_a = 2.0_wp/((gamma + 1.0_wp)*w(1))
            coefficient_b = (gamma - 1.0_wp)/(gamma + 1.0_wp)*w(3)
            root = sqrt(coefficient_a/(p + coefficient_b))
            f = (p - w(3))*root
            df = root*(1.0_wp - 0.5_wp*(p - w(3))/(p + coefficient_b))
        else
            f = 2.0_wp*a/(gamma - 1.0_wp)*((p/w(3))**((gamma - 1.0_wp)/(2.0_wp*gamma)) - 1.0_wp)
            df = (p/w(3))**(-(gamma + 1.0_wp)/(2.0_wp*gamma))/(w(1)*a)
        end if
    end subroutine pressure_function

    !> Initial guess of p* (Toro, section 9.5.1): the primitive-variable
    !> estimate when the data are close, the two-rarefaction estimate when it is
    !> below both pressures, the two-shock estimate otherwise.
    !>
    !> With gamma_L /= gamma_R the two-rarefaction estimate uses the mean of the
    !> exponents (gamma_K - 1) / (2 gamma_K); it reduces to Toro's when the gases
    !> are equal. Any positive guess converges; this one saves iterations.
    pure function initial_pressure(left, right, gamma_left, gamma_right) result(p)
        real(wp), intent(in) :: left(3)
        real(wp), intent(in) :: right(3)
        real(wp), intent(in) :: gamma_left
        real(wp), intent(in) :: gamma_right
        real(wp) :: p

        real(wp) :: a_left, a_right, p_pv, p_min, p_max, z, c_left, c_right, g_left, g_right

        a_left = sqrt(gamma_left*left(3)/left(1))
        a_right = sqrt(gamma_right*right(3)/right(1))
        p_pv = 0.5_wp*(left(3) + right(3)) - 0.125_wp*(right(2) - left(2))* &
               (left(1) + right(1))*(a_left + a_right)
        p_pv = max(0.0_wp, p_pv)
        p_min = min(left(3), right(3))
        p_max = max(left(3), right(3))

        if (p_max/p_min <= 2.0_wp .and. p_pv >= p_min .and. p_pv <= p_max) then
            p = p_pv
        else if (p_pv < p_min) then
            z = 0.25_wp*((gamma_left - 1.0_wp)/gamma_left + (gamma_right - 1.0_wp)/gamma_right)
            c_left = 2.0_wp*a_left/(gamma_left - 1.0_wp)
            c_right = 2.0_wp*a_right/(gamma_right - 1.0_wp)
            p = ((c_left + c_right - (right(2) - left(2)))/ &
                 (c_left/left(3)**z + c_right/right(3)**z))**(1.0_wp/z)
        else
            g_left = sqrt(2.0_wp/((gamma_left + 1.0_wp)*left(1))/ &
                          ((gamma_left - 1.0_wp)/(gamma_left + 1.0_wp)*left(3) + p_pv))
            g_right = sqrt(2.0_wp/((gamma_right + 1.0_wp)*right(1))/ &
                           ((gamma_right - 1.0_wp)/(gamma_right + 1.0_wp)*right(3) + p_pv))
            p = (g_left*left(3) + g_right*right(3) - (right(2) - left(2)))/(g_left + g_right)
        end if
        p = max(p, 1.0e-8_wp*p_min)
    end function initial_pressure

    !> Type, star density and speeds of the wave between the state `w` and the
    !> star region; `direction` is -1 for the left wave and +1 for the right.
    pure subroutine wave(p_star, u_star, w, gamma, direction, shock, rho_star, head, tail)
        real(wp), intent(in) :: p_star, u_star, w(3), gamma, direction
        logical, intent(out) :: shock
        real(wp), intent(out) :: rho_star, head, tail

        real(wp) :: a, ratio, g6

        a = sqrt(gamma*w(3)/w(1))
        ratio = p_star/w(3)
        g6 = (gamma - 1.0_wp)/(gamma + 1.0_wp)
        shock = p_star > w(3)
        if (shock) then
            rho_star = w(1)*(ratio + g6)/(g6*ratio + 1.0_wp)
            head = w(2) + direction*a*sqrt((gamma + 1.0_wp)/(2.0_wp*gamma)*ratio + &
                                           (gamma - 1.0_wp)/(2.0_wp*gamma))
            tail = head
        else
            rho_star = w(1)*ratio**(1.0_wp/gamma)
            head = w(2) + direction*a
            tail = u_star + direction*a*ratio**((gamma - 1.0_wp)/(2.0_wp*gamma))
        end if
    end subroutine wave

    !> State inside the rarefaction fan that joins `w` to the star region at
    !> xi; `direction` is -1 for the left fan and +1 for the right.
    pure function fan_state(w, gamma, direction, xi) result(w_fan)
        real(wp), intent(in) :: w(3), gamma, direction, xi
        real(wp) :: w_fan(3)

        real(wp) :: a, c

        a = sqrt(gamma*w(3)/w(1))
        c = 2.0_wp/(gamma + 1.0_wp) - direction*(gamma - 1.0_wp)/((gamma + 1.0_wp)*a)* &
            (w(2) - xi)
        c = max(c, 0.0_wp)
        w_fan(1) = w(1)*c**(2.0_wp/(gamma - 1.0_wp))
        w_fan(2) = 2.0_wp/(gamma + 1.0_wp)*(-direction*a + 0.5_wp*(gamma - 1.0_wp)*w(2) + xi)
        w_fan(3) = w(3)*c**(2.0_wp*gamma/(gamma - 1.0_wp))
    end function fan_state

end module sod1d_exact_riemann
