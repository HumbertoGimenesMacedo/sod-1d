!> The classic shock-tube relations (Anderson, Modern Compressible Flow, 3rd
!> ed., ch. 7), with the notation of the shock-tube literature: gas 4 is the
!> driver, initially at rest at the high pressure p4; gas 1 is the driven gas,
!> initially at rest at the low pressure p1; the incident shock moves into
!> gas 1 with the Mach number M_s = W / a1, where W is its speed.
!>
!> Across the incident shock, p2 / p1 = 1 + 2 gamma1 / (gamma1 + 1) (M_s^2 - 1)
!> and the gas is set in motion with u_p = 2 a1 / (gamma1 + 1) (M_s - 1/M_s);
!> the rarefaction brings the driver to the same velocity and to the pressure
!> p3 = p2. Together,
!>
!>     p4 / p1 = (p2 / p1) [1 - (gamma4 - 1) / (gamma1 + 1) (a1 / a4)
!>                            (M_s - 1/M_s)]^(-2 gamma4 / (gamma4 - 1)),
!>
!> an increasing function of M_s that tends to infinity as M_s approaches the
!> largest Mach number a given pair of gases can produce. A light driver (large
!> a4 / a1, such as helium for air) gives stronger shocks for the same p4 / p1.
!>
!> When the incident shock reflects at the closed end of gas 1, the reflected
!> shock leaves that gas at rest; its Mach number M_r, relative to the gas
!> ahead of it, satisfies
!>
!>     M_r / (M_r^2 - 1) = M_s / (M_s^2 - 1)
!>                         sqrt(1 + 2 (gamma1 - 1) / (gamma1 + 1)^2
!>                              (M_s^2 - 1) (gamma1 + 1 / M_s^2)).
module sod1d_shock_tube_relation
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_positive_inf
    use sod1d_kinds, only: wp
    implicit none(type, external)
    private

    public :: diaphragm_pressure_ratio, shock_mach_number, maximum_shock_mach_number
    public :: reflected_shock_mach_number, reflected_pressure_ratio

    !> Outcomes of `shock_mach_number`.
    integer, parameter, public :: relation_solved = 0, relation_ratio_below_one = 1, &
                                  relation_not_converged = 2

    !> Tolerance and largest number of iterations of `shock_mach_number`.
    real(wp), parameter :: tolerance = 1.0e-14_wp
    integer, parameter :: max_iterations = 200

contains

    !> Diaphragm pressure ratio p4 / p1 that produces an incident shock of Mach
    !> number `mach`; infinite at and above the largest Mach number.
    pure function diaphragm_pressure_ratio(mach, gamma1, gamma4, a1_over_a4) result(ratio)
        real(wp), intent(in) :: mach          !! shock Mach number M_s >= 1
        real(wp), intent(in) :: gamma1        !! gamma of the driven gas
        real(wp), intent(in) :: gamma4        !! gamma of the driver gas
        real(wp), intent(in) :: a1_over_a4    !! ratio of the speeds of sound a1 / a4
        real(wp) :: ratio                     !! p4 / p1

        real(wp) :: bracket

        bracket = 1.0_wp - (gamma4 - 1.0_wp)/(gamma1 + 1.0_wp)*a1_over_a4*(mach - 1.0_wp/mach)
        if (bracket <= 0.0_wp) then
            ratio = ieee_value(1.0_wp, ieee_positive_inf)
        else
            ratio = (1.0_wp + 2.0_wp*gamma1/(gamma1 + 1.0_wp)*(mach**2 - 1.0_wp))* &
                    bracket**(-2.0_wp*gamma4/(gamma4 - 1.0_wp))
        end if
    end function diaphragm_pressure_ratio

    !> Largest shock Mach number of a pair of gases, the limit of M_s as
    !> p4 / p1 tends to infinity: the root greater than 1 of
    !> M - 1/M = (gamma1 + 1) / (gamma4 - 1) (a4 / a1).
    pure function maximum_shock_mach_number(gamma1, gamma4, a1_over_a4) result(mach)
        real(wp), intent(in) :: gamma1        !! gamma of the driven gas
        real(wp), intent(in) :: gamma4        !! gamma of the driver gas
        real(wp), intent(in) :: a1_over_a4    !! ratio of the speeds of sound a1 / a4
        real(wp) :: mach                      !! largest M_s

        real(wp) :: c

        c = (gamma1 + 1.0_wp)/((gamma4 - 1.0_wp)*a1_over_a4)
        mach = 0.5_wp*(c + sqrt(c**2 + 4.0_wp))
    end function maximum_shock_mach_number

    !> Shock Mach number produced by the diaphragm pressure ratio p4 / p1 >= 1:
    !> the inverse of `diaphragm_pressure_ratio`, by Newton's method on its
    !> logarithm, kept inside the bracket [1, maximum Mach number) by bisection.
    pure subroutine shock_mach_number(ratio, gamma1, gamma4, a1_over_a4, mach, status)
        real(wp), intent(in) :: ratio         !! p4 / p1
        real(wp), intent(in) :: gamma1        !! gamma of the driven gas
        real(wp), intent(in) :: gamma4        !! gamma of the driver gas
        real(wp), intent(in) :: a1_over_a4    !! ratio of the speeds of sound a1 / a4
        real(wp), intent(out) :: mach         !! shock Mach number M_s
        integer, intent(out) :: status        !! relation_solved or a failure

        real(wp) :: low, high, residual, derivative, next, p21, bracket
        integer :: iteration

        mach = 1.0_wp
        if (ratio < 1.0_wp) then
            status = relation_ratio_below_one
            return
        end if
        status = relation_not_converged
        low = 1.0_wp
        high = maximum_shock_mach_number(gamma1, gamma4, a1_over_a4)
        mach = min(1.0_wp + 0.5_wp*log(ratio), 0.5_wp*(low + high))

        do iteration = 1, max_iterations
            p21 = 1.0_wp + 2.0_wp*gamma1/(gamma1 + 1.0_wp)*(mach**2 - 1.0_wp)
            bracket = 1.0_wp - (gamma4 - 1.0_wp)/(gamma1 + 1.0_wp)*a1_over_a4* &
                      (mach - 1.0_wp/mach)
            residual = log(p21) - 2.0_wp*gamma4/(gamma4 - 1.0_wp)*log(bracket) - log(ratio)
            if (residual > 0.0_wp) then
                high = mach
            else
                low = mach
            end if
            derivative = 4.0_wp*gamma1*mach/((gamma1 + 1.0_wp)*p21) + &
                         2.0_wp*gamma4*a1_over_a4*(1.0_wp + 1.0_wp/mach**2)/ &
                         ((gamma1 + 1.0_wp)*bracket)
            next = mach - residual/derivative
            if (next < low .or. next > high) next = 0.5_wp*(low + high)
            if (abs(next - mach) <= tolerance*mach) then
                mach = next
                status = relation_solved
                return
            end if
            mach = next
        end do
    end subroutine shock_mach_number

    !> Mach number of the shock reflected at a closed end, relative to the gas
    !> ahead of it, for an incident shock of Mach number M_s > 1 in a gas of
    !> ratio of specific heats gamma.
    pure function reflected_shock_mach_number(mach, gamma) result(reflected)
        real(wp), intent(in) :: mach      !! incident shock Mach number M_s > 1
        real(wp), intent(in) :: gamma     !! ratio of specific heats of the gas
        real(wp) :: reflected             !! reflected shock Mach number M_r

        real(wp) :: c

        ! M_r / (M_r^2 - 1) = c, solved for M_r > 1.
        c = mach/(mach**2 - 1.0_wp)*sqrt(1.0_wp + 2.0_wp*(gamma - 1.0_wp)/(gamma + 1.0_wp)**2 &
                                         *(mach**2 - 1.0_wp)*(gamma + 1.0_wp/mach**2))
        reflected = 0.5_wp*(1.0_wp/c + sqrt(1.0_wp/c**2 + 4.0_wp))
    end function reflected_shock_mach_number

    !> Pressure ratio p5 / p2 across a shock reflected at a closed end, for an
    !> incident shock of pressure ratio p2 / p1 moving into gas at rest:
    !> ((3 gamma - 1) p2/p1 - (gamma - 1)) / ((gamma - 1) p2/p1 + gamma + 1).
    pure function reflected_pressure_ratio(p2_over_p1, gamma) result(ratio)
        real(wp), intent(in) :: p2_over_p1    !! pressure ratio of the incident shock
        real(wp), intent(in) :: gamma         !! ratio of specific heats of the gas
        real(wp) :: ratio                     !! p5 / p2

        ratio = ((3.0_wp*gamma - 1.0_wp)*p2_over_p1 - (gamma - 1.0_wp))/ &
                ((gamma - 1.0_wp)*p2_over_p1 + gamma + 1.0_wp)
    end function reflected_pressure_ratio

end module sod1d_shock_tube_relation
