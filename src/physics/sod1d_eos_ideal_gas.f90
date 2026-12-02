!> Ideal-gas equation of state of the single-gas model.
!>
!> The conservative variables are q = [rho, m, E]^T, with density rho,
!> momentum m = rho u and total energy per unit volume E; the primitive
!> variables are w = [rho, u, p]^T, with velocity u and pressure p. For an
!> ideal gas with ratio of specific heats gamma,
!>
!>     p = (gamma - 1) (E - m^2 / (2 rho)),
!>
!> the speed of sound is a = sqrt(gamma p / rho) and the total enthalpy is
!> H = (E + p) / rho = a^2 / (gamma - 1) + u^2 / 2.
!>
!> Every procedure assumes an admissible state, rho > 0 and p > 0 (p >= 0 for
!> the conversions), and gamma > 1; the input validation and the positivity
!> checks of the solver guarantee it, so the procedures do not test it.
module sod1d_eos_ideal_gas
    use sod1d_kinds, only: wp
    implicit none(type, external)
    private

    public :: pressure
    public :: primitive_from_conservative, conservative_from_primitive
    public :: primitive_jacobian, conservative_jacobian
    public :: sound_speed, total_enthalpy

contains

    !> Pressure p = (gamma - 1) (E - m^2 / (2 rho)) of a conservative state.
    pure function pressure(q, gamma) result(p)
        real(wp), intent(in) :: q(3)   !! conservative state [rho, m, E]
        real(wp), intent(in) :: gamma  !! ratio of specific heats
        real(wp) :: p                  !! pressure

        p = (gamma - 1.0_wp)*(q(3) - 0.5_wp*q(2)**2/q(1))
    end function pressure

    !> Primitive state w = [rho, u, p] of a conservative state q = [rho, m, E].
    pure function primitive_from_conservative(q, gamma) result(w)
        real(wp), intent(in) :: q(3)   !! conservative state [rho, m, E]
        real(wp), intent(in) :: gamma  !! ratio of specific heats
        real(wp) :: w(3)               !! primitive state [rho, u, p]

        w(1) = q(1)
        w(2) = q(2)/q(1)
        w(3) = pressure(q, gamma)
    end function primitive_from_conservative

    !> Conservative state q = [rho, rho u, p / (gamma - 1) + rho u^2 / 2] of a
    !> primitive state w = [rho, u, p].
    pure function conservative_from_primitive(w, gamma) result(q)
        real(wp), intent(in) :: w(3)   !! primitive state [rho, u, p]
        real(wp), intent(in) :: gamma  !! ratio of specific heats
        real(wp) :: q(3)               !! conservative state [rho, m, E]

        q(1) = w(1)
        q(2) = w(1)*w(2)
        q(3) = w(3)/(gamma - 1.0_wp) + 0.5_wp*w(1)*w(2)**2
    end function conservative_from_primitive

    !> Jacobian of the primitive variables with respect to the conservative ones,
    !> evaluated at q:
    !>
    !>     dw/dq = [ 1                   0               0         ]
    !>             [ -u / rho            1 / rho         0         ]
    !>             [ (gamma-1) u^2 / 2   -(gamma-1) u    gamma - 1 ]
    !>
    !> Entry (i, j) is the derivative of w(i) with respect to q(j).
    pure function primitive_jacobian(q, gamma) result(dw_dq)
        real(wp), intent(in) :: q(3)   !! conservative state [rho, m, E]
        real(wp), intent(in) :: gamma  !! ratio of specific heats
        real(wp) :: dw_dq(3, 3)        !! dw/dq at q

        real(wp) :: rho, u, gm1

        rho = q(1)
        u = q(2)/q(1)
        gm1 = gamma - 1.0_wp

        dw_dq(1, :) = [1.0_wp, 0.0_wp, 0.0_wp]
        dw_dq(2, :) = [-u/rho, 1.0_wp/rho, 0.0_wp]
        dw_dq(3, :) = [0.5_wp*gm1*u**2, -gm1*u, gm1]
    end function primitive_jacobian

    !> Jacobian of the conservative variables with respect to the primitive ones,
    !> evaluated at w:
    !>
    !>     dq/dw = [ 1          0        0               ]
    !>             [ u          rho      0               ]
    !>             [ u^2 / 2    rho u    1 / (gamma - 1) ]
    !>
    !> Entry (i, j) is the derivative of q(i) with respect to w(j); it is the
    !> inverse of `primitive_jacobian` at the same state.
    pure function conservative_jacobian(w, gamma) result(dq_dw)
        real(wp), intent(in) :: w(3)   !! primitive state [rho, u, p]
        real(wp), intent(in) :: gamma  !! ratio of specific heats
        real(wp) :: dq_dw(3, 3)        !! dq/dw at w

        real(wp) :: rho, u

        rho = w(1)
        u = w(2)

        dq_dw(1, :) = [1.0_wp, 0.0_wp, 0.0_wp]
        dq_dw(2, :) = [u, rho, 0.0_wp]
        dq_dw(3, :) = [0.5_wp*u**2, rho*u, 1.0_wp/(gamma - 1.0_wp)]
    end function conservative_jacobian

    !> Speed of sound a = sqrt(gamma p / rho).
    elemental function sound_speed(rho, p, gamma) result(a)
        real(wp), intent(in) :: rho    !! density, rho > 0
        real(wp), intent(in) :: p      !! pressure, p >= 0
        real(wp), intent(in) :: gamma  !! ratio of specific heats
        real(wp) :: a                  !! speed of sound

        a = sqrt(gamma*p/rho)
    end function sound_speed

    !> Total enthalpy H = gamma p / ((gamma - 1) rho) + u^2 / 2, equal to
    !> (E + p) / rho.
    elemental function total_enthalpy(rho, u, p, gamma) result(h)
        real(wp), intent(in) :: rho    !! density, rho > 0
        real(wp), intent(in) :: u      !! velocity
        real(wp), intent(in) :: p      !! pressure
        real(wp), intent(in) :: gamma  !! ratio of specific heats
        real(wp) :: h                  !! total enthalpy

        h = gamma*p/((gamma - 1.0_wp)*rho) + 0.5_wp*u**2
    end function total_enthalpy

end module sod1d_eos_ideal_gas
