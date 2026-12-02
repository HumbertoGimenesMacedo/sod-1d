!> Flux and eigensystem of the one-dimensional Euler equations for one ideal
!> gas.
!>
!> With q = [rho, m, E]^T, u = m / rho, p from `sod1d_eos_ideal_gas`, speed of
!> sound a and total enthalpy H = (E + p) / rho, the flux is
!>
!>     F(q) = [ m, m u + p, u (E + p) ]^T
!>
!> and its Jacobian A(q) = dF/dq has the eigenvalues u - a, u, u + a. The
!> right eigenvectors are the columns of R(q) and the left eigenvectors the
!> rows of L(q) = R(q)^(-1), so that A(q) R(q) = R(q) Lambda(q) and
!> L(q) R(q) = I, with Lambda(q) = diag(u - a, u, u + a).
!>
!> The procedures assume an admissible state, rho > 0 and p > 0, and
!> gamma > 1.
module sod1d_euler_physics
    use sod1d_kinds, only: wp
    use sod1d_eos_ideal_gas, only: pressure, sound_speed, total_enthalpy
    implicit none(type, external)
    private

    public :: euler_flux, euler_flux_jacobian
    public :: euler_eigenvalues
    public :: euler_right_eigenvectors, euler_left_eigenvectors

contains

    !> Physical flux F(q) = [m, m u + p, u (E + p)].
    pure function euler_flux(q, gamma) result(f)
        real(wp), intent(in) :: q(3)   !! conservative state [rho, m, E]
        real(wp), intent(in) :: gamma  !! ratio of specific heats
        real(wp) :: f(3)               !! flux F(q)

        real(wp) :: u, p

        u = q(2)/q(1)
        p = pressure(q, gamma)

        f(1) = q(2)
        f(2) = q(2)*u + p
        f(3) = u*(q(3) + p)
    end function euler_flux

    !> Jacobian A(q) = dF/dq of the flux:
    !>
    !>     A = [ 0                         1                     0         ]
    !>         [ (gamma-3) u^2 / 2         (3-gamma) u           gamma - 1 ]
    !>         [ u ((gamma-1) u^2 / 2 - H) H - (gamma-1) u^2     gamma u   ]
    !>
    !> Entry (i, j) is the derivative of F(i) with respect to q(j).
    pure function euler_flux_jacobian(q, gamma) result(a_mat)
        real(wp), intent(in) :: q(3)   !! conservative state [rho, m, E]
        real(wp), intent(in) :: gamma  !! ratio of specific heats
        real(wp) :: a_mat(3, 3)        !! dF/dq at q

        real(wp) :: u, h, gm1

        u = q(2)/q(1)
        h = (q(3) + pressure(q, gamma))/q(1)
        gm1 = gamma - 1.0_wp

        a_mat(1, :) = [0.0_wp, 1.0_wp, 0.0_wp]
        a_mat(2, :) = [0.5_wp*(gamma - 3.0_wp)*u**2, (3.0_wp - gamma)*u, gm1]
        a_mat(3, :) = [u*(0.5_wp*gm1*u**2 - h), h - gm1*u**2, gamma*u]
    end function euler_flux_jacobian

    !> Eigenvalues of A(q), in increasing order: [u - a, u, u + a].
    pure function euler_eigenvalues(q, gamma) result(lambda)
        real(wp), intent(in) :: q(3)   !! conservative state [rho, m, E]
        real(wp), intent(in) :: gamma  !! ratio of specific heats
        real(wp) :: lambda(3)          !! eigenvalues

        real(wp) :: u, a

        u = q(2)/q(1)
        a = sound_speed(q(1), pressure(q, gamma), gamma)

        lambda = [u - a, u, u + a]
    end function euler_eigenvalues

    !> Right eigenvectors of A(q), as the columns of
    !>
    !>     R = [ 1          1         1        ]
    !>         [ u - a      u         u + a    ]
    !>         [ H - u a    u^2 / 2   H + u a  ]
    !>
    !> in the order of `euler_eigenvalues`.
    pure function euler_right_eigenvectors(q, gamma) result(r)
        real(wp), intent(in) :: q(3)   !! conservative state [rho, m, E]
        real(wp), intent(in) :: gamma  !! ratio of specific heats
        real(wp) :: r(3, 3)            !! right eigenvectors (columns)

        real(wp) :: rho, u, p, a, h

        rho = q(1)
        u = q(2)/rho
        p = pressure(q, gamma)
        a = sound_speed(rho, p, gamma)
        h = total_enthalpy(rho, u, p, gamma)

        r(:, 1) = [1.0_wp, u - a, h - u*a]
        r(:, 2) = [1.0_wp, u, 0.5_wp*u**2]
        r(:, 3) = [1.0_wp, u + a, h + u*a]
    end function euler_right_eigenvectors

    !> Left eigenvectors of A(q), as the rows of L = R^(-1). With
    !> b1 = (gamma - 1) / a^2 and b2 = b1 u^2 / 2,
    !>
    !>     L = [ (b2 + u/a) / 2    -(b1 u + 1/a) / 2    b1 / 2 ]
    !>         [ 1 - b2            b1 u                 -b1    ]
    !>         [ (b2 - u/a) / 2    -(b1 u - 1/a) / 2    b1 / 2 ]
    !>
    !> in the order of `euler_eigenvalues`.
    pure function euler_left_eigenvectors(q, gamma) result(l)
        real(wp), intent(in) :: q(3)   !! conservative state [rho, m, E]
        real(wp), intent(in) :: gamma  !! ratio of specific heats
        real(wp) :: l(3, 3)            !! left eigenvectors (rows)

        real(wp) :: rho, u, a, b1, b2

        rho = q(1)
        u = q(2)/rho
        a = sound_speed(rho, pressure(q, gamma), gamma)
        b1 = (gamma - 1.0_wp)/a**2
        b2 = 0.5_wp*b1*u**2

        l(1, :) = 0.5_wp*[b2 + u/a, -(b1*u + 1.0_wp/a), b1]
        l(2, :) = [1.0_wp - b2, b1*u, -b1]
        l(3, :) = 0.5_wp*[b2 - u/a, -(b1*u - 1.0_wp/a), b1]
    end function euler_left_eigenvectors

end module sod1d_euler_physics
