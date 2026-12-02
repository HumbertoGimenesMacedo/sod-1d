!> Numerical fluxes of the single-gas model.
!>
!> The Rusanov (local Lax-Friedrichs) flux is
!>
!>     F(q_L, q_R) = (F(q_L) + F(q_R)) / 2 - s (q_R - q_L) / 2,
!>     s = max(|u_L| + a_L, |u_R| + a_R).
!>
!> It is consistent, F(q, q) = F(q), and with forward Euler it keeps density
!> and pressure positive for CFL numbers up to 1. With a smoothing parameter
!> eps > 0 the maximum and the absolute values are replaced by their smooth
!> versions (`sod1d_smooth_ops`), which are not smaller, so the flux is
!> infinitely differentiable and at least as dissipative; with eps = 0 it is
!> the exact Rusanov flux. More fluxes come in phase 6 of ROADMAP.md.
module sod1d_numerical_flux
    use sod1d_kinds, only: wp
    use sod1d_smooth_ops, only: smooth_abs, smooth_max
    use sod1d_eos_ideal_gas, only: pressure, sound_speed
    use sod1d_euler_physics, only: euler_flux
    implicit none(type, external)
    private

    public :: rusanov_flux

contains

    !> Rusanov flux between the conservative states q_L and q_R.
    pure function rusanov_flux(q_left, q_right, gamma, smoothing) result(f)
        real(wp), intent(in) :: q_left(3)       !! state on the left of the face
        real(wp), intent(in) :: q_right(3)      !! state on the right of the face
        real(wp), intent(in) :: gamma           !! ratio of specific heats
        real(wp), intent(in) :: smoothing       !! eps >= 0 of the smooth operations
        real(wp) :: f(3)                        !! numerical flux

        real(wp) :: speed

        speed = smooth_max(smooth_abs(q_left(2)/q_left(1), smoothing) + &
                           sound_speed(q_left(1), pressure(q_left, gamma), gamma), &
                           smooth_abs(q_right(2)/q_right(1), smoothing) + &
                           sound_speed(q_right(1), pressure(q_right, gamma), gamma), smoothing)
        f = 0.5_wp*(euler_flux(q_left, gamma) + euler_flux(q_right, gamma)) - &
            0.5_wp*speed*(q_right - q_left)
    end function rusanov_flux

end module sod1d_numerical_flux
