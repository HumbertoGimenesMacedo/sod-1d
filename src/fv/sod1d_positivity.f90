!> Positivity-preserving limiter of the reconstruction (Perthame and Shu,
!> Numer. Math. 73, 1996; Zhang and Shu, J. Comput. Phys. 229, 2010).
!>
!> A cell of average q_bar gives the states q_L and q_R to its left and right
!> faces. The limiter moves them toward the average,
!>
!>     q_L <- q_bar + theta (q_L - q_bar),   q_R <- q_bar + theta (q_R - q_bar),
!>
!> with theta in [0, 1] chosen so that their density and pressure are at least
!> eps_rho = min(1e-13, rho_bar) and eps_p = min(1e-13, p_bar), in two steps:
!>
!> 1. The density is linear along the segment from q_bar to a face state of
!>    density rho_f, so theta_rho = min(1, r_L, r_R) with
!>    r = (rho_bar - eps_rho) / (rho_bar - rho_f) bounds it below by eps_rho.
!> 2. With rho > 0 the pressure is a concave function of q, so along a segment
!>    it lies above its chord; after step 1, theta_p = min(1, r_L, r_R) with
!>    r = (p_bar - eps_p) / (p_bar - p_f) bounds it below by eps_p.
!>
!> The slope of the cell is so scaled by theta_rho theta_p, and with a linear
!> reconstruction of the conservative variables the cell average stays the
!> mean of the two face states. A face that already satisfies a bound has
!> r >= 1; when both do, theta = 1 and the states are left alone, bit for
!> bit: the limiter acts only near vacuum. In the
!> differentiable mode the minima are smooth minima, which never exceed the
!> minima, so the limiting is never weaker.
module sod1d_positivity
    use sod1d_kinds, only: wp
    use sod1d_eos_ideal_gas, only: pressure
    use sod1d_smooth_ops, only: smooth_min
    implicit none(type, external)
    private

    !> Lower bound of the density and of the pressure at the faces
    !> (dimensionless), or the value of the cell average if smaller.
    real(wp), parameter, public :: positivity_threshold = 1.0e-13_wp

    public :: limit_positivity

contains

    !> Moves the face states of a cell toward its average so that their
    !> density and pressure stay above the thresholds; the average must have
    !> positive density and pressure.
    pure subroutine limit_positivity(q_mean, gamma, smoothing, q_left, q_right)
        real(wp), intent(in) :: q_mean(3)        !! cell average
        real(wp), intent(in) :: gamma            !! ratio of specific heats
        real(wp), intent(in) :: smoothing        !! eps of the smooth minimum; 0: exact
        real(wp), intent(inout) :: q_left(3)     !! state at the left face of the cell
        real(wp), intent(inout) :: q_right(3)    !! state at the right face of the cell

        real(wp) :: bound, theta, p_mean

        ! With theta = 1 the face states are kept as they are, bit for bit.
        bound = min(positivity_threshold, q_mean(1))
        theta = scaling(q_mean(1) - bound, q_mean(1) - q_left(1), q_mean(1) - q_right(1), &
                        smoothing)
        if (theta < 1.0_wp) then
            q_left = q_mean + theta*(q_left - q_mean)
            q_right = q_mean + theta*(q_right - q_mean)
        end if

        p_mean = pressure(q_mean, gamma)
        bound = min(positivity_threshold, p_mean)
        theta = scaling(p_mean - bound, p_mean - pressure(q_left, gamma), &
                        p_mean - pressure(q_right, gamma), smoothing)
        if (theta < 1.0_wp) then
            q_left = q_mean + theta*(q_left - q_mean)
            q_right = q_mean + theta*(q_right - q_mean)
        end if
    end subroutine limit_positivity

    !> theta = min(1, room / drop_L, room / drop_R): the fraction of the drops
    !> of a variable from the average to the faces that keeps it above the
    !> bound, with `room` = average - bound >= 0. The ratios are capped at 2:
    !> a face with a ratio of 1 or more needs no limiting, and the cap keeps
    !> the smooth minimum free of the cancellation that huge ratios (a drop
    !> near zero, or a face above the average) would cause; theta is then
    !> 1 - O(eps^2) where no face needs limiting.
    pure function scaling(room, drop_left, drop_right, smoothing) result(theta)
        real(wp), intent(in) :: room, drop_left, drop_right, smoothing
        real(wp) :: theta

        real(wp), parameter :: cap = 2.0_wp
        real(wp) :: ratio_left, ratio_right, floor

        floor = max(room/cap, tiny(1.0_wp))
        ratio_left = room/max(drop_left, floor)
        ratio_right = room/max(drop_right, floor)
        if (smoothing > 0.0_wp) then
            theta = smooth_min(1.0_wp, smooth_min(ratio_left, ratio_right, smoothing), smoothing)
            theta = max(theta, 0.0_wp)
        else
            theta = min(1.0_wp, ratio_left, ratio_right)
        end if
    end function scaling

end module sod1d_positivity
