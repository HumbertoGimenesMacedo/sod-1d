!> Smooth versions of the absolute value, of the maximum and of the minimum.
!>
!> For a smoothing parameter `eps` > 0,
!>
!>     |z|_eps       = sqrt(z^2 + eps^2),
!>     max_eps(a, b) = (a + b + |a - b|_eps) / 2,
!>     min_eps(a, b) = (a + b - |a - b|_eps) / 2,
!>
!> are infinitely differentiable and satisfy
!>
!>     |z| <= |z|_eps <= |z| + eps,
!>     max(a, b) <= max_eps(a, b) <= max(a, b) + eps / 2,
!>     min(a, b) - eps / 2 <= min_eps(a, b) <= min(a, b).
!>
!> With `eps` = 0 they are the exact operations, which are not differentiable
!> where z = 0 or a = b; there the derivatives returned by this module use the
!> convention sign(0) = 0.
!>
!> These operations replace the non-differentiable ones of the schemes in the
!> differentiable mode of the solver (see ROADMAP.md).
module sod1d_smooth_ops
    use sod1d_kinds, only: wp
    implicit none(type, external)
    private

    public :: smooth_abs, smooth_abs_derivative
    public :: smooth_max, smooth_max_partials
    public :: smooth_min, smooth_min_partials

contains

    !> Smooth absolute value |z|_eps = sqrt(z^2 + eps^2).
    !>
    !> Computed with `hypot`, which avoids overflow and underflow and returns
    !> |z| exactly when `eps` = 0.
    elemental function smooth_abs(z, eps) result(r)
        real(wp), intent(in) :: z    !! argument
        real(wp), intent(in) :: eps  !! smoothing parameter, eps >= 0
        real(wp) :: r                !! |z|_eps

        r = hypot(z, eps)
    end function smooth_abs

    !> Derivative of |z|_eps with respect to z, z / |z|_eps.
    !>
    !> For `eps` = 0 it is sign(z), with the value 0 at z = 0.
    elemental function smooth_abs_derivative(z, eps) result(d)
        real(wp), intent(in) :: z    !! argument
        real(wp), intent(in) :: eps  !! smoothing parameter, eps >= 0
        real(wp) :: d                !! d|z|_eps / dz

        if (eps > 0.0_wp) then
            d = z/hypot(z, eps)
        else if (z > 0.0_wp) then
            d = 1.0_wp
        else if (z < 0.0_wp) then
            d = -1.0_wp
        else
            d = 0.0_wp
        end if
    end function smooth_abs_derivative

    !> Smooth maximum max_eps(a, b) = (a + b + |a - b|_eps) / 2.
    elemental function smooth_max(a, b, eps) result(r)
        real(wp), intent(in) :: a    !! first argument
        real(wp), intent(in) :: b    !! second argument
        real(wp), intent(in) :: eps  !! smoothing parameter, eps >= 0
        real(wp) :: r                !! max_eps(a, b)

        r = 0.5_wp*(a + b + smooth_abs(a - b, eps))
    end function smooth_max

    !> Partial derivatives of max_eps(a, b) with respect to a and b.
    !>
    !> With s = d|z|_eps / dz at z = a - b, they are (1 + s) / 2 and (1 - s) / 2.
    elemental subroutine smooth_max_partials(a, b, eps, d_da, d_db)
        real(wp), intent(in) :: a      !! first argument
        real(wp), intent(in) :: b      !! second argument
        real(wp), intent(in) :: eps    !! smoothing parameter, eps >= 0
        real(wp), intent(out) :: d_da  !! d max_eps(a, b) / da
        real(wp), intent(out) :: d_db  !! d max_eps(a, b) / db

        real(wp) :: s

        s = smooth_abs_derivative(a - b, eps)
        d_da = 0.5_wp*(1.0_wp + s)
        d_db = 0.5_wp*(1.0_wp - s)
    end subroutine smooth_max_partials

    !> Smooth minimum min_eps(a, b) = (a + b - |a - b|_eps) / 2.
    elemental function smooth_min(a, b, eps) result(r)
        real(wp), intent(in) :: a    !! first argument
        real(wp), intent(in) :: b    !! second argument
        real(wp), intent(in) :: eps  !! smoothing parameter, eps >= 0
        real(wp) :: r                !! min_eps(a, b)

        r = 0.5_wp*(a + b - smooth_abs(a - b, eps))
    end function smooth_min

    !> Partial derivatives of min_eps(a, b) with respect to a and b.
    !>
    !> With s = d|z|_eps / dz at z = a - b, they are (1 - s) / 2 and (1 + s) / 2.
    elemental subroutine smooth_min_partials(a, b, eps, d_da, d_db)
        real(wp), intent(in) :: a      !! first argument
        real(wp), intent(in) :: b      !! second argument
        real(wp), intent(in) :: eps    !! smoothing parameter, eps >= 0
        real(wp), intent(out) :: d_da  !! d min_eps(a, b) / da
        real(wp), intent(out) :: d_db  !! d min_eps(a, b) / db

        real(wp) :: s

        s = smooth_abs_derivative(a - b, eps)
        d_da = 0.5_wp*(1.0_wp - s)
        d_db = 0.5_wp*(1.0_wp + s)
    end subroutine smooth_min_partials

end module sod1d_smooth_ops
