!> Slope limiters of the MUSCL reconstruction.
!>
!> A limiter maps the one-sided slopes of a variable in a cell,
!>
!>     a = (w_j - w_(j-1)) / h_(j-1/2),   b = (w_(j+1) - w_j) / h_(j+1/2),
!>
!> with h the distances between the centres of the cells, to the slope of the
!> reconstruction in the cell. Every limiter is symmetric in a and b and
!> returns a when a = b, so that linear data are reconstructed exactly.
!>
!> | limiter    | slope                                                   | smooth |
!> |------------|---------------------------------------------------------|--------|
!> | van Albada | (a (b^2 + e^2) + b (a^2 + e^2)) / (a^2 + b^2 + 2 e^2)   | yes    |
!> | minmod     | minmod(a, b)                                            | no     |
!> | MC         | minmod(2 a, (a + b) / 2, 2 b)                           | no     |
!> | superbee   | maxmod(minmod(2 a, b), minmod(a, 2 b))                  | no     |
!> | van Leer   | (a |b| + |a| b) / (|a| + |b|)                           | no     |
!>
!> minmod returns the argument of least magnitude if all have the same sign
!> and zero otherwise; maxmod the one of largest magnitude. The four classic
!> limiters lie in the region of Sweby (SIAM J. Numer. Anal. 21, 1984), vanish
!> at extrema, where a b <= 0, and make the scheme for a scalar law
!> total-variation diminishing under the CFL number 1/2. The limiter of van
!> Albada, van Leer and Roberts (Astron. Astrophys. 108, 1982) is smooth: it is
!> the limiter of the differentiable mode. Written for differences of w, its
!> parameter is e^2 = dx^3 W^2 for a variable of scale W in a cell of width dx
!> (dimensionless, the domain of length 1); for the slopes used here that is
!> e^2 = dx W^2, and the reconstruction gives each variable its scale. The
!> slope is then homogeneous of degree 1 in (a, b, W): the limiter does not
!> depend on the units, or the size, of the variable. Where both slopes are
!> small next to e, as at a smooth extremum, where they are O(dx), it gives
!> nearly their mean instead of clipping it, which keeps the second order
!> there; it also gives a small slope at an extremum, of magnitude at most
!> |a + b| / 2, so it is not strictly total-variation diminishing.
module sod1d_limiters
    use sod1d_kinds, only: wp
    implicit none(type, external)
    private

    integer, parameter, public :: limiter_van_albada = 1  !! smooth, the default
    integer, parameter, public :: limiter_minmod = 2
    integer, parameter, public :: limiter_mc = 3          !! monotonized central
    integer, parameter, public :: limiter_superbee = 4
    integer, parameter, public :: limiter_van_leer = 5

    public :: limiter_kind, limiter_is_smooth, limited_slope

contains

    !> The limiter of a name of the input, or 0 if the name is unknown.
    pure function limiter_kind(name) result(kind)
        character(len=*), intent(in) :: name   !! "van_albada", "minmod", "mc", ...
        integer :: kind

        select case (name)
        case ("van_albada")
            kind = limiter_van_albada
        case ("minmod")
            kind = limiter_minmod
        case ("mc")
            kind = limiter_mc
        case ("superbee")
            kind = limiter_superbee
        case ("van_leer")
            kind = limiter_van_leer
        case default
            kind = 0
        end select
    end function limiter_kind

    !> Whether a limiter is a differentiable function of the two slopes.
    pure function limiter_is_smooth(kind) result(smooth)
        integer, intent(in) :: kind   !! limiter_* constant
        logical :: smooth

        smooth = kind == limiter_van_albada
    end function limiter_is_smooth

    !> Limited slope from the one-sided slopes a and b; `e2` is the parameter
    !> e^2 of the van Albada limiter, unused by the others.
    elemental function limited_slope(a, b, kind, e2) result(slope)
        real(wp), intent(in) :: a       !! slope from the cell on the left
        real(wp), intent(in) :: b       !! slope to the cell on the right
        integer, intent(in) :: kind     !! limiter_* constant
        real(wp), intent(in) :: e2      !! e^2 of the van Albada limiter, >= 0
        real(wp) :: slope

        real(wp) :: denominator

        select case (kind)
        case (limiter_van_albada)
            denominator = a*a + b*b + 2.0_wp*e2
            if (denominator > 0.0_wp) then
                slope = (a*(b*b + e2) + b*(a*a + e2))/denominator
            else
                slope = 0.0_wp
            end if
        case (limiter_minmod)
            slope = minmod(a, b)
        case (limiter_mc)
            slope = minmod(2.0_wp*minmod(a, b), 0.5_wp*(a + b))
        case (limiter_superbee)
            slope = maxmod(minmod(2.0_wp*a, b), minmod(a, 2.0_wp*b))
        case (limiter_van_leer)
            if (a*b > 0.0_wp) then
                slope = 2.0_wp*a*b/(a + b)
            else
                slope = 0.0_wp
            end if
        case default
            slope = 0.0_wp
        end select
    end function limited_slope

    !> The argument of least magnitude if both have the same sign, else zero.
    elemental function minmod(x, y) result(m)
        real(wp), intent(in) :: x, y
        real(wp) :: m

        if (x*y > 0.0_wp) then
            m = sign(min(abs(x), abs(y)), x)
        else
            m = 0.0_wp
        end if
    end function minmod

    !> The argument of largest magnitude if both have the same sign, else zero.
    elemental function maxmod(x, y) result(m)
        real(wp), intent(in) :: x, y
        real(wp) :: m

        if (x*y > 0.0_wp) then
            m = sign(max(abs(x), abs(y)), x)
        else
            m = 0.0_wp
        end if
    end function maxmod

end module sod1d_limiters
