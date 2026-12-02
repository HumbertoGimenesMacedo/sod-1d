!> Reference scales of the dimensionless variables.
!>
!> With a reference length L, density rho_ref and pressure p_ref, the velocity
!> scale is u_ref = sqrt(p_ref / rho_ref) and the time scale is
!> t_ref = L / u_ref. Lengths, times, densities, velocities and pressures are
!> divided by L, t_ref, rho_ref, u_ref and p_ref; the momentum by rho_ref u_ref
!> and the total energy per unit volume by p_ref (= rho_ref u_ref^2). The Euler
!> equations and the ideal-gas law keep their form in these variables, with
!> the same ratio of specific heats.
module sod1d_nondim
    use sod1d_kinds, only: wp
    implicit none(type, external)
    private

    public :: reference_scales_t
    public :: velocity_scale, time_scale
    public :: primitive_to_dimensionless, primitive_from_dimensionless
    public :: conservative_to_dimensionless, conservative_from_dimensionless

    !> Reference length, density and pressure; the default scales leave the
    !> variables unchanged.
    type :: reference_scales_t
        real(wp) :: length = 1.0_wp    !! reference length L
        real(wp) :: density = 1.0_wp   !! reference density rho_ref
        real(wp) :: pressure = 1.0_wp  !! reference pressure p_ref
    end type reference_scales_t

contains

    !> Velocity scale u_ref = sqrt(p_ref / rho_ref).
    pure function velocity_scale(scales) result(u_ref)
        type(reference_scales_t), intent(in) :: scales  !! reference scales
        real(wp) :: u_ref                               !! velocity scale

        u_ref = sqrt(scales%pressure/scales%density)
    end function velocity_scale

    !> Time scale t_ref = L / u_ref.
    pure function time_scale(scales) result(t_ref)
        type(reference_scales_t), intent(in) :: scales  !! reference scales
        real(wp) :: t_ref                               !! time scale

        t_ref = scales%length/velocity_scale(scales)
    end function time_scale

    !> Dimensionless primitive state [rho / rho_ref, u / u_ref, p / p_ref].
    pure function primitive_to_dimensionless(w, scales) result(w_hat)
        real(wp), intent(in) :: w(3)                    !! state [rho, u, p]
        type(reference_scales_t), intent(in) :: scales  !! reference scales
        real(wp) :: w_hat(3)                            !! dimensionless state

        w_hat = w/primitive_units(scales)
    end function primitive_to_dimensionless

    !> Dimensional primitive state of a dimensionless one.
    pure function primitive_from_dimensionless(w_hat, scales) result(w)
        real(wp), intent(in) :: w_hat(3)                !! dimensionless state
        type(reference_scales_t), intent(in) :: scales  !! reference scales
        real(wp) :: w(3)                                !! state [rho, u, p]

        w = w_hat*primitive_units(scales)
    end function primitive_from_dimensionless

    !> Dimensionless conservative state [rho / rho_ref, m / (rho_ref u_ref),
    !> E / p_ref].
    pure function conservative_to_dimensionless(q, scales) result(q_hat)
        real(wp), intent(in) :: q(3)                    !! state [rho, m, E]
        type(reference_scales_t), intent(in) :: scales  !! reference scales
        real(wp) :: q_hat(3)                            !! dimensionless state

        q_hat = q/conservative_units(scales)
    end function conservative_to_dimensionless

    !> Dimensional conservative state of a dimensionless one.
    pure function conservative_from_dimensionless(q_hat, scales) result(q)
        real(wp), intent(in) :: q_hat(3)                !! dimensionless state
        type(reference_scales_t), intent(in) :: scales  !! reference scales
        real(wp) :: q(3)                                !! state [rho, m, E]

        q = q_hat*conservative_units(scales)
    end function conservative_from_dimensionless

    !> Units of the primitive variables, [rho_ref, u_ref, p_ref].
    pure function primitive_units(scales) result(units)
        type(reference_scales_t), intent(in) :: scales
        real(wp) :: units(3)

        units = [scales%density, velocity_scale(scales), scales%pressure]
    end function primitive_units

    !> Units of the conservative variables, [rho_ref, rho_ref u_ref, p_ref].
    pure function conservative_units(scales) result(units)
        type(reference_scales_t), intent(in) :: scales
        real(wp) :: units(3)

        units = [scales%density, scales%density*velocity_scale(scales), scales%pressure]
    end function conservative_units

end module sod1d_nondim
