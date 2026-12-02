!> Explicit time integrators: forward Euler and the strong-stability-preserving
!> Runge-Kutta methods of orders 2 and 3 (Shu and Osher, J. Comput. Phys. 77,
!> 1988; Gottlieb, Shu and Tadmor, SIAM Rev. 43, 2001), written as convex
!> combinations of forward Euler steps:
!>
!>     q_0 = q^n,
!>     q_i = alpha_i q^n + (1 - alpha_i) (q_(i-1) + dt L(q_(i-1))),  i = 1, ..., s,
!>     q^(n+1) = q_s.
!>
!> | integrator      | stages s | alpha_1, ..., alpha_s |
!> |-----------------|----------|-----------------------|
!> | `forward_euler` | 1        | 0                     |
!> | `ssp_rk2`       | 2        | 0, 1/2                |
!> | `ssp_rk3`       | 3        | 0, 3/4, 1/3           |
!>
!> Every stage is a forward Euler step followed by a convex combination with
!> q^n, so a property of the forward Euler step under a CFL number, such as a
!> bounded total variation or positive densities and pressures, holds for the
!> whole step under the same CFL number. The fluxes through the ends of the
!> domain over the step follow the same combination,
!>
!>     Phi_0 = 0,  Phi_i = (1 - alpha_i) (Phi_(i-1) + dt (F_(N+1/2) - F_(1/2))(q_(i-1))),
!>
!> so that the totals change by -Phi_s and the conservation defect of the
!> diagnostics stays at rounding.
module sod1d_time_integrators
    use sod1d_kinds, only: wp
    implicit none(type, external)
    private

    integer, parameter, public :: integrator_forward_euler = 1
    integer, parameter, public :: integrator_ssp_rk2 = 2
    integer, parameter, public :: integrator_ssp_rk3 = 3
    !> The implicit theta-method (`sod1d_theta_method`), which has no stages.
    integer, parameter, public :: integrator_theta = 4

    public :: integrator_kind, stage_weights

contains

    !> The integrator of a name of the input, or 0 if the name is unknown.
    pure function integrator_kind(name) result(kind)
        character(len=*), intent(in) :: name   !! "forward_euler", "ssp_rk2" or "ssp_rk3"
        integer :: kind

        select case (name)
        case ("forward_euler")
            kind = integrator_forward_euler
        case ("ssp_rk2")
            kind = integrator_ssp_rk2
        case ("ssp_rk3")
            kind = integrator_ssp_rk3
        case ("theta")
            kind = integrator_theta
        case default
            kind = 0
        end select
    end function integrator_kind

    !> The weights alpha_1, ..., alpha_s of q^n in the stages of an explicit
    !> integrator; [0] (one forward Euler stage) for the others.
    pure function stage_weights(kind) result(alpha)
        integer, intent(in) :: kind          !! integrator_* constant
        real(wp), allocatable :: alpha(:)    !! (s) weights

        select case (kind)
        case (integrator_ssp_rk2)
            alpha = [0.0_wp, 0.5_wp]
        case (integrator_ssp_rk3)
            alpha = [0.0_wp, 0.75_wp, 1.0_wp/3.0_wp]
        case default
            alpha = [0.0_wp]
        end select
    end function stage_weights

end module sod1d_time_integrators
