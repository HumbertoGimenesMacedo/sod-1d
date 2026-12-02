!> Exact solution of a configured case, when one is known:
!>
!> - Riemann problem: the shock tube of `sod1d_shock_reflection`, whose ends
!>   follow the boundary conditions (transmissive: open, reflective: wall,
!>   Dirichlet: fixed), exact until the first event that it does not cover;
!> - density wave with periodic boundaries: the initial profile carried at
!>   the velocity 1, exact at every time.
!>
!> No exact solution is known for the blast wave of Woodward and Colella and
!> for the problem of Shu and Osher. Everything is in the units of the input.
module sod1d_exact_solution
    use sod1d_kinds, only: wp
    use sod1d_config, only: simulation_config_t
    use sod1d_shock_reflection, only: tube_solution_t, solve_tube, limit_description, &
                                      end_open, end_wall, end_fixed, tube_solved, &
                                      tube_moving_gas_at_wall
    use sod1d_exact_averages, only: exact_cell_averages
    use sod1d_initial_conditions, only: density_wave_averages
    implicit none(type, external)
    private

    public :: exact_solution_t, prepare_exact_solution, exact_averages

    !> Kinds of exact solutions.
    integer, parameter, public :: exact_none = 0, exact_tube = 1, exact_density_wave = 2

    !> Exact solution of a case.
    type :: exact_solution_t
        logical :: available = .false.            !! whether the case has one
        integer :: kind = exact_none              !! exact_tube or exact_density_wave
        real(wp) :: valid_until = 0.0_wp          !! last time it is exact (may be infinite)
        character(len=:), allocatable :: note     !! why there is none, or what ends it
        type(tube_solution_t) :: tube             !! solution of the shock tube (exact_tube)
        real(wp), private :: gamma = 1.4_wp
    end type exact_solution_t

contains

    !> Exact solution of the case `config`.
    pure subroutine prepare_exact_solution(config, exact)
        type(simulation_config_t), intent(in) :: config  !! configuration of the case
        type(exact_solution_t), intent(out) :: exact     !! its exact solution

        integer :: left_end, right_end, status

        exact%gamma = config%physics%gamma
        exact%note = ""
        associate (ic => config%initial_condition, mesh => config%mesh, &
                   boundary => config%boundary)
            select case (ic%problem)
            case ("riemann")
                left_end = end_of(boundary%left)
                right_end = end_of(boundary%right)
                if (left_end == 0 .or. right_end == 0) then
                    exact%note = "the exact solution of the Riemann problem is known in a "// &
                                 "tube with open, closed or fixed ends, not periodic ones"
                    return
                end if
                call solve_tube(ic%left, ic%right, exact%gamma, exact%gamma, mesh%x_min, &
                                mesh%x_max, ic%x0, left_end, right_end, exact%tube, status)
                if (status == tube_moving_gas_at_wall) then
                    exact%note = "the exact solution with a reflective boundary needs the "// &
                                 "gas next to the wall at rest initially"
                else if (status /= tube_solved) then
                    exact%note = "the exact Riemann solver did not converge"
                else
                    exact%available = .true.
                    exact%kind = exact_tube
                    exact%valid_until = exact%tube%valid_until
                    if (exact%valid_until <= huge(1.0_wp)) then
                        exact%note = limit_description(exact%tube%limit)
                    else
                        exact%note = "exact at every time"
                    end if
                end if
            case ("density_wave")
                if (boundary%left == "periodic") then
                    exact%available = .true.
                    exact%kind = exact_density_wave
                    exact%valid_until = huge(1.0_wp)
                    exact%note = "exact at every time"
                else
                    exact%note = "the exact solution of the density wave is known with "// &
                                 "periodic boundaries"
                end if
            case default
                exact%note = "no exact solution is known for the problem "//trim(ic%problem)
            end select
        end associate
    end subroutine prepare_exact_solution

    !> Cell averages of the conservative variables of the exact solution on the
    !> cells [faces(j - 1), faces(j)] at a time t <= valid_until.
    pure subroutine exact_averages(exact, faces, t, q)
        type(exact_solution_t), intent(in) :: exact  !! exact solution, available
        real(wp), intent(in) :: faces(0:)            !! N + 1 increasing faces
        real(wp), intent(in) :: t                    !! time
        real(wp), intent(out) :: q(:, :)             !! (3, N) averages [rho, m, E]

        select case (exact%kind)
        case (exact_tube)
            call exact_cell_averages(exact%tube, faces, t, q)
        case (exact_density_wave)
            q = density_wave_averages(faces, t, exact%gamma)
        case default
            q = 0.0_wp
        end select
    end subroutine exact_averages

    !> Kind of tube end of a boundary condition; 0 for periodic ones.
    pure function end_of(boundary) result(kind_of_end)
        character(len=*), intent(in) :: boundary
        integer :: kind_of_end

        select case (boundary)
        case ("transmissive")
            kind_of_end = end_open
        case ("reflective")
            kind_of_end = end_wall
        case ("dirichlet")
            kind_of_end = end_fixed
        case default
            kind_of_end = 0
        end select
    end function end_of

end module sod1d_exact_solution
