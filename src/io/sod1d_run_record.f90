!> Record of a run: the counters and accumulated quantities of the time loop,
!> which the metadata of the run report and a checkpoint keeps so that the run
!> can continue exactly as if it had not stopped.
!>
!> The quantities of the time loop and the totals and fluxes of the snapshots
!> are dimensionless, as the solver computes them (`sod1d_nondim`); the times
!> of the snapshots and their errors are in the units of the input.
module sod1d_run_record
    use sod1d_kinds, only: wp
    implicit none(type, external)
    private

    public :: snapshot_record_t, run_record_t, add_snapshot

    !> A solution written at an output time.
    type :: snapshot_record_t
        integer :: index = 0              !! k of the output time t_k = k t_final / n_snapshots
        integer :: step = 0               !! time steps taken until t_k
        real(wp) :: time = 0.0_wp         !! t_k, in the units of the input
        logical :: has_errors = .false.   !! whether the exact solution is known at t_k
        real(wp) :: errors(3, 3) = 0.0_wp !! norms L1, L2, L-infinity (rows) of the errors of rho, u, p
        real(wp) :: totals(3) = 0.0_wp    !! totals of rho, m and E at t_k
        real(wp) :: boundary_flux(3) = 0.0_wp  !! time integral of F(x_max) - F(x_min) until t_k
    end type snapshot_record_t

    !> Counters and accumulated quantities of the time loop.
    type :: run_record_t
        integer :: steps = 0                      !! time steps taken
        integer :: halvings = 0                   !! halvings of steps that failed
        real(wp) :: t = 0.0_wp                    !! time reached
        real(wp) :: max_cfl = 0.0_wp              !! largest CFL number of the steps
        real(wp) :: initial_totals(3) = 0.0_wp    !! totals of rho, m and E at t = 0
        real(wp) :: boundary_flux(3) = 0.0_wp     !! time integral of F(x_max) - F(x_min)
        real(wp) :: minima(2) = huge(1.0_wp)      !! smallest density and pressure of the run
        integer :: newton_iterations = 0          !! Newton iterations of the implicit steps
        integer :: largest_newton = 0             !! most Newton iterations of one step
        type(snapshot_record_t), allocatable :: snapshots(:)  !! solutions written
    end type run_record_t

contains

    !> Appends a snapshot to the record.
    pure subroutine add_snapshot(record, snapshot)
        type(run_record_t), intent(inout) :: record      !! record of the run
        type(snapshot_record_t), intent(in) :: snapshot  !! snapshot to append

        type(snapshot_record_t), allocatable :: grown(:)
        integer :: n

        n = 0
        if (allocated(record%snapshots)) n = size(record%snapshots)
        allocate (grown(n + 1))
        if (n > 0) grown(1:n) = record%snapshots
        grown(n + 1) = snapshot
        call move_alloc(grown, record%snapshots)
    end subroutine add_snapshot

end module sod1d_run_record
