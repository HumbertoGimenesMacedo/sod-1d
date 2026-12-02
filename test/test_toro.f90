!> Toro's five Riemann problems with every numerical flux, on 100 cells with
!> CFL number 0.9: the tests that E. F. Toro uses from chapter 6 on to compare
!> numerical fluxes (Riemann Solvers and Numerical Methods for Fluid Dynamics,
!> 3rd ed., Springer, 2009).
!>
!> | test | difficulty                                                    |
!> |------|---------------------------------------------------------------|
!> | 1    | Sod's problem with a sonic point in the rarefaction           |
!> | 2    | two strong rarefactions, nearly vacuum between them           |
!> | 3    | the left half of the blast wave of Woodward and Colella       |
!> | 4    | the collision of the shocks of the two halves of the blast    |
!> | 5    | test 3 in the frame of its contact, which is nearly at rest   |
module test_toro
    use sod1d_kinds, only: wp
    use sod1d_messages, only: message_list_t
    use sod1d_config, only: simulation_config_t, validate_config
    use sod1d_simulation, only: simulation_options_t, simulation_result_t, run_simulation
    use testdrive, only: new_unittest, unittest_type, error_type, check, test_failed
    use test_utils, only: check_close
    implicit none(type, external)
    private

    public :: collect_toro

    integer, parameter :: n_fluxes = 8  !! number of fluxes
    integer, parameter :: n_tests = 5   !! number of tests

    !> The fluxes, in the order of the rows of `reference`.
    character(len=*), parameter :: fluxes(n_fluxes) = [character(len=14) :: &
                                                       "rusanov", "hll", "hllc", "roe", &
                                                       "godunov", "steger_warming", &
                                                       "van_leer", "ausm_plus"]
    integer, parameter :: rusanov = 1, roe = 4

    !> Left and right states [rho, u, p], position of the discontinuity and
    !> final time of each test.
    real(wp), parameter :: left_states(3, n_tests) = reshape([ &
                                                             1.0_wp, 0.75_wp, 1.0_wp, &
                                                             1.0_wp, -2.0_wp, 0.4_wp, &
                                                             1.0_wp, 0.0_wp, 1000.0_wp, &
                                                             5.99924_wp, 19.5975_wp, 460.894_wp, &
                                                             1.0_wp, -19.59745_wp, 1000.0_wp], &
                                                             [3, n_tests])
    real(wp), parameter :: right_states(3, n_tests) = reshape([ &
                                                              0.125_wp, 0.0_wp, 0.1_wp, &
                                                              1.0_wp, 2.0_wp, 0.4_wp, &
                                                              1.0_wp, 0.0_wp, 0.01_wp, &
                                                              5.99242_wp, -6.19633_wp, 46.0950_wp, &
                                                              1.0_wp, -19.59745_wp, 0.01_wp], &
                                                              [3, n_tests])
    real(wp), parameter :: positions(n_tests) = [0.3_wp, 0.5_wp, 0.5_wp, 0.4_wp, 0.8_wp]
    real(wp), parameter :: final_times(n_tests) = [0.2_wp, 0.15_wp, 0.012_wp, 0.035_wp, &
                                                   0.012_wp]

    !> L1 errors of the density when the fluxes were introduced, in the order
    !> of `fluxes`; gfortran 13 and 14 in the debug and release profiles agree
    !> to 3e-16. The Roe flux does not finish test 2 (zero).
    real(wp), parameter :: errors_1(n_fluxes) = [0.02855206882367836_wp, 0.012778466024198768_wp, &
                                                 0.012584225958059933_wp, 0.011644701301616316_wp, &
                                                 0.01212354463743874_wp, 0.0180969659500649_wp, &
                                                 0.012390153131983914_wp, 0.012657735366078863_wp]
    real(wp), parameter :: errors_2(n_fluxes) = [0.017076576745354014_wp, 0.015440618241461514_wp, &
                                                 0.0157469101833164_wp, 0.0_wp, &
                                                 0.01644446932517874_wp, 0.01638795851617116_wp, &
                                                 0.016328990251646296_wp, 0.01646285864557882_wp]
    real(wp), parameter :: errors_3(n_fluxes) = [0.23620169087052875_wp, 0.19468345744998375_wp, &
                                                 0.190810198211852_wp, 0.19116618978223213_wp, &
                                                 0.19078743219849936_wp, 0.19940235459059688_wp, &
                                                 0.18955842056318437_wp, 0.18455748037400233_wp]
    real(wp), parameter :: errors_4(n_fluxes) = [1.310631059740095_wp, 0.8519416307163965_wp, &
                                                 0.784593426976964_wp, 0.782356920126101_wp, &
                                                 0.7862217263833211_wp, 0.87238823545103_wp, &
                                                 0.775871434679639_wp, 0.6262317305437953_wp]
    real(wp), parameter :: errors_5(n_fluxes) = [0.2254296377961288_wp, 0.1744723909120645_wp, &
                                                 0.037771327866035015_wp, 0.06160676956234906_wp, &
                                                 0.034968870307950116_wp, 0.18319162799756594_wp, &
                                                 0.1416323863514298_wp, 0.06309726513817938_wp]
    real(wp), parameter :: reference(n_fluxes, n_tests) = &
                           reshape([errors_1, errors_2, errors_3, errors_4, errors_5], &
                                   [n_fluxes, n_tests])

contains

    !> Collects the tests of this suite.
    subroutine collect_toro(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

        testsuite = [ &
                    new_unittest("every flux at least as accurate as Rusanov's", &
                                 test_accuracy), &
                    new_unittest("test 2: positivity, and the failure of Roe's flux", &
                                 test_positivity), &
                    new_unittest("test 5: the fluxes that resolve contacts", test_contacts) &
                    ]
    end subroutine collect_toro

    !> Runs test k with flux i; the messages of a failed run are returned.
    subroutine run_test(error, k, i, result, messages)
        type(error_type), allocatable, intent(out) :: error
        integer, intent(in) :: k                         !! test, 1 to 5
        integer, intent(in) :: i                         !! flux, 1 to 8
        type(simulation_result_t), intent(out) :: result
        type(message_list_t), intent(out) :: messages

        type(simulation_config_t) :: config
        type(simulation_options_t) :: options

        config%mesh%n_cells = 100
        config%output%log_every = 0
        config%time%cfl = 0.9_wp
        config%initial_condition%left = left_states(:, k)
        config%initial_condition%right = right_states(:, k)
        config%initial_condition%x0 = positions(k)
        config%time%t_final = final_times(k)
        config%scheme%flux = fluxes(i)
        options%verbose = .false.
        options%write_files = .false.
        call validate_config(config, messages)
        if (messages%count() > 0) then
            call test_failed(error, "invalid test case: "//messages%get(1))
            return
        end if
        call run_simulation(config, options, result, messages)
    end subroutine run_test

    !> L1 error of the density at the final time.
    pure function density_error(result) result(e)
        type(simulation_result_t), intent(in) :: result
        real(wp) :: e

        e = result%record%snapshots(size(result%record%snapshots))%errors(1, 1)
    end function density_error

    !> Every flux finishes the tests (Roe's except test 2) with the L1 errors
    !> of the density of the reference, and none is less accurate than the
    !> Rusanov flux, the most dissipative.
    subroutine test_accuracy(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_result_t) :: result
        type(message_list_t) :: messages
        real(wp) :: errors(n_fluxes)
        integer :: k, i

        do k = 1, n_tests
            do i = 1, n_fluxes
                if (k == 2 .and. i == roe) cycle
                call run_test(error, k, i, result, messages)
                if (allocated(error)) return
                if (.not. result%completed) then
                    call test_failed(error, trim(fluxes(i))//" in test "//achar(48 + k)// &
                                     ": "//messages%get(1))
                    return
                end if
                errors(i) = density_error(result)
                call check_close(error, errors(i), reference(i, k), 1.0e-8_wp, 0.0_wp, &
                                 "error of "//trim(fluxes(i))//" in test "//achar(48 + k))
                if (allocated(error)) return
            end do
            do i = 1, n_fluxes
                if (k == 2 .and. i == roe) cycle
                if (errors(i) > errors(rusanov)) then
                    call test_failed(error, trim(fluxes(i))//" is less accurate than "// &
                                     "rusanov in test "//achar(48 + k))
                    return
                end if
            end do
        end do
    end subroutine test_accuracy

    !> In test 2 every flux but Roe's keeps density and pressure positive
    !> without halved steps. The linearization of Roe gives negative
    !> pressures in the nearly empty region (Einfeldt et al., 1991), even with
    !> the entropy fix, and the run stops with a message.
    subroutine test_positivity(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_result_t) :: result
        type(message_list_t) :: messages
        integer :: i

        do i = 1, n_fluxes
            call run_test(error, 2, i, result, messages)
            if (allocated(error)) return
            if (i == roe) then
                call check(error, messages%count() == 1 .and. .not. result%completed, &
                           "the Roe flux finishes test 2")
                if (allocated(error)) return
                call check(error, index(messages%get(1), "not positive") > 0, &
                           messages%get(1))
            else
                call check(error, result%completed .and. result%record%halvings == 0 .and. &
                           all(result%minima > 0.0_wp), &
                           trim(fluxes(i))//": halved steps or a state not positive")
            end if
            if (allocated(error)) return
        end do
    end subroutine test_positivity

    !> In test 5 the contact moves slowly (speed near zero). The Godunov, HLLC,
    !> Roe and AUSM+ fluxes resolve a stationary contact exactly, and their L1
    !> errors of the density are below half of those of the other fluxes.
    subroutine test_contacts(error)
        type(error_type), allocatable, intent(out) :: error

        logical, parameter :: resolves(n_fluxes) = [.false., .false., .true., .true., &
                                                    .true., .false., .false., .true.]
        type(simulation_result_t) :: result
        type(message_list_t) :: messages
        real(wp) :: errors(n_fluxes)
        integer :: i

        do i = 1, n_fluxes
            call run_test(error, 5, i, result, messages)
            if (allocated(error)) return
            if (.not. result%completed) then
                call test_failed(error, trim(fluxes(i))//": "//messages%get(1))
                return
            end if
            errors(i) = density_error(result)
        end do
        if (.not. maxval(errors, mask=resolves) < 0.5_wp*minval(errors, mask=.not. resolves)) &
            call test_failed(error, "the fluxes that resolve contacts are not twice as accurate")
    end subroutine test_contacts

end module test_toro
