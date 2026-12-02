!> Helpers shared by the test suites: tolerance checks of arrays, Jacobians by
!> central differences and a set of admissible states.
module test_utils
    use sod1d_kinds, only: wp
    use testdrive, only: error_type, test_failed
    implicit none(type, external)
    private

    public :: check_close
    public :: map_3, central_difference_jacobian
    public :: n_test_states, test_state

    !> Checks |actual - expected| <= atol + rtol |expected| entry by entry.
    interface check_close
        module procedure check_close_scalar
        module procedure check_close_rank1
        module procedure check_close_rank2
    end interface check_close

    !> Interface of the maps from R^3 to R^3 differentiated by
    !> `central_difference_jacobian`.
    abstract interface
        pure function map_3(x, gamma) result(y)
            import :: wp
            real(wp), intent(in) :: x(3)   !! argument
            real(wp), intent(in) :: gamma  !! ratio of specific heats
            real(wp) :: y(3)               !! value of the map
        end function map_3
    end interface

    !> Number of states returned by `test_state`.
    integer, parameter :: n_test_states = 9

contains

    !> Scalar version of `check_close`.
    subroutine check_close_scalar(error, actual, expected, rtol, atol, message)
        type(error_type), allocatable, intent(out) :: error
        real(wp), intent(in) :: actual           !! computed value
        real(wp), intent(in) :: expected         !! reference value
        real(wp), intent(in) :: rtol             !! relative tolerance
        real(wp), intent(in) :: atol             !! absolute tolerance
        character(len=*), intent(in) :: message  !! description of the check

        call check_close_rank1(error, [actual], [expected], rtol, atol, message)
    end subroutine check_close_scalar

    !> Rank-1 version of `check_close`; reports the worst entry.
    subroutine check_close_rank1(error, actual, expected, rtol, atol, message)
        type(error_type), allocatable, intent(out) :: error
        real(wp), intent(in) :: actual(:)        !! computed values
        real(wp), intent(in) :: expected(:)      !! reference values
        real(wp), intent(in) :: rtol             !! relative tolerance
        real(wp), intent(in) :: atol             !! absolute tolerance
        character(len=*), intent(in) :: message  !! description of the check

        real(wp) :: excess(size(actual))
        integer :: worst

        if (size(actual) /= size(expected)) then
            call test_failed(error, message, "arrays of different sizes")
            return
        end if

        excess = abs(actual - expected) - (atol + rtol*abs(expected))
        if (all(excess <= 0.0_wp)) return

        worst = maxloc(excess, dim=1)
        call test_failed(error, message, "entry "//int_to_string(worst)// &
                         ": actual "//real_to_string(actual(worst))// &
                         ", expected "//real_to_string(expected(worst)))
    end subroutine check_close_rank1

    !> Rank-2 version of `check_close`; reports the worst entry.
    subroutine check_close_rank2(error, actual, expected, rtol, atol, message)
        type(error_type), allocatable, intent(out) :: error
        real(wp), intent(in) :: actual(:, :)     !! computed values
        real(wp), intent(in) :: expected(:, :)   !! reference values
        real(wp), intent(in) :: rtol             !! relative tolerance
        real(wp), intent(in) :: atol             !! absolute tolerance
        character(len=*), intent(in) :: message  !! description of the check

        real(wp) :: excess(size(actual, 1), size(actual, 2))
        integer :: worst(2)

        if (any(shape(actual) /= shape(expected))) then
            call test_failed(error, message, "arrays of different shapes")
            return
        end if

        excess = abs(actual - expected) - (atol + rtol*abs(expected))
        if (all(excess <= 0.0_wp)) return

        worst = maxloc(excess)
        call test_failed(error, message, "entry ("//int_to_string(worst(1))//", "// &
                         int_to_string(worst(2))//"): actual "// &
                         real_to_string(actual(worst(1), worst(2)))//", expected "// &
                         real_to_string(expected(worst(1), worst(2))))
    end subroutine check_close_rank2

    !> Jacobian of `f` at `x` by central differences.
    !>
    !> The step of component j is 1e-6 max(|x(j)|, 1e-3 max_k |x(k)|), small
    !> enough to keep the perturbed states admissible and large enough to keep
    !> the rounding errors far below the truncation error.
    function central_difference_jacobian(f, x, gamma) result(jac)
        procedure(map_3) :: f            !! map to differentiate
        real(wp), intent(in) :: x(3)     !! point of evaluation
        real(wp), intent(in) :: gamma    !! ratio of specific heats
        real(wp) :: jac(3, 3)            !! entry (i, j) is d f(i) / d x(j)

        real(wp) :: h, x_plus(3), x_minus(3)
        integer :: j

        do j = 1, 3
            h = 1.0e-6_wp*max(abs(x(j)), 1.0e-3_wp*maxval(abs(x)))
            x_plus = x
            x_minus = x
            x_plus(j) = x(j) + h
            x_minus(j) = x(j) - h
            jac(:, j) = (f(x_plus, gamma) - f(x_minus, gamma))/(2.0_wp*h)
        end do
    end function central_difference_jacobian

    !> Admissible states used by the tests, in primitive variables [rho, u, p],
    !> with their ratio of specific heats.
    !>
    !> They are the left states of the problems of Sod, Lax and Toro (tests 2,
    !> 3 and 5 of chapter 4), the right state of Sod's problem, a supersonic
    !> state, the right state of Leblanc's shock tube (gamma = 5/3, p of order
    !> 1e-10) and a state of a monatomic gas moving to the left.
    subroutine test_state(k, w, gamma)
        integer, intent(in) :: k         !! index of the state, 1 to n_test_states
        real(wp), intent(out) :: w(3)    !! primitive state [rho, u, p]
        real(wp), intent(out) :: gamma   !! ratio of specific heats

        real(wp), parameter :: g53 = 5.0_wp/3.0_wp

        select case (k)
        case (1)
            w = [1.0_wp, 0.0_wp, 1.0_wp]
            gamma = 1.4_wp
        case (2)
            w = [0.125_wp, 0.0_wp, 0.1_wp]
            gamma = 1.4_wp
        case (3)
            w = [0.445_wp, 0.698_wp, 3.528_wp]
            gamma = 1.4_wp
        case (4)
            w = [1.0_wp, -2.0_wp, 0.4_wp]
            gamma = 1.4_wp
        case (5)
            w = [1.0_wp, 0.0_wp, 1000.0_wp]
            gamma = 1.4_wp
        case (6)
            w = [5.99924_wp, 19.5975_wp, 460.894_wp]
            gamma = 1.4_wp
        case (7)
            w = [0.5_wp, 3.0_wp, 0.2_wp]
            gamma = 1.4_wp
        case (8)
            w = [1.0e-3_wp, 0.0_wp, (g53 - 1.0_wp)*1.0e-10_wp]
            gamma = g53
        case default
            w = [0.138_wp, -0.5_wp, 1.0_wp]
            gamma = g53
        end select
    end subroutine test_state

    !> Decimal representation of an integer.
    pure function int_to_string(i) result(s)
        integer, intent(in) :: i
        character(len=:), allocatable :: s

        character(len=24) :: buffer

        write (buffer, '(i0)') i
        s = trim(buffer)
    end function int_to_string

    !> Representation of a real with 17 significant digits.
    pure function real_to_string(x) result(s)
        real(wp), intent(in) :: x
        character(len=:), allocatable :: s

        character(len=32) :: buffer

        write (buffer, '(es24.16e3)') x
        s = trim(adjustl(buffer))
    end function real_to_string

end module test_utils
