!> Tests for the smooth absolute value, maximum and minimum.
module test_smooth_ops
    use sod1d_kinds, only: wp
    use sod1d_smooth_ops, only: smooth_abs, smooth_abs_derivative, smooth_max, &
                                smooth_max_partials, smooth_min, smooth_min_partials
    use testdrive, only: new_unittest, unittest_type, error_type, test_failed
    use test_utils, only: check_close
    implicit none(type, external)
    private

    public :: collect_smooth_ops

    !> Sample arguments and smoothing parameters.
    real(wp), parameter :: samples(9) = [-3.0_wp, -1.0_wp, -0.25_wp, -1.0e-3_wp, 0.0_wp, &
                                         1.0e-3_wp, 0.5_wp, 1.0_wp, 2.0_wp]
    real(wp), parameter :: epsilons(4) = [1.0e-6_wp, 1.0e-3_wp, 0.1_wp, 1.0_wp]

    !> Tolerance of the comparisons that hold up to rounding.
    real(wp), parameter :: round_off = 8.0_wp*epsilon(1.0_wp)

contains

    !> Collects the tests of this suite.
    subroutine collect_smooth_ops(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

        testsuite = [ &
                    new_unittest("exact operations for eps = 0", test_exact_limit), &
                    new_unittest("bounds of the smooth operations", test_bounds), &
                    new_unittest("derivatives against central differences", &
                                 test_derivatives), &
                    new_unittest("derivatives for eps = 0", test_derivatives_exact_limit), &
                    new_unittest("partial derivatives sum to one", test_partials_sum) &
                    ]
    end subroutine collect_smooth_ops

    !> With eps = 0 the operations are |z|, max(a, b) and min(a, b).
    subroutine test_exact_limit(error)
        type(error_type), allocatable, intent(out) :: error

        integer :: i, j
        real(wp) :: a, b, scale

        call check_close(error, smooth_abs(samples, 0.0_wp), abs(samples), 0.0_wp, 0.0_wp, &
                         "smooth_abs(z, 0) differs from |z|")
        if (allocated(error)) return

        do i = 1, size(samples)
            do j = 1, size(samples)
                a = samples(i)
                b = samples(j)
                scale = max(abs(a), abs(b))
                call check_close(error, smooth_max(a, b, 0.0_wp), max(a, b), 0.0_wp, &
                                 round_off*scale, "smooth_max(a, b, 0) differs from max(a, b)")
                if (allocated(error)) return
                call check_close(error, smooth_min(a, b, 0.0_wp), min(a, b), 0.0_wp, &
                                 round_off*scale, "smooth_min(a, b, 0) differs from min(a, b)")
                if (allocated(error)) return
            end do
        end do
    end subroutine test_exact_limit

    !> |z| <= |z|_eps <= |z| + eps, max <= max_eps <= max + eps/2 and
    !> min - eps/2 <= min_eps <= min, up to rounding.
    subroutine test_bounds(error)
        type(error_type), allocatable, intent(out) :: error

        integer :: i, j, k
        real(wp) :: a, b, eps, r, tol

        do k = 1, size(epsilons)
            eps = epsilons(k)
            do i = 1, size(samples)
                a = samples(i)
                r = smooth_abs(a, eps)
                tol = round_off*(abs(a) + eps)
                if (r < abs(a) - tol .or. r > abs(a) + eps + tol) then
                    call test_failed(error, "smooth_abs out of [|z|, |z| + eps]")
                    return
                end if
                do j = 1, size(samples)
                    b = samples(j)
                    tol = round_off*(abs(a) + abs(b) + eps)
                    r = smooth_max(a, b, eps)
                    if (r < max(a, b) - tol .or. r > max(a, b) + 0.5_wp*eps + tol) then
                        call test_failed(error, "smooth_max out of [max, max + eps/2]")
                        return
                    end if
                    r = smooth_min(a, b, eps)
                    if (r < min(a, b) - 0.5_wp*eps - tol .or. r > min(a, b) + tol) then
                        call test_failed(error, "smooth_min out of [min - eps/2, min]")
                        return
                    end if
                end do
            end do
        end do
    end subroutine test_bounds

    !> For eps > 0 the derivatives agree with central differences.
    subroutine test_derivatives(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), parameter :: h = 1.0e-6_wp, tol = 1.0e-7_wp
        integer :: i, j, k
        real(wp) :: a, b, eps, d_da, d_db, fd_da, fd_db

        ! Only the parameters for which h is small against the curvature scale eps.
        do k = 3, size(epsilons)
            eps = epsilons(k)
            do i = 1, size(samples)
                a = samples(i)
                fd_da = (smooth_abs(a + h, eps) - smooth_abs(a - h, eps))/(2.0_wp*h)
                call check_close(error, smooth_abs_derivative(a, eps), fd_da, 0.0_wp, tol, &
                                 "derivative of smooth_abs")
                if (allocated(error)) return
                do j = 1, size(samples)
                    b = samples(j)

                    call smooth_max_partials(a, b, eps, d_da, d_db)
                    fd_da = (smooth_max(a + h, b, eps) - smooth_max(a - h, b, eps))/(2.0_wp*h)
                    fd_db = (smooth_max(a, b + h, eps) - smooth_max(a, b - h, eps))/(2.0_wp*h)
                    call check_close(error, [d_da, d_db], [fd_da, fd_db], 0.0_wp, tol, &
                                     "partial derivatives of smooth_max")
                    if (allocated(error)) return

                    call smooth_min_partials(a, b, eps, d_da, d_db)
                    fd_da = (smooth_min(a + h, b, eps) - smooth_min(a - h, b, eps))/(2.0_wp*h)
                    fd_db = (smooth_min(a, b + h, eps) - smooth_min(a, b - h, eps))/(2.0_wp*h)
                    call check_close(error, [d_da, d_db], [fd_da, fd_db], 0.0_wp, tol, &
                                     "partial derivatives of smooth_min")
                    if (allocated(error)) return
                end do
            end do
        end do
    end subroutine test_derivatives

    !> For eps = 0 the derivatives follow the convention sign(0) = 0.
    subroutine test_derivatives_exact_limit(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp) :: d_da, d_db

        call check_close(error, smooth_abs_derivative([-2.0_wp, 0.0_wp, 3.0_wp], 0.0_wp), &
                         [-1.0_wp, 0.0_wp, 1.0_wp], 0.0_wp, 0.0_wp, &
                         "derivative of |z| for eps = 0")
        if (allocated(error)) return

        call smooth_max_partials(1.0_wp, 1.0_wp, 0.0_wp, d_da, d_db)
        call check_close(error, [d_da, d_db], [0.5_wp, 0.5_wp], 0.0_wp, 0.0_wp, &
                         "partial derivatives of max(a, b) at a = b")
        if (allocated(error)) return

        call smooth_max_partials(2.0_wp, 1.0_wp, 0.0_wp, d_da, d_db)
        call check_close(error, [d_da, d_db], [1.0_wp, 0.0_wp], 0.0_wp, 0.0_wp, &
                         "partial derivatives of max(a, b) at a > b")
        if (allocated(error)) return

        call smooth_min_partials(2.0_wp, 1.0_wp, 0.0_wp, d_da, d_db)
        call check_close(error, [d_da, d_db], [0.0_wp, 1.0_wp], 0.0_wp, 0.0_wp, &
                         "partial derivatives of min(a, b) at a > b")
    end subroutine test_derivatives_exact_limit

    !> The partial derivatives of max_eps and of min_eps add up to one.
    subroutine test_partials_sum(error)
        type(error_type), allocatable, intent(out) :: error

        integer :: i, j, k
        real(wp) :: d_da, d_db

        do k = 1, size(epsilons)
            do i = 1, size(samples)
                do j = 1, size(samples)
                    call smooth_max_partials(samples(i), samples(j), epsilons(k), d_da, d_db)
                    call check_close(error, d_da + d_db, 1.0_wp, round_off, 0.0_wp, &
                                     "partial derivatives of smooth_max")
                    if (allocated(error)) return
                    call smooth_min_partials(samples(i), samples(j), epsilons(k), d_da, d_db)
                    call check_close(error, d_da + d_db, 1.0_wp, round_off, 0.0_wp, &
                                     "partial derivatives of smooth_min")
                    if (allocated(error)) return
                end do
            end do
        end do
    end subroutine test_partials_sum

end module test_smooth_ops
