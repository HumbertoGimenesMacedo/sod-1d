!> Tests of the block matrices of variable bandwidth and of their block LU
!> factorization, against dense matrices.
module test_block_banded
    use sod1d_kinds, only: wp
    use sod1d_block_banded, only: block_band_t, band_envelope, new_block_band, add_block, &
                                  block_at, multiply, factor, solve, invert_small
    use testdrive, only: new_unittest, unittest_type, error_type, check, test_failed
    use test_utils, only: check_close
    implicit none(type, external)
    private

    public :: collect_block_banded

    !> Size of the blocks.
    integer, parameter :: m = 3

contains

    !> Collects the tests of this suite.
    subroutine collect_block_banded(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

        testsuite = [ &
                    new_unittest("bands against dense matrices", test_bands), &
                    new_unittest("periodic corners", test_periodic), &
                    new_unittest("blocks outside the envelope", test_outside), &
                    new_unittest("singular matrices are reported", test_singular), &
                    new_unittest("inverses of small matrices", test_invert_small) &
                    ]
    end subroutine collect_block_banded

    !> A block with entries in [-1, 1] that depend on its position; the
    !> diagonal blocks are 3 P + B/2, with P a cyclic permutation, so that
    !> their inversion needs pivoting, and the others B/10, so that the
    !> matrix is block diagonally dominant.
    pure function test_block(i, j) result(block)
        integer, intent(in) :: i, j
        real(wp) :: block(m, m)

        integer :: r, c

        do c = 1, m
            do r = 1, m
                block(r, c) = sin(1.7_wp*real(i*m + r, wp) + 2.9_wp*real(j*m + c, wp) + &
                                  0.3_wp*real(i*j, wp))
            end do
        end do
        if (i == j) then
            block = 0.5_wp*block
            do r = 1, m
                block(r, mod(r, m) + 1) = block(r, mod(r, m) + 1) + 3.0_wp
            end do
        else
            block = 0.1_wp*block
        end if
    end function test_block

    !> The matrix with the test blocks at the positions of `filled`, inside
    !> the envelope, and its dense copy.
    subroutine filled_matrix(n, first_column, first_row, filled, a, dense)
        integer, intent(in) :: n
        integer, intent(in) :: first_column(:), first_row(:)
        logical, intent(in) :: filled(:, :)            !! (n, n)
        type(block_band_t), intent(out) :: a
        real(wp), allocatable, intent(out) :: dense(:, :)

        integer :: i, j
        logical :: inside

        call new_block_band(m, n, first_column, first_row, a)
        allocate (dense(m*n, m*n))
        dense = 0.0_wp
        do j = 1, n
            do i = 1, n
                if (.not. filled(i, j)) cycle
                call add_block(a, i, j, test_block(i, j), inside)
                if (inside) dense(m*(i - 1) + 1:m*i, m*(j - 1) + 1:m*j) = test_block(i, j)
            end do
        end do
    end subroutine filled_matrix

    !> Checks a matrix against its dense copy: its blocks, the product with a
    !> vector and the solution of a system with that product as right-hand
    !> side.
    subroutine check_against_dense(error, a, dense, label)
        type(error_type), allocatable, intent(out) :: error
        type(block_band_t), intent(in) :: a
        real(wp), intent(in) :: dense(:, :)
        character(len=*), intent(in) :: label

        type(block_band_t) :: lu
        real(wp), allocatable :: blocks(:, :), x(:, :), b(:, :)
        integer :: i, j, k
        logical :: ok

        allocate (blocks(m*a%n, m*a%n), x(m, a%n))
        do j = 1, a%n
            do i = 1, a%n
                blocks(m*(i - 1) + 1:m*i, m*(j - 1) + 1:m*j) = block_at(a, i, j)
            end do
        end do
        call check_close(error, blocks, dense, 0.0_wp, 0.0_wp, label//": blocks")
        if (allocated(error)) return

        x = reshape([(cos(0.37_wp*real(k, wp)), k=1, m*a%n)], [m, a%n])
        b = multiply(a, x)
        call check_close(error, reshape(b, [m*a%n]), matmul(dense, reshape(x, [m*a%n])), &
                         1.0e-14_wp, 1.0e-14_wp, label//": product")
        if (allocated(error)) return

        lu = a
        call factor(lu, ok)
        call check(error, ok .and. lu%factored, label//": factorization")
        if (allocated(error)) return
        call solve(lu, b)
        call check_close(error, reshape(b, [m*a%n]), reshape(x, [m*a%n]), 0.0_wp, 1.0e-13_wp, &
                         label//": solution")
    end subroutine check_against_dense

    !> Bands of half-widths 1, 2 and 3 on 9 block rows, full and with blocks
    !> of the envelope left zero, equal their dense copies; the solutions of
    !> systems are those of the dense matrices.
    subroutine test_bands(error)
        type(error_type), allocatable, intent(out) :: error

        integer, parameter :: n = 9
        type(block_band_t) :: a
        real(wp), allocatable :: dense(:, :)
        integer, allocatable :: first_column(:), first_row(:)
        logical :: filled(n, n)
        integer :: b, i, j, variant

        do b = 1, 3
            call band_envelope(n, b, .false., first_column, first_row)
            call check(error, all(first_column == [(max(1, i - b), i=1, n)]) .and. &
                       all(first_row == first_column), "envelope of a band")
            if (allocated(error)) return
            do variant = 1, 2
                do j = 1, n
                    do i = 1, n
                        filled(i, j) = abs(i - j) <= b
                        ! Blocks of the envelope left zero: the outer
                        ! diagonals of every other row, filled in by L U.
                        if (variant == 2 .and. abs(i - j) == b .and. mod(i, 2) == 0) &
                            filled(i, j) = .false.
                    end do
                end do
                call filled_matrix(n, first_column, first_row, filled, a, dense)
                call check_against_dense(error, a, dense, "half-width "//achar(48 + b))
                if (allocated(error)) return
            end do
        end do
    end subroutine test_bands

    !> A periodic band of half-width 2 on 10 block rows, with its corner
    !> blocks (1, 9), (1, 10), (2, 10), (9, 1), (10, 1) and (10, 2), and one of
    !> half-width 1 on 4 rows, whose corners are next to the band: both equal
    !> their dense copies, and their systems are solved.
    subroutine test_periodic(error)
        type(error_type), allocatable, intent(out) :: error

        type(block_band_t) :: a
        real(wp), allocatable :: dense(:, :)
        integer, allocatable :: first_column(:), first_row(:)
        logical, allocatable :: filled(:, :)
        integer :: n, b, i, j, k, distance

        do k = 1, 2
            n = merge(10, 4, k == 1)
            b = merge(2, 1, k == 1)
            call band_envelope(n, b, .true., first_column, first_row)
            call check(error, all(first_column(n - b + 1:) == 1) .and. &
                       all(first_row == first_column), "envelope of a periodic band")
            if (allocated(error)) return
            allocate (filled(n, n))
            do j = 1, n
                do i = 1, n
                    distance = min(abs(i - j), n - abs(i - j))
                    filled(i, j) = distance <= b
                end do
            end do
            call filled_matrix(n, first_column, first_row, filled, a, dense)
            call check(error, any(dense(1:m, m*(n - 1) + 1:) /= 0.0_wp) .and. &
                       any(dense(m*(n - 1) + 1:, 1:m) /= 0.0_wp), "corner blocks")
            if (allocated(error)) return
            call check_against_dense(error, a, dense, "periodic")
            if (allocated(error)) return
            deallocate (filled)
        end do
    end subroutine test_periodic

    !> Blocks outside the envelope or outside the matrix are refused and read
    !> as zero.
    subroutine test_outside(error)
        type(error_type), allocatable, intent(out) :: error

        integer, parameter :: n = 6
        type(block_band_t) :: a
        integer, allocatable :: first_column(:), first_row(:)
        integer, parameter :: positions(2, 5) = reshape([4, 1, 1, 4, 0, 1, 7, 7, 3, 1], [2, 5])
        integer :: k
        logical :: inside

        call band_envelope(n, 1, .false., first_column, first_row)
        call new_block_band(m, n, first_column, first_row, a)
        do k = 1, size(positions, 2)
            call add_block(a, positions(1, k), positions(2, k), test_block(1, 1), inside)
            if (inside) then
                call test_failed(error, "a block outside the envelope was accepted")
                return
            end if
            call check(error, all(block_at(a, positions(1, k), positions(2, k)) == 0.0_wp), &
                       "a block outside the envelope is not zero")
            if (allocated(error)) return
        end do
        call check(error, all(a%lower == 0.0_wp) .and. all(a%upper == 0.0_wp) .and. &
                   all(a%diagonal == 0.0_wp), "the matrix changed")
        if (allocated(error)) return
        call add_block(a, 2, 1, test_block(2, 1), inside)
        call check(error, inside .and. all(block_at(a, 2, 1) == test_block(2, 1)), &
                   "a block inside the envelope")
    end subroutine test_outside

    !> A singular diagonal block, and a matrix whose diagonal blocks are
    !> invertible but whose Schur complement [I I; I I] is not, fail to factor.
    subroutine test_singular(error)
        type(error_type), allocatable, intent(out) :: error

        integer, parameter :: n = 4
        type(block_band_t) :: a
        integer, allocatable :: first_column(:), first_row(:)
        real(wp) :: identity(m, m), block(m, m)
        integer :: i
        logical :: inside, ok

        identity = 0.0_wp
        do i = 1, m
            identity(i, i) = 1.0_wp
        end do
        call band_envelope(n, 1, .false., first_column, first_row)

        call new_block_band(m, n, first_column, first_row, a)
        do i = 1, n
            block = test_block(i, i)
            if (i == 3) block(2, :) = 2.0_wp*block(1, :)
            call add_block(a, i, i, block, inside)
        end do
        call factor(a, ok)
        if (ok .or. a%factored) then
            call test_failed(error, "a singular diagonal block was factored")
            return
        end if

        call new_block_band(m, n, first_column, first_row, a)
        do i = 1, n
            call add_block(a, i, i, identity, inside)
        end do
        call add_block(a, 2, 1, identity, inside)
        call add_block(a, 1, 2, identity, inside)
        call factor(a, ok)
        if (ok .or. a%factored) call test_failed(error, "a singular Schur complement was factored")
    end subroutine test_singular

    !> Gauss-Jordan elimination with partial pivoting inverts a matrix with a
    !> zero diagonal and a 5 x 5 matrix, and reports singular matrices.
    subroutine test_invert_small(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp) :: a(3, 3), inverse(3, 3), big(5, 5), big_inverse(5, 5), identity(5, 5)
        integer :: i, j
        logical :: ok

        identity = 0.0_wp
        do i = 1, 5
            identity(i, i) = 1.0_wp
        end do
        a = reshape([0.0_wp, 3.0_wp, 1.0_wp, 1.0_wp, 0.0_wp, 2.0_wp, 2.0_wp, 1.0_wp, 0.0_wp], &
                    [3, 3])
        call invert_small(a, inverse, ok)
        call check(error, ok, "a matrix with a zero diagonal")
        if (allocated(error)) return
        call check_close(error, matmul(inverse, a), identity(1:3, 1:3), 0.0_wp, 1.0e-15_wp, &
                         "inverse of a matrix with a zero diagonal")
        if (allocated(error)) return
        do j = 1, 5
            do i = 1, 5
                big(i, j) = 1.0_wp/real(i + j - 1, wp) + merge(1.0_wp, 0.0_wp, i == j)
            end do
        end do
        call invert_small(big, big_inverse, ok)
        call check(error, ok, "a 5 x 5 matrix")
        if (allocated(error)) return
        call check_close(error, matmul(big, big_inverse), identity, 0.0_wp, 1.0e-14_wp, &
                         "inverse of a 5 x 5 matrix")
        if (allocated(error)) return
        a(3, :) = a(1, :) + 2.0_wp*a(2, :)
        call invert_small(a, inverse, ok)
        if (ok) then
            call test_failed(error, "a singular matrix was inverted")
            return
        end if
        call invert_small(0.0_wp*a, inverse, ok)
        if (ok) call test_failed(error, "the zero matrix was inverted")
    end subroutine test_invert_small

end module test_block_banded
