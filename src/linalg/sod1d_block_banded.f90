!> Block matrices of variable bandwidth and their block LU factorization.
!>
!> A matrix of n x n blocks of size m x m is stored inside its envelope: block
!> row i holds the blocks (i, k) for first_column(i) <= k < i, block column j
!> the blocks (k, j) for first_row(j) <= k < j, and the diagonal blocks apart.
!> A band of half-width b has first_column(i) = max(1, i - b) and
!> first_row(j) = max(1, j - b); periodic boundaries add corner blocks, which
!> the envelope holds by letting the last b rows start at column 1 and the
!> last b columns at row 1.
!>
!> The factorization A = L U, with L block lower triangular with identity
!> diagonal blocks and U block upper triangular with diagonal blocks D_i, is
!> computed row by row (Doolittle), without pivoting between blocks:
!>
!>     L_ik = (A_ik - sum_p L_ip U_pk) D_k^(-1),   first_column(i) <= k < i,
!>     U_pi = A_pi - sum_q L_pq U_qi,              first_row(i) <= p < i,
!>     D_i  = A_ii - sum_q L_iq U_qi,
!>
!> each sum over the indices where both factors lie in the envelope. The fill
!> stays inside the envelope, so L and U overwrite the blocks of A. The
!> diagonal blocks are inverted by Gauss-Jordan elimination with partial
!> pivoting; the factorization fails when one is singular to working
!> precision. The cost is O(n b^2 m^3) for a band, plus O(n b^2 m^3) for the
!> corners of a periodic matrix.
module sod1d_block_banded
    use sod1d_kinds, only: wp
    implicit none(type, external)
    private

    public :: block_band_t, band_envelope, new_block_band, add_block, block_at, multiply, &
              factor, solve, invert_small

    !> A block matrix stored inside its envelope.
    type :: block_band_t
        integer :: m = 0                             !! size of the blocks
        integer :: n = 0                             !! number of block rows and columns
        integer, allocatable :: first_column(:)      !! (n) first block column of each row
        integer, allocatable :: first_row(:)         !! (n) first block row of each column
        integer, allocatable :: row_start(:)         !! (n) position of the row in `lower`
        integer, allocatable :: column_start(:)      !! (n) position of the column in `upper`
        real(wp), allocatable :: lower(:, :, :)      !! (m, m, *) blocks left of the diagonal
        real(wp), allocatable :: upper(:, :, :)      !! (m, m, *) blocks above the diagonal
        real(wp), allocatable :: diagonal(:, :, :)   !! (m, m, n) D_i, then D_i^(-1)
        logical :: factored = .false.                !! whether L, U and D^(-1) are stored
    end type block_band_t

contains

    !> The envelope of a band of half-width b, with the corners of a periodic
    !> matrix if `periodic`.
    pure subroutine band_envelope(n, half_width, periodic, first_column, first_row)
        integer, intent(in) :: n                         !! number of block rows
        integer, intent(in) :: half_width                !! b
        logical, intent(in) :: periodic                  !! whether to add the corners
        integer, allocatable, intent(out) :: first_column(:)   !! (n)
        integer, allocatable, intent(out) :: first_row(:)      !! (n)

        integer :: i

        allocate (first_column(n), first_row(n))
        do i = 1, n
            first_column(i) = max(1, i - half_width)
            if (periodic .and. i > n - half_width) first_column(i) = 1
        end do
        first_row = first_column
    end subroutine band_envelope

    !> A zero matrix of n x n blocks of size m x m with the given envelope.
    pure subroutine new_block_band(m, n, first_column, first_row, a)
        integer, intent(in) :: m                   !! size of the blocks
        integer, intent(in) :: n                   !! number of block rows
        integer, intent(in) :: first_column(:)     !! (n) 1 <= first_column(i) <= i
        integer, intent(in) :: first_row(:)        !! (n) 1 <= first_row(j) <= j
        type(block_band_t), intent(out) :: a       !! the matrix

        integer :: i, lower_count, upper_count

        a%m = m
        a%n = n
        a%first_column = first_column
        a%first_row = first_row
        allocate (a%row_start(n), a%column_start(n))
        lower_count = 0
        upper_count = 0
        do i = 1, n
            a%row_start(i) = lower_count + 1
            lower_count = lower_count + (i - first_column(i))
            a%column_start(i) = upper_count + 1
            upper_count = upper_count + (i - first_row(i))
        end do
        allocate (a%lower(m, m, max(lower_count, 1)), a%upper(m, m, max(upper_count, 1)), &
                  a%diagonal(m, m, n))
        a%lower = 0.0_wp
        a%upper = 0.0_wp
        a%diagonal = 0.0_wp
        a%factored = .false.
    end subroutine new_block_band

    !> Adds `block` to the block (i, j); `inside` is .false. if (i, j) lies
    !> outside the envelope, and the matrix is then unchanged.
    pure subroutine add_block(a, i, j, block, inside)
        type(block_band_t), intent(inout) :: a     !! matrix, not factored
        integer, intent(in) :: i                   !! block row
        integer, intent(in) :: j                   !! block column
        real(wp), intent(in) :: block(:, :)        !! (m, m) block to add
        logical, intent(out) :: inside             !! whether (i, j) is in the envelope

        inside = in_envelope(a, i, j)
        if (.not. inside) return
        if (i == j) then
            a%diagonal(:, :, i) = a%diagonal(:, :, i) + block
        else if (j < i) then
            a%lower(:, :, a%row_start(i) + j - a%first_column(i)) = &
                a%lower(:, :, a%row_start(i) + j - a%first_column(i)) + block
        else
            a%upper(:, :, a%column_start(j) + i - a%first_row(j)) = &
                a%upper(:, :, a%column_start(j) + i - a%first_row(j)) + block
        end if
    end subroutine add_block

    !> The block (i, j) of a matrix that is not factored; zero outside the
    !> envelope.
    pure function block_at(a, i, j) result(block)
        type(block_band_t), intent(in) :: a        !! matrix
        integer, intent(in) :: i                   !! block row
        integer, intent(in) :: j                   !! block column
        real(wp) :: block(a%m, a%m)                !! the block

        block = 0.0_wp
        if (.not. in_envelope(a, i, j)) return
        if (i == j) then
            block = a%diagonal(:, :, i)
        else if (j < i) then
            block = a%lower(:, :, a%row_start(i) + j - a%first_column(i))
        else
            block = a%upper(:, :, a%column_start(j) + i - a%first_row(j))
        end if
    end function block_at

    !> Whether the block (i, j) lies in the envelope.
    pure function in_envelope(a, i, j) result(inside)
        type(block_band_t), intent(in) :: a
        integer, intent(in) :: i, j
        logical :: inside

        inside = i >= 1 .and. i <= a%n .and. j >= 1 .and. j <= a%n
        if (.not. inside) return
        if (j < i) then
            inside = j >= a%first_column(i)
        else if (j > i) then
            inside = i >= a%first_row(j)
        end if
    end function in_envelope

    !> y = A x for a matrix that is not factored.
    pure function multiply(a, x) result(y)
        type(block_band_t), intent(in) :: a        !! matrix
        real(wp), intent(in) :: x(:, :)            !! (m, n)
        real(wp) :: y(a%m, a%n)                    !! (m, n)

        integer :: i, k

        do i = 1, a%n
            y(:, i) = matmul(a%diagonal(:, :, i), x(:, i))
        end do
        do i = 1, a%n
            do k = a%first_column(i), i - 1
                y(:, i) = y(:, i) + matmul(a%lower(:, :, a%row_start(i) + k - a%first_column(i)), &
                                           x(:, k))
            end do
            do k = a%first_row(i), i - 1
                y(:, k) = y(:, k) + matmul(a%upper(:, :, a%column_start(i) + k - a%first_row(i)), &
                                           x(:, i))
            end do
        end do
    end function multiply

    !> Factorization A = L U in place; `ok` is .false. if a diagonal block is
    !> singular to working precision, and the matrix is then unusable.
    pure subroutine factor(a, ok)
        type(block_band_t), intent(inout) :: a     !! matrix, overwritten by L, U, D^(-1)
        logical, intent(out) :: ok                 !! whether the factorization succeeded

        real(wp) :: sum(a%m, a%m)
        integer :: i, k, p, q

        ok = .true.
        do i = 1, a%n
            ! Row i of L.
            do k = a%first_column(i), i - 1
                sum = a%lower(:, :, a%row_start(i) + k - a%first_column(i))
                do p = max(a%first_column(i), a%first_row(k)), k - 1
                    sum = sum - matmul(a%lower(:, :, a%row_start(i) + p - a%first_column(i)), &
                                       a%upper(:, :, a%column_start(k) + p - a%first_row(k)))
                end do
                a%lower(:, :, a%row_start(i) + k - a%first_column(i)) = &
                    matmul(sum, a%diagonal(:, :, k))
            end do
            ! Column i of U.
            do p = a%first_row(i), i - 1
                sum = a%upper(:, :, a%column_start(i) + p - a%first_row(i))
                do q = max(a%first_column(p), a%first_row(i)), p - 1
                    sum = sum - matmul(a%lower(:, :, a%row_start(p) + q - a%first_column(p)), &
                                       a%upper(:, :, a%column_start(i) + q - a%first_row(i)))
                end do
                a%upper(:, :, a%column_start(i) + p - a%first_row(i)) = sum
            end do
            ! The diagonal block, inverted.
            sum = a%diagonal(:, :, i)
            do q = max(a%first_column(i), a%first_row(i)), i - 1
                sum = sum - matmul(a%lower(:, :, a%row_start(i) + q - a%first_column(i)), &
                                   a%upper(:, :, a%column_start(i) + q - a%first_row(i)))
            end do
            call invert_small(sum, a%diagonal(:, :, i), ok)
            if (.not. ok) return
        end do
        a%factored = .true.
    end subroutine factor

    !> Solves A x = b with a factored matrix; b is overwritten by x.
    pure subroutine solve(a, b)
        type(block_band_t), intent(in) :: a        !! factored matrix
        real(wp), intent(inout) :: b(:, :)         !! (m, n) right-hand side, then solution

        integer :: i, j, k

        ! L y = b, L with identity diagonal blocks.
        do i = 1, a%n
            do k = a%first_column(i), i - 1
                b(:, i) = b(:, i) - matmul(a%lower(:, :, a%row_start(i) + k - a%first_column(i)), &
                                           b(:, k))
            end do
        end do
        ! U x = y, by columns from the last.
        do j = a%n, 1, -1
            b(:, j) = matmul(a%diagonal(:, :, j), b(:, j))
            do k = a%first_row(j), j - 1
                b(:, k) = b(:, k) - matmul(a%upper(:, :, a%column_start(j) + k - a%first_row(j)), &
                                           b(:, j))
            end do
        end do
    end subroutine solve

    !> Inverse of a small matrix by Gauss-Jordan elimination with partial
    !> pivoting, in place: the row interchanges are undone at the end as
    !> interchanges of columns, in reverse order. `ok` is .false. if a pivot
    !> is not larger than 1e-14 times the largest entry of the matrix
    !> (singular to working precision); the inverse is then zero.
    pure subroutine invert_small(a, inverse, ok)
        real(wp), intent(in) :: a(:, :)            !! (m, m) matrix
        real(wp), intent(out) :: inverse(:, :)     !! (m, m) its inverse
        logical, intent(out) :: ok                 !! whether it is invertible

        real(wp) :: scale, pivot_value, factor, swap
        integer :: swaps(size(a, 1)), m, k, i, j, pivot

        m = size(a, 1)
        inverse = a
        scale = maxval(abs(a))
        ok = scale > 0.0_wp
        do k = 1, m
            if (.not. ok) exit
            pivot = k
            do i = k + 1, m
                if (abs(inverse(i, k)) > abs(inverse(pivot, k))) pivot = i
            end do
            swaps(k) = pivot
            ok = abs(inverse(pivot, k)) > 1.0e-14_wp*scale
            if (.not. ok) exit
            if (pivot /= k) then
                do j = 1, m
                    swap = inverse(k, j)
                    inverse(k, j) = inverse(pivot, j)
                    inverse(pivot, j) = swap
                end do
            end if
            pivot_value = inverse(k, k)
            inverse(k, k) = 1.0_wp
            inverse(k, :) = inverse(k, :)/pivot_value
            do i = 1, m
                if (i == k) cycle
                factor = inverse(i, k)
                inverse(i, k) = 0.0_wp
                inverse(i, :) = inverse(i, :) - factor*inverse(k, :)
            end do
        end do
        if (.not. ok) then
            inverse = 0.0_wp
            return
        end if
        do k = m, 1, -1
            if (swaps(k) == k) cycle
            do i = 1, m
                swap = inverse(i, k)
                inverse(i, k) = inverse(i, swaps(k))
                inverse(i, swaps(k)) = swap
            end do
        end do
    end subroutine invert_small

end module sod1d_block_banded
