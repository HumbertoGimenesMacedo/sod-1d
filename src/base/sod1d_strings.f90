!> String utilities: a container for strings of any length, conversion to
!> lowercase, quoting, and the formatting of numbers for input files and
!> messages.
module sod1d_strings
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
    use sod1d_kinds, only: wp
    implicit none(type, external)
    private

    public :: string_t, append_string
    public :: to_lower, quote, format_integer, format_real, format_rounded
    public :: snapshot_label

    !> A string of any length, for arrays of strings of different lengths.
    type :: string_t
        character(len=:), allocatable :: text  !! contents
    end type string_t

contains

    !> Appends a copy of `text` to `list`.
    !>
    !> The strings already in the list are moved, not copied, to the enlarged
    !> array. The obvious `list = [list, string_t(text)]` loses the strings with
    !> gfortran 13, so it is not used.
    pure subroutine append_string(list, text)
        type(string_t), allocatable, intent(inout) :: list(:)  !! list to enlarge
        character(len=*), intent(in) :: text                  !! string to append

        type(string_t), allocatable :: grown(:)
        integer :: k, n

        n = 0
        if (allocated(list)) n = size(list)
        allocate (grown(n + 1))
        do k = 1, n
            call move_alloc(list(k)%text, grown(k)%text)
        end do
        grown(n + 1)%text = text
        call move_alloc(grown, list)
    end subroutine append_string

    !> Copy of `s` with the letters A to Z converted to lowercase.
    pure function to_lower(s) result(lower)
        character(len=*), intent(in) :: s  !! string to convert
        character(len=len(s)) :: lower     !! converted string

        integer :: i, code

        lower = s
        do i = 1, len(s)
            code = iachar(s(i:i))
            if (code >= iachar("A") .and. code <= iachar("Z")) lower(i:i) = achar(code + 32)
        end do
    end function to_lower

    !> `s` between double quotes, with each double quote inside doubled, as a
    !> Fortran character constant: say "hi" gives "say ""hi""".
    pure function quote(s) result(quoted)
        character(len=*), intent(in) :: s     !! string to quote
        character(len=:), allocatable :: quoted  !! quoted string

        integer :: i

        quoted = '"'
        do i = 1, len(s)
            if (s(i:i) == '"') then
                quoted = quoted//'""'
            else
                quoted = quoted//s(i:i)
            end if
        end do
        quoted = quoted//'"'
    end function quote

    !> Decimal representation of an integer.
    pure function format_integer(i) result(s)
        integer, intent(in) :: i              !! integer to format
        character(len=:), allocatable :: s    !! its representation

        character(len=24) :: buffer

        write (buffer, '(i0)') i
        s = trim(buffer)
    end function format_integer

    !> Shortest decimal representation of `x` that reads back as `x`.
    !>
    !> Magnitudes in [1e-5, 1e7) are written in positional notation (1.4, 0.125,
    !> 2000.0) and the others in scientific notation (1.0e-10, 6.02e23); the
    !> non-finite values are written as NaN, Infinity and -Infinity. The number
    !> of significant digits is the smallest, from 1 to 17, whose decimal value
    !> rounds back to `x`.
    pure function format_real(x) result(s)
        real(wp), intent(in) :: x             !! number to format
        character(len=:), allocatable :: s    !! its representation

        character(len=40) :: buffer
        character(len=16) :: edit
        character(len=:), allocatable :: digits, largest_digits
        real(wp) :: y
        integer :: d, n, e, largest_exponent, stat

        if (ieee_is_nan(x)) then
            s = "NaN"
            return
        else if (.not. ieee_is_finite(x)) then
            s = merge("Infinity ", "-Infinity", x > 0.0_wp)
            s = trim(s)
            return
        else if (abs(x) <= 0.0_wp) then
            s = "0.0"
            return
        end if

        ! Digits of the largest finite number: a candidate above them would
        ! overflow when read back, so it is skipped.
        write (buffer, '(es40.16e4)') huge(1.0_wp)
        call split_scientific(buffer, largest_digits, largest_exponent)

        ! Scientific form d.ddd...E+eeee with the fewest digits that read back
        ! as |x|; 17 digits always do.
        do d = 1, 17
            write (edit, '("(es40.", i0, "e4)")') d - 1
            write (buffer, edit) abs(x)
            call split_scientific(buffer, digits, e)
            if (e == largest_exponent .and. d < 17) then
                if (digits//repeat("0", 17 - d) > largest_digits) cycle
            end if
            read (buffer, *, iostat=stat) y
            if (stat == 0 .and. abs(y - abs(x)) <= 0.0_wp) exit
        end do

        ! Significant digits without trailing zeros (at least one digit).
        n = len(digits)
        do while (n > 1 .and. digits(n:n) == "0")
            n = n - 1
        end do
        digits = digits(1:n)

        if (e >= -5 .and. e < 7) then
            if (e < 0) then
                s = "0."//repeat("0", -e - 1)//digits
            else if (n > e + 1) then
                s = digits(1:e + 1)//"."//digits(e + 2:n)
            else
                s = digits//repeat("0", e + 1 - n)//".0"
            end if
        else if (n > 1) then
            s = digits(1:1)//"."//digits(2:n)//"e"//format_integer(e)
        else
            s = digits//".0e"//format_integer(e)
        end if

        if (x < 0.0_wp) s = "-"//s
    end function format_real

    !> `x` rounded to `digits` significant digits, written in the form of
    !> `format_real`: 0.1234568 for 0.12345678 and 7 digits. For messages and
    !> progress lines, where the full precision is noise.
    pure function format_rounded(x, digits) result(s)
        real(wp), intent(in) :: x             !! number to format
        integer, intent(in) :: digits         !! significant digits, 1 to 17
        character(len=:), allocatable :: s    !! its representation

        character(len=40) :: buffer, largest
        character(len=16) :: edit
        character(len=:), allocatable :: rounded_digits, largest_digits
        real(wp) :: rounded
        integer :: d, e, largest_exponent

        if (.not. ieee_is_finite(x)) then
            s = format_real(x)
            return
        end if
        d = min(max(digits, 1), 17)
        write (edit, '("(es40.", i0, "e4)")') d - 1
        write (buffer, edit) abs(x)

        ! Rounding up the largest numbers would overflow when read back; they
        ! are written with every digit instead.
        call split_scientific(buffer, rounded_digits, e)
        write (largest, '(es40.16e4)') huge(1.0_wp)
        call split_scientific(largest, largest_digits, largest_exponent)
        if (e == largest_exponent .and. d < 17) then
            if (rounded_digits//repeat("0", 17 - d) > largest_digits) then
                s = format_real(x)
                return
            end if
        end if

        read (buffer, *) rounded
        s = format_real(sign(rounded, x))
    end function format_rounded

    !> Label of snapshot k of the snapshots 0 to n: k with leading zeros, with
    !> at least four digits and as many as n has (0007 for n = 100, 00007 for
    !> n = 10000), so that the files sort in the order of time.
    pure function snapshot_label(k, n) result(label)
        integer, intent(in) :: k                  !! index of the snapshot, 0 <= k <= n
        integer, intent(in) :: n                  !! index of the last snapshot
        character(len=:), allocatable :: label    !! label

        label = format_integer(k)
        label = repeat("0", max(0, max(4, len(format_integer(n))) - len(label)))//label
    end function snapshot_label

    !> Significant digits and decimal exponent of a number written with the
    !> edit descriptor ES: "1.2345E+0003" gives "12345" and 3.
    pure subroutine split_scientific(text, digits, exponent)
        character(len=*), intent(in) :: text                !! number in ES form
        character(len=:), allocatable, intent(out) :: digits  !! significant digits
        integer, intent(out) :: exponent                    !! decimal exponent

        character(len=len(text)) :: trimmed
        integer :: position

        trimmed = adjustl(text)
        position = index(trimmed, "E")
        read (trimmed(position + 1:), *) exponent
        digits = trimmed(1:1)//trimmed(3:position - 1)
    end subroutine split_scientific

end module sod1d_strings
