!> Writer of JSON documents (RFC 8259), for the metadata of the runs.
!>
!> The writer emits one member per line, indented by two spaces per level of
!> nesting, and places the commas between the members itself:
!>
!>     call json%begin_object()
!>     call json%add_string("program", "sod1d")
!>     call json%add_reals("totals", [1.0_wp, 0.0_wp, 2.5_wp])
!>     call json%begin_array("snapshots")
!>     call json%begin_object()
!>     ...
!>     call json%end_object()
!>     call json%end_array()
!>     call json%end_object()
!>     call json%finish()
!>
!> Reals are written in the shortest form that reads back to the same value
!> (`format_real`), so that the metadata keep every digit; values that JSON
!> cannot represent (NaN and the infinities) are written as null.
module sod1d_json
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use sod1d_kinds, only: wp
    use sod1d_strings, only: string_t, format_integer, format_real
    implicit none(type, external)
    private

    public :: json_writer_t, json_string

    !> Deepest nesting of objects and arrays.
    integer, parameter :: max_depth = 32

    !> State of a document being written to a formatted sequential unit.
    type :: json_writer_t
        integer :: unit = -1                                !! unit to write to
        integer, private :: depth = 0                       !! current level of nesting
        logical, private :: has_members(0:max_depth) = .false.  !! items at each level
        character(len=:), allocatable, private :: pending   !! last line, not yet written
    contains
        procedure :: begin_object, end_object, begin_array, end_array
        procedure :: add_string, add_strings, add_real, add_reals, add_integer
        procedure :: add_logical, add_null
        procedure :: finish
    end type json_writer_t

contains

    !> Opens an object, as a member `key` or, without a key, as the document or
    !> an element of an array.
    subroutine begin_object(json, key)
        class(json_writer_t), intent(inout) :: json   !! writer
        character(len=*), intent(in), optional :: key  !! name of the member

        call open_container(json, "{", key)
    end subroutine begin_object

    !> Closes the innermost object.
    subroutine end_object(json)
        class(json_writer_t), intent(inout) :: json   !! writer

        call close_container(json, "}")
    end subroutine end_object

    !> Opens an array, as a member `key` or, without a key, as an element of an
    !> array.
    subroutine begin_array(json, key)
        class(json_writer_t), intent(inout) :: json   !! writer
        character(len=*), intent(in), optional :: key  !! name of the member

        call open_container(json, "[", key)
    end subroutine begin_array

    !> Closes the innermost array.
    subroutine end_array(json)
        class(json_writer_t), intent(inout) :: json   !! writer

        call close_container(json, "]")
    end subroutine end_array

    !> Member "key": "value".
    subroutine add_string(json, key, value)
        class(json_writer_t), intent(inout) :: json   !! writer
        character(len=*), intent(in) :: key           !! name of the member
        character(len=*), intent(in) :: value         !! text

        call add_item(json, json_string(key)//": "//json_string(value))
    end subroutine add_string

    !> Member "key": ["value", ...], on one line.
    subroutine add_strings(json, key, values)
        class(json_writer_t), intent(inout) :: json   !! writer
        character(len=*), intent(in) :: key           !! name of the member
        type(string_t), intent(in) :: values(:)       !! texts

        character(len=:), allocatable :: line
        integer :: k

        line = json_string(key)//": ["
        do k = 1, size(values)
            if (k > 1) line = line//", "
            line = line//json_string(values(k)%text)
        end do
        call add_item(json, line//"]")
    end subroutine add_strings

    !> Member "key": number, or null if the number is not finite.
    subroutine add_real(json, key, value)
        class(json_writer_t), intent(inout) :: json   !! writer
        character(len=*), intent(in) :: key           !! name of the member
        real(wp), intent(in) :: value                 !! number

        call add_item(json, json_string(key)//": "//json_number(value))
    end subroutine add_real

    !> Member "key": [number, ...], on one line.
    subroutine add_reals(json, key, values)
        class(json_writer_t), intent(inout) :: json   !! writer
        character(len=*), intent(in) :: key           !! name of the member
        real(wp), intent(in) :: values(:)             !! numbers

        character(len=:), allocatable :: line
        integer :: k

        line = json_string(key)//": ["
        do k = 1, size(values)
            if (k > 1) line = line//", "
            line = line//json_number(values(k))
        end do
        call add_item(json, line//"]")
    end subroutine add_reals

    !> Member "key": integer.
    subroutine add_integer(json, key, value)
        class(json_writer_t), intent(inout) :: json   !! writer
        character(len=*), intent(in) :: key           !! name of the member
        integer, intent(in) :: value                  !! integer

        call add_item(json, json_string(key)//": "//format_integer(value))
    end subroutine add_integer

    !> Member "key": true or false.
    subroutine add_logical(json, key, value)
        class(json_writer_t), intent(inout) :: json   !! writer
        character(len=*), intent(in) :: key           !! name of the member
        logical, intent(in) :: value                  !! value

        call add_item(json, json_string(key)//": "//trim(merge("true ", "false", value)))
    end subroutine add_logical

    !> Member "key": null.
    subroutine add_null(json, key)
        class(json_writer_t), intent(inout) :: json   !! writer
        character(len=*), intent(in) :: key           !! name of the member

        call add_item(json, json_string(key)//": null")
    end subroutine add_null

    !> Writes the last line of the document.
    subroutine finish(json)
        class(json_writer_t), intent(inout) :: json   !! writer

        call flush_pending(json)
    end subroutine finish

    !> Text of a JSON string: `text` between double quotes, with the quotes,
    !> the backslashes and the control characters escaped.
    pure function json_string(text) result(quoted)
        character(len=*), intent(in) :: text          !! text to quote
        character(len=:), allocatable :: quoted       !! JSON string

        character(len=*), parameter :: hex = "0123456789abcdef"
        integer :: i, code

        quoted = '"'
        do i = 1, len(text)
            code = iachar(text(i:i))
            select case (code)
            case (34)
                quoted = quoted//'\"'
            case (92)
                quoted = quoted//'\\'
            case (8)
                quoted = quoted//'\b'
            case (9)
                quoted = quoted//'\t'
            case (10)
                quoted = quoted//'\n'
            case (12)
                quoted = quoted//'\f'
            case (13)
                quoted = quoted//'\r'
            case (0:7, 11, 14:31)
                quoted = quoted//'\u00'//hex(code/16 + 1:code/16 + 1)// &
                         hex(mod(code, 16) + 1:mod(code, 16) + 1)
            case default
                quoted = quoted//text(i:i)
            end select
        end do
        quoted = quoted//'"'
    end function json_string

    !> Text of a JSON number, or null if `x` is not finite.
    pure function json_number(x) result(text)
        real(wp), intent(in) :: x
        character(len=:), allocatable :: text

        if (ieee_is_finite(x)) then
            text = format_real(x)
        else
            text = "null"
        end if
    end function json_number

    !> Starts an item of the current container on a new line, after a comma if
    !> it is not the first.
    subroutine add_item(json, text)
        class(json_writer_t), intent(inout) :: json
        character(len=*), intent(in) :: text

        if (json%has_members(json%depth)) json%pending = json%pending//","
        call flush_pending(json)
        json%pending = repeat("  ", json%depth)//text
        json%has_members(json%depth) = .true.
    end subroutine add_item

    !> Opens a container whose first line is `bracket`, after the key if any.
    subroutine open_container(json, bracket, key)
        class(json_writer_t), intent(inout) :: json
        character(len=1), intent(in) :: bracket
        character(len=*), intent(in), optional :: key

        if (present(key)) then
            call add_item(json, json_string(key)//": "//bracket)
        else
            call add_item(json, bracket)
        end if
        json%depth = min(json%depth + 1, max_depth)
        json%has_members(json%depth) = .false.
    end subroutine open_container

    !> Closes the innermost container with `bracket`: on the line of its
    !> opening if it is empty, and on a line of its own otherwise.
    subroutine close_container(json, bracket)
        class(json_writer_t), intent(inout) :: json
        character(len=1), intent(in) :: bracket

        if (json%has_members(json%depth)) then
            call flush_pending(json)
            json%depth = max(json%depth - 1, 0)
            json%pending = repeat("  ", json%depth)//bracket
        else
            json%depth = max(json%depth - 1, 0)
            json%pending = json%pending//bracket
        end if
    end subroutine close_container

    !> Writes the pending line, if any.
    subroutine flush_pending(json)
        class(json_writer_t), intent(inout) :: json

        if (.not. allocated(json%pending)) return
        write (json%unit, '(a)') json%pending
        deallocate (json%pending)
    end subroutine flush_pending

end module sod1d_json
