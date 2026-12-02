!> List of messages, used to report every problem found in an input at once
!> instead of stopping at the first one.
module sod1d_messages
    use sod1d_strings, only: string_t, append_string
    implicit none(type, external)
    private

    public :: message_list_t

    !> Messages in the order in which they were added.
    type :: message_list_t
        type(string_t), allocatable :: items(:)  !! messages
    contains
        procedure :: add => message_list_add
        procedure :: count => message_list_count
        procedure :: get => message_list_get
    end type message_list_t

contains

    !> Appends `text` to the list.
    pure subroutine message_list_add(self, text)
        class(message_list_t), intent(inout) :: self  !! list
        character(len=*), intent(in) :: text          !! message to append

        call append_string(self%items, text)
    end subroutine message_list_add

    !> Number of messages in the list.
    pure function message_list_count(self) result(n)
        class(message_list_t), intent(in) :: self  !! list
        integer :: n                               !! number of messages

        n = 0
        if (allocated(self%items)) n = size(self%items)
    end function message_list_count

    !> Message number `i`, 1 <= i <= count().
    pure function message_list_get(self, i) result(text)
        class(message_list_t), intent(in) :: self  !! list
        integer, intent(in) :: i                   !! position of the message
        character(len=:), allocatable :: text      !! message

        text = self%items(i)%text
    end function message_list_get

end module sod1d_messages
