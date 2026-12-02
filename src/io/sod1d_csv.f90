!> CSV files of solutions.
!>
!> A solution file has the header `x,rho,u,p` and one line per cell: the cell
!> centre, the density, the velocity and the pressure, with 17 significant
!> digits (edit descriptor ES24.16E3), so that the values read back exactly.
module sod1d_csv
    use sod1d_kinds, only: wp
    implicit none(type, external)
    private

    public :: write_solution_csv, read_solution_csv

    !> Longest message of the run-time library.
    integer, parameter :: msg_len = 512

contains

    !> Writes the primitive states `w(:, j)` at the positions `x(j)`.
    subroutine write_solution_csv(filename, x, w, status, message)
        character(len=*), intent(in) :: filename             !! file to write
        real(wp), intent(in) :: x(:)                         !! positions
        real(wp), intent(in) :: w(:, :)                      !! (3, size(x)) states [rho, u, p]
        integer, intent(out) :: status                       !! 0 on success
        character(len=:), allocatable, intent(out) :: message  !! error message, if any

        character(len=msg_len) :: msg
        integer :: unit, j

        message = ""
        open (newunit=unit, file=filename, status="replace", action="write", &
              iostat=status, iomsg=msg)
        if (status /= 0) then
            message = trim(msg)
            return
        end if
        write (unit, '(a)', iostat=status, iomsg=msg) "x,rho,u,p"
        do j = 1, size(x)
            if (status /= 0) exit
            write (unit, '(a)', iostat=status, iomsg=msg) number(x(j))//","// &
                number(w(1, j))//","//number(w(2, j))//","//number(w(3, j))
        end do
        if (status /= 0) message = trim(msg)
        close (unit)
    end subroutine write_solution_csv

    !> Reads a file written by `write_solution_csv`, or any CSV table whose
    !> first line is a header and whose lines hold four numbers x, rho, u, p.
    subroutine read_solution_csv(filename, x, w, status, message)
        character(len=*), intent(in) :: filename                !! file to read
        real(wp), allocatable, intent(out) :: x(:)              !! positions
        real(wp), allocatable, intent(out) :: w(:, :)           !! (3, size(x)) states
        integer, intent(out) :: status                          !! 0 on success
        character(len=:), allocatable, intent(out) :: message   !! error message, if any

        character(len=msg_len) :: msg
        character(len=512) :: line
        real(wp) :: values(4)
        integer :: unit, n, j

        message = ""
        open (newunit=unit, file=filename, status="old", action="read", iostat=status, &
              iomsg=msg)
        if (status /= 0) then
            message = trim(msg)
            return
        end if

        ! Count the lines after the header.
        n = -1
        do
            read (unit, '(a)', iostat=status) line
            if (status /= 0) exit
            if (len_trim(line) > 0) n = n + 1
        end do
        n = max(n, 0)
        allocate (x(n), w(3, n))

        rewind (unit)
        read (unit, '(a)', iostat=status, iomsg=msg)
        do j = 1, n
            if (status /= 0) exit
            read (unit, *, iostat=status, iomsg=msg) values
            x(j) = values(1)
            w(:, j) = values(2:4)
        end do
        if (status /= 0) message = trim(msg)
        close (unit)
    end subroutine read_solution_csv

    !> A number with 17 significant digits, without leading blanks.
    pure function number(value) result(text)
        real(wp), intent(in) :: value
        character(len=:), allocatable :: text

        character(len=24) :: buffer

        write (buffer, '(es24.16e3)') value
        text = trim(adjustl(buffer))
    end function number

end module sod1d_csv
