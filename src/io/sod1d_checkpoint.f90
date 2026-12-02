!> Checkpoints: files from which a run continues exactly as if it had not
!> stopped (`sod1d run FILE --restart CHECKPOINT`).
!>
!> A checkpoint is a binary file with stream access, in the byte order of the
!> machine that wrote it. Its contents, in order:
!>
!> | Contents                                                  | Type                  |
!> |-----------------------------------------------------------|-----------------------|
!> | "SOD1DCHK"                                                | 8 characters          |
!> | version of the format, 3                                  | int32                 |
!> | length L of the configuration                             | int32                 |
!> | configuration, as the text of an input file               | L characters          |
!> | N, steps taken, halvings, Newton iterations, most Newton  | 6 int32               |
!> | iterations of a step, number S of snapshots               |                       |
!> | time reached, largest CFL number                          | 2 real64              |
!> | cell averages q(3, N)                                     | 3N real64             |
!> | initial totals (3), boundary flux integral (3), minima (2) | 8 real64             |
!> | fixed states of the Dirichlet boundaries (3, 2)           | 6 real64              |
!> | per snapshot: index, step, 1 if it has errors, else 0     | 3 int32               |
!> | per snapshot: time, errors (3, 3), totals (3), flux (3)   | 16 real64             |
!>
!> The values are those of `sod1d_run_record`: dimensionless, except the
!> times and the errors of the snapshots. The file is written under a
!> temporary name and then renamed, so that a run stopped while writing leaves
!> the previous checkpoint intact. Format 1, of version 0.1.0, had no totals
!> and fluxes in the snapshots; format 2, of version 0.2.0, no Newton
!> iterations.
module sod1d_checkpoint
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use sod1d_kinds, only: wp
    use sod1d_strings, only: format_integer
    use sod1d_run_record, only: run_record_t
    use sod1d_filesystem, only: replace_file
    implicit none(type, external)
    private

    public :: checkpoint_t, write_checkpoint, read_checkpoint

    !> First bytes of a checkpoint and version of its format.
    character(len=*), parameter :: magic = "SOD1DCHK"
    integer(int32), parameter :: format_version = 3_int32

    !> Largest sizes accepted when reading, against corrupted files.
    integer, parameter :: max_text = 1048576, max_cells = 1000000000, &
                          max_snapshots = 100000000

    !> Contents of a checkpoint.
    type :: checkpoint_t
        character(len=:), allocatable :: config_text  !! configuration of the run
        type(run_record_t) :: record                  !! counters and accumulated quantities
        real(wp), allocatable :: q(:, :)              !! (3, N) dimensionless cell averages
        real(wp) :: fixed_states(3, 2) = 0.0_wp       !! Dirichlet states at x_min and x_max
    end type checkpoint_t

contains

    !> Writes a checkpoint; `status` is 0 on success, and otherwise `message`
    !> tells what failed.
    subroutine write_checkpoint(filename, checkpoint, status, message)
        character(len=*), intent(in) :: filename                !! file to write
        type(checkpoint_t), intent(in) :: checkpoint            !! contents
        integer, intent(out) :: status                          !! 0 on success
        character(len=:), allocatable, intent(out) :: message   !! description of a failure

        character(len=512) :: msg
        character(len=:), allocatable :: temporary
        integer :: unit, k, n_snapshots

        message = ""
        temporary = trim(filename)//".tmp"
        n_snapshots = 0
        if (allocated(checkpoint%record%snapshots)) n_snapshots = size(checkpoint%record%snapshots)

        open (newunit=unit, file=temporary, status="replace", action="write", &
              access="stream", form="unformatted", iostat=status, iomsg=msg)
        if (status /= 0) then
            message = trim(msg)
            return
        end if
        associate (record => checkpoint%record)
            write (unit, iostat=status, iomsg=msg) magic, format_version, &
                int(len(checkpoint%config_text), int32), checkpoint%config_text, &
                int(size(checkpoint%q, 2), int32), int(record%steps, int32), &
                int(record%halvings, int32), int(record%newton_iterations, int32), &
                int(record%largest_newton, int32), int(n_snapshots, int32), &
                real(record%t, real64), real(record%max_cfl, real64), &
                real(checkpoint%q, real64), real(record%initial_totals, real64), &
                real(record%boundary_flux, real64), real(record%minima, real64), &
                real(checkpoint%fixed_states, real64)
            do k = 1, n_snapshots
                if (status /= 0) exit
                associate (snapshot => record%snapshots(k))
                    write (unit, iostat=status, iomsg=msg) int(snapshot%index, int32), &
                        int(snapshot%step, int32), int(merge(1, 0, snapshot%has_errors), int32), &
                        real(snapshot%time, real64), real(snapshot%errors, real64), &
                        real(snapshot%totals, real64), real(snapshot%boundary_flux, real64)
                end associate
            end do
        end associate
        if (status /= 0) then
            message = trim(msg)
            close (unit, status="delete")
            return
        end if
        close (unit, iostat=status, iomsg=msg)
        if (status /= 0) then
            message = trim(msg)
            return
        end if

        call replace_file(temporary, filename, status)
        if (status /= 0) message = "cannot rename "//temporary//" (error "// &
                                   format_integer(status)//")"
    end subroutine write_checkpoint

    !> Reads a checkpoint; `status` is 0 on success, and otherwise `message`
    !> tells what is wrong with the file.
    subroutine read_checkpoint(filename, checkpoint, status, message)
        character(len=*), intent(in) :: filename                !! file to read
        type(checkpoint_t), intent(out) :: checkpoint           !! contents
        integer, intent(out) :: status                          !! 0 on success
        character(len=:), allocatable, intent(out) :: message   !! description of a failure

        character(len=512) :: msg
        character(len=len(magic)) :: head
        integer(int32) :: version, text_length, sizes(6), counters(3)
        real(real64) :: scalars(2), values(16)
        real(real64), allocatable :: cells(:, :)
        real(real64) :: accumulated(8), fixed(3, 2)
        integer :: unit, k

        message = ""
        open (newunit=unit, file=filename, status="old", action="read", access="stream", &
              form="unformatted", iostat=status, iomsg=msg)
        if (status /= 0) then
            message = trim(msg)
            return
        end if

        read (unit, iostat=status) head, version
        if (status /= 0 .or. head /= magic) then
            call fail("it is not a checkpoint of sod1d")
            return
        end if
        if (version /= format_version) then
            call fail("its format "//format_integer(int(version))// &
                      " is not the format "//format_integer(int(format_version))// &
                      " of this version of sod1d")
            return
        end if

        read (unit, iostat=status) text_length
        if (status == 0 .and. (text_length < 0 .or. text_length > max_text)) status = -1
        if (status /= 0) then
            call fail("the configuration is damaged")
            return
        end if
        allocate (character(len=text_length) :: checkpoint%config_text)
        read (unit, iostat=status) checkpoint%config_text, sizes
        if (status == 0 .and. (sizes(1) < 1 .or. sizes(1) > max_cells .or. &
                               any(sizes(2:5) < 0) .or. &
                               sizes(6) < 0 .or. sizes(6) > max_snapshots)) status = -1
        if (status /= 0) then
            call fail("the counters are damaged")
            return
        end if

        allocate (cells(3, sizes(1)))
        read (unit, iostat=status) scalars, cells, accumulated, fixed
        if (status /= 0) then
            call fail("the file is shorter than its counters say")
            return
        end if
        associate (record => checkpoint%record)
            record%steps = int(sizes(2))
            record%halvings = int(sizes(3))
            record%newton_iterations = int(sizes(4))
            record%largest_newton = int(sizes(5))
            record%t = real(scalars(1), wp)
            record%max_cfl = real(scalars(2), wp)
            checkpoint%q = real(cells, wp)
            record%initial_totals = real(accumulated(1:3), wp)
            record%boundary_flux = real(accumulated(4:6), wp)
            record%minima = real(accumulated(7:8), wp)
            checkpoint%fixed_states = real(fixed, wp)

            allocate (record%snapshots(sizes(6)))
            do k = 1, int(sizes(6))
                read (unit, iostat=status) counters, values
                if (status /= 0) then
                    call fail("the file is shorter than its counters say")
                    return
                end if
                record%snapshots(k)%index = int(counters(1))
                record%snapshots(k)%step = int(counters(2))
                record%snapshots(k)%has_errors = counters(3) /= 0
                record%snapshots(k)%time = real(values(1), wp)
                record%snapshots(k)%errors = reshape(real(values(2:10), wp), [3, 3])
                record%snapshots(k)%totals = real(values(11:13), wp)
                record%snapshots(k)%boundary_flux = real(values(14:16), wp)
            end do
        end associate
        close (unit)

    contains

        !> Closes the file and reports a damaged or foreign checkpoint.
        subroutine fail(reason)
            character(len=*), intent(in) :: reason

            close (unit)
            message = "cannot restart from "//trim(filename)//": "//reason
            if (status == 0) status = -1
        end subroutine fail

    end subroutine read_checkpoint

end module sod1d_checkpoint
