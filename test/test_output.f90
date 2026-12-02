!> Tests for the outputs of a run: the JSON writer, the checkpoints, the
!> replacement of files and the timers.
module test_output
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
    use sod1d_kinds, only: wp
    use sod1d_strings, only: string_t
    use sod1d_json, only: json_writer_t, json_string
    use sod1d_run_record, only: snapshot_record_t, add_snapshot
    use sod1d_checkpoint, only: checkpoint_t, write_checkpoint, read_checkpoint
    use sod1d_filesystem, only: make_folders, replace_file
    use sod1d_timer, only: timer_t
    use testdrive, only: new_unittest, unittest_type, error_type, check, test_failed
    use test_utils, only: check_close
    implicit none(type, external)
    private

    public :: collect_output

    !> Folder for the files of these tests, inside the build folder of fpm.
    character(len=*), parameter :: scratch = "build/sod1d_test_output"

contains

    !> Collects the tests of this suite.
    subroutine collect_output(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

        testsuite = [ &
                    new_unittest("JSON strings", test_json_strings), &
                    new_unittest("JSON document", test_json_document), &
                    new_unittest("checkpoints read back exactly", test_checkpoint_round_trip), &
                    new_unittest("damaged checkpoints are rejected", test_checkpoint_damaged), &
                    new_unittest("files replaced", test_replace_file), &
                    new_unittest("timers", test_timers) &
                    ]
    end subroutine collect_output

    !> Quotes, backslashes and control characters are escaped.
    subroutine test_json_strings(error)
        type(error_type), allocatable, intent(out) :: error

        call check(error, json_string('say "hi"\now'), '"say \"hi\"\\now"')
        if (allocated(error)) return
        call check(error, json_string("tab"//achar(9)//"line"//achar(10)//"bell"//achar(7)), &
                   '"tab\tline\nbell\u0007"')
    end subroutine test_json_strings

    !> Members of every kind, nested and empty containers, and null for the
    !> numbers that JSON cannot represent.
    subroutine test_json_document(error)
        type(error_type), allocatable, intent(out) :: error

        character(len=*), parameter :: expected(*) = [character(len=40) :: &
                                                      '{', &
                                                      '  "name": "sod1d",', &
                                                      '  "count": 3,', &
                                                      '  "ok": true,', &
                                                      '  "values": [0.5, null, 1.0e-20],', &
                                                      '  "tags": ["a", "b"],', &
                                                      '  "empty": {},', &
                                                      '  "list": [', &
                                                      '    {', &
                                                      '      "x": null,', &
                                                      '      "y": null', &
                                                      '    },', &
                                                      '    []', &
                                                      '  ]', &
                                                      '}']
        type(json_writer_t) :: json
        character(len=80) :: line
        integer :: k, stat

        open (newunit=json%unit, status="scratch", action="readwrite", form="formatted")
        call json%begin_object()
        call json%add_string("name", "sod1d")
        call json%add_integer("count", 3)
        call json%add_logical("ok", .true.)
        call json%add_reals("values", [0.5_wp, ieee_value(1.0_wp, ieee_quiet_nan), 1.0e-20_wp])
        call json%add_strings("tags", [string_t("a"), string_t("b")])
        call json%begin_object("empty")
        call json%end_object()
        call json%begin_array("list")
        call json%begin_object()
        call json%add_null("x")
        call json%add_real("y", ieee_value(1.0_wp, ieee_positive_inf))
        call json%end_object()
        call json%begin_array()
        call json%end_array()
        call json%end_array()
        call json%end_object()
        call json%finish()

        rewind (json%unit)
        do k = 1, size(expected)
            read (json%unit, '(a)', iostat=stat) line
            if (stat /= 0) then
                call test_failed(error, "the document has fewer lines than expected")
                exit
            end if
            if (trim(line) /= trim(expected(k))) then
                call test_failed(error, "line "//trim(expected(k)), "got "//trim(line))
                exit
            end if
        end do
        if (.not. allocated(error)) then
            read (json%unit, '(a)', iostat=stat) line
            if (stat == 0) call test_failed(error, "the document has extra lines")
        end if
        close (json%unit)
    end subroutine test_json_document

    !> A checkpoint read back holds the same values, bit for bit.
    subroutine test_checkpoint_round_trip(error)
        type(error_type), allocatable, intent(out) :: error

        type(checkpoint_t) :: written, read_back
        type(snapshot_record_t) :: snapshot
        character(len=:), allocatable :: message
        integer :: status, k

        written%config_text = "&mesh"//new_line("a")//"    n_cells = 5"//new_line("a")//"/"
        written%record%steps = 123
        written%record%halvings = 2
        written%record%newton_iterations = 456
        written%record%largest_newton = 9
        written%record%t = 1.0_wp/3.0_wp
        written%record%max_cfl = 0.8_wp
        written%record%initial_totals = [1.0_wp, -2.0e-300_wp, 3.5_wp]
        written%record%boundary_flux = [0.1_wp, 0.2_wp, huge(1.0_wp)]
        written%record%minima = [tiny(1.0_wp), 7.0_wp]
        written%q = reshape([(real(k, wp)/7.0_wp, k=1, 15)], [3, 5])
        written%fixed_states = reshape([(1.0_wp/real(k, wp), k=1, 6)], [3, 2])
        do k = 0, 1
            snapshot%index = k
            snapshot%step = 60*k
            snapshot%time = 0.1_wp*real(k, wp)
            snapshot%has_errors = k == 1
            snapshot%errors = real(k, wp)/3.0_wp
            snapshot%totals = [1.0_wp, -1.0_wp/3.0_wp, 2.5_wp]*real(k + 1, wp)
            snapshot%boundary_flux = [0.0_wp, 1.0e-300_wp, -7.0_wp]*real(k + 1, wp)
            call add_snapshot(written%record, snapshot)
        end do

        call make_folders(scratch, status)
        call write_checkpoint(scratch//"/checkpoint.bin", written, status, message)
        call check(error, status, 0, message)
        if (allocated(error)) return
        call read_checkpoint(scratch//"/checkpoint.bin", read_back, status, message)
        call check(error, status, 0, message)
        if (allocated(error)) return

        call check(error, read_back%config_text == written%config_text, "configuration")
        if (allocated(error)) return
        call check(error, read_back%record%steps == 123 .and. read_back%record%halvings == 2 &
                   .and. read_back%record%newton_iterations == 456 .and. &
                   read_back%record%largest_newton == 9 .and. &
                   size(read_back%record%snapshots) == 2, "counters")
        if (allocated(error)) return
        call check_close(error, [read_back%record%t, read_back%record%max_cfl, &
                                 read_back%record%initial_totals, &
                                 read_back%record%boundary_flux, read_back%record%minima], &
                         [written%record%t, written%record%max_cfl, &
                          written%record%initial_totals, written%record%boundary_flux, &
                          written%record%minima], 0.0_wp, 0.0_wp, "accumulated values")
        if (allocated(error)) return
        call check_close(error, read_back%q, written%q, 0.0_wp, 0.0_wp, "cell averages")
        if (allocated(error)) return
        call check_close(error, read_back%fixed_states, written%fixed_states, 0.0_wp, 0.0_wp, &
                         "fixed states")
        if (allocated(error)) return
        associate (s => read_back%record%snapshots(2))
            call check(error, s%index == 1 .and. s%step == 60 .and. s%has_errors .and. &
                       .not. read_back%record%snapshots(1)%has_errors, "snapshot counters")
            if (allocated(error)) return
            call check_close(error, [s%time, reshape(s%errors, [9]), s%totals, s%boundary_flux], &
                             [0.1_wp, spread(1.0_wp/3.0_wp, 1, 9), &
                              2.0_wp*[1.0_wp, -1.0_wp/3.0_wp, 2.5_wp], &
                              2.0_wp*[0.0_wp, 1.0e-300_wp, -7.0_wp]], 0.0_wp, 0.0_wp, &
                             "snapshot values")
        end associate
    end subroutine test_checkpoint_round_trip

    !> A file that is not a checkpoint, a truncated checkpoint and a missing
    !> file are reported.
    subroutine test_checkpoint_damaged(error)
        type(error_type), allocatable, intent(out) :: error

        type(checkpoint_t) :: written, read_back
        character(len=:), allocatable :: message
        character(len=1), allocatable :: bytes(:)
        integer :: status, unit, size_bytes

        call make_folders(scratch, status)
        open (newunit=unit, file=scratch//"/not_a_checkpoint.bin", status="replace", &
              form="formatted")
        write (unit, '(a)') "&mesh n_cells = 5 /"
        close (unit)
        call read_checkpoint(scratch//"/not_a_checkpoint.bin", read_back, status, message)
        call check(error, status /= 0 .and. index(message, "not a checkpoint") > 0, &
                   "a text file was accepted")
        if (allocated(error)) return

        written%config_text = "&time t_final = 1.0 /"
        written%q = reshape(spread(1.0_wp, 1, 30), [3, 10])
        call write_checkpoint(scratch//"/full.bin", written, status, message)
        call check(error, status, 0, message)
        if (allocated(error)) return
        open (newunit=unit, file=scratch//"/full.bin", access="stream", form="unformatted", &
              status="old", action="read")
        inquire (unit=unit, size=size_bytes)
        allocate (bytes(size_bytes - 9))
        read (unit) bytes
        close (unit)
        open (newunit=unit, file=scratch//"/truncated.bin", access="stream", &
              form="unformatted", status="replace", action="write")
        write (unit) bytes
        close (unit)
        call read_checkpoint(scratch//"/truncated.bin", read_back, status, message)
        call check(error, status /= 0 .and. index(message, "shorter") > 0, &
                   "a truncated checkpoint was accepted")
        if (allocated(error)) return

        call read_checkpoint(scratch//"/missing.bin", read_back, status, message)
        call check(error, status /= 0 .and. len(message) > 0, "a missing file was accepted")
    end subroutine test_checkpoint_damaged

    !> A file renamed over another replaces it, and the source disappears.
    subroutine test_replace_file(error)
        type(error_type), allocatable, intent(out) :: error

        character(len=16) :: line
        integer :: status, unit
        logical :: exists

        call make_folders(scratch, status)
        open (newunit=unit, file=scratch//"/target.txt", status="replace")
        write (unit, '(a)') "old"
        close (unit)
        open (newunit=unit, file=scratch//"/source.txt", status="replace")
        write (unit, '(a)') "new"
        close (unit)
        call replace_file(scratch//"/source.txt", scratch//"/target.txt", status)
        call check(error, status, 0, "replacement failed")
        if (allocated(error)) return
        inquire (file=scratch//"/source.txt", exist=exists)
        if (exists) call test_failed(error, "the source still exists")
        if (allocated(error)) return
        open (newunit=unit, file=scratch//"/target.txt", status="old", action="read")
        read (unit, '(a)') line
        close (unit)
        call check(error, trim(line), "new")
        if (allocated(error)) return

        call replace_file(scratch//"/does_not_exist.txt", scratch//"/target.txt", status)
        call check(error, status /= 0, "renaming a missing file was not reported")
    end subroutine test_replace_file

    !> A timer adds the intervals between start and stop; extra calls to start
    !> or stop are ignored.
    subroutine test_timers(error)
        type(error_type), allocatable, intent(out) :: error

        type(timer_t) :: timer
        real(wp) :: x
        integer :: k

        call timer%stop()
        call check(error, timer%intervals, 0)
        if (allocated(error)) return
        x = 0.0_wp
        call timer%start()
        call timer%start()
        do k = 1, 100000
            x = x + sqrt(real(k, wp))
        end do
        call timer%stop()
        call timer%start()
        call timer%stop()
        call check(error, timer%intervals, 2)
        if (allocated(error)) return
        call check(error, timer%wall >= 0.0_wp .and. timer%cpu >= 0.0_wp .and. x > 0.0_wp, &
                   "negative times")
    end subroutine test_timers

end module test_output
