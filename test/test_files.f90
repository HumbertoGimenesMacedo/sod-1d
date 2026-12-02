!> Tests for the creation of folders, the names of files and the CSV files.
module test_files
    use sod1d_kinds, only: wp
    use sod1d_filesystem, only: make_folders, file_stem
    use sod1d_csv, only: write_solution_csv, read_solution_csv
    use testdrive, only: new_unittest, unittest_type, error_type, test_failed, check
    use test_utils, only: check_close
    implicit none(type, external)
    private

    public :: collect_files

    !> Folder for the files of these tests, inside the build folder of fpm.
    character(len=*), parameter :: scratch = "build/sod1d_test_files"

contains

    !> Collects the tests of this suite.
    subroutine collect_files(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

        testsuite = [ &
                    new_unittest("names of files without folders and extension", test_stem), &
                    new_unittest("nested folders", test_folders), &
                    new_unittest("solutions written and read back exactly", test_csv), &
                    new_unittest("failures are reported", test_failures) &
                    ]
    end subroutine collect_files

    !> "cases/sod.nml" gives "sod"; only the last extension is removed.
    subroutine test_stem(error)
        type(error_type), allocatable, intent(out) :: error

        call check(error, file_stem("cases/sod.nml")//" "//file_stem("a.b/c.d.nml")//" "// &
                   file_stem("noext")//" "//file_stem("dir\file.txt")//" "// &
                   file_stem(".hidden"), "sod c.d noext file .hidden")
    end subroutine test_stem

    !> Creates folders with their parents; creating them again is not an error.
    subroutine test_folders(error)
        type(error_type), allocatable, intent(out) :: error

        integer :: status, unit
        logical :: exists

        call make_folders(scratch//"/a/b/c", status)
        call check(error, status, 0)
        if (allocated(error)) return
        call make_folders(scratch//"/a/b/c", status)
        call check(error, status, 0)
        if (allocated(error)) return
        open (newunit=unit, file=scratch//"/a/b/c/probe.txt", status="replace", iostat=status)
        call check(error, status, 0, "cannot write in the new folder")
        if (allocated(error)) return
        close (unit)
        inquire (file=scratch//"/a/b/c/probe.txt", exist=exists)
        if (.not. exists) call test_failed(error, "the file in the new folder does not exist")
    end subroutine test_folders

    !> The 17 significant digits read back as the same numbers.
    subroutine test_csv(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp) :: x(4), w(3, 4)
        real(wp), allocatable :: x_read(:), w_read(:, :)
        character(len=:), allocatable :: message
        integer :: status

        x = [0.0_wp, 1.0_wp/3.0_wp, -2.5e-300_wp, 7.0e12_wp]
        w = reshape([1.0_wp, 0.0_wp, 1.0_wp, 0.1_wp, -0.2_wp, 0.3_wp, huge(1.0_wp), &
                     tiny(1.0_wp), -1.0e-10_wp, 2.0_wp/7.0_wp, 1.0e5_wp, 6.0e-11_wp], [3, 4])
        call make_folders(scratch, status)
        call write_solution_csv(scratch//"/solution.csv", x, w, status, message)
        call check(error, status, 0, message)
        if (allocated(error)) return
        call read_solution_csv(scratch//"/solution.csv", x_read, w_read, status, message)
        call check(error, status, 0, message)
        if (allocated(error)) return
        call check(error, size(x_read), 4)
        if (allocated(error)) return
        call check_close(error, x_read, x, 0.0_wp, 0.0_wp, "positions read back")
        if (allocated(error)) return
        call check_close(error, w_read, w, 0.0_wp, 0.0_wp, "states read back")
    end subroutine test_csv

    !> A folder below a file cannot be created, and a file in a missing folder
    !> cannot be written; both failures are reported.
    subroutine test_failures(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp) :: x(1), w(3, 1)
        character(len=:), allocatable :: message
        integer :: status, unit

        call make_folders(scratch, status)
        open (newunit=unit, file=scratch//"/plain_file", status="replace")
        close (unit)
        call make_folders(scratch//"/plain_file/below", status)
        if (status == 0) then
            call test_failed(error, "a folder was created below a file")
            return
        end if

        x = 0.0_wp
        w = 1.0_wp
        call write_solution_csv(scratch//"/missing/folder/solution.csv", x, w, status, message)
        if (status == 0 .or. len(message) == 0) &
            call test_failed(error, "writing in a missing folder was not reported")
    end subroutine test_failures

end module test_files
