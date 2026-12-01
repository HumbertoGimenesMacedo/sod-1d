!> Tests for the version module.
module test_version
    use testdrive, only: new_unittest, unittest_type, error_type, check, skip_test
    use sod1d_version, only: version_major, version_minor, version_patch, version_string
    implicit none(type, external)
    private

    public :: collect_version

contains

    !> Collects the tests of this suite.
    subroutine collect_version(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

        testsuite = [ &
                    new_unittest("version string matches its components", test_components), &
                    new_unittest("version matches fpm.toml", test_manifest) &
                    ]
    end subroutine collect_version

    !> The version string is `major.minor.patch` built from the integer parameters.
    subroutine test_components(error)
        type(error_type), allocatable, intent(out) :: error

        character(len=64) :: expected

        write (expected, '(i0, ".", i0, ".", i0)') version_major, version_minor, version_patch
        call check(error, version_string, trim(expected))
    end subroutine test_components

    !> The version string is the `version` field of `fpm.toml`.
    !>
    !> `fpm test` runs from the project root, where `fpm.toml` is found; the test
    !> is skipped when the manifest is not in the working directory.
    subroutine test_manifest(error)
        type(error_type), allocatable, intent(out) :: error

        character(len=512) :: line
        character(len=:), allocatable :: manifest_version
        integer :: unit, stat, first_quote, last_quote

        open (newunit=unit, file="fpm.toml", status="old", action="read", iostat=stat)
        if (stat /= 0) then
            call skip_test(error, "fpm.toml is not in the working directory")
            return
        end if

        manifest_version = ""
        do
            read (unit, '(a)', iostat=stat) line
            if (stat /= 0) exit
            line = adjustl(line)
            if (index(line, "version") /= 1) cycle
            first_quote = index(line, '"')
            last_quote = index(line, '"', back=.true.)
            if (first_quote > 0 .and. last_quote > first_quote) then
                manifest_version = line(first_quote + 1:last_quote - 1)
                exit
            end if
        end do
        close (unit)

        call check(error, manifest_version, version_string, &
                   "the version in fpm.toml differs from sod1d_version")
    end subroutine test_manifest

end module test_version
