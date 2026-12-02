!> Version of the sod1d package.
!>
!> The version follows semantic versioning (major.minor.patch) and must match
!> the `version` field of `fpm.toml`; the test suite checks both.
module sod1d_version
    implicit none(type, external)
    private

    public :: version_major, version_minor, version_patch, version_string

    !> Major version: incremented on incompatible changes.
    integer, parameter :: version_major = 0

    !> Minor version: incremented when features are added.
    integer, parameter :: version_minor = 3

    !> Patch version: incremented on bug fixes.
    integer, parameter :: version_patch = 0

    !> Version in the form `major.minor.patch`.
    character(len=*), parameter :: version_string = "0.3.0"

end module sod1d_version
