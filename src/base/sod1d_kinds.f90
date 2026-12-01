!> Kind parameters of the package.
module sod1d_kinds
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none(type, external)
    private

    public :: wp

    !> Working precision of every real variable (IEEE double precision).
    integer, parameter :: wp = real64

end module sod1d_kinds
