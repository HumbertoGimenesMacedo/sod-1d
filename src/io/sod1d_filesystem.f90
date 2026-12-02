!> Operations on folders and file names.
!>
!> Standard Fortran cannot create a folder, so `make_folders` calls a small C
!> function (`sod1d_filesystem.c`) through the C interoperability of Fortran.
module sod1d_filesystem
    use, intrinsic :: iso_c_binding, only: c_char, c_int, c_null_char
    implicit none(type, external)
    private

    public :: make_folders, file_stem

    interface
        !> C function: creates a folder and its parents; 0 or errno.
        function c_make_folders(path) bind(c, name="sod1d_make_folders") result(code)
            import :: c_char, c_int
            character(kind=c_char), intent(in) :: path(*)
            integer(c_int) :: code
        end function c_make_folders
    end interface

contains

    !> Creates the folder `path` and its missing parents, like `mkdir -p`;
    !> `status` is 0 on success and the error number of the system otherwise.
    !> An existing folder is not an error.
    subroutine make_folders(path, status)
        character(len=*), intent(in) :: path     !! folder to create
        integer, intent(out) :: status           !! 0 on success

        status = int(c_make_folders(trim(path)//c_null_char))
    end subroutine make_folders

    !> Name of a file without its folders and its extension:
    !> "cases/sod.nml" gives "sod".
    pure function file_stem(path) result(stem)
        character(len=*), intent(in) :: path     !! file name
        character(len=:), allocatable :: stem    !! name without folders and extension

        integer :: slash, dot

        slash = max(index(path, "/", back=.true.), index(path, "\", back=.true.))
        stem = trim(path(slash + 1:))
        dot = index(stem, ".", back=.true.)
        if (dot > 1) stem = stem(1:dot - 1)
    end function file_stem

end module sod1d_filesystem
