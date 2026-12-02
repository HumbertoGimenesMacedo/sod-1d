!> Operations on folders, files and file names.
!>
!> Standard Fortran can neither create a folder nor rename a file, so
!> `make_folders` and `replace_file` call small C functions
!> (`sod1d_filesystem.c`) through the C interoperability of Fortran.
module sod1d_filesystem
    use, intrinsic :: iso_c_binding, only: c_char, c_int, c_null_char
    implicit none(type, external)
    private

    public :: make_folders, replace_file, file_stem

    interface
        !> C function: creates a folder and its parents; 0 or errno.
        function c_make_folders(path) bind(c, name="sod1d_make_folders") result(code)
            import :: c_char, c_int
            character(kind=c_char), intent(in) :: path(*)
            integer(c_int) :: code
        end function c_make_folders

        !> C function: renames a file, replacing the target; 0 or the error.
        function c_replace_file(source, target) bind(c, name="sod1d_replace_file") &
            result(code)
            import :: c_char, c_int
            character(kind=c_char), intent(in) :: source(*)
            character(kind=c_char), intent(in) :: target(*)
            integer(c_int) :: code
        end function c_replace_file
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

    !> Renames the file `source` to `target`, replacing `target` if it exists,
    !> in one operation of the system, so that a reader of `target` finds
    !> either the old file or the complete new one; `status` is 0 on success
    !> and the error number of the system otherwise.
    subroutine replace_file(source, target, status)
        character(len=*), intent(in) :: source   !! file to rename
        character(len=*), intent(in) :: target   !! new name
        integer, intent(out) :: status           !! 0 on success

        status = int(c_replace_file(trim(source)//c_null_char, trim(target)//c_null_char))
    end subroutine replace_file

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
