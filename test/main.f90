!> Test driver: runs every test suite and fails if any test fails.
program tester
    use, intrinsic :: iso_fortran_env, only: error_unit
    use testdrive, only: run_testsuite, new_testsuite, testsuite_type
    use test_version, only: collect_version
    implicit none(type, external)

    type(testsuite_type), allocatable :: testsuites(:)
    integer :: stat, suite
    character(len=*), parameter :: fmt = '("#", *(1x, a))'

    stat = 0

    testsuites = [ &
                 new_testsuite("version", collect_version) &
                 ]

    do suite = 1, size(testsuites)
        write (error_unit, fmt) "Testing:", testsuites(suite)%name
        call run_testsuite(testsuites(suite)%collect, error_unit, stat)
    end do

    if (stat > 0) then
        write (error_unit, '(i0, 1x, a)') stat, "test(s) failed"
        error stop 1
    end if
end program tester
