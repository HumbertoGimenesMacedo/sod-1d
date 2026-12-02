!> Test driver: runs every test suite and fails if any test fails.
program tester
    use, intrinsic :: iso_fortran_env, only: error_unit
    use testdrive, only: run_testsuite, new_testsuite, testsuite_type
    use test_version, only: collect_version
    use test_smooth_ops, only: collect_smooth_ops
    use test_eos_ideal_gas, only: collect_eos_ideal_gas
    use test_euler_physics, only: collect_euler_physics
    use test_strings, only: collect_strings
    use test_nondim, only: collect_nondim
    use test_config, only: collect_config
    use test_config_io, only: collect_config_io
    implicit none(type, external)

    type(testsuite_type), allocatable :: testsuites(:)
    integer :: stat, suite
    character(len=*), parameter :: fmt = '("#", *(1x, a))'

    stat = 0

    testsuites = [ &
                 new_testsuite("version", collect_version), &
                 new_testsuite("smooth_ops", collect_smooth_ops), &
                 new_testsuite("eos_ideal_gas", collect_eos_ideal_gas), &
                 new_testsuite("euler_physics", collect_euler_physics), &
                 new_testsuite("strings", collect_strings), &
                 new_testsuite("nondim", collect_nondim), &
                 new_testsuite("config", collect_config), &
                 new_testsuite("config_io", collect_config_io) &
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
