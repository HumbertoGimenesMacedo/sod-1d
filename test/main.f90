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
    use test_quadrature, only: collect_quadrature
    use test_exact_riemann, only: collect_exact_riemann
    use test_shock_reflection, only: collect_shock_reflection
    use test_exact_averages, only: collect_exact_averages
    use test_shock_tube_relation, only: collect_shock_tube_relation
    use test_files, only: collect_files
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
                 new_testsuite("config_io", collect_config_io), &
                 new_testsuite("quadrature", collect_quadrature), &
                 new_testsuite("exact_riemann", collect_exact_riemann), &
                 new_testsuite("shock_reflection", collect_shock_reflection), &
                 new_testsuite("exact_averages", collect_exact_averages), &
                 new_testsuite("shock_tube_relation", collect_shock_tube_relation), &
                 new_testsuite("files", collect_files) &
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
