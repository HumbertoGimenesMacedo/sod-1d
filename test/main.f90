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
    use test_mesh, only: collect_mesh
    use test_boundary, only: collect_boundary
    use test_initial_conditions, only: collect_initial_conditions
    use test_numerical_flux, only: collect_numerical_flux
    use test_spatial_operator, only: collect_spatial_operator
    use test_diagnostics, only: collect_diagnostics
    use test_output, only: collect_output
    use test_simulation, only: collect_simulation
    use test_toro, only: collect_toro
    use test_reconstruction, only: collect_reconstruction
    use test_second_order, only: collect_second_order
    use test_block_banded, only: collect_block_banded
    use test_implicit, only: collect_implicit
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
                 new_testsuite("files", collect_files), &
                 new_testsuite("mesh", collect_mesh), &
                 new_testsuite("boundary", collect_boundary), &
                 new_testsuite("initial_conditions", collect_initial_conditions), &
                 new_testsuite("numerical_flux", collect_numerical_flux), &
                 new_testsuite("spatial_operator", collect_spatial_operator), &
                 new_testsuite("reconstruction", collect_reconstruction), &
                 new_testsuite("diagnostics", collect_diagnostics), &
                 new_testsuite("output", collect_output), &
                 new_testsuite("simulation", collect_simulation), &
                 new_testsuite("toro", collect_toro), &
                 new_testsuite("second_order", collect_second_order), &
                 new_testsuite("block_banded", collect_block_banded), &
                 new_testsuite("implicit", collect_implicit) &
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
