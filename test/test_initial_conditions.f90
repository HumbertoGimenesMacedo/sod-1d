!> Tests for the initial cell averages.
module test_initial_conditions
    use sod1d_kinds, only: wp
    use sod1d_eos_ideal_gas, only: conservative_from_primitive
    use sod1d_quadrature, only: gauss_legendre
    use sod1d_mesh, only: mesh_t, build_mesh, spacing_uniform, spacing_sine
    use sod1d_diagnostics, only: totals
    use sod1d_initial_conditions, only: initial_averages, density_wave_averages, &
                                        problem_riemann, problem_woodward_colella, &
                                        problem_shu_osher, problem_density_wave
    use testdrive, only: new_unittest, unittest_type, error_type
    use test_utils, only: check_close
    implicit none(type, external)
    private

    public :: collect_initial_conditions

    real(wp), parameter :: gamma = 1.4_wp
    real(wp), parameter :: sod_left(3) = [1.0_wp, 0.0_wp, 1.0_wp]
    real(wp), parameter :: sod_right(3) = [0.125_wp, 0.0_wp, 0.1_wp]

contains

    !> Collects the tests of this suite.
    subroutine collect_initial_conditions(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

        testsuite = [ &
                    new_unittest("Riemann problem: cell cut by x0", test_riemann_cut), &
                    new_unittest("Riemann problem: x0 on a face", test_riemann_on_face), &
                    new_unittest("Riemann problem: totals linear in x0", test_riemann_totals), &
                    new_unittest("Woodward-Colella blast wave", test_woodward_colella), &
                    new_unittest("Shu-Osher, against quadrature", test_shu_osher), &
                    new_unittest("density wave, against quadrature", test_density_wave) &
                    ]
    end subroutine collect_initial_conditions

    !> Cells away from x0 hold the states exactly; the cell that contains x0
    !> holds the average weighted by the fractions of the cell on each side.
    subroutine test_riemann_cut(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp) :: q(3, 4), q_left(3), q_right(3)

        q_left = conservative_from_primitive(sod_left, gamma)
        q_right = conservative_from_primitive(sod_right, gamma)
        call initial_averages(problem_riemann, [0.0_wp, 0.25_wp, 0.5_wp, 0.75_wp, 1.0_wp], &
                              0.6_wp, sod_left, sod_right, gamma, q)
        call check_close(error, q(:, [1, 2, 4]), reshape([q_left, q_left, q_right], [3, 3]), &
                         0.0_wp, 0.0_wp, "cells not cut")
        if (allocated(error)) return
        call check_close(error, q(:, 3), 0.4_wp*q_left + 0.6_wp*q_right, 1.0e-15_wp, &
                         0.0_wp, "cell cut by x0")
    end subroutine test_riemann_cut

    !> With x0 on a face no cell mixes the states.
    subroutine test_riemann_on_face(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp) :: q(3, 4), q_left(3), q_right(3)

        q_left = conservative_from_primitive(sod_left, gamma)
        q_right = conservative_from_primitive(sod_right, gamma)
        call initial_averages(problem_riemann, [0.0_wp, 0.25_wp, 0.5_wp, 0.75_wp, 1.0_wp], &
                              0.5_wp, sod_left, sod_right, gamma, q)
        call check_close(error, q, reshape([q_left, q_left, q_right, q_right], [3, 4]), &
                         0.0_wp, 0.0_wp, "averages")
    end subroutine test_riemann_on_face

    !> The totals are the integrals (x0 - x_min) q_L + (x_max - x0) q_R of the
    !> initial data, on uniform and sine meshes and for x0 inside a cell and on
    !> a face: the averages depend continuously and linearly on x0.
    subroutine test_riemann_totals(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), parameter :: positions(*) = [0.5_wp, 0.31_wp, 0.317_wp, 0.9999_wp]
        type(mesh_t) :: mesh
        real(wp) :: q(3, 40), q_left(3), q_right(3)
        integer :: spacing, k

        q_left = conservative_from_primitive([1.0_wp, 0.75_wp, 1.0_wp], gamma)
        q_right = conservative_from_primitive([0.125_wp, -0.2_wp, 0.1_wp], gamma)
        do spacing = spacing_uniform, spacing_sine
            call build_mesh(0.0_wp, 1.0_wp, 40, spacing, merge(0.0_wp, 0.4_wp, &
                                                               spacing == spacing_uniform), mesh)
            do k = 1, size(positions)
                call initial_averages(problem_riemann, mesh%faces, positions(k), &
                                      [1.0_wp, 0.75_wp, 1.0_wp], [0.125_wp, -0.2_wp, 0.1_wp], &
                                      gamma, q)
                call check_close(error, totals(q, mesh%widths), positions(k)*q_left + &
                                 (1.0_wp - positions(k))*q_right, 1.0e-14_wp, 1.0e-15_wp, &
                                 "totals")
                if (allocated(error)) return
            end do
        end do
    end subroutine test_riemann_totals

    !> Three states at rest, p = 1000, 0.01 and 100, split at x_min + L/10 and
    !> x_min + 9L/10, here on [2, 12] with faces at the splits.
    subroutine test_woodward_colella(error)
        type(error_type), allocatable, intent(out) :: error

        type(mesh_t) :: mesh
        real(wp) :: q(3, 50)

        call build_mesh(2.0_wp, 12.0_wp, 50, spacing_uniform, 0.0_wp, mesh)
        call initial_averages(problem_woodward_colella, mesh%faces, 0.0_wp, sod_left, &
                              sod_right, gamma, q)
        call check_close(error, q(:, 3), [1.0_wp, 0.0_wp, 1000.0_wp/(gamma - 1.0_wp)], &
                         1.0e-14_wp, 0.0_wp, "left state")
        if (allocated(error)) return
        call check_close(error, q(:, 25), [1.0_wp, 0.0_wp, 0.01_wp/(gamma - 1.0_wp)], &
                         1.0e-14_wp, 0.0_wp, "middle state")
        if (allocated(error)) return
        call check_close(error, q(:, 48), [1.0_wp, 0.0_wp, 100.0_wp/(gamma - 1.0_wp)], &
                         1.0e-14_wp, 0.0_wp, "right state")
        if (allocated(error)) return
        call check_close(error, totals(q, mesh%widths), &
                         [10.0_wp, 0.0_wp, (1000.0_wp + 8.0_wp*0.01_wp + 100.0_wp)/ &
                          (gamma - 1.0_wp)], 1.0e-14_wp, 1.0e-15_wp, "totals")
    end subroutine test_woodward_colella

    !> The averages of [3.857143, 2.629369, 10.33333] left of x0 and of
    !> [1 + 0.2 sin(5x), 0, 1] right of it, against the 8-point Gauss-Legendre
    !> rule on each side of x0, on a sine mesh with x0 inside a cell.
    subroutine test_shu_osher(error)
        type(error_type), allocatable, intent(out) :: error

        type(mesh_t) :: mesh
        real(wp) :: q(3, 60), expected(3, 60), q_left(3), nodes(8), weights(8)
        real(wp) :: a, b, rho_mean
        real(wp), parameter :: x0 = -4.03_wp
        integer :: j

        call gauss_legendre(8, nodes, weights)
        q_left = conservative_from_primitive([3.857143_wp, 2.629369_wp, 10.33333_wp], gamma)
        call build_mesh(-5.0_wp, 5.0_wp, 60, spacing_sine, 0.3_wp, mesh)
        call initial_averages(problem_shu_osher, mesh%faces, x0, sod_left, sod_right, gamma, q)
        do j = 1, 60
            a = max(mesh%faces(j - 1), x0)
            b = mesh%faces(j)
            rho_mean = 0.0_wp
            if (b > a) rho_mean = 0.5_wp*sum(weights*(1.0_wp + 0.2_wp* &
                                                      sin(5.0_wp*(a + 0.5_wp*(b - a)* &
                                                                  (nodes + 1.0_wp)))))
            expected(:, j) = (max(min(x0, b) - mesh%faces(j - 1), 0.0_wp)*q_left + &
                              max(b - a, 0.0_wp)*[rho_mean, 0.0_wp, 1.0_wp/(gamma - 1.0_wp)])/ &
                             mesh%widths(j)
        end do
        call check_close(error, q, expected, 1.0e-13_wp, 1.0e-14_wp, "averages")
    end subroutine test_shu_osher

    !> The averages of 1 + 0.2 sin(2 pi (x - x_min - t) / L) with u = 1 and
    !> p = 1, against quadrature, at t = 0 (as initial data) and at t = 0.3;
    !> the total mass is L at every time.
    subroutine test_density_wave(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), parameter :: two_pi = 2.0_wp*acos(-1.0_wp), times(2) = [0.0_wp, 0.3_wp]
        type(mesh_t) :: mesh
        real(wp) :: q(3, 30), expected(3, 30), nodes(8), weights(8), rho, a, b
        integer :: j, k

        call gauss_legendre(8, nodes, weights)
        call build_mesh(1.0_wp, 3.0_wp, 30, spacing_sine, -0.5_wp, mesh)
        do k = 1, size(times)
            if (k == 1) then
                call initial_averages(problem_density_wave, mesh%faces, 0.0_wp, sod_left, &
                                      sod_right, gamma, q)
            else
                q = density_wave_averages(mesh%faces, times(k), gamma)
            end if
            do j = 1, 30
                a = mesh%faces(j - 1)
                b = mesh%faces(j)
                rho = 0.5_wp*sum(weights*(1.0_wp + 0.2_wp* &
                                          sin(two_pi*(a + 0.5_wp*(b - a)*(nodes + 1.0_wp) - &
                                                      1.0_wp - times(k))/2.0_wp)))
                expected(:, j) = [rho, rho, 1.0_wp/(gamma - 1.0_wp) + 0.5_wp*rho]
            end do
            call check_close(error, q, expected, 1.0e-13_wp, 1.0e-14_wp, "averages")
            if (allocated(error)) return
            call check_close(error, totals(q(1:1, :), mesh%widths), [2.0_wp], 1.0e-14_wp, &
                             0.0_wp, "total mass")
            if (allocated(error)) return
        end do
    end subroutine test_density_wave

end module test_initial_conditions
