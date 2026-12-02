!> Tests for the meshes.
module test_mesh
    use sod1d_kinds, only: wp
    use sod1d_mesh, only: mesh_t, build_mesh, spacing_uniform, spacing_sine
    use testdrive, only: new_unittest, unittest_type, error_type, check, test_failed
    use test_utils, only: check_close
    implicit none(type, external)
    private

    public :: collect_mesh

contains

    !> Collects the tests of this suite.
    subroutine collect_mesh(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

        testsuite = [ &
                    new_unittest("uniform mesh", test_uniform), &
                    new_unittest("sine mesh: ends, order and total length", test_sine_basic), &
                    new_unittest("sine mesh: widths follow 1 + alpha cos(2 pi s)", &
                                 test_sine_widths), &
                    new_unittest("one cell", test_one_cell) &
                    ]
    end subroutine collect_mesh

    !> Faces j L / N from x_min, centres at the midpoints, equal widths, and
    !> the ends exactly at x_min and x_max.
    subroutine test_uniform(error)
        type(error_type), allocatable, intent(out) :: error

        type(mesh_t) :: mesh
        integer :: j

        call build_mesh(-1.0_wp, 3.0_wp, 8, spacing_uniform, 0.0_wp, mesh)
        call check(error, mesh%n, 8)
        if (allocated(error)) return
        call check_close(error, mesh%faces, [(-1.0_wp + 0.5_wp*real(j, wp), j=0, 8)], &
                         1.0e-15_wp, 1.0e-15_wp, "faces")
        if (allocated(error)) return
        call check_close(error, mesh%widths, spread(0.5_wp, 1, 8), 1.0e-14_wp, 0.0_wp, &
                         "widths")
        if (allocated(error)) return
        call check_close(error, mesh%centres, 0.5_wp*(mesh%faces(0:7) + mesh%faces(1:8)), &
                         0.0_wp, 0.0_wp, "centres")
        if (allocated(error)) return
        if (.not. (mesh%faces(0) == -1.0_wp .and. mesh%faces(8) == 3.0_wp)) &
            call test_failed(error, "the end faces are not x_min and x_max exactly")
    end subroutine test_uniform

    !> For |alpha| < 1 the faces increase from x_min to x_max exactly, and the
    !> widths add up to the length of the domain.
    subroutine test_sine_basic(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), parameter :: alphas(*) = [0.9_wp, 0.3_wp, -0.6_wp]
        type(mesh_t) :: mesh
        integer :: k

        do k = 1, size(alphas)
            call build_mesh(0.0_wp, 2.0_wp, 50, spacing_sine, alphas(k), mesh)
            if (.not. (mesh%faces(0) == 0.0_wp .and. mesh%faces(50) == 2.0_wp)) then
                call test_failed(error, "the end faces are not x_min and x_max exactly")
                return
            end if
            if (any(mesh%widths <= 0.0_wp)) then
                call test_failed(error, "the faces do not increase")
                return
            end if
            call check_close(error, sum(mesh%widths), 2.0_wp, 1.0e-14_wp, 0.0_wp, &
                             "sum of the widths")
            if (allocated(error)) return
        end do
    end subroutine test_sine_basic

    !> The width of cell j is close to (L / N) (1 + alpha cos(2 pi s_j)) at the
    !> midpoint s_j = (j - 1/2) / N: the cells at the ends and at the centre
    !> have the relative widths 1 + alpha and 1 - alpha.
    subroutine test_sine_widths(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), parameter :: two_pi = 2.0_wp*acos(-1.0_wp), alpha = 0.5_wp
        integer, parameter :: n = 400
        type(mesh_t) :: mesh
        real(wp) :: expected(n)
        integer :: j

        call build_mesh(-1.0_wp, 1.0_wp, n, spacing_sine, alpha, mesh)
        do j = 1, n
            expected(j) = (2.0_wp/real(n, wp))* &
                          (1.0_wp + alpha*cos(two_pi*(real(j, wp) - 0.5_wp)/real(n, wp)))
        end do
        ! The midpoint rule for the width errs by O(1 / N^2) relative.
        call check_close(error, mesh%widths, expected, 1.0e-4_wp, 0.0_wp, "widths")
        if (allocated(error)) return
        call check_close(error, mesh%widths(n/2)/mesh%widths(1), &
                         (1.0_wp - alpha)/(1.0_wp + alpha), 1.0e-4_wp, 0.0_wp, &
                         "ratio of the widths at the centre and at the end")
        if (allocated(error)) return

        call build_mesh(-1.0_wp, 1.0_wp, n, spacing_sine, -alpha, mesh)
        if (.not. mesh%widths(n/2) > mesh%widths(1)) &
            call test_failed(error, "with alpha < 0 the cells at the centre are not larger")
    end subroutine test_sine_widths

    !> A mesh of one cell is the domain.
    subroutine test_one_cell(error)
        type(error_type), allocatable, intent(out) :: error

        type(mesh_t) :: mesh

        call build_mesh(2.0_wp, 5.0_wp, 1, spacing_sine, 0.4_wp, mesh)
        call check_close(error, [mesh%faces, mesh%centres, mesh%widths], &
                         [2.0_wp, 5.0_wp, 3.5_wp, 3.0_wp], 0.0_wp, 0.0_wp, "faces, centre, width")
    end subroutine test_one_cell

end module test_mesh
