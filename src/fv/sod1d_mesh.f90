!> Meshes of the interval [x_min, x_max] into N cells.
!>
!> The faces are x_j = X(j / N), j = 0, ..., N, for a mapping X of [0, 1] onto
!> [x_min, x_max]:
!>
!> - uniform spacing, X(s) = x_min + L s;
!> - sine spacing, X(s) = x_min + L (s + alpha sin(2 pi s) / (2 pi)), whose
!>   cells have widths close to (L / N) (1 + alpha cos(2 pi s)): for
!>   0 < alpha < 1 the cells at the centre are smaller than those at the ends
!>   by the factor (1 - alpha) / (1 + alpha), and for -1 < alpha < 0 larger.
!>
!> L = x_max - x_min. Cell j is [x_(j-1), x_j], with centre and width
!> computed from its faces; the end faces are x_min and x_max exactly.
module sod1d_mesh
    use sod1d_kinds, only: wp
    implicit none(type, external)
    private

    public :: mesh_t, build_mesh

    !> Kinds of spacing.
    integer, parameter, public :: spacing_uniform = 1, spacing_sine = 2

    !> Faces, centres and widths of the cells.
    type :: mesh_t
        integer :: n = 0                      !! number of cells
        real(wp), allocatable :: faces(:)     !! (0:n) faces x_0 < ... < x_n
        real(wp), allocatable :: centres(:)   !! (n) centres of the cells
        real(wp), allocatable :: widths(:)    !! (n) widths of the cells
    end type mesh_t

contains

    !> Mesh of [x_min, x_max] into n cells with the given spacing.
    pure subroutine build_mesh(x_min, x_max, n, spacing, stretching, mesh)
        real(wp), intent(in) :: x_min          !! left end
        real(wp), intent(in) :: x_max          !! right end, x_max > x_min
        integer, intent(in) :: n               !! number of cells, n >= 1
        integer, intent(in) :: spacing         !! spacing_uniform or spacing_sine
        real(wp), intent(in) :: stretching     !! alpha of the sine spacing, |alpha| < 1
        type(mesh_t), intent(out) :: mesh      !! mesh

        real(wp), parameter :: two_pi = 2.0_wp*acos(-1.0_wp)
        real(wp) :: s
        integer :: j

        mesh%n = n
        allocate (mesh%faces(0:n), mesh%centres(n), mesh%widths(n))
        do j = 0, n
            s = real(j, wp)/real(n, wp)
            if (spacing == spacing_sine) s = s + stretching*sin(two_pi*s)/two_pi
            mesh%faces(j) = x_min + (x_max - x_min)*s
        end do
        mesh%faces(0) = x_min
        mesh%faces(n) = x_max
        mesh%centres = 0.5_wp*(mesh%faces(0:n - 1) + mesh%faces(1:n))
        mesh%widths = mesh%faces(1:n) - mesh%faces(0:n - 1)
    end subroutine build_mesh

end module sod1d_mesh
