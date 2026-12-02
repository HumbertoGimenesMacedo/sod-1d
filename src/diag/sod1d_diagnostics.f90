!> Diagnostics of a solution: totals of the conservative variables, error
!> norms weighted by the widths of the cells, and smallest density and
!> pressure.
!>
!> For values e_j in cells of widths dx_j,
!>
!>     ||e||_1 = sum_j dx_j |e_j|,  ||e||_2 = (sum_j dx_j e_j^2)^(1/2),
!>     ||e||_inf = max_j |e_j|,
!>
!> the norms of L^1, L^2 and L^inf on the domain of the piecewise constant
!> function equal to e_j in cell j.
module sod1d_diagnostics
    use sod1d_kinds, only: wp
    use sod1d_eos_ideal_gas, only: pressure
    implicit none(type, external)
    private

    public :: totals, error_norms, minimum_density_pressure

contains

    !> Totals sum_j dx_j q(:, j) of the variables over the domain.
    pure function totals(q, widths) result(total)
        real(wp), intent(in) :: q(:, :)          !! (m, N) cell averages
        real(wp), intent(in) :: widths(:)        !! (N) widths of the cells
        real(wp) :: total(size(q, 1))            !! (m) totals

        integer :: j

        total = 0.0_wp
        do j = 1, size(widths)
            total = total + widths(j)*q(:, j)
        end do
    end function totals

    !> Norms 1, 2 and infinity of the errors w - w_exact: one row per norm and
    !> one column per variable.
    pure function error_norms(w, w_exact, widths) result(norms)
        real(wp), intent(in) :: w(:, :)          !! (m, N) computed values
        real(wp), intent(in) :: w_exact(:, :)    !! (m, N) exact values
        real(wp), intent(in) :: widths(:)        !! (N) widths of the cells
        real(wp) :: norms(3, size(w, 1))         !! (3, m) rows: L1, L2, L-infinity

        real(wp) :: e
        integer :: i, j

        norms = 0.0_wp
        do j = 1, size(widths)
            do i = 1, size(w, 1)
                e = abs(w(i, j) - w_exact(i, j))
                norms(1, i) = norms(1, i) + widths(j)*e
                norms(2, i) = norms(2, i) + widths(j)*e**2
                norms(3, i) = max(norms(3, i), e)
            end do
        end do
        norms(2, :) = sqrt(norms(2, :))
    end function error_norms

    !> Smallest density and smallest pressure over the cells.
    pure function minimum_density_pressure(q, gamma) result(minima)
        real(wp), intent(in) :: q(:, :)          !! (3, N) cell averages
        real(wp), intent(in) :: gamma            !! ratio of specific heats
        real(wp) :: minima(2)                    !! [min rho, min p]

        integer :: j

        minima = huge(1.0_wp)
        do j = 1, size(q, 2)
            minima(1) = min(minima(1), q(1, j))
            minima(2) = min(minima(2), pressure(q(:, j), gamma))
        end do
    end function minimum_density_pressure

end module sod1d_diagnostics
