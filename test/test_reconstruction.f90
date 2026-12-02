!> Tests for the slope limiters, the MUSCL reconstruction and the
!> positivity limiter.
module test_reconstruction
    use sod1d_kinds, only: wp
    use sod1d_eos_ideal_gas, only: conservative_from_primitive, pressure
    use sod1d_mesh, only: mesh_t, build_mesh, spacing_uniform, spacing_sine
    use sod1d_limiters, only: limited_slope, limiter_kind, limiter_is_smooth, &
                              limiter_van_albada, limiter_minmod, limiter_mc, limiter_superbee, &
                              limiter_van_leer
    use sod1d_reconstruction, only: reconstruction_options_t, reconstruct, &
                                    reconstruction_kind, variables_kind, reconstruction_muscl, &
                                    variables_conservative, variables_primitive, &
                                    variables_characteristic
    use sod1d_positivity, only: limit_positivity, positivity_threshold
    use testdrive, only: new_unittest, unittest_type, error_type, check, test_failed
    use test_utils, only: check_close
    implicit none(type, external)
    private

    public :: collect_reconstruction

    real(wp), parameter :: gamma = 1.4_wp
    integer, parameter :: limiters(5) = [limiter_van_albada, limiter_minmod, limiter_mc, &
                                         limiter_superbee, limiter_van_leer]

contains

    !> Collects the tests of this suite.
    subroutine collect_reconstruction(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

        testsuite = [ &
                    new_unittest("names of limiters, reconstructions and variables", test_names), &
                    new_unittest("limiters: symmetry, linear data, extrema", test_limiters), &
                    new_unittest("limiters: values", test_limiter_values), &
                    new_unittest("MUSCL reconstructs linear data exactly", test_linear_data), &
                    new_unittest("positivity limiter leaves admissible states", test_untouched), &
                    new_unittest("positivity limiter restores the bounds", test_bounds), &
                    new_unittest("smooth positivity limiter: not weaker", test_smooth_limiter), &
                    new_unittest("MUSCL face states near vacuum", test_near_vacuum), &
                    new_unittest("MUSCL does not depend on the scale", test_scale) &
                    ]
    end subroutine collect_reconstruction

    !> The names of the input map to the constants, and only the van Albada
    !> limiter is smooth.
    subroutine test_names(error)
        type(error_type), allocatable, intent(out) :: error

        call check(error, all([limiter_kind("van_albada"), limiter_kind("minmod"), &
                               limiter_kind("mc"), limiter_kind("superbee"), &
                               limiter_kind("van_leer")] == limiters) .and. &
                   limiter_kind("koren") == 0, "names of the limiters")
        if (allocated(error)) return
        call check(error, limiter_is_smooth(limiter_van_albada) .and. &
                   .not. (limiter_is_smooth(limiter_minmod) .or. limiter_is_smooth(limiter_mc) &
                          .or. limiter_is_smooth(limiter_superbee) .or. &
                          limiter_is_smooth(limiter_van_leer)), "smooth limiters")
        if (allocated(error)) return
        call check(error, reconstruction_kind("muscl") == reconstruction_muscl .and. &
                   reconstruction_kind("weno") == 0, "names of the reconstructions")
        if (allocated(error)) return
        call check(error, variables_kind("conservative") == variables_conservative .and. &
                   variables_kind("primitive") == variables_primitive .and. &
                   variables_kind("characteristic") == variables_characteristic .and. &
                   variables_kind("entropy") == 0, "names of the variables")
    end subroutine test_names

    !> Every limiter is symmetric and returns a for a = b; the classic ones
    !> vanish at extrema (a b <= 0). The van Albada slope is
    !> (a + b) (a b + e^2) / (a^2 + b^2 + 2 e^2), at most |a + b| / 2 in
    !> magnitude at an extremum.
    subroutine test_limiters(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), parameter :: pairs(2, 6) = reshape([1.0_wp, 2.0_wp, -0.3_wp, -5.0_wp, &
                                                      2.0_wp, -1.0_wp, 0.0_wp, 3.0_wp, &
                                                      -4.0_wp, 0.5_wp, 7.0_wp, 7.0e-3_wp], &
                                                     [2, 6])
        real(wp) :: a, b, e2
        integer :: i, k

        do i = 1, size(limiters)
            e2 = merge(1.0e-4_wp, 0.0_wp, limiters(i) == limiter_van_albada)
            do k = 1, size(pairs, 2)
                a = pairs(1, k)
                b = pairs(2, k)
                call check_close(error, limited_slope(a, b, limiters(i), e2), &
                                 limited_slope(b, a, limiters(i), e2), 1.0e-15_wp, 0.0_wp, &
                                 "symmetry")
                if (allocated(error)) return
                call check_close(error, limited_slope(a, a, limiters(i), e2), a, 1.0e-15_wp, &
                                 0.0_wp, "linear data")
                if (allocated(error)) return
                if (a*b <= 0.0_wp) then
                    if (limiters(i) == limiter_van_albada) then
                        if (abs(limited_slope(a, b, limiters(i), e2)) > &
                            0.5_wp*abs(a + b)*(1.0_wp + 1.0e-15_wp)) &
                            call test_failed(error, "van Albada slope at an extremum")
                    else if (limited_slope(a, b, limiters(i), e2) /= 0.0_wp) then
                        call test_failed(error, "classic limiter at an extremum")
                    end if
                    if (allocated(error)) return
                end if
            end do
        end do
    end subroutine test_limiters

    !> Values of the limiters for the slopes 1 and 2, and 1 and 4.
    subroutine test_limiter_values(error)
        type(error_type), allocatable, intent(out) :: error

        call check_close(error, limited_slope(1.0_wp, 2.0_wp, limiters, 0.0_wp), &
                         [6.0_wp/5.0_wp, 1.0_wp, 1.5_wp, 2.0_wp, 4.0_wp/3.0_wp], 1.0e-15_wp, &
                         0.0_wp, "slopes 1 and 2")
        if (allocated(error)) return
        call check_close(error, limited_slope(1.0_wp, 4.0_wp, limiters, 0.0_wp), &
                         [20.0_wp/17.0_wp, 1.0_wp, 2.0_wp, 2.0_wp, 1.6_wp], 1.0e-15_wp, &
                         0.0_wp, "slopes 1 and 4")
        if (allocated(error)) return
        ! With e^2 the van Albada slope tends to the mean of small slopes.
        call check_close(error, limited_slope(1.0e-6_wp, -3.0e-6_wp, limiter_van_albada, &
                                              1.0_wp), -1.0e-6_wp, 1.0e-10_wp, 0.0_wp, &
                         "van Albada at a smooth extremum")
    end subroutine test_limiter_values

    !> Linear data are reconstructed exactly, with every limiter and the three
    !> sets of variables, on uniform and sine meshes: linear conservative
    !> variables for the conservative and characteristic reconstructions,
    !> linear primitive variables for the primitive one. The first and last
    !> two cells of the mesh play the ghost cells.
    subroutine test_linear_data(error)
        type(error_type), allocatable, intent(out) :: error

        integer, parameter :: n = 12, g = 2
        real(wp), parameter :: w0(3) = [1.2_wp, 0.3_wp, 2.0_wp], dw(3) = [-0.4_wp, 0.9_wp, 0.7_wp]
        integer, parameter :: sets(3) = [variables_conservative, variables_primitive, &
                                         variables_characteristic]
        type(mesh_t) :: mesh
        type(reconstruction_options_t) :: options
        real(wp) :: q(3, 1 - g:n + g), at_left(3, 0:n + 1), at_right(3, 0:n + 1)
        real(wp) :: expected_left(3, 0:n + 1), expected_right(3, 0:n + 1)
        real(wp) :: q0(3), dq(3)
        integer :: spacing, v, i, j

        q0 = conservative_from_primitive(w0, gamma)
        dq = [-0.4_wp, 0.5_wp, 1.1_wp]
        do spacing = spacing_uniform, spacing_sine
            call build_mesh(0.0_wp, 1.0_wp, n + 2*g, spacing, &
                            merge(0.0_wp, 0.8_wp, spacing == spacing_uniform), mesh)
            do v = 1, size(sets)
                do j = 1 - g, n + g
                    q(:, j) = linear(mesh%centres(j + g))
                end do
                do j = 0, n + 1
                    expected_left(:, j) = linear(mesh%faces(j + g - 1))
                    expected_right(:, j) = linear(mesh%faces(j + g))
                end do
                do i = 1, size(limiters)
                    options = reconstruction_options_t(reconstruction_muscl, sets(v), limiters(i))
                    call reconstruct(q, n, g, mesh%widths, gamma, options, at_left, at_right)
                    call check_close(error, at_left, expected_left, 1.0e-13_wp, 1.0e-14_wp, &
                                     "left faces")
                    if (allocated(error)) return
                    call check_close(error, at_right, expected_right, 1.0e-13_wp, 1.0e-14_wp, &
                                     "right faces")
                    if (allocated(error)) return
                end do
            end do
        end do

    contains

        !> The linear data of the set of variables `sets(v)` at x.
        function linear(x) result(state)
            real(wp), intent(in) :: x
            real(wp) :: state(3)

            if (sets(v) == variables_primitive) then
                state = conservative_from_primitive(w0 + x*dw, gamma)
            else
                state = q0 + x*dq
            end if
        end function linear

    end subroutine test_linear_data

    !> Face states with density and pressure above the thresholds are not
    !> changed by the exact limiter.
    subroutine test_untouched(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp) :: q_mean(3), q_left(3), q_right(3), left(3), right(3)

        q_mean = conservative_from_primitive([1.0_wp, 0.5_wp, 1.0_wp], gamma)
        left = conservative_from_primitive([1.5_wp, 0.2_wp, 1.6_wp], gamma)
        right = 2.0_wp*q_mean - left
        q_left = left
        q_right = right
        call limit_positivity(q_mean, gamma, 0.0_wp, q_left, q_right)
        call check_close(error, [q_left, q_right], [left, right], 0.0_wp, 0.0_wp, &
                         "admissible face states")
    end subroutine test_untouched

    !> Face states with a negative density or pressure are brought back above
    !> the thresholds, toward the average, and the average stays the mean of
    !> the two faces.
    subroutine test_bounds(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp) :: q_mean(3), q_left(3), q_right(3), slope(3)
        integer :: k

        do k = 1, 2
            q_mean = conservative_from_primitive([0.01_wp, 1.0_wp, 1.0e-4_wp], gamma)
            if (k == 1) then
                slope = [0.03_wp, 0.0_wp, 0.0_wp]                 ! density below zero
            else
                slope = [0.0_wp, 0.02_wp, 0.0_wp]                 ! pressure below zero
            end if
            q_left = q_mean - slope
            q_right = q_mean + slope
            call limit_positivity(q_mean, gamma, 0.0_wp, q_left, q_right)
            if (min(q_left(1), q_right(1)) < positivity_threshold - 1.0e-16_wp .or. &
                min(pressure(q_left, gamma), pressure(q_right, gamma)) < &
                positivity_threshold - 1.0e-16_wp) then
                call test_failed(error, "the bounds do not hold after the limiter")
                return
            end if
            call check_close(error, 0.5_wp*(q_left + q_right), q_mean, 1.0e-14_wp, 0.0_wp, &
                             "mean of the faces")
            if (allocated(error)) return
        end do
    end subroutine test_bounds

    !> With the smooth minimum: a density below its bound is limited at least
    !> as much as with the exact minimum; the bounds hold also when the
    !> pressure is limited; and admissible faces move by O(eps^2) only.
    subroutine test_smooth_limiter(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), parameter :: eps = 1.0e-3_wp
        real(wp) :: q_mean(3), exact_left(3), exact_right(3), smooth_left(3), smooth_right(3)
        real(wp) :: slope(3)
        integer :: k

        do k = 1, 3
            ! Density below zero on the left face, at rest: the pressure stays
            ! positive after the density step, so only the density is limited.
            q_mean = conservative_from_primitive([0.01_wp, 0.0_wp, 1.0e-4_wp], gamma)
            slope = 0.01_wp*k*[1.0_wp, 0.0_wp, 0.0_wp]
            exact_left = q_mean - slope
            exact_right = q_mean + slope
            smooth_left = exact_left
            smooth_right = exact_right
            call limit_positivity(q_mean, gamma, 0.0_wp, exact_left, exact_right)
            call limit_positivity(q_mean, gamma, eps, smooth_left, smooth_right)
            if (norm2(smooth_left - q_mean) > norm2(exact_left - q_mean)*(1.0_wp + 1.0e-14_wp)) &
                then
                call test_failed(error, "the smooth limiter is weaker than the exact one")
                return
            end if
            ! Pressure below zero on both faces.
            q_mean = conservative_from_primitive([0.01_wp, 1.0_wp, 1.0e-4_wp], gamma)
            smooth_left = q_mean - 0.01_wp*k*[0.0_wp, 1.0_wp, 0.0_wp]
            smooth_right = q_mean + 0.01_wp*k*[0.0_wp, 1.0_wp, 0.0_wp]
            call limit_positivity(q_mean, gamma, eps, smooth_left, smooth_right)
            if (min(smooth_left(1), smooth_right(1), pressure(smooth_left, gamma), &
                    pressure(smooth_right, gamma)) < positivity_threshold*(1.0_wp - 1.0e-12_wp)) &
                then
                call test_failed(error, "the smooth limiter leaves a state below the bounds")
                return
            end if
        end do
        ! Admissible faces: theta = 1 - O(eps^2).
        q_mean = conservative_from_primitive([0.01_wp, 0.0_wp, 1.0e-4_wp], gamma)
        slope = [0.001_wp, 0.0_wp, 0.0_wp]
        smooth_left = q_mean - slope
        smooth_right = q_mean + slope
        call limit_positivity(q_mean, gamma, eps, smooth_left, smooth_right)
        call check_close(error, [smooth_left, smooth_right], [q_mean - slope, q_mean + slope], &
                         0.0_wp, eps**2*norm2(slope), "admissible faces")
    end subroutine test_smooth_limiter

    !> Near vacuum (the states of Leblanc's problem side by side) every face
    !> state of MUSCL with the positivity limiter has density and pressure at
    !> least the thresholds, with the three sets of variables and every
    !> limiter.
    subroutine test_near_vacuum(error)
        type(error_type), allocatable, intent(out) :: error

        integer, parameter :: n = 8, g = 2
        real(wp), parameter :: g53 = 5.0_wp/3.0_wp
        integer, parameter :: sets(3) = [variables_conservative, variables_primitive, &
                                         variables_characteristic]
        type(mesh_t) :: mesh
        real(wp) :: q(3, 1 - g:n + g), at_left(3, 0:n + 1), at_right(3, 0:n + 1), w(3)
        real(wp) :: bound
        integer :: v, i, j

        call build_mesh(0.0_wp, 1.0_wp, n + 2*g, spacing_uniform, 0.0_wp, mesh)
        do j = 1 - g, n + g
            if (j <= n/2) then
                w = [1.0_wp, 0.0_wp, (g53 - 1.0_wp)*0.1_wp]
            else
                w = [1.0e-3_wp, 0.0_wp, (g53 - 1.0_wp)*1.0e-10_wp]
            end if
            ! A strong rarefaction-like velocity across the jump.
            w(2) = merge(-2.0_wp, 2.0_wp, j <= n/2)
            q(:, j) = conservative_from_primitive(w, g53)
        end do
        do v = 1, size(sets)
            do i = 1, size(limiters)
                call reconstruct(q, n, g, mesh%widths, g53, &
                                 reconstruction_options_t(reconstruction_muscl, sets(v), &
                                                          limiters(i)), at_left, at_right)
                do j = 0, n + 1
                    bound = min(positivity_threshold, q(1, j), pressure(q(:, j), g53))
                    if (min(at_left(1, j), at_right(1, j), pressure(at_left(:, j), g53), &
                            pressure(at_right(:, j), g53)) < bound*(1.0_wp - 1.0e-12_wp)) then
                        call test_failed(error, "a face state below the thresholds")
                        return
                    end if
                end do
            end do
        end do
    end subroutine test_near_vacuum

    !> Density and pressure multiplied by c, at the same velocity, multiply
    !> the face states by c with every limiter and every set of variables,
    !> without the positivity limiter (whose thresholds are absolute): the
    !> parameter of the van Albada limiter scales with each variable. Here
    !> c = 1e-3 and 1e3, on smooth data whose slopes are of the size of that
    !> parameter, so that a parameter without the scale would change them.
    subroutine test_scale(error)
        type(error_type), allocatable, intent(out) :: error

        integer, parameter :: n = 12, g = 2
        integer, parameter :: sets(3) = [variables_conservative, variables_primitive, &
                                         variables_characteristic]
        real(wp), parameter :: factors(2) = [1.0e-3_wp, 1.0e3_wp]
        real(wp), parameter :: pi = acos(-1.0_wp)
        type(mesh_t) :: mesh
        type(reconstruction_options_t) :: options
        real(wp) :: q(3, 1 - g:n + g), at_left(3, 0:n + 1), at_right(3, 0:n + 1)
        real(wp) :: scaled_left(3, 0:n + 1), scaled_right(3, 0:n + 1), x
        integer :: v, i, k, j

        call build_mesh(0.0_wp, 1.0_wp, n + 2*g, spacing_sine, 0.4_wp, mesh)
        do j = 1 - g, n + g
            x = mesh%centres(j + g)
            q(:, j) = conservative_from_primitive([1.0_wp + 0.3_wp*sin(2.0_wp*pi*x), &
                                                   0.5_wp*cos(2.0_wp*pi*x), &
                                                   1.0_wp + 0.2_wp*cos(4.0_wp*pi*x)], gamma)
        end do
        do v = 1, size(sets)
            do i = 1, size(limiters)
                options = reconstruction_options_t(reconstruction_muscl, sets(v), limiters(i), &
                                                   .false.)
                call reconstruct(q, n, g, mesh%widths, gamma, options, at_left, at_right)
                do k = 1, size(factors)
                    call reconstruct(factors(k)*q, n, g, mesh%widths, gamma, options, &
                                     scaled_left, scaled_right)
                    call check_close(error, scaled_left/factors(k), at_left, 1.0e-12_wp, &
                                     0.0_wp, "left face states")
                    if (allocated(error)) return
                    call check_close(error, scaled_right/factors(k), at_right, 1.0e-12_wp, &
                                     0.0_wp, "right face states")
                    if (allocated(error)) return
                end do
            end do
        end do
    end subroutine test_scale

end module test_reconstruction
