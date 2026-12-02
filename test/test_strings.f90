!> Tests for the string utilities.
module test_strings
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf, &
                                                                                ieee_negative_inf
    use sod1d_kinds, only: wp
    use sod1d_strings, only: to_lower, quote, format_integer, format_real, format_rounded, &
                             snapshot_label
    use testdrive, only: new_unittest, unittest_type, error_type, check, test_failed
    implicit none(type, external)
    private

    public :: collect_strings

contains

    !> Collects the tests of this suite.
    subroutine collect_strings(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

        testsuite = [ &
                    new_unittest("conversion to lowercase", test_to_lower), &
                    new_unittest("quoting", test_quote), &
                    new_unittest("integers", test_format_integer), &
                    new_unittest("shortest form of reals", test_format_real_examples), &
                    new_unittest("non-finite reals", test_format_real_non_finite), &
                    new_unittest("reals read back exactly", test_format_real_round_trip), &
                    new_unittest("rounded reals", test_format_rounded), &
                    new_unittest("labels of the snapshots", test_snapshot_label) &
                    ]
    end subroutine collect_strings

    !> Only the letters A to Z change.
    subroutine test_to_lower(error)
        type(error_type), allocatable, intent(out) :: error

        call check(error, to_lower("HLLC_Flux 2, Van-Leer!"), "hllc_flux 2, van-leer!")
    end subroutine test_to_lower

    !> Double quotes, with the double quotes inside doubled; apostrophes are
    !> kept as they are.
    subroutine test_quote(error)
        type(error_type), allocatable, intent(out) :: error

        call check(error, quote("results/sod"), '"results/sod"')
        if (allocated(error)) return
        call check(error, quote('say "hi"'), '"say ""hi"""')
        if (allocated(error)) return
        call check(error, quote("it's "//'"here"'), '"it''s ""here"""')
    end subroutine test_quote

    !> Integers in their shortest decimal form.
    subroutine test_format_integer(error)
        type(error_type), allocatable, intent(out) :: error

        call check(error, format_integer(-42)//" "//format_integer(0)//" "// &
                   format_integer(1000000), "-42 0 1000000")
    end subroutine test_format_integer

    !> Positional notation in [1e-5, 1e7), scientific notation outside.
    subroutine test_format_real_examples(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp), parameter :: values(*) = [1.4_wp, 0.125_wp, 2000.0_wp, 1013250.0_wp, &
                                            1.0e-10_wp, -2.0_wp, 0.0_wp, 1.0e7_wp, &
                                            6.02e23_wp, 1.0e-5_wp, 123456.789_wp, &
                                            9999999.0_wp, -1.0e-6_wp, 0.1_wp]
        character(len=*), parameter :: expected(*) = [character(len=12) :: &
                                                      "1.4", "0.125", "2000.0", "1013250.0", &
                                                      "1.0e-10", "-2.0", "0.0", "1.0e7", &
                                                      "6.02e23", "0.00001", "123456.789", &
                                                      "9999999.0", "-1.0e-6", "0.1"]
        integer :: k

        do k = 1, size(values)
            call check(error, format_real(values(k)), trim(expected(k)))
            if (allocated(error)) return
        end do
        call check(error, format_real(1.0_wp/3.0_wp), "0.3333333333333333")
    end subroutine test_format_real_examples

    !> NaN and the infinities.
    subroutine test_format_real_non_finite(error)
        type(error_type), allocatable, intent(out) :: error

        call check(error, format_real(ieee_value(1.0_wp, ieee_quiet_nan)), "NaN")
        if (allocated(error)) return
        call check(error, format_real(ieee_value(1.0_wp, ieee_positive_inf)), "Infinity")
        if (allocated(error)) return
        call check(error, format_real(ieee_value(1.0_wp, ieee_negative_inf)), "-Infinity")
    end subroutine test_format_real_non_finite

    !> Reading the text back gives the same number, from subnormal numbers to
    !> the largest one.
    subroutine test_format_real_round_trip(error)
        type(error_type), allocatable, intent(out) :: error

        real(wp) :: x, y
        integer :: p, k, stat
        character(len=:), allocatable :: text

        do p = -307, 307, 7
            do k = 1, 9
                x = real(k, wp)/7.0_wp*10.0_wp**p
                text = format_real(x)
                read (text, *, iostat=stat) y
                if (stat /= 0 .or. abs(y - x) > 0.0_wp) then
                    call test_failed(error, "the text "//text// &
                                     " does not read back as the number it represents")
                    return
                end if
            end do
        end do

        do k = 1, 4
            select case (k)
            case (1)
                x = huge(1.0_wp)
            case (2)
                x = -tiny(1.0_wp)
            case (3)
                x = tiny(1.0_wp)*epsilon(1.0_wp)
            case default
                x = 1.0_wp + epsilon(1.0_wp)
            end select
            text = format_real(x)
            read (text, *, iostat=stat) y
            if (stat /= 0 .or. abs(y - x) > 0.0_wp) then
                call test_failed(error, "the text "//text// &
                                 " does not read back as the number it represents")
                return
            end if
        end do
    end subroutine test_format_real_round_trip

    !> Rounding to a number of significant digits, in the form of format_real.
    subroutine test_format_rounded(error)
        type(error_type), allocatable, intent(out) :: error

        call check(error, format_rounded(0.12345678_wp, 6)//" "// &
                   format_rounded(2.0e-4_wp/3.0_wp, 3)//" "//format_rounded(0.2_wp, 6)//" "// &
                   format_rounded(-123456789.0_wp, 2)//" "//format_rounded(0.0_wp, 6)//" "// &
                   format_rounded(huge(1.0_wp), 1)//" "// &
                   format_rounded(ieee_value(1.0_wp, ieee_quiet_nan), 6), &
                   "0.123457 0.0000667 0.2 -1.2e8 0.0 1.7976931348623157e308 NaN")
    end subroutine test_format_rounded

    !> At least four digits, and as many as the last index has.
    subroutine test_snapshot_label(error)
        type(error_type), allocatable, intent(out) :: error

        call check(error, snapshot_label(0, 1)//" "//snapshot_label(7, 100)//" "// &
                   snapshot_label(7, 10000)//" "//snapshot_label(12345, 12345), &
                   "0000 0007 00007 12345")
    end subroutine test_snapshot_label

end module test_strings
