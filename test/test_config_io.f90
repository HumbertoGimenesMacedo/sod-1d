!> Tests for the reading and writing of input files and for the overrides.
module test_config_io
    use sod1d_kinds, only: wp
    use sod1d_strings, only: string_t
    use sod1d_messages, only: message_list_t
    use sod1d_config, only: simulation_config_t, validate_config, same_config
    use sod1d_config_io, only: read_config, read_config_from_unit, write_config, &
                               config_to_text, config_from_text
    use testdrive, only: new_unittest, unittest_type, error_type, test_failed, skip_test, check
    use test_utils, only: check_close
    implicit none(type, external)
    private

    public :: collect_config_io

    !> Length of the lines of the test inputs.
    integer, parameter :: ll = 60

contains

    !> Collects the tests of this suite.
    subroutine collect_config_io(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

        testsuite = [ &
                    new_unittest("an empty file gives the defaults", test_empty_file), &
                    new_unittest("every group is read", test_all_groups), &
                    new_unittest("groups in any order", test_group_order), &
                    new_unittest("comments, blank lines and case", test_layout), &
                    new_unittest("unknown, repeated and unclosed groups", test_bad_groups), &
                    new_unittest("text outside the groups", test_stray_text), &
                    new_unittest("unknown variables and bad values", test_bad_variables), &
                    new_unittest("overrides of numbers and arrays", test_overrides_numbers), &
                    new_unittest("overrides of strings", test_overrides_strings), &
                    new_unittest("malformed overrides", test_bad_overrides), &
                    new_unittest("written configurations read back", test_round_trip), &
                    new_unittest("configurations as text", test_text_round_trip), &
                    new_unittest("example cases are valid", test_case_files), &
                    new_unittest("missing file", test_missing_file) &
                    ]
    end subroutine collect_config_io

    !> A file without groups leaves every default unchanged.
    subroutine test_empty_file(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config, defaults
        type(message_list_t) :: messages

        call read_lines([character(len=ll) :: "! only a comment", ""], config, messages)
        call expect_no_message(error, messages)
        if (allocated(error)) return
        if (.not. same_config(config, defaults)) &
            call test_failed(error, "the configuration differs from the defaults")
    end subroutine test_empty_file

    !> One value of each group is read from the file.
    subroutine test_all_groups(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(message_list_t) :: messages

        call read_lines(full_input(), config, messages)
        call expect_no_message(error, messages)
        if (allocated(error)) return
        call check_close(error, [config%physics%gamma, config%mesh%x_max, &
                                 config%initial_condition%left, config%scheme%smoothing, &
                                 config%time%dt], &
                         [1.6_wp, 2.0_wp, 2.0_wp, 0.5_wp, 3.0_wp, 1.0e-3_wp, 1.0e-4_wp], &
                         0.0_wp, 0.0_wp, "values read from the file")
        if (allocated(error)) return
        call check(error, config%mesh%n_cells, 50)
        if (allocated(error)) return
        call check(error, trim(config%boundary%right)//" "//trim(config%scheme%mode)//" "// &
                   trim(config%output%folder), "reflective differentiable out/a")
        if (allocated(error)) return
        call check(error, config%output%n_snapshots, 4)
    end subroutine test_all_groups

    !> The groups give the same configuration in reverse order.
    subroutine test_group_order(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: forward, backward
        type(message_list_t) :: messages
        character(len=ll), allocatable :: lines(:)

        lines = full_input()
        call read_lines(lines, forward, messages)
        call expect_no_message(error, messages)
        if (allocated(error)) return
        call read_lines(lines(size(lines):1:-1), backward, messages)
        call expect_no_message(error, messages)
        if (allocated(error)) return
        if (.not. same_config(forward, backward)) &
            call test_failed(error, "the order of the groups changed the configuration")
    end subroutine test_group_order

    !> Comments, blank lines, groups over several lines, uppercase names and
    !> values, and a '/' inside a string.
    subroutine test_layout(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(message_list_t) :: messages

        call read_lines([character(len=ll) :: &
                         "! input with comments", &
                         "", &
                         "&MESH  ! the mesh", &
                         "    N_CELLS = 10,   ! cells", &
                         "    x_max = 3.0", &
                         "/", &
                         "&output folder = 'a/b!c' /  ! slash inside a string", &
                         "&Scheme flux = 'RUSANOV' /"], config, messages)
        call expect_no_message(error, messages)
        if (allocated(error)) return
        call check(error, config%mesh%n_cells, 10)
        if (allocated(error)) return
        call check(error, trim(config%output%folder)//" "//trim(config%scheme%flux), &
                   "a/b!c rusanov")
    end subroutine test_layout

    !> Unknown and repeated groups are reported with their lines; a group
    !> without '/' too.
    subroutine test_bad_groups(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(message_list_t) :: messages

        call read_lines([character(len=ll) :: "&phyiscs gamma = 1.3 /", &
                         "&mesh n_cells = 10 /", "&mesh n_cells = 20 /"], config, messages)
        call expect_message(error, messages, "line 1: unknown group &phyiscs")
        if (allocated(error)) return
        call expect_message(error, messages, "line 3: group &mesh repeats the group of line 2")
        if (allocated(error)) return

        call read_lines([character(len=ll) :: "&mesh n_cells = 10", "&time cfl = 0.5 /"], &
                        config, messages)
        call expect_message(error, messages, "line 1: group &mesh is not closed by '/'")
        if (allocated(error)) return

        call read_lines([character(len=ll) :: "&time cfl = 0.5 /", "&mesh n_cells = 10"], &
                        config, messages)
        call expect_message(error, messages, "line 2: group &mesh is not closed by '/'")
    end subroutine test_bad_groups

    !> Text outside the groups and a '/' outside a group make the file
    !> malformed.
    subroutine test_stray_text(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(message_list_t) :: messages

        call read_lines([character(len=ll) :: "&mesh n_cells = 10 /", &
                         "physics gamma = 1.3 /"], config, messages)
        call expect_message(error, messages, "line 2: text outside the groups")
        if (allocated(error)) return

        call read_lines([character(len=ll) :: "&mesh n_cells = 10 / /"], config, messages)
        call expect_message(error, messages, "line 1: '/' outside a group")
    end subroutine test_stray_text

    !> Errors of the run-time library are reported with the group.
    subroutine test_bad_variables(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(message_list_t) :: messages

        call read_lines([character(len=ll) :: "&mesh n_cels = 10 /"], config, messages)
        call expect_message(error, messages, "group &mesh:")
        if (allocated(error)) return
        call expect_message(error, messages, "n_cels")
        if (allocated(error)) return

        call read_lines([character(len=ll) :: "&initial_condition left = 1, 2, 3, 4 /"], &
                        config, messages)
        call expect_message(error, messages, "group &initial_condition:")
    end subroutine test_bad_variables

    !> Overrides of numbers, whole arrays and array elements, applied after the
    !> file and in order.
    subroutine test_overrides_numbers(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(message_list_t) :: messages

        call read_lines([character(len=ll) :: "&mesh n_cells = 10 /"], config, messages, &
                        [string_t("mesh.n_cells=800"), string_t("time.cfl=0.5"), &
                         string_t("initial_condition.right=0.5,1,0.2"), &
                         string_t("initial_condition.left(3)=2.5"), &
                         string_t("time.cfl=0.25")])
        call expect_no_message(error, messages)
        if (allocated(error)) return
        call check(error, config%mesh%n_cells, 800)
        if (allocated(error)) return
        call check_close(error, [config%time%cfl, config%initial_condition%right, &
                                 config%initial_condition%left], &
                         [0.25_wp, 0.5_wp, 1.0_wp, 0.2_wp, 1.0_wp, 0.0_wp, 2.5_wp], 0.0_wp, &
                         0.0_wp, "overridden values")
    end subroutine test_overrides_numbers

    !> Overrides of strings, quoted or not, including a value that starts with
    !> a digit and contains a '/'.
    subroutine test_overrides_strings(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(message_list_t) :: messages

        call read_lines([character(len=ll) :: ""], config, messages, &
                        [string_t("boundary.left=reflective"), &
                         string_t("boundary.right='Dirichlet'"), &
                         string_t("output.folder=2026/run"), &
                         string_t("Physics.Units=SI")])
        call expect_no_message(error, messages)
        if (allocated(error)) return
        call check(error, trim(config%boundary%left)//" "//trim(config%boundary%right)// &
                   " "//trim(config%output%folder)//" "//trim(config%physics%units), &
                   "reflective dirichlet 2026/run si")
    end subroutine test_overrides_strings

    !> Overrides without the form group.name=value, with an unknown group or
    !> with an unknown variable are reported.
    subroutine test_bad_overrides(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(message_list_t) :: messages

        call read_lines([character(len=ll) :: ""], config, messages, &
                        [string_t("mesh"), string_t("mesh.n_cells"), string_t(".x=1"), &
                         string_t("foo.bar=1"), string_t("mesh.n_cels=3")])
        call expect_message(error, messages, "override mesh: expected group.name=value")
        if (allocated(error)) return
        call expect_message(error, messages, "override mesh.n_cells: expected")
        if (allocated(error)) return
        call expect_message(error, messages, "override .x=1: expected")
        if (allocated(error)) return
        call expect_message(error, messages, "override foo.bar=1: unknown group foo")
        if (allocated(error)) return
        call expect_message(error, messages, "override mesh.n_cels=3:")
    end subroutine test_bad_overrides

    !> A configuration with every group changed is written and read back
    !> unchanged.
    subroutine test_round_trip(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config, copy
        type(message_list_t) :: messages
        integer :: unit

        config%physics%gamma = 5.0_wp/3.0_wp
        config%physics%units = "si"
        config%physics%pressure_ref = 141855.0_wp
        config%mesh%spacing = "sine"
        config%mesh%stretching = -0.3_wp
        config%mesh%x_min = -1.0e-3_wp
        config%mesh%x_max = 2000.0_wp
        config%mesh%n_cells = 3000
        config%initial_condition%x0 = 1.0_wp/3.0_wp
        config%initial_condition%left = [12.25_wp, -0.1_wp, 1013250.0_wp]
        config%initial_condition%right = [1.0e-3_wp, 0.0_wp, (2.0_wp/3.0_wp)*1.0e-10_wp]
        config%boundary%left = "reflective"
        config%scheme%mode = "differentiable"
        config%scheme%flux = "hllc"
        config%scheme%smoothing = 1.0e-3_wp
        config%scheme%entropy_fix = 0.25_wp
        config%time%t_final = 6.0_wp
        config%time%dt = 1.0_wp/7.0_wp
        config%time%max_steps = 12345
        config%time%integrator = "theta"
        config%time%theta = 2.0_wp/3.0_wp
        config%time%newton_tolerance = 3.0e-13_wp
        config%time%newton_max_iterations = 7
        config%time%jacobian = "finite_differences"
        config%output%folder = "results/it's here"
        config%output%n_snapshots = 7
        config%output%log_every = 0
        config%output%checkpoint_every = 25

        open (newunit=unit, status="scratch", action="readwrite", form="formatted")
        call write_config(unit, config)
        rewind (unit)
        call read_config_from_unit(unit, copy, messages)
        close (unit)

        call expect_no_message(error, messages)
        if (allocated(error)) return
        if (.not. same_config(config, copy)) &
            call test_failed(error, "the configuration read back differs from the written one")
    end subroutine test_round_trip

    !> A configuration converted to the text of an input file, as checkpoints
    !> store it, reads back to the same configuration.
    subroutine test_text_round_trip(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config, copy
        type(message_list_t) :: messages
        character(len=:), allocatable :: text

        config%mesh%spacing = "sine"
        config%mesh%stretching = 0.25_wp
        config%initial_condition%problem = "shu_osher"
        config%initial_condition%x0 = -4.0_wp
        config%mesh%x_min = -5.0_wp
        config%mesh%x_max = 5.0_wp
        config%time%t_final = 1.8_wp
        config%time%integrator = "theta"
        config%time%linearized = .true.
        config%time%jacobian = "analytic"
        config%output%folder = "results/it's ""quoted"""
        config%output%checkpoint_every = 100

        text = config_to_text(config)
        call check(error, index(text, new_line("a")//"&mesh") > 0, "lines of the text")
        if (allocated(error)) return
        call config_from_text(text, copy, messages)
        call expect_no_message(error, messages)
        if (allocated(error)) return
        if (.not. same_config(config, copy)) &
            call test_failed(error, "the configuration read back differs from the written one")
    end subroutine test_text_round_trip

    !> The example cases of `cases/` are read and validated without messages.
    !>
    !> `fpm test` runs from the project root; the test is skipped elsewhere.
    subroutine test_case_files(error)
        type(error_type), allocatable, intent(out) :: error

        character(len=*), parameter :: cases(*) = [character(len=28) :: &
                                                   "cases/sod.nml", "cases/cc299_ratio_10.nml", &
                                                   "cases/sod_closed.nml", &
                                                   "cases/woodward_colella.nml", &
                                                   "cases/shu_osher.nml", &
                                                   "cases/density_wave.nml", "cases/toro_1.nml", &
                                                   "cases/toro_2.nml", "cases/toro_3.nml", &
                                                   "cases/toro_4.nml", "cases/toro_5.nml", &
                                                   "cases/leblanc.nml"]
        type(simulation_config_t) :: config
        type(message_list_t) :: messages
        logical :: exists
        integer :: k

        do k = 1, size(cases)
            inquire (file=trim(cases(k)), exist=exists)
            if (.not. exists) then
                call skip_test(error, trim(cases(k))//" is not in the working directory")
                return
            end if
            call read_config(trim(cases(k)), config, messages)
            if (messages%count() == 0) call validate_config(config, messages)
            if (messages%count() > 0) then
                call test_failed(error, trim(cases(k))//": "//messages%get(1))
                return
            end if
        end do
    end subroutine test_case_files

    !> A missing file is reported.
    subroutine test_missing_file(error)
        type(error_type), allocatable, intent(out) :: error

        type(simulation_config_t) :: config
        type(message_list_t) :: messages

        call read_config("this/file/does/not/exist.nml", config, messages)
        call expect_message(error, messages, "cannot open the input file")
    end subroutine test_missing_file

    !> An input with every group and values different from the defaults.
    pure function full_input() result(lines)
        character(len=ll), allocatable :: lines(:)

        lines = [character(len=ll) :: &
                 "&physics gamma = 1.6 /", &
                 "&mesh x_max = 2.0, n_cells = 50 /", &
                 "&initial_condition x0 = 1.0, left = 2.0, 0.5, 3.0 /", &
                 "&boundary right = 'reflective' /", &
                 "&scheme mode = 'differentiable', smoothing = 1.0e-3 /", &
                 "&time dt = 1.0e-4 /", &
                 "&output folder = 'out/a', n_snapshots = 4 /"]
    end function full_input

    !> Writes `lines` to a scratch file and reads the configuration from it.
    subroutine read_lines(lines, config, messages, overrides)
        character(len=*), intent(in) :: lines(:)
        type(simulation_config_t), intent(out) :: config
        type(message_list_t), intent(out) :: messages
        type(string_t), intent(in), optional :: overrides(:)

        integer :: unit, k

        open (newunit=unit, status="scratch", action="readwrite", form="formatted")
        do k = 1, size(lines)
            write (unit, '(a)') trim(lines(k))
        end do
        rewind (unit)
        call read_config_from_unit(unit, config, messages, overrides)
        close (unit)
    end subroutine read_lines

    !> Fails unless some message contains `text`.
    subroutine expect_message(error, messages, text)
        type(error_type), allocatable, intent(out) :: error
        type(message_list_t), intent(in) :: messages
        character(len=*), intent(in) :: text

        integer :: k

        do k = 1, messages%count()
            if (index(messages%get(k), text) > 0) return
        end do
        if (messages%count() == 0) then
            call test_failed(error, "no message; expected one containing: "//text)
        else
            call test_failed(error, "no message contains: "//text, &
                             "first message: "//messages%get(1))
        end if
    end subroutine expect_message

    !> Fails if there is any message.
    subroutine expect_no_message(error, messages)
        type(error_type), allocatable, intent(out) :: error
        type(message_list_t), intent(in) :: messages

        if (messages%count() > 0) call test_failed(error, "unexpected message: "// &
                                                   messages%get(1))
    end subroutine expect_no_message

end module test_config_io
