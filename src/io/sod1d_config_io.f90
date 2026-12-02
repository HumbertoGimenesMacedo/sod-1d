!> Reading and writing of the input files of sod1d.
!>
!> An input file is a sequence of Fortran namelist groups (docs/input.md):
!>
!>     &physics gamma = 1.4 /
!>     &mesh n_cells = 800 /
!>
!> Every group and every variable is optional; what is missing keeps the
!> defaults of `sod1d_config`. Before the groups are read, the file is scanned
!> so that unknown and repeated groups, groups without the closing '/', and
!> text outside the groups are reported with their line numbers; the namelist
!> reader of the compiler would skip some of them silently.
!>
!> Overrides `group.name=value`, given on the command line, are applied after
!> the file, in their order. The value of a character variable is quoted
!> unless it already is, so that `boundary.left=reflective` and
!> `output.folder=2026/run` are read as written.
module sod1d_config_io
    use sod1d_kinds, only: wp
    use sod1d_strings, only: string_t, append_string, to_lower, quote, format_integer, &
                             format_real
    use sod1d_messages, only: message_list_t
    use sod1d_config, only: name_len, path_len, group_names, simulation_config_t, &
                            physics_config_t, mesh_config_t, initial_condition_config_t, &
                            boundary_config_t, scheme_config_t, time_config_t, output_config_t
    implicit none(type, external)
    private

    public :: read_config, read_config_from_unit, write_config
    public :: config_to_text, config_from_text

    !> Longest line of an input file and longest message of the run-time library.
    integer, parameter :: line_len = 1024, msg_len = 512

contains

    !> Reads the configuration from the input file `filename`, then applies the
    !> overrides; every problem found is added to `messages`.
    subroutine read_config(filename, config, messages, overrides)
        character(len=*), intent(in) :: filename                !! input file
        type(simulation_config_t), intent(out) :: config        !! configuration read
        type(message_list_t), intent(out) :: messages           !! problems found
        type(string_t), intent(in), optional :: overrides(:)    !! group.name=value

        integer :: unit, stat
        character(len=msg_len) :: msg

        open (newunit=unit, file=filename, status="old", action="read", iostat=stat, &
              iomsg=msg)
        if (stat /= 0) then
            call messages%add("cannot open the input file: "//trim(msg))
            return
        end if
        call read_config_from_unit(unit, config, messages, overrides)
        close (unit)
    end subroutine read_config

    !> Reads the configuration from a file already open on `unit`, formatted and
    !> with sequential access, then applies the overrides.
    subroutine read_config_from_unit(unit, config, messages, overrides)
        integer, intent(in) :: unit                             !! unit of the input file
        type(simulation_config_t), intent(out) :: config        !! configuration read
        type(message_list_t), intent(out) :: messages           !! problems found
        type(string_t), intent(in), optional :: overrides(:)    !! group.name=value

        type(string_t), allocatable :: all_overrides(:)
        logical :: in_file(size(group_names)), malformed

        if (present(overrides)) then
            all_overrides = overrides
        else
            allocate (all_overrides(0))
        end if

        call scan_groups(unit, in_file, malformed, messages)
        if (malformed) return
        call check_overrides(all_overrides, messages)

        call read_physics(unit, in_file(1), assignments_of(all_overrides, "physics"), &
                          config%physics, messages)
        call read_mesh(unit, in_file(2), assignments_of(all_overrides, "mesh"), &
                       config%mesh, messages)
        call read_initial_condition(unit, in_file(3), &
                                    assignments_of(all_overrides, "initial_condition"), &
                                    config%initial_condition, messages)
        call read_boundary(unit, in_file(4), assignments_of(all_overrides, "boundary"), &
                           config%boundary, messages)
        call read_scheme(unit, in_file(5), assignments_of(all_overrides, "scheme"), &
                         config%scheme, messages)
        call read_time(unit, in_file(6), assignments_of(all_overrides, "time"), &
                       config%time, messages)
        call read_output(unit, in_file(7), assignments_of(all_overrides, "output"), &
                         config%output, messages)
    end subroutine read_config_from_unit

    !> Writes the configuration as an input file that reads back to the same
    !> configuration, with every parameter of every group.
    subroutine write_config(unit, config)
        integer, intent(in) :: unit                         !! unit to write to
        type(simulation_config_t), intent(in) :: config     !! configuration

        associate (physics => config%physics)
            write (unit, '(a)') "&physics"
            call write_real(unit, "gamma", physics%gamma)
            call write_text(unit, "units", physics%units)
            call write_real(unit, "length_ref", physics%length_ref)
            call write_real(unit, "density_ref", physics%density_ref)
            call write_real(unit, "pressure_ref", physics%pressure_ref)
            write (unit, '(a)') "/"
        end associate
        associate (mesh => config%mesh)
            write (unit, '(/, a)') "&mesh"
            call write_text(unit, "spacing", mesh%spacing)
            call write_real(unit, "stretching", mesh%stretching)
            call write_real(unit, "x_min", mesh%x_min)
            call write_real(unit, "x_max", mesh%x_max)
            call write_integer(unit, "n_cells", mesh%n_cells)
            write (unit, '(a)') "/"
        end associate
        associate (ic => config%initial_condition)
            write (unit, '(/, a)') "&initial_condition"
            call write_text(unit, "problem", ic%problem)
            call write_real(unit, "x0", ic%x0)
            call write_reals(unit, "left", ic%left)
            call write_reals(unit, "right", ic%right)
            write (unit, '(a)') "/"
        end associate
        associate (boundary => config%boundary)
            write (unit, '(/, a)') "&boundary"
            call write_text(unit, "left", boundary%left)
            call write_text(unit, "right", boundary%right)
            write (unit, '(a)') "/"
        end associate
        associate (scheme => config%scheme)
            write (unit, '(/, a)') "&scheme"
            call write_text(unit, "mode", scheme%mode)
            call write_text(unit, "flux", scheme%flux)
            call write_text(unit, "reconstruction", scheme%reconstruction)
            call write_text(unit, "variables", scheme%variables)
            call write_text(unit, "limiter", scheme%limiter)
            call write_logical(unit, "positivity", scheme%positivity)
            call write_real(unit, "smoothing", scheme%smoothing)
            call write_real(unit, "entropy_fix", scheme%entropy_fix)
            write (unit, '(a)') "/"
        end associate
        associate (time => config%time)
            write (unit, '(/, a)') "&time"
            call write_text(unit, "integrator", time%integrator)
            call write_real(unit, "t_final", time%t_final)
            call write_real(unit, "cfl", time%cfl)
            call write_real(unit, "dt", time%dt)
            call write_integer(unit, "max_steps", time%max_steps)
            call write_real(unit, "theta", time%theta)
            call write_real(unit, "newton_tolerance", time%newton_tolerance)
            call write_integer(unit, "newton_max_iterations", time%newton_max_iterations)
            call write_logical(unit, "linearized", time%linearized)
            call write_text(unit, "jacobian", time%jacobian)
            write (unit, '(a)') "/"
        end associate
        associate (output => config%output)
            write (unit, '(/, a)') "&output"
            call write_text(unit, "folder", output%folder)
            call write_integer(unit, "n_snapshots", output%n_snapshots)
            call write_integer(unit, "log_every", output%log_every)
            call write_integer(unit, "checkpoint_every", output%checkpoint_every)
            write (unit, '(a)') "/"
        end associate
    end subroutine write_config

    !> The configuration as the text of an input file (`write_config`), with
    !> the lines separated by new-line characters; checkpoints store it.
    function config_to_text(config) result(text)
        type(simulation_config_t), intent(in) :: config     !! configuration
        character(len=:), allocatable :: text               !! text of the input file

        character(len=line_len) :: line
        integer :: unit, stat

        open (newunit=unit, status="scratch", action="readwrite", form="formatted")
        call write_config(unit, config)
        rewind (unit)
        text = ""
        do
            read (unit, '(a)', iostat=stat) line
            if (stat /= 0) exit
            text = text//trim(line)//new_line("a")
        end do
        close (unit)
    end function config_to_text

    !> Reads a configuration from the text of an input file whose lines are
    !> separated by new-line characters, as `config_to_text` writes it.
    subroutine config_from_text(text, config, messages)
        character(len=*), intent(in) :: text                !! text of the input file
        type(simulation_config_t), intent(out) :: config    !! configuration read
        type(message_list_t), intent(out) :: messages       !! problems found

        integer :: unit, start, length

        open (newunit=unit, status="scratch", action="readwrite", form="formatted")
        start = 1
        do while (start <= len(text))
            length = index(text(start:), new_line("a")) - 1
            if (length < 0) length = len(text) - start + 1
            write (unit, '(a)') text(start:start + length - 1)
            start = start + length + 1
        end do
        rewind (unit)
        call read_config_from_unit(unit, config, messages)
        close (unit)
    end subroutine config_from_text

    !> Scans the file for the start and the end of each group.
    !>
    !> `in_file(g)` tells whether group `group_names(g)` is in the file.
    !> Unknown and repeated groups are reported; a group that is not closed by
    !> '/', a '/' outside a group and text outside the groups make the file
    !> malformed, and then the groups are not read.
    subroutine scan_groups(unit, in_file, malformed, messages)
        integer, intent(in) :: unit
        logical, intent(out) :: in_file(:)
        logical, intent(out) :: malformed
        type(message_list_t), intent(inout) :: messages

        character(len=line_len) :: line
        character(len=:), allocatable :: name, open_group
        character(len=1) :: c, delimiter
        integer :: stat, line_number, open_line, i, n, k, first_line(size(in_file))
        logical :: inside

        in_file = .false.
        malformed = .false.
        first_line = 0
        inside = .false.
        delimiter = " "
        open_group = ""
        open_line = 0
        line_number = 0

        rewind (unit)
        lines: do
            read (unit, '(a)', iostat=stat) line
            if (stat /= 0) exit lines
            line_number = line_number + 1
            n = len_trim(line)
            i = 1
            characters: do while (i <= n)
                c = line(i:i)
                if (delimiter /= " ") then
                    if (c == delimiter) delimiter = " "
                    i = i + 1
                    cycle characters
                end if
                select case (c)
                case (" ", achar(9), achar(13))
                    i = i + 1
                case ("!")
                    exit characters
                case ("&", "$")
                    name = to_lower(group_token(line, i + 1))
                    if (inside .and. name == "end") then
                        inside = .false.
                    else if (inside) then
                        call messages%add(at_line(open_line)//"group &"//open_group// &
                                          " is not closed by '/' before line "// &
                                          format_integer(line_number))
                        malformed = .true.
                        exit lines
                    else if (len(name) == 0) then
                        call messages%add(at_line(line_number)// &
                                          "'"//c//"' must be followed by the name of a group")
                        malformed = .true.
                        exit lines
                    else
                        k = group_index(name)
                        if (k == 0) then
                            call messages%add(at_line(line_number)//"unknown group &"// &
                                              name//"; the groups are "//group_list())
                        else if (in_file(k)) then
                            call messages%add(at_line(line_number)//"group &"//name// &
                                              " repeats the group of line "// &
                                              format_integer(first_line(k)))
                        else
                            in_file(k) = .true.
                            first_line(k) = line_number
                        end if
                        inside = .true.
                        open_group = name
                        open_line = line_number
                    end if
                    i = i + 1 + len(name)
                case ("/")
                    if (.not. inside) then
                        call messages%add(at_line(line_number)//"'/' outside a group")
                        malformed = .true.
                        exit lines
                    end if
                    inside = .false.
                    i = i + 1
                case default
                    if (.not. inside) then
                        call messages%add(at_line(line_number)// &
                                          "text outside the groups: "//trim(line(i:n)))
                        malformed = .true.
                        exit lines
                    end if
                    if (c == '"' .or. c == "'") delimiter = c
                    i = i + 1
                end select
            end do characters
        end do lines

        if (inside .and. .not. malformed) then
            call messages%add(at_line(open_line)//"group &"//open_group// &
                              " is not closed by '/'")
            malformed = .true.
        end if
        rewind (unit)
    end subroutine scan_groups

    !> Reports the overrides that are not of the form group.name=value with a
    !> known group.
    subroutine check_overrides(overrides, messages)
        type(string_t), intent(in) :: overrides(:)
        type(message_list_t), intent(inout) :: messages

        character(len=:), allocatable :: group
        integer :: k

        do k = 1, size(overrides)
            group = override_group(overrides(k)%text)
            if (len(group) == 0) then
                call messages%add("override "//overrides(k)%text// &
                                  ": expected group.name=value")
            else if (group_index(group) == 0) then
                call messages%add("override "//overrides(k)%text//": unknown group "// &
                                  group//"; the groups are "//group_list())
            end if
        end do
    end subroutine check_overrides

    !> Assignments name=value of the well-formed overrides of `group`, in order.
    function assignments_of(overrides, group) result(assignments)
        type(string_t), intent(in) :: overrides(:)
        character(len=*), intent(in) :: group
        type(string_t), allocatable :: assignments(:)

        integer :: k, dot

        allocate (assignments(0))
        do k = 1, size(overrides)
            if (override_group(overrides(k)%text) /= group) cycle
            dot = index(overrides(k)%text, ".")
            call append_string(assignments, overrides(k)%text(dot + 1:))
        end do
    end function assignments_of

    !> Group of an override group.name=value, in lowercase; empty if the
    !> override is not of that form.
    pure function override_group(text) result(group)
        character(len=*), intent(in) :: text
        character(len=:), allocatable :: group

        integer :: equal, dot

        group = ""
        equal = index(text, "=")
        if (equal == 0) return
        dot = index(text(1:equal - 1), ".")
        if (dot <= 1 .or. dot >= equal - 1) return
        group = to_lower(trim(adjustl(text(1:dot - 1))))
    end function override_group

    !> Namelist record "&group name=value /" of an assignment, with the value
    !> quoted when `name` is one of the character variables of the group.
    pure function override_record(group, assignment, text_variables) result(record)
        character(len=*), intent(in) :: group
        character(len=*), intent(in) :: assignment
        character(len=*), intent(in) :: text_variables(:)
        character(len=:), allocatable :: record

        character(len=:), allocatable :: name, value
        integer :: equal, parenthesis

        equal = index(assignment, "=")
        name = to_lower(trim(adjustl(assignment(1:equal - 1))))
        value = trim(adjustl(assignment(equal + 1:)))
        parenthesis = index(name, "(")
        if (parenthesis == 0) parenthesis = len(name) + 1
        if (any(text_variables == name(1:parenthesis - 1))) then
            if (len(value) == 0) then
                value = quote(value)
            else if (value(1:1) /= '"' .and. value(1:1) /= "'") then
                value = quote(value)
            end if
        end if
        record = "&"//group//" "//name//"="//value//" /"
    end function override_record

    !> Message for an error of the run-time library while reading a group.
    pure function file_error(group, msg) result(text)
        character(len=*), intent(in) :: group
        character(len=*), intent(in) :: msg
        character(len=:), allocatable :: text

        text = "group &"//group//": "//trim(msg)
    end function file_error

    !> Message for an error of the run-time library while applying an override.
    pure function override_error(group, assignment, msg) result(text)
        character(len=*), intent(in) :: group
        character(len=*), intent(in) :: assignment
        character(len=*), intent(in) :: msg
        character(len=:), allocatable :: text

        text = "override "//group//"."//assignment//": "//trim(msg)
    end function override_error

    !> Lowercase copy of an option name read from the input, without leading
    !> blanks.
    pure function normalized(text) result(name)
        character(len=*), intent(in) :: text
        character(len=name_len) :: name

        name = to_lower(adjustl(text))
    end function normalized

    !> Reads the group &physics and applies its assignments.
    subroutine read_physics(unit, in_file, assignments, values, messages)
        integer, intent(in) :: unit                         !! unit of the input file
        logical, intent(in) :: in_file                      !! whether the group is there
        type(string_t), intent(in) :: assignments(:)        !! overrides name=value
        type(physics_config_t), intent(inout) :: values     !! group to update
        type(message_list_t), intent(inout) :: messages     !! problems found

        character(len=*), parameter :: group = "physics"
        character(len=*), parameter :: text_variables(*) = [character(len=5) :: "units"]
        real(wp) :: gamma, length_ref, density_ref, pressure_ref
        character(len=name_len) :: units
        namelist /physics/ gamma, units, length_ref, density_ref, pressure_ref
        character(len=msg_len) :: msg
        character(len=:), allocatable :: record
        integer :: stat, k

        gamma = values%gamma
        units = values%units
        length_ref = values%length_ref
        density_ref = values%density_ref
        pressure_ref = values%pressure_ref

        if (in_file) then
            rewind (unit)
            read (unit, nml=physics, iostat=stat, iomsg=msg)
            if (stat /= 0) call messages%add(file_error(group, msg))
        end if
        do k = 1, size(assignments)
            record = override_record(group, assignments(k)%text, text_variables)
            read (record, nml=physics, iostat=stat, iomsg=msg)
            if (stat /= 0) call messages%add(override_error(group, assignments(k)%text, msg))
        end do

        values%gamma = gamma
        values%units = normalized(units)
        values%length_ref = length_ref
        values%density_ref = density_ref
        values%pressure_ref = pressure_ref
    end subroutine read_physics

    !> Reads the group &mesh and applies its assignments.
    subroutine read_mesh(unit, in_file, assignments, values, messages)
        integer, intent(in) :: unit                         !! unit of the input file
        logical, intent(in) :: in_file                      !! whether the group is there
        type(string_t), intent(in) :: assignments(:)        !! overrides name=value
        type(mesh_config_t), intent(inout) :: values        !! group to update
        type(message_list_t), intent(inout) :: messages     !! problems found

        character(len=*), parameter :: group = "mesh"
        character(len=*), parameter :: text_variables(*) = [character(len=7) :: "spacing"]
        character(len=name_len) :: spacing
        real(wp) :: stretching, x_min, x_max
        integer :: n_cells
        namelist /mesh/ spacing, stretching, x_min, x_max, n_cells
        character(len=msg_len) :: msg
        character(len=:), allocatable :: record
        integer :: stat, k

        spacing = values%spacing
        stretching = values%stretching
        x_min = values%x_min
        x_max = values%x_max
        n_cells = values%n_cells

        if (in_file) then
            rewind (unit)
            read (unit, nml=mesh, iostat=stat, iomsg=msg)
            if (stat /= 0) call messages%add(file_error(group, msg))
        end if
        do k = 1, size(assignments)
            record = override_record(group, assignments(k)%text, text_variables)
            read (record, nml=mesh, iostat=stat, iomsg=msg)
            if (stat /= 0) call messages%add(override_error(group, assignments(k)%text, msg))
        end do

        values%spacing = normalized(spacing)
        values%stretching = stretching
        values%x_min = x_min
        values%x_max = x_max
        values%n_cells = n_cells
    end subroutine read_mesh

    !> Reads the group &initial_condition and applies its assignments.
    subroutine read_initial_condition(unit, in_file, assignments, values, messages)
        integer, intent(in) :: unit                                 !! unit of the input file
        logical, intent(in) :: in_file                              !! whether the group is there
        type(string_t), intent(in) :: assignments(:)                !! overrides name=value
        type(initial_condition_config_t), intent(inout) :: values   !! group to update
        type(message_list_t), intent(inout) :: messages             !! problems found

        character(len=*), parameter :: group = "initial_condition"
        character(len=*), parameter :: text_variables(*) = [character(len=7) :: "problem"]
        character(len=name_len) :: problem
        real(wp) :: x0, left(3), right(3)
        namelist /initial_condition/ problem, x0, left, right
        character(len=msg_len) :: msg
        character(len=:), allocatable :: record
        integer :: stat, k

        problem = values%problem
        x0 = values%x0
        left = values%left
        right = values%right

        if (in_file) then
            rewind (unit)
            read (unit, nml=initial_condition, iostat=stat, iomsg=msg)
            if (stat /= 0) call messages%add(file_error(group, msg))
        end if
        do k = 1, size(assignments)
            record = override_record(group, assignments(k)%text, text_variables)
            read (record, nml=initial_condition, iostat=stat, iomsg=msg)
            if (stat /= 0) call messages%add(override_error(group, assignments(k)%text, msg))
        end do

        values%problem = normalized(problem)
        values%x0 = x0
        values%left = left
        values%right = right
    end subroutine read_initial_condition

    !> Reads the group &boundary and applies its assignments.
    subroutine read_boundary(unit, in_file, assignments, values, messages)
        integer, intent(in) :: unit                         !! unit of the input file
        logical, intent(in) :: in_file                      !! whether the group is there
        type(string_t), intent(in) :: assignments(:)        !! overrides name=value
        type(boundary_config_t), intent(inout) :: values    !! group to update
        type(message_list_t), intent(inout) :: messages     !! problems found

        character(len=*), parameter :: group = "boundary"
        character(len=*), parameter :: text_variables(*) = [character(len=5) :: &
                                                            "left", "right"]
        character(len=name_len) :: left, right
        namelist /boundary/ left, right
        character(len=msg_len) :: msg
        character(len=:), allocatable :: record
        integer :: stat, k

        left = values%left
        right = values%right

        if (in_file) then
            rewind (unit)
            read (unit, nml=boundary, iostat=stat, iomsg=msg)
            if (stat /= 0) call messages%add(file_error(group, msg))
        end if
        do k = 1, size(assignments)
            record = override_record(group, assignments(k)%text, text_variables)
            read (record, nml=boundary, iostat=stat, iomsg=msg)
            if (stat /= 0) call messages%add(override_error(group, assignments(k)%text, msg))
        end do

        values%left = normalized(left)
        values%right = normalized(right)
    end subroutine read_boundary

    !> Reads the group &scheme and applies its assignments.
    subroutine read_scheme(unit, in_file, assignments, values, messages)
        integer, intent(in) :: unit                         !! unit of the input file
        logical, intent(in) :: in_file                      !! whether the group is there
        type(string_t), intent(in) :: assignments(:)        !! overrides name=value
        type(scheme_config_t), intent(inout) :: values      !! group to update
        type(message_list_t), intent(inout) :: messages     !! problems found

        character(len=*), parameter :: group = "scheme"
        character(len=*), parameter :: text_variables(*) = [character(len=14) :: &
                                                            "mode", "flux", "reconstruction", &
                                                            "variables", "limiter"]
        character(len=name_len) :: mode, flux, reconstruction, variables, limiter
        logical :: positivity
        real(wp) :: smoothing, entropy_fix
        namelist /scheme/ mode, flux, reconstruction, variables, limiter, positivity, &
            smoothing, entropy_fix
        character(len=msg_len) :: msg
        character(len=:), allocatable :: record
        integer :: stat, k

        mode = values%mode
        flux = values%flux
        reconstruction = values%reconstruction
        variables = values%variables
        limiter = values%limiter
        positivity = values%positivity
        smoothing = values%smoothing
        entropy_fix = values%entropy_fix

        if (in_file) then
            rewind (unit)
            read (unit, nml=scheme, iostat=stat, iomsg=msg)
            if (stat /= 0) call messages%add(file_error(group, msg))
        end if
        do k = 1, size(assignments)
            record = override_record(group, assignments(k)%text, text_variables)
            read (record, nml=scheme, iostat=stat, iomsg=msg)
            if (stat /= 0) call messages%add(override_error(group, assignments(k)%text, msg))
        end do

        values%mode = normalized(mode)
        values%flux = normalized(flux)
        values%reconstruction = normalized(reconstruction)
        values%variables = normalized(variables)
        values%limiter = normalized(limiter)
        values%positivity = positivity
        values%smoothing = smoothing
        values%entropy_fix = entropy_fix
    end subroutine read_scheme

    !> Reads the group &time and applies its assignments.
    subroutine read_time(unit, in_file, assignments, values, messages)
        integer, intent(in) :: unit                         !! unit of the input file
        logical, intent(in) :: in_file                      !! whether the group is there
        type(string_t), intent(in) :: assignments(:)        !! overrides name=value
        type(time_config_t), intent(inout) :: values        !! group to update
        type(message_list_t), intent(inout) :: messages     !! problems found

        character(len=*), parameter :: group = "time"
        character(len=*), parameter :: text_variables(*) = &
                                       [character(len=10) :: "integrator", "jacobian"]
        character(len=name_len) :: integrator, jacobian
        real(wp) :: t_final, cfl, dt, theta, newton_tolerance
        integer :: max_steps, newton_max_iterations
        logical :: linearized
        namelist /time/ integrator, t_final, cfl, dt, max_steps, theta, newton_tolerance, &
            newton_max_iterations, linearized, jacobian
        character(len=msg_len) :: msg
        character(len=:), allocatable :: record
        integer :: stat, k

        integrator = values%integrator
        t_final = values%t_final
        cfl = values%cfl
        dt = values%dt
        max_steps = values%max_steps
        theta = values%theta
        newton_tolerance = values%newton_tolerance
        newton_max_iterations = values%newton_max_iterations
        linearized = values%linearized
        jacobian = values%jacobian

        if (in_file) then
            rewind (unit)
            read (unit, nml=time, iostat=stat, iomsg=msg)
            if (stat /= 0) call messages%add(file_error(group, msg))
        end if
        do k = 1, size(assignments)
            record = override_record(group, assignments(k)%text, text_variables)
            read (record, nml=time, iostat=stat, iomsg=msg)
            if (stat /= 0) call messages%add(override_error(group, assignments(k)%text, msg))
        end do

        values%integrator = normalized(integrator)
        values%t_final = t_final
        values%cfl = cfl
        values%dt = dt
        values%max_steps = max_steps
        values%theta = theta
        values%newton_tolerance = newton_tolerance
        values%newton_max_iterations = newton_max_iterations
        values%linearized = linearized
        values%jacobian = normalized(jacobian)
    end subroutine read_time

    !> Reads the group &output and applies its assignments.
    subroutine read_output(unit, in_file, assignments, values, messages)
        integer, intent(in) :: unit                         !! unit of the input file
        logical, intent(in) :: in_file                      !! whether the group is there
        type(string_t), intent(in) :: assignments(:)        !! overrides name=value
        type(output_config_t), intent(inout) :: values      !! group to update
        type(message_list_t), intent(inout) :: messages     !! problems found

        character(len=*), parameter :: group = "output"
        character(len=*), parameter :: text_variables(*) = [character(len=6) :: "folder"]
        character(len=path_len) :: folder
        integer :: n_snapshots, log_every, checkpoint_every
        namelist /output/ folder, n_snapshots, log_every, checkpoint_every
        character(len=msg_len) :: msg
        character(len=:), allocatable :: record
        integer :: stat, k

        folder = values%folder
        n_snapshots = values%n_snapshots
        log_every = values%log_every
        checkpoint_every = values%checkpoint_every

        if (in_file) then
            rewind (unit)
            read (unit, nml=output, iostat=stat, iomsg=msg)
            if (stat /= 0) call messages%add(file_error(group, msg))
        end if
        do k = 1, size(assignments)
            record = override_record(group, assignments(k)%text, text_variables)
            read (record, nml=output, iostat=stat, iomsg=msg)
            if (stat /= 0) call messages%add(override_error(group, assignments(k)%text, msg))
        end do

        values%folder = adjustl(folder)
        values%n_snapshots = n_snapshots
        values%log_every = log_every
        values%checkpoint_every = checkpoint_every
    end subroutine read_output

    !> Name of a group (letters, digits and underscores) starting at `start`.
    pure function group_token(line, start) result(name)
        character(len=*), intent(in) :: line
        integer, intent(in) :: start
        character(len=:), allocatable :: name

        integer :: last

        last = start - 1
        do while (last < len(line))
            if (verify(line(last + 1:last + 1), &
                       "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_") /= 0) &
                exit
            last = last + 1
        end do
        name = line(start:last)
    end function group_token

    !> Position of `name` in `group_names`, or 0.
    pure function group_index(name) result(k)
        character(len=*), intent(in) :: name
        integer :: k

        do k = 1, size(group_names)
            if (group_names(k) == name) return
        end do
        k = 0
    end function group_index

    !> The names of the groups, as "&physics, &mesh, ...".
    pure function group_list() result(list)
        character(len=:), allocatable :: list

        integer :: k

        list = "&"//trim(group_names(1))
        do k = 2, size(group_names)
            list = list//", &"//trim(group_names(k))
        end do
    end function group_list

    !> Prefix "line n: " of a message.
    pure function at_line(line_number) result(prefix)
        integer, intent(in) :: line_number
        character(len=:), allocatable :: prefix

        prefix = "line "//format_integer(line_number)//": "
    end function at_line

    !> Writes "    name = value" for a real.
    subroutine write_real(unit, name, x)
        integer, intent(in) :: unit
        character(len=*), intent(in) :: name
        real(wp), intent(in) :: x

        write (unit, '(a)') "    "//name//" = "//format_real(x)
    end subroutine write_real

    !> Writes "    name = value, value, ..." for an array of reals.
    subroutine write_reals(unit, name, x)
        integer, intent(in) :: unit
        character(len=*), intent(in) :: name
        real(wp), intent(in) :: x(:)

        character(len=:), allocatable :: line
        integer :: k

        line = "    "//name//" = "//format_real(x(1))
        do k = 2, size(x)
            line = line//", "//format_real(x(k))
        end do
        write (unit, '(a)') line
    end subroutine write_reals

    !> Writes "    name = value" for an integer.
    subroutine write_integer(unit, name, i)
        integer, intent(in) :: unit
        character(len=*), intent(in) :: name
        integer, intent(in) :: i

        write (unit, '(a)') "    "//name//" = "//format_integer(i)
    end subroutine write_integer

    !> Writes "    name = .true." or "    name = .false." for a logical.
    subroutine write_logical(unit, name, value)
        integer, intent(in) :: unit
        character(len=*), intent(in) :: name
        logical, intent(in) :: value

        if (value) then
            write (unit, '(a)') "    "//name//" = .true."
        else
            write (unit, '(a)') "    "//name//" = .false."
        end if
    end subroutine write_logical

    !> Writes "    name = "value"" for a string.
    subroutine write_text(unit, name, text)
        integer, intent(in) :: unit
        character(len=*), intent(in) :: name
        character(len=*), intent(in) :: text

        write (unit, '(a)') "    "//name//" = "//quote(trim(text))
    end subroutine write_text

end module sod1d_config_io
