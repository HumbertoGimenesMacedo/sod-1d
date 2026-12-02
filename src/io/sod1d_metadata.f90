!> Metadata of a run, written as `run.json` in the results folder: the
!> program and its version, the input and the complete configuration, the
!> reference scales, the counters of the time loop, the snapshots with their
!> errors against the exact solution, the conservation and positivity
!> diagnostics and the times of the main parts of the run. docs/output.md
!> describes every member.
!>
!> Values are in the units of the input; the record of the run holds them
!> dimensionless (`sod1d_run_record`), and they are converted here.
module sod1d_metadata
    use sod1d_kinds, only: wp
    use sod1d_version, only: version_string
    use sod1d_strings, only: string_t, snapshot_label
    use sod1d_nondim, only: reference_scales_t, velocity_scale, time_scale
    use sod1d_config, only: simulation_config_t, reference_scales_of
    use sod1d_timer, only: timer_t
    use sod1d_run_record, only: run_record_t
    use sod1d_json, only: json_writer_t
    implicit none(type, external)
    private

    public :: run_info_t, write_metadata, iso_date
    public :: timer_names

    !> Names of the timed parts of a run, in the order of `run_info_t%timers`.
    character(len=*), parameter :: timer_names(*) = [character(len=16) :: &
                                                     "total", "setup", "spatial_operator", &
                                                     "output"]

    !> What the metadata report beyond the configuration and the record.
    type :: run_info_t
        character(len=:), allocatable :: input_name        !! input file
        character(len=:), allocatable :: date              !! start of the run, ISO 8601
        logical :: completed = .false.                     !! whether t_final was reached
        type(string_t), allocatable :: messages(:)         !! problems that stopped the run
        logical :: restarted = .false.                     !! whether it continued a checkpoint
        character(len=:), allocatable :: restart_file      !! that checkpoint
        integer :: restart_step = 0                        !! steps taken when it was written
        real(wp) :: restart_time = 0.0_wp                  !! time it had reached (dimensionless)
        integer :: n_cells = 0                             !! number of cells
        real(wp) :: widths(2) = 0.0_wp                     !! smallest and largest width
        real(wp) :: final_totals(3) = 0.0_wp               !! totals at the end (dimensionless)
        logical :: exact_available = .false.               !! whether an exact solution is known
        real(wp) :: exact_until = 0.0_wp                   !! last time it is exact
        character(len=:), allocatable :: exact_note        !! why there is none, or what ends it
        type(timer_t) :: timers(size(timer_names))         !! times of the parts of the run
    end type run_info_t

contains

    !> Writes the metadata of a run to `filename`; `status` is 0 on success,
    !> and otherwise `message` tells what failed.
    subroutine write_metadata(filename, config, record, info, status, message)
        character(len=*), intent(in) :: filename                !! file to write
        type(simulation_config_t), intent(in) :: config         !! configuration
        type(run_record_t), intent(in) :: record                !! record of the run
        type(run_info_t), intent(in) :: info                    !! other information
        integer, intent(out) :: status                          !! 0 on success
        character(len=:), allocatable, intent(out) :: message   !! description of a failure

        type(json_writer_t) :: json
        type(reference_scales_t) :: scales
        character(len=512) :: msg
        real(wp) :: t_ref, units(3), totals_units(3)
        integer :: k, i
        character(len=*), parameter :: variables(3) = [character(len=3) :: "rho", "u", "p"]
        character(len=*), parameter :: norms(3) = [character(len=4) :: "L1", "L2", "Linf"]

        message = ""
        open (newunit=json%unit, file=filename, status="replace", action="write", &
              iostat=status, iomsg=msg)
        if (status /= 0) then
            message = trim(msg)
            return
        end if

        scales = reference_scales_of(config)
        t_ref = time_scale(scales)
        ! Units of the totals of rho, m and E, and of the conservative variables.
        units = [scales%density, scales%density*velocity_scale(scales), scales%pressure]
        totals_units = units*scales%length

        call json%begin_object()
        call json%add_string("program", "sod1d")
        call json%add_string("version", version_string)
        call json%add_string("input", info%input_name)
        call json%add_string("date", info%date)
        call json%add_string("status", trim(merge("completed", "failed   ", info%completed)))
        if (allocated(info%messages)) then
            call json%add_strings("messages", info%messages)
        else
            call json%add_strings("messages", [string_t ::])
        end if

        call write_configuration(json, config)

        call json%begin_object("reference_scales")
        call json%add_real("length", scales%length)
        call json%add_real("density", scales%density)
        call json%add_real("pressure", scales%pressure)
        call json%add_real("velocity", velocity_scale(scales))
        call json%add_real("time", t_ref)
        call json%end_object()

        call json%begin_object("mesh")
        call json%add_integer("cells", info%n_cells)
        call json%add_real("smallest_width", info%widths(1))
        call json%add_real("largest_width", info%widths(2))
        call json%end_object()

        if (info%restarted) then
            call json%begin_object("restart")
            call json%add_string("checkpoint", info%restart_file)
            call json%add_integer("step", info%restart_step)
            call json%add_real("time", info%restart_time*t_ref)
            call json%end_object()
        else
            call json%add_null("restart")
        end if

        call json%add_integer("steps", record%steps)
        call json%add_real("time", record%t*t_ref)
        call json%add_integer("halvings", record%halvings)
        call json%add_real("largest_cfl", record%max_cfl)

        call json%begin_array("snapshots")
        if (allocated(record%snapshots)) then
            do k = 1, size(record%snapshots)
                associate (snapshot => record%snapshots(k))
                    call json%begin_object()
                    call json%add_integer("index", snapshot%index)
                    call json%add_real("time", snapshot%time)
                    call json%add_integer("step", snapshot%step)
                    call json%add_string("file", "solution_"// &
                                         snapshot_label(snapshot%index, &
                                                        config%output%n_snapshots)//".csv")
                    if (snapshot%has_errors) then
                        call json%begin_object("errors")
                        do i = 1, 3
                            call json%begin_object(trim(variables(i)))
                            call json%add_real(trim(norms(1)), snapshot%errors(1, i))
                            call json%add_real(trim(norms(2)), snapshot%errors(2, i))
                            call json%add_real(trim(norms(3)), snapshot%errors(3, i))
                            call json%end_object()
                        end do
                        call json%end_object()
                    else
                        call json%add_null("errors")
                    end if
                    call json%end_object()
                end associate
            end do
        end if
        call json%end_array()

        call json%begin_object("exact_solution")
        call json%add_logical("available", info%exact_available)
        if (info%exact_available) then
            call json%add_real("valid_until", info%exact_until)
        else
            call json%add_null("valid_until")
        end if
        call json%add_string("note", info%exact_note)
        call json%end_object()

        call json%begin_object("conservation")
        call json%add_strings("variables", [string_t("mass"), string_t("momentum"), &
                                            string_t("energy")])
        call json%add_reals("initial_totals", record%initial_totals*totals_units)
        call json%add_reals("final_totals", info%final_totals*totals_units)
        call json%add_reals("boundary_flux", record%boundary_flux*totals_units)
        call json%add_reals("defect", (info%final_totals - record%initial_totals + &
                                       record%boundary_flux)*totals_units)
        call json%end_object()

        call json%begin_object("positivity")
        call json%add_real("smallest_density", record%minima(1)*scales%density)
        call json%add_real("smallest_pressure", record%minima(2)*scales%pressure)
        call json%end_object()

        call json%begin_object("timings")
        do i = 1, size(timer_names)
            call json%begin_object(trim(timer_names(i)))
            call json%add_real("wall_seconds", info%timers(i)%wall)
            call json%add_real("cpu_seconds", info%timers(i)%cpu)
            call json%end_object()
        end do
        call json%end_object()

        call json%end_object()
        call json%finish()
        close (json%unit, iostat=status, iomsg=msg)
        if (status /= 0) message = trim(msg)
    end subroutine write_metadata

    !> Date and time now, in ISO 8601 with the offset from UTC:
    !> 2026-12-02T14:03:11-03:00.
    function iso_date() result(text)
        character(len=:), allocatable :: text   !! date and time

        character(len=8) :: date
        character(len=10) :: time
        character(len=5) :: zone

        call date_and_time(date, time, zone)
        text = date(1:4)//"-"//date(5:6)//"-"//date(7:8)//"T"//time(1:2)//":"// &
               time(3:4)//":"//time(5:6)
        if (len_trim(zone) == 5) text = text//zone(1:3)//":"//zone(4:5)
    end function iso_date

    !> Every parameter of the configuration, group by group.
    subroutine write_configuration(json, config)
        type(json_writer_t), intent(inout) :: json
        type(simulation_config_t), intent(in) :: config

        call json%begin_object("configuration")
        associate (physics => config%physics)
            call json%begin_object("physics")
            call json%add_real("gamma", physics%gamma)
            call json%add_string("units", trim(physics%units))
            call json%add_real("length_ref", physics%length_ref)
            call json%add_real("density_ref", physics%density_ref)
            call json%add_real("pressure_ref", physics%pressure_ref)
            call json%end_object()
        end associate
        associate (mesh => config%mesh)
            call json%begin_object("mesh")
            call json%add_string("spacing", trim(mesh%spacing))
            call json%add_real("stretching", mesh%stretching)
            call json%add_real("x_min", mesh%x_min)
            call json%add_real("x_max", mesh%x_max)
            call json%add_integer("n_cells", mesh%n_cells)
            call json%end_object()
        end associate
        associate (ic => config%initial_condition)
            call json%begin_object("initial_condition")
            call json%add_string("problem", trim(ic%problem))
            call json%add_real("x0", ic%x0)
            call json%add_reals("left", ic%left)
            call json%add_reals("right", ic%right)
            call json%end_object()
        end associate
        associate (boundary => config%boundary)
            call json%begin_object("boundary")
            call json%add_string("left", trim(boundary%left))
            call json%add_string("right", trim(boundary%right))
            call json%end_object()
        end associate
        associate (scheme => config%scheme)
            call json%begin_object("scheme")
            call json%add_string("mode", trim(scheme%mode))
            call json%add_string("flux", trim(scheme%flux))
            call json%add_string("reconstruction", trim(scheme%reconstruction))
            call json%add_real("smoothing", scheme%smoothing)
            call json%end_object()
        end associate
        associate (time => config%time)
            call json%begin_object("time")
            call json%add_string("integrator", trim(time%integrator))
            call json%add_real("t_final", time%t_final)
            call json%add_real("cfl", time%cfl)
            call json%add_real("dt", time%dt)
            call json%add_integer("max_steps", time%max_steps)
            call json%end_object()
        end associate
        associate (output => config%output)
            call json%begin_object("output")
            call json%add_string("folder", trim(output%folder))
            call json%add_integer("n_snapshots", output%n_snapshots)
            call json%add_integer("log_every", output%log_every)
            call json%add_integer("checkpoint_every", output%checkpoint_every)
            call json%end_object()
        end associate
        call json%end_object()
    end subroutine write_configuration

end module sod1d_metadata
