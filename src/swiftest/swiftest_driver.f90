! Copyright 2026 - David Minton
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.
submodule(swiftest) s_swiftest_driver
   use, intrinsic :: ieee_exceptions, only: ieee_set_halting_mode, ieee_underflow
   ! Not under the !$ sentinel: LLVM Flang's preprocessor breaks statements continued across !$ lines, and the module is
   ! built without OpenMP too
   use omp_tuning, only: omp_tuning_calibrate, omp_tuning_max_threads, omp_tuning_fork_cost, omp_tuning_pair_cost, &
                         omp_tuning_report
   use swiftest_arrow_store, only: swiftest_arrow_read_step_grid
contains

   module subroutine swiftest_driver(integrator, param_file_name, display_style)
      !! author: David A. Minton
      !!
      !! Driver program for the Swiftest integrators. Unlike the earlier Swift and Swifter drivers, in Swiftest all integrators
      !!    are run from this single program.
      !!
      !! Adapted from Swifter by David E. Kaufmann's Swifter driver programs swifter_[bs,helio,ra15,rmvs,symba,tu4,whm].f90
      !! Adapted from Hal Levison and Martin Duncan's Swift driver programs
      implicit none

      ! Arguments
      character(len=:), intent(in), allocatable :: integrator      !! Symbolic code of the requested integrator
      character(len=:), intent(in), allocatable :: param_file_name !! Name of the input parameters file
      character(len=:), intent(in), allocatable :: display_style   !! Style of the output display
                                                                   !! {"PROGRESS", "CLASSIC", "COMPACT", "QUIET"}).
                                                                   !! Default is "PROGRESS"

      ! Internals
      class(swiftest_nbody_system), allocatable :: nbody_system !! Polymorphic object containing the nbody system to be integrated
      type(swiftest_parameters)                 :: param             !! Run configuration parameters
      class(swiftest_storage),      allocatable :: system_history    !! Stores the system history between output dumps
      type(walltimer)                           :: integration_timer !! Object used for computing elapsed wall time
      integer(I4B)                              :: nsteps_interval   !! Steps taken since the last output
      logical                                   :: lfuse_spin, lwrite_frame
      logical                                   :: lfast             !! The fast path may take steps (fast_steps)
      logical                                   :: lnever            !! The fast path can never take this system
      integer(I8B)                              :: nfast             !! Steps the fast path has taken that the loop has yet to count
      integer(I8B)                              :: nmax_frame        !! Steps up to and including the next frame (or the end)
      integer(I8B)                              :: nmax_fast         !! The most steps the fast path may take in one call
      logical                                   :: lfast_step        !! The fast path took this step
      integer(I8B)                              :: nfast_total       !! Steps the fast path took in this run
      character(len=8)                          :: fast_env          !! SWIFTEST_FAST_PATH: 0, off or false turns it off
      logical                                   :: lplanes_due       !! The damping planes are updated before the next step
      integer(I8B)                              :: clock_dump        !! system_clock count at the last write of the frames
      integer(I8B)                              :: clock_rate        !! system_clock counts per second
      integer(I8B)                              :: nbuffered         !! Body records in the frames buffered since the last write
      type(swiftest_ext_pert_child)             :: ext_pert_child    !! External perturber simulation (param%lext_pert)

      ! Underflow is harmless here (e.g. norm2 and the Kepler solvers underflow by design), so never halt on it. Debug builds
      ! compiled with -ffpe-trap=underflow would otherwise stop. This used to be switched off inside every .mag., .cross. and
      ! .unit. call, which made gfortran save and restore the floating-point environment around each of them. OpenMP threads
      ! inherit the setting from this thread.
      call ieee_set_halting_mode(ieee_underflow, .false.)

      !> Read in the user-defined parameters file and the initial conditions of the nbody_system
      call param%set_integrator(integrator)
      param%display_style = trim(adjustl(display_style))
      call param%read_in(param_file_name)
#ifdef COARRAY
      if (param%lcoarray) sync all
      if (param%lcoarray .or. (this_image() == 1)) then
#endif

      associate(tstart          => param%tstart, &
         dt              => param%dt, &
         tstop           => param%tstop, &
         iloop           => param%iloop, &
         istart          => param%istart, &
         iout            => param%iout, &
         idump           => param%idump, &
         nout            => param%nout, &
         istep           => param%istep, &
         nloops          => param%nloops, &
         istep_out       => param%istep_out, &
         fstep_out       => param%fstep_out, &
         ltstretch       => param%ltstretch, &
         display_unit    => param%display_unit)

         ! Set up loop and output cadence variables. The steps are on a grid from param%tgrid, which is T0 unless a restart
         ! changed the step
         call swiftest_arrow_read_step_grid(param%nc_in, param)
         nloops = swiftest_util_nsteps(param%tgrid, tstop, dt)
         if (param%lrestart) then
            ! A stored frame is on the step grid. Roundoff just above an integer
            ! must not skip a step and shift every nested interpolation interval.
            istart = nint((tstart - param%tgrid) / dt, kind=I8B) + 1
         else
            istart = ceiling((tstart - param%tgrid) / dt + 1.0_DP, kind=I8B)
         end if
         iloop = istart - 1
         iout = 0
         idump = 0
         if (ltstretch) then
            nout = floor(log(1.0_DP + iloop * (fstep_out - 1.0_DP) / istep_out) / log(fstep_out))
            istep = floor(istep_out * fstep_out**nout, kind=I4B)
         else
            nout = 1
            istep = istep_out
         end if

         ! Construct the main n-body nbody_system using the user-input integrator to choose the type of nbody_system
         call swiftest_util_setup_construct_system(nbody_system, param)

#ifdef COARRAY
         if (this_image() ==1) then
            if (param%lcoarray) then
               write(param%display_unit, *)   ' Coarray parameters:'
               write(param%display_unit, *)   ' -------------------'
               write(param%display_unit, *) ' Number of images = ', num_images()
               if (param%log_output .and. (this_image() == 1) .and. (param%display_style /= "QUIET")) then
                  write(*, '(a,i3)') ' Coarray: Number of images = ', num_images()
               end if
            else
               write(param%display_unit, *)   ' Coarrays disabled.'
               if (param%log_output) write(*,*)   ' Coarrays disabled.'
            end if
         end if
#endif
         if (param%log_output) flush(param%display_unit)

         if (param%lyorp .or. len_trim(param%byorp_file) > 0) call swiftest_spin_read_yorp(param)
         call nbody_system%initialize(system_history, param)
         call nbody_system%initialize_addons(system_history, param)
         call swiftest_io_check_backward(param, param%display_unit)
         if (param%ltides) call swiftest_tides_validate(nbody_system, param)
         nbody_system%t = param%tgrid + iloop * dt
         if (param%lext_pert) call swiftest_ext_pert_setup(ext_pert_child, nbody_system, param)
         ! With the bodies and every light source known, settle whether the meshes feel photon forces
         call swiftest_facet_radiation_resolve(nbody_system, param)
         ! The figures that respond start once the external perturbers that raise tides on them are set up
         call swiftest_figure_start(nbody_system, param)
         if (param%lfigure_response .and. .not. param%ltides) then
            write(param%display_unit, '(A)') " Bodies with a rheology respond to tides: physics.tides covers only equilibrium tides."
         end if
         if (param%lyarkovsky_schach) call swiftest_radiation_check_eclipse_sources(nbody_system, param)
         if (param%lradiation .or. param%lyarkovsky) call swiftest_radiation_check_sources(nbody_system, param)
         ! Set up the thermal states that the initial conditions do not have, at the start time
         if (param%lfacet_radiation) call swiftest_facet_radiation(nbody_system, param, nbody_system%t)
         if (param%lyarkovsky) call swiftest_yarkovsky_thermal_step(nbody_system, param)
#ifdef COARRAY
         ! Distribute test particles to the various images
         if (param%lcoarray) call nbody_system%coarray_distribute(param)
#endif

         ! If this is a new run, compute energy initial conditions (if energy tracking is turned on) and write the initial
         ! conditions to file. The errors are reported with the first frame (display_run_information, below).
         if (param%lenergy) then
            if (param%lrestart) then
               call nbody_system%get_t0_values(param)
            else
               call nbody_system%conservation_report(param, lterminal=.false.) ! This will save the initial values of energy and
                                                                               ! momentum
            end if
            call nbody_system%conservation_report(param, lterminal=.false.)
         end if

         call system_history%take_snapshot(param, nbody_system)
         if (param%lext_pert) call swiftest_ext_pert_frame(ext_pert_child, nbody_system, param)
         call nbody_system%dump(param, system_history)
         if (param%lext_pert) call swiftest_ext_pert_dump(ext_pert_child, nbody_system, param)
         ! The frames are buffered and written by swiftest_driver_dump_due's rule, timed from here
         call system_clock(clock_dump, clock_rate)
         nbuffered = 0

         !> OpenMP: the caller's OMP_NUM_THREADS is the most threads any parallel region may use. Each region picks its own
         !> team size from its work and the thread start/join cost measured here on this machine (see omp_tuning).
         nthreads = 1
         !$ call omp_tuning_calibrate(lforce=.true.)
         !$ nthreads = omp_tuning_max_threads()
#ifdef COARRAY
         if (this_image() == 1 .or. param%log_output) then
#endif
            !$ write(param%display_unit,'(a)')   ' OpenMP parameters:'
            !$ write(param%display_unit,'(a)')   ' ------------------'
            !$ write(param%display_unit,'(a,i4)') ' Maximum number of threads = ', nthreads
            if (nthreads > 1) write(param%display_unit, '(a,f8.2,a,i4,a,f8.2,a)') ' Effective thread team cost = ', &
               omp_tuning_fork_cost(2) * 1e6_DP, ' us (2 threads), ', nthreads, ' threads: ', &
               omp_tuning_fork_cost(nthreads) * 1e6_DP, ' us' ! nthreads is 1 without OpenMP
            !$ write(param%display_unit,'(a,f8.3,a,/)') ' Serial pair interaction cost = ', omp_tuning_pair_cost() * 1e9_DP, ' ns'
#ifdef COARRAY
            if (this_image() ==1) then
#endif
               !$ if (param%log_output.and.(param%display_style /= "QUIET")) then
               !$    write(*,'(a,i4)') ' OpenMP: Maximum number of threads = ',nthreads
               !$ end if
#ifdef COARRAY
            end if
         end if
#endif
         call nbody_system%display_run_information(param, integration_timer, phase="first")
         ! The external perturbers report with the main simulation's frames, after them
         if (param%lext_pert) call swiftest_ext_pert_report(ext_pert_child)

         ! In WHM and Helio, pure precession at a shared orbital endpoint is a rotation
         ! about the same axis at the same rate. Leave a half-kick pending only
         ! when the next step can combine the two. Discards flush it before
         ! changing the bodies or recording the event. The fast paths combine
         ! them in the same way.
         lfuse_spin = param%lrotation .and. ((param%integrator == INT_WHM) .or. (param%integrator == INT_HELIO)) .and. &
                      .not. (param%lyorp .or. param%lyarkovsky .or. param%lyarkovsky_schach .or. &
                             param%lextra_force .or. param%ltides .or. param%lradiation .or. param%lcoarray)

         ! The timer covers each whole output interval (steps and discards, but not output) rather than being paused and
         ! resumed around every step: reading the clock twice a step costs more than a small system's step itself.
         nsteps_interval = 0
         ! The small-system fast path (issue #273) takes runs of steps between frames when the integrator has one and
         ! the system qualifies; each of its steps then passes through this loop only to be counted
         call get_environment_variable("SWIFTEST_FAST_PATH", fast_env)
         fast_env = adjustl(fast_env)
         lfast = .not. any(fast_env == ["0    ", "off  ", "OFF  ", "Off  ", "false", "FALSE", "False"])
         nfast = 0
         nfast_total = 0
         ! The mean planes toward which the test particles are damped are updated at the start, after every frame (so a run
         ! restarted from a frame finds the planes it had) and every param%tp_damping_plane_steps steps
         lplanes_due = .true.
         call integration_timer%start()
         do iloop = istart, nloops
            ! Step the nbody_system forward in time
            lwrite_frame = istep_out > 0 .and. (iout + 1 == istep .or. iloop == nloops)
            ! The fast path takes the steps it can, up to and including the next one that writes a frame. Any step it
            ! declines, such as one that may discard a body, the normal path takes, and the fast path is asked again at
            ! the next. Which path takes a step depends only on the state at that step, so the steps of a run are the
            ! same whatever its output cadence or the frame it was restarted from.
            if (lfast .and. (nfast == 0)) then
               nmax_frame = nloops - iloop + 1
               if (istep_out > 0) nmax_frame = min(nmax_frame, int(istep - iout, kind=I8B))
               nmax_fast = nmax_frame
               ! The external perturbers take their step as the normal path has them take it (below), and the fast path
               ! takes at most the steps of this system that their step spans
               if (param%lext_pert) then
                  if (nbody_system%ext_pert%isub >= param%ext_pert_nsub) &
                     call swiftest_ext_pert_advance(ext_pert_child, nbody_system, param)
                  nmax_fast = min(nmax_fast, int(param%ext_pert_nsub - nbody_system%ext_pert%isub, kind=I8B))
               end if
               call nbody_system%fast_steps(param, nmax_fast, nfast, lnever)
               nfast_total = nfast_total + nfast
               if (lnever) lfast = .false.
               if (param%lext_pert) nbody_system%ext_pert%isub = nbody_system%ext_pert%isub + int(nfast, kind=I4B)
               ! The step that writes a frame (or ends the run) finishes the spin half-step left pending, as the normal
               ! path does with lsync (swiftest_step_system)
               if ((nfast > 0) .and. (nfast == nmax_frame)) call swiftest_spin_finish_pending(nbody_system, param)
            end if
            lfast_step = (nfast > 0)
            if (lfast_step) then
               nfast = nfast - 1
               nsteps_interval = nsteps_interval + 1
            else
               ! The external perturbers take one step for every param%ext_pert_nsub steps of this system, ahead of it, so
               ! that their positions across this step are interpolated
               if (param%lext_pert) then
                  if (nbody_system%ext_pert%isub >= param%ext_pert_nsub) &
                     call swiftest_ext_pert_advance(ext_pert_child, nbody_system, param)
                  nbody_system%ext_pert%isub = nbody_system%ext_pert%isub + 1
               end if
               ! Spin evolution, tides and the central body's rotation bracket the orbital step of every integrator (see
               ! swiftest_step_system). In WHM the closing spin half-step can be left pending, to combine with the next one.
               if (param%ltp_damping) call swiftest_damping_update_planes(nbody_system, param, lforce=lplanes_due)
               lplanes_due = .false.
               call nbody_system%step(param, nbody_system%t, dt, &
                                      lsync=(.not. lfuse_spin) .or. lwrite_frame .or. (iloop == nloops))
               nsteps_interval = nsteps_interval + 1

               !> Evaluate any discards or collisional outcomes
               call nbody_system%discard(param)
            end if ! the normal path

            !> If the loop counter is at the output cadence value, append the data file with a single frame
            if (istep_out > 0) then
               iout = iout + 1
               if (lwrite_frame) then
                  iout = 0
                  idump = idump + 1
                  call integration_timer%stop()
                  integration_timer%nsubsteps = nsteps_interval
                  if (ltstretch) then
                     nout = nout + 1
                     istep = floor(istep_out * fstep_out**nout, kind=I4B)
                  end if

                  ! Each frame's report gives the conservation errors, the counts of bodies and the wall time together
#ifdef COARRAY
                  if (this_image() == 1 .or. param%log_output) then
#endif
                     if (param%lenergy) call nbody_system%conservation_report(param, lterminal=.false.)
#ifdef COARRAY
                  end if
#endif
                  call nbody_system%display_run_information(param, integration_timer)
                  if (param%lext_pert) call swiftest_ext_pert_report(ext_pert_child)
                  call integration_timer%reset()

                  call system_history%take_snapshot(param, nbody_system)
                  if (param%lext_pert) call swiftest_ext_pert_frame(ext_pert_child, nbody_system, param)
                  lplanes_due = .true.

                  nbuffered = nbuffered + swiftest_driver_nbodies(nbody_system)
                  if (swiftest_driver_dump_due(param, idump, nbuffered, clock_dump, clock_rate)) then
                     idump = 0
                     nbuffered = 0
                     call nbody_system%dump(param, system_history)
                     if (param%lext_pert) call swiftest_ext_pert_dump(ext_pert_child, nbody_system, param)
#ifdef COARRAY
                     if (param%lcoarray) call nbody_system%coarray_balance(param)
#endif
                     call system_clock(clock_dump)
                  end if
                  nsteps_interval = 0
                  call integration_timer%start()
               end if
            end if

         end do
         call integration_timer%stop()
         integration_timer%nsubsteps = nsteps_interval
         ! Dump any remaining history if it exists
         call nbody_system%dump(param, system_history)
         if (param%lext_pert) then
            call swiftest_ext_pert_dump(ext_pert_child, nbody_system, param)
            call swiftest_ext_pert_finish(ext_pert_child)
         end if
         if (nfast_total > 0) write(param%display_unit, '(a,i0,a,i0,a)') ' Small-system fast path: ', nfast_total, &
                                 ' of ', nloops - istart + 1, ' steps'
         !$ call omp_tuning_report(param%display_unit) ! before the "last" report closes the log
         call nbody_system%display_run_information(param, integration_timer, phase="last")
      end associate
#ifdef COARRAY
      end if ! param%lcoarray .or. this_image() == 1
      sync all
#endif
   return
   end subroutine swiftest_driver


   function swiftest_driver_nbodies(nbody_system) result(n)
      !! The number of body records a snapshot of the system holds: the central body, the massive bodies and the test
      !! particles (on this image)
      implicit none
      class(swiftest_nbody_system), intent(in) :: nbody_system
      integer(I8B)                             :: n

      n = 1_I8B
      if (allocated(nbody_system%pl)) n = n + nbody_system%pl%nbody
      if (allocated(nbody_system%tp)) n = n + nbody_system%tp%nbody
   end function swiftest_driver_nbodies


   function swiftest_driver_dump_due(param, idump, nbuffered, clock_dump, clock_rate) result(ldue)
      !! Whether the frames buffered since the last write are written to file now. A write is file output only: the frames
      !! are the same whenever they are written. With param%dump_cadence set, every dump_cadence frames (1: each frame as
      !! it is taken), or with 0 only at the end of the run. Unset, once param%dump_interval seconds of wall time have
      !! passed since the last write, or when the buffer holds MAX_BUFFERED_RECORDS body records, so that a run with cheap
      !! frames writes them in batches without filling the memory and one with costly frames writes each. On coarray runs
      !! image 1 decides: the images' clocks differ, and the write is collective.
      implicit none
      class(swiftest_parameters), intent(in) :: param
      integer(I4B),               intent(in) :: idump      !! Frames buffered since the last write
      integer(I8B),               intent(in) :: nbuffered  !! Body records in those frames
      integer(I8B),               intent(in) :: clock_dump !! system_clock count at the last write
      integer(I8B),               intent(in) :: clock_rate !! system_clock counts per second
      logical                                :: ldue
      ! A snapshot keeps one to two kilobytes per body, so this holds the buffer to one or two gigabytes
      integer(I8B), parameter :: MAX_BUFFERED_RECORDS = 1000000_I8B
      integer(I8B) :: clock_now

      if (param%dump_cadence > 0) then
         ldue = idump >= param%dump_cadence
      else if (param%dump_cadence == 0) then
         ldue = .false.
      else
         ldue = nbuffered >= MAX_BUFFERED_RECORDS
         if (.not. ldue) then
            call system_clock(clock_now)
            ldue = real(clock_now - clock_dump, DP) >= param%dump_interval * real(clock_rate, DP)
         end if
      end if
#ifdef COARRAY
      if (param%lcoarray) call co_broadcast(ldue, 1)
#endif
   end function swiftest_driver_dump_due

end submodule s_swiftest_driver
