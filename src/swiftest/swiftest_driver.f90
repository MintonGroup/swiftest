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
      type(swiftest_ext_pert_child)             :: ext_pert_child    !! External perturber simulation (param%lext_pert)
      real(DP)                                  :: spin_dt

      ! Underflow is harmless here (e.g. norm2 and the Kepler solvers underflow by design), so never halt on it. Debug builds
      ! compiled with -ffpe-trap=underflow would otherwise stop. This used to be switched off inside every .mag., .cross. and
      ! .unit. call, which made gfortran save and restore the floating-point environment around each of them. OpenMP threads
      ! inherit the setting from this thread.
      call ieee_set_halting_mode(ieee_underflow, .false.)

      !> Read in the user-defined parameters file and the initial conditions of the nbody_system
      param%integrator = trim(adjustl(integrator))
      param%display_style = trim(adjustl(display_style))
      call param%read_in(param_file_name)
#ifdef COARRAY  
      if (param%lcoarray) sync all
      if (param%lcoarray .or. (this_image() == 1)) then
#endif

      associate(t0       => param%t0, &
         tstart          => param%tstart, &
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
         dump_cadence    => param%dump_cadence, &
         display_unit    => param%display_unit)

         ! Set up loop and output cadence variables
         nloops = ceiling((tstop - t0) / dt, kind=I8B)
         istart =  ceiling((tstart - t0) / dt + 1.0_DP, kind=I8B)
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

         ! Set up nbody_system storage for intermittent file dumps
         if (dump_cadence == 0) dump_cadence = int(ceiling(nloops / (1.0_DP * istep_out), kind=I8B), kind=I4B)

         ! Construct the main n-body nbody_system using the user-input integrator to choose the type of nbody_system
         call swiftest_util_setup_construct_system(nbody_system, param)

#ifdef COARRAY
         if (this_image() ==1) then
            if (param%lcoarray) then
               write(param%display_unit,*)   ' Coarray parameters:'
               write(param%display_unit,*)   ' -------------------'
               write(param%display_unit,*) ' Number of images = ', num_images()
               if (param%log_output .and. (this_image() == 1) .and. (param%display_style /= "QUIET")) then
                  write(*,'(a,i3)') ' Coarray: Number of images = ',num_images()
               end if
            else
               write(param%display_unit,*)   ' Coarrays disabled.'
               if (param%log_output) write(*,*)   ' Coarrays disabled.'
            end if
         end if
#endif 
         if (param%log_output) flush(param%display_unit)

         if (param%lyorp) call swiftest_spin_read_yorp(param)
         call nbody_system%initialize(system_history, param)
         if (param%ltides) call swiftest_tides_validate(nbody_system, param)
         nbody_system%t = t0 + iloop * dt
         if (param%lext_pert) call swiftest_ext_pert_setup(ext_pert_child, nbody_system, param)
#ifdef COARRAY
         ! Distribute test particles to the various images
         if (param%lcoarray) call nbody_system%coarray_distribute(param)
#endif

         ! If this is a new run, compute energy initial conditions (if energy tracking is turned on) and write the initial 
         ! conditions to file.
         call nbody_system%display_run_information(param, integration_timer, phase="first")

         if (param%lenergy) then
            if (param%lrestart) then
               call nbody_system%get_t0_values(param)
            else
               call nbody_system%conservation_report(param, lterminal=.false.) ! This will save the initial values of energy and 
                                                                               ! momentum
            end if
            call nbody_system%conservation_report(param, lterminal=.true.)
         end if

         call system_history%take_snapshot(param,nbody_system)
         call nbody_system%dump(param, system_history)
         if (param%lext_pert) call swiftest_ext_pert_dump(ext_pert_child, nbody_system, param)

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

         ! In WHM, pure precession at a shared orbital endpoint is a rotation
         ! about the same axis at the same rate. Leave a half-kick pending only
         ! when the next step can combine the two. Discards flush it before
         ! changing the bodies or recording the event.
         lfuse_spin = param%lrotation .and. param%integrator == INT_WHM .and. &
                      .not. (param%lyorp .or. param%lyarkovsky .or. param%lyarkovsky_schach .or. &
                             param%lextra_force .or. param%ltides .or. param%lradiation .or. param%lcoarray)

         ! The timer covers each whole output interval (steps and discards, but not output) rather than being paused and
         ! resumed around every step: reading the clock twice a step costs more than a small system's step itself.
         nsteps_interval = 0
         call integration_timer%start()
         do iloop = istart, nloops
            ! Step the nbody_system forward in time. Spin evolution and tides bracket the orbital step of every integrator.
            lwrite_frame = istep_out > 0 .and. (iout + 1 == istep .or. iloop == nloops)
            ! The external perturbers take one step for every param%ext_pert_nsub steps of this system, ahead of it, so
            ! that their positions across this step are interpolated
            if (param%lext_pert) then
               if (nbody_system%ext_pert%isub >= param%ext_pert_nsub) &
                  call swiftest_ext_pert_advance(ext_pert_child, nbody_system, param)
               nbody_system%ext_pert%isub = nbody_system%ext_pert%isub + 1
            end if
            if (param%lrotation) then
               spin_dt = 0.5_DP * dt + nbody_system%pending_spin_dt
               nbody_system%pending_spin_dt = 0.0_DP
               call swiftest_spin_step_system(nbody_system, param, spin_dt)
            end if
            if (param%ltides) call swiftest_tides_step_system(nbody_system, param, 0.5_DP * dt, lbeg=.true.)
            call nbody_system%step(param, nbody_system%t, dt)
            ! The bodies are now at the end of the step, and the spin and tides that close it act at that time
            nbody_system%t = t0 + iloop * dt
            if (param%ltides) call swiftest_tides_step_system(nbody_system, param, 0.5_DP * dt, lbeg=.false.)
            if (param%lrotation) then
               nbody_system%pending_spin_dt = 0.5_DP * dt
               if (.not. lfuse_spin .or. lwrite_frame .or. iloop == nloops) then
                  call swiftest_spin_finish_pending(nbody_system, param)
               else if (nbody_system%pl%nbody > 0) then
                  ! A previous encounter or a failed drift may have left flags
                  ! that the discard pass will clear or use to remove a body.
                  if (any(nbody_system%pl%ldiscard(:nbody_system%pl%nbody))) then
                     call swiftest_spin_finish_pending(nbody_system, param)
                  end if
               end if
            end if
            nsteps_interval = nsteps_interval + 1

            !> Evaluate any discards or collisional outcomes
            call nbody_system%discard(param)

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

#ifdef COARRAY
                  if (this_image() == 1 .or. param%log_output) then
#endif
                     call integration_timer%report(message="Integration steps:", unit=display_unit)
#ifdef COARRAY  
                  end if 
#endif
                  call nbody_system%display_run_information(param, integration_timer)
                  call integration_timer%reset()
#ifdef COARRAY
                  if (this_image() == 1 .or. param%log_output) then
#endif
                     if (param%lenergy) call nbody_system%conservation_report(param, lterminal=.true.)
#ifdef COARRAY
                  end if 
#endif

                  call system_history%take_snapshot(param,nbody_system)

                  if (idump == dump_cadence) then
                     idump = 0
                     call nbody_system%dump(param, system_history)
                     if (param%lext_pert) call swiftest_ext_pert_dump(ext_pert_child, nbody_system, param)
#ifdef COARRAY
                     if (param%lcoarray) call nbody_system%coarray_balance(param)
#endif
                  end if
                  nsteps_interval = 0
                  call integration_timer%start()
               end if
            end if

         end do
         call integration_timer%stop()
         ! Dump any remaining history if it exists
         call nbody_system%dump(param, system_history)
         if (param%lext_pert) then
            call swiftest_ext_pert_dump(ext_pert_child, nbody_system, param)
            call swiftest_ext_pert_finish(ext_pert_child)
         end if
         !$ call omp_tuning_report(param%display_unit) ! before the "last" report closes the log
         call nbody_system%display_run_information(param, integration_timer, phase="last")
      end associate
#ifdef COARRAY
      end if ! param%lcoarray .or. this_image() == 1
      sync all
#endif
   return
   end subroutine swiftest_driver

end submodule s_swiftest_driver
