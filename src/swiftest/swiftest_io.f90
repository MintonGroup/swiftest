! Copyright 2026 - David Minton
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (swiftest) s_swiftest_io
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use param_yaml
   use symba
   use ringmoons
   use swiftest_arrow_store
contains

   module subroutine swiftest_io_compact_output(self, param, timer)
      !! author: David Minton
      !!
      !! Generates the terminal output displayed when display_style is set to COMPACT. This is used by the Python driver to
      !! make nice-looking progress reports.
      implicit none

      interface fmt
         !! author: David Minton
         !!
         !! Formats a pair of variables and corresponding values for the compact display output. Generic interface for different
         !! variable types to format.
         procedure :: fmt_I4B, fmt_I8B, fmt_DP
      end interface

      ! Arguments
      class(swiftest_nbody_system), target, intent(in) :: self
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in) :: param
         !! Input colleciton of user-defined parameters
      class(*),                     intent(in) :: timer
         !! Object used for computing elapsed wall time  (must be unlimited polymorphic because the walltimer module requires base)
      ! Internals
      character(len=:), allocatable :: formatted_output

      select type(timer)
      class is (walltimer)
         formatted_output = fmt("ILOOP", param%iloop) // fmt("T", self%t) // fmt("NPL", self%pl%nbody) // fmt("NTP", self%tp%nbody)
         select type(pl => self%pl)
         class is (symba_pl)
            formatted_output = formatted_output // fmt("NPLM", pl%nplm)
         end select
         if (param%lenergy) then
            formatted_output = formatted_output // fmt("LTOTERR", self%L_total_error) // fmt("ETOTERR", self%te_error) &
                             // fmt("EMODERR", self%E_model_error) &
                             // fmt("MTOTERR", self%Mtot_error) // fmt("KEOERR", self%ke_orbit_error) &
                             // fmt("PEERR", self%pe_error) &
                             // fmt("EORBERR", self%E_orbit_error) // fmt("EUNTRERR", self%E_untracked_error) &
                             // fmt("LESCERR", self%L_escape_error) // fmt("MESCERR", self%Mescape_error)
            if (param%lclose) formatted_output = formatted_output // fmt("ECOLLERR", self%Ecoll_error)
            if (param%lrotation) formatted_output = formatted_output // fmt("KEROTERR", self%ke_rot_error) &
                             // fmt("LROTERR", self%L_rot_error)
         end if

         if (.not. timer%main_is_started) then ! This is the start of a new run
            formatted_output =  formatted_output // fmt("WT", 0.0_DP) // fmt("IWT", 0.0_DP) // fmt("WTPS", 0.0_DP)
         else
            formatted_output = formatted_output // fmt("WT", timer%wall_main) // fmt("IWT", timer%wall_step) &
                                               // fmt("WTPS", timer%wall_per_substep)
         end if
         write(*,*) formatted_output
      end select
      return

      contains

         function fmt_I4B(varname, val) result(pair_string)
            implicit none
            ! Arguments
            character(*), intent(in) :: varname !! The variable name of the pair
            integer(I4B), intent(in) :: val !! A 4-byte integer value
            ! Result
            character(len=:), allocatable :: pair_string
            ! Internals
            character(len=24) :: str_value

            write(str_value, *) val
            pair_string = trim(adjustl(varname)) // " " // trim(adjustl(str_value)) // ";"

            return
         end function fmt_I4B

         function fmt_I8B(varname, val) result(pair_string)
            implicit none
            ! Arguments
            character(*), intent(in) :: varname !! The variable name of the pair
            integer(I8B), intent(in) :: val     !! An 8-byte integer value
            ! Result
            character(len=:), allocatable :: pair_string
            ! Internals
            character(len=24) :: str_value

            write(str_value, *) val
            pair_string = trim(adjustl(varname)) // " " // trim(adjustl(str_value)) // ";"

            return
         end function fmt_I8B

         function fmt_DP(varname, val) result(pair_string)
            implicit none
            ! Arguments
            character(*), intent(in) :: varname !! The variable name of the pair
            real(DP),     intent(in) :: val     !! A double precision floating point value
            ! Result
            character(len=:), allocatable :: pair_string
            ! Internals
            character(len=24) :: str_value

            write(str_value, '(ES24.16)') val
            pair_string = trim(adjustl(varname)) // " " // trim(adjustl(str_value)) // ";"

            return
         end function fmt_DP

   end subroutine swiftest_io_compact_output


   module subroutine swiftest_io_conservation_report(self, param, lterminal)
      !! author: The Purdue Swiftest Team -  David A. Minton, Carlisle A. Wishard, Jennifer L.L. Pouplin, and Jacob R. Elliott
      !!
      !! Reports the current state of energy, mass, and angular momentum conservation in a run
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: self      !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param     !! Input colleciton of user-defined parameters
      logical,                      intent(in)    :: lterminal !! Indicates whether to output information to the terminal screen
      ! Internals
      real(DP), dimension(NDIM)       :: L_total_now,  L_orbit_now,  L_rot_now
      real(DP)                        :: ke_orbit_now,  ke_rot_now,  pe_now,  E_orbit_now, be_now, be_cb_now, te_now
      real(DP)                        :: GMtot_now, GMbodies_now, L_scale
      real(DP)                        :: E_ledger, GM_ledger
      real(DP), dimension(NDIM)       :: L_ledger
      real(DP),         parameter     :: MASS_ERROR_TOLERANCE = 1e-8_DP
         !! Largest relative change in the bodies' mass (see GMbodies) a run may show. Every mass change is booked, so only
         !! round-off remains: it has been measured at no more than about 1e-18 per step, and a missed booking shows up at
         !! 1e-7 or more
      character(len=*), parameter     :: EGYTERMFMT = '(" DL/L0 = ", ES12.5, "; DE_num/|E0| = ", ES12.5, &
                                                       &"; DE_mod/|E0| = ", ES12.5, "; DM/M0 = ", ES12.5)'

      associate(nbody_system => self, pl => self%pl, cb => self%cb, npl => self%pl%nbody, display_unit => param%display_unit)
         call nbody_system%get_energy_and_momentum(param)
         ke_orbit_now = nbody_system%ke_orbit
         ke_rot_now = nbody_system%ke_rot
         pe_now = nbody_system%pe
         be_now = nbody_system%be
         be_cb_now = nbody_system%be_cb
         te_now = nbody_system%te
         L_orbit_now(:) = nbody_system%L_orbit(:)
         L_rot_now(:) = nbody_system%L_rot(:)
         E_orbit_now = ke_orbit_now + pe_now
         ! Ledger entries record the changes made by processes outside the N-body problem. Taking them away leaves
         ! quantities that only integration error should change
         call nbody_system%get_ledger_totals(E_ledger, L_ledger, GM_ledger)
         L_total_now(:) = nbody_system%L_total(:) + nbody_system%L_escape(:) - L_ledger(:)
         GMtot_now = nbody_system%GMtot + nbody_system%GMescape - GM_ledger
         GMbodies_now = nbody_system%GMbodies + nbody_system%GMescape - GM_ledger

         if (param%lfirstenergy) then
            nbody_system%ke_orbit_orig = ke_orbit_now
            nbody_system%ke_rot_orig = ke_rot_now
            nbody_system%pe_orig = pe_now
            nbody_system%be_orig = be_now
            nbody_system%te_orig = te_now
            nbody_system%E_orbit_orig = E_orbit_now
            nbody_system%GMtot_orig = GMtot_now
            nbody_system%L_orbit_orig(:) = L_orbit_now(:)
            nbody_system%L_rot_orig(:) = L_rot_now(:)
            nbody_system%L_total_orig(:) = L_total_now(:)
            param%lfirstenergy = .false.
         end if
         ! The mass balance starts here on a new run, or on a restart from output that has no GMbodies baseline
         if (nbody_system%GMbodies_orig <= 0.0_DP) nbody_system%GMbodies_orig = GMbodies_now

         if (.not.param%lfirstenergy) then
            ! The modeled sources and sinks, and what is left of the change of the total energy: the numerical error
            nbody_system%dE_modeled = nbody_system%E_collisions + nbody_system%E_untracked + E_ledger - nbody_system%dbe_cb
            nbody_system%dE_numerical = nbody_system%te - nbody_system%te_orig - nbody_system%dE_modeled
            ! A run whose starting energy or angular momentum is zero (only test particles about the central body, say) has no
            ! scale to measure the errors against, so they are reported as zero rather than divided by zero
            if (abs(nbody_system%te_orig) < 10*tiny(1.0_DP)) then
               nbody_system%ke_orbit_error = 0.0_DP
               nbody_system%ke_rot_error = 0.0_DP
               nbody_system%pe_error = 0.0_DP
               nbody_system%be_error = 0.0_DP
               nbody_system%Ecoll_error = 0.0_DP
               nbody_system%E_untracked_error = 0.0_DP
               nbody_system%te_error = 0.0_DP
               nbody_system%E_model_error = 0.0_DP
            else
               nbody_system%ke_orbit_error = (ke_orbit_now - nbody_system%ke_orbit_orig) / abs(nbody_system%te_orig)
               nbody_system%ke_rot_error = (ke_rot_now - nbody_system%ke_rot_orig) / abs(nbody_system%te_orig)
               nbody_system%pe_error = (pe_now - nbody_system%pe_orig) / abs(nbody_system%te_orig)
               nbody_system%be_error = (be_now - nbody_system%be_orig + nbody_system%dbe_cb) / abs(nbody_system%te_orig)
               nbody_system%Ecoll_error = nbody_system%E_collisions / abs(nbody_system%te_orig)
               nbody_system%E_untracked_error = nbody_system%E_untracked / abs(nbody_system%te_orig)
               nbody_system%E_model_error = nbody_system%dE_modeled / abs(nbody_system%te_orig)
               nbody_system%te_error = nbody_system%dE_numerical / abs(nbody_system%te_orig)
            end if

            if (abs(nbody_system%E_orbit_orig) < 10*tiny(1.0_DP)) then
               nbody_system%E_orbit_error = 0.0_DP
            else
               nbody_system%E_orbit_error = (E_orbit_now - nbody_system%E_orbit_orig) / abs(nbody_system%E_orbit_orig)
            end if

            L_scale = norm2(nbody_system%L_total_orig(:))
            if (L_scale < 10*tiny(1.0_DP)) then
               nbody_system%L_orbit_error = 0.0_DP
               nbody_system%L_rot_error = 0.0_DP
               nbody_system%L_escape_error = 0.0_DP
               nbody_system%L_total_error = 0.0_DP
            else
               nbody_system%L_orbit_error = norm2(L_orbit_now(:) - nbody_system%L_orbit_orig(:)) / L_scale
               nbody_system%L_rot_error = norm2(L_rot_now(:) - nbody_system%L_rot_orig(:)) / L_scale
               nbody_system%L_escape_error = norm2(nbody_system%L_escape(:)) / L_scale
               nbody_system%L_total_error = norm2(L_total_now(:) - nbody_system%L_total_orig(:)) / L_scale
            end if

            nbody_system%Mescape_error = nbody_system%GMescape / nbody_system%GMtot_orig
            ! Mass balance of everything but the central body's initial mass (see GMbodies)
            if (nbody_system%GMbodies_orig > 0.0_DP) then
               nbody_system%Mtot_error = (GMbodies_now - nbody_system%GMbodies_orig) / nbody_system%GMbodies_orig
            else
               nbody_system%Mtot_error = 0.0_DP
            end if
#ifdef COARRAY
   if (this_image() == 1 .or. param%log_output) then
#endif
            if (lterminal) then
               write(display_unit, EGYTERMFMT) nbody_system%L_total_error, nbody_system%te_error, nbody_system%E_model_error, &
                                               nbody_system%Mtot_error
               if (param%log_output) flush(display_unit)
            end if

#ifdef COARRAY
   end if ! (this_image() == 1) then
#endif

            if (abs(nbody_system%Mtot_error) > MASS_ERROR_TOLERANCE) then
               write(*,*) "Severe error! Mass not conserved! Halting! DM/M0 = ", nbody_system%Mtot_error
               ! Save the frame of data to the bin file in the slot just after the present one for diagnostics
               call base_util_exit(FAILURE, param%display_unit)
            end if
         end if
      end associate

      return
   end subroutine swiftest_io_conservation_report


   module subroutine swiftest_io_display_run_information(self, param, integration_timer, phase, echo_unit, echo_title)
      !! author:  David A. Minton
      !!
      !! Reports the state of a run at the start, at every output frame, and at the end. Each report gives the time, the
      !! number of each kind of body (the system's pl, plm and tp, then any an add-on counts, see
      !! swiftest_addon_body_counts), the conservation errors when energy is tracked (computed beforehand by
      !! conservation_report), and the wall time per step, the time elapsed and an estimate of the time left.
      !!
      !! The report goes to the log file as one row of a table per frame, whose header is written again every
      !! HEADER_EVERY rows (and whenever the columns change), so that a column can be read down to follow a quantity
      !! through the run. What the terminal shows depends on display_style: CLASSIC shows the report as a block of
      !! labelled lines per frame, each count followed by its change since the frame before; PROGRESS shows the time and
      !! the estimated time left next to its progress bar.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: self !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param !! Current run configuration parameters
      type(walltimer),              intent(inout) :: integration_timer !! Object used for computing elapsed wall time
      character(len=*), optional,   intent(in)    :: phase !! One of "first" or "last"
      integer(I4B),     optional,   intent(in)    :: echo_unit !! A unit where each frame's report is also written, as a block
      character(len=*), optional,   intent(in)    :: echo_title !! Name of the simulation, at the start of each echoed block
      ! Internals
      integer(I4B),     parameter                   :: HEADER_EVERY = 40 !! Table rows between headers
      integer(I4B)                                  :: phase_val
      real(DP)                                      :: tfrac          !! Fraction of total simulation time completed
      type(progress_bar), save                      :: pbar           !! Object used to print out a progress bar
      character(len=64)                             :: pbarmessage
      character(len=NAMELEN), dimension(:), allocatable :: labels    !! Name of each kind of body
      integer(I8B),           dimension(:), allocatable :: counts    !! Number of bodies of each kind
      real(DP)                                      :: wall_interval, wall_elapsed, wall_left
      integer(I8B)                                  :: nsteps_interval, count_now
      logical                                       :: lenergy, lsame_columns, lreport, lchild, lterminal
      character(len=:), allocatable                 :: tunit, eta_text, line, hdr, text_total
      integer(I4B)                                  :: i

      phase_val = 1
      if (present(phase)) then
         if (phase == "first") then
            phase_val = 0
         else if (phase == "last") then
            phase_val = -1
         end if
      end if

      ! The fraction of the way from t0 to tstop, in either direction of time. A run that ends at t0 (a backward run back
      ! to the start) has no way to go, so it is all done
      if (param%tstop /= param%t0) then
         tfrac = (self%t - param%t0) / (param%tstop - param%t0)
      else
         tfrac = 1.0_DP
      end if
      tunit = time_unit_label(param%TU2S)
      ! An external perturber simulation steps inside the run that drives it, which has the run's elapsed time and ETA
      lchild = param%display_style == "NESTED"
      ! CLASSIC shows the report on the terminal too (that of the first image, in a Coarray run)
      lterminal = param%display_style == "CLASSIC"
#ifdef COARRAY
      lterminal = lterminal .and. this_image() == 1
#endif

      ! The frame at the end of the run has been reported already, unless the run writes no frames
      lreport = .not. (phase_val == -1 .and. self%status_report%lshown)
      if (lreport .and. self%status_report%lshown) lreport = self%t /= self%status_report%t_shown

      ! Wall time: the steps since the last report, all the steps so far, and from them the time left
      wall_interval = 0.0_DP
      nsteps_interval = 0_I8B
      ! The first report of a run comes before any step, but that of an external perturber simulation, which runs ahead,
      ! comes after its first step (its timer is running by then)
      if (lreport .and. (phase_val /= 0 .or. integration_timer%main_is_started)) then
         wall_interval = integration_timer%wall_step
         nsteps_interval = int(integration_timer%nsubsteps, kind=I8B)
         self%status_report%wall_steps = self%status_report%wall_steps + wall_interval
         self%status_report%nsteps = self%status_report%nsteps + nsteps_interval
      end if
      wall_elapsed = 0.0_DP
      if (integration_timer%main_is_started) then
         call system_clock(count_now)
         wall_elapsed = (count_now - integration_timer%count_start_main) / real(integration_timer%count_rate, DP)
      end if
      if (self%status_report%nsteps > 0_I8B) then
         wall_left = self%status_report%wall_steps / self%status_report%nsteps * max(param%nloops - param%iloop, 0_I8B)
         eta_text = duration_text(wall_left)
      else
         eta_text = "-"
      end if

      ! The counts: the system's own bodies, then those each add-on keeps track of
      call collect_counts(labels, counts)

      ! Conservation errors are computed where conservation_report is called: on image 1, or on every image that keeps
      ! its own log
      lenergy = param%lenergy
#ifdef COARRAY
      lenergy = lenergy .and. (this_image() == 1 .or. param%log_output)
#endif

#ifdef COARRAY
      if (this_image() == 1 .or. param%log_output) then
#endif
         if (phase_val == 0) then
            if (param%lrestart) then
               line = " *************** Swiftest " // VERSION // " restart " // param%integrator_label() // " *************** "
            else
               line = " *************** Swiftest " // VERSION // " start " // param%integrator_label() // " *************** "
            end if
            write(param%display_unit, '(A)') line
            if (lterminal) write(OUTPUT_UNIT, '(A)') line
            if (param%display_style == "PROGRESS") then
               call pbar%reset(param%nloops)
            else if (param%display_style == "COMPACT") then
               write(*,*) "SWIFTEST START " // param%integrator_label()
            end if
         end if
#ifdef COARRAY
      end if
#endif

      if (param%display_style == "PROGRESS") then
#ifdef COARRAY
         if (this_image() == 1) then
#endif
            write(pbarmessage, '("Time = ", ES12.5, " of ", ES12.5, A)') self%t, param%tstop, "; ETA " // eta_text
            call pbar%update(param%iloop, message=pbarmessage)
#ifdef COARRAY
         end if
#endif
      else if (param%display_style == "COMPACT") then
         call self%compact_output(param, integration_timer)
      end if

      if (lreport) then
         lsame_columns = allocated(self%status_report%labels)
         if (lsame_columns) lsame_columns = size(self%status_report%labels) == size(labels)
         if (lsame_columns) lsame_columns = all(self%status_report%labels == labels)

         call table_row(hdr, line)
         if (.not. lsame_columns .or. self%status_report%nrows >= HEADER_EVERY) then
            write(param%display_unit, '(A)') hdr
            self%status_report%nrows = 0
         end if
         write(param%display_unit, '(A)') line
         self%status_report%nrows = self%status_report%nrows + 1
         if (lterminal) then
            call write_block(OUTPUT_UNIT, "")
            flush(OUTPUT_UNIT)
         end if
         if (present(echo_unit)) then
            if (echo_unit >= 0) then
               if (present(echo_title)) then
                  call write_block(echo_unit, echo_title)
               else
                  call write_block(echo_unit, "")
               end if
               flush(echo_unit)
            end if
         end if

         self%status_report%labels = labels
         self%status_report%counts = counts
         self%status_report%t_shown = self%t
         self%status_report%lshown = .true.
      end if

#ifdef COARRAY
      if (this_image() == num_images() .or. param%log_output) then
#endif
         if (phase_val == -1) then
            if (lchild) then
               ! An external perturber simulation's steps can take less than a second in all
               if (self%status_report%wall_steps < 1.0_DP) then
                  text_total = per_step_text(self%status_report%wall_steps)
               else
                  text_total = duration_text(self%status_report%wall_steps)
               end if
               write(param%display_unit, '(A)') " Wall time of the steps: " // text_total // &
                                                "; steps: " // count_text(self%status_report%nsteps)
            else
               line = " Total wall time: " // duration_text(wall_elapsed) // "; steps: " // &
                      count_text(self%status_report%nsteps)
               write(param%display_unit, '(A)') line
               if (lterminal) write(OUTPUT_UNIT, '(A)') line
            end if
            line = " *************** Swiftest stop " // param%integrator_label() // " *************** "
            write(param%display_unit, '(A)') line
            if (lterminal) then
               write(OUTPUT_UNIT, '(A)') line
               flush(OUTPUT_UNIT)
            end if
            if (param%display_style == "COMPACT") write(*,*) "SWIFTEST STOP" // param%integrator_label()
            if (param%log_output) close(param%display_unit)
         else
            ! Flushed on the terminal too, which is a file when a batch job's output is redirected
            flush(param%display_unit)
         end if
#ifdef COARRAY
      end if
#endif

      return

   contains

      subroutine collect_counts(labels, counts)
         !! Lists the kinds of body and their numbers: pl, plm (SyMBA only), tp, then those of each add-on
         implicit none
         character(len=NAMELEN), dimension(:), allocatable, intent(out) :: labels
         integer(I8B),           dimension(:), allocatable, intent(out) :: counts
         character(len=NAMELEN), dimension(:), allocatable :: addon_labels
         integer(I8B),           dimension(:), allocatable :: addon_counts
         integer(I4B) :: k

         labels = [character(len=NAMELEN) :: "pl"]
         counts = [int(self%pl%nbody, kind=I8B)]
         select type(nbody_system => self)
         class is (symba_nbody_system)
            labels = [character(len=NAMELEN) :: labels, "plm"]
            counts = [counts, int(nbody_system%pl%nplm, kind=I8B)]
         end select
         labels = [character(len=NAMELEN) :: labels, "tp"]
         counts = [counts, int(self%tp%nbody, kind=I8B)]
         if (allocated(self%addons)) then
            do k = 1, size(self%addons)
               if (.not. allocated(self%addons(k)%item)) cycle
               call self%addons(k)%item%body_counts(self, addon_labels, addon_counts)
               labels = [character(len=NAMELEN) :: labels, addon_labels]
               counts = [counts, addon_counts]
            end do
         end if
      end subroutine collect_counts


      subroutine write_block(unit, title)
         !! Writes the report of a frame as a block of labelled lines, for the terminal. The block of a simulation nested
         !! in the run (one with a title) is indented under the run's block of the same frame, and has no wall times,
         !! which are the run's.
         implicit none
         integer(I4B),     intent(in) :: unit
            !! Where to write it
         character(len=*), intent(in) :: title
            !! Name of the simulation, at the start of the block (none for the run itself)
         character(len=:), allocatable :: text, indent
         character(len=32) :: buf
         integer(I4B) :: k
         integer(I8B) :: change
         logical :: lnested

         lnested = len_trim(title) > 0
         indent = ""
         if (lnested) indent = "    "
         text = indent // "--- "
         if (lnested) text = text // trim(title) // " | "
#ifdef COARRAY
         if (param%lcoarray) text = text // "image " // count_text(int(this_image(), kind=I8B)) // " | "
#endif
         write(buf, '(F5.1)') 100 * tfrac
         text = text // "step " // count_text(max(param%iloop, 0_I8B)) // " of " // count_text(param%nloops) // &
                " | t = " // real_text(self%t, 5) // " " // tunit // " of " // real_text(param%tstop, 5) // " " // &
                tunit // " (" // trim(adjustl(buf)) // "%) ---"
         write(unit, '(A)') text

         text = indent // "   bodies     "
         do k = 1, size(labels)
            if (k > 1) text = text // "   "
            text = text // trim(labels(k)) // ": " // count_text(counts(k))
            if (lsame_columns) then
               change = counts(k) - self%status_report%counts(k)
               if (change > 0) then
                  text = text // " (+" // count_text(change) // ")"
               else if (change < 0) then
                  text = text // " (-" // count_text(-change) // ")"
               end if
            end if
         end do
         write(unit, '(A)') text

         if (lenergy) then
            write(unit, '(A)') indent // "   energy     numerical dE/|E0|: " // signed_text(self%te_error) // &
                                             "   modeled dE/|E0|: " // signed_text(self%E_model_error)
            write(unit, '(A)') indent // "   conserved  dL/L0: " // signed_text(self%L_total_error) // &
                                             "   dM/M0: " // signed_text(self%Mtot_error)
         end if

         if (lnested) return
         text = "   wall       "
         if (nsteps_interval > 0_I8B) then
            text = text // "interval: " // duration_text(wall_interval) // " (" // &
                   per_step_text(wall_interval / nsteps_interval) // "/step)   "
         end if
         text = text // "elapsed: " // duration_text(wall_elapsed) // "   ETA: " // eta_text
         write(unit, '(A)') trim(text)
      end subroutine write_block


      subroutine table_row(hdr, row)
         !! Builds the header of the table and the row of this frame, column by column, so that the two always agree
         implicit none
         character(len=:), allocatable, intent(out) :: hdr, row
         character(len=32) :: buf
         integer(I4B) :: k

         hdr = ""
         row = ""
#ifdef COARRAY
         if (param%lcoarray) call add_column(hdr, row, "image", count_text(int(this_image(), kind=I8B)), 5)
#endif
         call add_column(hdr, row, "time (" // tunit // ")", real_text(self%t, 4), 10)
         write(buf, '(F5.1,"%")') 100 * tfrac
         call add_column(hdr, row, "done", trim(adjustl(buf)), 6)
         do k = 1, size(labels)
            call add_column(hdr, row, trim(labels(k)), count_text(counts(k)), 7)
         end do
         if (lenergy) then
            call add_column(hdr, row, "dE_num/|E0|", signed_text(self%te_error), 9)
            call add_column(hdr, row, "dE_mod/|E0|", signed_text(self%E_model_error), 9)
            call add_column(hdr, row, "dL/L0", signed_text(self%L_total_error), 9)
            call add_column(hdr, row, "dM/M0", signed_text(self%Mtot_error), 9)
         end if
         if (nsteps_interval > 0_I8B) then
            call add_column(hdr, row, "wall/step", per_step_text(wall_interval / nsteps_interval), 9)
         else
            call add_column(hdr, row, "wall/step", "-", 9)
         end if
         if (.not. lchild) then
            call add_column(hdr, row, "elapsed", duration_text(wall_elapsed), 9)
            call add_column(hdr, row, "ETA", eta_text, 9)
         end if

      end subroutine table_row


      subroutine add_column(hdr, row, name, value, width)
         !! Appends a column to the table's header and row, right-justified to the wider of its width, name and value
         implicit none
         character(len=:), allocatable, intent(inout) :: hdr, row
         character(len=*),              intent(in)    :: name, value
         integer(I4B),                  intent(in)    :: width
         integer(I4B) :: w

         w = max(width, len(name), len(value))
         hdr = hdr // "  " // repeat(" ", w - len(name)) // name
         row = row // "  " // repeat(" ", w - len(value)) // value
      end subroutine add_column

   end subroutine swiftest_io_display_run_information


   function count_text(n) result(text)
      !! Writes a count with no padding
      implicit none
      integer(I8B), intent(in) :: n
      character(len=:), allocatable :: text
      character(len=24) :: buf

      write(buf, '(I0)') n
      text = trim(buf)
   end function count_text


   function real_text(x, ndigits) result(text)
      !! Writes a number in scientific notation with ndigits digits after the point, with no padding
      implicit none
      real(DP),     intent(in) :: x
      integer(I4B), intent(in) :: ndigits
      character(len=:), allocatable :: text
      character(len=32) :: buf, fmt

      write(fmt, '("(ES",I0,".",I0,")")') ndigits + 8, ndigits
      write(buf, fmt) x
      text = trim(adjustl(buf))
   end function real_text


   function signed_text(x) result(text)
      !! Writes a relative error with its sign and three significant digits, such as +4.87E-09
      implicit none
      real(DP), intent(in) :: x
      character(len=:), allocatable :: text
      character(len=32) :: buf

      write(buf, '(SP,ES9.2)') x
      text = trim(adjustl(buf))
   end function signed_text


   function per_step_text(seconds) result(text)
      !! Writes a wall time per step in the unit that suits it, such as 12.0ms
      implicit none
      real(DP), intent(in) :: seconds
      character(len=:), allocatable :: text
      character(len=32) :: buf

      if (seconds < 1e-3_DP) then
         write(buf, '(F6.1,"us")') seconds * 1e6_DP
      else if (seconds < 1.0_DP) then
         write(buf, '(F6.1,"ms")') seconds * 1e3_DP
      else
         write(buf, '(F6.1,"s")') seconds
      end if
      text = trim(adjustl(buf))
   end function per_step_text


   function duration_text(seconds) result(text)
      !! Writes a wall-clock duration to the precision a person needs: 42.1s, 12m05s, 3h12m, or 6d01h
      implicit none
      real(DP), intent(in) :: seconds
      character(len=:), allocatable :: text
      character(len=32) :: buf
      integer(I8B) :: s

      if (seconds < 60.0_DP) then
         write(buf, '(F4.1,"s")') max(seconds, 0.0_DP)
      else
         s = nint(seconds, kind=I8B)
         if (s < 3600_I8B) then
            write(buf, '(I0,"m",I2.2,"s")') s / 60, mod(s, 60_I8B)
         else if (s < 86400_I8B) then
            write(buf, '(I0,"h",I2.2,"m")') s / 3600, mod(s, 3600_I8B) / 60
         else
            write(buf, '(I0,"d",I2.2,"h")') s / 86400, mod(s, 86400_I8B) / 3600
         end if
      end if
      text = trim(adjustl(buf))
   end function duration_text


   function time_unit_label(TU2S) result(label)
      !! Names the time unit when it is a common one (y, d, h or s), and TU otherwise
      implicit none
      real(QP), intent(in) :: TU2S
      character(len=:), allocatable :: label

      if (abs(TU2S / 3.15576e7_QP - 1) < 1e-3_QP) then
         label = "y"
      else if (abs(TU2S / 86400.0_QP - 1) < 1e-6_QP) then
         label = "d"
      else if (abs(TU2S / 3600.0_QP - 1) < 1e-6_QP) then
         label = "h"
      else if (abs(TU2S - 1) < 1e-6_QP) then
         label = "s"
      else
         label = "TU"
      end if
   end function time_unit_label


   module subroutine swiftest_io_dump_param(self, param_file_name)
      !! author: David A. Minton
      !!
      !! Dump integration parameters to file
      !!
      !! Adapted from David E. Kaufmann's Swifter routine io_dump_param.f90
      !! Adapted from Martin Duncan's Swift routine io_dump_param.f
      implicit none
      ! Arguments
      class(swiftest_parameters), intent(in) :: self    !! Output collection of parameters
      character(len=*),          intent(in) :: param_file_name !! Parameter input file name (i.e. param.in)
      ! Internals
      character(STRMAX)        :: errmsg !! Error message in UDIO procedure
      integer(I4B)             :: ierr

      open(unit = LUN, file = param_file_name, status='replace', form = 'FORMATTED', err = 667, iomsg = errmsg)
      !! todo: Currently this procedure does not work in user-defined derived-type input mode
      !!    due to compiler incompatabilities
      !write(LUN,'(DT)') param
      call self%writer(LUN, iotype = "none", v_list = [0], iostat = ierr, iomsg = errmsg)
      if (ierr == 0) then
         close(LUN, err = 667, iomsg = errmsg)
         return
      end if

      667 continue
      write(*,*) "Error opening parameter dump file " // trim(adjustl(errmsg))
      call base_util_exit(FAILURE, self%display_unit)
   end subroutine swiftest_io_dump_param


   module subroutine swiftest_io_dump_system(self, param, system_history)
      !! author: David A. Minton
      !!
      !! Dumps the buffered frames of the nbody_system, with their run state, and its collision and encounter histories to
      !! the output, from which the run can restart if it is interrupted.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: self  !! Swiftest nbody_system object
      class(swiftest_parameters),   intent(inout) :: param !! Current run configuration parameters
      class(swiftest_storage),      intent(inout) :: system_history    !! Stores the system history between output dumps

      call swiftest_arrow_prepare_restart(self, system_history, param)

      ! Dump the encounter history if necessary. From here on a large buffer may be written early (encounter_util_snapshot)
      if ((param%lenc_save_trajectory .or. param%lenc_save_closest) &
         .and. allocated(self%encounter_history)) then
         call self%encounter_history%dump(param)
         self%encounter_history%lflush = .true.
      end if
      if (allocated(self%collision_history)) call self%collision_history%dump(param)

      ! Dump the nbody_system history to file. Each frame carries its run state (run_state.arrows), so a run restarts from
      ! any of its frames with RESTART and TSTART alone
      call swiftest_arrow_dump_storage(system_history, param, nbody_system_live=self)

      return
   end subroutine swiftest_io_dump_system


   module subroutine swiftest_io_dump_storage(self, param)
      !! author: David A. Minton
      !!
      !! Dumps the buffered time history of the simulation to the Arrow IPC dataset.
      implicit none
      ! Arguments
      class(swiftest_storage),    intent(inout) :: self   !! Swiftest simulation history storage object
      class(swiftest_parameters), intent(inout) :: param  !! Current run configuration parameters

      if (self%iframe == 0) return
      call swiftest_arrow_dump_storage(self, param)
      return
   end subroutine swiftest_io_dump_storage


   module subroutine swiftest_io_get_args(integrator, param_file_name, display_style, from_cli)
      !! author: David A. Minton
      !!
      !! Reads in the name of the parameter file from command line arguments.
      implicit none
      ! Arguments
      character(len=:), intent(inout), allocatable :: integrator      !! Symbolic code of the requested integrator
      character(len=:), intent(inout), allocatable :: param_file_name !! Name of the input parameters file
      character(len=:), intent(inout), allocatable :: display_style   !! Style of the output display
                                                                      !! {"CLASSIC", "COMPACT", "PROGRESS", "QUIET"}).
                                                                      !! Default is "CLASSIC"
      logical,          intent(in)                 :: from_cli        !! If true, get command-line arguments. Otherwise, use the
                                                                      !! values of the input variables
      ! Internals
      character(len=STRMAX), dimension(:), allocatable :: arg
      character(len=STRMAX), dimension(3)              :: tmp_arg
      integer(I4B), dimension(:), allocatable :: ierr
      integer :: i, narg
      character(len=:), allocatable :: extension

      if (from_cli) then
         narg = command_argument_count()
         if (narg > 0) then
            allocate(arg(narg), ierr(narg))
            do i = 1, narg
               call get_command_argument(i, arg(i), status = ierr(i))
            end do
            if (any(ierr /= 0)) call base_util_exit(USAGE)
         else
            call base_util_exit(USAGE)
         end if
      else
         narg = 0
         if (len(integrator) > 0) then
            narg = narg + 1
            tmp_arg(narg) = integrator
         end if
         if (len(param_file_name) > 0) then
            narg = narg + 1
            tmp_arg(narg) = param_file_name
         end if
         if (len(display_style) > 0) then
            narg = narg + 1
            tmp_arg(narg) = display_style
         end if
         allocate(arg(narg))
         arg(1:narg) = tmp_arg(1:narg)
         deallocate(integrator, param_file_name, display_style)
      end if

      ! Allow a self-contained YAML file. Resolve the selection before allocating the integrator, using the
      ! same YAML reader as the full parameter pass. The traditional positional invocation still overrides it.
      if (narg >= 1 .and. narg <= 2) then
         if (param_yaml_is_yaml(trim(arg(1)))) then
            block
               character(STRMAX), allocatable :: lines(:)
               logical, allocatable :: core(:)
               character(STRMAX) :: message
               integer(I4B) :: status

               call param_yaml_to_lines(trim(arg(1)), lines, core, status, message)
               if (status /= 0) then
                  write(*,'(A)') trim(message)
                  call base_util_exit(FAILURE)
               end if
               tmp_arg(1) = ""
               do i = 1, size(lines)
                  if (core(i) .and. index(lines(i), "INTEGRATOR ") == 1) &
                     tmp_arg(1) = adjustl(lines(i)(len("INTEGRATOR ")+1:))
               end do
               if (len_trim(tmp_arg(1)) == 0) then
                  write(*,'(A)') "Set algorithms.integrator in YAML or supply the integrator before the filename"
                  call base_util_exit(FAILURE)
               end if
               tmp_arg(2:narg+1) = arg
               narg = narg + 1
               arg = tmp_arg(1:narg)
            end block
         end if
      end if
      if (narg == 1) then
         if (arg(1) == '-v' .or. arg(1) == '--version') then
            call swiftest_util_version()
         else if (arg(1) == '-h' .or. arg(1) == '--help') then
            call base_util_exit(HELP)
         else
            call base_util_exit(USAGE)
         end if
      else if (narg >= 2) then
         call swiftest_io_toupper(arg(1))
         select case(arg(1))
         case('HELIO')
            integrator = INT_HELIO
         case('IAS15')
            integrator = INT_IAS15
         case('TU', 'TU4')
            integrator = INT_TU4
         case('WHM')
            integrator = INT_WHM
         case('RMVS')
            integrator = INT_RMVS
         case('SYMBA')
            integrator = INT_SYMBA
         case('RINGMOONS', 'RINGMOONS-SYMBA', 'RINGMOONS_SYMBA')
            write(*,*) 'The integrator name ' // trim(adjustl(arg(1))) // ' was removed. Use symba with RINGMOONS = T ' // &
                       '(and RINGMOONS_CONVERSIONS = T for ringmoons-symba); swiftest.Simulation reads such a file and ' // &
                       'writes it anew, and swiftest migrate rewrites a legacy one.'
            call base_util_exit(FAILURE)
         case default
            ! An extension's integrator is passed on by its own name; set_integrator gives the built-in one it runs as
            if (swiftest_extension_integrator(arg(1), integrator, extension)) then
               integrator = extension
            else
               integrator = UNKNOWN_INTEGRATOR
               write(*,*) trim(adjustl(arg(1))) // ' is not a valid integrator.'
               call base_util_exit(FAILURE)
            end if
         end select
         param_file_name = trim(adjustl(arg(2)))
      end if

      if (narg == 2) then
         display_style = "PROGRESS"
      else if (narg == 3) then
         call swiftest_io_toupper(arg(3))
         display_style = trim(adjustl(arg(3)))
      else
         call base_util_exit(USAGE)
      end if

      return
   end subroutine swiftest_io_get_args


   module function swiftest_io_get_token(buffer, ifirst, ilast, ierr) result(token)
      !! author: David A. Minton
      !!
      !! Retrieves a character token from an input string. Here a token is defined as any set of contiguous non-blank characters not
      !! beginning with or containing "!". If "!" is present, any remaining part of the buffer including the "!" is ignored
      !!
      !! Adapted from David E. Kaufmann's Swifter routine swiftest_io_get_token.f90
      implicit none
      ! Arguments
      character(len=*), intent(in)    :: buffer         !! Input string buffer
      integer(I4B),     intent(inout) :: ifirst         !! Index of the buffer at which to start the search for a token
      integer(I4B),     intent(out)   :: ilast          !! Index of the buffer at the end of the returned token
      integer(I4B),     intent(out)   :: ierr           !! Error code
      ! Result
      character(len=:), allocatable   :: token          !! Returned token string
      ! Internals
      integer(I4B) :: i, ilength
      logical      :: lblank

      ilength = len(buffer)

      if (ifirst > ilength) then
         ilast = ifirst
         ierr = -1 !! Bad input
         token = ''
         return
      end if
      do i = ifirst, ilength
         if (buffer(i:i) /= ' ') exit
      end do
      ! Fortran may evaluate both operands of .or., so the character is read only when i is inside the buffer
      lblank = (i > ilength)
      if (.not. lblank) lblank = (buffer(i:i) == '!')
      if (lblank) then
         ifirst = i
         ilast = i
         ierr = -2 !! No valid token
         token = ''
         return
      end if
      ifirst = i
      do i = ifirst, ilength
         if ((buffer(i:i) == ' ') .or. (buffer(i:i) == '!')) exit
      end do
      ilast = i - 1
      ierr = 0

      token = buffer(ifirst:ilast)

      return
   end function swiftest_io_get_token


   module subroutine swiftest_io_log_one_message(file, message)
      !! author: David A. Minton
      !!
      !! Writes a single message to a log file
      implicit none
      ! Arguments
      character(len=*), intent(in) :: file   !! Name of file to log
      character(len=*), intent(in) :: message !! Message to write to the log file
      ! Internals
      character(STRMAX) :: errmsg

      open(unit=LUN, file=trim(adjustl(file)), status = 'OLD', position = 'APPEND', form = 'FORMATTED', err = 667, iomsg = errmsg)
      write(LUN, '(A)', err = 667, iomsg = errmsg) " " // trim(adjustl(message))
      close(LUN)

      return
      667 continue
      write(*,*) "Error writing message to log file: " // trim(adjustl(errmsg))
   end subroutine swiftest_io_log_one_message


   module subroutine swiftest_io_check_backward(param, unit)
      !! author: David A. Minton
      !!
      !! A run with a negative step integrates backward in time. Only the integrators whose steps are time-symmetric, and
      !! only conservative forces, can be run that way: dissipation (tides, drag, migration, damping), thermal forces and
      !! collisions cannot be reversed, so a backward run with any of them stops here.
      implicit none
      ! Arguments
      class(swiftest_parameters), intent(in) :: param
         !! Current run configuration parameters
      integer(I4B),               intent(in) :: unit
         !! Unit to write the error to
      ! Internals
      character(STRMAX) :: what

      if (param%dt >= 0.0_DP) return
      what = ""
      if ((param%integrator /= INT_WHM) .and. (param%integrator /= INT_HELIO) .and. (param%integrator /= INT_TU4)) then
         what = "the " // trim(param%integrator) // " integrator (only WHM, HELIO and TU4 can run backward)"
      else if (param%ltides) then
         what = "tides"
      else if (param%lfigure_response) then
         what = "figures that respond to their spin and the tides"
      else if (param%lradiation .or. param%lfacet_radiation) then
         what = "radiation forces"
      else if (param%lyarkovsky .or. param%lyarkovsky_pl .or. param%lyarkovsky_schach) then
         what = "the Yarkovsky effect"
      else if (param%lyorp) then
         what = "YORP"
      else if (param%ltp_migration) then
         what = "test particle migration (tau_a)"
      else if (param%ltp_damping) then
         what = "test particle damping"
      end if
      if (what /= "") then
         ! An explicit format, so that no compiler wraps the line (Flang breaks list-directed output at 80 columns)
         write(unit, '(A)') "A backward run (negative DT) cannot include " // trim(what) // &
                            ": it is not reversible in time"
         call base_util_exit(FAILURE, unit)
      end if

      return
   end subroutine swiftest_io_check_backward


   module subroutine swiftest_io_log_start(param, file, header)
      !! author: David A. Minton
      !!
      !! Checks to see if a log file needs to be created if this is a new run, or appended if this is a restarted run
      implicit none
      ! Arguments
      class(swiftest_parameters), intent(in) :: param  !! Current Swiftest run configuration parameters
      character(len=*),           intent(in) :: file   !! Name of file to log
      character(len=*),           intent(in) :: header !! Header to print at top of log file
      ! Internals
      character(STRMAX) :: errmsg
      logical           :: lfile_exists

      inquire(file=trim(adjustl(file)), exist=lfile_exists)
      if (.not.param%lrestart .or. .not.lfile_exists) then
         open(unit=LUN, file=file, status="REPLACE", err = 667, iomsg = errmsg)
         write(LUN, '(A)', err = 667, iomsg = errmsg) " " // trim(adjustl(header))
      end if
      close(LUN)

      return

      667 continue
      write(*,*) "Error writing log file: " // trim(adjustl(errmsg))
   end subroutine swiftest_io_log_start


   module subroutine swiftest_io_get_t0_values_system(self, param)
      !! author: David A. Minton
      !!
      !! Gets the t0 values of various parameters such as energy and momentum on restart.
      implicit none
      class(swiftest_nbody_system), target, intent(inout) :: self !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param !! Current run configuration parameters

      call swiftest_arrow_get_t0_values_system(self, param%outfile, param)
      return
   end subroutine swiftest_io_get_t0_values_system


   module subroutine swiftest_io_remove_nul_char(string)
      !! author: David A. Minton
      !!
      !! Remove spaces and trailing NUL characters that are introduced by NetCDF strings
      implicit none
      ! Arguments
      character(len=*), intent(inout) :: string !! String to make upper case
      ! Internals
      integer(I4B) :: pos

      ! Cut at the first NUL character, if there is one (a string that starts with one becomes blank)
      pos = index(string, achar(0))
      if (pos > 0) then
         string = trim(adjustl(string(1:pos - 1)))
      else
         string = trim(adjustl(string))
      end if

      return
   end subroutine swiftest_io_remove_nul_char


   module subroutine swiftest_io_param_reader(self, unit, iotype, v_list, iostat, iomsg)
      !! author: The Purdue Swiftest Team - David A. Minton, Carlisle A. Wishard, Jennifer L.L. Pouplin, and Jacob R. Elliott
      !!
      !! Read in parameters for the integration
      !! as the newline characters are ignored in the input file when compiled in ifort.
      !!
      !! Adapted from David E. Kaufmann's Swifter routine io_init_param.f90
      !! Adapted from Martin Duncan's Swift routine io_init_param.f
      implicit none
      ! Arguments
      class(swiftest_parameters), intent(inout) :: self       !! Collection of parameters
      integer(I4B),               intent(in)    :: unit       !! File unit number
      character(len=*),           intent(in)    :: iotype     !! Dummy argument passed to the  input/output procedure contains the
                                                              !!    text from the char-literal-constant, prefixed with DT.
                                                              !!    If you do not include a char-literal-constant, the iotype
                                                              !!    argument contains only DT.
      character(len=*),           intent(in)    :: v_list(:)  !! The first element passes the integrator code to the reader
      integer(I4B),               intent(out)   :: iostat     !! IO status code
      character(len=*),           intent(inout) :: iomsg      !! Message to pass if iostat /= 0
      ! Internals
      logical                        :: byorp_set               !! Does the input file switch BYORP on or off?
      logical                        :: tstart_set              !! Is the start time set in the input file?
      logical                        :: tstop_set               !! Is the final time set in the input file?
      logical                        :: dt_set                  !! Is the step size set in the input file?
      logical                        :: lclose_plpl_set         !! Was CHK_PLPL explicitly set in the input file?
      integer(I4B)                   :: ilength, ifirst, ilast, i         !! Variables used to parse input file
      character(STRMAX)              :: line                              !! Line of the input file
      character(len=:), allocatable  :: line_trim, param_name, param_value !! Strings used to parse the param file
      character(STRMAX)              :: ext_entry                         !! Key or value kept for an extension
      character(*), parameter         :: linefmt = '(A)'                   !! Format code for simple text string
      integer(I4B)                   :: nseeds, nseeds_from_file
      logical                        :: seed_set                !! Is the random seed set in the input file?
      real(DP)                       :: tratio, y
      logical                        :: lyaml                   !! Is the parameter file in the YAML profile?
      character(STRMAX), allocatable :: yaml_lines(:)           !! The YAML file as classic parameter lines
      logical, allocatable           :: yaml_core(:)            !! Whether each of those keys is a core key
      integer(I4B)                   :: iyaml, yaml_ierr
      character(STRMAX), allocatable :: log_paths(:), log_values(:) !! The settings as nested YAML, for the log
      character(STRMAX)              :: log_path, log_value
      character(len=:), allocatable  :: yaml_path, yaml_value
      logical                        :: lbad_flag               !! Was a logical parameter given a value that is not one?
      real(DP)                       :: tlast                   !! Time of the last output frame, for a restart
      logical                        :: lfound_last             !! Whether the output has a frame to restart from
      ! Set here, not in the declarations, which would SAVE them from one call to the next (a nested simulation reads
      ! its own parameter file in the same process)
      tstart_set = .false.
      byorp_set = .false.
      tstop_set = .false.
      dt_set = .false.
      lclose_plpl_set = .false.
      seed_set = .false.
      lbad_flag = .false.
      associate(param => self)
         ! Parse the file line by line, extracting tokens then matching them up with known parameters if possible
         call random_seed(size = nseeds)
         if (allocated(param%seed)) deallocate(param%seed)
         allocate(param%seed(nseeds))
         if (allocated(param%ext_param_name)) deallocate(param%ext_param_name)
         if (allocated(param%ext_param_value)) deallocate(param%ext_param_value)
#ifdef COARRAY
      if (this_image() == 1) then
#endif
         lyaml = param_yaml_is_yaml(param%param_file_name)
         if (lyaml) then
            call param_yaml_to_lines(param%param_file_name, yaml_lines, yaml_core, yaml_ierr, iomsg, log_paths, log_values)
            if (yaml_ierr /= 0) then
               iostat = -1
               go to 667
            end if
         else
            open(unit = unit, file = param%param_file_name, status = 'old', err = 667, iomsg = iomsg)
         end if
         iyaml = 0
         if (.not. lyaml) allocate(log_paths(0), log_values(0))
         do
            if (lyaml) then
               iyaml = iyaml + 1
               if (iyaml > size(yaml_lines)) go to 1
               line = yaml_lines(iyaml)
            else
               read(unit = unit, fmt = linefmt, end = 1, err = 667, iomsg = iomsg) line
            end if
            line_trim = trim(adjustl(line))
            ilength = len(line_trim)
            if ((ilength /= 0)) then
               ifirst = 1
               ! Read the pair of tokens. The first one is the parameter name, the second is the value.
               param_name = swiftest_io_get_token(line_trim, ifirst, ilast, iostat)
               if (param_name == '') cycle ! No parameter name (usually because this line is commented out)
               if (.not. lyaml) then
                  call param_yaml_from_line(line_trim, yaml_path, yaml_value)
                  log_path = yaml_path
                  log_value = yaml_value
                  log_paths = [log_paths, log_path]
                  log_values = [log_values, log_value]
               end if
               call swiftest_io_toupper(param_name)
               ifirst = ilast + 1
               param_value = swiftest_io_get_token(line_trim, ifirst, ilast, iostat)
               select case (param_name)
               case ("T0")
                  read(param_value, *, err = 667, iomsg = iomsg) param%t0
               case ("TSTART")
                  read(param_value, *, err = 667, iomsg = iomsg) param%tstart
                  tstart_set = .true.
               case ("TSTOP")
                  read(param_value, *, err = 667, iomsg = iomsg) param%tstop
                  tstop_set = .true.
               case ("DT")
                  read(param_value, *, err = 667, iomsg = iomsg) param%dt
                  dt_set = .true.
               case ("CB_IN")
                  param%incbfile = param_value
               case ("PL_IN")
                  param%inplfile = param_value
               case ("TP_IN")
                  param%intpfile = param_value
               case ("NC_IN")
                  param%nc_in = param_value
               case ("IN_TYPE")
                  call swiftest_io_toupper(param_value)
                  param%in_type = param_value
               case ("IN_FORM")
                  call swiftest_io_toupper(param_value)
                  param%in_form = param_value
               case ("ISTEP_OUT")
                  read(param_value, *) param%istep_out
               case ("NSTEP_OUT")
                  read(param_value, *) param%nstep_out
               case ("BIN_OUT")
                  param%outfile = param_value
               case ("OUT_TYPE")
                  call swiftest_io_toupper(param_value)
                  param%out_type = param_value
               case ("OUT_FORM")
                  call swiftest_io_toupper(param_value)
                  param%out_form = param_value
               case ("OUT_STAT")
                  call swiftest_io_toupper(param_value)
                  param%out_stat = param_value
               case ("DUMP_CADENCE")
                  read(param_value, *, err = 667, iomsg = iomsg) param%dump_cadence
                  if (param%dump_cadence < 0) then
                     write(iomsg, *) 'Invalid DUMP_CADENCE. Must be a positive integer or 0.'
                     iostat = -1
                     return
                  end if
               case ("DUMP_INTERVAL")
                  read(param_value, *, err = 667, iomsg = iomsg) param%dump_interval
               case ("CHK_CLOSE")
                  call swiftest_io_toupper(param_value)
                  call set_flag(param%lclose)
                  if (lbad_flag) go to 667
               case ("CHK_PLPL")
                  call swiftest_io_toupper(param_value)
                  call set_flag(param%lclose_plpl)
                  if (lbad_flag) go to 667
                  lclose_plpl_set = .true.
               case ("CHK_RMIN")
                  read(param_value, *, err = 667, iomsg = iomsg) param%rmin
               case ("CHK_RMAX")
                  read(param_value, *, err = 667, iomsg = iomsg) param%rmax
               case ("CHK_EJECT")
                  read(param_value, *, err = 667, iomsg = iomsg) param%rmaxu
               case ("CHK_QMIN")
                  read(param_value, *, err = 667, iomsg = iomsg) param%qmin
               case ("CHK_QMIN_COORD")
                  call swiftest_io_toupper(param_value)
                  param%qmin_coord = param_value
               case ("CHK_QMIN_RANGE")
                  read(param_value, *, err = 667, iomsg = iomsg) param%qmin_alo
                  ifirst = ilast + 2
                  param_value = swiftest_io_get_token(line, ifirst, ilast, iostat)
                  read(param_value, *, err = 667, iomsg = iomsg) param%qmin_ahi
               case ("EXTRA_FORCE")
                  call swiftest_io_toupper(param_value)
                  call set_flag(param%lextra_force)
                  if (lbad_flag) go to 667
               case ("BIG_DISCARD")
                  call swiftest_io_toupper(param_value)
                  call set_flag(param%lbig_discard)
                  if (lbad_flag) go to 667
               case ("RHILL_PRESENT")
                  call swiftest_io_toupper(param_value)
                  call set_flag(param%lrhill_present)
                  if (lbad_flag) go to 667
               case ("MU2KG")
                  read(param_value, *, err = 667, iomsg = iomsg) param%MU2KG
               case ("TU2S")
                  read(param_value, *, err = 667, iomsg = iomsg) param%TU2S
               case ("DU2M")
                  read(param_value, *, err = 667, iomsg = iomsg) param%DU2M
               ! Assigned rather than read, so that a name is taken as it is written
               case ("MU_NAME")
                  param%MU_name = trim(adjustl(param_value))
               case ("DU_NAME")
                  param%DU_name = trim(adjustl(param_value))
               case ("TU_NAME")
                  param%TU_name = trim(adjustl(param_value))
               case ("ENERGY")
                  call swiftest_io_toupper(param_value)
                  call set_flag(param%lenergy)
                  if (lbad_flag) go to 667
               case ("GR")
                  call swiftest_io_toupper(param_value)
                  call set_flag(param%lgr)
                  if (lbad_flag) go to 667
               case ("ROTATION")
                  call swiftest_io_toupper(param_value)
                  call set_flag(param%lrotation)
                  if (lbad_flag) go to 667
               case ("BYORP")
                  call swiftest_io_toupper(param_value)
                  call set_flag(param%lbyorp)
                  if (lbad_flag) go to 667
                  byorp_set = .true.
               case ("RADIATION_ENABLED")
                  call swiftest_io_toupper(param_value)
                  call set_flag(param%lradiation_enabled)
                  if (lbad_flag) go to 667
               case ("RIGID_ROTATION")
                  call swiftest_io_toupper(param_value)
                  call set_flag(param%lrigid_rotation)
                  if (lbad_flag) go to 667
               case ("TIDES")
                  call swiftest_io_toupper(param_value)
                  call set_flag(param%ltides)
                  if (lbad_flag) go to 667
               case("FACET_RADIATION")
                  call swiftest_io_toupper(param_value)
                  call set_flag(param%lfacet_radiation_request)
                  if (lbad_flag) go to 667
               case("FACET_SELF_INTERACTION")
                  call swiftest_io_toupper(param_value)
                  param%facet_self_interaction = trim(param_value)
               case("FACET_VIEW_RAYS")
                  read(param_value, *, err = 667, iomsg = iomsg) param%facet_view_rays
               case("FACET_MUTUAL_HEATING")
                  call swiftest_io_toupper(param_value)
                  call set_flag(param%lfacet_mutual_heating)
                  if (lbad_flag) go to 667
               case("RADIATION")
                  call swiftest_io_toupper(param_value)
                  call set_flag(param%lradiation)
                  if (lbad_flag) go to 667
               case("YARKOVSKY")
                  call swiftest_io_toupper(param_value)
                  call set_flag(param%lyarkovsky)
                  if (lbad_flag) go to 667
               case("TIDE_PAIRS_FILE")
                  param%tide_pairs_file = param_value
               case("TIDE_MODEL")
                  call swiftest_io_toupper(param_value)
                  param%tide_model = trim(param_value)
               case("YARKOVSKY_MODEL")
                  call swiftest_io_toupper(param_value)
                  param%yarkovsky_model = trim(param_value)
               case("RADIATION_SHADOW_MIN_RADIUS")
                  read(param_value, *, err = 667, iomsg = iomsg) param%radiation_shadow_rmin
               case("TP_DAMPING_TAU_E")
                  read(param_value, *, err = 667, iomsg = iomsg) param%tp_damping_tau_e
               case("TP_DAMPING_TAU_I")
                  read(param_value, *, err = 667, iomsg = iomsg) param%tp_damping_tau_i
               case("TP_DAMPING_NBIN")
                  read(param_value, *, err = 667, iomsg = iomsg) param%tp_damping_nbin
               case("TP_DAMPING_RMIN")
                  read(param_value, *, err = 667, iomsg = iomsg) param%tp_damping_rmin
               case("TP_DAMPING_RMAX")
                  read(param_value, *, err = 667, iomsg = iomsg) param%tp_damping_rmax
               case("TP_DAMPING_PLANE_STEPS")
                  read(param_value, *, err = 667, iomsg = iomsg) param%tp_damping_plane_steps
               case("YARKOVSKY_RHO_CP")
                  read(param_value, *, err = 667, iomsg = iomsg) param%yarkovsky_rho_cp
               case("YARKOVSKY_NLAYER")
                  read(param_value, *, err = 667, iomsg = iomsg) param%yarkovsky_nlayer
               case("YARKOVSKY_SCHACH")
                  call swiftest_io_toupper(param_value)
                  call set_flag(param%lyarkovsky_schach)
                  if (lbad_flag) go to 667
               case ("INTERACTION_LOOPS")
                  call swiftest_io_toupper(param_value)
                  param%interaction_loops = param_value
               case ("ENCOUNTER_CHECK_PLPL")
                  call swiftest_io_toupper(param_value)
                  param%encounter_check_plpl = param_value
               case ("ENCOUNTER_CHECK_PLTP")
                  call swiftest_io_toupper(param_value)
                  param%encounter_check_pltp = param_value
               case ("ENCOUNTER_CHECK")
                  call swiftest_io_toupper(param_value)
                  param%encounter_check_plpl = param_value
                  param%encounter_check_pltp = param_value
               case ("FIRSTKICK")
                  call swiftest_io_toupper(param_value)
                  call set_flag(param%lfirstkick)
                  if (lbad_flag) go to 667
               case ("FIRSTENERGY")
                  call swiftest_io_toupper(param_value)
                  call set_flag(param%lfirstenergy)
                  if (lbad_flag) go to 667
               case("EORBIT_ORIG")
                  read(param_value, *, err = 667, iomsg = iomsg) param%E_orbit_orig
               case("GMTOT_ORIG")
                  read(param_value, *, err = 667, iomsg = iomsg) param%GMtot_orig
               case("LTOT_ORIG")
                  read(param_value, *, err = 667, iomsg = iomsg) param%L_total_orig(1)
                  do i = 2, NDIM
                     ifirst = ilast + 2
                     param_value = swiftest_io_get_token(line, ifirst, ilast, iostat)
                     read(param_value, *, err = 667, iomsg = iomsg) param%L_total_orig(i)
                  end do
               case("LORBIT_ORIG")
                  read(param_value, *, err = 667, iomsg = iomsg) param%L_orbit_orig(1)
                  do i = 2, NDIM
                     ifirst = ilast + 2
                     param_value = swiftest_io_get_token(line, ifirst, ilast, iostat)
                     read(param_value, *, err = 667, iomsg = iomsg) param%L_orbit_orig(i)
                  end do
               case("LROT_ORIG")
                  read(param_value, *, err = 667, iomsg = iomsg) param%L_rot_orig(1)
                  do i = 2, NDIM
                     ifirst = ilast + 2
                     param_value = swiftest_io_get_token(line, ifirst, ilast, iostat)
                     read(param_value, *, err = 667, iomsg = iomsg) param%L_rot_orig(i)
                  end do
               case("LESCAPE")
                  read(param_value, *, err = 667, iomsg = iomsg) param%L_escape(1)
                  do i = 2, NDIM
                     ifirst = ilast + 2
                     param_value = swiftest_io_get_token(line, ifirst, ilast, iostat)
                     read(param_value, *, err = 667, iomsg = iomsg) param%L_escape(i)
                  end do
               case("GMESCAPE")
                  read(param_value, *, err = 667, iomsg = iomsg) param%GMescape
               case("ECOLLISIONS")
                  read(param_value, *, err = 667, iomsg = iomsg) param%E_collisions
               case("EUNTRACKED")
                  read(param_value, *, err = 667, iomsg = iomsg) param%E_untracked
               case ("COLLISION_MODEL")
                  call swiftest_io_toupper(param_value)
                  read(param_value, *) param%collision_model
               case ("COLLISION_GEOMETRY")
                  call swiftest_io_toupper(param_value)
                  param%collision_geometry = trim(param_value)
               case ("SHAPE_GRAVITY_INNER")
                  read(param_value, *, err = 667, iomsg = iomsg) param%shape_gravity_inner
               case ("SHAPE_GRAVITY_OUTER")
                  read(param_value, *, err = 667, iomsg = iomsg) param%shape_gravity_outer
               case ("GMTINY")
                  read(param_value, *) param%GMTINY
               case ("INTEGRATOR")
                  ! Already resolved by swiftest_io_get_args or supplied by the caller.
                  cycle
               case ("COMPOSITION")
                  call swiftest_io_toupper(param_value)
                  param%composition = trim(adjustl(param_value))
               case ("IAS15_EPSILON")
                  read(param_value, *) param%ias15_epsilon
               case ("MIN_GMFRAG")
                  read(param_value, *) param%min_GMfrag
               case ("NFRAG_REDUCTION")
                  read(param_value, *) param%nfrag_reduction
               case ("COEFFICIENT_OF_RESTITUTION")
                  read(param_value, *) param%restitution
               case ("BOUNCE_MASS_RATIO")
                  read(param_value, *) param%bounce_mass_ratio
               case ("NFRAG_MAX")
                  read(param_value, *) param%nfrag_max
               case ("NFRAG_REF_GMASS")
                  read(param_value, *) param%nfrag_ref_GM
               case ("ENCOUNTER_SAVE")
                  call swiftest_io_toupper(param_value)
                  read(param_value, *) param%encounter_save
               case ("COARRAY")
                  call swiftest_io_toupper(param_value)
                  call set_flag(param%lcoarray)
                  if (lbad_flag) go to 667
               case("RING_FILE")
                  read(param_value, *) param%ring_file
               case("RINGMOONS")
                  call swiftest_io_toupper(param_value)
                  call set_flag(param%lringmoons)
                  if (lbad_flag) go to 667
               case("RINGMOONS_CONVERSIONS")
                  call swiftest_io_toupper(param_value)
                  call set_flag(param%lringmoons_conversions)
                  if (lbad_flag) go to 667
                  param%lringmoons_conversions_given = .true.
               case("RINGMOONS_NBINS")
                  read(param_value, *, err = 667, iomsg = iomsg) param%ringmoons_nbins
               case("RINGMOONS_R_INNER")
                  read(param_value, *, err = 667, iomsg = iomsg) param%ringmoons_r_inner
               case("RINGMOONS_R_OUTER")
                  read(param_value, *, err = 667, iomsg = iomsg) param%ringmoons_r_outer
               case("RINGMOONS_PARTICLE_RADIUS")
                  read(param_value, *, err = 667, iomsg = iomsg) param%ringmoons_particle_radius
               case("RINGMOONS_PARTICLE_DENSITY")
                  read(param_value, *, err = 667, iomsg = iomsg) param%ringmoons_particle_density
               case("RINGMOONS_ALBEDO")
                  read(param_value, *, err = 667, iomsg = iomsg) param%ringmoons_albedo
               case("RINGMOONS_EMISSIVITY")
                  read(param_value, *, err = 667, iomsg = iomsg) param%ringmoons_emissivity
               case("RINGMOONS_ROT_K")
                  read(param_value, *, err = 667, iomsg = iomsg) param%ringmoons_rot_k
               case("RINGMOONS_GAMMA")
                  read(param_value, *, err = 667, iomsg = iomsg) param%ringmoons_gamma
               case("EXT_PERT_DIR")
                  ! Assigned rather than read: list-directed input would stop at the first slash of a path
                  param%ext_pert_dir = trim(adjustl(param_value))
               case("EXT_PERT_INTEGRATOR")
                  call swiftest_io_toupper(param_value)
                  param%ext_pert_integrator = trim(adjustl(param_value))
               case("EXT_PERT_HOST_ID")
                  read(param_value, *) param%ext_pert_host_id
               case("EXT_PERT_NSUB")
                  read(param_value, *) param%ext_pert_nsub
               case("EXT_PERT_DIRECT")
                  ! A list of ids, as many as the line holds
                  if (allocated(param%ext_pert_direct)) deallocate(param%ext_pert_direct)
                  allocate(param%ext_pert_direct(0))
                  do
                     read(param_value, *, err = 667, iomsg = iomsg) i
                     param%ext_pert_direct = [param%ext_pert_direct, i]
                     ifirst = ilast + 2
                     param_value = swiftest_io_get_token(line, ifirst, ilast, iostat)
                     if (iostat /= 0) exit
                  end do
                  iostat = 0
               case("EXT_PERT_INTERP")
                  call swiftest_io_toupper(param_value)
                  param%ext_pert_interp = trim(adjustl(param_value))
               case("SEED")
                  read(param_value, *) nseeds_from_file
                  ! Because the number of seeds can vary between compilers/systems, we need to make sure we can handle cases in
                  ! which the input file has a different number of seeds than the current nbody_system. If the number of seeds in
                  ! the file is smaller than required, we will use them as a source to fill in the missing elements.
                  ! If the number of seeds in the file is larger than required, we will truncate the seed array.
                  if (nseeds_from_file > nseeds) then
                     nseeds = nseeds_from_file
                     deallocate(param%seed)
                     allocate(param%seed(nseeds))
                     do i = 1, nseeds
                        ifirst = ilast + 2
                        param_value = swiftest_io_get_token(line, ifirst, ilast, iostat)
                        read(param_value, *) param%seed(i)
                     end do
                  else ! Seed array in file is too small
                     do i = 1, nseeds_from_file
                        ifirst = ilast + 2
                        param_value = swiftest_io_get_token(line, ifirst, ilast, iostat)
                        read(param_value, *) param%seed(i)
                     end do
                     param%seed(nseeds_from_file+1:nseeds) = [(param%seed(1) - param%seed(nseeds_from_file) + i, &
                                                               i=nseeds_from_file+1, nseeds)]
                  end if
                  seed_set = .true.
               case ("RESTART")
                  call set_flag(param%lrestart)
                  if (lbad_flag) go to 667
               case ("YORP")
                  call set_flag(param%lyorp)
                  if (lbad_flag) go to 667
               case ("BYORP_FILE")
                  param%byorp_file = param_value
               case ("YORP_FILE")
                  param%yorp_file = param_value
               ! Accept obsolete settings in existing parameter and restart files.
               case ("NPLMAX", "NTPMAX", "SPIN_PRECESSION")
               case default
                  if (swiftest_extension_owns_param(param_name)) then
                     ! Kept for the extension that reads it (see ext_param_name), and written back out
                     if (.not. allocated(param%ext_param_name)) allocate(param%ext_param_name(0), param%ext_param_value(0))
                     ! Padded through a fixed-length variable: gfortran's -fcheck=bounds wrongly rejects an array
                     ! constructor with a type-spec whose items are shorter than it
                     ext_entry = param_name
                     param%ext_param_name = [param%ext_param_name, ext_entry]
                     ext_entry = param_value
                     param%ext_param_value = [param%ext_param_value, ext_entry]
                  else if (lyaml) then
                     ! A YAML file's core sections hold only the keys of the parameter schema
                     if (yaml_core(iyaml)) then
                        iomsg = "Unknown parameter " // param_name // " in " // trim(param%param_file_name)
                        iostat = -1
                        go to 667
                     end if
                     write(*,*) "Ignoring unknown parameter -> ", param_name
                  else
                     write(*,*) "Ignoring unknown parameter -> ", param_name
                  end if
               end select
            end if
         end do
         1 continue
         if (.not. lyaml) close(unit)
         iostat = 0

         ! Do basic sanity checks on the input values
         if ((.not. tstop_set) .or. (.not. dt_set)) then
            write(iomsg, *) 'Valid simulation time not set: give TSTOP and DT'
            iostat = -1
            return
         end if
         ! A table of BYORP coefficients switches BYORP on, unless the file says that it is off
         if (byorp_set .and. .not. param%lbyorp) param%byorp_file = ""
         ! With radiation off, all its effects are, whatever their own switches say
         if (.not. param%lradiation_enabled) then
            param%lradiation = .false.
            param%lyarkovsky = .false.
            param%lyorp = .false.
            param%lbyorp = .false.
            param%byorp_file = ""
            param%lfacet_radiation_request = .false.
         end if
         if (.not. tstart_set) param%tstart = param%t0 ! A new run starts at T0
         param%tgrid = param%t0 ! Steps from T0, unless a restart moves the grid
         if (.not. ieee_is_finite(param%dt) .or. (param%dt == 0.0_DP)) then
            write(iomsg, *) 'Invalid timestep: '
            iostat = -1
            return
         end if
         ! A negative DT integrates backward in time, from T0 down to TSTOP
         if ((param%tstop - param%t0) * param%dt < 0.0_DP) then
            write(iomsg, *) 'Invalid TSTOP: it must lie on the side of T0 that the sign of DT runs toward'
            iostat = -1
            return
         end if
         if (param%inplfile == "") then
            write(iomsg, *) 'No valid massive body file in input file'
            iostat = -1
            return
         end if
         if ((param%in_type /= "ASCII") .and. (.not. swiftest_arrow_is_arrow_type(param%in_type))) then
            if (param%in_type == "NETCDF_FLOAT" .or. param%in_type == "NETCDF_DOUBLE") then
               write(iomsg, *) 'NetCDF4 input has been retired in Swiftest; run swiftest-migrate to convert legacy .nc runs ' &
                               // 'to ARROW.'
            else
               write(iomsg, *) 'Invalid input file type:', trim(adjustl(param%in_type))
            end if
            iostat = -1
            return
         end if
         if (param%istep_out <= 0) then
            write(iomsg, *) 'Invalid ISTEP_OUT. Must be a positive integer'
            iostat = -1
            return
         end if
         if (param%nstep_out <= 0) then
            param%nstep_out = int((param%tstop - param%t0) / (param%istep_out * param%dt))
            param%fstep_out = 1.0_DP ! Linear output time
            param%ltstretch = .false.
         else
            param%fstep_out = 1._DP
            tratio = (param%TSTOP - param%T0) / (param%istep_out * param%dt)
            if (int(tratio) == param%nstep_out) then
               param%ltstretch = .false.
            else
               param%ltstretch = .true.
               y = time_stretcher(param%fstep_out)
               call solve_roots(time_stretcher, param%fstep_out)
            end if
         end if
         if (.not. (param%dump_interval >= 0.0_DP)) then
            write(iomsg, *) 'Invalid DUMP_INTERVAL. Must be a number of seconds >= 0.'
            iostat = -1
            return
         end if
         if ((param%istep_out > 0) .and. (param%outfile == "")) then
            write(iomsg, *) 'Invalid outfile'
            iostat = -1
            return
         end if
         param%lrestart = param%lrestart .or. (param%out_stat == "APPEND") .or. param%lforce_restart
         if (param%lrestart) then
            ! A restart reads the run's own output, from the frame at TSTART, or from the last frame if TSTART is not after
            ! T0. The run state of that frame (FIRSTKICK, FIRSTENERGY, the random number generator) is read with it.
            param%out_stat = "APPEND"
            param%nc_in = param%outfile
            param%in_type = "ARROW"
            param%in_form = merge("EL", "XV", param%out_form == "EL")
            if (param%lringmoons) param%ring_file = param%outfile
            ! TSTART at T0 (or on the far side of T0 from TSTOP) means the last frame
            if ((param%tstart - param%t0) * param%dt <= 0.0_DP) then
               call swiftest_arrow_last_frame_time(param%outfile, tlast, lfound_last)
               if (.not. lfound_last) then
                  write(iomsg, *) 'RESTART: there is no output in ' // trim(adjustl(param%outfile)) // ' to restart from'
                  iostat = -1
                  return
               end if
               param%tstart = tlast
            end if
         end if
         if (param%outfile /= "") then
            if (.not. swiftest_arrow_is_arrow_type(param%out_type)) then
               if (param%out_type == "NETCDF_FLOAT" .or. param%out_type == "NETCDF_DOUBLE") then
                  write(iomsg, *) 'NetCDF4 output has been retired in Swiftest; use OUT_TYPE = ARROW, ARROW_DOUBLE, or ARROW_FLOAT.'
               else
                  write(iomsg, *) 'Invalid out_type: ', trim(adjustl(param%out_type))
               end if
               iostat = -1
               return
            end if
            if ((param%out_form /= "EL") .and. (param%out_form /= "XV") .and. (param%out_form /= "XVEL")) then
               write(iomsg, *) 'Invalid out_form: ', trim(adjustl(param%out_form))
               iostat = -1
               return
            end if
            if ((param%out_stat /= "NEW") .and. (param%out_stat /= "REPLACE") .and. (param%out_stat /= "APPEND")  &
            .and. (param%out_stat /= "UNKNOWN")) then
               write(iomsg, *) 'Invalid out_stat: ', trim(adjustl(param%out_stat))
               iostat = -1
               return
            end if
         end if
         if (param%qmin > 0.0_DP) then
            if ((param%qmin_coord /= "HELIO") .and. (param%qmin_coord /= "BARY")) then
               write(iomsg, *) 'Invalid qmin_coord: ', trim(adjustl(param%qmin_coord))
               iostat = -1
               return
            end if
            ! A bound of CHK_QMIN_RANGE that is not positive is not set: the range is open on that side
            if ((param%qmin_alo > 0.0_DP) .and. (param%qmin_ahi > 0.0_DP) .and. (param%qmin_ahi < param%qmin_alo)) then
               write(iomsg, *) 'Invalid CHK_QMIN_RANGE: the upper bound is below the lower one'
               iostat = -1
               return
            end if
         end if
         if (param%ltides .and. .not. param%lrotation) then
            write(iomsg, *) 'Tides require rotation to be turned on'
            iostat = -1
            return
         end if
         if (len_trim(param%byorp_file) > 0) param%lbyorp = .true.
         ! FACET_RADIATION asks for photon forces on the meshes wherever they apply, as the Python frontend reads it: only on
         ! rigid rotation, and never alongside the prescribed YORP and BYORP it replaces. Whether any body has a mesh and
         ! any body shines is known once the bodies are read (swiftest_facet_radiation_resolve).
         param%lfacet_radiation = param%lfacet_radiation_request .and. param%lrigid_rotation &
                                  .and. .not. (param%lbyorp .or. param%lyorp)
         if (param%lbyorp .and. .not. param%lrigid_rotation) then
            iomsg = 'BYORP requires RIGID_ROTATION'
            iostat = -1
            return
         end if
         if (param%lrigid_rotation .and. .not. param%lrotation) then
            write(iomsg, *) 'Rigid-body rotation requires rotation to be turned on'
            iostat = -1
            return
         end if
         ! The seeds of the ring migrate through Swiftest's tides, so Ringmoons needs them
         if (param%lringmoons .and. .not. param%ltides) then
            write(iomsg, *) 'Ringmoons requires tides to be turned on'
            iostat = -1
            return
         end if

         if (param%tide_model /= "CONSTANT_TIME_LAG" .and. param%tide_model /= "CONSTANT_Q") then
            iomsg = "TIDE_MODEL must be CONSTANT_TIME_LAG or CONSTANT_Q"
            iostat = -1
            return
         end if
         param%itide_model = merge(TIDE_MODEL_CONSTANT_Q, TIDE_MODEL_CONSTANT_TIME_LAG, param%tide_model == "CONSTANT_Q")
         param%lqmin_bary = (param%qmin_coord == "BARY")
         param%lext_pert = len_trim(param%ext_pert_dir) > 0
         param%lext_pert_linear = (param%ext_pert_interp == "LINEAR")
         if (param%ltides .and. param%tide_model == "CONSTANT_Q") then
            if (.not. param%lclose) then
               iomsg = "The CONSTANT_Q tidal model requires CHK_CLOSE"
               iostat = -1
               return
            end if
         end if

         if (param%yarkovsky_model /= "VOKROUHLICKY" .and. param%yarkovsky_model /= "VERAS") then
            write(iomsg, *) 'YARKOVSKY_MODEL must be VOKROUHLICKY or VERAS'
            iostat = -1
            return
         end if
         param%iyarkovsky_model = merge(YARKOVSKY_MODEL_VERAS, YARKOVSKY_MODEL_VOKROUHLICKY, param%yarkovsky_model == "VERAS")
         if (.not. (param%yarkovsky_rho_cp > 0.0_DP .and. param%yarkovsky_rho_cp <= huge(1.0_DP))) then
            write(iomsg, *) 'YARKOVSKY_RHO_CP must be finite and positive'
            iostat = -1
            return
         end if
         if (param%yarkovsky_nlayer < 2) then
            write(iomsg, *) 'YARKOVSKY_NLAYER must be at least 2'
            iostat = -1
            return
         end if
         if (.not. (param%radiation_shadow_rmin >= 0.0_DP .and. param%radiation_shadow_rmin <= huge(1.0_DP))) then
            write(iomsg, *) 'RADIATION_SHADOW_MIN_RADIUS must be finite and not negative'
            iostat = -1
            return
         end if
         if (.not. (param%tp_damping_tau_e >= 0.0_DP .and. param%tp_damping_tau_e <= huge(1.0_DP) .and. &
                    param%tp_damping_tau_i >= 0.0_DP .and. param%tp_damping_tau_i <= huge(1.0_DP))) then
            write(iomsg, *) 'TP_DAMPING_TAU_E and TP_DAMPING_TAU_I must be finite and not negative'
            iostat = -1
            return
         end if
         if (param%tp_damping_nbin < 1 .or. param%tp_damping_plane_steps < 1) then
            write(iomsg, *) 'TP_DAMPING_NBIN and TP_DAMPING_PLANE_STEPS must be at least 1'
            iostat = -1
            return
         end if
         if (.not. (param%tp_damping_rmin >= 0.0_DP .and. param%tp_damping_rmax >= 0.0_DP .and. &
                    param%tp_damping_rmax <= huge(1.0_DP))) then
            write(iomsg, *) 'TP_DAMPING_RMIN and TP_DAMPING_RMAX must be finite and not negative'
            iostat = -1
            return
         end if
         if ((param%tp_damping_rmax > 0.0_DP) .and. (param%tp_damping_rmax <= param%tp_damping_rmin)) then
            write(iomsg, *) 'TP_DAMPING_RMAX must be larger than TP_DAMPING_RMIN'
            iostat = -1
            return
         end if
         if ((param%tp_damping_nbin > 1) .and. (param%tp_damping_rmax == 0.0_DP)) then
            write(iomsg, *) 'TP_DAMPING_NBIN above 1 needs TP_DAMPING_RMAX'
            iostat = -1
            return
         end if
         param%ltp_damping = (param%tp_damping_tau_e > 0.0_DP) .or. (param%tp_damping_tau_i > 0.0_DP)
         param%lthermal_pl = param%lyarkovsky .or. param%lradiation .or. param%lfacet_radiation
         if (param%lyorp .and. .not. param%lrotation) then
            iomsg = 'YORP requires ROTATION'
            iostat = -1
            return
         end if
         if (param%lyorp .and. (.not. param%lclose .or. len_trim(param%yorp_file) == 0)) then
            iomsg = 'YORP requires CHK_CLOSE and YORP_FILE'
            iostat = -1
            return
         end if
         if (param%integrator == INT_TU4) then
            if (len_trim(param%composition) == 0) param%composition = "PEFRL"
            select case (param%composition)
            case ("PEFRL", "FOREST_RUTH")
               ! Both T+U compositions share full physics support.
            case default
               iomsg = "Unknown TU COMPOSITION. Choose PEFRL or FOREST_RUTH"
               iostat = -1
               return
            end select
         else if (len_trim(param%composition) > 0) then
            iomsg = "COMPOSITION requires the TU integrator"
            iostat = -1
            return
         end if
         if (param%ias15_epsilon < 0.0_DP) then
            iomsg = 'IAS15_EPSILON must not be negative'
            iostat = -1
            return
         end if
         if (len_trim(param%ext_pert_dir) > 0) then
            if (param%ext_pert_nsub < 1) then
               iomsg = 'EXT_PERT_NSUB must be at least 1'
               iostat = -1
               return
            end if
            if (param%ext_pert_host_id < 0) then
               iomsg = 'EXT_PERT_HOST_ID must give the id of this system in the external perturber simulation'
               iostat = -1
               return
            end if
            if ((param%ext_pert_interp /= "HERMITE") .and. (param%ext_pert_interp /= "LINEAR")) then
               iomsg = 'EXT_PERT_INTERP must be HERMITE or LINEAR'
               iostat = -1
               return
            end if
         end if
         if (param%lyarkovsky .and. .not. param%lrotation) then
            write(iomsg, *) 'Yarkovsky forces require rotation to be turned on'
            iostat = -1
            return
         end if

         if (param%lyarkovsky_schach .and. .not. param%lrotation) then
            write(iomsg, *) 'Yarkovsky-Schach forces require rotation to be turned on'
            iostat = -1
            return
         end if

         if ((param%MU2KG < 0.0_DP) .or. (param%TU2S < 0.0_DP) .or. (param%DU2M < 0.0_DP)) then
            write(iomsg, *) 'Invalid unit conversion factor'
            iostat = -1
            return
         end if

         ! Calculate the G for the nbody_system units
         param%GU = real(GC / (param%DU2M**3 / (param%MU2KG * param%TU2S**2)), DP)

         if ((param%encounter_save /= "NONE")       .and. &
               (param%encounter_save /= "TRAJECTORY") .and. &
               (param%encounter_save /= "CLOSEST")    .and. &
               (param%encounter_save /= "BOTH")) then
            write(iomsg, *) 'Invalid encounter_save parameter: ', trim(adjustl(param%out_type))
            write(iomsg, *) 'Valid options are NONE, TRAJECTORY, CLOSEST, or BOTH'
            iostat = -1
            return
         end if

         param%lenc_save_trajectory = (param%encounter_save == "TRAJECTORY") .or. (param%encounter_save == "BOTH")
         param%lenc_save_closest = (param%encounter_save == "CLOSEST") .or. (param%encounter_save == "BOTH")

         if (param%integrator == INT_IAS15) then
            if (param%lenc_save_trajectory .or. param%lenc_save_closest) then
               write(iomsg, *) 'ENCOUNTER_SAVE is not available with IAS15'
               iostat = -1
               return
            end if
            ! Collisions exchange orbital and spin angular momentum
            if (param%lclose .and. (.not. param%lrotation)) then
               write(iomsg, *) 'IAS15 requires ROTATION to be enabled when CHK_CLOSE is (collisions need the spins)'
               iostat = -1
               return
            end if
         end if

         if ((param%integrator == INT_RMVS) .or. (param%integrator == INT_SYMBA)) then
            if (.not.param%lclose) then
               write(iomsg, *) 'This integrator requires CHK_CLOSE to be enabled.'
               iostat = -1
               return
            end if
         end if

         param%lmtiny_pl = (param%integrator == INT_SYMBA)

         if (param%lcoarray) then
#ifdef COARRAY
            if (num_images() == 1) then
               write(iomsg, *) "Only one Coarray image detected. Coarrays will not be used."
               param%lcoarray = .false.
            end if

            select case(param%integrator)
            case(INT_WHM, INT_RMVS, INT_HELIO, INT_SYMBA)
            case default
               write(iomsg, *) "Coarray-based parallelization of test particles are not compatible with this integrator. " &
                              // "This parameter will be ignored."
               param%lcoarray = .false.
            end select

            if (param%lcoarray .and. (param%integrator == INT_SYMBA)) then
               if (lclose_plpl_set .and. param%lclose_plpl) then
                  write(iomsg, *) 'SyMBA with COARRAY requires CHK_PLPL to be disabled (F)'
                  iostat = -1
                  go to 668
               end if
               param%lclose_plpl = .false.
            end if
#else
            write(iomsg, *) "Coarray capability not detected. Swiftest must be compiled with Coarrays enabled. to use this feature."
            param%lcoarray = .false.
#endif
         end if

         if (param%integrator == INT_SYMBA .and. (.not. param%lclose_plpl)) then
            param%collision_model = "MERGE"
         end if

         if (param%lmtiny_pl .and. param%GMTINY < 0.0_DP) then
            write(iomsg, *) "GMTINY invalid or not set: ", param%GMTINY
            iostat = -1
            return
         end if

         if ((param%collision_model /= "MERGE")       .and. &
               (param%collision_model /= "BOUNCE")    .and. &
               (param%collision_model /= "FRAGGLE")) then
            write(iomsg, *) 'Invalid collision_model parameter: ', trim(adjustl(param%out_type))
            write(iomsg, *) 'Valid options are MERGE, BOUNCE, or FRAGGLE'
            iostat = -1
            return
         end if

         select case (trim(param%collision_geometry))
         case ("SPHERE")
            param%icollision_geometry = COLLISION_GEOMETRY_SPHERE
         case ("ELLIPSOID")
            param%icollision_geometry = COLLISION_GEOMETRY_ELLIPSOID
         case ("SHAPE")
            param%icollision_geometry = COLLISION_GEOMETRY_SHAPE
         case default
            iomsg = "COLLISION_GEOMETRY must be SPHERE, ELLIPSOID or SHAPE, not " // trim(param%collision_geometry)
            iostat = -1
            return
         end select

         select case (trim(param%facet_self_interaction))
         case ("NONE")
            param%ifacet_self = FACET_SELF_NONE
         case ("SHADOW")
            param%ifacet_self = FACET_SELF_SHADOW
         case ("RECAPTURE")
            param%ifacet_self = FACET_SELF_RECAPTURE
         case ("HEATING")
            param%ifacet_self = FACET_SELF_HEATING
         case default
            iomsg = "FACET_SELF_INTERACTION must be NONE, SHADOW, RECAPTURE or HEATING, not " // &
                    trim(param%facet_self_interaction)
            iostat = -1
            return
         end select
         if (param%facet_view_rays < 1) then
            iomsg = "FACET_VIEW_RAYS must be at least 1"
            iostat = -1
            return
         end if

         ! The spherical harmonics hold only outside the shape (its Brillouin sphere), and the blend needs a shell
         if ((param%shape_gravity_inner <= 1.0_DP) .or. (param%shape_gravity_outer <= param%shape_gravity_inner)) then
            write(iomsg, '(A,G0,A,G0)') "SHAPE_GRAVITY_INNER must be above 1 and SHAPE_GRAVITY_OUTER above it, not ", &
                                        param%shape_gravity_inner, " and ", param%shape_gravity_outer
            iostat = -1
            return
         end if

         if (seed_set) then
            call random_seed(put = param%seed)
         else
            call random_seed(get = param%seed)
         end if
         if ((param%restitution < 0.0_DP) .or. (param%restitution > 1.0_DP)) then
            write(iomsg, *) "COEFFICIENT_OF_RESTITUTION must be between 0 and 1"
            iostat = -1
            return
         end if
         if ((param%bounce_mass_ratio < 0.0_DP) .or. (param%bounce_mass_ratio > 1.0_DP)) then
            write(iomsg, *) "BOUNCE_MASS_RATIO must be between 0 and 1"
            iostat = -1
            return
         end if
         if (param%nfrag_max < 1) then
            write(iomsg, *) "NFRAG_MAX must be at least 1"
            iostat = -1
            return
         end if
         if (param%nfrag_ref_GM < 0.0_DP) then
            write(iomsg, *) "NFRAG_REF_GMASS must not be negative"
            iostat = -1
            return
         end if
         if (param%collision_model == "FRAGGLE" ) then
            if (param%min_GMfrag < 0.0_DP) param%min_GMfrag = param%GMTINY
            if (param%nfrag_reduction < 1.0_DP) then
               write(iomsg, *) "Warning: NFRAG_REDUCTION value invalid. Setting to 1.0"
               param%nfrag_reduction = 1.0_DP
            end if
         end if

         ! Ringmoons is an add-on to an integrator that resolves collisions between massive bodies: SyMBA (or an
         ! extension's integrator built on it), or IAS15 when it checks for collisions
         if (param%lringmoons) then
            if (.not. ((param%integrator == INT_SYMBA) .or. ((param%integrator == INT_IAS15) .and. param%lclose))) then
               write(iomsg, *) 'RINGMOONS requires SyMBA, or IAS15 with CHK_CLOSE'
               iostat = -1
               return
            end if
            if ((param%integrator == INT_SYMBA) .and. (.not. param%lclose_plpl)) then
               write(iomsg, *) 'RINGMOONS requires CHK_PLPL to be enabled'
               iostat = -1
               go to 668
            end if
         end if

         ! Seeds can only become SyMBA bodies when min_GMfrag is positive. Without the RINGMOONS_CONVERSIONS keyword,
         ! conversions are on whenever they can be. Asked for without a positive
         ! min_GMfrag, they add nothing, so the run continues without them.
         if (param%lringmoons) then
            if (.not. param%lringmoons_conversions_given) then
               param%lringmoons_conversions = (param%min_GMfrag > 0.0_DP)
            else if (param%lringmoons_conversions .and. (param%min_GMfrag <= 0.0_DP)) then
               write(*,*) "Warning: MIN_GMFRAG <= 0, so seeds cannot become SyMBA bodies. Turning " // &
                          "RINGMOONS_CONVERSIONS off."
               param%lringmoons_conversions = .false.
            end if
         else
            param%lringmoons_conversions = .false.
         end if

         ! The Stefan-Boltzmann constant and inv_c2 in system units (the luminosities are those of the bodies)
         if (param%lthermal_pl) then
            param%sigma_sys = real(SIGMA / param%MU2KG * param%TU2S**3, DP) ! system units / K^4
            param%inv_c2 = real(einsteinC * param%TU2S / param%DU2M, DP)
            param%inv_c2 = (param%inv_c2)**(-2)
            param%yark_radius_threshold_sys = real(YARK_RADIUS_THRESHOLD / param%DU2M, DP)
            param%yark_rho_cp_sys = real(param%yarkovsky_rho_cp * param%DU2M * param%TU2S**2 / param%MU2KG, DP)
         end if

         ! The Stefan-Boltzmann constant and inv_c2 in system units (the luminosities are those of the bodies)
         if (param%lradiation .or. param%lyarkovsky_schach) then
            param%sigma_sys = real(SIGMA / param%MU2KG * param%TU2S**3, DP) ! system units / K^4
            param%inv_c2 = real(einsteinC * param%TU2S / param%DU2M, DP)
            param%inv_c2 = (param%inv_c2)**(-2)
            ! param%lgr = .true. ! placeholder for if GR is needed by future radiation or Yarkovsky models that we implement
         end if

         ! Determine if the GR flag is set correctly for this integrator
         ! The integrators that split off the Kepler motion carry pseudovelocities with GR (Saha & Tremaine 1994); T+U
         ! and IAS15 carry true velocities and apply the velocity-dependent acceleration of Quinn et al. (1991)
         select case(param%integrator)
         case(INT_WHM, INT_RMVS, INT_HELIO, INT_SYMBA)
            param%lgr_pseudovel = param%lgr
         case(INT_TU4, INT_IAS15)
            param%lgr_pseudovel = .false.
         case default
            if (param%lgr) write(iomsg, *) 'GR is not yet implemented for this integrator. This parameter will be ignored.'
            param%lgr = .false.
            param%lgr_pseudovel = .false.
         end select

         if (param%lgr) then
            ! Calculate the inverse speed of light in the nbody_system units
            param%inv_c2 = real(einsteinC * param%TU2S / param%DU2M, DP)
            param%inv_c2 = (param%inv_c2)**(-2)
         end if

         select case(trim(adjustl(param%interaction_loops)))
         case("TRIANGULAR")
            param%lflatten_interactions = .false.
         case("FLAT")
            param%lflatten_interactions = .true.
         case default
            write(*,*) "Unknown value for parameter INTERACTION_LOOPS: -> ", trim(adjustl(param%interaction_loops))
            write(*,*) "Must be one of the following: TRIANGULAR or FLAT"
            write(*,*) "Using default value of TRIANGULAR"
            param%interaction_loops = "TRIANGULAR"
            param%lflatten_interactions = .false.
         end select

         select case(trim(adjustl(param%encounter_check_plpl)))
         case("TRIANGULAR")
            param%lencounter_sas_plpl = .false.
         case("SORTSWEEP")
            param%lencounter_sas_plpl = .true.
         case default
            write(*,*) "Unknown value for parameter ENCOUNTER_CHECK_PLPL: -> ", trim(adjustl(param%encounter_check_plpl))
            write(*,*) "Must be one of the following: TRIANGULAR or SORTSWEEP"
            write(*,*) "Using default value of SORTSWEEP"
            param%encounter_check_plpl = "SORTSWEEP"
            param%lencounter_sas_plpl = .true.
         end select

         select case(trim(adjustl(param%encounter_check_pltp)))
         case("TRIANGULAR")
            param%lencounter_sas_pltp = .false.
         case("SORTSWEEP")
            param%lencounter_sas_pltp = .true.
         case default
            write(*,*) "Unknown value for parameter ENCOUNTER_CHECK_PLTP: -> ", trim(adjustl(param%encounter_check_pltp))
            write(*,*) "Must be one of the following: TRIANGULAR or SORTSWEEP"
            write(*,*) "Using default value of SORTSWEEP"
            param%encounter_check_pltp = "SORTSWEEP"
            param%lencounter_sas_pltp = .true.
         end select

         if ((param%integrator == INT_SYMBA) .and. param%lclose_plpl) then
            if (.not.param%lenergy) then
               write(iomsg, *) 'This integrator requires ENERGY to be enabled.'
               iostat = -1
               go to 668
            end if
            if (.not.param%lrotation) then
               write(iomsg, *) 'This integrator requires ROTATION to be enabled.'
               iostat = -1
               go to 668
            end if
         end if

         iostat = 0
     668 continue
#ifdef COARRAY
      end if ! this_image() == 1
#endif
      end associate
#ifdef COARRAY
      call co_broadcast(iostat, 1)
#endif
      if (iostat /= 0) return
      select type(self)
      type is (swiftest_parameters)
#ifdef COARRAY
         call coclone(self)
#endif
         call self%set_display(self%display_style)

         if (.not.self%lrestart) then
#ifdef COARRAY
            if (this_image() == 1 .or. self%log_output) then
#endif
               ! The log records the parameter file, with only the settings that take part in the run. Only the first
               ! image of a coarray run reads the file.
               if (allocated(log_paths)) call swiftest_io_log_param(self, log_paths, log_values)
               if (self%log_output) flush(self%display_unit)
#ifdef COARRAY
            end if !(this_image() == 1)
            write(COLLISION_LOG_OUT, '("collision_coimage",I0.4,".log")') this_image()
#endif
            ! A minimal log of collision outcomes is stored in the following log file
            ! More complete data on collisions is stored in the NetCDF output files
            call swiftest_io_log_start(self, COLLISION_LOG_OUT, "Collision logfile")
         end if
         ! Print the contents of the parameter file to standard output
      end select

      return
      667 continue
      ! An err= branch does not set iostat, so a missing or unreadable file must be flagged here, or the caller would go on
      ! with the default parameters
      iostat = -1
      write(*,'(a)') "Error reading param file: " // trim(adjustl(iomsg))

      contains
         subroutine set_flag(flag)
            !! Set a logical parameter from its value, either way: YES, Y, T, TRUE or .TRUE. sets it, and NO, N, F, FALSE or
            !! .FALSE. clears it (in any case). Any other value is an error.
            implicit none
            logical, intent(inout) :: flag !! The parameter to set
            character(len=:), allocatable :: value

            value = trim(adjustl(param_value))
            call swiftest_io_toupper(value)
            select case (value)
            case ("YES", "Y", "T", "TRUE", ".TRUE.")
               flag = .true.
            case ("NO", "N", "F", "FALSE", ".FALSE.")
               flag = .false.
            case default
               write(iomsg, *) trim(param_name) // " must be YES or NO, not " // trim(param_value)
               iostat = -1
               lbad_flag = .true.
            end select
            return
         end subroutine set_flag

         function time_stretcher(fstep_out) result(ans)
            !! author: David A. Minton
            !!
            !! Equation for the time stretchinf function. Solving the roots of this equation gives the time stretching factor for
            !! non-linear file output cadence.
            implicit none
            ! Arguments
            real(DP), intent(in) :: fstep_out !! Trial time stretching factor
            ! Result
            real(DP)             :: ans !! Residual of the time stretching equation (zero at the root)

            if (abs(fstep_out-1.0_DP) < epsilon(1.0_DP)) then
               ans = self%nstep_out - tratio
            else
               ans = (1.0_DP - fstep_out**(self%nstep_out))/ (1.0_DP - fstep_out) - tratio
            end if

            return
         end function time_stretcher

   end subroutine swiftest_io_param_reader


   module subroutine swiftest_io_log_param(param, paths, values)
      !! author: David A. Minton
      !!
      !! Record the parameter file at the top of the run's log, as nested YAML, with only the settings that take part in the
      !! run. A switch that is off is shown as false, without the settings that go with it; settings that the integrator
      !! does not use are left out.
      implicit none
      ! Arguments
      class(swiftest_parameters), intent(in) :: param     !! Current run configuration parameters
      character(len=*),           intent(in) :: paths(:)  !! The path of each setting of the file
      character(len=*),           intent(in) :: values(:) !! Its value as YAML
      ! Internals
      logical, allocatable :: lkeep(:)
      character(len=STRMAX), allocatable :: all_paths(:), all_values(:)
      character(len=STRMAX) :: padded
      logical :: lsymba, lcollide, lfraggle, lvok, lrad
      integer(I4B) :: i

      ! SyMBA splits the massive bodies at GMTINY
      lsymba = param%lmtiny_pl
      ! The integrators that resolve collisions with the collision models: the others merge every collision
      lcollide = param%lclose .and. ((lsymba .and. param%lclose_plpl) .or. (param%integrator == INT_IAS15))
      lfraggle = lcollide .and. (param%collision_model == "FRAGGLE")
      lvok = param%lyarkovsky .and. (param%yarkovsky_model == "VOKROUHLICKY")

      allocate(all_paths, source=paths)
      allocate(all_values, source=values)
      lrad = param%lradiation_enabled
      if ((.not. any(paths == "physics.radiation.enabled")) .and. any(index(paths, "physics.radiation.") == 1)) then
         ! The master switch, for a file that only has those of the effects
         lrad = param%lradiation .or. param%lyarkovsky .or. param%lyorp .or. param%lbyorp .or. param%lfacet_radiation
         padded = "physics.radiation.enabled"
         all_paths = [all_paths, padded]
         padded = "false"
         if (lrad) padded = "true"
         all_values = [all_values, padded]
      end if

      allocate(lkeep(size(all_paths)))
      do i = 1, size(all_paths)
         lkeep(i) = in_use(trim(all_paths(i)), trim(all_values(i)))
      end do
      write(param%display_unit, '(A)') "# Swiftest parameters in use, from " // trim(param%param_file_name)
      call param_yaml_write(param%display_unit, pack(all_paths, lkeep), pack(all_values, lkeep))
      write(param%display_unit, *)

      return

   contains

      logical function in_use(path, value)
         !! Whether a setting takes part in the run.
         implicit none
         character(len=*), intent(in) :: path  !! Its path
         character(len=*), intent(in) :: value !! Its value as YAML
         character(len=STRMAX) :: word
         integer(I4B) :: n

         word = value
         call swiftest_io_toupper(word)
         in_use = (len_trim(value) > 0) .and. (value /= '""') .and. (value /= "''") .and. (word /= "NULL") .and. (value /= "~")
         if (.not. in_use) return

         if (index(path, "physics.radiation.") == 1) in_use = lrad
         select case (path)
         case ("physics.radiation.enabled")
            in_use = .true.
         case ("checks.plpl")
            in_use = lsymba .and. param%lclose
         case ("time.dump_interval")
            in_use = param%dump_cadence < 0
         case ("checks.rmax")
            in_use = param%rmax >= 0.0_DP
         case ("checks.eject")
            in_use = param%rmaxu >= 0.0_DP
         case ("checks.qmin", "checks.qmin_coord", "checks.qmin_range")
            in_use = param%qmin >= 0.0_DP

         case ("physics.gmtiny")
            in_use = lsymba
         case ("physics.shape_gravity_inner")
            in_use = param%shape_gravity_inner /= 1.5_DP
         case ("physics.shape_gravity_outer")
            in_use = param%shape_gravity_outer /= 2.0_DP

         case ("physics.collisions.model")
            in_use = lcollide
         case ("physics.collisions.geometry")
            in_use = param%lclose .and. (lcollide .or. (param%collision_geometry /= "SPHERE"))
         case ("physics.collisions.coefficient_of_restitution")
            in_use = lfraggle .or. (lcollide .and. (param%collision_model == "BOUNCE"))
         case ("physics.collisions.bounce_mass_ratio")
            in_use = lfraggle
         case ("physics.collisions.fragments.min_gmass")
            ! Also the mass at which Ringmoons turns seeds into bodies
            in_use = lfraggle .or. param%lringmoons_conversions
         case ("physics.collisions.fragments.reduction", "physics.collisions.fragments.max")
            in_use = lfraggle
         case ("physics.collisions.fragments.reference_gmass")
            in_use = lfraggle .and. (param%nfrag_ref_GM > 0.0_DP)
         case ("output.encounter_save")
            in_use = lcollide .or. (lsymba .and. param%lclose)

         case ("physics.rotation.rigid")
            in_use = param%lrotation
         case ("physics.tides.model", "physics.tides.pairs_file")
            in_use = param%ltides

         case ("physics.radiation.shadow_min_radius")
            in_use = (param%lradiation .or. param%lfacet_radiation .or. lvok) .and. (param%radiation_shadow_rmin > 0.0_DP)
         case ("physics.radiation.mesh_bodies.self_interaction", "physics.radiation.mesh_bodies.mutual_heating")
            in_use = param%lfacet_radiation
         case ("physics.radiation.mesh_bodies.view_rays")
            in_use = param%lfacet_radiation .and. any(param%facet_self_interaction == ["RECAPTURE", "HEATING  "])
         case ("physics.radiation.sphere_bodies.yarkovsky.model")
            in_use = param%lyarkovsky
         case ("physics.radiation.sphere_bodies.yarkovsky.rho_cp", &
               "physics.radiation.sphere_bodies.yarkovsky.nlayer")
            in_use = lvok
         case ("physics.radiation.sphere_bodies.yorp.file")
            in_use = param%lyorp
         case ("physics.radiation.sphere_bodies.byorp.file")
            in_use = param%lbyorp

         case ("physics.tp_damping.tau_e")
            in_use = param%tp_damping_tau_e > 0.0_DP
         case ("physics.tp_damping.tau_i")
            in_use = param%tp_damping_tau_i > 0.0_DP
         case ("physics.tp_damping.nbin", "physics.tp_damping.plane_steps")
            in_use = param%ltp_damping
         case ("physics.tp_damping.rmin", "physics.tp_damping.rmax")
            in_use = param%ltp_damping .and. (param%tp_damping_rmax > 0.0_DP)

         ! The close encounter searches of SyMBA, and of RMVS for test particles
         case ("algorithms.encounter_check")
            in_use = lsymba .or. (param%integrator == INT_RMVS)
         case ("algorithms.encounter_check_plpl")
            in_use = lsymba .and. param%lclose_plpl
         case ("algorithms.encounter_check_pltp")
            in_use = lsymba .or. (param%integrator == INT_RMVS)
         case ("algorithms.composition")
            in_use = param%integrator == INT_TU4
         case ("algorithms.ias15_epsilon")
            in_use = param%integrator == INT_IAS15

         case ("input.ring_file", "extensions.ringmoons.yarkovsky_schach")
            in_use = param%lringmoons
         case ("extensions.ringmoons.albedo", "extensions.ringmoons.emissivity", "extensions.ringmoons.rot_k", &
               "extensions.ringmoons.gamma")
            in_use = param%lringmoons .and. param%lyarkovsky_schach
         case ("random.seed")
            in_use = lfraggle .or. param%lringmoons .or. allocated(param%ext_param_name)

         ! Coarrays are for the test particles of WHM, RMVS and Helio, and of SyMBA without CHK_PLPL
         case ("algorithms.coarray")
            in_use = param%lcoarray .or. (param%integrator == INT_WHM) .or. (param%integrator == INT_RMVS) .or. &
                     (param%integrator == INT_HELIO) .or. (lsymba .and. .not. param%lclose_plpl)

         case default
            if (any([index(path, "run_state."), index(path, "retired."), index(path, "swifter.")] == 1)) then
               in_use = .false. ! Read, but not used
            else if (index(path, "extensions.") == 1) then
               ! An extension that is on, with its settings as they are
               n = index(path(12:) // ".", ".") + 10
               in_use = any((paths == path(1:n)) .and. (values /= "false"))
            end if
         end select
      end function in_use

   end subroutine swiftest_io_log_param


   module subroutine swiftest_io_param_writer(self, unit, iotype, v_list, iostat, iomsg)
      !! author: David A. Minton
      !!
      !! Dump every integration parameter to a file (param.resolved.in), in the classic form that a restart compares with
      !! its own. The run's log holds the parameter file itself (swiftest_io_log_param).
      !!
      !! Adapted from David E. Kaufmann's Swifter routine io_param_restart.f90
      !! Adapted from Martin Duncan's Swift routine io_param_restart.f
      implicit none
      ! Arguments
      class(swiftest_parameters), intent(in)     :: self       !! Collection of parameters
      integer, intent(in)                       :: unit       !! File unit number
      character(len=*), intent(in)              :: iotype     !! Dummy argument passed to the  input/output procedure contains the
                                                              !! text from the char-literal-constant, prefixed with DT.
                                                              !!    If you do not include a char-literal-constant, the iotype
                                                              !!    argument contains only DT.
      integer, intent(in)                       :: v_list(:)  !! Not used in this procedure
      integer, intent(out)                      :: iostat     !! IO status code
      character(len=*), intent(inout)           :: iomsg      !! Message to pass if iostat /= 0
      ! Internals
      integer(I4B)                   :: nseeds, i
      integer(I4B), dimension(:), allocatable :: seed_now

      associate(param => self)
         call io_param_writer_one("RESTART", param%lrestart, unit)
         call io_param_writer_one("T0", param%t0, unit)
         call io_param_writer_one("TSTART", param%tstart, unit)
         call io_param_writer_one("TSTOP", param%tstop, unit)
         call io_param_writer_one("DT", param%dt, unit)
         call io_param_writer_one("IN_TYPE", param%in_type, unit)
         if (param%in_type == "ASCII") then
            call io_param_writer_one("CB_IN", param%incbfile, unit)
            call io_param_writer_one("PL_IN", param%inplfile, unit)
            call io_param_writer_one("TP_IN", param%intpfile, unit)
         else
            call io_param_writer_one("NC_IN", param%nc_in, unit)
         end if

         call io_param_writer_one("IN_FORM", param%in_form, unit)
         if (param%dump_cadence >= 0) call io_param_writer_one("DUMP_CADENCE", param%dump_cadence, unit)
         call io_param_writer_one("DUMP_INTERVAL", param%dump_interval, unit)
         if (param%istep_out > 0) then
            call io_param_writer_one("ISTEP_OUT", param%istep_out, unit)
            call io_param_writer_one("BIN_OUT", param%outfile, unit)
            call io_param_writer_one("OUT_TYPE", param%out_type, unit)
            call io_param_writer_one("OUT_FORM", param%out_form, unit)
            call io_param_writer_one("OUT_STAT", "APPEND", unit)
         end if
         call io_param_writer_one("CHK_RMIN", param%rmin, unit)
         call io_param_writer_one("CHK_RMAX", param%rmax, unit)
         call io_param_writer_one("CHK_EJECT", param%rmaxu, unit)
         call io_param_writer_one("CHK_QMIN", param%qmin, unit)
         if (param%qmin >= 0.0_DP) then
            call io_param_writer_one("CHK_QMIN_COORD", param%qmin_coord, unit)
            call io_param_writer_one("CHK_QMIN_RANGE", [param%qmin_alo, param%qmin_ahi], unit)
         end if
         call io_param_writer_one("MU2KG", param%MU2KG, unit)
         call io_param_writer_one("TU2S", param%TU2S , unit)
         call io_param_writer_one("DU2M", param%DU2M, unit)
         if (len_trim(param%MU_name) > 0) call io_param_writer_one("MU_NAME", param%MU_name, unit)
         if (len_trim(param%DU_name) > 0) call io_param_writer_one("DU_NAME", param%DU_name, unit)
         if (len_trim(param%TU_name) > 0) call io_param_writer_one("TU_NAME", param%TU_name, unit)
         call io_param_writer_one("RHILL_PRESENT", param%lrhill_present, unit)
         call io_param_writer_one("EXTRA_FORCE", param%lextra_force, unit)
         call io_param_writer_one("CHK_CLOSE", param%lclose, unit)
         call io_param_writer_one("CHK_PLPL", param%lclose_plpl, unit)
         call io_param_writer_one("ENERGY", param%lenergy, unit)
         call io_param_writer_one("GR", param%lgr, unit)
         call io_param_writer_one("ROTATION", param%lrotation, unit)
         if (len_trim(param%byorp_file) > 0) call io_param_writer_one("BYORP_FILE", param%byorp_file, unit)
         call io_param_writer_one("BYORP", param%lbyorp, unit)
         call io_param_writer_one("RIGID_ROTATION", param%lrigid_rotation, unit)
         call io_param_writer_one("TIDES", param%ltides, unit)
         if (len_trim(param%tide_pairs_file) > 0) call io_param_writer_one("TIDE_PAIRS_FILE", param%tide_pairs_file, unit)
         call io_param_writer_one("TIDE_MODEL", param%tide_model, unit)
         call io_param_writer_one("FACET_RADIATION", param%lfacet_radiation_request, unit)
         call io_param_writer_one("FACET_SELF_INTERACTION", param%facet_self_interaction, unit)
         call io_param_writer_one("FACET_VIEW_RAYS", param%facet_view_rays, unit)
         call io_param_writer_one("FACET_MUTUAL_HEATING", param%lfacet_mutual_heating, unit)
         call io_param_writer_one("RADIATION", param%lradiation, unit)
         call io_param_writer_one("RADIATION_SHADOW_MIN_RADIUS", param%radiation_shadow_rmin, unit)
         if (param%ltp_damping) then
            call io_param_writer_one("TP_DAMPING_TAU_E", param%tp_damping_tau_e, unit)
            call io_param_writer_one("TP_DAMPING_TAU_I", param%tp_damping_tau_i, unit)
            call io_param_writer_one("TP_DAMPING_NBIN", param%tp_damping_nbin, unit)
            call io_param_writer_one("TP_DAMPING_RMIN", param%tp_damping_rmin, unit)
            call io_param_writer_one("TP_DAMPING_RMAX", param%tp_damping_rmax, unit)
            call io_param_writer_one("TP_DAMPING_PLANE_STEPS", param%tp_damping_plane_steps, unit)
         end if
         call io_param_writer_one("YORP", param%lyorp, unit)
         if (len_trim(param%yorp_file) > 0) call io_param_writer_one("YORP_FILE", param%yorp_file, unit)
         call io_param_writer_one("YARKOVSKY", param%lyarkovsky, unit)
         call io_param_writer_one("YARKOVSKY_MODEL", param%yarkovsky_model, unit)
         call io_param_writer_one("YARKOVSKY_RHO_CP", param%yarkovsky_rho_cp, unit)
         call io_param_writer_one("YARKOVSKY_NLAYER", param%yarkovsky_nlayer, unit)
         call io_param_writer_one("YARKOVSKY_SCHACH", param%lyarkovsky_schach, unit)
         call io_param_writer_one("INTERACTION_LOOPS", param%interaction_loops, unit)
         call io_param_writer_one("ENCOUNTER_CHECK_PLPL", param%encounter_check_plpl, unit)
         call io_param_writer_one("ENCOUNTER_CHECK_PLTP", param%encounter_check_pltp, unit)
         call io_param_writer_one("ENCOUNTER_SAVE", param%encounter_save, unit)
         call io_param_writer_one("COARRAY", param%lcoarray, unit)

         if (param%lenergy) then
            call io_param_writer_one("FIRSTENERGY", param%lfirstenergy, unit)
         end if
         call io_param_writer_one("FIRSTKICK", param%lfirstkick, unit)

         ! GMTINY splits the massive bodies under SyMBA. MIN_GMFRAG is the smallest fragment of Fraggle, and the mass at
         ! which Ringmoons turns seeds into bodies (RINGMOONS_CONVERSIONS).
         if (param%GMTINY >= 0.0_DP) call io_param_writer_one("GMTINY", param%GMTINY, unit)
         if (param%min_GMfrag >= 0.0_DP) call io_param_writer_one("MIN_GMFRAG", param%min_GMfrag, unit)
         call io_param_writer_one("COLLISION_MODEL", param%collision_model, unit)
         call io_param_writer_one("COLLISION_GEOMETRY", param%collision_geometry, unit)
         call io_param_writer_one("SHAPE_GRAVITY_INNER", param%shape_gravity_inner, unit)
         call io_param_writer_one("SHAPE_GRAVITY_OUTER", param%shape_gravity_outer, unit)
         if ((param%collision_model == "BOUNCE") .or. (param%collision_model == "FRAGGLE")) then
            call io_param_writer_one("COEFFICIENT_OF_RESTITUTION", param%restitution, unit)
         end if
         if (param%collision_model == "FRAGGLE") then
            call io_param_writer_one("NFRAG_REDUCTION", param%nfrag_reduction, unit)
            call io_param_writer_one("BOUNCE_MASS_RATIO", param%bounce_mass_ratio, unit)
            call io_param_writer_one("NFRAG_MAX", param%nfrag_max, unit)
            call io_param_writer_one("NFRAG_REF_GMASS", param%nfrag_ref_GM, unit)
            ! self is intent(in) here (defined output), so capture the current generator state in a local copy
            call random_seed(size = nseeds)
            allocate(seed_now(nseeds))
            call random_seed(get = seed_now)
            call io_param_writer_one("SEED", [nseeds, seed_now(:)], unit)
         end if
         if (param%lringmoons) then
            call io_param_writer_one("RINGMOONS", param%lringmoons, unit)
            call io_param_writer_one("RINGMOONS_CONVERSIONS", param%lringmoons_conversions, unit)
            call io_param_writer_one("RING_FILE", param%ring_file, unit)
            if (param%ringmoons_nbins > 0) call io_param_writer_one("RINGMOONS_NBINS", param%ringmoons_nbins, unit)
            if (param%ringmoons_r_inner > 0.0_DP) &
               call io_param_writer_one("RINGMOONS_R_INNER", param%ringmoons_r_inner, unit)
            if (param%ringmoons_r_outer > 0.0_DP) &
               call io_param_writer_one("RINGMOONS_R_OUTER", param%ringmoons_r_outer, unit)
            if (param%ringmoons_particle_radius > 0.0_DP) &
               call io_param_writer_one("RINGMOONS_PARTICLE_RADIUS", param%ringmoons_particle_radius, unit)
            if (param%ringmoons_particle_density > 0.0_DP) &
               call io_param_writer_one("RINGMOONS_PARTICLE_DENSITY", param%ringmoons_particle_density, unit)
            if (param%ringmoons_albedo >= 0.0_DP) call io_param_writer_one("RINGMOONS_ALBEDO", param%ringmoons_albedo, unit)
            if (param%ringmoons_emissivity >= 0.0_DP) &
               call io_param_writer_one("RINGMOONS_EMISSIVITY", param%ringmoons_emissivity, unit)
            if (param%ringmoons_rot_k >= 0.0_DP) call io_param_writer_one("RINGMOONS_ROT_K", param%ringmoons_rot_k, unit)
            if (param%ringmoons_gamma >= 0.0_DP) call io_param_writer_one("RINGMOONS_GAMMA", param%ringmoons_gamma, unit)
         end if
         if (allocated(param%ext_param_name)) then
            do i = 1, size(param%ext_param_name)
               call io_param_writer_one(trim(param%ext_param_name(i)), param%ext_param_value(i), unit)
            end do
         end if
         if (param%integrator == INT_TU4) call io_param_writer_one("COMPOSITION", param%composition, unit)
         if (param%integrator == INT_IAS15) call io_param_writer_one("IAS15_EPSILON", param%ias15_epsilon, unit)
         if (len_trim(param%ext_pert_dir) > 0) then
            call io_param_writer_one("EXT_PERT_DIR", param%ext_pert_dir, unit)
            call io_param_writer_one("EXT_PERT_INTEGRATOR", param%ext_pert_integrator, unit)
            call io_param_writer_one("EXT_PERT_HOST_ID", param%ext_pert_host_id, unit)
            call io_param_writer_one("EXT_PERT_NSUB", param%ext_pert_nsub, unit)
            if (allocated(param%ext_pert_direct)) then
               if (size(param%ext_pert_direct) > 0) call io_param_writer_one("EXT_PERT_DIRECT", param%ext_pert_direct, unit)
            end if
            call io_param_writer_one("EXT_PERT_INTERP", param%ext_pert_interp, unit)
         end if


         iostat = 0
         iomsg = "UDIO not implemented"
      end associate

      return
   end subroutine swiftest_io_param_writer


   module subroutine swiftest_io_param_writer_one_char(param_name, param_value, unit)
      !! author: David A. Minton
      !!
      !! Writes a single parameter name/value pair to a file unit.
      !! This version is for character param_value type
      implicit none
      ! Arguments
      character(len=*), intent(in) :: param_name  !! Name of parameter to print
      character(len=*), intent(in) :: param_value !! Value of parameter to print
      integer(I4B),     intent(in) :: unit        !! Open file unit number to print parameter to
      ! Internals
      character(len=NAMELEN) :: param_name_fixed_width !! Parameter label converted to fixed-width string
      character(len=STRMAX)  :: iomsg             !! Message to pass if iostat /= 0

      param_name_fixed_width = adjustl(param_name)
      write(unit, '(A)', err = 667, iomsg = iomsg) " " // param_name_fixed_width // " " // trim(adjustl(param_value))

      return
      667 continue
      write(*,*) 'Error writing parameter: ', trim(adjustl(iomsg))
   end subroutine swiftest_io_param_writer_one_char


   module subroutine swiftest_io_param_writer_one_DP(param_name, param_value, unit)
      !! author: David A. Minton
      !!
      !! Writes a single parameter name/value pair to a file unit.
      !! This version is for real(DP) param_value type
      implicit none
      ! Arguments
      character(len=*), intent(in)    :: param_name  !! Name of parameter to print
      real(DP),         intent(in)    :: param_value !! Value of parameter to print
      integer(I4B),     intent(in)    :: unit        !! Open file unit number to print parameter to
      ! Internals
      character(len=STRMAX) :: param_value_string   !! Parameter value converted to a string
      character(*), parameter :: Rfmt  = '(ES27.19)' !! Format label for real values

      write(param_value_string, Rfmt) param_value
      call io_param_writer_one(param_name, param_value_string, unit)

      return
   end subroutine swiftest_io_param_writer_one_DP


   module subroutine swiftest_io_param_writer_one_DParr(param_name, param_value, unit)
      !! author: David A. Minton
      !!
      !! Writes a single parameter name/value pair to a file unit.
      !! This version is for real(DP) arrays () param_value type
      implicit none
      ! Arguments
      character(len=*),       intent(in) :: param_name  !! Name of parameter to print
      real(DP), dimension(:), intent(in) :: param_value !! Value of parameter to print
      integer(I4B),           intent(in) :: unit        !! Open file unit number to print parameter to
      ! Internals
      character(len=STRMAX) :: param_value_string   !! Parameter value converted to a string
      character(*), parameter :: Rfmt  = '(ES27.19)' !! Format label for real values
      character(len=27) :: arr_val
      integer(I4B) :: i, narr

      narr = size(param_value)
      do i = 1, narr
         write(arr_val, Rfmt) param_value(i)
         if (i == 1) then
            param_value_string = adjustl(arr_val)
         else
            param_value_string = trim(adjustl(param_value_string)) // " " // arr_val
         end if
      end do

      call io_param_writer_one(param_name, param_value_string, unit)

      return
   end subroutine swiftest_io_param_writer_one_DParr


   module subroutine swiftest_io_param_writer_one_I4B(param_name, param_value, unit)
      !! author: David A. Minton
      !!
      !! Writes a single parameter name/value pair to a file unit.
      !! This version is for integer(I4B) param_value type
      implicit none
      ! Arguments
      character(len=*), intent(in) :: param_name  !! Name of parameter to print
      integer(I4B),     intent(in) :: param_value !! Value of parameter to print
      integer(I4B),     intent(in) :: unit        !! Open file unit number to print parameter to
      ! Internals
      character(len=STRMAX) :: param_value_string   !! Parameter value converted to a string
      character(*), parameter :: Ifmt  = '(I0)'      !! Format label for integer values

      write(param_value_string, Ifmt) param_value
      call io_param_writer_one(param_name, param_value_string, unit)

      return
   end subroutine swiftest_io_param_writer_one_I4B


   module subroutine swiftest_io_param_writer_one_I8B(param_name, param_value, unit)
      !! author: David A. Minton
      !!
      !! Writes a single parameter name/value pair to a file unit.
      !! This version is for integer(I8B) param_value type
      implicit none
      ! Arguments
      character(len=*), intent(in)    :: param_name  !! Name of parameter to print
      integer(I8B),     intent(in)    :: param_value !! Value of parameter to print
      integer(I4B),     intent(in)    :: unit        !! Open file unit number to print parameter to
      ! Internals
      character(len=STRMAX) :: param_value_string   !! Parameter value converted to a string
      character(*), parameter :: Ifmt  = '(I0)'      !! Format label for integer values

      write(param_value_string, Ifmt) param_value
      call io_param_writer_one(param_name, param_value_string, unit)

      return
   end subroutine swiftest_io_param_writer_one_I8B


   module subroutine swiftest_io_param_writer_one_I4Barr(param_name, param_value, unit)
      !! author: David A. Minton
      !!
      !! Writes a single parameter name/value pair to a file unit.
      !! This version is for integer(I4B) arrays param_value type
      implicit none
      ! Arguments
      character(len=*),           intent(in) :: param_name  !! Name of parameter to print
      integer(I4B), dimension(:), intent(in) :: param_value !! Value of parameter to print
      integer(I4B),               intent(in) :: unit        !! Open file unit number to print parameter to
      ! Internals
      character(len=STRMAX) :: param_value_string !! Parameter value converted to a string
      character(*), parameter :: Ifmt  = '(I0)'    !! Format label for integer values
      character(len=25) :: arr_val
      integer(I4B) :: i, narr

      narr = size(param_value)
      do i = 1, narr
         write(arr_val, Ifmt) param_value(i)
         if (i == 1) then
            param_value_string = trim(adjustl(arr_val))
         else
            param_value_string = trim(adjustl(param_value_string)) // " " // trim(adjustl(arr_val))
         end if
      end do

      call io_param_writer_one(param_name, param_value_string, unit)

      return
   end subroutine swiftest_io_param_writer_one_I4Barr


   module subroutine swiftest_io_param_writer_one_logical(param_name, param_value, unit)
      !! author: David A. Minton
      !!
      !! Writes a single parameter name/value pair to a file unit.
      !! This version is for logical param_value type
      implicit none
      ! Arguments
      character(len=*), intent(in) :: param_name  !! Name of parameter to print
      logical,          intent(in) :: param_value !! Value of parameter to print
      integer(I4B),     intent(in) :: unit        !! Open file unit number to print parameter to
      ! Internals
      character(len=STRMAX) :: param_value_string   !! Parameter value converted to a string
      character(*), parameter :: Lfmt  = '(L1)'         !! Format label for logical values

      write(param_value_string, Lfmt) param_value
      call io_param_writer_one(param_name, param_value_string, unit)

      return
   end subroutine swiftest_io_param_writer_one_logical

#ifdef QUADPREC
   module subroutine swiftest_io_param_writer_one_QP(param_name, param_value, unit)
      !! author: David A. Minton
      !!
      !! Writes a single parameter name/value pair to a file unit.
      !! This version is for real(QP) param_value type
      implicit none
      ! Arguments
      character(len=*), intent(in) :: param_name  !! Name of parameter to print
      real(QP),         intent(in) :: param_value !! Value of parameter to print
      integer(I4B),     intent(in) :: unit        !! Open file unit number to print parameter to
      ! Internals
      character(len=STRMAX) :: param_value_string   !! Parameter value converted to a string
      character(*), parameter :: Rfmt  = '(ES27.19)' !! Format label for real values

      write(param_value_string, Rfmt) param_value
      call io_param_writer_one(param_name, param_value_string, unit)

      return
   end subroutine swiftest_io_param_writer_one_QP
#endif

   module subroutine swiftest_io_read_in_body(self, param)
      !! author: The Purdue Swiftest Team - David A. Minton, Carlisle A. Wishard, Jennifer L.L. Pouplin, and Jacob R. Elliott
      !!
      !! Read in either test particle or massive body data
      !!
      !! Adapted from David E. Kaufmann's Swifter routine swiftest_init_pl.f90 and swiftest_init_tp.f90
      !! Adapted from Martin Duncan's Swift routine swiftest_init_pl.f and swiftest_init_tp.f
      implicit none
      ! Arguments
      class(swiftest_body),       intent(inout) :: self   !! Swiftest particle object
      class(swiftest_parameters), intent(inout) :: param !! Current run configuration parameters
      ! Internals
      integer(I4B)                  :: iu = LUN
      integer(I4B)                  :: i, nbody
      character(len=:), allocatable :: infile
      character(STRMAX)             :: errmsg
      ! Internals
      integer(I4B)                                :: ierr  !! Error code: returns 0 if the read is successful

      ! Select the appropriate polymorphic class (test particle or massive body)
      if (param%in_type /= "ASCII") return ! Not for NetCDF

      select type(self)
      class is (swiftest_pl)
         infile = param%inplfile
      class is (swiftest_tp)
         infile = param%intpfile
      end select

      open(unit = iu, file = infile, status = 'old', form = 'FORMATTED', err = 667, iomsg = errmsg)
      read(iu, *, err = 667, iomsg = errmsg) nbody

      call self%setup(nbody, param)
      ierr = 0
      if (nbody > 0) then
         ierr = self%read_frame(iu, param)
         self%status(:) = ACTIVE
         self%lmask(:) = .true.
         do i = 1, nbody
            call self%info(i)%set_value(status="ACTIVE")
         end do
      end if
      close(iu, err = 667, iomsg = errmsg)

      if (ierr == 0) return

      667 continue
      write(*,*) 'Error reading in initial conditions file: ', trim(adjustl(errmsg))
      return
   end subroutine swiftest_io_read_in_body

   module subroutine swiftest_io_read_in_cb(self, param)
      !! author: David A. Minton
      !!
      !! Reads in central body data
      !!
      !! Adapted from David E. Kaufmann's Swifter routine swiftest_init_pl.f90
      !! Adapted from Martin Duncan's Swift routine swiftest_init_pl.f
      implicit none
      ! Arguments
      class(swiftest_cb),         intent(inout) :: self
         !! Swiftest central body object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      ! Internals
      integer(I4B)            :: iu = LUN
      character(len=STRMAX)   :: errmsg
      integer(I4B)            :: ierr
      character(len=NAMELEN)  :: name

      if (param%in_type /= "ASCII") return ! Not for NetCDF

      self%id = 0
      open(unit = iu, file = param%incbfile, status = 'old', form = 'FORMATTED', err = 667, iomsg = errmsg)
      read(iu, *, err = 667, iomsg = errmsg) name
      call self%info%set_value(name=name)
      read(iu, *, err = 667, iomsg = errmsg) self%Gmass
      self%mass = real(self%Gmass / param%GU, kind=DP)
      read(iu, *, err = 667, iomsg = errmsg) self%radius
      read(iu, *, err = 667, iomsg = errmsg) self%j2rp2
      read(iu, *, err = 667, iomsg = errmsg) self%j4rp4
      if (param%lrotation) then
         read(iu, *, err = 667, iomsg = errmsg) self%Ip(1), self%Ip(2), self%Ip(3)
         read(iu, *, err = 667, iomsg = errmsg) self%rot(1), self%rot(2), self%rot(3)
      end if
      ierr = 0
      close(iu, err = 667, iomsg = errmsg)

      if (ierr == 0) then

         if (param%rmin < 0.0) param%rmin = self%radius

         self%GM0 = self%Gmass
         self%dGM = 0.0_DP
         self%R0 = self%radius
         if (param%lrotation) then
            self%L0(:) = self%Ip(3) * self%mass * self%radius**2 * self%rot(:) * DEG2RAD
            self%dL(:) = 0.0_DP
            self%dLmag = 0.0_DP
         end if
      end if
      return

      667 continue
      write(*,*) "Error reading central body file: " // trim(adjustl(errmsg))
      call base_util_exit(FAILURE, param%display_unit)
   end subroutine swiftest_io_read_in_cb

   module subroutine swiftest_io_read_in_system(self, param)
      !! author: David A. Minton and Carlisle A. Wishard
      !!
      !! Reads in the nbody_system from input files
      implicit none
      ! Arguments
      class(swiftest_nbody_system),      target, intent(inout) :: self !! Swiftest nbody system object
      class(swiftest_parameters),        intent(inout) :: param !! Current run configuration parameters
      ! Internals
      integer(I4B) :: ierr, i
      class(swiftest_parameters), allocatable :: tmp_param

      if (param%in_type == "ASCII") then
         call self%cb%read_in(param)
         call self%pl%read_in(param)
         if (self%pl%nbody > 0) self%pl%id(:) = [(i, i = 1, self%pl%nbody)]
         call self%tp%read_in(param)
         if (self%tp%nbody > 0) self%tp%id(:) = [(i, i = self%pl%nbody + 1, self%pl%nbody + 1 + self%tp%nbody)]
         self%maxid = self%pl%nbody + self%tp%nbody
         ! Copy over param file variable inputs
         self%E_orbit_orig = param%E_orbit_orig
         self%GMtot_orig = param%GMtot_orig
         self%L_total_orig(:) = param%L_total_orig(:)
         self%L_orbit_orig(:) = param%L_orbit_orig(:)
         self%L_rot_orig(:) = param%L_rot_orig(:)
         self%L_escape(:) = param%L_escape(:)
         self%E_collisions = param%E_collisions
         self%E_untracked = param%E_untracked
      else
         allocate(tmp_param, source=param)
         tmp_param%out_form = param%in_form
         if (.not. param%lrestart) then
            tmp_param%lenergy = .false.
         end if
         ierr = swiftest_arrow_read_frame_system(self, param%nc_in, tmp_param)
         param%ltp_physical = tmp_param%ltp_physical ! Found in the input: test particles carry physical properties
         param%ltp_migration = tmp_param%ltp_migration ! Found in the input: test particles carry a migration timescale
         param%lfigure_response = tmp_param%lfigure_response ! Found in the input: figures that respond (figures.arrows)
         param%nfigure_mode = tmp_param%nfigure_mode
         param%lfigure_core = tmp_param%lfigure_core
         ! Their deformation is booked to the tides, whose ledger entry must exist before a restart reads its totals
         if (param%lfigure_response .and. param%lenergy) i = self%register_ledger("tides")
         deallocate(tmp_param)
         if (ierr /= 0) call base_util_exit(FAILURE, param%display_unit)
         if (param%lrestart) call swiftest_arrow_read_run_state(param%nc_in, param)
      end if

      ! The inertia tensors of the bodies with an attitude and a field are those their fields give (#291)
      call swiftest_figure_setup(self, param)
      ! The shapes that stand in for the bodies in collision detection (COLLISION_GEOMETRY)
      call swiftest_shape_setup(self, param)
      param%lnon_spherical_cb = (self%cb%j2rp2 /= 0.0_DP) .or. (self%cb%j4rp4 /= 0.0_DP) .or. allocated(self%cb%c_lm)
      if (.not.param%lnon_spherical_cb) then
         if (allocated(self%pl%aobl)) deallocate(self%pl%aobl)
         if (allocated(self%tp%aobl)) deallocate(self%tp%aobl)
      else
         if (.not. allocated(self%pl%aobl)) allocate(self%pl%aobl(NDIM, self%pl%nbody))
         self%pl%aobl(:,:) = 0.0_DP
         if (.not. allocated(self%tp%aobl)) allocate(self%tp%aobl(NDIM, self%tp%nbody))
         self%tp%aobl(:,:) = 0.0_DP
      end if

      return
   end subroutine swiftest_io_read_in_system

   module function swiftest_io_read_frame_body(self, iu, param) result(ierr)
      !! author: David A. Minton
      !!
      !! Reads a frame of output of either test particle or massive body data from a binary output file
      !!
      !! Adapted from David E. Kaufmann's Swifter routine  io_read_frame.f90
      !! Adapted from Hal Levison's Swift routine io_read_frame.f
      implicit none
      ! Arguments
      class(swiftest_body),       intent(inout) :: self   !! Swiftest particle object
      integer(I4B),               intent(inout) :: iu     !! Unit number for the output file to write frame to
      class(swiftest_parameters), intent(inout) :: param  !! Current run configuration parameters
      ! Result
      integer(I4B)                              :: ierr  !! Error code: returns 0 if the read is successful
      ! Internals
      character(len=STRMAX)   :: errmsg
      character(len=NAMELEN), dimension(self%nbody)  :: name
      integer(I4B) :: i
      real(QP)                      :: val

      if (self%nbody == 0) return

      if ((param%in_form /= "EL") .and. (param%in_form /= "XV")) then
         write(errmsg, *) trim(adjustl(param%in_form)) // " is not a recognized format code for input files."
         goto 667
      end if

      associate(n => self%nbody)

         if (param%in_form == "EL") then
            if (.not.allocated(self%a))     allocate(self%a(n))
            if (.not.allocated(self%e))     allocate(self%e(n))
            if (.not.allocated(self%inc))   allocate(self%inc(n))
            if (.not.allocated(self%capom)) allocate(self%capom(n))
            if (.not.allocated(self%omega)) allocate(self%omega(n))
            if (.not.allocated(self%capm))  allocate(self%capm(n))
         end if

         select case(param%in_type)
         case ("ASCII")
            do i = 1, n
               select type(self)
               class is (swiftest_pl)
                  if (param%lrhill_present) then
                     read(iu, *, err = 667, iomsg = errmsg) name(i), val, self%rhill(i)
                  else
                     read(iu, *, err = 667, iomsg = errmsg) name(i), val
                  end if
                  self%Gmass(i) = real(val, kind=DP)
                  self%mass(i) = real(val / param%GU, kind=DP)
                  if (param%lclose) read(iu, *, err = 667, iomsg = errmsg) self%radius(i)
               class is (swiftest_tp)
                  read(iu, *, err = 667, iomsg = errmsg) name(i)
               end select
               call self%info(i)%set_value(name=name(i))

               select case(param%in_form)
               case ("XV")
                  read(iu, *, err = 667, iomsg = errmsg) self%rh(1, i), self%rh(2, i), self%rh(3, i)
                  read(iu, *, err = 667, iomsg = errmsg) self%vh(1, i), self%vh(2, i), self%vh(3, i)
               case ("EL")
                  read(iu, *, err = 667, iomsg = errmsg) self%a(i), self%e(i), self%inc(i)
                  read(iu, *, err = 667, iomsg = errmsg) self%capom(i), self%omega(i), self%capm(i)
               end select

               select type (self)
               class is (swiftest_pl)
                  if (param%lrotation) then
                     read(iu, *, err = 667, iomsg = errmsg) self%Ip(1, i), self%Ip(2, i), self%Ip(3, i)
                     read(iu, *, err = 667, iomsg = errmsg) self%rot(1, i), self%rot(2, i), self%rot(3, i)
                  end if
                  if (param%ltides) then
                     read(iu, *, err = 667, iomsg = errmsg) self%k2(i)
                     read(iu, *, err = 667, iomsg = errmsg) self%Q(i)
                  end if
               end select
            end do
         end select
      end associate

      ierr = 0
      return

      667 continue
      select type (self)
      class is (swiftest_pl)
         write(*,*) "Error reading massive body file: " // trim(adjustl(errmsg))
      class is (swiftest_tp)
         write(*,*) "Error reading test particle file: " // trim(adjustl(errmsg))
      class default
         write(*,*) "Error reading body file: " // trim(adjustl(errmsg))
      end select
      call base_util_exit(FAILURE, param%display_unit)
   end function swiftest_io_read_frame_body


   module subroutine swiftest_io_set_integrator_param(self, integrator)
      !! author: David A. Minton
      !!
      !! Sets the integrator of the run from its name, as swiftest_io_get_args gives it. The name of an extension's
      !! integrator goes into param%extension, and param%integrator gets the built-in integrator it runs as.
      implicit none
      ! Arguments
      class(swiftest_parameters), intent(inout) :: self
         !! Current run configuration parameters
      character(len=*),           intent(in)    :: integrator
         !! Integrator name, as swiftest_io_get_args gives it
      ! Internals
      character(len=:), allocatable :: name, base, extension

      name = trim(adjustl(integrator))
      call swiftest_io_toupper(name)
      if (swiftest_extension_integrator(name, base, extension)) then
         self%integrator = base
         self%extension = extension
      else
         self%integrator = trim(adjustl(integrator))
         self%extension = ""
      end if

      return
   end subroutine swiftest_io_set_integrator_param


   module function swiftest_io_integrator_label_param(self) result(label)
      !! author: David A. Minton
      !!
      !! Name of the integrator the run reports in its log and output: the extension's, if it uses one
      implicit none
      ! Arguments
      class(swiftest_parameters), intent(in) :: self
         !! Current run configuration parameters
      ! Result
      character(len=:), allocatable          :: label
         !! The extension's integrator name if the run uses one, otherwise the built-in integrator's

      if (len_trim(self%extension) > 0) then
         label = trim(adjustl(self%extension))
      else
         label = trim(adjustl(self%integrator))
      end if

      return
   end function swiftest_io_integrator_label_param


   module subroutine swiftest_io_read_in_param(self, param_file_name)
      !! author: David A. Minton
      !!
      !! Read in parameters for the integration
      !!
      !! Adapted from David E. Kaufmann's Swifter routine io_init_param.f90
      !! Adapted from Martin Duncan's Swift routine io_init_param.f
      implicit none
      ! Arguments
      class(swiftest_parameters), intent(inout) :: self             !! Current run configuration parameters
      character(len=*), intent(in)             :: param_file_name !! Parameter input file name (i.e. param.in)
      ! Internals
      integer(I4B)      :: ierr = 0 !! Input error code
      character(STRMAX) :: errmsg   !! Error message in UDIO procedure

      ! Read in name of parameter file
      self%param_file_name = trim(adjustl(param_file_name))

      !! todo: Currently this procedure does not work in user-defined derived-type input mode
      !!    as the newline characters are ignored in the input file when compiled in ifort.

      !read(LUN,'(DT)', iostat= ierr, iomsg = errmsg) self
      call self%reader(LUN, iotype= "none", v_list=[""], iostat = ierr, iomsg = errmsg)
      if (ierr == 0) return

#ifdef COARRAY
      if (this_image() == 1) write(self%display_unit, '(a)') "Error reading parameter file: " // trim(adjustl(errmsg))
      sync all
#else
      write(self%display_unit, '(a)') "Error reading parameter file: " // trim(adjustl(errmsg))
#endif
      call base_util_exit(FAILURE, self%display_unit)
   end subroutine swiftest_io_read_in_param


   module subroutine swiftest_io_set_display_param(self, display_style)
      !! author: David A. Minton
      !!
      !! Sets the display style parameters, which cause the following output behavior:
      !! Every style writes the run's log, with its status table, to swiftest.log, and differs in what it shows on stdout:
      !! "PROGRESS": A progress bar.
      !! "CLASSIC" : A block of labelled lines for each frame (see swiftest_io_display_run_information).
      !! "COMPACT" : A compact machine-readable line for each frame.
      !! "QUIET"   : Nothing.
      implicit none
      ! Arguments
      class(swiftest_parameters), intent(inout) :: self            !! Current run configuration parameters
      character(*),               intent(in)    :: display_style   !! Style of the output display
      ! Internals
      character(STRMAX)             :: errmsg
      character(len=:), allocatable :: log_file
      logical                       :: lfile_exists

      select case(display_style)
      case ('CLASSIC', 'COMPACT', 'PROGRESS', 'QUIET')
#ifdef COARRAY
         if (self%lcoarray) then
            write(SWIFTEST_LOG_FILE, '("swiftest_coimage",I0.4,".log")') this_image()
         else
            if (this_image() /= 1) then
               self%display_unit = OUTPUT_UNIT
               self%log_output = .false.
               self%display_style = display_style
               return
            end if
            write(SWIFTEST_LOG_FILE, '("swiftest.log")')
         end if
#endif
         inquire(file=SWIFTEST_LOG_FILE, exist=lfile_exists)
         if (self%lrestart.and.lfile_exists) then
            open(unit=SWIFTEST_LOG_OUT, file=SWIFTEST_LOG_FILE, status="OLD", position="APPEND", err = 667, iomsg = errmsg)
         else
            open(unit=SWIFTEST_LOG_OUT, file=SWIFTEST_LOG_FILE, status="REPLACE", err = 667, iomsg = errmsg)
         end if
         self%display_unit = SWIFTEST_LOG_OUT
         self%log_output = .true.
      case ('NESTED')
         ! An external perturber (child) simulation run inside another one: it logs to its own swiftest.log, in its own
         ! directory, on a unit of its own so that the log of the run that drives it stays open, and shows nothing on
         ! the terminal. The log is opened by its full path: the run that drives it has a swiftest.log open in its own
         ! directory, and some runtimes (LLVM Flang) take two files of the same name to be the same file even after a
         ! change of directory, and refuse to open the second.
         log_file = swiftest_ext_pert_getcwd() // "/" // SWIFTEST_LOG_FILE
         inquire(file=log_file, exist=lfile_exists)
         if (self%lrestart .and. lfile_exists) then
            open(newunit=self%display_unit, file=log_file, status="OLD", position="APPEND", err=667, iomsg=errmsg)
         else
            open(newunit=self%display_unit, file=log_file, status="REPLACE", err=667, iomsg=errmsg)
         end if
         self%log_output = .true.
      case default
         write(*,*) display_style, " is an unknown display style."
         call base_util_exit(USAGE)
      end select

      self%display_style = display_style

      return

      667 continue
      write(*,*) "Error opening swiftest log file: " // trim(adjustl(errmsg))
      call base_util_exit(FAILURE, self%display_unit)
   end subroutine swiftest_io_set_display_param


   module subroutine swiftest_io_toupper(string)
      !! author: David A. Minton
      !!
      !! Convert string to uppercase
      !!
      !! Adapted from David E. Kaufmann's Swifter routine: util_toupper.f90
      implicit none
      ! Arguments
      character(*), intent(inout) :: string !! String to make upper case
      ! Internals
      integer(I4B) :: i, length, idx

      length = len(string)
      do i = 1, length
         idx = iachar(string(i:i))
         if ((idx >= lowercase_begin) .and. (idx <= lowercase_end)) then
            idx = idx + uppercase_offset
            string(i:i) = achar(idx)
         end if
      end do

      return
   end subroutine swiftest_io_toupper


end submodule s_swiftest_io
