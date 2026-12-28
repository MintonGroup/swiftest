! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

module swiftest_arrow_store
   !! author: The Purdue Swiftest Team - David A. Minton
   !!
   !! Normalized Apache Arrow IPC dataset writer, body genealogy registry persistence,
   !! encounter/collision stream writers, and bitwise-exact RESTART reader for Swiftest.
   !! Consolidated in a single submodule-free module to avoid gfortran 13/14 `.smod` ICEs.
   use, intrinsic :: iso_fortran_env, only: ERROR_UNIT
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_is_nan, IEEE_QUIET_NAN
   use globals
   use base
   use arrow_io
   use encounter
   use collision
   use swiftest
   implicit none
   private

   public :: swiftest_arrow_is_arrow_type
   public :: swiftest_arrow_initialize_output
   public :: swiftest_arrow_write_figures
   public :: swiftest_arrow_prepare_restart
   public :: swiftest_arrow_dump_storage
   public :: swiftest_arrow_dump_collisions
   public :: swiftest_arrow_dump_encounters
   public :: swiftest_arrow_read_frame_system
   public :: swiftest_arrow_get_t0_values_system
   ! Helpers for add-ons that write their own streams (see swiftest_addon)
   public :: swiftest_arrow_join_path, swiftest_arrow_float_types, swiftest_arrow_init_empty_stream
   public :: swiftest_arrow_find_time_row, swiftest_arrow_truncate_by_frame_id, swiftest_arrow_truncate_by_time
   public :: swiftest_arrow_time_tol
   public :: swiftest_arrow_read_run_state, swiftest_arrow_read_step_grid
   public :: swiftest_arrow_last_frame_time, swiftest_arrow_has_frame

   real(DP), parameter :: TIME_REL_TOL = 1.0e-11_DP

   interface swiftest_arrow_join_path
      module procedure join_path
   end interface swiftest_arrow_join_path

   interface swiftest_arrow_float_types
      module procedure arrow_float_types
   end interface swiftest_arrow_float_types

   interface swiftest_arrow_init_empty_stream
      module procedure init_empty_stream
   end interface swiftest_arrow_init_empty_stream

   interface swiftest_arrow_find_time_row
      module procedure find_time_row
   end interface swiftest_arrow_find_time_row

   interface swiftest_arrow_truncate_by_time
      module procedure truncate_by_time
   end interface swiftest_arrow_truncate_by_time

   interface swiftest_arrow_time_tol
      module procedure time_tol
   end interface swiftest_arrow_time_tol

contains

   pure function to_upper_local(str) result(out)
      !! author: David A. Minton
      !!
      !! Returns a copy of a string with its ASCII lowercase letters converted to uppercase.
      implicit none
      character(len=*), intent(in) :: str
         !! String to convert
      character(len=len(str)) :: out
         !! Uppercase copy of `str`
      integer(I4B) :: i, ic

      out = str
      do i = 1, len(str)
         ic = iachar(out(i:i))
         if (ic >= lowercase_begin .and. ic <= lowercase_end) then
            out(i:i) = achar(ic + uppercase_offset)
         end if
      end do
   end function to_upper_local


   pure function swiftest_arrow_is_arrow_type(type_str) result(lis_arrow)
      !! author: David A. Minton
      !!
      !! Returns .true. when IN_TYPE or OUT_TYPE selects Swiftest Arrow IPC storage.
      implicit none
      character(len=*), intent(in) :: type_str
         !! Value of IN_TYPE or OUT_TYPE (case-insensitive)
      logical :: lis_arrow
         !! .true. if `type_str` is ARROW, ARROW_DOUBLE, or ARROW_FLOAT
      character(len=STRMAX) :: up

      up = trim(adjustl(to_upper_local(type_str)))
      lis_arrow = (trim(up) == "ARROW") .or. (trim(up) == "ARROW_DOUBLE") .or. (trim(up) == "ARROW_FLOAT")
   end function swiftest_arrow_is_arrow_type


   pure subroutine arrow_float_types(out_type_str, s_type, v3_type, v_list_type)
      !! author: David A. Minton
      !!
      !! Selects the Arrow column types for floating-point data: 32-bit for ARROW_FLOAT output, 64-bit otherwise.
      implicit none
      character(len=*), intent(in) :: out_type_str
         !! Value of OUT_TYPE (case-insensitive)
      integer(I4B), intent(out) :: s_type, v3_type
         !! Arrow type codes for scalar columns and for fixed-size 3-vector list columns
      integer(I4B), intent(out), optional :: v_list_type
         !! Arrow type code for fixed-size list columns of other lengths
      character(len=STRMAX) :: up

      up = trim(adjustl(to_upper_local(out_type_str)))
      if (trim(up) == "ARROW_FLOAT") then
         s_type  = ARROW_FLOAT32
         v3_type = ARROW_FIXED_LIST_F32
         if (present(v_list_type)) v_list_type = ARROW_FIXED_LIST_F32
      else
         s_type  = ARROW_FLOAT64
         v3_type = ARROW_FIXED_LIST_F64
         if (present(v_list_type)) v_list_type = ARROW_FIXED_LIST_F64
      end if
   end subroutine arrow_float_types


   pure function join_path(dir, fname) result(fullpath)
      !! author: David A. Minton
      !!
      !! Joins a directory and a file name with a `/` separator unless the directory is empty or already ends in one.
      implicit none
      character(len=*), intent(in) :: dir, fname
         !! Directory path and file name to join
      character(len=:), allocatable :: fullpath
         !! Joined path
      character(len=:), allocatable :: dtrim
      integer(I4B) :: n

      dtrim = trim(adjustl(dir))
      n = len(dtrim)
      if (n == 0) then
         fullpath = trim(adjustl(fname))
      else if (dtrim(n:n) == "/" .or. dtrim(n:n) == "\") then
         fullpath = dtrim // trim(adjustl(fname))
      else
         fullpath = dtrim // "/" // trim(adjustl(fname))
      end if
   end function join_path


   pure function time_tol(t_ref, dt_opt) result(tol)
      !! author: David A. Minton
      !!
      !! Returns the tolerance used to match output times: `TIME_REL_TOL` relative to `t_ref` (at least 1), raised to
      !! $10^{-7}$ of the step size when one is given.
      implicit none
      real(DP), intent(in) :: t_ref
         !! Reference time
      real(DP), intent(in), optional :: dt_opt
         !! Step size (of either sign); ignored when zero
      real(DP) :: tol
         !! Time-matching tolerance

      tol = TIME_REL_TOL * max(1.0_DP, abs(t_ref))
      if (present(dt_opt)) then
         if (dt_opt /= 0.0_DP) tol = max(tol, 1.0e-7_DP * abs(dt_opt))
      end if
   end function time_tol


   pure function time_dir(dt) result(tdir)
      !! author: David A. Minton
      !!
      !! Returns the direction in which a run's time advances, the sign of its step: +1 forward, -1 for a backward run. The
      !! streams are written in the order of the run, so a time t comes after a time t0 in them when tdir * (t - t0) > 0.
      implicit none
      real(DP), intent(in) :: dt
         !! Step size (zero is taken as forward)
      real(DP) :: tdir
         !! +1 or -1

      tdir = merge(-1.0_DP, 1.0_DP, dt < 0.0_DP)
   end function time_dir


   pure function bool_json(lflag) result(s)
      !! author: David A. Minton
      !!
      !! Returns the JSON literal for a logical value.
      implicit none
      logical, intent(in) :: lflag
         !! Logical value to convert
      character(len=:), allocatable :: s
         !! "true" or "false"

      if (lflag) then
         s = "true"
      else
         s = "false"
      end if
   end function bool_json


   subroutine write_metadata_json(outdir, nbody_system, param)
      !! author: David A. Minton
      !!
      !! Writes metadata.json to the dataset directory, recording the format version, units, and run options.
      implicit none
      character(len=*), intent(in) :: outdir
         !! Arrow dataset directory
      class(swiftest_nbody_system), target, intent(in) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters), intent(in) :: param
         !! Current run configuration parameters
      character(len=:), allocatable :: fpath
      character(len=STRMAX) :: errmsg
      integer(I4B) :: iu
      logical :: lc_lm

      lc_lm = .false.
      if (allocated(nbody_system%cb)) then
         lc_lm = allocated(nbody_system%cb%c_lm)
      end if

      fpath = join_path(outdir, "metadata.json")
      open(newunit=iu, file=fpath, status="replace", action="write", form="formatted", err=667, iomsg=errmsg)
      write(iu, '(A)') "{"
      write(iu, '(A)') '  "format_version": 3,'
      write(iu, '(A)') '  "format": "swiftest-arrow-ipc",'
      write(iu, '(A)') '  "swiftest_version": "' // trim(adjustl(VERSION)) // '",'
      write(iu, '(A)') '  "integrator": "' // param%integrator_label() // '",'
      if (param%integrator == INT_TU4) write(iu, '(A)') '  "composition": "' // trim(param%composition) // '",'
      write(iu, '(A)') '  "out_type": "' // trim(adjustl(param%out_type)) // '",'
      write(iu, '(A)') '  "out_form": "' // trim(adjustl(param%out_form)) // '",'
      write(iu, '(A,ES25.17E3,A)') '  "MU2KG": ', param%MU2KG, ','
      write(iu, '(A,ES25.17E3,A)') '  "DU2M": ', param%DU2M, ','
      write(iu, '(A,ES25.17E3,A)') '  "TU2S": ', param%TU2S, ','
      ! The units' names, where the run has them (MU_NAME, DU_NAME, TU_NAME)
      if (len_trim(param%MU_name) > 0) write(iu, '(A)') '  "MU_name": "' // trim(param%MU_name) // '",'
      if (len_trim(param%DU_name) > 0) write(iu, '(A)') '  "DU_name": "' // trim(param%DU_name) // '",'
      if (len_trim(param%TU_name) > 0) write(iu, '(A)') '  "TU_name": "' // trim(param%TU_name) // '",'
      write(iu, '(A,ES25.17E3,A)') '  "GU": ', param%GU, ','
      write(iu, '(A,ES25.17E3,A)') '  "t0": ', param%t0, ','
      write(iu, '(A,ES25.17E3,A)') '  "dt": ', param%dt, ','
      write(iu, '(A)') '  "lclose": ' // bool_json(param%lclose) // ','
      write(iu, '(A)') '  "lenergy": ' // bool_json(param%lenergy) // ','
      write(iu, '(A)') '  "lgr": ' // bool_json(param%lgr) // ','
      write(iu, '(A)') '  "lrotation": ' // bool_json(param%lrotation) // ','
      write(iu, '(A)') '  "ltides": ' // bool_json(param%ltides) // ','
      write(iu, '(A)') '  "lringmoons": ' // bool_json(param%lringmoons) // ','
      write(iu, '(A)') '  "tide_model": "' // trim(param%tide_model) // '",'
      write(iu, '(A)') '  "lyorp": ' // bool_json(param%lyorp) // ','
      write(iu, '(A)') '  "lyarkovsky": ' // bool_json(param%lyarkovsky) // ','
      write(iu, '(A)') '  "yarkovsky_model": "' // trim(param%yarkovsky_model) // '",'
      write(iu, '(A,ES25.17E3,A)') '  "yarkovsky_rho_cp": ', param%yarkovsky_rho_cp, ','
      write(iu, '(A)') '  "lyarkovsky_schach": ' // bool_json(param%lyarkovsky_schach) // ','
      write(iu, '(A)') '  "lmtiny_pl": ' // bool_json(param%lmtiny_pl) // ','
      write(iu, '(A)') '  "lrhill_present": ' // bool_json(param%lrhill_present) // ','
      write(iu, '(A)') '  "lcoarray": ' // bool_json(param%lcoarray) // ','
      write(iu, '(A)') '  "lc_lm_exists": ' // bool_json(lc_lm)
      write(iu, '(A)') "}"
      close(iu)
      return

      667 continue
      write(ERROR_UNIT, *) "Error writing Arrow metadata.json: ", trim(adjustl(errmsg))
      call base_util_exit(FAILURE, param%display_unit)
   end subroutine write_metadata_json


   subroutine init_empty_stream(filepath, schema, call_id)
      !! author: David A. Minton
      !!
      !! Creates (or replaces) an Arrow IPC stream file that holds only a schema and no rows.
      implicit none
      character(len=*), intent(in) :: filepath, call_id
         !! Path of the stream file, and identifier of the caller for error messages
      type(arrow_schema), intent(in) :: schema
         !! Schema of the stream
      type(arrow_writer) :: writer

      call writer%open(filepath, schema, lappend=.false., call_identifier=call_id)
      call writer%close(call_identifier=call_id)
   end subroutine init_empty_stream


   ! =========================================================================
   ! Schema builders
   ! =========================================================================

   subroutine build_frames_schema(schema, param, addon_cols, addon_bits, lenergy_cols, ldensity, ldlmag)
      !! author: David A. Minton
      !!
      !! Schema of frames.arrows: one row per output frame with the body counts, offsets into the body streams, and the
      !! central body's state. Optional columns depend on the run options.
      implicit none
      type(arrow_schema), intent(inout) :: schema
         !! Schema to build
      class(swiftest_parameters), intent(in) :: param
         !! Current run configuration parameters
      character(len=NAMELEN), dimension(:), intent(in) :: addon_cols
         !! Names of the integer columns the add-ons add (swiftest_addon%frame_columns)
      integer(I4B),           dimension(:), intent(in) :: addon_bits
         !! Width of each, 32 or 64 bits
      logical, intent(in) :: lenergy_cols
         !! Whether to include the conservation columns of format version 2 (see swiftest_storage%larrow_frames_energy)
      logical, intent(in) :: ldensity
         !! Whether to include the central body's density (see swiftest_storage%larrow_density)
      logical, intent(in) :: ldlmag
         !! Whether to include the change in the length of its spin (see swiftest_storage%larrow_cb_dLmag)
      integer(I4B) :: s_type, v3_type, ncols, c, k

      call arrow_float_types(param%out_type, s_type, v3_type)
      ! frame_id, time, npl, ntp, pl_offset, tp_offset, cb_id, cb_Gmass, cb_mass, cb_radius, cb_rb, cb_vb, cb_j2rp2, cb_j4rp4
      ncols = 14
      if (param%lmtiny_pl) ncols = ncols + 1
      ncols = ncols + size(addon_cols)
      if (ldensity) ncols = ncols + 1
      if (param%lenergy .or. param%lclose) ncols = ncols + 4 ! cb_GM0, cb_dGM, cb_R0, cb_dR
      if (param%lrotation) ncols = ncols + 5 ! cb_Ip, cb_rot, cb_rotphase, cb_L0, cb_dL
      if (param%lrotation .and. ldlmag) ncols = ncols + 1 ! cb_dLmag
      if (param%lrigid_rotation) ncols = ncols + 1 ! cb_attitude
      if (param%nfacet_state > 0) ncols = ncols + 1
      if (param%lfigure_response) ncols = ncols + 1 ! cb_deformation
      if (param%lfigure_core) ncols = ncols + 1 ! cb_core_rot
      if (lenergy_cols) ncols = ncols + 11 ! KE_orbit..GMescape, L_orbit, L_rot, L_escape

      call schema%init(ncols, "build_frames_schema")
      c = 0
      c = c + 1; call schema%set_col(c, "frame_id",  ARROW_INT64)
      c = c + 1; call schema%set_col(c, "time",      s_type)
      c = c + 1; call schema%set_col(c, "npl",       ARROW_INT32)
      c = c + 1; call schema%set_col(c, "ntp",       ARROW_INT32)
      c = c + 1; call schema%set_col(c, "pl_offset", ARROW_INT64)
      c = c + 1; call schema%set_col(c, "tp_offset", ARROW_INT64)
      if (param%lmtiny_pl) then
         c = c + 1; call schema%set_col(c, "nplm", ARROW_INT32)
      end if
      do k = 1, size(addon_cols)
         c = c + 1; call schema%set_col(c, trim(addon_cols(k)), merge(ARROW_INT64, ARROW_INT32, addon_bits(k) == 64))
      end do
      c = c + 1; call schema%set_col(c, "cb_id",     ARROW_INT32)
      c = c + 1; call schema%set_col(c, "cb_Gmass",  s_type)
      c = c + 1; call schema%set_col(c, "cb_mass",   s_type)
      c = c + 1; call schema%set_col(c, "cb_radius", s_type)
      if (ldensity) then
         c = c + 1; call schema%set_col(c, "cb_density", s_type)
      end if
      c = c + 1; call schema%set_col(c, "cb_rb",     v3_type, NDIM)
      c = c + 1; call schema%set_col(c, "cb_vb",     v3_type, NDIM)
      c = c + 1; call schema%set_col(c, "cb_j2rp2",  s_type)
      c = c + 1; call schema%set_col(c, "cb_j4rp4",  s_type)
      if (param%lenergy .or. param%lclose) then
         c = c + 1; call schema%set_col(c, "cb_GM0", s_type)
         c = c + 1; call schema%set_col(c, "cb_dGM", s_type)
         c = c + 1; call schema%set_col(c, "cb_R0",  s_type)
         c = c + 1; call schema%set_col(c, "cb_dR",  s_type)
      end if
      if (param%lrotation) then
         c = c + 1; call schema%set_col(c, "cb_Ip",       v3_type, NDIM)
         c = c + 1; call schema%set_col(c, "cb_rot",      v3_type, NDIM)
         c = c + 1; call schema%set_col(c, "cb_rotphase", s_type)
         c = c + 1; call schema%set_col(c, "cb_L0",       v3_type, NDIM)
         c = c + 1; call schema%set_col(c, "cb_dL",       v3_type, NDIM)
         ! The change in the length of the spin, kept apart from cb_dL (see swiftest_obl_keep_cb_spin_length)
         if (ldlmag) then
            c = c + 1; call schema%set_col(c, "cb_dLmag",    s_type)
         end if
      end if
      ! The attitude quaternion of a central body that rotates as a rigid body (NaN if it does not)
      if (param%lrigid_rotation) then
         c = c + 1; call schema%set_col(c, "cb_attitude", v3_type, 4)
      end if
      if (param%nfacet_state > 0) then
         c = c + 1; call schema%set_col(c, "facet_state", v3_type, param%nfacet_state)
      end if
      ! The deformation of a central body whose figure responds, as the massive bodies' "deformation" (NaN if it does not)
      if (param%lfigure_response) then
         c = c + 1; call schema%set_col(c, "cb_deformation", v3_type, figure_deformation_size(param%nfigure_mode))
      end if
      ! The angular velocity of the fluid core of the central body, as the massive bodies' "core_rot" (NaN if it has none)
      if (param%lfigure_core) then
         c = c + 1; call schema%set_col(c, "cb_core_rot", v3_type, NDIM)
      end if
      if (lenergy_cols) then
         c = c + 1; call schema%set_col(c, "KE_orbit",     s_type)
         c = c + 1; call schema%set_col(c, "KE_rot",       s_type)
         c = c + 1; call schema%set_col(c, "PE",           s_type)
         c = c + 1; call schema%set_col(c, "BE",           s_type)
         c = c + 1; call schema%set_col(c, "TE",           s_type)
         c = c + 1; call schema%set_col(c, "E_collisions", s_type)
         c = c + 1; call schema%set_col(c, "E_untracked",  s_type)
         c = c + 1; call schema%set_col(c, "GMescape",     s_type)
         c = c + 1; call schema%set_col(c, "L_orbit",      v3_type, NDIM)
         c = c + 1; call schema%set_col(c, "L_rot",        v3_type, NDIM)
         c = c + 1; call schema%set_col(c, "L_escape",     v3_type, NDIM)
      end if
   end subroutine build_frames_schema


   subroutine build_conservation_schema(schema, param, lsplit, lpe_ext)
      !! author: David A. Minton
      !!
      !! Schema of conservation.arrows: one row per output frame with the nbody_system's energy, angular momentum, and mass
      !! totals, and the accumulated changes from collisions and escapes
      implicit none
      type(arrow_schema), intent(inout) :: schema
         !! Schema to build
      class(swiftest_parameters), intent(in) :: param
         !! Current run configuration parameters
      logical, intent(in) :: lsplit
         !! Whether to include dE_numerical and dE_modeled (see swiftest_storage%larrow_energy_split)
      logical, intent(in) :: lpe_ext
         !! Whether to include PE_external_perturbers in a run with external perturbers (see swiftest_storage%larrow_pe_ext)
      integer(I4B) :: s_type, v3_type, c

      call arrow_float_types(param%out_type, s_type, v3_type)
      ! A run with external perturbers also has the potential energy in their field (issue #288)
      call schema%init(14_I4B + merge(2_I4B, 0_I4B, lsplit) + merge(1_I4B, 0_I4B, param%lext_pert .and. lpe_ext), &
                       "build_conservation_schema")
      c = 0
      c = c + 1; call schema%set_col(c, "frame_id",     ARROW_INT64)
      c = c + 1; call schema%set_col(c, "time",         s_type)
      c = c + 1; call schema%set_col(c, "KE_orbit",     s_type)
      c = c + 1; call schema%set_col(c, "KE_rot",       s_type)
      c = c + 1; call schema%set_col(c, "PE",           s_type)
      c = c + 1; call schema%set_col(c, "BE",           s_type)
      c = c + 1; call schema%set_col(c, "TE",           s_type)
      c = c + 1; call schema%set_col(c, "E_collisions", s_type)
      c = c + 1; call schema%set_col(c, "E_untracked",  s_type)
      c = c + 1; call schema%set_col(c, "GMescape",     s_type)
      c = c + 1; call schema%set_col(c, "GMbodies",     s_type)
      c = c + 1; call schema%set_col(c, "L_orbit",      v3_type, NDIM)
      c = c + 1; call schema%set_col(c, "L_rot",        v3_type, NDIM)
      c = c + 1; call schema%set_col(c, "L_escape",     v3_type, NDIM)
      if (lsplit) then
         c = c + 1; call schema%set_col(c, "dE_numerical", s_type)
         c = c + 1; call schema%set_col(c, "dE_modeled",   s_type)
      end if
      if (param%lext_pert .and. lpe_ext) then
         c = c + 1; call schema%set_col(c, "PE_external_perturbers", s_type)
      end if
   end subroutine build_conservation_schema


   subroutine build_ledger_schema(schema, param)
      !! author: David A. Minton
      !!
      !! Schema of ledger.arrows: one row per output frame and ledger entry, with the energy, angular momentum, and mass
      !! the entry's process has changed since the start of the run. The layout does not depend on which processes a run
      !! has, so restarts that add or drop one keep a single schema
      implicit none
      type(arrow_schema), intent(inout) :: schema
         !! Schema to build
      class(swiftest_parameters), intent(in) :: param
         !! Current run configuration parameters
      integer(I4B) :: s_type, v3_type, c

      call arrow_float_types(param%out_type, s_type, v3_type)
      call schema%init(6_I4B, "build_ledger_schema")
      c = 0
      c = c + 1; call schema%set_col(c, "frame_id", ARROW_INT64)
      c = c + 1; call schema%set_col(c, "time",     s_type)
      c = c + 1; call schema%set_col(c, "name",     ARROW_UTF8)
      c = c + 1; call schema%set_col(c, "E",        s_type)
      c = c + 1; call schema%set_col(c, "L",        v3_type, NDIM)
      c = c + 1; call schema%set_col(c, "GM",       s_type)
   end subroutine build_ledger_schema


   subroutine build_run_state_schema(schema, lgrid)
      !! author: David A. Minton
      !!
      !! Schema of run_state.arrows: one row per output frame with what a run needs, besides the frame itself, to restart
      !! from that frame exactly: whether the next step starts with a full kick, whether the conservation values have yet
      !! to be computed, the state of the random number generator (its size followed by its values, as the SEED
      !! parameter is written), and the step and the origin of the grid of steps it was taken on. The time is always
      !! double precision, to find the frame exactly. Output written before the step was recorded lacks the last two
      !! (lgrid false), and a run that continues it goes on without them.
      implicit none
      type(arrow_schema), intent(inout) :: schema
         !! Schema to build
      logical,            intent(in)    :: lgrid
         !! Whether to include the step and the origin of its grid

      call schema%init(merge(7_I4B, 5_I4B, lgrid), "build_run_state_schema")
      call schema%set_col(1, "frame_id",    ARROW_INT64)
      call schema%set_col(2, "time",        ARROW_FLOAT64)
      call schema%set_col(3, "firstkick",   ARROW_INT32)
      call schema%set_col(4, "firstenergy", ARROW_INT32)
      call schema%set_col(5, "rng_state",   ARROW_UTF8)
      if (lgrid) then
         call schema%set_col(6, "dt",    ARROW_FLOAT64)
         call schema%set_col(7, "tgrid", ARROW_FLOAT64)
      end if
   end subroutine build_run_state_schema


   subroutine build_ext_pert_schema(schema, param)
      !! author: David A. Minton
      !!
      !! Schema of ext_pert_states.arrows: for each output frame of a run with external perturbers, one row per
      !! perturber with its id in the external perturber simulation, G*mass, radius, and position and velocity relative
      !! to this run's central body at the frame's time, interpolated across the child's step as the forces are. The
      !! time is always double precision, as in run_state.arrows.
      implicit none
      type(arrow_schema),         intent(inout) :: schema
         !! Schema to build
      class(swiftest_parameters), intent(in)    :: param
         !! Current run configuration parameters
      integer(I4B) :: s_type, v3_type, c

      call arrow_float_types(param%out_type, s_type, v3_type)
      call schema%init(7_I4B, "build_ext_pert_schema")
      c = 0
      c = c + 1; call schema%set_col(c, "frame_id", ARROW_INT64)
      c = c + 1; call schema%set_col(c, "time",     ARROW_FLOAT64)
      c = c + 1; call schema%set_col(c, "id",       ARROW_INT32)
      c = c + 1; call schema%set_col(c, "Gmass",    s_type)
      c = c + 1; call schema%set_col(c, "radius",   s_type)
      c = c + 1; call schema%set_col(c, "rh",       v3_type, NDIM)
      c = c + 1; call schema%set_col(c, "vh",       v3_type, NDIM)
   end subroutine build_ext_pert_schema


   subroutine dump_ext_pert_states(system_history, nf, frame0, outdir, param)
      !! author: David A. Minton
      !!
      !! Appends the external perturbers' states recorded with each buffered frame to ext_pert_states.arrows
      implicit none
      class(swiftest_storage),    intent(in) :: system_history
         !! Stored snapshot history of the nbody system
      integer(I4B),               intent(in) :: nf
         !! Number of buffered frames
      integer(I8B),               intent(in) :: frame0
         !! Frame id of the first buffered frame
      character(len=*),           intent(in) :: outdir
         !! Output directory
      class(swiftest_parameters), intent(in) :: param
         !! Current run configuration parameters
      type(arrow_schema) :: schema
      type(arrow_writer) :: writer
      character(len=:), allocatable :: rpath
      integer(I4B) :: iframe, n, k, j
      integer(I8B), dimension(:), allocatable :: e_fid
      integer(I4B), dimension(:), allocatable :: e_id
      real(DP), dimension(:), allocatable :: e_time, e_Gmass, e_radius
      real(DP), dimension(:,:), allocatable :: e_rh, e_vh
      logical :: lexists

      n = 0
      do iframe = 1, nf
         select type(snap => system_history%frame(iframe)%item)
         class is (swiftest_nbody_system)
            if (allocated(snap%ext_pert)) n = n + snap%ext_pert%npert
         end select
      end do
      if (n == 0) return

      allocate(e_fid(n), e_id(n), e_time(n), e_Gmass(n), e_radius(n), e_rh(NDIM, n), e_vh(NDIM, n))
      j = 0
      do iframe = 1, nf
         select type(snap => system_history%frame(iframe)%item)
         class is (swiftest_nbody_system)
            if (.not. allocated(snap%ext_pert)) cycle
            associate(ep => snap%ext_pert)
               do k = 1, ep%npert
                  j = j + 1
                  e_fid(j) = frame0 + int(iframe - 1, I8B)
                  e_time(j) = snap%t
                  e_id(j) = ep%id(k)
                  e_Gmass(j) = ep%Gmass(k)
                  e_radius(j) = ep%radius(k)
                  e_rh(:, j) = ep%rbeg(:, k)
                  e_vh(:, j) = ep%vbeg(:, k)
               end do
            end associate
         end select
      end do

      rpath = join_path(outdir, "ext_pert_states.arrows")
      inquire(file=rpath, exist=lexists)
      call build_ext_pert_schema(schema, param)
      call writer%open(rpath, schema, lappend=lexists, call_identifier="dump ext_pert_states.arrows")
      call writer%begin_batch(int(n, I8B), "dump ext_pert_states.arrows")
      call writer%set_col(1, e_fid,    "dump ext_pert_states.arrows")
      call writer%set_col(2, e_time,   "dump ext_pert_states.arrows")
      call writer%set_col(3, e_id,     "dump ext_pert_states.arrows")
      call writer%set_col(4, e_Gmass,  "dump ext_pert_states.arrows")
      call writer%set_col(5, e_radius, "dump ext_pert_states.arrows")
      call writer%set_col(6, e_rh,     "dump ext_pert_states.arrows")
      call writer%set_col(7, e_vh,     "dump ext_pert_states.arrows")
      call writer%write_batch("dump ext_pert_states.arrows")
      call writer%close("dump ext_pert_states.arrows")

      return
   end subroutine dump_ext_pert_states


   subroutine read_conservation_row(reader, nbody_system, row, call_identifier)
      !! author: David A. Minton
      !!
      !! Reads the conservation values of one row of the open stream's current batch into an nbody_system. Columns the
      !! stream does not have leave their values unchanged.
      implicit none
      type(arrow_reader),           intent(inout) :: reader
         !! Reader of conservation.arrows with the batch holding `row` loaded
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object that receives the values
      integer(I8B),                 intent(in)    :: row
         !! Row index within the current batch
      character(len=*),             intent(in)    :: call_identifier
         !! Identifier of the caller for error messages
      real(DP), dimension(:), allocatable :: r_buf
      real(DP), dimension(:,:), allocatable :: v_buf

      allocate(r_buf(reader%current_nrows), v_buf(NDIM, reader%current_nrows))
      call get_scalar("KE_orbit",     nbody_system%ke_orbit)
      call get_scalar("KE_rot",       nbody_system%ke_rot)
      call get_scalar("PE",           nbody_system%pe)
      call get_scalar("PE_external_perturbers", nbody_system%pe_ext)
      call get_scalar("BE",           nbody_system%be)
      call get_scalar("TE",           nbody_system%te)
      call get_scalar("E_collisions", nbody_system%E_collisions)
      call get_scalar("E_untracked",  nbody_system%E_untracked)
      call get_scalar("GMescape",     nbody_system%GMescape)
      call get_scalar("GMbodies",     nbody_system%GMbodies)
      call get_vector("L_orbit",      nbody_system%L_orbit)
      call get_vector("L_rot",        nbody_system%L_rot)
      call get_vector("L_escape",     nbody_system%L_escape)
      ! The output holds the central body's spin energy at the start, which ke_rot and te leave out (see ke_rot_cb0)
      nbody_system%ke_rot = nbody_system%ke_rot - cb_spin_energy0(nbody_system)
      nbody_system%te = nbody_system%te - cb_spin_energy0(nbody_system)
   contains
      subroutine get_scalar(name, val)
         !! author: David A. Minton
         !!
         !! Reads one scalar column's value at `row` into `val`, if the stream has the column.
         implicit none
         character(len=*), intent(in) :: name
            !! Column name
         real(DP), intent(inout) :: val
            !! Value to set; left unchanged when the column is missing
         if (.not. reader%has_col(name)) return
         call reader%get_col(name, r_buf, call_identifier // " " // name)
         val = r_buf(row)
      end subroutine get_scalar
      subroutine get_vector(name, val)
         !! author: David A. Minton
         !!
         !! Reads one 3-vector column's value at `row` into `val`, if the stream has the column.
         implicit none
         character(len=*), intent(in) :: name
            !! Column name
         real(DP), dimension(NDIM), intent(inout) :: val
            !! Vector to set; left unchanged when the column is missing
         if (.not. reader%has_col(name)) return
         call reader%get_col(name, v_buf, call_identifier // " " // name)
         val(:) = v_buf(:, row)
      end subroutine get_vector
   end subroutine read_conservation_row


   subroutine read_conservation_at(dataset_dir, t, dt, lfrom_end, nbody_system, call_identifier)
      !! author: David A. Minton
      !!
      !! Reads the conservation values and ledger entries recorded at time t from conservation.arrows and ledger.arrows.
      !! Values with no record at t (for instance, when the run did not track energy then) are left unchanged.
      implicit none
      character(len=*),             intent(in)    :: dataset_dir
         !! Arrow dataset directory
      real(DP),                     intent(in)    :: t, dt
         !! Time to read and step size (sets the time-matching tolerance)
      logical,                      intent(in)    :: lfrom_end
         !! Search from the end of the stream (for times near the end of the run)
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object that receives the values
      character(len=*),             intent(in)    :: call_identifier
         !! Identifier of the caller for error messages
      type(arrow_reader) :: reader
      character(len=:), allocatable :: fpath
      integer(I8B) :: nbatches, b, row
      integer(I4B) :: ncols
      real(DP) :: found_t
      logical :: lexists, lfound

      fpath = join_path(dataset_dir, "conservation.arrows")
      inquire(file=fpath, exist=lexists)
      if (lexists) then
         call reader%open(fpath, nbatches, ncols, call_identifier // " conservation")
         if (nbatches > 0_I8B) then
            call find_time_row(reader, t, dt, b, row, found_t, lfrom_end=lfrom_end, lfound=lfound)
            if (lfound .and. abs(found_t - t) <= time_tol(t, dt)) then
               call read_conservation_row(reader, nbody_system, row, call_identifier // " conservation")
            end if
         end if
         call reader%close()
      end if
      call read_ledger_at(dataset_dir, t, dt, nbody_system, call_identifier)
   end subroutine read_conservation_at


   subroutine read_ledger_at(dataset_dir, t, dt, nbody_system, call_identifier)
      !! author: David A. Minton
      !!
      !! Reads the ledger rows recorded at time t from ledger.arrows into the matching entries of an nbody_system. Entries
      !! with no row at t keep their values.
      implicit none
      character(len=*),             intent(in)    :: dataset_dir
         !! Arrow dataset directory
      real(DP),                     intent(in)    :: t, dt
         !! Time to read and step size (sets the time-matching tolerance)
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object whose ledger entries receive the values
      character(len=*),             intent(in)    :: call_identifier
         !! Identifier of the caller for error messages
      type(arrow_reader) :: reader
      character(len=:), allocatable :: fpath
      integer(I8B) :: nbatches, nrows, b, r
      integer(I4B) :: ncols, k
      real(DP) :: tol
      real(DP), dimension(:), allocatable :: t_col, e_col, gm_col
      real(DP), dimension(:,:), allocatable :: l_col
      character(len=NAMELEN), dimension(:), allocatable :: names
      logical :: lexists

      if (.not. allocated(nbody_system%ledger)) return
      fpath = join_path(dataset_dir, "ledger.arrows")
      inquire(file=fpath, exist=lexists)
      if (.not. lexists) return
      tol = time_tol(t, dt)

      call reader%open(fpath, nbatches, ncols, call_identifier // " ledger")
      ! A frame's rows are written together, in one batch. Search from the end: restarts read times near it
      do b = nbatches, 1_I8B, -1_I8B
         call reader%read_batch(b, nrows, call_identifier // " ledger")
         if (nrows <= 0_I8B) cycle
         allocate(t_col(nrows))
         call reader%get_col("time", t_col, call_identifier // " ledger time")
         if (all(abs(t_col(:) - t) > tol)) then
            if (time_dir(dt) * (t_col(nrows) - t) < -tol) then
               deallocate(t_col)
               exit
            end if
            deallocate(t_col)
            cycle
         end if
         allocate(names(nrows), e_col(nrows), gm_col(nrows), l_col(NDIM, nrows))
         call reader%get_col("name", names,  call_identifier // " ledger name")
         call reader%get_col("E",    e_col,  call_identifier // " ledger E")
         call reader%get_col("L",    l_col,  call_identifier // " ledger L")
         call reader%get_col("GM",   gm_col, call_identifier // " ledger GM")
         do r = 1_I8B, nrows
            if (abs(t_col(r) - t) > tol) cycle
            k = nbody_system%get_ledger_id(trim(names(r)))
            if (k == 0) cycle
            nbody_system%ledger(k)%E = e_col(r)
            nbody_system%ledger(k)%L(:) = l_col(:, r)
            nbody_system%ledger(k)%GM = gm_col(r)
         end do
         deallocate(t_col, names, e_col, gm_col, l_col)
         exit
      end do
      call reader%close()
   end subroutine read_ledger_at


   subroutine truncate_by_time(fpath, tcut, tol, call_identifier, dt)
      !! author: David A. Minton
      !!
      !! Removes the rows of a stream with a time column from the first one at or after tcut - tol to the end. The rows
      !! must be in the order of the run: of decreasing time in a backward run, where "after" means earlier.
      implicit none
      character(len=*), intent(in) :: fpath, call_identifier
         !! Path of the stream file (nothing is done if it does not exist), and identifier of the caller for error messages
      real(DP),         intent(in) :: tcut, tol
         !! Cut time and time-matching tolerance
      real(DP),         intent(in), optional :: dt
         !! Step size of the run, whose sign gives the direction of time (default: forward)
      type(arrow_reader) :: reader
      integer(I8B) :: nbatches, nrows, b, r, keep
      integer(I4B) :: ncols
      real(DP) :: tdir
      real(DP), dimension(:), allocatable :: t_col
      logical :: lexists

      inquire(file=fpath, exist=lexists)
      if (.not. lexists) return
      tdir = 1.0_DP
      if (present(dt)) tdir = time_dir(dt)
      keep = 0_I8B
      call reader%open(fpath, nbatches, ncols, call_identifier)
      outer: do b = 1_I8B, nbatches
         call reader%read_batch(b, nrows, call_identifier)
         if (nrows <= 0_I8B) cycle
         allocate(t_col(nrows))
         call reader%get_col("time", t_col, call_identifier)
         do r = 1_I8B, nrows
            if (tdir * (t_col(r) - tcut) >= -tol) then
               deallocate(t_col)
               exit outer
            end if
            keep = keep + 1_I8B
         end do
         deallocate(t_col)
      end do outer
      call reader%close()
      call arrow_io_truncate_rows(fpath, keep, call_identifier)
   end subroutine truncate_by_time


   subroutine swiftest_arrow_truncate_by_frame_id(fpath, keep_frames, call_identifier)
      !! author: David A. Minton
      !!
      !! Removes the rows of a stream from the first one whose frame_id is keep_frames or more to the end, so that only the
      !! rows of the first keep_frames frames (frame_id 0 to keep_frames - 1) remain. The rows must be in frame order; a
      !! frame may have any number of them. Nothing is done if the stream does not exist. Add-ons cut their streams back
      !! this way on a restart (swiftest_addon%prepare_restart_output).
      implicit none
      character(len=*), intent(in) :: fpath, call_identifier
         !! Path of the stream file, and identifier of the caller for error messages
      integer(I8B),     intent(in) :: keep_frames
         !! Number of frames to keep
      type(arrow_reader) :: reader
      integer(I8B) :: nbatches, nrows, b, r, keep
      integer(I4B) :: ncols
      integer(I8B), dimension(:), allocatable :: id_col
      logical :: lexists

      inquire(file=fpath, exist=lexists)
      if (.not. lexists) return
      keep = 0_I8B
      call reader%open(fpath, nbatches, ncols, call_identifier)
      if (.not. reader%has_col("frame_id")) then
         call reader%close()
         write(ERROR_UNIT, *) trim(call_identifier) // ": " // trim(fpath) // " has no frame_id column"
         call base_util_exit(FAILURE)
      end if
      outer: do b = 1_I8B, nbatches
         call reader%read_batch(b, nrows, call_identifier)
         if (nrows <= 0_I8B) cycle
         allocate(id_col(nrows))
         call reader%get_col("frame_id", id_col, call_identifier)
         do r = 1_I8B, nrows
            if (id_col(r) >= keep_frames) then
               deallocate(id_col)
               exit outer
            end if
            keep = keep + 1_I8B
         end do
         deallocate(id_col)
      end do outer
      call reader%close()
      call arrow_io_truncate_rows(fpath, keep, call_identifier)
   end subroutine swiftest_arrow_truncate_by_frame_id


   function stream_has_column(fpath, name, call_identifier) result(lhas)
      !! author: David A. Minton
      !!
      !! Whether the stream file at fpath exists and its schema has the column name.
      implicit none
      character(len=*), intent(in) :: fpath, name, call_identifier
         !! Path of the stream file, column name, and identifier of the caller for error messages
      logical :: lhas
         !! True when the file exists and has the column
      type(arrow_reader) :: reader
      integer(I8B) :: nbatches
      integer(I4B) :: ncols

      inquire(file=fpath, exist=lhas)
      if (.not. lhas) return
      call reader%open(fpath, nbatches, ncols, call_identifier)
      lhas = reader%has_col(name)
      call reader%close()
   end function stream_has_column


   subroutine addon_frame_columns(nbody_system, names, nbits)
      !! author: David A. Minton
      !!
      !! The integer columns that the system's add-ons add to frames.arrows, in the order of the add-ons
      !! (swiftest_addon%frame_columns).
      implicit none
      class(swiftest_nbody_system),                      intent(in)  :: nbody_system
         !! Swiftest nbody system object
      character(len=NAMELEN), dimension(:), allocatable, intent(out) :: names
         !! Column names
      integer(I4B),           dimension(:), allocatable, intent(out) :: nbits
         !! Width of each column, 32 or 64 bits
      character(len=NAMELEN), dimension(:), allocatable :: slot_names
      integer(I4B),           dimension(:), allocatable :: slot_bits
      integer(I4B) :: i

      allocate(names(0), nbits(0))
      if (.not. allocated(nbody_system%addons)) return
      do i = 1, size(nbody_system%addons)
         call nbody_system%addons(i)%item%frame_columns(slot_names, slot_bits)
         names = [names, slot_names]
         nbits = [nbits, slot_bits]
      end do
   end subroutine addon_frame_columns


   pure function ledger_names_of(nbody_system) result(names)
      !! author: David A. Minton
      !!
      !! Names of the ledger entries of an nbody_system, in order (an empty array if it has none). An entry without a name
      !! was retired once the run was set up (see swiftest_facet_radiation_resolve) and is left out.
      implicit none
      class(swiftest_nbody_system), target, intent(in) :: nbody_system
         !! Swiftest nbody system object
      character(len=NAMELEN), dimension(:), allocatable :: names
         !! Ledger entry names

      if (allocated(nbody_system%ledger)) then
         names = pack(nbody_system%ledger(:)%name, len_trim(nbody_system%ledger(:)%name) > 0)
      else
         allocate(names(0))
      end if
   end function ledger_names_of




   subroutine build_tp_frames_schema(schema, param)
      !! author: David A. Minton
      !!
      !! Schema of the per-image tp_frames shards of Coarray runs: frame id, time, test particle count, and offset into
      !! the image's tp_states shard.
      implicit none
      type(arrow_schema), intent(inout) :: schema
         !! Schema to build
      class(swiftest_parameters), intent(in) :: param
         !! Current run configuration parameters
      integer(I4B) :: s_type, v3_type

      call arrow_float_types(param%out_type, s_type, v3_type)
      call schema%init(4_I4B, "build_tp_frames_schema")
      call schema%set_col(1_I4B, "frame_id",  ARROW_INT64)
      call schema%set_col(2_I4B, "time",      s_type)
      call schema%set_col(3_I4B, "ntp",       ARROW_INT32)
      call schema%set_col(4_I4B, "tp_offset", ARROW_INT64)
   end subroutine build_tp_frames_schema


   subroutine build_pl_schema(schema, param, ldensity, pl)
      !! author: David A. Minton
      !!
      !! Schema of pl_states.arrows: one row per massive body per output frame. Columns for positions/velocities,
      !! orbital elements, radius, GR pseudovelocity, and rotation depend on the run options. With pl, the extra per-body
      !! state values of its type (see nextra_state) follow the standard columns.
      implicit none
      type(arrow_schema), intent(inout) :: schema
         !! Schema to build
      class(swiftest_parameters), intent(in) :: param
         !! Current run configuration parameters
      logical, intent(in) :: ldensity
         !! Whether to include the density next to the radius (see swiftest_storage%larrow_density)
      class(swiftest_pl), optional, intent(in) :: pl
         !! Massive body object whose type supplies any extra state columns
      integer(I4B) :: s_type, v3_type, ncols, c, k, nextra
      logical :: lxv, lel

      call arrow_float_types(param%out_type, s_type, v3_type)
      lxv = (param%out_form == "XV") .or. (param%out_form == "XVEL")
      lel = (param%out_form == "EL") .or. (param%out_form == "XVEL")

      ncols = 5 ! id, status, Gmass, mass, rhill
      if (param%lclose) ncols = ncols + 1
      if (param%lclose .and. ldensity) ncols = ncols + 1
      if (lxv) then
         ncols = ncols + 2
         if (param%lgr_pseudovel) ncols = ncols + 1
      end if
      if (lel) ncols = ncols + 11
      if (param%lrotation) ncols = ncols + 2
      if (param%lrigid_rotation) ncols = ncols + 1 ! q
      if (param%lfigure_response) ncols = ncols + 1 ! deformation
      if (param%lfigure_core) ncols = ncols + 1 ! core_rot
      if (param%lyarkovsky .and. (param%iyarkovsky_model == YARKOVSKY_MODEL_VOKROUHLICKY)) ncols = ncols + 1 ! thermal_state
      nextra = 0
      if (present(pl)) nextra = pl%nextra_state()
      ncols = ncols + nextra

      call schema%init(ncols, "build_pl_schema")
      c = 0
      c = c + 1; call schema%set_col(c, "id",     ARROW_INT32)
      c = c + 1; call schema%set_col(c, "status", ARROW_INT32)
      c = c + 1; call schema%set_col(c, "Gmass",  s_type)
      c = c + 1; call schema%set_col(c, "mass",   s_type)
      c = c + 1; call schema%set_col(c, "rhill",  s_type)
      if (param%lclose) then
         c = c + 1; call schema%set_col(c, "radius", s_type)
         if (ldensity) then
            c = c + 1; call schema%set_col(c, "density", s_type)
         end if
      end if
      if (lxv) then
         c = c + 1; call schema%set_col(c, "rh", v3_type, NDIM)
         c = c + 1; call schema%set_col(c, "vh", v3_type, NDIM)
         if (param%lgr_pseudovel) then
            c = c + 1; call schema%set_col(c, "gr_pseudo_vh", v3_type, NDIM)
         end if
      end if
      if (lel) then
         c = c + 1; call schema%set_col(c, "a",     s_type)
         c = c + 1; call schema%set_col(c, "e",     s_type)
         c = c + 1; call schema%set_col(c, "inc",   s_type)
         c = c + 1; call schema%set_col(c, "capom", s_type)
         c = c + 1; call schema%set_col(c, "omega", s_type)
         c = c + 1; call schema%set_col(c, "capm",  s_type)
         c = c + 1; call schema%set_col(c, "varpi", s_type)
         c = c + 1; call schema%set_col(c, "lam",   s_type)
         c = c + 1; call schema%set_col(c, "f",     s_type)
         c = c + 1; call schema%set_col(c, "cape",  s_type)
         c = c + 1; call schema%set_col(c, "capf",  s_type)
      end if
      if (param%lrotation) then
         c = c + 1; call schema%set_col(c, "Ip",  v3_type, NDIM)
         c = c + 1; call schema%set_col(c, "rot", v3_type, NDIM)
      end if
      ! The attitude quaternion of the bodies that rotate as rigid bodies (NaN for the others)
      if (param%lrigid_rotation) then
         c = c + 1; call schema%set_col(c, "attitude", v3_type, 4)
      end if
      ! The deformation of the figures that respond: the equilibrium response E, then each relaxation mode X_i, each as xx,
      ! yy, zz, xy, xz, yz, then the spin E was taken at and the spin angular momentum of the mantle when the modes last
      ! relaxed (figure_deformation; NaN for the others)
      if (param%lfigure_response) then
         c = c + 1; call schema%set_col(c, "deformation", v3_type, figure_deformation_size(param%nfigure_mode))
      end if
      ! The angular velocity of the fluid core of a body whose figure responds, in the inertial frame (NaN for none)
      if (param%lfigure_core) then
         c = c + 1; call schema%set_col(c, "core_rot", v3_type, NDIM)
      end if
      ! The thermal state of the Yarkovsky force, which a restart needs (THERMAL_U - 1 + YARKOVSKY_NLAYER values per body)
      if (param%lyarkovsky .and. (param%iyarkovsky_model == YARKOVSKY_MODEL_VOKROUHLICKY)) then
         c = c + 1; call schema%set_col(c, "thermal_state", v3_type, THERMAL_U - 1 + param%yarkovsky_nlayer)
      end if
      do k = 1, nextra
         c = c + 1; call schema%set_col(c, pl%extra_state_name(k), s_type)
      end do
   end subroutine build_pl_schema


   subroutine build_tp_schema(schema, param)
      !! author: David A. Minton
      !!
      !! Schema of tp_states.arrows: one row per test particle per output frame. Columns for positions/velocities,
      !! orbital elements, and GR pseudovelocity depend on the run options.
      implicit none
      type(arrow_schema), intent(inout) :: schema
         !! Schema to build
      class(swiftest_parameters), intent(in) :: param
         !! Current run configuration parameters
      integer(I4B) :: s_type, v3_type, ncols, c
      logical :: lxv, lel

      call arrow_float_types(param%out_type, s_type, v3_type)
      lxv = (param%out_form == "XV") .or. (param%out_form == "XVEL")
      lel = (param%out_form == "EL") .or. (param%out_form == "XVEL")

      ncols = 2 ! id, status
      if (lxv) then
         ncols = ncols + 2
         if (param%lgr_pseudovel) ncols = ncols + 1
      end if
      if (lel) ncols = ncols + 11
      if (param%ltp_physical) ncols = ncols + 3 ! radius, density, rot
      if (param%ltp_migration) ncols = ncols + 1 ! tau_a
      if (param%ltp_physical .and. (param%lyarkovsky .and. (param%iyarkovsky_model == YARKOVSKY_MODEL_VOKROUHLICKY))) ncols = ncols + 1 ! thermal_state

      call schema%init(ncols, "build_tp_schema")
      c = 0
      c = c + 1; call schema%set_col(c, "id",     ARROW_INT32)
      c = c + 1; call schema%set_col(c, "status", ARROW_INT32)
      if (lxv) then
         c = c + 1; call schema%set_col(c, "rh", v3_type, NDIM)
         c = c + 1; call schema%set_col(c, "vh", v3_type, NDIM)
         if (param%lgr_pseudovel) then
            c = c + 1; call schema%set_col(c, "gr_pseudo_vh", v3_type, NDIM)
         end if
      end if
      if (lel) then
         c = c + 1; call schema%set_col(c, "a",     s_type)
         c = c + 1; call schema%set_col(c, "e",     s_type)
         c = c + 1; call schema%set_col(c, "inc",   s_type)
         c = c + 1; call schema%set_col(c, "capom", s_type)
         c = c + 1; call schema%set_col(c, "omega", s_type)
         c = c + 1; call schema%set_col(c, "capm",  s_type)
         c = c + 1; call schema%set_col(c, "varpi", s_type)
         c = c + 1; call schema%set_col(c, "lam",   s_type)
         c = c + 1; call schema%set_col(c, "f",     s_type)
         c = c + 1; call schema%set_col(c, "cape",  s_type)
         c = c + 1; call schema%set_col(c, "capf",  s_type)
      end if
      ! The physical properties of test particles, for the non-gravitational forces (when any test particle has them)
      if (param%ltp_physical) then
         c = c + 1; call schema%set_col(c, "radius",  s_type)
         c = c + 1; call schema%set_col(c, "density", s_type)
         c = c + 1; call schema%set_col(c, "rot",     v3_type, NDIM)
      end if
      ! The migration timescale of test particles (when any test particle has one)
      if (param%ltp_migration) then
         c = c + 1; call schema%set_col(c, "tau_a",   s_type)
      end if
      ! The thermal state of the Yarkovsky force (see build_pl_schema)
      if (param%ltp_physical .and. (param%lyarkovsky .and. (param%iyarkovsky_model == YARKOVSKY_MODEL_VOKROUHLICKY))) then
         c = c + 1; call schema%set_col(c, "thermal_state", v3_type, THERMAL_U - 1 + param%yarkovsky_nlayer)
      end if
   end subroutine build_tp_schema


   subroutine build_bodies_schema(schema, param)
      !! author: David A. Minton
      !!
      !! Schema of bodies.arrows: one row per body in the genealogy registry, with its identity, origin, and discard
      !! records, plus Yarkovsky and tidal properties when those are enabled.
      implicit none
      type(arrow_schema), intent(inout) :: schema
         !! Schema to build
      class(swiftest_parameters), intent(in) :: param
         !! Current run configuration parameters
      integer(I4B) :: s_type, v3_type, ncols, c

      call arrow_float_types(param%out_type, s_type, v3_type)
      ncols = 16
      if (param%lbyorp) ncols = ncols + 1
      if (param%lthermal_pl .or. param%ltp_physical) ncols = ncols + 5
      if (param%ltides) ncols = ncols + 3

      call schema%init(ncols, "build_bodies_schema")
      c = 0
      c = c + 1; call schema%set_col(c, "id",                   ARROW_INT32)
      c = c + 1; call schema%set_col(c, "name",                 ARROW_UTF8)
      c = c + 1; call schema%set_col(c, "particle_type",        ARROW_UTF8)
      c = c + 1; call schema%set_col(c, "status",               ARROW_UTF8)
      c = c + 1; call schema%set_col(c, "parent_id",            ARROW_INT32)
      c = c + 1; call schema%set_col(c, "origin_collision_id",  ARROW_INT32)
      c = c + 1; call schema%set_col(c, "origin_type",          ARROW_UTF8)
      c = c + 1; call schema%set_col(c, "origin_time",          s_type)
      c = c + 1; call schema%set_col(c, "origin_rh",            v3_type, NDIM)
      c = c + 1; call schema%set_col(c, "origin_vh",            v3_type, NDIM)
      c = c + 1; call schema%set_col(c, "discard_collision_id", ARROW_INT32)
      c = c + 1; call schema%set_col(c, "discard_body_id",      ARROW_INT32)
      c = c + 1; call schema%set_col(c, "discard_time",         s_type)
      c = c + 1; call schema%set_col(c, "discard_rh",           v3_type, NDIM)
      c = c + 1; call schema%set_col(c, "discard_vh",           v3_type, NDIM)
      c = c + 1; call schema%set_col(c, "luminosity",           s_type)
      if (param%lbyorp) then
         c = c + 1; call schema%set_col(c, "byorp_accel",           s_type)
      end if
      if (param%lthermal_pl .or. param%ltp_physical) then
         c = c + 1; call schema%set_col(c, "albedo",     s_type)
         c = c + 1; call schema%set_col(c, "emissivity", s_type)
         c = c + 1; call schema%set_col(c, "rot_k",      s_type)
         c = c + 1; call schema%set_col(c, "gamma",      s_type)
         c = c + 1; call schema%set_col(c, "heat_capacity", s_type)
      end if
      if (param%ltides) then
         c = c + 1; call schema%set_col(c, "k2", s_type)
         c = c + 1; call schema%set_col(c, "Q",  s_type)
         c = c + 1; call schema%set_col(c, "tidal_time_lag", s_type)
      end if
   end subroutine build_bodies_schema


   subroutine build_collisions_schema(schema, param)
      !! author: David A. Minton
      !!
      !! Schema of collisions.arrows: one row per collision with its regime, energy loss, and offsets into
      !! collision_bodies.arrows, plus before/after energy and angular momentum when energy is tracked.
      implicit none
      type(arrow_schema), intent(inout) :: schema
         !! Schema to build
      class(swiftest_parameters), intent(in) :: param
         !! Current run configuration parameters
      integer(I4B) :: s_type, v3_type, ncols, c

      call arrow_float_types(param%out_type, s_type, v3_type)
      ncols = 8
      if (param%lenergy) ncols = ncols + 14

      call schema%init(ncols, "build_collisions_schema")
      c = 0
      c = c + 1; call schema%set_col(c, "collision_id",  ARROW_INT32)
      c = c + 1; call schema%set_col(c, "time",          s_type)
      c = c + 1; call schema%set_col(c, "regime",        ARROW_UTF8)
      c = c + 1; call schema%set_col(c, "Qloss",         s_type)
      c = c + 1; call schema%set_col(c, "n_before",      ARROW_INT32)
      c = c + 1; call schema%set_col(c, "before_offset", ARROW_INT64)
      c = c + 1; call schema%set_col(c, "n_after",       ARROW_INT32)
      c = c + 1; call schema%set_col(c, "after_offset",  ARROW_INT64)
      if (param%lenergy) then
         c = c + 1; call schema%set_col(c, "KE_orbit_before", s_type)
         c = c + 1; call schema%set_col(c, "KE_orbit_after",  s_type)
         c = c + 1; call schema%set_col(c, "KE_rot_before",   s_type)
         c = c + 1; call schema%set_col(c, "KE_rot_after",    s_type)
         c = c + 1; call schema%set_col(c, "PE_before",       s_type)
         c = c + 1; call schema%set_col(c, "PE_after",        s_type)
         c = c + 1; call schema%set_col(c, "BE_before",       s_type)
         c = c + 1; call schema%set_col(c, "BE_after",        s_type)
         c = c + 1; call schema%set_col(c, "TE_before",       s_type)
         c = c + 1; call schema%set_col(c, "TE_after",        s_type)
         c = c + 1; call schema%set_col(c, "L_orbit_before",  v3_type, NDIM)
         c = c + 1; call schema%set_col(c, "L_orbit_after",   v3_type, NDIM)
         c = c + 1; call schema%set_col(c, "L_rot_before",    v3_type, NDIM)
         c = c + 1; call schema%set_col(c, "L_rot_after",     v3_type, NDIM)
      end if
   end subroutine build_collisions_schema


   subroutine build_coll_bodies_schema(schema, param)
      !! author: David A. Minton
      !!
      !! Schema of collision_bodies.arrows: one row per body in a collision's before or after stage.
      implicit none
      type(arrow_schema), intent(inout) :: schema
         !! Schema to build
      class(swiftest_parameters), intent(in) :: param
         !! Current run configuration parameters
      integer(I4B) :: s_type, v3_type, ncols, c

      call arrow_float_types(param%out_type, s_type, v3_type)
      ncols = 9
      if (param%lrotation) ncols = ncols + 2

      call schema%init(ncols, "build_coll_bodies_schema")
      c = 0
      c = c + 1; call schema%set_col(c, "collision_id",  ARROW_INT32)
      c = c + 1; call schema%set_col(c, "stage",         ARROW_INT32)
      c = c + 1; call schema%set_col(c, "id",            ARROW_INT32)
      c = c + 1; call schema%set_col(c, "name",          ARROW_UTF8)
      c = c + 1; call schema%set_col(c, "particle_type", ARROW_UTF8)
      c = c + 1; call schema%set_col(c, "Gmass",         s_type)
      c = c + 1; call schema%set_col(c, "radius",        s_type)
      c = c + 1; call schema%set_col(c, "rh",            v3_type, NDIM)
      c = c + 1; call schema%set_col(c, "vh",            v3_type, NDIM)
      if (param%lrotation) then
         c = c + 1; call schema%set_col(c, "Ip",  v3_type, NDIM)
         c = c + 1; call schema%set_col(c, "rot", v3_type, NDIM)
      end if
   end subroutine build_coll_bodies_schema


   subroutine build_closest_schema(schema, param)
      !! author: David A. Minton
      !!
      !! Schema of closest_encounters.arrows: one row per encounter pair at closest approach, with the state of
      !! both bodies.
      implicit none
      type(arrow_schema), intent(inout) :: schema
         !! Schema to build
      class(swiftest_parameters), intent(in) :: param
         !! Current run configuration parameters
      integer(I4B) :: s_type, v3_type, ncols, c

      call arrow_float_types(param%out_type, s_type, v3_type)
      ncols = 11
      if (param%lclose) ncols = ncols + 2
      if (param%lrotation) ncols = ncols + 4

      call schema%init(ncols, "build_closest_schema")
      c = 0
      c = c + 1; call schema%set_col(c, "time",   s_type)
      c = c + 1; call schema%set_col(c, "iloop",  ARROW_INT64)
      c = c + 1; call schema%set_col(c, "id1",    ARROW_INT32)
      c = c + 1; call schema%set_col(c, "id2",    ARROW_INT32)
      c = c + 1; call schema%set_col(c, "d_min",  s_type)
      c = c + 1; call schema%set_col(c, "r1",     v3_type, NDIM)
      c = c + 1; call schema%set_col(c, "v1",     v3_type, NDIM)
      c = c + 1; call schema%set_col(c, "r2",     v3_type, NDIM)
      c = c + 1; call schema%set_col(c, "v2",     v3_type, NDIM)
      c = c + 1; call schema%set_col(c, "Gmass1", s_type)
      c = c + 1; call schema%set_col(c, "Gmass2", s_type)
      if (param%lclose) then
         c = c + 1; call schema%set_col(c, "radius1", s_type)
         c = c + 1; call schema%set_col(c, "radius2", s_type)
      end if
      if (param%lrotation) then
         c = c + 1; call schema%set_col(c, "Ip1",  v3_type, NDIM)
         c = c + 1; call schema%set_col(c, "rot1", v3_type, NDIM)
         c = c + 1; call schema%set_col(c, "Ip2",  v3_type, NDIM)
         c = c + 1; call schema%set_col(c, "rot2", v3_type, NDIM)
      end if
   end subroutine build_closest_schema


   subroutine build_enc_frames_schema(schema, param)
      !! author: David A. Minton
      !!
      !! Schema of encounter_frames.arrows: one row per encounter snapshot with its time, loop counter, body
      !! counts, and offsets into the encounter state streams.
      implicit none
      type(arrow_schema), intent(inout) :: schema
         !! Schema to build
      class(swiftest_parameters), intent(in) :: param
         !! Current run configuration parameters
      integer(I4B) :: s_type, v3_type

      call arrow_float_types(param%out_type, s_type, v3_type)
      call schema%init(8_I4B, "build_enc_frames_schema")
      call schema%set_col(1_I4B, "enc_frame_id", ARROW_INT64)
      call schema%set_col(2_I4B, "time",         s_type)
      call schema%set_col(3_I4B, "iloop",        ARROW_INT64)
      call schema%set_col(4_I4B, "irec",         ARROW_INT32)
      call schema%set_col(5_I4B, "npl",          ARROW_INT32)
      call schema%set_col(6_I4B, "ntp",          ARROW_INT32)
      call schema%set_col(7_I4B, "pl_offset",    ARROW_INT64)
      call schema%set_col(8_I4B, "tp_offset",    ARROW_INT64)
   end subroutine build_enc_frames_schema


   subroutine build_enc_pl_schema(schema, param)
      !! author: David A. Minton
      !!
      !! Schema of encounter_pl_states.arrows: one row per massive body per encounter snapshot.
      implicit none
      type(arrow_schema), intent(inout) :: schema
         !! Schema to build
      class(swiftest_parameters), intent(in) :: param
         !! Current run configuration parameters
      integer(I4B) :: s_type, v3_type, ncols, c

      call arrow_float_types(param%out_type, s_type, v3_type)
      ncols = 4
      if (param%lclose) ncols = ncols + 1
      if (param%lrotation) ncols = ncols + 2

      call schema%init(ncols, "build_enc_pl_schema")
      c = 0
      c = c + 1; call schema%set_col(c, "id",    ARROW_INT32)
      c = c + 1; call schema%set_col(c, "Gmass", s_type)
      c = c + 1; call schema%set_col(c, "rh",    v3_type, NDIM)
      c = c + 1; call schema%set_col(c, "vh",    v3_type, NDIM)
      if (param%lclose) then
         c = c + 1; call schema%set_col(c, "radius", s_type)
      end if
      if (param%lrotation) then
         c = c + 1; call schema%set_col(c, "Ip",  v3_type, NDIM)
         c = c + 1; call schema%set_col(c, "rot", v3_type, NDIM)
      end if
   end subroutine build_enc_pl_schema


   subroutine build_enc_tp_schema(schema, param)
      !! author: David A. Minton
      !!
      !! Schema of encounter_tp_states.arrows: one row per test particle per encounter snapshot.
      implicit none
      type(arrow_schema), intent(inout) :: schema
         !! Schema to build
      class(swiftest_parameters), intent(in) :: param
         !! Current run configuration parameters
      integer(I4B) :: s_type, v3_type

      call arrow_float_types(param%out_type, s_type, v3_type)
      call schema%init(3_I4B, "build_enc_tp_schema")
      call schema%set_col(1_I4B, "id", ARROW_INT32)
      call schema%set_col(2_I4B, "rh", v3_type, NDIM)
      call schema%set_col(3_I4B, "vh", v3_type, NDIM)
   end subroutine build_enc_tp_schema


   subroutine write_c_lm_arrow(filepath, c_lm, figures)
      !! author: David A. Minton
      !!
      !! Writes spherical harmonic coefficients to an Arrow stream with one row per (sign, l, m) entry: those of the central
      !! body (c_lm), or those of the massive bodies with a field (figures), with the body's id on each row. Nothing is
      !! written when there are none.
      implicit none
      character(len=*), intent(in) :: filepath
         !! Path of the output stream file
      real(DP), dimension(:,:,:), intent(in), optional :: c_lm
         !! Spherical harmonic coefficients of the central body, indexed (m + 1, l + 1, sign index)
      type(swiftest_figure), dimension(:), intent(in), optional :: figures
         !! Fields of the massive bodies
      type(arrow_schema) :: schema
      type(arrow_writer) :: writer
      integer(I4B) :: k, ncols, idx
      integer(I8B) :: nrows
      integer(I4B), dimension(:), allocatable :: id_col, sign_col, l_col, m_col
      real(DP), dimension(:), allocatable :: val_col

      nrows = 0_I8B
      if (present(c_lm)) nrows = size(c_lm, kind=I8B)
      if (present(figures)) then
         ! A figure that only responds to its spin and the tides has no field
         do k = 1, size(figures)
            if (allocated(figures(k)%c_lm)) nrows = nrows + size(figures(k)%c_lm, kind=I8B)
         end do
      end if
      if (nrows <= 0_I8B) return

      allocate(id_col(nrows), sign_col(nrows), l_col(nrows), m_col(nrows), val_col(nrows))
      idx = 0
      if (present(c_lm)) call add_rows(c_lm, 0)
      if (present(figures)) then
         do k = 1, size(figures)
            if (allocated(figures(k)%c_lm)) call add_rows(figures(k)%c_lm, figures(k)%id)
         end do
      end if

      ncols = merge(5_I4B, 4_I4B, present(figures))
      call schema%init(ncols, "write_c_lm_arrow")
      call schema%set_col(1_I4B, "sign_idx", ARROW_INT32)
      call schema%set_col(2_I4B, "l",        ARROW_INT32)
      call schema%set_col(3_I4B, "m",        ARROW_INT32)
      call schema%set_col(4_I4B, "c_lm",     ARROW_FLOAT64)
      if (present(figures)) call schema%set_col(5_I4B, "id", ARROW_INT32)
      call writer%open(filepath, schema, lappend=.false., call_identifier="write_c_lm_arrow")
      call writer%begin_batch(nrows, "write_c_lm_arrow")
      call writer%set_col(1_I4B, sign_col, "write_c_lm_arrow")
      call writer%set_col(2_I4B, l_col,    "write_c_lm_arrow")
      call writer%set_col(3_I4B, m_col,    "write_c_lm_arrow")
      call writer%set_col(4_I4B, val_col,  "write_c_lm_arrow")
      if (present(figures)) call writer%set_col(5_I4B, id_col, "write_c_lm_arrow")
      call writer%write_batch("write_c_lm_arrow")
      call writer%close("write_c_lm_arrow")
      call schema%destroy()

   contains

      subroutine add_rows(c, id)
         !! author: David A. Minton
         !!
         !! Append the rows of one set of coefficients
         implicit none
         real(DP), dimension(:,:,:), intent(in) :: c  !! Coefficients, indexed (m + 1, l + 1, sign index)
         integer(I4B),               intent(in) :: id !! Identifier of the body
         integer(I4B) :: im, il, isgn

         do isgn = 1, size(c, 3)
            do il = 1, size(c, 2)
               do im = 1, size(c, 1)
                  idx = idx + 1
                  id_col(idx)   = id
                  sign_col(idx) = isgn
                  l_col(idx)    = il - 1
                  m_col(idx)    = im - 1
                  val_col(idx)  = c(im, il, isgn)
               end do
            end do
         end do
      end subroutine add_rows

   end subroutine write_c_lm_arrow


   pure function figure_mode_count(nbody_system) result(nmode)
      !! author: David A. Minton
      !!
      !! The largest number of relaxation modes of any figure that responds, which sets the width of the mode columns of
      !! figures.arrows and of the deformation columns of the frames (#291)
      implicit none
      class(swiftest_nbody_system), intent(in) :: nbody_system !! Swiftest nbody system object
      integer(I4B)                             :: nmode        !! Largest number of modes of any responding figure
      integer(I4B) :: k

      nmode = 0
      if (.not. allocated(nbody_system%figures)) return
      do k = 1, size(nbody_system%figures)
         if (nbody_system%figures(k)%lresponse) nmode = max(nmode, size(nbody_system%figures(k)%mode_love))
      end do
   end function figure_mode_count


   pure integer(I4B) function figure_deformation_size(nmode) result(n)
      !! author: David A. Minton
      !!
      !! The number of components of the deformation of a figure as the frames save it (figure_deformation), for nmode modes
      implicit none
      integer(I4B), intent(in) :: nmode !! Number of modes the columns hold

      n = 6 * (nmode + 1) + 2 * NDIM
   end function figure_deformation_size


   pure function figure_deformation(fig, nmode) result(v)
      !! author: David A. Minton
      !!
      !! The deformation of a figure that responds as the frames save it: its equilibrium response E and then each of its
      !! relaxation modes X_i, six components (rigid_body_tensor_six) apiece, padded with NaN to nmode modes, then the angular
      !! velocity E was taken at (spin_eq), which the kicks take the change of its instantaneous part from, and last the
      !! spin angular momentum of the mantle when the modes last relaxed (l_response), which the next relaxation takes the
      !! turn of the kick that ends its step from
      implicit none
      type(swiftest_figure), intent(in) :: fig   !! The figure
      integer(I4B),          intent(in) :: nmode !! Number of modes the columns hold
      real(DP), dimension(figure_deformation_size(nmode)) :: v !! E, the modes X_i, spin_eq, then l_response
      integer(I4B) :: i, n

      v(:) = ieee_value(0.0_DP, IEEE_QUIET_NAN)
      v(1:6) = rigid_body_tensor_six(fig%equilibrium)
      do i = 1, size(fig%viscous, 3)
         v(6 * i + 1:6 * i + 6) = rigid_body_tensor_six(fig%viscous(:, :, i))
      end do
      n = 6 * (nmode + 1)
      if (fig%lspin_eq) v(n + 1:n + NDIM) = fig%spin_eq(:)
      if (fig%ll_response) v(n + NDIM + 1:n + 2 * NDIM) = fig%l_response(:)
   end function figure_deformation


   subroutine set_figure_deformation(fig, v, nmode)
      !! author: David A. Minton
      !!
      !! Restores the deformation of a figure from the components that figure_deformation saved, which a restart continues.
      !! Leaves it to start afresh if they do not hold all of its modes. Frames written before the spin of E was saved hold
      !! the tensors and no more, and those written before l_response was saved hold no l_response; what is missing is taken
      !! from the body's state at the start (the first relaxation then takes no turn of the kick).
      implicit none
      type(swiftest_figure),  intent(inout) :: fig   !! The figure
      real(DP), dimension(:), intent(in)    :: v     !! Saved components
      integer(I4B),           intent(in)    :: nmode !! Number of modes the columns hold
      integer(I4B) :: i, n

      n = 6 * (size(fig%mode_love) + 1)
      if (size(v) < n) return
      if (any(ieee_is_nan(v(1:n)))) return
      fig%equilibrium = rigid_body_tensor_nine(v(1:6))
      fig%lequilibrium = .true.
      do i = 1, size(fig%mode_love)
         fig%viscous(:, :, i) = rigid_body_tensor_nine(v(6 * i + 1:6 * i + 6))
      end do
      fig%lviscous = .true.
      n = 6 * (nmode + 1)
      if (size(v) >= n + NDIM) then
         if (.not. any(ieee_is_nan(v(n + 1:n + NDIM)))) then
            fig%spin_eq(:) = v(n + 1:n + NDIM)
            fig%lspin_eq = .true.
         end if
      end if
      if (size(v) >= n + 2 * NDIM) then
         if (.not. any(ieee_is_nan(v(n + NDIM + 1:n + 2 * NDIM)))) then
            fig%l_response(:) = v(n + NDIM + 1:n + 2 * NDIM)
            fig%ll_response = .true.
         end if
      end if
   end subroutine set_figure_deformation


   subroutine write_figures_arrow(filepath, nbody_system)
      !! author: David A. Minton
      !!
      !! Writes the parameters of the figures that respond to their spin and the tides (#291): one row per body id with its
      !! elastic Love number, the Love number, time and frictional yield of each relaxation mode (padded with NaN to the most
      !! modes of any figure), its frozen inertia tensor and its fluid core, which a restart reads back
      implicit none
      character(len=*),             intent(in) :: filepath     !! Path of the output stream file
      class(swiftest_nbody_system), intent(in) :: nbody_system !! Swiftest nbody system object
      type(arrow_schema) :: schema
      type(arrow_writer) :: writer
      integer(I4B) :: k, n, nmode, m, s_type, v3_type
      integer(I4B), dimension(:), allocatable :: id_col
      real(DP), dimension(:), allocatable :: ke_col, core_col, kc_col
      real(DP), dimension(:,:), allocatable :: love_col, time_col, yield_col, frozen_col

      n = count(nbody_system%figures(:)%lresponse)
      if (n == 0) return
      nmode = figure_mode_count(nbody_system)
      allocate(id_col(n), ke_col(n), love_col(nmode, n), time_col(nmode, n), yield_col(nmode, n), frozen_col(6, n), &
               core_col(n), kc_col(n))
      love_col(:, :) = ieee_value(0.0_DP, IEEE_QUIET_NAN)
      time_col(:, :) = ieee_value(0.0_DP, IEEE_QUIET_NAN)
      yield_col(:, :) = ieee_value(0.0_DP, IEEE_QUIET_NAN)
      n = 0
      do k = 1, size(nbody_system%figures)
         associate(fig => nbody_system%figures(k))
            if (.not. fig%lresponse) cycle
            n = n + 1
            m = size(fig%mode_love)
            id_col(n) = fig%id
            ke_col(n) = fig%k2_elastic
            love_col(1:m, n) = fig%mode_love(:)
            time_col(1:m, n) = fig%mode_time(:)
            yield_col(1:m, n) = fig%mode_yield(:)
            frozen_col(:, n) = rigid_body_tensor_six(fig%frozen)
            core_col(n) = fig%core_inertia
            kc_col(n) = fig%core_friction
         end associate
      end do
      ! Always in double precision, as a restart needs these exactly
      call arrow_float_types("ARROW_DOUBLE", s_type, v3_type)
      call schema%init(8_I4B, "write_figures_arrow")
      call schema%set_col(1_I4B, "id",              ARROW_INT32)
      call schema%set_col(2_I4B, "k2_elastic",      s_type)
      call schema%set_col(3_I4B, "k2_mode",         v3_type, nmode)
      call schema%set_col(4_I4B, "relaxation_time", v3_type, nmode)
      call schema%set_col(5_I4B, "frozen_inertia",  v3_type, 6)
      call schema%set_col(6_I4B, "core_inertia",    s_type)
      call schema%set_col(7_I4B, "core_friction",   s_type)
      call schema%set_col(8_I4B, "friction_yield",  v3_type, nmode)
      call writer%open(filepath, schema, lappend=.false., call_identifier="write_figures_arrow")
      call writer%begin_batch(int(n, I8B), "write_figures_arrow")
      call writer%set_col(1_I4B, id_col,     "write_figures_arrow")
      call writer%set_col(2_I4B, ke_col,     "write_figures_arrow")
      call writer%set_col(3_I4B, love_col,   "write_figures_arrow")
      call writer%set_col(4_I4B, time_col,   "write_figures_arrow")
      call writer%set_col(5_I4B, frozen_col, "write_figures_arrow")
      call writer%set_col(6_I4B, core_col,   "write_figures_arrow")
      call writer%set_col(7_I4B, kc_col,     "write_figures_arrow")
      call writer%set_col(8_I4B, yield_col,  "write_figures_arrow")
      call writer%write_batch("write_figures_arrow")
      call writer%close("write_figures_arrow")
      call schema%destroy()
   end subroutine write_figures_arrow


   subroutine read_figures_arrow(filepath, nbody_system, param)
      !! author: David A. Minton
      !!
      !! Reads the parameters of the figures that respond (write_figures_arrow) into the figures of the bodies, adding a
      !! figure for a body without a field. A row whose modes are all NaN does not respond. A frozen tensor of NaN is not
      !! known yet, and is worked out at the start.
      implicit none
      character(len=*),             intent(in)    :: filepath     !! Path of the stream file
      class(swiftest_nbody_system), intent(inout) :: nbody_system !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param        !! Current run configuration parameters
      type(arrow_reader) :: reader
      type(swiftest_figure), dimension(:), allocatable :: grown
      logical :: lexists
      logical, dimension(:), allocatable :: lmode
      integer(I8B) :: nbatches, nrows, b, r
      integer(I4B) :: ncols, k, n, nmode, m
      integer(I4B), dimension(:), allocatable :: id_col
      real(DP), dimension(:), allocatable :: ke_col, core_col, kc_col
      real(DP), dimension(:,:), allocatable :: love_col, time_col, yield_col, frozen_col
      logical :: lcore, lyield

      inquire(file=filepath, exist=lexists)
      if (.not. lexists) return
      call reader%open(filepath, nbatches, ncols, "read_figures_arrow")
      if (.not. reader%has_col("k2_mode", list_size=nmode)) then
         write(ERROR_UNIT, '(A)') "Error in figures.arrows: no k2_mode column"
         call base_util_exit(FAILURE, param%display_unit)
      end if
      lcore = reader%has_col("core_inertia")
      lyield = reader%has_col("friction_yield")
      do b = 1_I8B, nbatches
         call reader%read_batch(b, nrows, "read_figures_arrow")
         if (nrows <= 0_I8B) cycle
         allocate(id_col(nrows), ke_col(nrows), love_col(nmode, nrows), time_col(nmode, nrows), frozen_col(6, nrows))
         allocate(core_col(nrows), kc_col(nrows), yield_col(nmode, nrows))
         yield_col(:, :) = 0.0_DP
         if (lyield) call reader%get_col("friction_yield", yield_col, "read_figures_arrow")
         core_col(:) = 0.0_DP
         kc_col(:) = 0.0_DP
         if (lcore) then
            call reader%get_col("core_inertia",  core_col, "read_figures_arrow")
            call reader%get_col("core_friction", kc_col,   "read_figures_arrow")
         end if
         call reader%get_col("id",              id_col,     "read_figures_arrow")
         call reader%get_col("k2_elastic",      ke_col,     "read_figures_arrow")
         call reader%get_col("k2_mode",         love_col,   "read_figures_arrow")
         call reader%get_col("relaxation_time", time_col,   "read_figures_arrow")
         call reader%get_col("frozen_inertia",  frozen_col, "read_figures_arrow")
         do r = 1_I8B, nrows
            lmode = .not. ieee_is_nan(love_col(:, r))
            m = count(lmode)
            if (m == 0) cycle
            if (any(lmode(m + 1:)) .or. any(ieee_is_nan(time_col(1:m, r))) .or. any(love_col(1:m, r) < 0.0_DP) &
                .or. any(time_col(1:m, r) < 0.0_DP) .or. (ke_col(r) < 0.0_DP) &
                .or. (.not. (ke_col(r) + sum(love_col(1:m, r)) > 0.0_DP))) then
               write(ERROR_UNIT, '(A)') "Error in figures.arrows: a figure that responds needs k2_elastic >= 0 and modes " // &
                                       "with k2_mode >= 0 and relaxation_time >= 0, with a fluid Love number above 0"
               call base_util_exit(FAILURE, param%display_unit)
            end if
            where (ieee_is_nan(yield_col(1:m, r))) yield_col(1:m, r) = 0.0_DP
            if (any(yield_col(1:m, r) < 0.0_DP) .or. any((yield_col(1:m, r) > 0.0_DP) .and. (time_col(1:m, r) > 0.0_DP))) &
            then
               write(ERROR_UNIT, '(A)') "Error in figures.arrows: a mode that slips by friction needs friction_yield > 0 and " // &
                                       "no relaxation_time"
               call base_util_exit(FAILURE, param%display_unit)
            end if
            if ((core_col(r) < 0.0_DP) .or. (kc_col(r) < 0.0_DP)) then
               write(ERROR_UNIT, '(A)') "Error in figures.arrows: a fluid core needs core_inertia >= 0 and core_friction >= 0"
               call base_util_exit(FAILURE, param%display_unit)
            end if
            k = 0
            if (allocated(nbody_system%figures)) k = findloc(nbody_system%figures(:)%id, id_col(r), dim=1)
            if (k == 0) then
               n = 0
               if (allocated(nbody_system%figures)) n = size(nbody_system%figures)
               allocate(grown(n + 1))
               if (n > 0) grown(1:n) = nbody_system%figures(1:n)
               call move_alloc(grown, nbody_system%figures)
               k = n + 1
               nbody_system%figures(k)%id = id_col(r)
            end if
            associate(fig => nbody_system%figures(k))
               fig%lresponse = .true.
               fig%k2_elastic = ke_col(r)
               fig%mode_love = love_col(1:m, r)
               fig%mode_time = time_col(1:m, r)
               fig%mode_yield = yield_col(1:m, r)
               fig%k2_fluid = fig%k2_elastic + sum(fig%mode_love)
               if (allocated(fig%viscous)) deallocate(fig%viscous)
               allocate(fig%viscous(NDIM, NDIM, m), source=0.0_DP)
               fig%lfrozen = .not. any(ieee_is_nan(frozen_col(:, r)))
               if (fig%lfrozen) fig%frozen = rigid_body_tensor_nine(frozen_col(:, r))
               fig%core_inertia = core_col(r)
               fig%core_friction = kc_col(r)
            end associate
            ! The central body keeps its core itself, as its field and spin are its own
            if (id_col(r) == 0) then
               nbody_system%cb%core_inertia = core_col(r)
               nbody_system%cb%core_friction = kc_col(r)
            end if
            param%lfigure_response = .true.
            param%nfigure_mode = max(param%nfigure_mode, m)
            if (core_col(r) > 0.0_DP) param%lfigure_core = .true.
         end do
         deallocate(id_col, ke_col, love_col, time_col, yield_col, frozen_col, core_col, kc_col)
      end do
      call reader%close()
   end subroutine read_figures_arrow


   subroutine read_pl_c_lm_arrow(filepath, nbody_system)
      !! author: David A. Minton
      !!
      !! Reads the spherical harmonic coefficients of the massive bodies with a field from an Arrow stream written by
      !! `write_c_lm_arrow` with figures (#291): one set per body id. Leaves the system without any if the file does not
      !! exist.
      implicit none
      character(len=*), intent(in) :: filepath
         !! Path of the stream file
      class(swiftest_nbody_system), intent(inout) :: nbody_system
         !! Swiftest nbody system object that receives the fields
      type(arrow_reader) :: reader
      logical :: lexists
      integer(I8B) :: nbatches, nrows, b, r
      integer(I4B) :: ncols, k, nfig
      integer(I4B), dimension(:), allocatable :: id_col, sign_col, l_col, m_col, ids, lmax
      real(DP), dimension(:), allocatable :: val_col

      if (allocated(nbody_system%figures)) deallocate(nbody_system%figures)
      inquire(file=filepath, exist=lexists)
      if (.not. lexists) return
      call reader%open(filepath, nbatches, ncols, "read_pl_c_lm_arrow")

      ! The ids, and the size of each one's set
      nfig = 0
      allocate(ids(0), lmax(0))
      do b = 1_I8B, nbatches
         call reader%read_batch(b, nrows, "read_pl_c_lm_arrow")
         if (nrows <= 0_I8B) cycle
         allocate(id_col(nrows), l_col(nrows), m_col(nrows))
         call reader%get_col("id", id_col, "read_pl_c_lm_arrow")
         call reader%get_col("l",  l_col,  "read_pl_c_lm_arrow")
         call reader%get_col("m",  m_col,  "read_pl_c_lm_arrow")
         do r = 1_I8B, nrows
            k = findloc(ids, id_col(r), dim=1)
            if (k == 0) then
               ids = [ids, id_col(r)]
               lmax = [lmax, 0]
               nfig = nfig + 1
               k = nfig
            end if
            lmax(k) = max(lmax(k), l_col(r) + 1, m_col(r) + 1)
         end do
         deallocate(id_col, l_col, m_col)
      end do
      if (nfig == 0) then
         call reader%close()
         return
      end if

      allocate(nbody_system%figures(nfig))
      do k = 1, nfig
         nbody_system%figures(k)%id = ids(k)
         allocate(nbody_system%figures(k)%c_lm(lmax(k), lmax(k), 2))
         nbody_system%figures(k)%c_lm(:,:,:) = 0.0_DP
      end do
      do b = 1_I8B, nbatches
         call reader%read_batch(b, nrows, "read_pl_c_lm_arrow")
         if (nrows <= 0_I8B) cycle
         allocate(id_col(nrows), sign_col(nrows), l_col(nrows), m_col(nrows), val_col(nrows))
         call reader%get_col("id",       id_col,   "read_pl_c_lm_arrow")
         call reader%get_col("sign_idx", sign_col, "read_pl_c_lm_arrow")
         call reader%get_col("l",        l_col,    "read_pl_c_lm_arrow")
         call reader%get_col("m",        m_col,    "read_pl_c_lm_arrow")
         call reader%get_col("c_lm",     val_col,  "read_pl_c_lm_arrow")
         do r = 1_I8B, nrows
            if (sign_col(r) < 1 .or. sign_col(r) > 2 .or. l_col(r) < 0 .or. m_col(r) < 0) cycle
            k = findloc(ids, id_col(r), dim=1)
            nbody_system%figures(k)%c_lm(m_col(r) + 1, l_col(r) + 1, sign_col(r)) = val_col(r)
         end do
         deallocate(id_col, sign_col, l_col, m_col, val_col)
      end do
      call reader%close()

      return
   end subroutine read_pl_c_lm_arrow


   subroutine read_c_lm_arrow(filepath, cb, param)
      !! author: David A. Minton
      !!
      !! Reads the central body's spherical harmonic coefficients from an Arrow stream written by `write_c_lm_arrow`.
      !! Deallocates `cb%c_lm` if the file does not exist, and stops if `c_lm` is combined with nonzero J2 or J4.
      implicit none
      character(len=*), intent(in) :: filepath
         !! Path of the c_lm stream file
      class(swiftest_cb), intent(inout) :: cb
         !! Swiftest central body object that receives `c_lm`
      class(swiftest_parameters), intent(in) :: param
         !! Current run configuration parameters
      type(arrow_reader) :: reader
      logical :: lexists
      integer(I8B) :: nbatches, nrows, b, r
      integer(I4B) :: ncols, l_max, m_max
      integer(I4B), dimension(:), allocatable :: sign_col, l_col, m_col
      real(DP), dimension(:), allocatable :: val_col

      inquire(file=filepath, exist=lexists)
      if (.not. lexists) then
         if (allocated(cb%c_lm)) deallocate(cb%c_lm)
         return
      end if

      call reader%open(filepath, nbatches, ncols, "read_c_lm_arrow")
      if (nbatches <= 0_I8B) then
         call reader%close()
         return
      end if

      l_max = 0
      m_max = 0
      do b = 1_I8B, nbatches
         call reader%read_batch(b, nrows, "read_c_lm_arrow")
         if (nrows <= 0_I8B) cycle
         allocate(l_col(nrows), m_col(nrows))
         call reader%get_col("l", l_col, "read_c_lm_arrow")
         call reader%get_col("m", m_col, "read_c_lm_arrow")
         l_max = max(l_max, maxval(l_col) + 1)
         m_max = max(m_max, maxval(m_col) + 1)
         deallocate(l_col, m_col)
      end do

      if (l_max /= m_max .or. l_max <= 0) then
         call reader%close()
         write(ERROR_UNIT, *) "Error reading Arrow c_lm.arrows: requires l_dim_max = m_dim_max > 0"
         call base_util_exit(FAILURE, param%display_unit)
      end if

      if (allocated(cb%c_lm)) deallocate(cb%c_lm)
      allocate(cb%c_lm(m_max, l_max, 2))
      cb%c_lm = 0.0_DP

      do b = 1_I8B, nbatches
         call reader%read_batch(b, nrows, "read_c_lm_arrow")
         if (nrows <= 0_I8B) cycle
         allocate(sign_col(nrows), l_col(nrows), m_col(nrows), val_col(nrows))
         call reader%get_col("sign_idx", sign_col, "read_c_lm_arrow")
         call reader%get_col("l",        l_col,    "read_c_lm_arrow")
         call reader%get_col("m",        m_col,    "read_c_lm_arrow")
         call reader%get_col("c_lm",     val_col,  "read_c_lm_arrow")
         do r = 1_I8B, nrows
            if (sign_col(r) >= 1 .and. sign_col(r) <= 2 .and. &
                l_col(r) >= 0 .and. l_col(r) < l_max .and. &
                m_col(r) >= 0 .and. m_col(r) < m_max) then
               cb%c_lm(m_col(r) + 1, l_col(r) + 1, sign_col(r)) = val_col(r)
            end if
         end do
         deallocate(sign_col, l_col, m_col, val_col)
      end do
      call reader%close()

      if (abs(cb%j2rp2) > tiny(1.0_DP) .or. abs(cb%j4rp4) > tiny(1.0_DP)) then
         write(ERROR_UNIT, *) "Error reading Arrow dataset: cannot use both c_lm and j2rp2/j4rp4"
         call base_util_exit(FAILURE, param%display_unit)
      end if
   end subroutine read_c_lm_arrow


   subroutine write_bodies_table(filepath, reg, param)
      !! author: David A. Minton
      !!
      !! Writes the body genealogy registry to a bodies table, one row per body sorted by id, replacing the file.
      implicit none
      character(len=*), intent(in) :: filepath
         !! Path of the output stream file
      type(swiftest_body_registry), intent(in) :: reg
         !! Body genealogy registry to write
      class(swiftest_parameters), intent(in) :: param
         !! Current run configuration parameters
      type(arrow_schema) :: schema
      type(arrow_writer) :: writer
      integer(I4B) :: n, i, j, c
      integer(I4B), dimension(:), allocatable :: ind, id_col, parent_col, orig_cid_col, disc_cid_col, disc_bid_col
      character(len=NAMELEN), dimension(:), allocatable :: name_col, ptype_col, stat_col, otype_col
      real(DP), dimension(:), allocatable :: otime_col, dtime_col, alb_col, emis_col, rk_col, gam_col, k2_col, q_col, tlag_col
      real(DP), dimension(:), allocatable :: lum_col, by_col, cp_col
      real(DP), dimension(:,:), allocatable :: orh_col, ovh_col, drh_col, dvh_col

      call build_bodies_schema(schema, param)
      n = reg%n
      if (n <= 0) then
         call init_empty_stream(filepath, schema, "write_bodies_table empty")
         call schema%destroy()
         return
      end if

      call util_sort(reg%id(1:n), ind)
      allocate(id_col(n), parent_col(n), orig_cid_col(n), disc_cid_col(n), disc_bid_col(n))
      allocate(name_col(n), ptype_col(n), stat_col(n), otype_col(n))
      allocate(otime_col(n), dtime_col(n), orh_col(NDIM, n), ovh_col(NDIM, n), drh_col(NDIM, n), dvh_col(NDIM, n))
      allocate(lum_col(n))
      if (param%lbyorp) allocate(by_col(n))
      if (param%lthermal_pl .or. param%ltp_physical) allocate(alb_col(n), emis_col(n), rk_col(n), gam_col(n), &
                                                                cp_col(n))
      if (param%ltides) allocate(k2_col(n), q_col(n), tlag_col(n))

      do i = 1, n
         j = ind(i)
         id_col(i)       = reg%id(j)
         name_col(i)     = trim(adjustl(reg%info(j)%name))
         ptype_col(i)    = trim(adjustl(reg%info(j)%particle_type))
         stat_col(i)     = trim(adjustl(reg%info(j)%status))
         parent_col(i)   = reg%info(j)%parent_id
         orig_cid_col(i) = reg%info(j)%collision_id
         otype_col(i)    = trim(adjustl(reg%info(j)%origin_type))
         otime_col(i)    = reg%info(j)%origin_time
         orh_col(:, i)   = reg%info(j)%origin_rh(:)
         ovh_col(:, i)   = reg%info(j)%origin_vh(:)
         disc_cid_col(i) = reg%info(j)%discard_collision_id
         disc_bid_col(i) = reg%info(j)%discard_body_id
         dtime_col(i)    = reg%info(j)%discard_time
         drh_col(:, i)   = reg%info(j)%discard_rh(:)
         dvh_col(:, i)   = reg%info(j)%discard_vh(:)
         lum_col(i)      = reg%luminosity(j)
         if (param%lbyorp) by_col(i) = reg%byorp_accel(j)
         if (param%lthermal_pl .or. param%ltp_physical) then
            alb_col(i)  = reg%albedo(j)
            emis_col(i) = reg%emissivity(j)
            rk_col(i)   = reg%rot_k(j)
            gam_col(i)  = reg%gamma(j)
            cp_col(i)   = reg%heat_capacity(j)
         end if
         if (param%ltides) then
            k2_col(i) = reg%k2(j)
            q_col(i)  = reg%Q(j)
            tlag_col(i) = reg%tlag(j)
         end if
      end do

      call writer%open(filepath, schema, lappend=.false., call_identifier="write_bodies_table")
      call writer%begin_batch(int(n, I8B), "write_bodies_table")
      c = 0
      c = c + 1; call writer%set_col(c, id_col,       "write_bodies_table")
      c = c + 1; call writer%set_col(c, name_col,     "write_bodies_table")
      c = c + 1; call writer%set_col(c, ptype_col,    "write_bodies_table")
      c = c + 1; call writer%set_col(c, stat_col,     "write_bodies_table")
      c = c + 1; call writer%set_col(c, parent_col,   "write_bodies_table")
      c = c + 1; call writer%set_col(c, orig_cid_col, "write_bodies_table")
      c = c + 1; call writer%set_col(c, otype_col,    "write_bodies_table")
      c = c + 1; call writer%set_col(c, otime_col,    "write_bodies_table")
      c = c + 1; call writer%set_col(c, orh_col,      "write_bodies_table")
      c = c + 1; call writer%set_col(c, ovh_col,      "write_bodies_table")
      c = c + 1; call writer%set_col(c, disc_cid_col, "write_bodies_table")
      c = c + 1; call writer%set_col(c, disc_bid_col, "write_bodies_table")
      c = c + 1; call writer%set_col(c, dtime_col,    "write_bodies_table")
      c = c + 1; call writer%set_col(c, drh_col,      "write_bodies_table")
      c = c + 1; call writer%set_col(c, dvh_col,      "write_bodies_table")
      c = c + 1; call writer%set_col(c, lum_col,      "write_bodies_table")
      if (param%lbyorp) then
         c = c + 1; call writer%set_col(c, by_col,      "write_bodies_table")
      end if
      if (param%lthermal_pl .or. param%ltp_physical) then
         c = c + 1; call writer%set_col(c, alb_col,  "write_bodies_table")
         c = c + 1; call writer%set_col(c, emis_col, "write_bodies_table")
         c = c + 1; call writer%set_col(c, rk_col,   "write_bodies_table")
         c = c + 1; call writer%set_col(c, gam_col,  "write_bodies_table")
         c = c + 1; call writer%set_col(c, cp_col,   "write_bodies_table")
      end if
      if (param%ltides) then
         c = c + 1; call writer%set_col(c, k2_col, "write_bodies_table")
         c = c + 1; call writer%set_col(c, q_col,  "write_bodies_table")
         c = c + 1; call writer%set_col(c, tlag_col, "write_bodies_table")
      end if
      call writer%write_batch("write_bodies_table")
      call writer%close("write_bodies_table")
      call schema%destroy()
   end subroutine write_bodies_table


   subroutine read_bodies_into_registry(filepath, reg, param, t_cut_opt)
      !! author: David A. Minton
      !!
      !! Reads a bodies table into the body genealogy registry, filling defaults for columns the file lacks. With a cut
      !! time, bodies that originate after it are skipped and discards after it are reset to active.
      implicit none
      character(len=*), intent(in) :: filepath
         !! Path of the bodies stream file (nothing is done if it does not exist)
      type(swiftest_body_registry), intent(inout) :: reg
         !! Body genealogy registry that receives the entries
      class(swiftest_parameters), intent(in) :: param
         !! Current run configuration parameters
      real(DP), intent(in), optional :: t_cut_opt
         !! Cut time for restarts
      type(arrow_reader) :: reader
      logical :: lexists, lhas_parent, lhas_ocid, lhas_otype, lhas_otime, lhas_orh, lhas_ovh
      logical :: lhas_dcid, lhas_dbid, lhas_dtime, lhas_drh, lhas_dvh, lhas_stat, lhas_yark, lhas_tides, lhas_tlag, lhas_lum, &
                 lhas_by, &
                 lhas_cp
      integer(I8B) :: nbatches, nrows, b, r
      integer(I4B) :: ncols
      integer(I4B), dimension(:), allocatable :: id_col, parent_col, orig_cid_col, disc_cid_col, disc_bid_col
      character(len=NAMELEN), dimension(:), allocatable :: name_col, ptype_col, stat_col, otype_col
      real(DP), dimension(:), allocatable :: otime_col, dtime_col, alb_col, emis_col, rk_col, gam_col, k2_col, q_col, tlag_col
      real(DP), dimension(:), allocatable :: lum_col, by_col, cp_col
      real(DP), dimension(:,:), allocatable :: orh_col, ovh_col, drh_col, dvh_col
      type(swiftest_particle_info) :: pinfo
      real(DP) :: tol

      inquire(file=filepath, exist=lexists)
      if (.not. lexists) return

      call reader%open(filepath, nbatches, ncols, "read_bodies_into_registry")
      if (nbatches <= 0_I8B) then
         call reader%close()
         return
      end if

      lhas_stat   = reader%has_col("status")
      lhas_parent = reader%has_col("parent_id")
      lhas_ocid   = reader%has_col("origin_collision_id")
      lhas_otype  = reader%has_col("origin_type")
      lhas_otime  = reader%has_col("origin_time")
      lhas_orh    = reader%has_col("origin_rh")
      lhas_ovh    = reader%has_col("origin_vh")
      lhas_dcid   = reader%has_col("discard_collision_id")
      lhas_dbid   = reader%has_col("discard_body_id")
      lhas_dtime  = reader%has_col("discard_time")
      lhas_drh    = reader%has_col("discard_rh")
      lhas_dvh    = reader%has_col("discard_vh")
      lhas_yark   = reader%has_col("albedo") .and. reader%has_col("emissivity") .and. &
                   reader%has_col("rot_k") .and. reader%has_col("gamma")
      lhas_tides  = reader%has_col("k2") .and. reader%has_col("Q")
      lhas_tlag   = reader%has_col("tidal_time_lag")
      lhas_lum    = reader%has_col("luminosity")
      lhas_by    = reader%has_col("byorp_accel")
      lhas_cp     = reader%has_col("heat_capacity")

      tol = 0.0_DP
      if (present(t_cut_opt)) tol = time_tol(t_cut_opt, param%dt)

      do b = 1_I8B, nbatches
         call reader%read_batch(b, nrows, "read_bodies_into_registry")
         if (nrows <= 0_I8B) cycle
         allocate(id_col(nrows), parent_col(nrows), orig_cid_col(nrows), disc_cid_col(nrows), disc_bid_col(nrows))
         allocate(name_col(nrows), ptype_col(nrows), stat_col(nrows), otype_col(nrows))
         allocate(otime_col(nrows), dtime_col(nrows))
         allocate(orh_col(NDIM, nrows), ovh_col(NDIM, nrows), drh_col(NDIM, nrows), dvh_col(NDIM, nrows))
         allocate(alb_col(nrows), emis_col(nrows), rk_col(nrows), gam_col(nrows), k2_col(nrows), q_col(nrows), tlag_col(nrows))
         allocate(lum_col(nrows), by_col(nrows), cp_col(nrows))
         by_col = 0.0_DP; lum_col = 0.0_DP; cp_col = 0.0_DP

         parent_col = -1_I4B; orig_cid_col = 0_I4B; disc_cid_col = 0_I4B; disc_bid_col = -1_I4B
         stat_col = "ACTIVE"; otype_col = "Initial conditions"
         otime_col = param%t0; dtime_col = huge(1.0_DP)
         orh_col = 0.0_DP; ovh_col = 0.0_DP; drh_col = 0.0_DP; dvh_col = 0.0_DP
         alb_col = 0.0_DP; emis_col = 0.0_DP; rk_col = 0.0_DP; gam_col = 0.0_DP; k2_col = 0.0_DP; q_col = 0.0_DP
         tlag_col = 0.0_DP

         call reader%get_col("id",            id_col,    "read_bodies_into_registry")
         call reader%get_col("name",          name_col,  "read_bodies_into_registry")
         call reader%get_col("particle_type", ptype_col, "read_bodies_into_registry")
         if (lhas_stat)   call reader%get_col("status",               stat_col,     "read_bodies_into_registry")
         if (lhas_parent) call reader%get_col("parent_id",            parent_col,   "read_bodies_into_registry")
         if (lhas_ocid)   call reader%get_col("origin_collision_id",  orig_cid_col, "read_bodies_into_registry")
         if (lhas_otype)  call reader%get_col("origin_type",          otype_col,    "read_bodies_into_registry")
         if (lhas_otime)  call reader%get_col("origin_time",          otime_col,    "read_bodies_into_registry")
         if (lhas_orh)    call reader%get_col("origin_rh",            orh_col,      "read_bodies_into_registry")
         if (lhas_ovh)    call reader%get_col("origin_vh",            ovh_col,      "read_bodies_into_registry")
         if (lhas_dcid)   call reader%get_col("discard_collision_id", disc_cid_col, "read_bodies_into_registry")
         if (lhas_dbid)   call reader%get_col("discard_body_id",      disc_bid_col, "read_bodies_into_registry")
         if (lhas_dtime)  call reader%get_col("discard_time",         dtime_col,    "read_bodies_into_registry")
         if (lhas_drh)    call reader%get_col("discard_rh",           drh_col,      "read_bodies_into_registry")
         if (lhas_dvh)    call reader%get_col("discard_vh",           dvh_col,      "read_bodies_into_registry")
         if (lhas_yark) then
            call reader%get_col("albedo",     alb_col,  "read_bodies_into_registry")
            call reader%get_col("emissivity", emis_col, "read_bodies_into_registry")
            call reader%get_col("rot_k",      rk_col,   "read_bodies_into_registry")
            call reader%get_col("gamma",      gam_col,  "read_bodies_into_registry")
         end if
         if (lhas_tides) then
            call reader%get_col("k2", k2_col, "read_bodies_into_registry")
            call reader%get_col("Q",  q_col,  "read_bodies_into_registry")
         end if

         if (lhas_tlag) call reader%get_col("tidal_time_lag", tlag_col, "read_bodies_into_registry")
         if (lhas_lum) call reader%get_col("luminosity", lum_col, "read_bodies_into_registry")
         if (lhas_by) call reader%get_col("byorp_accel", by_col, "read_bodies_into_registry")
         if (lhas_cp) call reader%get_col("heat_capacity", cp_col, "read_bodies_into_registry")

         do r = 1_I8B, nrows
            if (present(t_cut_opt)) then
               ! Bodies made after the cut time (in the direction of the run) do not exist yet; those discarded after it
               ! are active again. huge marks a body never discarded
               if (time_dir(param%dt) * (otime_col(r) - t_cut_opt) > tol) cycle
               if ((dtime_col(r) == huge(1.0_DP)) .or. (time_dir(param%dt) * (dtime_col(r) - t_cut_opt) > tol)) then
                  stat_col(r)     = "ACTIVE"
                  dtime_col(r)    = huge(1.0_DP)
                  drh_col(:, r)   = 0.0_DP
                  dvh_col(:, r)   = 0.0_DP
                  disc_bid_col(r) = -1_I4B
                  disc_cid_col(r) = 0_I4B
               end if
            end if
            call pinfo%set_value(name=name_col(r), particle_type=ptype_col(r), status=stat_col(r), &
                                 origin_type=otype_col(r), origin_time=otime_col(r), collision_id=orig_cid_col(r), &
                                 parent_id=parent_col(r), origin_rh=orh_col(:, r), origin_vh=ovh_col(:, r), &
                                 discard_time=dtime_col(r), discard_rh=drh_col(:, r), discard_vh=dvh_col(:, r), &
                                 discard_body_id=disc_bid_col(r), discard_collision_id=disc_cid_col(r))
            call reg%upsert(id_col(r), pinfo, albedo=alb_col(r), emissivity=emis_col(r), &
                            rot_k=rk_col(r), gamma=gam_col(r), k2=k2_col(r), Q=q_col(r), tlag=tlag_col(r), &
                            luminosity=lum_col(r), heat_capacity=cp_col(r), byorp_accel=by_col(r))
         end do

         deallocate(id_col, parent_col, orig_cid_col, disc_cid_col, disc_bid_col)
         deallocate(name_col, ptype_col, stat_col, otype_col)
         deallocate(otime_col, dtime_col, orh_col, ovh_col, drh_col, dvh_col)
         deallocate(alb_col, emis_col, rk_col, gam_col, k2_col, q_col, tlag_col, lum_col, by_col, cp_col)
      end do

      call reader%close()
   end subroutine read_bodies_into_registry


   subroutine truncate_collision_streams(coll_path, bodies_path, tcut, tol, tdir, keep_bodies, max_cid)
      !! author: David A. Minton
      !!
      !! Cuts a collisions stream and its collision_bodies stream back to the collisions at or before a cut time, and returns
      !! the rows of collision_bodies kept and the largest collision id kept (0 if the stream does not exist).
      implicit none
      character(len=*), intent(in) :: coll_path, bodies_path
         !! Paths of the collisions and collision_bodies streams
      real(DP), intent(in) :: tcut, tol
         !! Cut time and the tolerance for matching it
      real(DP), intent(in) :: tdir
         !! Direction of time of the run (see time_dir)
      integer(I8B), intent(out) :: keep_bodies
         !! Rows of collision_bodies kept
      integer(I4B), intent(out) :: max_cid
         !! Largest collision id kept
      type(arrow_reader) :: reader
      logical :: lexists
      integer(I8B) :: nbatches, nrows, b, r, keep_coll
      integer(I4B) :: ncols
      real(DP), dimension(:), allocatable :: t_col
      integer(I4B), dimension(:), allocatable :: cid_col, nafter_col
      integer(I8B), dimension(:), allocatable :: after_off_col

      keep_coll   = 0_I8B
      keep_bodies = 0_I8B
      max_cid     = 0_I4B
      inquire(file=coll_path, exist=lexists)
      if (.not. lexists) return
      call reader%open(coll_path, nbatches, ncols, "prepare_restart collisions")
      outer_coll: do b = 1_I8B, nbatches
         call reader%read_batch(b, nrows, "prepare_restart collisions")
         if (nrows <= 0_I8B) cycle
         allocate(t_col(nrows), cid_col(nrows), nafter_col(nrows), after_off_col(nrows))
         call reader%get_col("time",         t_col,         "prepare_restart collisions")
         call reader%get_col("collision_id", cid_col,       "prepare_restart collisions")
         call reader%get_col("n_after",      nafter_col,    "prepare_restart collisions")
         call reader%get_col("after_offset", after_off_col, "prepare_restart collisions")
         do r = 1_I8B, nrows
            if (tdir * (t_col(r) - tcut) <= tol) then
               keep_coll   = keep_coll + 1_I8B
               keep_bodies = after_off_col(r) + int(nafter_col(r), I8B)
               max_cid     = max(max_cid, cid_col(r))
            else
               deallocate(t_col, cid_col, nafter_col, after_off_col)
               exit outer_coll
            end if
         end do
         deallocate(t_col, cid_col, nafter_col, after_off_col)
      end do outer_coll
      call reader%close()
      call arrow_io_truncate_rows(coll_path, keep_coll, "truncate " // coll_path)
      inquire(file=bodies_path, exist=lexists)
      if (lexists) call arrow_io_truncate_rows(bodies_path, keep_bodies, "truncate " // bodies_path)
   end subroutine truncate_collision_streams


   subroutine truncate_closest_stream(closest_path, tcut, tol, tdir)
      !! Cuts a closest_encounters stream back to entries at or before a cut time.
      implicit none
      character(len=*), intent(in) :: closest_path
      real(DP),         intent(in) :: tcut, tol, tdir
      type(arrow_reader) :: reader
      logical :: lexists
      integer(I8B) :: nbatches, nrows, b, r, keep_closest
      integer(I4B) :: ncols
      real(DP), dimension(:), allocatable :: t_col

      inquire(file=closest_path, exist=lexists)
      if (.not. lexists) return
      keep_closest = 0_I8B
      call reader%open(closest_path, nbatches, ncols, "prepare_restart closest")
      outer_closest: do b = 1_I8B, nbatches
         call reader%read_batch(b, nrows, "prepare_restart closest")
         if (nrows <= 0_I8B) cycle
         allocate(t_col(nrows))
         call reader%get_col("time", t_col, "prepare_restart closest")
         do r = 1_I8B, nrows
            if (tdir * (t_col(r) - tcut) <= tol) then
               keep_closest = keep_closest + 1_I8B
            else
               deallocate(t_col)
               exit outer_closest
            end if
         end do
         deallocate(t_col)
      end do outer_closest
      call reader%close()
      call arrow_io_truncate_rows(closest_path, keep_closest, "truncate " // closest_path)
   end subroutine truncate_closest_stream


   subroutine truncate_encounter_streams(ef_path, epl_path, etp_path, tcut, tol, tdir, keep_ef, keep_epl, keep_etp)
      !! Cuts an encounter_frames stream and its encounter_pl_states / encounter_tp_states streams back to a cut time.
      implicit none
      character(len=*), intent(in)  :: ef_path, epl_path, etp_path
      real(DP),         intent(in)  :: tcut, tol, tdir
      integer(I8B),     intent(out) :: keep_ef, keep_epl, keep_etp
      type(arrow_reader) :: reader
      logical :: lexists
      integer(I8B) :: nbatches, nrows, b, r
      integer(I4B) :: ncols
      real(DP),     dimension(:), allocatable :: t_col
      integer(I4B), dimension(:), allocatable :: npl_col, ntp_col
      integer(I8B), dimension(:), allocatable :: pl_off_col, tp_off_col

      keep_ef  = 0_I8B
      keep_epl = 0_I8B
      keep_etp = 0_I8B
      inquire(file=ef_path, exist=lexists)
      if (.not. lexists) return
      call reader%open(ef_path, nbatches, ncols, "prepare_restart enc_frames")
      outer_ef: do b = 1_I8B, nbatches
         call reader%read_batch(b, nrows, "prepare_restart enc_frames")
         if (nrows <= 0_I8B) cycle
         allocate(t_col(nrows), npl_col(nrows), ntp_col(nrows), pl_off_col(nrows), tp_off_col(nrows))
         call reader%get_col("time",      t_col,      "prepare_restart enc_frames")
         call reader%get_col("npl",       npl_col,    "prepare_restart enc_frames")
         call reader%get_col("ntp",       ntp_col,    "prepare_restart enc_frames")
         call reader%get_col("pl_offset", pl_off_col, "prepare_restart enc_frames")
         call reader%get_col("tp_offset", tp_off_col, "prepare_restart enc_frames")
         do r = 1_I8B, nrows
            if (tdir * (t_col(r) - tcut) <= tol) then
               keep_ef  = keep_ef + 1_I8B
               keep_epl = pl_off_col(r) + int(npl_col(r), I8B)
               keep_etp = tp_off_col(r) + int(ntp_col(r), I8B)
            else
               deallocate(t_col, npl_col, ntp_col, pl_off_col, tp_off_col)
               exit outer_ef
            end if
         end do
         deallocate(t_col, npl_col, ntp_col, pl_off_col, tp_off_col)
      end do outer_ef
      call reader%close()
      call arrow_io_truncate_rows(ef_path, keep_ef, "truncate " // ef_path)
      inquire(file=epl_path, exist=lexists)
      if (lexists) call arrow_io_truncate_rows(epl_path, keep_epl, "truncate " // epl_path)
      inquire(file=etp_path, exist=lexists)
      if (lexists) call arrow_io_truncate_rows(etp_path, keep_etp, "truncate " // etp_path)
   end subroutine truncate_encounter_streams


   subroutine read_max_collision_id(outdir, t_cut, dt, max_cid)
      !! author: David A. Minton
      !!
      !! Returns the largest collision id among collisions at or before a cut time (0 if none), in collisions.arrows and in
      !! the shards of test particle collisions written by the other images of a Coarray run.
      implicit none
      character(len=*), intent(in) :: outdir
         !! Arrow dataset directory
      real(DP), intent(in) :: t_cut, dt
         !! Cut time and step size (sets the time-matching tolerance)
      integer(I4B), intent(out) :: max_cid
         !! Largest collision id found
      character(len=32) :: part_suffix
      logical :: lexists
      integer(I4B) :: k
      real(DP) :: tol

      max_cid = 0_I4B
      tol = time_tol(t_cut, dt)
      call scan_stream(join_path(outdir, "collisions.arrows"))
      k = 1
      do
         k = k + 1
         write(part_suffix, '(".part_",I0.4,".arrows")') k
         inquire(file=join_path(outdir, "collisions" // trim(part_suffix)), exist=lexists)
         if (.not. lexists) exit
         call scan_stream(join_path(outdir, "collisions" // trim(part_suffix)))
      end do

   contains

      subroutine scan_stream(fpath)
         implicit none
         character(len=*), intent(in) :: fpath
         type(arrow_reader) :: reader
         integer(I8B) :: nbatches, nrows, b, r
         integer(I4B) :: ncols
         integer(I4B), dimension(:), allocatable :: cid_col
         real(DP), dimension(:), allocatable :: t_col

         inquire(file=fpath, exist=lexists)
         if (.not. lexists) return
         call reader%open(fpath, nbatches, ncols, "read_max_collision_id")
         do b = 1_I8B, nbatches
            call reader%read_batch(b, nrows, "read_max_collision_id")
            if (nrows <= 0_I8B) cycle
            allocate(cid_col(nrows), t_col(nrows))
            call reader%get_col("collision_id", cid_col, "read_max_collision_id")
            call reader%get_col("time",         t_col,   "read_max_collision_id")
            do r = 1_I8B, nrows
               if (time_dir(dt) * (t_col(r) - t_cut) <= tol) max_cid = max(max_cid, cid_col(r))
            end do
            deallocate(cid_col, t_col)
         end do
         call reader%close()
      end subroutine scan_stream

   end subroutine read_max_collision_id


   subroutine read_max_collision_body_id(outdir, max_id)
      !! author: David A. Minton
      !!
      !! Largest body id named in `collision_bodies.arrows` (0 if there is none). Output migrated from NetCDF registers
      !! only the bodies that appear in an output frame, so a fragment made and lost between two frames is named only
      !! here; a restart must not hand its id to a new body.
      implicit none
      character(len=*), intent(in)  :: outdir
         !! Arrow dataset directory
      integer(I4B),     intent(out) :: max_id
         !! Largest body id found
      character(len=:), allocatable :: fpath
      type(arrow_reader) :: reader
      logical :: lexists
      integer(I8B) :: nbatches, nrows, b
      integer(I4B) :: ncols
      integer(I4B), dimension(:), allocatable :: id_col

      max_id = 0_I4B
      fpath = join_path(outdir, "collision_bodies.arrows")
      inquire(file=fpath, exist=lexists)
      if (.not. lexists) return

      call reader%open(fpath, nbatches, ncols, "read_max_collision_body_id")
      do b = 1_I8B, nbatches
         call reader%read_batch(b, nrows, "read_max_collision_body_id")
         if (nrows <= 0_I8B) cycle
         allocate(id_col(nrows))
         call reader%get_col("id", id_col, "read_max_collision_body_id")
         max_id = max(max_id, maxval(id_col))
         deallocate(id_col)
      end do
      call reader%close()
   end subroutine read_max_collision_body_id


   ! =========================================================================
   ! Output initialization & RESTART preparation
   ! =========================================================================

   subroutine read_param_echo(fpath, keys, values, n)
      !! author: David A. Minton
      !!
      !! Reads the key-value lines of a parameter echo written by the solver. n is 0 if the file is not there.
      implicit none
      character(len=*), intent(in) :: fpath
         !! The parameter echo to read
      character(len=NAMELEN), dimension(:), allocatable, intent(out) :: keys
         !! The keys, upper case as the solver writes them
      character(len=STRMAX), dimension(:), allocatable, intent(out) :: values
         !! The rest of each line, trimmed
      integer(I4B), intent(out) :: n
         !! The number of key-value lines read
      character(len=4096) :: line
      character(len=NAMELEN), dimension(:), allocatable :: ktmp
      character(len=STRMAX), dimension(:), allocatable :: vtmp
      integer(I4B) :: iu, ierr, ifirst

      n = 0
      allocate(keys(64), values(64))
      open(newunit=iu, file=fpath, status="old", action="read", iostat=ierr)
      if (ierr /= 0) return
      do
         read(iu, '(A)', iostat=ierr) line
         if (ierr /= 0) exit
         line = adjustl(line)
         if (len_trim(line) == 0 .or. line(1:1) == "!") cycle
         ifirst = index(line, " ")
         if (n == size(keys)) then
            allocate(ktmp(2 * n), vtmp(2 * n))
            ktmp(1:n) = keys(1:n)
            vtmp(1:n) = values(1:n)
            call move_alloc(ktmp, keys)
            call move_alloc(vtmp, values)
         end if
         n = n + 1
         keys(n) = line(1:ifirst - 1)
         values(n) = adjustl(line(ifirst:))
      end do
      close(iu)
   end subroutine read_param_echo


   subroutine compare_resolved_params(okeys, ovals, nold, new_path, display_unit)
      !! author: David A. Minton
      !!
      !! Warns when a restart runs with other parameters than the run segment it continues, naming each parameter that
      !! changed, so a restart that is meant to repeat the run bit for bit is not silently changed. Run control (the
      !! times, the input source, the output cadence, which encounter records are saved) and the run state are left out:
      !! a restart changes those as a matter of course, and they leave the run as it was.
      implicit none
      character(len=NAMELEN), dimension(:), intent(in) :: okeys
         !! The keys of the echo of the run segment this one continues
      character(len=STRMAX), dimension(:), intent(in) :: ovals
         !! Their values
      integer(I4B), intent(in) :: nold
         !! The number of keys in that echo
      character(len=*), intent(in) :: new_path
         !! The echo of this run segment
      integer(I4B), intent(in) :: display_unit
         !! Where to write the warning
      character(len=*), dimension(*), parameter :: IGNORED = [character(len=16) :: &
         "RESTART", "TSTART", "TSTOP", "IN_TYPE", "NC_IN", "IN_FORM", "CB_IN", "PL_IN", "TP_IN", "OUT_STAT", &
         "DUMP_CADENCE", "DUMP_INTERVAL", "ISTEP_OUT", "ENCOUNTER_SAVE", "SEED", "FIRSTKICK", "FIRSTENERGY", "EORBIT_ORIG", "GMTOT_ORIG", &
         "LTOT_ORIG", "LORBIT_ORIG", "LROT_ORIG", "LESCAPE", "GMESCAPE", "ECOLLISIONS", "EUNTRACKED"]
      character(len=NAMELEN), dimension(:), allocatable :: nkeys
      character(len=STRMAX), dimension(:), allocatable :: nvals
      character(len=STRMAX) :: oval, nval
      integer(I4B) :: nnew, i, j
      logical :: lheader

      call read_param_echo(new_path, nkeys, nvals, nnew)
      lheader = .false.
      ! Every key either echo names, once
      do i = 1, nold + nnew
         if (i <= nold) then
            if (any(IGNORED(:) == okeys(i))) cycle
            oval = ovals(i)
            nval = "(not set)"
            do j = 1, nnew
               if (nkeys(j) == okeys(i)) nval = nvals(j)
            end do
            if (oval == nval) cycle
            call report(okeys(i), oval, nval)
         else
            j = i - nold
            if (any(IGNORED(:) == nkeys(j)) .or. any(okeys(1:nold) == nkeys(j))) cycle
            call report(nkeys(j), "(not set)", nvals(j))
         end if
      end do
      if (lheader) write(display_unit, '(A)') "   The run from here on will differ from one that kept the old values."

      contains

         subroutine report(key, before, after)
            character(len=*), intent(in) :: key, before, after
            if (.not. lheader) then
               write(display_unit, '(A)') "Warning: this restart runs with other parameters than the run it continues:"
               lheader = .true.
            end if
            write(display_unit, '(4A)') "   " // trim(key) // ": ", trim(before), " -> ", trim(after)
         end subroutine report
   end subroutine compare_resolved_params


   subroutine swiftest_arrow_write_figures(nbody_system, param)
      !! author: David A. Minton
      !!
      !! Writes the figures that respond to their spin and the tides to figures.arrows at the start of a new run, once their
      !! response has started (swiftest_figure_start): their frozen part is known only then, after the external perturbers
      !! are set up. So is the field of a central body that responds, whose degree-2 terms follow its figure (c_lm.arrows).
      !! A restart reads the files back and leaves them as they are.
      implicit none
      class(swiftest_nbody_system), intent(in) :: nbody_system !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in) :: param        !! Current run configuration parameters
      character(len=:), allocatable :: outdir

      if (param%lrestart .or. param%lno_output) return
      if (.not. (param%lrigid_rotation .and. param%lfigure_response .and. allocated(nbody_system%figures))) return
#ifdef COARRAY
      if (param%lcoarray .and. (this_image() /= 1)) return
#endif
      outdir = trim(adjustl(param%outfile))
      call write_figures_arrow(join_path(outdir, "figures.arrows"), nbody_system)
      if (nbody_system%figure_cb > 0) call write_c_lm_arrow(join_path(outdir, "c_lm.arrows"), c_lm=nbody_system%cb%c_lm)
   end subroutine swiftest_arrow_write_figures


   subroutine swiftest_arrow_initialize_output(nbody_system, system_history, param)
      !! author: David A. Minton
      !!
      !! Initializes the normalized Arrow IPC dataset directory `<param%outfile>/`
      !! and enforces OUT_STAT semantics (NEW, REPLACE, UNKNOWN, APPEND).
      implicit none
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_storage),      intent(inout) :: system_history
         !! Stored snapshot history of the nbody system
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      type(arrow_schema) :: schema
      character(len=:), allocatable :: outdir, frames_path
      logical :: ldir_exists
      character(len=NAMELEN), dimension(:), allocatable :: addon_cols
      integer(I4B), dimension(:), allocatable :: addon_bits
      character(len=NAMELEN), dimension(:), allocatable :: prev_keys
      character(len=STRMAX), dimension(:), allocatable :: prev_vals
      integer(I4B) :: nprev
#ifdef COARRAY
      character(len=32) :: part_suffix
#endif

      outdir = trim(adjustl(param%outfile))
      frames_path = join_path(outdir, "frames.arrows")
      inquire(file=frames_path, exist=ldir_exists)

      call addon_frame_columns(nbody_system, addon_cols, addon_bits)

      system_history%arrow_frame_count = 0_I8B
      system_history%arrow_pl_offset   = 0_I8B
      system_history%arrow_tp_offset   = 0_I8B
      system_history%larrow_restart_prepared = .false.
      ! New runs keep the conservation values out of frames.arrows. A restart from older output may switch this back on
      ! (swiftest_arrow_prepare_restart)
      system_history%larrow_frames_energy = .false.
      ! New runs save the densities. A restart from older output may switch this off (swiftest_arrow_prepare_restart)
      system_history%larrow_density = .true.
      ! New runs save these too. A restart from older output may switch them off (swiftest_arrow_prepare_restart)
      system_history%larrow_cb_dLmag = .true.
      system_history%larrow_energy_split = .true.
      system_history%larrow_pe_ext = .true.
      ! A process that writes no output leaves the files to the one that does (see param%lno_output)
      if (param%lno_output) return

#ifdef COARRAY
      if (this_image() == 1 .or. .not. param%lcoarray) then
#endif
         select case (trim(adjustl(param%out_stat)))
         case ("APPEND")
            if (.not. ldir_exists) then
               write(ERROR_UNIT, *) trim(outdir) // " not found! You must specify OUT_STAT = NEW, REPLACE, or UNKNOWN"
               call base_util_exit(FAILURE, param%display_unit)
            end if
            if (allocated(nbody_system%collider)) then
               call read_max_collision_id(outdir, param%tstart, param%dt, nbody_system%collider%maxid_collision)
            end if
         case ("NEW")
            if (ldir_exists) then
               write(ERROR_UNIT, *) trim(outdir) // " already exists! You must specify OUT_STAT = APPEND, REPLACE, or UNKNOWN"
               call base_util_exit(FAILURE, param%display_unit)
            end if
         case ("REPLACE", "UNKNOWN")
            ! Overwrite below
         end select

         if (.not. param%lrestart) then
            call arrow_io_mkdir_p(outdir, "swiftest_arrow_initialize_output mkdir")
            call write_metadata_json(outdir, nbody_system, param)
            if (param%lrotation .and. allocated(nbody_system%cb)) then
               ! The field of a central body that responds is written once its response starts (swiftest_arrow_write_figures)
               if (allocated(nbody_system%cb%c_lm) .and. (nbody_system%figure_cb == 0)) then
                  call write_c_lm_arrow(join_path(outdir, "c_lm.arrows"), c_lm=nbody_system%cb%c_lm)
               end if
            end if
            call swiftest_shape_write(nbody_system, outdir)
            if (param%lrigid_rotation .and. allocated(nbody_system%figures)) then
               call write_c_lm_arrow(join_path(outdir, "pl_c_lm.arrows"), figures=nbody_system%figures)
               ! The figures that respond are written once their response starts (swiftest_arrow_write_figures)
            end if

            call build_frames_schema(schema, param, addon_cols, addon_bits, lenergy_cols=.false., ldensity=.true., &
                                     ldlmag=.true.)
            call init_empty_stream(frames_path, schema, "init frames.arrows")
            call build_run_state_schema(schema, lgrid=.true.)
            call init_empty_stream(join_path(outdir, "run_state.arrows"), schema, "init run_state.arrows")
            if (param%lext_pert) then
               call build_ext_pert_schema(schema, param)
               call init_empty_stream(join_path(outdir, "ext_pert_states.arrows"), schema, "init ext_pert_states.arrows")
            end if

            if (param%lenergy) then
               call build_conservation_schema(schema, param, lsplit=.true., lpe_ext=.true.)
               call init_empty_stream(join_path(outdir, "conservation.arrows"), schema, "init conservation.arrows")
               call build_ledger_schema(schema, param)
               call init_empty_stream(join_path(outdir, "ledger.arrows"), schema, "init ledger.arrows")
            end if

            ! The body type sets any extra per-body state columns, and appended batches must match this schema
            if (allocated(nbody_system%pl)) then
               call build_pl_schema(schema, param, .true., nbody_system%pl)
            else
               call build_pl_schema(schema, param, .true.)
            end if
            call init_empty_stream(join_path(outdir, "pl_states.arrows"), schema, "init pl_states.arrows")

            if (.not. param%lcoarray) then
               call build_tp_schema(schema, param)
               call init_empty_stream(join_path(outdir, "tp_states.arrows"), schema, "init tp_states.arrows")
            end if

            call build_bodies_schema(schema, param)
            call init_empty_stream(join_path(outdir, "bodies.arrows"), schema, "init bodies.arrows")

            call build_collisions_schema(schema, param)
            call init_empty_stream(join_path(outdir, "collisions.arrows"), schema, "init collisions.arrows")
            call build_coll_bodies_schema(schema, param)
            call init_empty_stream(join_path(outdir, "collision_bodies.arrows"), schema, "init collision_bodies.arrows")

            if (param%lenc_save_closest) then
               call build_closest_schema(schema, param)
               call init_empty_stream(join_path(outdir, "closest_encounters.arrows"), schema, "init closest_encounters.arrows")
            end if
            if (param%lenc_save_trajectory) then
               call build_enc_frames_schema(schema, param)
               call init_empty_stream(join_path(outdir, "encounter_frames.arrows"), schema, "init encounter_frames.arrows")
               call build_enc_pl_schema(schema, param)
               call init_empty_stream(join_path(outdir, "encounter_pl_states.arrows"), schema, "init encounter_pl_states.arrows")
               call build_enc_tp_schema(schema, param)
               call init_empty_stream(join_path(outdir, "encounter_tp_states.arrows"), schema, "init encounter_tp_states.arrows")
            end if
            ! The add-ons start their own streams once they are initialized (swiftest_addon%initialize_output)
            call schema%destroy()
         end if
         ! The parameters this run segment was made with, every default filled in, as the solver understood them. A
         ! restart that runs with other parameters than the run it continues says which
         nprev = 0
         if (param%lrestart) call read_param_echo(join_path(outdir, "param.resolved.in"), prev_keys, prev_vals, nprev)
         call param%dump(join_path(outdir, "param.resolved.in"))
         if (nprev > 0) call compare_resolved_params(prev_keys, prev_vals, nprev, join_path(outdir, "param.resolved.in"), &
                                                     param%display_unit)
#ifdef COARRAY
      end if
      if (param%lcoarray) then
         sync all
         ! Every image hands out collision ids above the largest one already saved (read by Image 1 when appending)
         if (allocated(nbody_system%collider)) call co_max(nbody_system%collider%maxid_collision)
         if (.not. param%lrestart) then
            write(part_suffix, '(".part_",I0.4,".arrows")') this_image()
            call build_tp_frames_schema(schema, param)
            call init_empty_stream(join_path(outdir, "tp_frames" // trim(part_suffix)), schema, "init tp_frames shard")
            call build_tp_schema(schema, param)
            call init_empty_stream(join_path(outdir, "tp_states" // trim(part_suffix)), schema, "init tp_states shard")
            call build_bodies_schema(schema, param)
            call init_empty_stream(join_path(outdir, "bodies_tp" // trim(part_suffix)), schema, "init bodies_tp shard")
            ! The other images save their test particle collisions and encounters in shards of their own
            if (this_image() /= 1) then
               call build_collisions_schema(schema, param)
               call init_empty_stream(join_path(outdir, "collisions" // trim(part_suffix)), schema, "init collisions shard")
               call build_coll_bodies_schema(schema, param)
               call init_empty_stream(join_path(outdir, "collision_bodies" // trim(part_suffix)), schema, &
                                      "init collision_bodies shard")
               if (param%lenc_save_closest) then
                  call build_closest_schema(schema, param)
                  call init_empty_stream(join_path(outdir, "closest_encounters" // trim(part_suffix)), schema, &
                                         "init closest_encounters shard")
               end if
               if (param%lenc_save_trajectory) then
                  call build_enc_frames_schema(schema, param)
                  call init_empty_stream(join_path(outdir, "encounter_frames" // trim(part_suffix)), schema, &
                                         "init encounter_frames shard")
                  call build_enc_pl_schema(schema, param)
                  call init_empty_stream(join_path(outdir, "encounter_pl_states" // trim(part_suffix)), schema, &
                                         "init encounter_pl_states shard")
                  call build_enc_tp_schema(schema, param)
                  call init_empty_stream(join_path(outdir, "encounter_tp_states" // trim(part_suffix)), schema, &
                                         "init encounter_tp_states shard")
               end if
            end if
            call schema%destroy()
         end if
      end if
#endif

      nbody_system%lfirst_io = .false.
   end subroutine swiftest_arrow_initialize_output


   subroutine swiftest_arrow_prepare_restart(nbody_system, system_history, param)
      !! author: David A. Minton
      !!
      !! Truncates trailing frames >= tstart and trailing events > tstart before the initial
      !! restart dump so that restarting (end-of-run or mid-run) never duplicates tstart frames.
      implicit none
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_storage),      intent(inout) :: system_history
         !! Stored snapshot history of the nbody system
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      character(len=:), allocatable :: outdir, fpath
      type(arrow_reader) :: reader
      logical :: lexists
      integer(I8B) :: nbatches, nrows, b, r, keep_frames, keep_pl, keep_tp
      integer(I8B) :: keep_coll_bodies, keep_ef, keep_epl, keep_etp
      integer(I4B) :: ncols, max_cid
      real(DP) :: tol, tcut, tdir
      real(DP), dimension(:), allocatable :: t_col
      integer(I4B), dimension(:), allocatable :: npl_col, ntp_col
      integer(I8B), dimension(:), allocatable :: pl_off_col, tp_off_col
      integer(I4B) :: ia
#ifdef COARRAY
      character(len=32) :: part_suffix
      integer(I8B) :: keep_tp_frames, keep_tp_local, keep_shard_bodies
      integer(I4B) :: max_cid_shard, k
#endif

      if (.not. param%lrestart .or. system_history%larrow_restart_prepared) return
      max_cid = 0_I4B

      outdir = trim(adjustl(param%outfile))
      tcut = param%tstart
      tol = time_tol(tcut, param%dt)
      tdir = time_dir(param%dt) ! In a backward run the rows kept are those later than tcut

#ifdef COARRAY
      if (this_image() == 1 .or. .not. param%lcoarray) then
#endif
         ! 1. Scan frames.arrows for rows strictly < tstart - tol
         fpath = join_path(outdir, "frames.arrows")
         keep_frames = 0_I8B
         keep_pl     = 0_I8B
         keep_tp     = 0_I8B
         inquire(file=fpath, exist=lexists)
         if (lexists) then
            call reader%open(fpath, nbatches, ncols, "prepare_restart frames")
            ! Output from before conservation.arrows existed keeps its conservation values in frames.arrows
            system_history%larrow_frames_energy = reader%has_col("KE_orbit")
            ! Output from before the densities were saved has none, in any of the streams
            system_history%larrow_density = reader%has_col("cb_density")
            ! Output from before cb_dLmag was saved has cb_dL without it
            system_history%larrow_cb_dLmag = reader%has_col("cb_dLmag") .or. .not. reader%has_col("cb_dL")
            outer_frames: do b = 1_I8B, nbatches
               call reader%read_batch(b, nrows, "prepare_restart frames")
               if (nrows <= 0_I8B) cycle
               allocate(t_col(nrows), npl_col(nrows), ntp_col(nrows), pl_off_col(nrows), tp_off_col(nrows))
               call reader%get_col("time",      t_col,      "prepare_restart frames")
               call reader%get_col("npl",       npl_col,    "prepare_restart frames")
               call reader%get_col("ntp",       ntp_col,    "prepare_restart frames")
               call reader%get_col("pl_offset", pl_off_col, "prepare_restart frames")
               call reader%get_col("tp_offset", tp_off_col, "prepare_restart frames")
               do r = 1_I8B, nrows
                  if (tdir * (t_col(r) - tcut) < -tol) then
                     keep_frames = keep_frames + 1_I8B
                     keep_pl     = pl_off_col(r) + int(npl_col(r), I8B)
                     keep_tp     = tp_off_col(r) + int(ntp_col(r), I8B)
                  else
                     deallocate(t_col, npl_col, ntp_col, pl_off_col, tp_off_col)
                     exit outer_frames
                  end if
               end do
               deallocate(t_col, npl_col, ntp_col, pl_off_col, tp_off_col)
            end do outer_frames
            call reader%close()

            call arrow_io_truncate_rows(fpath, keep_frames, "truncate frames.arrows")
         end if
         ! Output from before the energy split and the perturbers' potential were saved lacks their columns
         fpath = join_path(outdir, "conservation.arrows")
         inquire(file=fpath, exist=lexists)
         if (lexists) then
            call reader%open(fpath, nbatches, ncols, "prepare_restart conservation")
            system_history%larrow_energy_split = reader%has_col("dE_numerical")
            system_history%larrow_pe_ext = reader%has_col("PE_external_perturbers")
            call reader%close()
         end if
         call truncate_by_time(fpath, tcut, tol, "truncate conservation.arrows", param%dt)
         call truncate_by_time(join_path(outdir, "ledger.arrows"), tcut, tol, "truncate ledger.arrows", param%dt)
         call truncate_by_time(join_path(outdir, "run_state.arrows"), tcut, tol, "truncate run_state.arrows", param%dt)
         call truncate_by_time(join_path(outdir, "ext_pert_states.arrows"), tcut, tol, "truncate ext_pert_states.arrows", param%dt)

         system_history%arrow_frame_count = keep_frames
         system_history%arrow_pl_offset   = keep_pl
         system_history%arrow_tp_offset   = keep_tp

         fpath = join_path(outdir, "pl_states.arrows")
         inquire(file=fpath, exist=lexists)
         if (lexists) call arrow_io_truncate_rows(fpath, keep_pl, "truncate pl_states.arrows")

         if (.not. param%lcoarray) then
            fpath = join_path(outdir, "tp_states.arrows")
            inquire(file=fpath, exist=lexists)
            if (lexists) call arrow_io_truncate_rows(fpath, keep_tp, "truncate tp_states.arrows")
         end if

         ! The add-ons cut their own streams back to the same frames
         if (allocated(nbody_system%addons)) then
            do ia = 1, size(nbody_system%addons)
               call nbody_system%addons(ia)%item%prepare_restart_output(nbody_system, keep_frames, param)
            end do
         end if

         ! 2. Truncate collisions.arrows & collision_bodies.arrows to time <= tstart + tol
         call truncate_collision_streams(join_path(outdir, "collisions.arrows"), join_path(outdir, "collision_bodies.arrows"), &
                                         tcut, tol, tdir, keep_coll_bodies, max_cid)
         if (allocated(nbody_system%collision_history)) then
            nbody_system%collision_history%arrow_coll_body_offset = keep_coll_bodies
         end if
         if (allocated(nbody_system%collider)) then
            nbody_system%collider%maxid_collision = max_cid
         end if

         ! 3. Truncate closest_encounters.arrows to time <= tstart + tol
         call truncate_closest_stream(join_path(outdir, "closest_encounters.arrows"), tcut, tol, tdir)

         ! 4. Truncate encounter_frames.arrows & encounter_*_states.arrows to time <= tstart + tol
         call truncate_encounter_streams(join_path(outdir, "encounter_frames.arrows"), &
                                         join_path(outdir, "encounter_pl_states.arrows"), &
                                         join_path(outdir, "encounter_tp_states.arrows"), &
                                         tcut, tol, tdir, keep_ef, keep_epl, keep_etp)
         if (allocated(nbody_system%encounter_history)) then
            nbody_system%encounter_history%arrow_enc_frame_count = keep_ef
            nbody_system%encounter_history%arrow_enc_pl_offset   = keep_epl
            nbody_system%encounter_history%arrow_enc_tp_offset   = keep_etp
         end if
#ifdef COARRAY
      end if
      if (param%lcoarray) then
         write(part_suffix, '(".part_",I0.4,".arrows")') this_image()
         fpath = join_path(outdir, "tp_frames" // trim(part_suffix))
         keep_tp_frames = 0_I8B
         keep_tp_local  = 0_I8B
         inquire(file=fpath, exist=lexists)
         if (lexists) then
            call reader%open(fpath, nbatches, ncols, "prepare_restart tp_frames shard")
            outer_tpf: do b = 1_I8B, nbatches
               call reader%read_batch(b, nrows, "prepare_restart tp_frames shard")
               if (nrows <= 0_I8B) cycle
               allocate(t_col(nrows), ntp_col(nrows), tp_off_col(nrows))
               call reader%get_col("time",      t_col,      "prepare_restart tp_frames shard")
               call reader%get_col("ntp",       ntp_col,    "prepare_restart tp_frames shard")
               call reader%get_col("tp_offset", tp_off_col, "prepare_restart tp_frames shard")
               do r = 1_I8B, nrows
                  if (tdir * (t_col(r) - tcut) < -tol) then
                     keep_tp_frames = keep_tp_frames + 1_I8B
                     keep_tp_local  = tp_off_col(r) + int(ntp_col(r), I8B)
                  else
                     deallocate(t_col, ntp_col, tp_off_col)
                     exit outer_tpf
                  end if
               end do
               deallocate(t_col, ntp_col, tp_off_col)
            end do outer_tpf
            call reader%close()
            call arrow_io_truncate_rows(fpath, keep_tp_frames, "truncate tp_frames shard")
            fpath = join_path(outdir, "tp_states" // trim(part_suffix))
            inquire(file=fpath, exist=lexists)
            if (lexists) call arrow_io_truncate_rows(fpath, keep_tp_local, "truncate tp_states shard")
         end if
         system_history%arrow_frame_count = keep_tp_frames
         system_history%arrow_tp_offset   = keep_tp_local

         ! Each image's shard of test particle collisions and encounters, plus leftover shards from a run with more images
         if (this_image() /= 1) then
            call truncate_collision_streams(join_path(outdir, "collisions" // trim(part_suffix)), &
                                            join_path(outdir, "collision_bodies" // trim(part_suffix)), tcut, tol, &
                                            tdir, keep_shard_bodies, max_cid)
            if (allocated(nbody_system%collision_history)) then
               nbody_system%collision_history%arrow_coll_body_offset = keep_shard_bodies
            end if
            call truncate_closest_stream(join_path(outdir, "closest_encounters" // trim(part_suffix)), tcut, tol, tdir)
            call truncate_encounter_streams(join_path(outdir, "encounter_frames" // trim(part_suffix)), &
                                            join_path(outdir, "encounter_pl_states" // trim(part_suffix)), &
                                            join_path(outdir, "encounter_tp_states" // trim(part_suffix)), &
                                            tcut, tol, tdir, keep_ef, keep_epl, keep_etp)
            if (allocated(nbody_system%encounter_history)) then
               nbody_system%encounter_history%arrow_enc_frame_count = keep_ef
               nbody_system%encounter_history%arrow_enc_pl_offset   = keep_epl
               nbody_system%encounter_history%arrow_enc_tp_offset   = keep_etp
            end if
         else
            k = num_images()
            do
               k = k + 1
               write(part_suffix, '(".part_",I0.4,".arrows")') k
               inquire(file=join_path(outdir, "collisions" // trim(part_suffix)), exist=lexists)
               if (lexists) then
                  call truncate_collision_streams(join_path(outdir, "collisions" // trim(part_suffix)), &
                                                  join_path(outdir, "collision_bodies" // trim(part_suffix)), tcut, tol, &
                                                  tdir, keep_shard_bodies, max_cid_shard)
                  max_cid = max(max_cid, max_cid_shard)
               end if
               inquire(file=join_path(outdir, "closest_encounters" // trim(part_suffix)), exist=lexists)
               if (lexists) call truncate_closest_stream(join_path(outdir, "closest_encounters" // trim(part_suffix)), &
                                                         tcut, tol, tdir)
               inquire(file=join_path(outdir, "encounter_frames" // trim(part_suffix)), exist=lexists)
               if (lexists) then
                  call truncate_encounter_streams(join_path(outdir, "encounter_frames" // trim(part_suffix)), &
                                                  join_path(outdir, "encounter_pl_states" // trim(part_suffix)), &
                                                  join_path(outdir, "encounter_tp_states" // trim(part_suffix)), &
                                                  tcut, tol, tdir, keep_ef, keep_epl, keep_etp)
               end if
               if (.not. lexists) then
                  inquire(file=join_path(outdir, "collisions" // trim(part_suffix)), exist=lexists)
                  if (.not. lexists) exit
               end if
            end do
         end if
         call co_max(max_cid)
         if (allocated(nbody_system%collider)) nbody_system%collider%maxid_collision = max_cid
         sync all
      end if
#endif

      system_history%larrow_restart_prepared = .true.
   end subroutine swiftest_arrow_prepare_restart


   ! =========================================================================
   ! Streaming RecordBatch Dump Routines
   ! =========================================================================

   subroutine swiftest_arrow_dump_storage(system_history, param, nbody_system_live)
      !! author: David A. Minton
      !!
      !! Flushes all buffered snapshots in `system_history` as contiguous Arrow RecordBatches
      !! into `<param%outfile>/frames.arrows`, `pl_states.arrows`, `tp_states.arrows`, `conservation.arrows`, and
      !! `ledger.arrows`, and atomically refreshes `bodies.arrows`. Each add-on first writes its own streams for the same
      !! frames (swiftest_addon%dump_output).
      implicit none
      class(swiftest_storage),      target, intent(inout)   :: system_history
         !! Stored snapshot history of the nbody system
      class(swiftest_parameters),   intent(inout)           :: param
         !! Current run configuration parameters
      class(swiftest_nbody_system), target, intent(inout), optional :: nbody_system_live
         !! Live Swiftest nbody system object

      type(arrow_schema) :: schema
      type(arrow_writer) :: writer
      character(len=:), allocatable :: outdir, rpath
      integer(I4B) :: nf, iframe, i, j, c, npl_f, ntp_f
      integer(I8B) :: tot_pl, tot_tp, pos_pl, pos_tp
      logical :: lxv, lel, ladd_writer
      integer(I4B), dimension(:), allocatable :: ind
      ! Add-ons: the integer columns they add to frames.arrows, and their values for each frame
      character(len=NAMELEN), dimension(:), allocatable :: addon_cols, slot_cols
      integer(I4B), dimension(:), allocatable :: addon_bits, slot_bits
      integer(I8B), dimension(:,:), allocatable :: addon_vals
      integer(I4B) :: ia, nslots, ka
      class(swiftest_addon), pointer :: addon_ptr

      ! Frame-level buffers
      integer(I8B), dimension(:), allocatable :: f_id, f_pl_off, f_tp_off
      integer(I4B), dimension(:), allocatable :: f_npl, f_ntp, f_nplm, f_cb_id
      real(DP), dimension(:), allocatable :: f_time, f_cb_Gmass, f_cb_mass, f_cb_radius, f_cb_density, f_cb_rotphase
      real(DP), dimension(:), allocatable :: f_cb_dLmag
      real(DP), dimension(:,:), allocatable :: f_cb_att, f_cb_def, f_cb_core, f_facet
      real(DP), dimension(:), allocatable :: f_cb_j2, f_cb_j4, f_cb_GM0, f_cb_dGM, f_cb_R0, f_cb_dR
      real(DP), dimension(:), allocatable :: f_ke_orb, f_ke_rot, f_pe, f_be, f_te, f_ecoll, f_euntr, f_gmesc, f_gmbod
      real(DP), dimension(:), allocatable :: f_peext, f_denum, f_demod
      real(DP), dimension(:,:), allocatable :: f_cb_rb, f_cb_vb, f_cb_Ip, f_cb_rot, f_cb_L0, f_cb_dL
      real(DP), dimension(:,:), allocatable :: f_L_orb, f_L_rot, f_L_esc
      character(len=NAMELEN), dimension(:), allocatable :: led_names
      real(DP), dimension(:,:), allocatable :: f_led_E, f_led_GM
      real(DP), dimension(:,:,:), allocatable :: f_led_L
      integer(I4B) :: k, kl, nled
      ! Ledger rows (one per frame and entry)
      integer(I8B), dimension(:), allocatable :: l_id
      real(DP), dimension(:), allocatable :: l_time, l_E, l_GM
      real(DP), dimension(:,:), allocatable :: l_L
      character(len=NAMELEN), dimension(:), allocatable :: l_name
      logical :: lc_exists, lgrid
      ! Run state rows (one per frame)
      integer(I4B), dimension(:), allocatable :: rs_kick, rs_energy
      character(len=STRMAX), dimension(:), allocatable :: rs_rng

      ! Massive-body buffers
      integer(I4B), dimension(:), allocatable :: p_id, p_stat
      real(DP), dimension(:), allocatable :: p_Gmass, p_mass, p_rhill, p_rad, p_dens
      real(DP), dimension(:,:), allocatable :: p_rh, p_vh, p_pvh, p_Ip, p_rot, p_att, p_therm, p_def, p_core
      real(DP), dimension(:), allocatable :: p_a, p_e, p_inc, p_capom, p_omega, p_capm, p_varpi, p_lam, p_f, p_cape, p_capf
      ! Extra per-body state values of an extended massive body type (one column each), and a body object of that type
      real(DP), dimension(:,:), allocatable :: p_extra
      class(swiftest_pl), allocatable :: pl_type
      integer(I4B) :: nextra

      ! Test-particle buffers
      integer(I4B), dimension(:), allocatable :: t_id, t_stat
      real(DP), dimension(:,:), allocatable :: t_rh, t_vh, t_pvh
      real(DP), dimension(:), allocatable :: t_a, t_e, t_inc, t_capom, t_omega, t_capm, t_varpi, t_lam, t_f, t_cape, t_capf
      real(DP), dimension(:), allocatable :: t_rad, t_dens, t_taua
      real(DP), dimension(:,:), allocatable :: t_rot, t_therm
      logical :: ltherm


      real(DP), dimension(NDIM) :: vh_true
      real(DP) :: oa, oe, oinc, ocapom, oomega, ocapm, ovarpi, olam, of, ocape, ocapf
#ifdef COARRAY
      character(len=32) :: part_suffix
      type(swiftest_body_registry) :: tp_reg
#endif

      if (system_history%iframe <= 0) return

      outdir = trim(adjustl(param%outfile))
      lxv = (param%out_form == "XV") .or. (param%out_form == "XVEL")
      lel = (param%out_form == "EL") .or. (param%out_form == "XVEL")

      ! Count allocated frames and total ragged row counts
      nf = 0
      tot_pl = 0_I8B
      tot_tp = 0_I8B

      do iframe = 1, system_history%iframe
         if (.not. allocated(system_history%frame(iframe)%item)) exit
         select type(snap => system_history%frame(iframe)%item)
         class is (swiftest_nbody_system)
            nf = nf + 1
            tot_pl = tot_pl + int(snap%pl%nbody, I8B)
            tot_tp = tot_tp + int(snap%tp%nbody, I8B)
            if (.not. allocated(pl_type) .and. allocated(snap%pl)) allocate(pl_type, mold=snap%pl)
         end select
      end do

      if (nf == 0) then
         call system_history%reset()
         return
      end if

      ! Ledger entries are registered at initialization, so every frame has the same ones
      select type(snap => system_history%frame(1)%item)
      class is (swiftest_nbody_system)
         led_names = ledger_names_of(snap)
      class default
         allocate(led_names(0))
      end select
      nled = size(led_names)

      ! Allocate frame arrays
      allocate(f_id(nf), f_time(nf), f_npl(nf), f_ntp(nf), f_pl_off(nf), f_tp_off(nf))
      allocate(rs_kick(nf), rs_energy(nf), rs_rng(nf))
      allocate(f_cb_id(nf), f_cb_Gmass(nf), f_cb_mass(nf), f_cb_radius(nf), f_cb_density(nf))
      allocate(f_cb_rb(NDIM, nf), f_cb_vb(NDIM, nf), f_cb_j2(nf), f_cb_j4(nf))
      if (param%lmtiny_pl) allocate(f_nplm(nf))
      if (param%lenergy .or. param%lclose) allocate(f_cb_GM0(nf), f_cb_dGM(nf), f_cb_R0(nf), f_cb_dR(nf))
      if (param%lrotation) then
         allocate(f_cb_Ip(NDIM, nf), f_cb_rot(NDIM, nf), f_cb_rotphase(nf), f_cb_L0(NDIM, nf), f_cb_dL(NDIM, nf), f_cb_dLmag(nf))
      end if
      if (param%lrigid_rotation) allocate(f_cb_att(4, nf))
      if (param%nfacet_state > 0) allocate(f_facet(param%nfacet_state, nf))
      if (param%lfigure_response) allocate(f_cb_def(figure_deformation_size(param%nfigure_mode), nf))
      if (param%lfigure_core) allocate(f_cb_core(NDIM, nf))
      if (param%lenergy) then
         allocate(f_ke_orb(nf), f_ke_rot(nf), f_pe(nf), f_be(nf), f_te(nf), f_peext(nf), f_denum(nf), f_demod(nf))
         allocate(f_ecoll(nf), f_euntr(nf), f_gmesc(nf), f_gmbod(nf))
         allocate(f_L_orb(NDIM, nf), f_L_rot(NDIM, nf), f_L_esc(NDIM, nf))
         allocate(f_led_E(nf, size(led_names)), f_led_GM(nf, size(led_names)), f_led_L(NDIM, nf, size(led_names)))
         f_led_E(:,:) = 0.0_DP
         f_led_GM(:,:) = 0.0_DP
         f_led_L(:,:,:) = 0.0_DP
      end if

      ! Allocate ragged pl buffers
      ltherm = (param%lyarkovsky .and. (param%iyarkovsky_model == YARKOVSKY_MODEL_VOKROUHLICKY))
      if (tot_pl > 0_I8B) then
         allocate(p_id(tot_pl), p_stat(tot_pl), p_Gmass(tot_pl), p_mass(tot_pl), p_rhill(tot_pl))
         if (param%lclose) allocate(p_rad(tot_pl), p_dens(tot_pl))
         if (lxv) then
            allocate(p_rh(NDIM, tot_pl), p_vh(NDIM, tot_pl))
            if (param%lgr_pseudovel) allocate(p_pvh(NDIM, tot_pl))
         end if
         if (lel) then
            allocate(p_a(tot_pl), p_e(tot_pl), p_inc(tot_pl), p_capom(tot_pl), p_omega(tot_pl))
            allocate(p_capm(tot_pl), p_varpi(tot_pl), p_lam(tot_pl), p_f(tot_pl), p_cape(tot_pl), p_capf(tot_pl))
         end if
         if (param%lrotation) allocate(p_Ip(NDIM, tot_pl), p_rot(NDIM, tot_pl))
         if (param%lrigid_rotation) allocate(p_att(4, tot_pl))
         if (param%lfigure_response) allocate(p_def(figure_deformation_size(param%nfigure_mode), tot_pl))
         if (param%lfigure_core) allocate(p_core(NDIM, tot_pl))
         if (ltherm) allocate(p_therm(THERMAL_U - 1 + param%yarkovsky_nlayer, tot_pl))
      end if
      nextra = 0
      if (allocated(pl_type)) nextra = pl_type%nextra_state()
      if ((tot_pl > 0_I8B) .and. (nextra > 0)) allocate(p_extra(tot_pl, nextra))

      ! Allocate ragged tp buffers
      if (tot_tp > 0_I8B) then
         allocate(t_id(tot_tp), t_stat(tot_tp))
         if (lxv) then
            allocate(t_rh(NDIM, tot_tp), t_vh(NDIM, tot_tp))
            if (param%lgr_pseudovel) allocate(t_pvh(NDIM, tot_tp))
         end if
         if (lel) then
            allocate(t_a(tot_tp), t_e(tot_tp), t_inc(tot_tp), t_capom(tot_tp), t_omega(tot_tp))
            allocate(t_capm(tot_tp), t_varpi(tot_tp), t_lam(tot_tp), t_f(tot_tp), t_cape(tot_tp), t_capf(tot_tp))
         end if
         if (param%ltp_physical) allocate(t_rad(tot_tp), t_dens(tot_tp), t_rot(NDIM, tot_tp))
         if (param%ltp_migration) allocate(t_taua(tot_tp))
         if (param%ltp_physical .and. ltherm) allocate(t_therm(THERMAL_U - 1 + param%yarkovsky_nlayer, tot_tp))
      end if


      ! The add-ons write their streams for these frames, and give their values of the columns they add to frames.arrows.
      ! An add-on on the live system keeps any running counts across dumps; without one, its copy on the first frame does
      allocate(addon_cols(0), addon_bits(0))
      nslots = 0
      select type(snap => system_history%frame(1)%item)
      class is (swiftest_nbody_system)
         call addon_frame_columns(snap, addon_cols, addon_bits)
         if (allocated(snap%addons)) nslots = size(snap%addons)
      end select
      allocate(addon_vals(nf, size(addon_cols)))
      addon_vals(:,:) = 0_I8B
      ladd_writer = .true.
#ifdef COARRAY
      ladd_writer = (this_image() == 1 .or. .not. param%lcoarray)
#endif
      ka = 0
      do ia = 1, nslots
         nullify(addon_ptr)
         if (present(nbody_system_live)) then
            if (allocated(nbody_system_live%addons)) then
               if (ia <= size(nbody_system_live%addons)) addon_ptr => nbody_system_live%addons(ia)%item
            end if
         end if
         if (.not. associated(addon_ptr)) then
            select type(snap => system_history%frame(1)%item)
            class is (swiftest_nbody_system)
               addon_ptr => snap%addons(ia)%item
            end select
         end if
         call addon_ptr%frame_columns(slot_cols, slot_bits)
         if (ladd_writer) then
            call addon_ptr%dump_output(system_history, ia, nf, system_history%arrow_frame_count, &
                                       addon_vals(:, ka + 1:ka + size(slot_cols)), param)
         end if
         ka = ka + size(slot_cols)
      end do

      ! The external perturbers' states at each frame, for looking at the run (a restart reads the child's own frames)
      if (param%lext_pert .and. ladd_writer) call dump_ext_pert_states(system_history, nf, &
                                                                        system_history%arrow_frame_count, outdir, param)

      ! Pack all frames
      pos_pl = 0_I8B
      pos_tp = 0_I8B

      do iframe = 1, nf
         select type(snap => system_history%frame(iframe)%item)
         class is (swiftest_nbody_system)
            npl_f = snap%pl%nbody
            ntp_f = snap%tp%nbody
            f_id(iframe)     = system_history%arrow_frame_count + int(iframe - 1, I8B)
            f_time(iframe)   = snap%t
            rs_kick(iframe)   = merge(1_I4B, 0_I4B, snap%lfirstkick_state)
            rs_energy(iframe) = merge(1_I4B, 0_I4B, snap%lfirstenergy_state)
            if (allocated(snap%rng_state)) then
               write(rs_rng(iframe), '(I0,*(1X,I0))') size(snap%rng_state), snap%rng_state(:)
            else
               rs_rng(iframe) = ""
            end if
            f_npl(iframe)    = npl_f
            f_ntp(iframe)    = ntp_f
            f_pl_off(iframe) = system_history%arrow_pl_offset + pos_pl
            f_tp_off(iframe) = system_history%arrow_tp_offset + pos_tp
            if (param%lmtiny_pl) f_nplm(iframe) = snap%pl%nplm

            f_cb_id(iframe)     = snap%cb%id
            f_cb_Gmass(iframe)  = snap%cb%Gmass
            f_cb_mass(iframe)   = snap%cb%mass
            f_cb_radius(iframe) = snap%cb%radius
            f_cb_density(iframe) = snap%cb%density
            f_cb_rb(:, iframe)  = snap%cb%rb(:)
            f_cb_vb(:, iframe)  = snap%cb%vb(:)
            f_cb_j2(iframe)     = snap%cb%j2rp2
            f_cb_j4(iframe)     = snap%cb%j4rp4
            if (param%lenergy .or. param%lclose) then
               f_cb_GM0(iframe) = snap%cb%GM0
               f_cb_dGM(iframe) = snap%cb%dGM
               f_cb_R0(iframe)  = snap%cb%R0
               f_cb_dR(iframe)  = snap%cb%dR
            end if
            if (param%lrotation) then
               f_cb_Ip(:, iframe)    = snap%cb%Ip(:)
               f_cb_rot(:, iframe)   = snap%cb%rot(:)
               f_cb_rotphase(iframe) = snap%cb%rotphase
               f_cb_L0(:, iframe)    = snap%cb%L0(:)
               f_cb_dL(:, iframe)    = snap%cb%dL(:)
               f_cb_dLmag(iframe)    = snap%cb%dLmag
            end if
            if (param%lrigid_rotation) then
               ! A central body without an attitude holds the zero quaternion, written as NaN
               f_cb_att(:, iframe) = ieee_value(0.0_DP, IEEE_QUIET_NAN)
               if (snap%cb%is_rigid()) f_cb_att(:, iframe) = snap%cb%attitude(:)
            end if
            if (param%nfacet_state > 0) f_facet(:, iframe) = snap%facet_state
            if (param%lfigure_response) then
               f_cb_def(:, iframe) = ieee_value(0.0_DP, IEEE_QUIET_NAN)
               if (allocated(snap%figures)) then
                  k = findloc(snap%figures(:)%id, 0, dim=1)
                  if (k > 0) then
                     if (snap%figures(k)%lresponse) then
                        f_cb_def(:, iframe) = figure_deformation(snap%figures(k), param%nfigure_mode)
                     end if
                  end if
               end if
            end if
            if (param%lfigure_core) then
               f_cb_core(:, iframe) = ieee_value(0.0_DP, IEEE_QUIET_NAN)
               if (snap%cb%core_inertia > 0.0_DP) f_cb_core(:, iframe) = snap%cb%core_rot(:)
            end if
            if (param%lenergy) then
               f_ke_orb(iframe)   = snap%ke_orbit
               f_ke_rot(iframe)   = snap%ke_rot
               f_pe(iframe)       = snap%pe
               f_peext(iframe)    = snap%pe_ext
               f_denum(iframe)    = snap%dE_numerical
               f_demod(iframe)    = snap%dE_modeled
               f_be(iframe)       = snap%be
               f_te(iframe)       = snap%te
               f_ecoll(iframe)    = snap%E_collisions
               f_euntr(iframe)    = snap%E_untracked
               f_gmesc(iframe)    = snap%GMescape
               f_gmbod(iframe)    = snap%GMbodies
               f_L_orb(:, iframe) = snap%L_orbit(:)
               f_L_rot(:, iframe) = snap%L_rot(:)
               f_L_esc(:, iframe) = snap%L_escape(:)
               do k = 1, size(led_names)
                  kl = snap%get_ledger_id(trim(led_names(k)))
                  if (kl == 0) cycle
                  f_led_E(iframe, k)     = snap%ledger(kl)%E
                  f_led_L(:, iframe, k)  = snap%ledger(kl)%L(:)
                  f_led_GM(iframe, k)    = snap%ledger(kl)%GM
               end do
            end if

            ! Pack active pl sorted by ascending id
            if (npl_f > 0) then
               call util_sort(snap%pl%id(1:npl_f), ind)
               do i = 1, npl_f
                  j = ind(i)
                  pos_pl = pos_pl + 1_I8B
                  p_id(pos_pl)    = snap%pl%id(j)
                  p_stat(pos_pl)  = snap%pl%status(j)
                  p_Gmass(pos_pl) = snap%pl%Gmass(j)
                  p_mass(pos_pl)  = snap%pl%mass(j)
                  p_rhill(pos_pl) = snap%pl%rhill(j)
                  if (param%lclose) then
                     p_rad(pos_pl)  = snap%pl%radius(j)
                     p_dens(pos_pl) = snap%pl%density(j)
                  end if
                  do k = 1, nextra
                     p_extra(pos_pl, k) = snap%pl%get_extra_state(k, j)
                  end do

                  if (param%lgr_pseudovel) then
                     call swiftest_gr_pseudovel2vel(param, snap%pl%mu(j), snap%pl%rh(:, j), snap%pl%vh(:, j), vh_true(:))
                  else
                     vh_true(:) = snap%pl%vh(:, j)
                  end if

                  if (lxv) then
                     p_rh(:, pos_pl) = snap%pl%rh(:, j)
                     p_vh(:, pos_pl) = vh_true(:)
                     if (param%lgr_pseudovel) p_pvh(:, pos_pl) = snap%pl%vh(:, j)
                  end if

                  if (lel) then
                     call swiftest_orbel_xv2el(snap%pl%mu(j), snap%pl%rh(1, j), snap%pl%rh(2, j), snap%pl%rh(3, j), &
                                               vh_true(1), vh_true(2), vh_true(3), &
                                               oa, oe, oinc, ocapom, oomega, ocapm, ovarpi, olam, of, ocape, ocapf)
                     p_a(pos_pl)     = oa
                     p_e(pos_pl)     = oe
                     p_inc(pos_pl)   = oinc
                     p_capom(pos_pl) = ocapom
                     p_omega(pos_pl) = oomega
                     p_capm(pos_pl)  = ocapm
                     p_varpi(pos_pl) = ovarpi
                     p_lam(pos_pl)   = olam
                     p_f(pos_pl)     = of
                     ! The eccentric anomaly (deg) is defined only for elliptic orbits and the hyperbolic anomaly (dimensionless:
                     ! it is not an angle) only for hyperbolic ones; each column is NaN for the other orbits
                     p_cape(pos_pl) = merge(ocape, ieee_value(ocape, IEEE_QUIET_NAN), oe < 1.0_DP)
                     p_capf(pos_pl) = merge(ocapf, ieee_value(ocapf, IEEE_QUIET_NAN), oe > 1.0_DP)
                  end if

                  if (param%lrotation) then
                     p_Ip(:, pos_pl)  = snap%pl%Ip(:, j)
                     p_rot(:, pos_pl) = snap%pl%rot(:, j)
                  end if
                  ! A body without an attitude holds the zero quaternion, written as NaN
                  if (param%lrigid_rotation) then
                     p_att(:, pos_pl) = ieee_value(0.0_DP, IEEE_QUIET_NAN)
                     if (allocated(snap%pl%attitude)) then
                        if (any(snap%pl%attitude(:, j) /= 0.0_DP)) p_att(:, pos_pl) = snap%pl%attitude(:, j)
                     end if
                  end if
                  if (param%lfigure_response) then
                     p_def(:, pos_pl) = ieee_value(0.0_DP, IEEE_QUIET_NAN)
                     k = snap%figure_index(snap%pl%id(j))
                     if (k > 0) then
                        if (snap%figures(k)%lresponse) then
                           p_def(:, pos_pl) = figure_deformation(snap%figures(k), param%nfigure_mode)
                        end if
                     end if
                  end if
                  if (param%lfigure_core) then
                     p_core(:, pos_pl) = ieee_value(0.0_DP, IEEE_QUIET_NAN)
                     k = snap%figure_index(snap%pl%id(j))
                     if (k > 0) then
                        if (snap%figures(k)%core_inertia > 0.0_DP) p_core(:, pos_pl) = snap%figures(k)%core_rot(:)
                     end if
                  end if
                  if (ltherm) then
                     p_therm(:, pos_pl) = 0.0_DP
                     if (allocated(snap%pl%thermal)) p_therm(:, pos_pl) = snap%pl%thermal(:, j)
                  end if
               end do
               deallocate(ind)
            end if

            ! Pack active tp sorted by ascending id
            if (ntp_f > 0) then
               call util_sort(snap%tp%id(1:ntp_f), ind)
               do i = 1, ntp_f
                  j = ind(i)
                  pos_tp = pos_tp + 1_I8B
                  t_id(pos_tp)   = snap%tp%id(j)
                  t_stat(pos_tp) = snap%tp%status(j)

                  if (param%lgr_pseudovel) then
                     call swiftest_gr_pseudovel2vel(param, snap%tp%mu(j), snap%tp%rh(:, j), snap%tp%vh(:, j), vh_true(:))
                  else
                     vh_true(:) = snap%tp%vh(:, j)
                  end if

                  if (lxv) then
                     t_rh(:, pos_tp) = snap%tp%rh(:, j)
                     t_vh(:, pos_tp) = vh_true(:)
                     if (param%lgr_pseudovel) t_pvh(:, pos_tp) = snap%tp%vh(:, j)
                  end if

                  if (lel) then
                     call swiftest_orbel_xv2el(snap%tp%mu(j), snap%tp%rh(1, j), snap%tp%rh(2, j), snap%tp%rh(3, j), &
                                               vh_true(1), vh_true(2), vh_true(3), &
                                               oa, oe, oinc, ocapom, oomega, ocapm, ovarpi, olam, of, ocape, ocapf)
                     t_a(pos_tp)     = oa
                     t_e(pos_tp)     = oe
                     t_inc(pos_tp)   = oinc
                     t_capom(pos_tp) = ocapom
                     t_omega(pos_tp) = oomega
                     t_capm(pos_tp)  = ocapm
                     t_varpi(pos_tp) = ovarpi
                     t_lam(pos_tp)   = olam
                     t_f(pos_tp)     = of
                     ! The eccentric anomaly (deg) is defined only for elliptic orbits and the hyperbolic anomaly (dimensionless:
                     ! it is not an angle) only for hyperbolic ones; each column is NaN for the other orbits
                     t_cape(pos_tp) = merge(ocape, ieee_value(ocape, IEEE_QUIET_NAN), oe < 1.0_DP)
                     t_capf(pos_tp) = merge(ocapf, ieee_value(ocapf, IEEE_QUIET_NAN), oe > 1.0_DP)
                  end if

                  if (param%ltp_physical) then
                     t_rad(pos_tp)    = snap%tp%radius(j)
                     t_dens(pos_tp)   = snap%tp%density(j)
                     t_rot(:, pos_tp) = snap%tp%rot(:, j)
                  end if
                  if (param%ltp_migration) t_taua(pos_tp) = snap%tp%tau_a(j)
                  if (param%ltp_physical .and. ltherm) then
                     t_therm(:, pos_tp) = 0.0_DP
                     if (allocated(snap%tp%thermal)) t_therm(:, pos_tp) = snap%tp%thermal(:, j)
                  end if
               end do
               deallocate(ind)
            end if

         end select
         deallocate(system_history%frame(iframe)%item)
      end do

      ! Write frames.arrows and pl_states.arrows (image 1 in Coarray)
#ifdef COARRAY
      if (this_image() == 1 .or. .not. param%lcoarray) then
#endif
         call build_frames_schema(schema, param, addon_cols, addon_bits, &
                                  param%lenergy .and. system_history%larrow_frames_energy, system_history%larrow_density, &
                                  system_history%larrow_cb_dLmag)
         call writer%open(join_path(outdir, "frames.arrows"), schema, lappend=.true., call_identifier="dump frames.arrows")
         call writer%begin_batch(int(nf, I8B), "dump frames.arrows")
         c = 0
         c = c + 1; call writer%set_col(c, f_id,     "dump frames.arrows")
         c = c + 1; call writer%set_col(c, f_time,   "dump frames.arrows")
         c = c + 1; call writer%set_col(c, f_npl,    "dump frames.arrows")
         c = c + 1; call writer%set_col(c, f_ntp,    "dump frames.arrows")
         c = c + 1; call writer%set_col(c, f_pl_off, "dump frames.arrows")
         c = c + 1; call writer%set_col(c, f_tp_off, "dump frames.arrows")
         if (param%lmtiny_pl) then
            c = c + 1; call writer%set_col(c, f_nplm, "dump frames.arrows")
         end if
         do ka = 1, size(addon_cols)
            if (addon_bits(ka) == 64) then
               c = c + 1; call writer%set_col(c, addon_vals(:, ka), "dump frames.arrows")
            else
               c = c + 1; call writer%set_col(c, int(addon_vals(:, ka), I4B), "dump frames.arrows")
            end if
         end do
         c = c + 1; call writer%set_col(c, f_cb_id,     "dump frames.arrows")
         c = c + 1; call writer%set_col(c, f_cb_Gmass,  "dump frames.arrows")
         c = c + 1; call writer%set_col(c, f_cb_mass,   "dump frames.arrows")
         c = c + 1; call writer%set_col(c, f_cb_radius, "dump frames.arrows")
         if (system_history%larrow_density) then
            c = c + 1; call writer%set_col(c, f_cb_density, "dump frames.arrows")
         end if
         c = c + 1; call writer%set_col(c, f_cb_rb,     "dump frames.arrows")
         c = c + 1; call writer%set_col(c, f_cb_vb,     "dump frames.arrows")
         c = c + 1; call writer%set_col(c, f_cb_j2,     "dump frames.arrows")
         c = c + 1; call writer%set_col(c, f_cb_j4,     "dump frames.arrows")
         if (param%lenergy .or. param%lclose) then
            c = c + 1; call writer%set_col(c, f_cb_GM0, "dump frames.arrows")
            c = c + 1; call writer%set_col(c, f_cb_dGM, "dump frames.arrows")
            c = c + 1; call writer%set_col(c, f_cb_R0,  "dump frames.arrows")
            c = c + 1; call writer%set_col(c, f_cb_dR,  "dump frames.arrows")
         end if
         if (param%lrotation) then
            c = c + 1; call writer%set_col(c, f_cb_Ip,       "dump frames.arrows")
            c = c + 1; call writer%set_col(c, f_cb_rot,      "dump frames.arrows")
            c = c + 1; call writer%set_col(c, f_cb_rotphase, "dump frames.arrows")
            c = c + 1; call writer%set_col(c, f_cb_L0,       "dump frames.arrows")
            c = c + 1; call writer%set_col(c, f_cb_dL,       "dump frames.arrows")
            if (system_history%larrow_cb_dLmag) then
               c = c + 1; call writer%set_col(c, f_cb_dLmag,    "dump frames.arrows")
            end if
         end if
         if (param%lrigid_rotation) then
            c = c + 1; call writer%set_col(c, f_cb_att, "dump frames.arrows")
         end if
         if (param%nfacet_state > 0) then
            c = c + 1; call writer%set_col(c, f_facet, "dump frames.arrows")
         end if
         if (param%lfigure_response) then
            c = c + 1; call writer%set_col(c, f_cb_def, "dump frames.arrows")
         end if
         if (param%lfigure_core) then
            c = c + 1; call writer%set_col(c, f_cb_core, "dump frames.arrows")
         end if
         if (param%lenergy .and. system_history%larrow_frames_energy) then
            c = c + 1; call writer%set_col(c, f_ke_orb, "dump frames.arrows")
            c = c + 1; call writer%set_col(c, f_ke_rot, "dump frames.arrows")
            c = c + 1; call writer%set_col(c, f_pe,     "dump frames.arrows")
            c = c + 1; call writer%set_col(c, f_be,     "dump frames.arrows")
            c = c + 1; call writer%set_col(c, f_te,     "dump frames.arrows")
            c = c + 1; call writer%set_col(c, f_ecoll,  "dump frames.arrows")
            c = c + 1; call writer%set_col(c, f_euntr,  "dump frames.arrows")
            c = c + 1; call writer%set_col(c, f_gmesc,  "dump frames.arrows")
            c = c + 1; call writer%set_col(c, f_L_orb,  "dump frames.arrows")
            c = c + 1; call writer%set_col(c, f_L_rot,  "dump frames.arrows")
            c = c + 1; call writer%set_col(c, f_L_esc,  "dump frames.arrows")
         end if
         call writer%write_batch("dump frames.arrows")
         call writer%close("dump frames.arrows")

         ! Conservation values and ledger entries. They are bookkeeping, not state, so they have their own streams
         if (param%lenergy .and. .not. system_history%larrow_frames_energy) then
            rpath = join_path(outdir, "conservation.arrows")
            inquire(file=rpath, exist=lc_exists)
            call build_conservation_schema(schema, param, system_history%larrow_energy_split, system_history%larrow_pe_ext)
            call writer%open(rpath, schema, lappend=lc_exists, call_identifier="dump conservation.arrows")
            call writer%begin_batch(int(nf, I8B), "dump conservation.arrows")
            c = 0
            c = c + 1; call writer%set_col(c, f_id,     "dump conservation.arrows")
            c = c + 1; call writer%set_col(c, f_time,   "dump conservation.arrows")
            c = c + 1; call writer%set_col(c, f_ke_orb, "dump conservation.arrows")
            c = c + 1; call writer%set_col(c, f_ke_rot, "dump conservation.arrows")
            c = c + 1; call writer%set_col(c, f_pe,     "dump conservation.arrows")
            c = c + 1; call writer%set_col(c, f_be,     "dump conservation.arrows")
            c = c + 1; call writer%set_col(c, f_te,     "dump conservation.arrows")
            c = c + 1; call writer%set_col(c, f_ecoll,  "dump conservation.arrows")
            c = c + 1; call writer%set_col(c, f_euntr,  "dump conservation.arrows")
            c = c + 1; call writer%set_col(c, f_gmesc,  "dump conservation.arrows")
            c = c + 1; call writer%set_col(c, f_gmbod,  "dump conservation.arrows")
            c = c + 1; call writer%set_col(c, f_L_orb,  "dump conservation.arrows")
            c = c + 1; call writer%set_col(c, f_L_rot,  "dump conservation.arrows")
            c = c + 1; call writer%set_col(c, f_L_esc,  "dump conservation.arrows")
            if (system_history%larrow_energy_split) then
               c = c + 1; call writer%set_col(c, f_denum,  "dump conservation.arrows")
               c = c + 1; call writer%set_col(c, f_demod,  "dump conservation.arrows")
            end if
            if (param%lext_pert .and. system_history%larrow_pe_ext) then
               c = c + 1; call writer%set_col(c, f_peext, "dump conservation.arrows")
            end if
            call writer%write_batch("dump conservation.arrows")
            call writer%close("dump conservation.arrows")

            if (nled > 0) then
               allocate(l_id(nf * nled), l_time(nf * nled), l_name(nf * nled), l_E(nf * nled), l_GM(nf * nled))
               allocate(l_L(NDIM, nf * nled))
               do iframe = 1, nf
                  do k = 1, nled
                     j = (iframe - 1) * nled + k
                     l_id(j)    = f_id(iframe)
                     l_time(j)  = f_time(iframe)
                     l_name(j)  = led_names(k)
                     l_E(j)     = f_led_E(iframe, k)
                     l_L(:, j)  = f_led_L(:, iframe, k)
                     l_GM(j)    = f_led_GM(iframe, k)
                  end do
               end do
               rpath = join_path(outdir, "ledger.arrows")
               inquire(file=rpath, exist=lc_exists)
               call build_ledger_schema(schema, param)
               call writer%open(rpath, schema, lappend=lc_exists, call_identifier="dump ledger.arrows")
               call writer%begin_batch(int(nf * nled, I8B), "dump ledger.arrows")
               c = 0
               c = c + 1; call writer%set_col(c, l_id,   "dump ledger.arrows")
               c = c + 1; call writer%set_col(c, l_time, "dump ledger.arrows")
               c = c + 1; call writer%set_col(c, l_name, "dump ledger.arrows")
               c = c + 1; call writer%set_col(c, l_E,    "dump ledger.arrows")
               c = c + 1; call writer%set_col(c, l_L,    "dump ledger.arrows")
               c = c + 1; call writer%set_col(c, l_GM,   "dump ledger.arrows")
               call writer%write_batch("dump ledger.arrows")
               call writer%close("dump ledger.arrows")
            end if
         end if

         ! The run state of each frame, for restarting from it
         rpath = join_path(outdir, "run_state.arrows")
         inquire(file=rpath, exist=lc_exists)
         ! Output written before the step was recorded goes on without it
         lgrid = .true.
         if (lc_exists) lgrid = stream_has_column(rpath, "tgrid", "dump run_state.arrows")
         call build_run_state_schema(schema, lgrid)
         call writer%open(rpath, schema, lappend=lc_exists, call_identifier="dump run_state.arrows")
         call writer%begin_batch(int(nf, I8B), "dump run_state.arrows")
         call writer%set_col(1, f_id,      "dump run_state.arrows")
         call writer%set_col(2, f_time,    "dump run_state.arrows")
         call writer%set_col(3, rs_kick,   "dump run_state.arrows")
         call writer%set_col(4, rs_energy, "dump run_state.arrows")
         call writer%set_col(5, rs_rng,    "dump run_state.arrows")
         if (lgrid) then
            ! Every frame of a run is on its one grid of steps
            call writer%set_col(6, spread(param%dt, 1, nf),    "dump run_state.arrows")
            call writer%set_col(7, spread(param%tgrid, 1, nf), "dump run_state.arrows")
         end if
         call writer%write_batch("dump run_state.arrows")
         call writer%close("dump run_state.arrows")

         if (tot_pl > 0_I8B) then
            call build_pl_schema(schema, param, system_history%larrow_density, pl_type)
            call writer%open(join_path(outdir, "pl_states.arrows"), schema, lappend=.true., call_identifier="dump pl_states.arrows")
            call writer%begin_batch(tot_pl, "dump pl_states.arrows")
            c = 0
            c = c + 1; call writer%set_col(c, p_id,    "dump pl_states.arrows")
            c = c + 1; call writer%set_col(c, p_stat,  "dump pl_states.arrows")
            c = c + 1; call writer%set_col(c, p_Gmass, "dump pl_states.arrows")
            c = c + 1; call writer%set_col(c, p_mass,  "dump pl_states.arrows")
            c = c + 1; call writer%set_col(c, p_rhill, "dump pl_states.arrows")
            if (param%lclose) then
               c = c + 1; call writer%set_col(c, p_rad, "dump pl_states.arrows")
               if (system_history%larrow_density) then
                  c = c + 1; call writer%set_col(c, p_dens, "dump pl_states.arrows")
               end if
            end if
            if (lxv) then
               c = c + 1; call writer%set_col(c, p_rh, "dump pl_states.arrows")
               c = c + 1; call writer%set_col(c, p_vh, "dump pl_states.arrows")
               if (param%lgr_pseudovel) then
                  c = c + 1; call writer%set_col(c, p_pvh, "dump pl_states.arrows")
               end if
            end if
            if (lel) then
               c = c + 1; call writer%set_col(c, p_a,     "dump pl_states.arrows")
               c = c + 1; call writer%set_col(c, p_e,     "dump pl_states.arrows")
               c = c + 1; call writer%set_col(c, p_inc,   "dump pl_states.arrows")
               c = c + 1; call writer%set_col(c, p_capom, "dump pl_states.arrows")
               c = c + 1; call writer%set_col(c, p_omega, "dump pl_states.arrows")
               c = c + 1; call writer%set_col(c, p_capm,  "dump pl_states.arrows")
               c = c + 1; call writer%set_col(c, p_varpi, "dump pl_states.arrows")
               c = c + 1; call writer%set_col(c, p_lam,   "dump pl_states.arrows")
               c = c + 1; call writer%set_col(c, p_f,     "dump pl_states.arrows")
               c = c + 1; call writer%set_col(c, p_cape,  "dump pl_states.arrows")
               c = c + 1; call writer%set_col(c, p_capf,  "dump pl_states.arrows")
            end if
            if (param%lrotation) then
               c = c + 1; call writer%set_col(c, p_Ip,  "dump pl_states.arrows")
               c = c + 1; call writer%set_col(c, p_rot, "dump pl_states.arrows")
            end if
            if (param%lrigid_rotation) then
               c = c + 1; call writer%set_col(c, p_att, "dump pl_states.arrows")
            end if
            if (param%lfigure_response) then
               c = c + 1; call writer%set_col(c, p_def, "dump pl_states.arrows")
            end if
            if (param%lfigure_core) then
               c = c + 1; call writer%set_col(c, p_core, "dump pl_states.arrows")
            end if
            if (ltherm) then
               c = c + 1; call writer%set_col(c, p_therm, "dump pl_states.arrows")
            end if
            do k = 1, nextra
               c = c + 1; call writer%set_col(c, p_extra(:, k), "dump pl_states.arrows")
            end do
            call writer%write_batch("dump pl_states.arrows")
            call writer%close("dump pl_states.arrows")
         end if

#ifdef COARRAY
      end if
#endif

      ! Write test particles (single stream in non-Coarray, lock-free per-image shard in Coarray)
      if (.not. param%lcoarray) then
         if (tot_tp > 0_I8B) then
            call build_tp_schema(schema, param)
            call writer%open(join_path(outdir, "tp_states.arrows"), schema, lappend=.true., call_identifier="dump tp_states.arrows")
            call writer%begin_batch(tot_tp, "dump tp_states.arrows")
            c = 0
            c = c + 1; call writer%set_col(c, t_id,   "dump tp_states.arrows")
            c = c + 1; call writer%set_col(c, t_stat, "dump tp_states.arrows")
            if (lxv) then
               c = c + 1; call writer%set_col(c, t_rh, "dump tp_states.arrows")
               c = c + 1; call writer%set_col(c, t_vh, "dump tp_states.arrows")
               if (param%lgr_pseudovel) then
                  c = c + 1; call writer%set_col(c, t_pvh, "dump tp_states.arrows")
               end if
            end if
            if (lel) then
               c = c + 1; call writer%set_col(c, t_a,     "dump tp_states.arrows")
               c = c + 1; call writer%set_col(c, t_e,     "dump tp_states.arrows")
               c = c + 1; call writer%set_col(c, t_inc,   "dump tp_states.arrows")
               c = c + 1; call writer%set_col(c, t_capom, "dump tp_states.arrows")
               c = c + 1; call writer%set_col(c, t_omega, "dump tp_states.arrows")
               c = c + 1; call writer%set_col(c, t_capm,  "dump tp_states.arrows")
               c = c + 1; call writer%set_col(c, t_varpi, "dump tp_states.arrows")
               c = c + 1; call writer%set_col(c, t_lam,   "dump tp_states.arrows")
               c = c + 1; call writer%set_col(c, t_f,     "dump tp_states.arrows")
               c = c + 1; call writer%set_col(c, t_cape,  "dump tp_states.arrows")
               c = c + 1; call writer%set_col(c, t_capf,  "dump tp_states.arrows")
            end if
            if (param%ltp_physical) then
               c = c + 1; call writer%set_col(c, t_rad,  "dump tp_states.arrows")
               c = c + 1; call writer%set_col(c, t_dens, "dump tp_states.arrows")
               c = c + 1; call writer%set_col(c, t_rot,  "dump tp_states.arrows")
            end if
            if (param%ltp_migration) then
               c = c + 1; call writer%set_col(c, t_taua, "dump tp_states.arrows")
            end if
            if (param%ltp_physical .and. ltherm) then
               c = c + 1; call writer%set_col(c, t_therm, "dump tp_states.arrows")
            end if
            call writer%write_batch("dump tp_states.arrows")
            call writer%close("dump tp_states.arrows")
         end if
      else
#ifdef COARRAY
         write(part_suffix, '(".part_",I0.4,".arrows")') this_image()
         call build_tp_frames_schema(schema, param)
         call writer%open(join_path(outdir, "tp_frames" // trim(part_suffix)), schema, lappend=.true., &
                          call_identifier="dump tp_frames shard")
         call writer%begin_batch(int(nf, I8B), "dump tp_frames shard")
         call writer%set_col(1_I4B, f_id,     "dump tp_frames shard")
         call writer%set_col(2_I4B, f_time,   "dump tp_frames shard")
         call writer%set_col(3_I4B, f_ntp,    "dump tp_frames shard")
         call writer%set_col(4_I4B, f_tp_off, "dump tp_frames shard")
         call writer%write_batch("dump tp_frames shard")
         call writer%close("dump tp_frames shard")

         if (tot_tp > 0_I8B) then
            call build_tp_schema(schema, param)
            call writer%open(join_path(outdir, "tp_states" // trim(part_suffix)), schema, lappend=.true., &
                             call_identifier="dump tp_states shard")
            call writer%begin_batch(tot_tp, "dump tp_states shard")
            c = 0
            c = c + 1; call writer%set_col(c, t_id,   "dump tp_states shard")
            c = c + 1; call writer%set_col(c, t_stat, "dump tp_states shard")
            if (lxv) then
               c = c + 1; call writer%set_col(c, t_rh, "dump tp_states shard")
               c = c + 1; call writer%set_col(c, t_vh, "dump tp_states shard")
               if (param%lgr_pseudovel) then
                  c = c + 1; call writer%set_col(c, t_pvh, "dump tp_states shard")
               end if
            end if
            if (lel) then
               c = c + 1; call writer%set_col(c, t_a,     "dump tp_states shard")
               c = c + 1; call writer%set_col(c, t_e,     "dump tp_states shard")
               c = c + 1; call writer%set_col(c, t_inc,   "dump tp_states shard")
               c = c + 1; call writer%set_col(c, t_capom, "dump tp_states shard")
               c = c + 1; call writer%set_col(c, t_omega, "dump tp_states shard")
               c = c + 1; call writer%set_col(c, t_capm,  "dump tp_states shard")
               c = c + 1; call writer%set_col(c, t_varpi, "dump tp_states shard")
               c = c + 1; call writer%set_col(c, t_lam,   "dump tp_states shard")
               c = c + 1; call writer%set_col(c, t_f,     "dump tp_states shard")
               c = c + 1; call writer%set_col(c, t_cape,  "dump tp_states shard")
               c = c + 1; call writer%set_col(c, t_capf,  "dump tp_states shard")
            end if
            if (param%ltp_physical) then
               c = c + 1; call writer%set_col(c, t_rad,  "dump tp_states shard")
               c = c + 1; call writer%set_col(c, t_dens, "dump tp_states shard")
               c = c + 1; call writer%set_col(c, t_rot,  "dump tp_states shard")
            end if
            if (param%ltp_migration) then
               c = c + 1; call writer%set_col(c, t_taua, "dump tp_states shard")
            end if
            if (param%ltp_physical .and. ltherm) then
               c = c + 1; call writer%set_col(c, t_therm, "dump tp_states shard")
            end if
            call writer%write_batch("dump tp_states shard")
            call writer%close("dump tp_states shard")
         end if
#endif
      end if

      ! Refresh bodies.arrows (and bodies_tp shards under Coarray)
      if (present(nbody_system_live)) then
         call nbody_system_live%record_cb(param)
         call nbody_system_live%record_pl(nbody_system_live%pl, param)
         call nbody_system_live%record_tp(nbody_system_live%tp)
#ifdef COARRAY
         if (param%lcoarray) then
            if (this_image() == 1) then
               call write_bodies_table(join_path(outdir, "bodies.arrows"), nbody_system_live%body_registry, param)
            end if
            ! Each image's shard holds its own test particles and those discarded on it. Every image's registry starts
            ! with all of the test particles, and Image 1 writes those to bodies.arrows; the reader takes a discarded
            ! copy over an active one
            associate(reg => nbody_system_live%body_registry)
               do i = 1, reg%n
                  if (trim(adjustl(reg%info(i)%particle_type)) /= TP_TYPE_NAME) cycle
                  if (reg%info(i)%discard_time < huge(1.0_DP)) &
                     call tp_reg%upsert(reg%id(i), reg%info(i), albedo=reg%albedo(i), emissivity=reg%emissivity(i), &
                                        rot_k=reg%rot_k(i), gamma=reg%gamma(i), &
                                        heat_capacity=reg%heat_capacity(i))
               end do
               if (allocated(nbody_system_live%tp)) then
                  do k = 1, nbody_system_live%tp%nbody
                     j = reg%find(nbody_system_live%tp%id(k))
                     if (j > 0) call tp_reg%upsert(reg%id(j), reg%info(j), albedo=reg%albedo(j), &
                                                   emissivity=reg%emissivity(j), rot_k=reg%rot_k(j), gamma=reg%gamma(j), &
                                                   heat_capacity=reg%heat_capacity(j))
                  end do
               end if
            end associate
            call write_bodies_table(join_path(outdir, "bodies_tp" // trim(part_suffix)), tp_reg, param)
            call tp_reg%dealloc()
            sync all
         else
            call write_bodies_table(join_path(outdir, "bodies.arrows"), nbody_system_live%body_registry, param)
         end if
#else
         call write_bodies_table(join_path(outdir, "bodies.arrows"), nbody_system_live%body_registry, param)
#endif
      end if

      call schema%destroy()

      system_history%arrow_frame_count = system_history%arrow_frame_count + int(nf, I8B)
      system_history%arrow_pl_offset   = system_history%arrow_pl_offset + tot_pl
      system_history%arrow_tp_offset   = system_history%arrow_tp_offset + tot_tp

      call system_history%reset()
   end subroutine swiftest_arrow_dump_storage


   subroutine count_stage_bodies(sys_obj, ncount)
      !! author: David A. Minton
      !!
      !! Counts the bodies (central body, massive bodies, and test particles) in a collision stage's nbody system.
      implicit none
      class(base_nbody_system), target, intent(in) :: sys_obj
         !! Before- or after-collision nbody system
      integer(I4B), intent(out) :: ncount
         !! Number of bodies

      ncount = 0
      select type(s => sys_obj)
      class is (swiftest_nbody_system)
         if (allocated(s%cb)) ncount = ncount + 1
         if (allocated(s%pl)) ncount = ncount + s%pl%nbody
         if (allocated(s%tp)) ncount = ncount + s%tp%nbody
      end select
   end subroutine count_stage_bodies


   logical function stage_has_tp(sys_obj)
      !! author: David A. Minton
      !!
      !! Whether a collision stage's nbody system holds any test particle.
      implicit none
      class(base_nbody_system), target, intent(in) :: sys_obj
         !! Before- or after-collision nbody system

      stage_has_tp = .false.
      select type(s => sys_obj)
      class is (swiftest_nbody_system)
         if (allocated(s%tp)) stage_has_tp = (s%tp%nbody > 0)
      end select
   end function stage_has_tp


   subroutine pack_stage_bodies(sys_obj, cid, stage_code, param, pos, &
                                b_cid, b_stage, b_id, b_name, b_ptype, b_Gmass, b_rad, b_rh, b_vh, b_Ip, b_rot)
      !! author: David A. Minton
      !!
      !! Appends the bodies of a collision stage's nbody system to the collision_bodies column buffers: the central body,
      !! then massive bodies by decreasing mass, then test particles by id.
      implicit none
      class(base_nbody_system), target, intent(in) :: sys_obj
         !! Before- or after-collision nbody system
      integer(I4B), intent(in) :: cid, stage_code
         !! Collision id, and stage code (0 for before, 1 for after)
      class(swiftest_parameters), intent(in) :: param
         !! Current run configuration parameters
      integer(I8B), intent(inout) :: pos
         !! Last filled row of the buffers; advanced by the number of bodies appended
      integer(I4B), dimension(:), intent(inout) :: b_cid, b_stage, b_id
         !! Collision id, stage code, and body id columns
      character(len=NAMELEN), dimension(:), intent(inout) :: b_name, b_ptype
         !! Body name and particle type columns
      real(DP), dimension(:), intent(inout) :: b_Gmass, b_rad
         !! G * mass and radius columns
      real(DP), dimension(:,:), intent(inout) :: b_rh, b_vh
         !! Heliocentric position and velocity columns $(3, N)$
      real(DP), dimension(:,:), allocatable, intent(inout) :: b_Ip, b_rot
         !! Principal moments of inertia and rotation vector columns $(3, N)$; filled only when `param%lrotation`
      integer(I4B) :: i, j, n
      integer(I4B), dimension(:), allocatable :: ind

      select type(s => sys_obj)
      class is (swiftest_nbody_system)
         if (allocated(s%cb)) then
            pos = pos + 1_I8B
            b_cid(pos)   = cid
            b_stage(pos) = stage_code
            b_id(pos)    = s%cb%id
            b_name(pos)  = trim(adjustl(s%cb%info%name))
            b_ptype(pos) = trim(adjustl(s%cb%info%particle_type))
            b_Gmass(pos) = s%cb%Gmass
            b_rad(pos)   = s%cb%radius
            b_rh(:, pos) = 0.0_DP
            b_vh(:, pos) = 0.0_DP
            if (param%lrotation) then
               b_Ip(:, pos)  = s%cb%Ip(:)
               b_rot(:, pos) = s%cb%rot(:)
            end if
         end if

         if (allocated(s%pl)) then
            n = s%pl%nbody
            if (n > 0) then
               call util_sort(-s%pl%mass(1:n), ind)
               do i = 1, n
                  j = ind(i)
                  pos = pos + 1_I8B
                  b_cid(pos)   = cid
                  b_stage(pos) = stage_code
                  b_id(pos)    = s%pl%id(j)
                  b_name(pos)  = trim(adjustl(s%pl%info(j)%name))
                  b_ptype(pos) = trim(adjustl(s%pl%info(j)%particle_type))
                  b_Gmass(pos) = s%pl%Gmass(j)
                  if (allocated(s%pl%radius)) then
                     b_rad(pos) = s%pl%radius(j)
                  else
                     b_rad(pos) = 0.0_DP
                  end if
                  b_rh(:, pos) = s%pl%rh(:, j)
                  b_vh(:, pos) = s%pl%vh(:, j)
                  if (param%lrotation) then
                     if (allocated(s%pl%Ip)) then
                        b_Ip(:, pos) = s%pl%Ip(:, j)
                     else
                        b_Ip(:, pos) = 0.0_DP
                     end if
                     if (allocated(s%pl%rot)) then
                        b_rot(:, pos) = s%pl%rot(:, j)
                     else
                        b_rot(:, pos) = 0.0_DP
                     end if
                  end if
               end do
               deallocate(ind)
            end if
         end if

         if (allocated(s%tp)) then
            n = s%tp%nbody
            if (n > 0) then
               call util_sort(s%tp%id(1:n), ind)
               do i = 1, n
                  j = ind(i)
                  pos = pos + 1_I8B
                  b_cid(pos)   = cid
                  b_stage(pos) = stage_code
                  b_id(pos)    = s%tp%id(j)
                  b_name(pos)  = trim(adjustl(s%tp%info(j)%name))
                  b_ptype(pos) = trim(adjustl(s%tp%info(j)%particle_type))
                  b_Gmass(pos) = 0.0_DP
                  b_rad(pos)   = 0.0_DP
                  b_rh(:, pos) = s%tp%rh(:, j)
                  b_vh(:, pos) = s%tp%vh(:, j)
                  if (param%lrotation) then
                     b_Ip(:, pos)  = 0.0_DP
                     b_rot(:, pos) = 0.0_DP
                  end if
               end do
               deallocate(ind)
            end if
         end if
      end select
   end subroutine pack_stage_bodies


   subroutine swiftest_arrow_dump_collisions(collision_history, param)
      !! author: David A. Minton
      !!
      !! Flushes buffered collision/discard events as jagged RecordBatches into
      !! `<param%outfile>/collisions.arrows` and `<param%outfile>/collision_bodies.arrows`.
      !!
      !! Under Coarrays every image holds a copy of the massive bodies, so their collisions happen on every image, and Image 1
      !! writes them. A test particle lives on one image only: Images 2 and up write the collisions of their own test
      !! particles to shards of their own, `collisions.part_NNNN.arrows` and `collision_bodies.part_NNNN.arrows`, whose
      !! offsets count within the shard. The reader merges the shards in.
      implicit none
      class(collision_storage),   intent(inout) :: collision_history
         !! Buffered collision snapshots
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      type(arrow_schema) :: schema
      type(arrow_writer) :: writer
      character(len=:), allocatable :: outdir
      integer(I4B) :: nev, i, k, c, nb, na, reg_idx
      integer(I8B) :: tot_bodies, pos_b
      integer(I4B), dimension(:), allocatable :: ikeep
      character(len=:), allocatable :: coll_file, cbody_file
      character(len=32) :: part_suffix
      logical :: lshard, lkeep, lexists

      integer(I4B), dimension(:), allocatable :: e_cid, e_nbef, e_naft
      integer(I8B), dimension(:), allocatable :: e_boff, e_aoff
      real(DP), dimension(:), allocatable :: e_time, e_qloss
      character(len=NAMELEN), dimension(:), allocatable :: e_regime
      real(DP), dimension(:), allocatable :: e_keob, e_keoa, e_kerb, e_kera, e_peb, e_pea, e_beb, e_bea, e_teb, e_tea
      real(DP), dimension(:,:), allocatable :: e_Lob, e_Loa, e_Lrb, e_Lra

      integer(I4B), dimension(:), allocatable :: b_cid, b_stage, b_id
      character(len=NAMELEN), dimension(:), allocatable :: b_name, b_ptype
      real(DP), dimension(:), allocatable :: b_Gmass, b_rad
      real(DP), dimension(:,:), allocatable :: b_rh, b_vh, b_Ip, b_rot

      if (collision_history%iframe <= 0) return

      outdir = trim(adjustl(param%outfile))
      coll_file = "collisions.arrows"
      cbody_file = "collision_bodies.arrows"
      lshard = .false.
#ifdef COARRAY
      if (param%lcoarray .and. this_image() /= 1) then
         lshard = .true.
         write(part_suffix, '(".part_",I0.4,".arrows")') this_image()
         coll_file = "collisions" // trim(part_suffix)
         cbody_file = "collision_bodies" // trim(part_suffix)
      end if
#endif

      nev = 0
      tot_bodies = 0_I8B
      allocate(ikeep(collision_history%iframe))
      do i = 1, collision_history%iframe
         if (.not. allocated(collision_history%frame(i)%item)) exit
         select type(snap => collision_history%frame(i)%item)
         class is (collision_snapshot)
            ! A shard keeps only the collisions with a test particle in them; Image 1 writes those of massive bodies alone
            if (lshard) then
               lkeep = .false.
               if (allocated(snap%collider)) then
                  if (allocated(snap%collider%before)) lkeep = stage_has_tp(snap%collider%before)
                  if (.not. lkeep .and. allocated(snap%collider%after)) lkeep = stage_has_tp(snap%collider%after)
               end if
               if (.not. lkeep) cycle
            end if
            nev = nev + 1
            ikeep(nev) = i
            if (allocated(snap%collider)) then
               if (allocated(snap%collider%before)) then
                  call count_stage_bodies(snap%collider%before, nb)
                  tot_bodies = tot_bodies + int(nb, I8B)
               end if
               if (allocated(snap%collider%after)) then
                  call count_stage_bodies(snap%collider%after, na)
                  tot_bodies = tot_bodies + int(na, I8B)
               end if
            end if
         end select
      end do

      if (nev == 0) then
         call collision_history%reset()
         return
      end if

      allocate(e_cid(nev), e_time(nev), e_regime(nev), e_qloss(nev))
      allocate(e_nbef(nev), e_boff(nev), e_naft(nev), e_aoff(nev))
      if (param%lenergy) then
         allocate(e_keob(nev), e_keoa(nev), e_kerb(nev), e_kera(nev), e_peb(nev), e_pea(nev), &
                  e_beb(nev), e_bea(nev), e_teb(nev), e_tea(nev))
         allocate(e_Lob(NDIM, nev), e_Loa(NDIM, nev), e_Lrb(NDIM, nev), e_Lra(NDIM, nev))
      end if

      if (tot_bodies > 0_I8B) then
         allocate(b_cid(tot_bodies), b_stage(tot_bodies), b_id(tot_bodies))
         allocate(b_name(tot_bodies), b_ptype(tot_bodies), b_Gmass(tot_bodies), b_rad(tot_bodies))
         allocate(b_rh(NDIM, tot_bodies), b_vh(NDIM, tot_bodies))
         if (param%lrotation) allocate(b_Ip(NDIM, tot_bodies), b_rot(NDIM, tot_bodies))
      end if

      pos_b = 0_I8B
      do k = 1, nev
         select type(snap => collision_history%frame(ikeep(k))%item)
         class is (collision_snapshot)
            e_cid(k)  = snap%collider%collision_id
            e_time(k) = snap%t
            reg_idx   = snap%collider%impactors%regime
            if (reg_idx >= 1 .and. reg_idx <= size(REGIME_NAMES)) then
               e_regime(k) = trim(adjustl(REGIME_NAMES(reg_idx)))
            else
               e_regime(k) = "UNKNOWN"
            end if
            e_qloss(k) = snap%collider%impactors%Qloss

            nb = 0
            if (allocated(snap%collider%before)) call count_stage_bodies(snap%collider%before, nb)
            e_nbef(k) = nb
            e_boff(k) = collision_history%arrow_coll_body_offset + pos_b
            if (nb > 0) then
               call pack_stage_bodies(snap%collider%before, e_cid(k), 0_I4B, param, pos_b, &
                                      b_cid, b_stage, b_id, b_name, b_ptype, b_Gmass, b_rad, b_rh, b_vh, b_Ip, b_rot)
            end if

            na = 0
            if (allocated(snap%collider%after)) call count_stage_bodies(snap%collider%after, na)
            e_naft(k) = na
            e_aoff(k) = collision_history%arrow_coll_body_offset + pos_b
            if (na > 0) then
               call pack_stage_bodies(snap%collider%after, e_cid(k), 1_I4B, param, pos_b, &
                                      b_cid, b_stage, b_id, b_name, b_ptype, b_Gmass, b_rad, b_rh, b_vh, b_Ip, b_rot)
            end if

            if (param%lenergy) then
               e_keob(k)   = snap%collider%ke_orbit(1)
               e_keoa(k)   = snap%collider%ke_orbit(2)
               e_kerb(k)   = snap%collider%ke_rot(1)
               e_kera(k)   = snap%collider%ke_rot(2)
               e_peb(k)    = snap%collider%pe(1)
               e_pea(k)    = snap%collider%pe(2)
               e_beb(k)    = snap%collider%be(1)
               e_bea(k)    = snap%collider%be(2)
               e_teb(k)    = snap%collider%te(1)
               e_tea(k)    = snap%collider%te(2)
               e_Lob(:, k) = snap%collider%L_orbit(:, 1)
               e_Loa(:, k) = snap%collider%L_orbit(:, 2)
               e_Lrb(:, k) = snap%collider%L_rot(:, 1)
               e_Lra(:, k) = snap%collider%L_rot(:, 2)
            end if
         end select
      end do

      call build_collisions_schema(schema, param)
      ! A shard starts with its image's first collision
      inquire(file=join_path(outdir, coll_file), exist=lexists)
      if (.not. lexists) call init_empty_stream(join_path(outdir, coll_file), schema, "init " // coll_file)
      call writer%open(join_path(outdir, coll_file), schema, lappend=.true., call_identifier="dump collisions.arrows")
      call writer%begin_batch(int(nev, I8B), "dump collisions.arrows")
      c = 0
      c = c + 1; call writer%set_col(c, e_cid,    "dump collisions.arrows")
      c = c + 1; call writer%set_col(c, e_time,   "dump collisions.arrows")
      c = c + 1; call writer%set_col(c, e_regime, "dump collisions.arrows")
      c = c + 1; call writer%set_col(c, e_qloss,  "dump collisions.arrows")
      c = c + 1; call writer%set_col(c, e_nbef,   "dump collisions.arrows")
      c = c + 1; call writer%set_col(c, e_boff,   "dump collisions.arrows")
      c = c + 1; call writer%set_col(c, e_naft,   "dump collisions.arrows")
      c = c + 1; call writer%set_col(c, e_aoff,   "dump collisions.arrows")
      if (param%lenergy) then
         c = c + 1; call writer%set_col(c, e_keob, "dump collisions.arrows")
         c = c + 1; call writer%set_col(c, e_keoa, "dump collisions.arrows")
         c = c + 1; call writer%set_col(c, e_kerb, "dump collisions.arrows")
         c = c + 1; call writer%set_col(c, e_kera, "dump collisions.arrows")
         c = c + 1; call writer%set_col(c, e_peb,  "dump collisions.arrows")
         c = c + 1; call writer%set_col(c, e_pea,  "dump collisions.arrows")
         c = c + 1; call writer%set_col(c, e_beb,  "dump collisions.arrows")
         c = c + 1; call writer%set_col(c, e_bea,  "dump collisions.arrows")
         c = c + 1; call writer%set_col(c, e_teb,  "dump collisions.arrows")
         c = c + 1; call writer%set_col(c, e_tea,  "dump collisions.arrows")
         c = c + 1; call writer%set_col(c, e_Lob,  "dump collisions.arrows")
         c = c + 1; call writer%set_col(c, e_Loa,  "dump collisions.arrows")
         c = c + 1; call writer%set_col(c, e_Lrb,  "dump collisions.arrows")
         c = c + 1; call writer%set_col(c, e_Lra,  "dump collisions.arrows")
      end if
      call writer%write_batch("dump collisions.arrows")
      call writer%close("dump collisions.arrows")

      if (tot_bodies > 0_I8B) then
         call build_coll_bodies_schema(schema, param)
         inquire(file=join_path(outdir, cbody_file), exist=lexists)
         if (.not. lexists) call init_empty_stream(join_path(outdir, cbody_file), schema, "init " // cbody_file)
         call writer%open(join_path(outdir, cbody_file), schema, lappend=.true., &
                          call_identifier="dump collision_bodies.arrows")
         call writer%begin_batch(tot_bodies, "dump collision_bodies.arrows")
         c = 0
         c = c + 1; call writer%set_col(c, b_cid,   "dump collision_bodies.arrows")
         c = c + 1; call writer%set_col(c, b_stage, "dump collision_bodies.arrows")
         c = c + 1; call writer%set_col(c, b_id,    "dump collision_bodies.arrows")
         c = c + 1; call writer%set_col(c, b_name,  "dump collision_bodies.arrows")
         c = c + 1; call writer%set_col(c, b_ptype, "dump collision_bodies.arrows")
         c = c + 1; call writer%set_col(c, b_Gmass, "dump collision_bodies.arrows")
         c = c + 1; call writer%set_col(c, b_rad,   "dump collision_bodies.arrows")
         c = c + 1; call writer%set_col(c, b_rh,    "dump collision_bodies.arrows")
         c = c + 1; call writer%set_col(c, b_vh,    "dump collision_bodies.arrows")
         if (param%lrotation) then
            c = c + 1; call writer%set_col(c, b_Ip,  "dump collision_bodies.arrows")
            c = c + 1; call writer%set_col(c, b_rot, "dump collision_bodies.arrows")
         end if
         call writer%write_batch("dump collision_bodies.arrows")
         call writer%close("dump collision_bodies.arrows")
      end if
      call schema%destroy()

      collision_history%arrow_coll_body_offset = collision_history%arrow_coll_body_offset + tot_bodies
      call collision_history%reset()
   end subroutine swiftest_arrow_dump_collisions


   subroutine swiftest_arrow_dump_encounters(encounter_history, param)
      !! author: David A. Minton
      !!
      !! Routes buffered encounter snapshots into normalized `closest_encounters.arrows` (flat pairwise)
      !! and `encounter_frames.arrows` + `encounter_pl_states.arrows` + `encounter_tp_states.arrows` (ragged trajectory).
      implicit none
      class(encounter_storage),   intent(inout) :: encounter_history
         !! Buffered encounter snapshots
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      type(arrow_schema) :: schema
      type(arrow_writer) :: writer
      character(len=:), allocatable :: outdir, closest_file, ef_file, epl_file, etp_file
      logical :: lexists
      integer(I4B) :: i, j, c, nclosest, ntraj, npl_s, ntp_s, ic, it
      integer(I8B) :: tot_epl, tot_etp, pos_epl, pos_etp
#ifdef COARRAY
      character(len=32) :: part_suffix
#endif

      ! Closest encounter flat buffers
      real(DP), dimension(:), allocatable :: c_time, c_dmin, c_gm1, c_gm2, c_rad1, c_rad2
      integer(I8B), dimension(:), allocatable :: c_iloop
      integer(I4B), dimension(:), allocatable :: c_id1, c_id2
      real(DP), dimension(:,:), allocatable :: c_r1, c_v1, c_r2, c_v2, c_Ip1, c_rot1, c_Ip2, c_rot2

      ! Trajectory encounter ragged buffers
      integer(I8B), dimension(:), allocatable :: ef_id, ef_iloop, ef_pl_off, ef_tp_off
      integer(I4B), dimension(:), allocatable :: ef_irec, ef_npl, ef_ntp
      real(DP), dimension(:), allocatable :: ef_time
      integer(I4B), dimension(:), allocatable :: ep_id, et_id
      real(DP), dimension(:), allocatable :: ep_gm, ep_rad
      real(DP), dimension(:,:), allocatable :: ep_rh, ep_vh, ep_Ip, ep_rot, et_rh, et_vh

      if (encounter_history%iframe <= 0) return

      outdir = trim(adjustl(param%outfile))
      closest_file = "closest_encounters.arrows"
      ef_file      = "encounter_frames.arrows"
      epl_file     = "encounter_pl_states.arrows"
      etp_file     = "encounter_tp_states.arrows"
#ifdef COARRAY
      if (param%lcoarray .and. this_image() /= 1) then
         write(part_suffix, '(".part_",I0.4,".arrows")') this_image()
         closest_file = "closest_encounters" // trim(part_suffix)
         ef_file      = "encounter_frames" // trim(part_suffix)
         epl_file     = "encounter_pl_states" // trim(part_suffix)
         etp_file     = "encounter_tp_states" // trim(part_suffix)
      end if
#endif
      nclosest = 0
      ntraj    = 0
      tot_epl  = 0_I8B
      tot_etp  = 0_I8B

      do i = 1, encounter_history%iframe
         if (.not. allocated(encounter_history%frame(i)%item)) exit
         select type(snap => encounter_history%frame(i)%item)
         class is (encounter_snapshot)
            npl_s = 0; ntp_s = 0
            if (allocated(snap%pl)) then
               select type(p => snap%pl)
               class is (swiftest_pl)
                  npl_s = p%nbody
               end select
            end if
            if (allocated(snap%tp)) then
               select type(tp => snap%tp)
               class is (swiftest_tp)
                  ntp_s = tp%nbody
               end select
            end if
            if (trim(adjustl(snap%kind)) == "closest") then
               if ((npl_s == 2) .or. (npl_s == 1 .and. ntp_s == 1)) nclosest = nclosest + 1
            else
               ntraj = ntraj + 1
               tot_epl = tot_epl + int(npl_s, I8B)
               tot_etp = tot_etp + int(ntp_s, I8B)
            end if
         end select
      end do

      if (nclosest > 0) then
         allocate(c_time(nclosest), c_iloop(nclosest), c_id1(nclosest), c_id2(nclosest), c_dmin(nclosest))
         allocate(c_r1(NDIM, nclosest), c_v1(NDIM, nclosest), c_r2(NDIM, nclosest), c_v2(NDIM, nclosest))
         allocate(c_gm1(nclosest), c_gm2(nclosest))
         if (param%lclose) allocate(c_rad1(nclosest), c_rad2(nclosest))
         if (param%lrotation) then
            allocate(c_Ip1(NDIM, nclosest), c_rot1(NDIM, nclosest), c_Ip2(NDIM, nclosest), c_rot2(NDIM, nclosest))
         end if
      end if

      if (ntraj > 0) then
         allocate(ef_id(ntraj), ef_time(ntraj), ef_iloop(ntraj), ef_irec(ntraj))
         allocate(ef_npl(ntraj), ef_ntp(ntraj), ef_pl_off(ntraj), ef_tp_off(ntraj))
         if (tot_epl > 0_I8B) then
            allocate(ep_id(tot_epl), ep_gm(tot_epl), ep_rh(NDIM, tot_epl), ep_vh(NDIM, tot_epl))
            if (param%lclose) allocate(ep_rad(tot_epl))
            if (param%lrotation) allocate(ep_Ip(NDIM, tot_epl), ep_rot(NDIM, tot_epl))
         end if
         if (tot_etp > 0_I8B) then
            allocate(et_id(tot_etp), et_rh(NDIM, tot_etp), et_vh(NDIM, tot_etp))
         end if
      end if

      ic = 0; it = 0
      pos_epl = 0_I8B; pos_etp = 0_I8B

      do i = 1, encounter_history%iframe
         if (.not. allocated(encounter_history%frame(i)%item)) exit
         select type(snap => encounter_history%frame(i)%item)
         class is (encounter_snapshot)
            if (trim(adjustl(snap%kind)) == "closest") then
               select type(p => snap%pl)
               class is (swiftest_pl)
                  if (p%nbody == 2) then
                     ic = ic + 1
                     c_time(ic)  = snap%t
                     c_iloop(ic) = snap%iloop
                     c_id1(ic)   = p%id(1)
                     c_id2(ic)   = p%id(2)
                     c_r1(:, ic) = p%rh(:, 1)
                     c_v1(:, ic) = p%vh(:, 1)
                     c_r2(:, ic) = p%rh(:, 2)
                     c_v2(:, ic) = p%vh(:, 2)
                     c_dmin(ic)  = norm2(p%rh(:, 2) - p%rh(:, 1))
                     c_gm1(ic)   = p%Gmass(1)
                     c_gm2(ic)   = p%Gmass(2)
                     if (param%lclose) then
                        c_rad1(ic) = p%radius(1)
                        c_rad2(ic) = p%radius(2)
                     end if
                     if (param%lrotation) then
                        c_Ip1(:, ic)  = p%Ip(:, 1)
                        c_rot1(:, ic) = p%rot(:, 1)
                        c_Ip2(:, ic)  = p%Ip(:, 2)
                        c_rot2(:, ic) = p%rot(:, 2)
                     end if
                  else if (p%nbody == 1 .and. allocated(snap%tp)) then
                     select type(tp => snap%tp)
                     class is (swiftest_tp)
                        if (tp%nbody == 1) then
                           ic = ic + 1
                           c_time(ic)  = snap%t
                           c_iloop(ic) = snap%iloop
                           c_id1(ic)   = p%id(1)
                           c_id2(ic)   = tp%id(1)
                           c_r1(:, ic) = p%rh(:, 1)
                           c_v1(:, ic) = p%vh(:, 1)
                           c_r2(:, ic) = tp%rh(:, 1)
                           c_v2(:, ic) = tp%vh(:, 1)
                           c_dmin(ic)  = norm2(tp%rh(:, 1) - p%rh(:, 1))
                           c_gm1(ic)   = p%Gmass(1)
                           c_gm2(ic)   = 0.0_DP
                           if (param%lclose) then
                              c_rad1(ic) = p%radius(1)
                              c_rad2(ic) = 0.0_DP
                           end if
                           if (param%lrotation) then
                              c_Ip1(:, ic)  = p%Ip(:, 1)
                              c_rot1(:, ic) = p%rot(:, 1)
                              c_Ip2(:, ic)  = 0.0_DP
                              c_rot2(:, ic) = 0.0_DP
                           end if
                        end if
                     end select
                  end if
               end select
            else
               it = it + 1
               ef_id(it)     = encounter_history%arrow_enc_frame_count + int(it - 1, I8B)
               ef_time(it)   = snap%t
               ef_iloop(it)  = snap%iloop
               ef_irec(it)   = snap%irec
               ef_pl_off(it) = encounter_history%arrow_enc_pl_offset + pos_epl
               ef_tp_off(it) = encounter_history%arrow_enc_tp_offset + pos_etp
               ef_npl(it)    = 0
               ef_ntp(it)    = 0
               if (allocated(snap%pl)) then
                  select type(p => snap%pl)
                  class is (swiftest_pl)
                     ef_npl(it) = p%nbody
                     do j = 1, p%nbody
                        pos_epl = pos_epl + 1_I8B
                        ep_id(pos_epl)    = p%id(j)
                        ep_gm(pos_epl)    = p%Gmass(j)
                        ep_rh(:, pos_epl) = p%rh(:, j)
                        ep_vh(:, pos_epl) = p%vh(:, j)
                        if (param%lclose) ep_rad(pos_epl) = p%radius(j)
                        if (param%lrotation) then
                           ep_Ip(:, pos_epl)  = p%Ip(:, j)
                           ep_rot(:, pos_epl) = p%rot(:, j)
                        end if
                     end do
                  end select
               end if
               if (allocated(snap%tp)) then
                  select type(tp => snap%tp)
                  class is (swiftest_tp)
                     ef_ntp(it) = tp%nbody
                     do j = 1, tp%nbody
                        pos_etp = pos_etp + 1_I8B
                        et_id(pos_etp)    = tp%id(j)
                        et_rh(:, pos_etp) = tp%rh(:, j)
                        et_vh(:, pos_etp) = tp%vh(:, j)
                     end do
                  end select
               end if
            end if
         end select
      end do

      if (nclosest > 0 .and. param%lenc_save_closest) then
         call build_closest_schema(schema, param)
         inquire(file=join_path(outdir, closest_file), exist=lexists)
         if (.not. lexists) call init_empty_stream(join_path(outdir, closest_file), schema, "init " // closest_file)
         call writer%open(join_path(outdir, closest_file), schema, lappend=.true., &
                          call_identifier="dump closest_encounters.arrows")
         call writer%begin_batch(int(nclosest, I8B), "dump closest_encounters.arrows")
         c = 0
         c = c + 1; call writer%set_col(c, c_time,  "dump closest_encounters.arrows")
         c = c + 1; call writer%set_col(c, c_iloop, "dump closest_encounters.arrows")
         c = c + 1; call writer%set_col(c, c_id1,   "dump closest_encounters.arrows")
         c = c + 1; call writer%set_col(c, c_id2,   "dump closest_encounters.arrows")
         c = c + 1; call writer%set_col(c, c_dmin,  "dump closest_encounters.arrows")
         c = c + 1; call writer%set_col(c, c_r1,    "dump closest_encounters.arrows")
         c = c + 1; call writer%set_col(c, c_v1,    "dump closest_encounters.arrows")
         c = c + 1; call writer%set_col(c, c_r2,    "dump closest_encounters.arrows")
         c = c + 1; call writer%set_col(c, c_v2,    "dump closest_encounters.arrows")
         c = c + 1; call writer%set_col(c, c_gm1,   "dump closest_encounters.arrows")
         c = c + 1; call writer%set_col(c, c_gm2,   "dump closest_encounters.arrows")
         if (param%lclose) then
            c = c + 1; call writer%set_col(c, c_rad1, "dump closest_encounters.arrows")
            c = c + 1; call writer%set_col(c, c_rad2, "dump closest_encounters.arrows")
         end if
         if (param%lrotation) then
            c = c + 1; call writer%set_col(c, c_Ip1,  "dump closest_encounters.arrows")
            c = c + 1; call writer%set_col(c, c_rot1, "dump closest_encounters.arrows")
            c = c + 1; call writer%set_col(c, c_Ip2,  "dump closest_encounters.arrows")
            c = c + 1; call writer%set_col(c, c_rot2, "dump closest_encounters.arrows")
         end if
         call writer%write_batch("dump closest_encounters.arrows")
         call writer%close("dump closest_encounters.arrows")
      end if

      if (ntraj > 0 .and. param%lenc_save_trajectory) then
         call build_enc_frames_schema(schema, param)
         inquire(file=join_path(outdir, ef_file), exist=lexists)
         if (.not. lexists) call init_empty_stream(join_path(outdir, ef_file), schema, "init " // ef_file)
         call writer%open(join_path(outdir, ef_file), schema, lappend=.true., &
                          call_identifier="dump encounter_frames.arrows")
         call writer%begin_batch(int(ntraj, I8B), "dump encounter_frames.arrows")
         call writer%set_col(1_I4B, ef_id,     "dump encounter_frames.arrows")
         call writer%set_col(2_I4B, ef_time,   "dump encounter_frames.arrows")
         call writer%set_col(3_I4B, ef_iloop,  "dump encounter_frames.arrows")
         call writer%set_col(4_I4B, ef_irec,   "dump encounter_frames.arrows")
         call writer%set_col(5_I4B, ef_npl,    "dump encounter_frames.arrows")
         call writer%set_col(6_I4B, ef_ntp,    "dump encounter_frames.arrows")
         call writer%set_col(7_I4B, ef_pl_off, "dump encounter_frames.arrows")
         call writer%set_col(8_I4B, ef_tp_off, "dump encounter_frames.arrows")
         call writer%write_batch("dump encounter_frames.arrows")
         call writer%close("dump encounter_frames.arrows")

         if (tot_epl > 0_I8B) then
            call build_enc_pl_schema(schema, param)
            inquire(file=join_path(outdir, epl_file), exist=lexists)
            if (.not. lexists) call init_empty_stream(join_path(outdir, epl_file), schema, "init " // epl_file)
            call writer%open(join_path(outdir, epl_file), schema, lappend=.true., &
                             call_identifier="dump encounter_pl_states.arrows")
            call writer%begin_batch(tot_epl, "dump encounter_pl_states.arrows")
            c = 0
            c = c + 1; call writer%set_col(c, ep_id, "dump encounter_pl_states.arrows")
            c = c + 1; call writer%set_col(c, ep_gm, "dump encounter_pl_states.arrows")
            c = c + 1; call writer%set_col(c, ep_rh, "dump encounter_pl_states.arrows")
            c = c + 1; call writer%set_col(c, ep_vh, "dump encounter_pl_states.arrows")
            if (param%lclose) then
               c = c + 1; call writer%set_col(c, ep_rad, "dump encounter_pl_states.arrows")
            end if
            if (param%lrotation) then
               c = c + 1; call writer%set_col(c, ep_Ip,  "dump encounter_pl_states.arrows")
               c = c + 1; call writer%set_col(c, ep_rot, "dump encounter_pl_states.arrows")
            end if
            call writer%write_batch("dump encounter_pl_states.arrows")
            call writer%close("dump encounter_pl_states.arrows")
         end if

         if (tot_etp > 0_I8B) then
            call build_enc_tp_schema(schema, param)
            inquire(file=join_path(outdir, etp_file), exist=lexists)
            if (.not. lexists) call init_empty_stream(join_path(outdir, etp_file), schema, "init " // etp_file)
            call writer%open(join_path(outdir, etp_file), schema, lappend=.true., &
                             call_identifier="dump encounter_tp_states.arrows")
            call writer%begin_batch(tot_etp, "dump encounter_tp_states.arrows")
            call writer%set_col(1_I4B, et_id, "dump encounter_tp_states.arrows")
            call writer%set_col(2_I4B, et_rh, "dump encounter_tp_states.arrows")
            call writer%set_col(3_I4B, et_vh, "dump encounter_tp_states.arrows")
            call writer%write_batch("dump encounter_tp_states.arrows")
            call writer%close("dump encounter_tp_states.arrows")
         end if

         encounter_history%arrow_enc_frame_count = encounter_history%arrow_enc_frame_count + int(ntraj, I8B)
         encounter_history%arrow_enc_pl_offset   = encounter_history%arrow_enc_pl_offset + tot_epl
         encounter_history%arrow_enc_tp_offset   = encounter_history%arrow_enc_tp_offset + tot_etp
      end if

      call schema%destroy()
      call encounter_history%reset()
   end subroutine swiftest_arrow_dump_encounters


   ! =========================================================================
   ! Random-Access Reader & Bitwise-Exact RESTART Routines
   ! =========================================================================

   subroutine find_time_row(reader, target_t, dt, out_batch, out_row, out_time, lfrom_end, lfound)
      !! author: David A. Minton
      !!
      !! Finds the first row of a time-ordered stream with time at or after `target_t` (within tolerance), or the last
      !! row if there is none, and leaves its batch loaded in the reader. The stream is in the order of the run: "after"
      !! is in the direction of time given by the sign of dt, so earlier in a backward run.
      implicit none
      type(arrow_reader), intent(inout) :: reader
         !! Open reader of a stream with a time column
      real(DP),           intent(in)    :: target_t, dt
         !! Time to find and step size (sets the time-matching tolerance, and with its sign the direction of time)
      integer(I8B),       intent(out)   :: out_batch, out_row
         !! Batch index and row index within that batch of the row found
      real(DP),           intent(out)   :: out_time
         !! Time of the row found
      logical,            intent(in)    :: lfrom_end
         !! Search from the last batch backwards instead of from the first batch forwards
      logical,            intent(out)   :: lfound
         !! .true. if a row was found (.false. only when the stream has no rows)
      integer(I8B) :: b, r, nrows, last_b, last_r
      real(DP) :: tol, last_t, tdir, st
      real(DP), dimension(:), allocatable :: t_col

      lfound    = .false.
      out_batch = -1_I8B
      out_row   = 0_I8B
      out_time  = target_t
      if (reader%nbatches <= 0_I8B) return

      tol = time_tol(target_t, dt)
      ! Times are compared along the direction of the run, as st = tdir * t, which increases down the stream
      tdir = time_dir(dt)
      st = tdir * target_t

      if (lfrom_end) then
         do b = reader%nbatches, 1_I8B, -1_I8B
            call reader%read_batch(b, nrows, "find_time_row")
            if (nrows <= 0_I8B) cycle
            allocate(t_col(nrows))
            call reader%get_col("time", t_col, "find_time_row")
            t_col(:) = tdir * t_col(:)
            if (b == reader%nbatches .and. st > t_col(nrows) + tol) then
               out_batch = b
               out_row   = nrows
               out_time  = tdir * t_col(nrows)
               lfound    = .true.
               deallocate(t_col)
               return
            end if
            if (t_col(1) <= st + tol .or. b == 1_I8B) then
               out_batch = b
               out_row   = nrows
               out_time  = tdir * t_col(nrows)
               do r = 1_I8B, nrows
                  if (t_col(r) >= st - tol) then
                     out_row  = r
                     out_time = tdir * t_col(r)
                     exit
                  end if
               end do
               lfound = .true.
               deallocate(t_col)
               return
            end if
            deallocate(t_col)
         end do
      else
         last_b = 0_I8B
         last_r = 0_I8B
         last_t = target_t
         do b = 1_I8B, reader%nbatches
            call reader%read_batch(b, nrows, "find_time_row")
            if (nrows <= 0_I8B) cycle
            allocate(t_col(nrows))
            call reader%get_col("time", t_col, "find_time_row")
            t_col(:) = tdir * t_col(:)
            last_b = b
            last_r = nrows
            last_t = tdir * t_col(nrows)
            if (t_col(nrows) >= st - tol) then
               out_batch = b
               out_row   = nrows
               out_time  = tdir * t_col(nrows)
               do r = 1_I8B, nrows
                  if (t_col(r) >= st - tol) then
                     out_row  = r
                     out_time = tdir * t_col(r)
                     exit
                  end if
               end do
               lfound = .true.
               deallocate(t_col)
               return
            end if
            deallocate(t_col)
         end do
         if (last_b > 0_I8B) then
            call reader%read_batch(last_b, nrows, "find_time_row")
            out_batch = last_b
            out_row   = last_r
            out_time  = last_t
            lfound    = .true.
         end if
      end if
   end subroutine find_time_row


   subroutine check_thermal_width(nsaved, nrun, filepath)
      !! author: David A. Minton
      !!
      !! Stops a restart whose YARKOVSKY_NLAYER differs from that of the run it continues: the saved thermal states have
      !! another number of layers, and the output streams it appends to hold that run's number.
      implicit none
      integer(I4B),     intent(in) :: nsaved
         !! Number of rows of the saved thermal states
      integer(I4B),     intent(in) :: nrun
         !! Number of rows of the thermal states of this run
      character(len=*), intent(in) :: filepath
         !! Path of the stream the states come from

      if (nsaved == nrun) return
      write(ERROR_UNIT, '(A,I0,A,I0,A)') "Error: YARKOVSKY_NLAYER is ", nrun - THERMAL_U + 1, &
         " but the thermal states in " // trim(filepath) // " have ", nsaved - THERMAL_U + 1, &
         " layers. A run keeps the number of layers it started with."
      call base_util_exit(FAILURE)
   end subroutine check_thermal_width


   subroutine read_pl_slice(filepath, row_offset, npl, pl, param, lpseudo_found, deformation, core_rot)
      !! author: David A. Minton
      !!
      !! Reads one frame's massive body rows from pl_states.arrows into a massive body object. Velocities come from
      !! `gr_pseudo_vh` when GR is on and the column exists.
      implicit none
      character(len=*),           intent(in)    :: filepath
         !! Path of the pl_states stream file
      integer(I8B),               intent(in)    :: row_offset
         !! Number of rows before the frame's first row (0-based offset)
      integer(I4B),               intent(in)    :: npl
         !! Number of massive bodies in the frame
      class(swiftest_pl),         intent(inout) :: pl
         !! Swiftest massive body object that receives the values
      class(swiftest_parameters), intent(in)    :: param
         !! Current run configuration parameters
      logical,                    intent(out)   :: lpseudo_found
         !! .true. if the velocities read are GR pseudovelocities
      real(DP), dimension(:,:),   intent(out), optional :: deformation
         !! The deformation of each body's figure (figure_deformation, one column per body), NaN for none
      real(DP), dimension(:,:),   intent(out), optional :: core_rot
         !! The angular velocity of each body's fluid core (NDIM, npl), NaN for none

      type(arrow_reader) :: reader
      integer(I8B) :: nbatches, nrows, b, cum, lo_g, hi_g, lo_b, hi_b, copied, ncopy, d1, d2
      integer(I4B) :: ncols, k, nthermal, ndef
      logical :: lhas_mass, lhas_rhill, lhas_rad, lhas_dens, lhas_rh, lhas_vh, lhas_pvh, lhas_el, lhas_rot, lhas_stat
      real(DP), dimension(:,:), allocatable :: th_buf
      integer(I4B), dimension(:), allocatable :: i_buf
      real(DP), dimension(:), allocatable :: r_buf
      real(DP), dimension(:,:), allocatable :: v_buf
      logical, dimension(:), allocatable :: lderive

      lpseudo_found = .false.
      if (npl <= 0) return
      allocate(lderive(npl))
      lderive(:) = .true.

      call reader%open(filepath, nbatches, ncols, "read_pl_slice")
      lhas_stat  = reader%has_col("status")
      lhas_mass  = reader%has_col("mass")
      lhas_rhill = reader%has_col("rhill")
      lhas_rad   = reader%has_col("radius")
      lhas_dens  = reader%has_col("density")
      lhas_rh    = reader%has_col("rh")
      lhas_vh    = reader%has_col("vh")
      lhas_pvh   = reader%has_col("gr_pseudo_vh")
      lhas_el    = reader%has_col("a") .and. reader%has_col("e") .and. reader%has_col("inc") .and. &
                  reader%has_col("capom") .and. reader%has_col("omega") .and. reader%has_col("capm")
      lhas_rot   = reader%has_col("Ip") .and. reader%has_col("rot")

      lpseudo_found = param%lgr_pseudovel .and. lhas_pvh
      if ((param%in_form == "EL" .or. param%in_form == "XVEL") .and. lhas_el) then
         if (.not. allocated(pl%a))     allocate(pl%a(npl))
         if (.not. allocated(pl%e))     allocate(pl%e(npl))
         if (.not. allocated(pl%inc))   allocate(pl%inc(npl))
         if (.not. allocated(pl%capom)) allocate(pl%capom(npl))
         if (.not. allocated(pl%omega)) allocate(pl%omega(npl))
         if (.not. allocated(pl%capm))  allocate(pl%capm(npl))
      end if

      cum    = 0_I8B
      copied = 0_I8B
      lo_g   = row_offset
      hi_g   = row_offset + int(npl, I8B)

      do b = 1_I8B, nbatches
         call reader%read_batch(b, nrows, "read_pl_slice")
         if (nrows <= 0_I8B) cycle
         if (cum + nrows <= lo_g) then
            cum = cum + nrows
            cycle
         end if
         if (cum >= hi_g) exit

         lo_b  = max(1_I8B, lo_g - cum + 1_I8B)
         hi_b  = min(nrows, hi_g - cum)
         ncopy = hi_b - lo_b + 1_I8B
         d1    = copied + 1_I8B
         d2    = copied + ncopy

         allocate(i_buf(nrows), r_buf(nrows), v_buf(NDIM, nrows))

         call reader%get_col("id", i_buf, "read_pl_slice")
         pl%id(d1:d2) = i_buf(lo_b:hi_b)

         if (lhas_stat) then
            call reader%get_col("status", i_buf, "read_pl_slice")
            pl%status(d1:d2) = i_buf(lo_b:hi_b)
         else
            pl%status(d1:d2) = ACTIVE
         end if

         call reader%get_col("Gmass", r_buf, "read_pl_slice")
         pl%Gmass(d1:d2) = r_buf(lo_b:hi_b)

         if (lhas_mass) then
            call reader%get_col("mass", r_buf, "read_pl_slice")
            pl%mass(d1:d2) = r_buf(lo_b:hi_b)
         else
            pl%mass(d1:d2) = pl%Gmass(d1:d2) / param%GU
         end if

         if (lhas_rhill) then
            call reader%get_col("rhill", r_buf, "read_pl_slice")
            pl%rhill(d1:d2) = r_buf(lo_b:hi_b)
         end if

         if (param%lclose) then
            if (lhas_rad) then
               call reader%get_col("radius", r_buf, "read_pl_slice")
               pl%radius(d1:d2) = r_buf(lo_b:hi_b)
            else
               pl%radius(d1:d2) = 0.0_DP
            end if
            if (lhas_dens) then
               call reader%get_col("density", r_buf, "read_pl_slice")
               ! A missing density is NaN, which an ordered comparison would flag as invalid
               where (ieee_is_nan(r_buf(lo_b:hi_b))) r_buf(lo_b:hi_b) = 0.0_DP
               lderive(d1:d2) = .not. (r_buf(lo_b:hi_b) > 0.0_DP)
               where (.not. lderive(d1:d2)) pl%density(d1:d2) = r_buf(lo_b:hi_b)
            end if
         end if

         if ((param%in_form == "XV" .or. param%in_form == "XVEL") .and. lhas_rh) then
            call reader%get_col("rh", v_buf, "read_pl_slice")
            pl%rh(:, d1:d2) = v_buf(:, lo_b:hi_b)
            if (lpseudo_found) then
               call reader%get_col("gr_pseudo_vh", v_buf, "read_pl_slice")
               pl%vh(:, d1:d2) = v_buf(:, lo_b:hi_b)
            else if (lhas_vh) then
               call reader%get_col("vh", v_buf, "read_pl_slice")
               pl%vh(:, d1:d2) = v_buf(:, lo_b:hi_b)
            end if
         end if

         if ((param%in_form == "EL" .or. param%in_form == "XVEL") .and. lhas_el) then
            call reader%get_col("a",     r_buf, "read_pl_slice"); pl%a(d1:d2)     = r_buf(lo_b:hi_b)
            call reader%get_col("e",     r_buf, "read_pl_slice"); pl%e(d1:d2)     = r_buf(lo_b:hi_b)
            call reader%get_col("inc",   r_buf, "read_pl_slice"); pl%inc(d1:d2)   = r_buf(lo_b:hi_b)
            call reader%get_col("capom", r_buf, "read_pl_slice"); pl%capom(d1:d2) = r_buf(lo_b:hi_b)
            call reader%get_col("omega", r_buf, "read_pl_slice"); pl%omega(d1:d2) = r_buf(lo_b:hi_b)
            call reader%get_col("capm",  r_buf, "read_pl_slice"); pl%capm(d1:d2)  = r_buf(lo_b:hi_b)
         end if

         if (param%lrotation .and. lhas_rot) then
            call reader%get_col("Ip",  v_buf, "read_pl_slice"); pl%Ip(:, d1:d2)  = v_buf(:, lo_b:hi_b)
            call reader%get_col("rot", v_buf, "read_pl_slice"); pl%rot(:, d1:d2) = v_buf(:, lo_b:hi_b)
         end if
         ! The attitudes of the rigid bodies. Without the column no body has one
         if (allocated(pl%attitude) .and. reader%has_col("attitude")) then
            allocate(th_buf(4, nrows))
            call reader%get_col("attitude", th_buf, "read_pl_slice")
            where (ieee_is_nan(th_buf)) th_buf = 0.0_DP
            pl%attitude(:, d1:d2) = th_buf(:, lo_b:hi_b)
            deallocate(th_buf)
         end if
         if (present(deformation)) then
            if (reader%has_col("deformation", list_size=ndef)) then
               allocate(th_buf(ndef, nrows))
               call reader%get_col("deformation", th_buf, "read_pl_slice")
               ndef = min(ndef, size(deformation, 1))
               deformation(:, d1:d2) = ieee_value(0.0_DP, IEEE_QUIET_NAN)
               deformation(1:ndef, d1:d2) = th_buf(1:ndef, lo_b:hi_b)
               deallocate(th_buf)
            else
               deformation(:, d1:d2) = ieee_value(0.0_DP, IEEE_QUIET_NAN)
            end if
         end if
         if (present(core_rot)) then
            core_rot(:, d1:d2) = ieee_value(0.0_DP, IEEE_QUIET_NAN)
            if (reader%has_col("core_rot")) then
               allocate(th_buf(NDIM, nrows))
               call reader%get_col("core_rot", th_buf, "read_pl_slice")
               core_rot(:, d1:d2) = th_buf(:, lo_b:hi_b)
               deallocate(th_buf)
            end if
         end if
         ! The thermal state of the Yarkovsky force. Without the column it stays unset, and starts at the first step
         if (allocated(pl%thermal) .and. reader%has_col("thermal_state", list_size=nthermal)) then
            call check_thermal_width(nthermal, size(pl%thermal, 1), filepath)
            allocate(th_buf(nthermal, nrows))
            call reader%get_col("thermal_state", th_buf, "read_pl_slice"); pl%thermal(:, d1:d2) = th_buf(:, lo_b:hi_b)
            deallocate(th_buf)
         end if

         ! Extra per-body state of an extended type. A column the file lacks leaves the values as setup set them, so the
         ! type can fill in defaults
         do k = 1, pl%nextra_state()
            if (.not. reader%has_col(pl%extra_state_name(k))) cycle
            call reader%get_col(pl%extra_state_name(k), r_buf, "read_pl_slice")
            call pl%set_extra_state(k, int(d1, I4B), int(d2, I4B), r_buf(lo_b:hi_b))
         end do

         deallocate(i_buf, r_buf, v_buf)
         copied = copied + ncopy
         cum = cum + nrows
         if (copied >= int(npl, I8B)) exit
      end do

      call reader%close()

      ! A body without a saved density (output from before densities were saved, or initial conditions that give only
      ! a radius) has the one its mass and radius imply. A saved density is kept as it is: recomputing it from the
      ! mass and radius would not give back the same bits, and a restart would not continue the run exactly
      if (param%lclose) then
         where (lderive(:) .and. (pl%radius(1:npl) > 0.0_DP))
            pl%density(1:npl) = pl%mass(1:npl) / (4.0_DP / 3.0_DP * PI * pl%radius(1:npl)**3)
         end where
      end if
   end subroutine read_pl_slice


   subroutine read_tp_slice(filepath, row_offset, ntp, dest_start, tp, param, lpseudo_found)
      !! author: David A. Minton
      !!
      !! Reads one frame's test particle rows from a tp_states stream (or a Coarray shard) into a test particle object,
      !! starting at a given index. Velocities come from `gr_pseudo_vh` when GR is on and the column exists.
      implicit none
      character(len=*),           intent(in)    :: filepath
         !! Path of the tp_states stream file or shard
      integer(I8B),               intent(in)    :: row_offset
         !! Number of rows before the frame's first row (0-based offset)
      integer(I4B),               intent(in)    :: ntp, dest_start
         !! Number of test particle rows to read, and index in `tp` of the first one
      class(swiftest_tp),         intent(inout) :: tp
         !! Swiftest test particle object that receives the values
      class(swiftest_parameters), intent(in)    :: param
         !! Current run configuration parameters
      logical,                    intent(out)   :: lpseudo_found
         !! .true. if the velocities read are GR pseudovelocities

      type(arrow_reader) :: reader
      integer(I8B) :: nbatches, nrows, b, cum, lo_g, hi_g, lo_b, hi_b, copied, ncopy, d1, d2
      integer(I4B) :: ncols, nthermal
      logical :: lhas_rh, lhas_vh, lhas_pvh, lhas_el, lhas_stat, lhas_rad, lhas_dens, lhas_rot, lhas_taua
      real(DP), dimension(:,:), allocatable :: th_buf
      integer(I4B), dimension(:), allocatable :: i_buf
      real(DP), dimension(:), allocatable :: r_buf
      real(DP), dimension(:,:), allocatable :: v_buf

      lpseudo_found = .false.
      if (ntp <= 0) return

      call reader%open(filepath, nbatches, ncols, "read_tp_slice")
      lhas_stat = reader%has_col("status")
      lhas_rh   = reader%has_col("rh")
      lhas_vh   = reader%has_col("vh")
      lhas_pvh  = reader%has_col("gr_pseudo_vh")
      lhas_el   = reader%has_col("a") .and. reader%has_col("e") .and. reader%has_col("inc") .and. &
                 reader%has_col("capom") .and. reader%has_col("omega") .and. reader%has_col("capm")
      lhas_rad  = param%ltp_physical .and. reader%has_col("radius")
      lhas_dens = param%ltp_physical .and. reader%has_col("density")
      lhas_rot  = param%ltp_physical .and. reader%has_col("rot")
      lhas_taua = param%ltp_migration .and. reader%has_col("tau_a")

      lpseudo_found = param%lgr_pseudovel .and. lhas_pvh
      if ((param%in_form == "EL" .or. param%in_form == "XVEL") .and. lhas_el) then
         if (.not. allocated(tp%a))     allocate(tp%a(tp%nbody))
         if (.not. allocated(tp%e))     allocate(tp%e(tp%nbody))
         if (.not. allocated(tp%inc))   allocate(tp%inc(tp%nbody))
         if (.not. allocated(tp%capom)) allocate(tp%capom(tp%nbody))
         if (.not. allocated(tp%omega)) allocate(tp%omega(tp%nbody))
         if (.not. allocated(tp%capm))  allocate(tp%capm(tp%nbody))
      end if

      cum    = 0_I8B
      copied = 0_I8B
      lo_g   = row_offset
      hi_g   = row_offset + int(ntp, I8B)

      do b = 1_I8B, nbatches
         call reader%read_batch(b, nrows, "read_tp_slice")
         if (nrows <= 0_I8B) cycle
         if (cum + nrows <= lo_g) then
            cum = cum + nrows
            cycle
         end if
         if (cum >= hi_g) exit

         lo_b  = max(1_I8B, lo_g - cum + 1_I8B)
         hi_b  = min(nrows, hi_g - cum)
         ncopy = hi_b - lo_b + 1_I8B
         d1    = int(dest_start - 1, I8B) + copied + 1_I8B
         d2    = int(dest_start - 1, I8B) + copied + ncopy

         allocate(i_buf(nrows), r_buf(nrows), v_buf(NDIM, nrows))

         call reader%get_col("id", i_buf, "read_tp_slice")
         tp%id(d1:d2) = i_buf(lo_b:hi_b)

         if (lhas_stat) then
            call reader%get_col("status", i_buf, "read_tp_slice")
            tp%status(d1:d2) = i_buf(lo_b:hi_b)
         else
            tp%status(d1:d2) = ACTIVE
         end if

         if ((param%in_form == "XV" .or. param%in_form == "XVEL") .and. lhas_rh) then
            call reader%get_col("rh", v_buf, "read_tp_slice")
            tp%rh(:, d1:d2) = v_buf(:, lo_b:hi_b)
            if (lpseudo_found) then
               call reader%get_col("gr_pseudo_vh", v_buf, "read_tp_slice")
               tp%vh(:, d1:d2) = v_buf(:, lo_b:hi_b)
            else if (lhas_vh) then
               call reader%get_col("vh", v_buf, "read_tp_slice")
               tp%vh(:, d1:d2) = v_buf(:, lo_b:hi_b)
            end if
         end if

         if ((param%in_form == "EL" .or. param%in_form == "XVEL") .and. lhas_el) then
            call reader%get_col("a",     r_buf, "read_tp_slice"); tp%a(d1:d2)     = r_buf(lo_b:hi_b)
            call reader%get_col("e",     r_buf, "read_tp_slice"); tp%e(d1:d2)     = r_buf(lo_b:hi_b)
            call reader%get_col("inc",   r_buf, "read_tp_slice"); tp%inc(d1:d2)   = r_buf(lo_b:hi_b)
            call reader%get_col("capom", r_buf, "read_tp_slice"); tp%capom(d1:d2) = r_buf(lo_b:hi_b)
            call reader%get_col("omega", r_buf, "read_tp_slice"); tp%omega(d1:d2) = r_buf(lo_b:hi_b)
            call reader%get_col("capm",  r_buf, "read_tp_slice"); tp%capm(d1:d2)  = r_buf(lo_b:hi_b)
         end if

         if (lhas_rad) then
            call reader%get_col("radius", r_buf, "read_tp_slice"); tp%radius(d1:d2) = r_buf(lo_b:hi_b)
         end if
         if (lhas_dens) then
            call reader%get_col("density", r_buf, "read_tp_slice"); tp%density(d1:d2) = r_buf(lo_b:hi_b)
         end if
         if (lhas_rot) then
            call reader%get_col("rot", v_buf, "read_tp_slice"); tp%rot(:, d1:d2) = v_buf(:, lo_b:hi_b)
         end if
         if (allocated(tp%thermal) .and. reader%has_col("thermal_state", list_size=nthermal)) then
            call check_thermal_width(nthermal, size(tp%thermal, 1), filepath)
            allocate(th_buf(nthermal, nrows))
            call reader%get_col("thermal_state", th_buf, "read_tp_slice"); tp%thermal(:, d1:d2) = th_buf(:, lo_b:hi_b)
            deallocate(th_buf)
         end if
         if (lhas_taua) then
            call reader%get_col("tau_a", r_buf, "read_tp_slice"); tp%tau_a(d1:d2) = r_buf(lo_b:hi_b)
         end if

         deallocate(i_buf, r_buf, v_buf)
         copied = copied + ncopy
         cum = cum + nrows
         if (copied >= int(ntp, I8B)) exit
      end do

      call reader%close()
   end subroutine read_tp_slice


   subroutine apply_registry_to_system(self, param)
      !! author: David A. Minton
      !!
      !! Copies particle info (and Yarkovsky and tidal properties, when enabled) from the body registry to the central
      !! body, massive bodies, and test particles, marking them active. Bodies not in the registry get default info.
      implicit none
      class(swiftest_nbody_system), target, intent(inout) :: self
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param
         !! Current run configuration parameters
      integer(I4B) :: i, idx
      character(len=NAMELEN) :: def_name

      associate(reg => self%body_registry, cb => self%cb, pl => self%pl, tp => self%tp)
         ! Central body
         idx = 0
         idx = reg%find(cb%id)
         if (idx > 0) then
            call cb%info%copy(reg%info(idx))
            call cb%info%set_value(status="ACTIVE")
            cb%luminosity = reg%luminosity(idx)
            if (param%ltides) then
               cb%k2 = reg%k2(idx)
               cb%Q  = reg%Q(idx)
               cb%tlag = reg%tlag(idx)
            end if
         else
            call cb%info%set_value(name="CB", particle_type=CB_TYPE_NAME, status="ACTIVE", &
                                   origin_type="Initial conditions", origin_time=param%t0, collision_id=0, parent_id=-1)
         end if

         ! Massive bodies
         do i = 1, pl%nbody
            idx = 0
            idx = reg%find(pl%id(i))
            if (idx > 0) then
               call pl%info(i)%copy(reg%info(idx))
               call pl%info(i)%set_value(status="ACTIVE")
               pl%luminosity(i) = reg%luminosity(idx)
               pl%byorp_accel(i) = reg%byorp_accel(idx)
               if (param%lthermal_pl) then
                  pl%albedo(i)     = reg%albedo(idx)
                  pl%emissivity(i) = reg%emissivity(idx)
                  pl%rot_k(i)      = reg%rot_k(idx)
                  pl%gamma(i)      = reg%gamma(idx)
                  pl%heat_capacity(i) = reg%heat_capacity(idx)
               end if
               if (param%ltides) then
                  pl%k2(i) = reg%k2(idx)
                  pl%Q(i)  = reg%Q(idx)
                  pl%tlag(i) = reg%tlag(idx)
               end if
            else
               write(def_name, '("PL",I0)') pl%id(i)
               if (param%lmtiny_pl .and. pl%Gmass(i) < param%GMTINY) then
                  call pl%info(i)%set_value(name=def_name, particle_type=PL_TINY_TYPE_NAME, status="ACTIVE", &
                                            origin_type="Initial conditions", origin_time=param%t0, &
                                            origin_rh=pl%rh(:, i), origin_vh=pl%vh(:, i), collision_id=0, parent_id=-1)
               else
                  call pl%info(i)%set_value(name=def_name, particle_type=PL_TYPE_NAME, status="ACTIVE", &
                                            origin_type="Initial conditions", origin_time=param%t0, &
                                            origin_rh=pl%rh(:, i), origin_vh=pl%vh(:, i), collision_id=0, parent_id=-1)
               end if
            end if
         end do

         ! Test particles
         do i = 1, tp%nbody
            idx = 0
            idx = reg%find(tp%id(i))
            if (idx > 0) then
               call tp%info(i)%copy(reg%info(idx))
               call tp%info(i)%set_value(status="ACTIVE")
               if (param%ltp_physical .and. allocated(tp%albedo)) then
                  tp%albedo(i)     = reg%albedo(idx)
                  tp%emissivity(i) = reg%emissivity(idx)
                  tp%rot_k(i)      = reg%rot_k(idx)
                  tp%gamma(i)      = reg%gamma(idx)
                  tp%heat_capacity(i) = reg%heat_capacity(idx)
               end if
            else
               write(def_name, '("TP",I0)') tp%id(i)
               call tp%info(i)%set_value(name=def_name, particle_type=TP_TYPE_NAME, status="ACTIVE", &
                                         origin_type="Initial conditions", origin_time=param%t0, &
                                         origin_rh=tp%rh(:, i), origin_vh=tp%vh(:, i), collision_id=0, parent_id=-1)
            end if
         end do
      end associate
   end subroutine apply_registry_to_system


   function swiftest_arrow_read_frame_system(self, dataset_dir, param) result(ierr)
      !! author: David A. Minton
      !!
      !! Reads a single simulation frame matching `self%t` from an Arrow IPC dataset directory
      !! (`init_cond.swiftest/` or `data.swiftest/`), restoring full state, genealogy, and GR pseudovelocities.
      implicit none
      class(swiftest_nbody_system), target, intent(inout) :: self
         !! Swiftest nbody system object
      character(len=*),             intent(in)    :: dataset_dir
         !! Arrow dataset directory
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      integer(I4B) :: ierr
         !! Error code: 0 on success

      type(arrow_reader) :: reader, shard_reader
      character(len=:), allocatable :: fpath, pl_path, tp_path, b_path, spath
      character(len=32) :: part_suffix
      integer(I8B) :: nbatches, nrows, f_batch, f_row, pl_off, tp_off, s_batch, s_row
      integer(I4B) :: ncols, npl, ntp, shard_idx, nshards, total_shard_tp, dest_pos, max_coll_id, ifig, ipl
      integer(I4B), dimension(:), allocatable :: i_buf, shard_ntp
      integer(I8B), dimension(:), allocatable :: i8_buf, shard_off
      real(DP), dimension(:), allocatable :: r_buf
      real(DP), dimension(:,:), allocatable :: v_buf
      real(DP) :: found_t, shard_t
      real(DP), dimension(:,:), allocatable :: deform_buf, core_buf
      real(DP), dimension(:), allocatable :: cb_deform, cb_core
      logical :: lfound, lpseudo_pl, lpseudo_tp, lshard_pseudo, ltp_single_exists, lshard_exists

      ierr = -1_I4B
      fpath = join_path(dataset_dir, "frames.arrows")
      call reader%open(fpath, nbatches, ncols, "swiftest_arrow_read_frame_system")
      if (nbatches <= 0_I8B) then
         call reader%close()
         write(ERROR_UNIT, *) "Error reading Arrow dataset: frames.arrows contains no batches: ", trim(fpath)
         return
      end if

      call find_time_row(reader, self%t, param%dt, f_batch, f_row, found_t, lfrom_end=param%lrestart, lfound=lfound)
      if (.not. lfound) then
         call reader%close()
         write(ERROR_UNIT, *) "Error reading Arrow dataset: could not locate time frame in ", trim(fpath)
         return
      end if

      nrows = reader%current_nrows
      allocate(i_buf(nrows), i8_buf(nrows), r_buf(nrows), v_buf(NDIM, nrows))

      self%t = found_t
      call reader%get_col("npl",       i_buf,  "read_frame npl");       npl    = i_buf(f_row)
      call reader%get_col("ntp",       i_buf,  "read_frame ntp");       ntp    = i_buf(f_row)
      call reader%get_col("pl_offset", i8_buf, "read_frame pl_offset"); pl_off = i8_buf(f_row)
      call reader%get_col("tp_offset", i8_buf, "read_frame tp_offset"); tp_off = i8_buf(f_row)

      associate(cb => self%cb, pl => self%pl, tp => self%tp)
         if (reader%has_col("cb_id")) then
            call reader%get_col("cb_id", i_buf, "read_frame cb_id")
            cb%id = i_buf(f_row)
         else
            cb%id = 0_I4B
         end if

         call reader%get_col("cb_Gmass", r_buf, "read_frame cb_Gmass")
         cb%Gmass = r_buf(f_row)
         if (reader%has_col("cb_mass")) then
            call reader%get_col("cb_mass", r_buf, "read_frame cb_mass")
            cb%mass = r_buf(f_row)
         else
            cb%mass = cb%Gmass / param%GU
         end if

         if (param%lclose .and. reader%has_col("cb_radius")) then
            call reader%get_col("cb_radius", r_buf, "read_frame cb_radius")
            cb%radius = r_buf(f_row)
         else if (reader%has_col("cb_radius")) then
            call reader%get_col("cb_radius", r_buf, "read_frame cb_radius")
            if (r_buf(f_row) > 0.0_DP) then
               cb%radius = r_buf(f_row)
            else
               cb%radius = param%rmin
            end if
         else
            cb%radius = param%rmin
         end if
         ! A saved density is kept as it is (see read_pl_slice); without one it follows from the mass and radius
         cb%density = 0.0_DP
         if (reader%has_col("cb_density")) then
            call reader%get_col("cb_density", r_buf, "read_frame cb_density")
            cb%density = r_buf(f_row)
            ! A missing density is NaN, which an ordered comparison would flag as invalid
            if (ieee_is_nan(cb%density)) cb%density = 0.0_DP
         end if
         if (.not. (cb%density > 0.0_DP)) then
            if (cb%radius > 0.0_DP) then
               cb%density = cb%mass / (4.0_DP / 3.0_DP * PI * cb%radius**3)
            else
               cb%density = 1.0_DP
            end if
         end if

         if (reader%has_col("cb_rb")) then
            call reader%get_col("cb_rb", v_buf, "read_frame cb_rb")
            cb%rb(:) = v_buf(:, f_row)
         else
            cb%rb(:) = 0.0_DP
         end if
         if (reader%has_col("cb_vb")) then
            call reader%get_col("cb_vb", v_buf, "read_frame cb_vb")
            cb%vb(:) = v_buf(:, f_row)
         else
            cb%vb(:) = 0.0_DP
         end if

         if (reader%has_col("cb_j2rp2")) then
            call reader%get_col("cb_j2rp2", r_buf, "read_frame cb_j2rp2")
            cb%j2rp2 = r_buf(f_row)
         else
            cb%j2rp2 = 0.0_DP
         end if
         if (reader%has_col("cb_j4rp4")) then
            call reader%get_col("cb_j4rp4", r_buf, "read_frame cb_j4rp4")
            cb%j4rp4 = r_buf(f_row)
         else
            cb%j4rp4 = 0.0_DP
         end if

         if (reader%has_col("cb_GM0")) then
            call reader%get_col("cb_GM0", r_buf, "read_frame cb_GM0"); cb%GM0 = r_buf(f_row)
         else
            cb%GM0 = cb%Gmass
         end if
         if (reader%has_col("cb_dGM")) then
            call reader%get_col("cb_dGM", r_buf, "read_frame cb_dGM"); cb%dGM = r_buf(f_row)
         else
            cb%dGM = 0.0_DP
         end if
         if (reader%has_col("cb_R0")) then
            call reader%get_col("cb_R0", r_buf, "read_frame cb_R0"); cb%R0 = r_buf(f_row)
         else
            cb%R0 = cb%radius
         end if
         if (reader%has_col("cb_dR")) then
            call reader%get_col("cb_dR", r_buf, "read_frame cb_dR"); cb%dR = r_buf(f_row)
         else
            cb%dR = 0.0_DP
         end if

         if (param%lrotation) then
            if (reader%has_col("cb_Ip")) then
               call reader%get_col("cb_Ip", v_buf, "read_frame cb_Ip"); cb%Ip(:) = v_buf(:, f_row)
            else
               cb%Ip(:) = 0.0_DP
            end if
            if (reader%has_col("cb_rot")) then
               call reader%get_col("cb_rot", v_buf, "read_frame cb_rot"); cb%rot(:) = v_buf(:, f_row)
            else
               cb%rot(:) = 0.0_DP
            end if
            ! The attitude of a central body that rotates as a rigid body, at the time of the frame; NaN for none
            cb%attitude(:) = 0.0_DP
            if (param%lrigid_rotation .and. reader%has_col("cb_attitude")) then
               block
                  real(DP), dimension(:,:), allocatable :: q_buf
                  allocate(q_buf(4, size(v_buf, 2)))
                  call reader%get_col("cb_attitude", q_buf, "read_frame cb_attitude")
                  if (.not. any(ieee_is_nan(q_buf(:, f_row)))) cb%attitude(:) = q_buf(:, f_row)
               end block
            end if
            cb%attitude_t = self%t
            ! The deformation of a central body whose figure responds, kept until its figure is read
            block
               integer(I4B) :: ndef
               real(DP), dimension(:,:), allocatable :: d_buf
               if (param%lfacet_radiation .and. reader%has_col("facet_state", list_size=ndef)) then
                  allocate(d_buf(ndef, size(v_buf, 2)))
                  call reader%get_col("facet_state", d_buf, "read_frame facet_state")
                  self%facet_state = d_buf(:, f_row)
                  deallocate(d_buf)
               end if
               if (reader%has_col("cb_deformation", list_size=ndef)) then
                  allocate(d_buf(ndef, size(v_buf, 2)))
                  call reader%get_col("cb_deformation", d_buf, "read_frame cb_deformation")
                  cb_deform = d_buf(:, f_row)
               end if
               ! The angular velocity of its fluid core, kept until its figure is read
               if (reader%has_col("cb_core_rot")) then
                  allocate(cb_core(NDIM))
                  call reader%get_col("cb_core_rot", v_buf, "read_frame cb_core_rot")
                  cb_core = v_buf(:, f_row)
               end if
            end block
            if (reader%has_col("cb_rotphase")) then
               call reader%get_col("cb_rotphase", r_buf, "read_frame cb_rotphase"); cb%rotphase = r_buf(f_row)
            else
               cb%rotphase = 0.0_DP
            end if
            if (reader%has_col("cb_L0")) then
               call reader%get_col("cb_L0", v_buf, "read_frame cb_L0"); cb%L0(:) = v_buf(:, f_row)
            else if (cb%is_rigid()) then
               ! The full inertia tensor of a central body with an attitude
               block
                  real(DP), dimension(NDIM, NDIM) :: a
                  real(DP) :: ke2
                  a = rigid_body_principal_matrix(cb%attitude, cb%principal)
                  call rigid_body_momentum_energy(a, cb%Ip, matmul(cb%rot(:), a) * DEG2RAD, cb%L0, ke2)
                  cb%L0(:) = cb%mass * cb%R0**2 * cb%L0(:)
               end block
            else
               cb%L0(:) = cb%Ip(3) * cb%mass * cb%R0**2 * cb%rot(:) * DEG2RAD
            end if
            if (reader%has_col("cb_dL")) then
               call reader%get_col("cb_dL", v_buf, "read_frame cb_dL"); cb%dL(:) = v_buf(:, f_row)
            else
               cb%dL(:) = 0.0_DP
            end if
            if (reader%has_col("cb_dLmag")) then
               call reader%get_col("cb_dLmag", r_buf, "read_frame cb_dLmag"); cb%dLmag = r_buf(f_row)
            else
               cb%dLmag = swiftest_obl_cb_spin_length_change(cb%L0, cb%dL)
            end if
         end if

         if (param%lenergy) then
            ! Format version 2 kept the conservation values in frames.arrows
            if (reader%has_col("KE_orbit")) then
               call read_conservation_row(reader, self, f_row, "read_frame")
            else
               call read_conservation_at(dataset_dir, self%t, param%dt, param%lrestart, self, "read_frame")
            end if
         end if

         call reader%close()
         deallocate(i_buf, i8_buf, r_buf, v_buf)

         ! Load spherical harmonics c_lm if present
         if (param%lrotation) then
            call read_c_lm_arrow(join_path(dataset_dir, "c_lm.arrows"), cb, param)
         end if
         if (param%lrigid_rotation) then
            call read_pl_c_lm_arrow(join_path(dataset_dir, "pl_c_lm.arrows"), self)
            call read_figures_arrow(join_path(dataset_dir, "figures.arrows"), self, param)
            ! The saved deformation of the central body's figure, which a restart continues
            if (allocated(self%figures) .and. allocated(cb_deform)) then
               ifig = findloc(self%figures(:)%id, 0, dim=1)
               if (ifig > 0) then
                  if (self%figures(ifig)%lresponse) call set_figure_deformation(self%figures(ifig), cb_deform, param%nfigure_mode)
               end if
            end if
            ! The saved spin of the central body's fluid core, or the one the initial conditions give it
            if (allocated(cb_core)) then
               if ((cb%core_inertia > 0.0_DP) .and. (.not. any(ieee_is_nan(cb_core)))) then
                  cb%core_rot(:) = cb_core(:)
                  cb%lcore_rot = .true.
               end if
            end if
         end if

         ! Read massive bodies
         call pl%setup(npl, param)
         lpseudo_pl = .false.
         if (npl > 0) then
            pl_path = join_path(dataset_dir, "pl_states.arrows")
            if (param%lfigure_response) then
               allocate(deform_buf(figure_deformation_size(param%nfigure_mode), npl), core_buf(NDIM, npl))
               call read_pl_slice(pl_path, pl_off, npl, pl, param, lpseudo_pl, deform_buf, core_buf)
               ! The saved deformations of the figures, which a restart continues
               call swiftest_figure_index_build(self)
               do ipl = 1, npl
                  ifig = self%figure_index(pl%id(ipl))
                  if (ifig == 0) cycle
                  if (self%figures(ifig)%lresponse) call set_figure_deformation(self%figures(ifig), deform_buf(:, ipl), param%nfigure_mode)
                  ! The saved spin of a fluid core, or the one the initial conditions give it
                  if ((self%figures(ifig)%core_inertia > 0.0_DP) .and. (.not. any(ieee_is_nan(core_buf(:, ipl))))) then
                     self%figures(ifig)%core_rot(:) = core_buf(:, ipl)
                     self%figures(ifig)%lcore_rot = .true.
                  end if
               end do
            else
               call read_pl_slice(pl_path, pl_off, npl, pl, param, lpseudo_pl)
            end if
            pl%status(:) = ACTIVE
            pl%lmask(:)  = .true.
            if (param%lmtiny_pl) pl%nplm = count(pl%Gmass(1:npl) > param%GMTINY)
         end if

         ! The shapes of the bodies, for collision detection (COLLISION_GEOMETRY)
         call swiftest_shape_read(self, dataset_dir, param)

         ! Read test particles (single stream or Coarray shards)
         tp_path = join_path(dataset_dir, "tp_states.arrows")
         inquire(file=tp_path, exist=ltp_single_exists)
         lpseudo_tp = .false.
         if (ltp_single_exists) then
            ! Test particles carry physical properties when the output has them (#218)
            if (stream_has_column(tp_path, "radius", "read_frame tp_states")) param%ltp_physical = .true.
            if (stream_has_column(tp_path, "tau_a", "read_frame tp_states")) param%ltp_migration = .true.
            call tp%setup(ntp, param)
            if (ntp > 0) then
               call read_tp_slice(tp_path, tp_off, ntp, 1_I4B, tp, param, lpseudo_tp)
               tp%status(:) = ACTIVE
               tp%lmask(:)  = .true.
            end if
         else
            ! Discover Coarray shards tp_frames.part_0001.arrows, ...
            nshards = 0
            do
               write(part_suffix, '(".part_",I0.4,".arrows")') nshards + 1
               spath = join_path(dataset_dir, "tp_frames" // trim(part_suffix))
               inquire(file=spath, exist=lshard_exists)
               if (.not. lshard_exists) exit
               nshards = nshards + 1
            end do
            if (nshards > 0) then
               allocate(shard_ntp(nshards), shard_off(nshards))
               shard_ntp = 0_I4B
               shard_off = 0_I8B
               total_shard_tp = 0_I4B
               do shard_idx = 1, nshards
                  write(part_suffix, '(".part_",I0.4,".arrows")') shard_idx
                  spath = join_path(dataset_dir, "tp_frames" // trim(part_suffix))
                  call shard_reader%open(spath, nbatches, ncols, "read_frame tp_frames shard")
                  if (nbatches > 0_I8B) then
                     call find_time_row(shard_reader, self%t, param%dt, s_batch, s_row, shard_t, &
                                        lfrom_end=param%lrestart, lfound=lfound)
                     if (lfound) then
                        allocate(i_buf(shard_reader%current_nrows), i8_buf(shard_reader%current_nrows))
                        call shard_reader%get_col("ntp",       i_buf,  "read_frame shard ntp")
                        call shard_reader%get_col("tp_offset", i8_buf, "read_frame shard tp_offset")
                        shard_ntp(shard_idx) = i_buf(s_row)
                        shard_off(shard_idx) = i8_buf(s_row)
                        total_shard_tp = total_shard_tp + shard_ntp(shard_idx)
                        deallocate(i_buf, i8_buf)
                     end if
                  end if
                  call shard_reader%close()
               end do
               write(part_suffix, '(".part_",I0.4,".arrows")') 1
               spath = join_path(dataset_dir, "tp_states" // trim(part_suffix))
               if (stream_has_column(spath, "radius", "read_frame tp_states shard")) param%ltp_physical = .true.
               if (stream_has_column(spath, "tau_a", "read_frame tp_states shard")) param%ltp_migration = .true.
               call tp%setup(total_shard_tp, param)
               dest_pos = 1_I4B
               do shard_idx = 1, nshards
                  if (shard_ntp(shard_idx) <= 0) cycle
                  write(part_suffix, '(".part_",I0.4,".arrows")') shard_idx
                  spath = join_path(dataset_dir, "tp_states" // trim(part_suffix))
                  call read_tp_slice(spath, shard_off(shard_idx), shard_ntp(shard_idx), dest_pos, tp, param, lshard_pseudo)
                  if (lshard_pseudo) lpseudo_tp = .true.
                  dest_pos = dest_pos + shard_ntp(shard_idx)
               end do
               if (total_shard_tp > 0) then
                  tp%status(:) = ACTIVE
                  tp%lmask(:)  = .true.
                  call tp%sort("id", ascending=.true.)
               end if
               deallocate(shard_ntp, shard_off)
            else
               call tp%setup(0_I4B, param)
            end if
         end if

         ! Populate persistent body_registry from bodies.arrows (+ Coarray bodies_tp shards)
         call self%body_registry%dealloc()
         b_path = join_path(dataset_dir, "bodies.arrows")
         if (param%lrestart) then
            call read_bodies_into_registry(b_path, self%body_registry, param, t_cut_opt=self%t)
         else
            call read_bodies_into_registry(b_path, self%body_registry, param)
         end if
         shard_idx = 1
         do
            write(part_suffix, '(".part_",I0.4,".arrows")') shard_idx
            spath = join_path(dataset_dir, "bodies_tp" // trim(part_suffix))
            inquire(file=spath, exist=lshard_exists)
            if (.not. lshard_exists) exit
            if (param%lrestart) then
               call read_bodies_into_registry(spath, self%body_registry, param, t_cut_opt=self%t)
            else
               call read_bodies_into_registry(spath, self%body_registry, param)
            end if
            shard_idx = shard_idx + 1
         end do

         call apply_registry_to_system(self, param)

         ! Preserve global maxid across active and previously discarded bodies
         self%maxid = cb%id
         if (pl%nbody > 0) self%maxid = max(self%maxid, maxval(pl%id(1:pl%nbody)))
         if (tp%nbody > 0) self%maxid = max(self%maxid, maxval(tp%id(1:tp%nbody)))
         if (self%body_registry%n > 0) then
            self%maxid = max(self%maxid, maxval(self%body_registry%id(1:self%body_registry%n)))
         end if
         call read_max_collision_body_id(dataset_dir, max_coll_id)
         self%maxid = max(self%maxid, max_coll_id)

         if (param%in_form == "EL") then
            call pl%el2xv(cb)
            call tp%el2xv(cb)
         end if

         if (param%lgr_pseudovel) then
            if (pl%nbody > 0 .and. .not. lpseudo_pl) then
               call pl%set_mu(cb)
               call pl%v2pv(param)
            end if
            if (tp%nbody > 0 .and. .not. lpseudo_tp) then
               call tp%set_mu(cb)
               call tp%v2pv(param)
            end if
         end if
      end associate

      ierr = 0_I4B
   end function swiftest_arrow_read_frame_system


   subroutine swiftest_arrow_get_t0_values_system(self, dataset_dir, param)
      !! author: David A. Minton
      !!
      !! Restores t = t0 energy/momentum/mass conservation baselines and t = tstart escape, collision, and ledger
      !! accumulators on RESTART = T. The conservation values come from `<dataset_dir>/conservation.arrows` and
      !! `ledger.arrows`, or from `frames.arrows` for output of format version 2; the central body's initial values and
      !! the massive bodies' initial mass come from `frames.arrows` and `pl_states.arrows`.
      use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
      implicit none
      class(swiftest_nbody_system), target, intent(inout) :: self
         !! Swiftest nbody system object
      character(len=*),             intent(in)    :: dataset_dir
         !! Arrow dataset directory
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters

      type(arrow_reader) :: reader, ereader, pl_reader
      character(len=:), allocatable :: fpath, epath, pl_path
      integer(I8B) :: nbatches, nrows, f_batch, f_row, e_batch, e_row, pl_off, b, cum, lo_g, hi_g, lo_b, hi_b
      integer(I4B) :: ncols, npl_t0
      real(DP) :: found_t, mass0, sum_pl_gm
      real(DP), dimension(NDIM) :: rot0, Ip0, Lcur
      integer(I4B), dimension(:), allocatable :: i_buf
      integer(I8B), dimension(:), allocatable :: i8_buf
      real(DP), dimension(:), allocatable :: r_buf
      real(DP), dimension(:,:), allocatable :: v_buf, ev_buf
      real(DP), dimension(:), allocatable :: er_buf
      logical :: lfound, lfound_e, legacy, lexists

      if (.not. param%lenergy) return

      fpath = join_path(dataset_dir, "frames.arrows")
      call reader%open(fpath, nbatches, ncols, "arrow_get_t0_values")
      if (nbatches <= 0_I8B) then
         call reader%close()
         return
      end if

      ! Format version 2 kept the conservation values in frames.arrows
      legacy = reader%has_col("KE_orbit")
      if (legacy) then
         epath = fpath
      else
         epath = join_path(dataset_dir, "conservation.arrows")
         inquire(file=epath, exist=lexists)
         if (.not. lexists) then
            call reader%close()
            return
         end if
      end if
      call ereader%open(epath, nbatches, ncols, "arrow_get_t0_values conservation")

      ! 1. Read t = t0 conservation baselines (O(1) from start of stream)
      lfound_e = .false.
      if (nbatches > 0_I8B) then
         call find_time_row(ereader, param%t0, param%dt, e_batch, e_row, found_t, lfrom_end=.false., lfound=lfound_e)
      end if
      call find_time_row(reader, param%t0, param%dt, f_batch, f_row, found_t, lfrom_end=.false., lfound=lfound)
      if (.not. (lfound .and. lfound_e)) then
         call ereader%close()
         call reader%close()
         return
      end if

      nrows = reader%current_nrows
      allocate(i_buf(nrows), i8_buf(nrows), r_buf(nrows), v_buf(NDIM, nrows))
      allocate(er_buf(ereader%current_nrows), ev_buf(NDIM, ereader%current_nrows))

      associate(cb => self%cb)
         call reader%get_col("npl",       i_buf,  "arrow_get_t0 npl");       npl_t0 = i_buf(f_row)
         call reader%get_col("pl_offset", i8_buf, "arrow_get_t0 pl_offset"); pl_off = i8_buf(f_row)

         call ereader%get_col("KE_orbit", er_buf, "arrow_get_t0 KE_orbit"); self%ke_orbit_orig = er_buf(e_row)
         call ereader%get_col("KE_rot",   er_buf, "arrow_get_t0 KE_rot");   self%ke_rot_orig   = er_buf(e_row)
         call ereader%get_col("PE",       er_buf, "arrow_get_t0 PE");       self%pe_orig       = er_buf(e_row)
         call ereader%get_col("BE",       er_buf, "arrow_get_t0 BE");       self%be_orig       = er_buf(e_row)
         call ereader%get_col("TE",       er_buf, "arrow_get_t0 TE");       self%te_orig       = er_buf(e_row)
         ! The output holds the central body's spin energy at the start, which ke_rot and te leave out (see ke_rot_cb0)
         self%ke_rot_orig = self%ke_rot_orig - cb_spin_energy0(self)
         self%te_orig = self%te_orig - cb_spin_energy0(self)
         self%E_orbit_orig = self%ke_orbit_orig + self%pe_orig

         ! Baseline of the bodies-only mass balance. Output of format version 2 has none, and the frames table does not
         ! hold everything it counts (ring and seed mass), so the balance then starts over from the restart
         ! (swiftest_io_conservation_report sets it when it is zero)
         if (ereader%has_col("GMbodies")) then
            call ereader%get_col("GMbodies", er_buf, "arrow_get_t0 GMbodies"); self%GMbodies_orig = er_buf(e_row)
            call ereader%get_col("GMescape", er_buf, "arrow_get_t0 GMescape t0")
            self%GMbodies_orig = self%GMbodies_orig + er_buf(e_row)
            ! NaN marks a value that was not recorded (output migrated from NetCDF)
            if (ieee_is_nan(self%GMbodies_orig)) self%GMbodies_orig = 0.0_DP
         else
            self%GMbodies_orig = 0.0_DP
         end if

         call ereader%get_col("L_orbit", ev_buf, "arrow_get_t0 L_orbit"); self%L_orbit_orig(:) = ev_buf(:, e_row)
         call ereader%get_col("L_rot",   ev_buf, "arrow_get_t0 L_rot");   self%L_rot_orig(:)   = ev_buf(:, e_row)
         self%L_total_orig(:) = self%L_orbit_orig(:) + self%L_rot_orig(:)

         ! Files written with cb_GM0/cb_dGM/cb_R0/cb_dR already gave read_frame exact values. Rebuilding them as
         ! differences of the current and initial totals would lose the precision of a small change in a large body.
         if (.not. reader%has_col("cb_GM0")) then
            call reader%get_col("cb_Gmass", r_buf, "arrow_get_t0 cb_Gmass")
            cb%GM0 = r_buf(f_row)
            cb%dGM = cb%Gmass - cb%GM0
         end if

         if (reader%has_col("cb_mass")) then
            call reader%get_col("cb_mass", r_buf, "arrow_get_t0 cb_mass")
            mass0 = r_buf(f_row)
         else
            mass0 = cb%GM0 / param%GU
         end if

         if (.not. reader%has_col("cb_R0")) then
            if (reader%has_col("cb_radius")) then
               call reader%get_col("cb_radius", r_buf, "arrow_get_t0 cb_radius")
               cb%R0 = r_buf(f_row)
            else
               cb%R0 = cb%radius
            end if
            cb%dR = cb%radius - cb%R0
         end if

         if (param%lrotation) then
            if ((.not. reader%has_col("cb_L0") .or. .not. reader%has_col("cb_dL")) .and. &
                reader%has_col("cb_rot") .and. reader%has_col("cb_Ip")) then
               call reader%get_col("cb_rot", v_buf, "arrow_get_t0 cb_rot"); rot0(:) = v_buf(:, f_row)
               call reader%get_col("cb_Ip",  v_buf, "arrow_get_t0 cb_Ip");  Ip0(:)  = v_buf(:, f_row)
               cb%L0(:) = Ip0(3) * mass0 * cb%R0**2 * rot0(:) * DEG2RAD
               Lcur(:)  = cb%Ip(3) * cb%mass * cb%radius**2 * cb%rot(:) * DEG2RAD
               cb%dL(:) = Lcur(:) - cb%L0(:)
               cb%dLmag = swiftest_obl_cb_spin_length_change(cb%L0, cb%dL)
            end if
         end if

         deallocate(i_buf, i8_buf, r_buf, v_buf, er_buf, ev_buf)

         ! Sum pl Gmass at t0 to compute GMtot_orig
         sum_pl_gm = 0.0_DP
         if (npl_t0 > 0) then
            pl_path = join_path(dataset_dir, "pl_states.arrows")
            call pl_reader%open(pl_path, nbatches, ncols, "arrow_get_t0 pl_states")
            cum  = 0_I8B
            lo_g = pl_off
            hi_g = pl_off + int(npl_t0, I8B)
            do b = 1_I8B, nbatches
               call pl_reader%read_batch(b, nrows, "arrow_get_t0 pl_states")
               if (nrows <= 0_I8B) cycle
               if (cum + nrows <= lo_g) then
                  cum = cum + nrows
                  cycle
               end if
               if (cum >= hi_g) exit
               lo_b = max(1_I8B, lo_g - cum + 1_I8B)
               hi_b = min(nrows, hi_g - cum)
               allocate(r_buf(nrows))
               call pl_reader%get_col("Gmass", r_buf, "arrow_get_t0 pl Gmass")
               sum_pl_gm = sum_pl_gm + sum(r_buf(lo_b:hi_b))
               deallocate(r_buf)
               cum = cum + nrows
            end do
            call pl_reader%close()
         end if
         self%GMtot_orig = cb%GM0 + sum_pl_gm

         ! 2. Read t = self%t escape, collision, and ledger accumulators (O(1) from end)
         call find_time_row(ereader, self%t, param%dt, e_batch, e_row, found_t, lfrom_end=.true., lfound=lfound)
         if (lfound) then
            nrows = ereader%current_nrows
            allocate(r_buf(nrows), v_buf(NDIM, nrows))
            call ereader%get_col("L_escape",     v_buf, "arrow_get_t0 L_escape");     self%L_escape(:)  = v_buf(:, e_row)
            call ereader%get_col("GMescape",     r_buf, "arrow_get_t0 GMescape");     self%GMescape     = r_buf(e_row)
            call ereader%get_col("E_collisions", r_buf, "arrow_get_t0 E_collisions"); self%E_collisions = r_buf(e_row)
            call ereader%get_col("E_untracked",  r_buf, "arrow_get_t0 E_untracked");  self%E_untracked  = r_buf(e_row)
            deallocate(r_buf, v_buf)
         end if
         if (.not. legacy) call read_ledger_at(dataset_dir, self%t, param%dt, self, "arrow_get_t0")
      end associate

      call ereader%close()
      call reader%close()
   end subroutine swiftest_arrow_get_t0_values_system


   pure function cb_spin_energy0(nbody_system) result(ke0)
      !! author: David A. Minton
      !!
      !! The spin energy of the central body at the start, |cb%L0|**2 / (2 I0), which the output adds to KE_rot and TE but
      !! ke_rot and te leave out (see swiftest_nbody_system%ke_rot_cb0)
      implicit none
      class(swiftest_nbody_system), target, intent(in) :: nbody_system
         !! Swiftest nbody system object
      real(DP) :: ke0
         !! Initial spin energy of the central body
      real(DP) :: I0

      ke0 = 0.0_DP
      if (.not. allocated(nbody_system%cb)) return
      associate(cb => nbody_system%cb)
         if ((cb%Gmass <= 0.0_DP) .or. (cb%mass <= 0.0_DP)) return
         ! None is left out for a central body with an attitude (see swiftest_util_get_energy_and_momentum_system)
         if (cb%is_rigid()) return
         I0 = cb%Ip(3) * (cb%GM0 * cb%mass / cb%Gmass) * cb%R0**2
         if (I0 > 0.0_DP) ke0 = dot_product(cb%L0, cb%L0) / (2 * I0)
      end associate
   end function cb_spin_energy0


   subroutine swiftest_arrow_last_frame_time(dataset_dir, t, lfound)
      !! author: David A. Minton
      !!
      !! The time of the last output frame of a dataset, from run_state.arrows (whose time is always double precision), or
      !! from frames.arrows for output written before it existed.
      implicit none
      character(len=*), intent(in)  :: dataset_dir
         !! Arrow dataset directory
      real(DP),         intent(out) :: t
         !! Time of the last frame
      logical,          intent(out) :: lfound
         !! .false. if the dataset has no frames
      type(arrow_reader) :: reader
      character(len=:), allocatable :: fpath
      integer(I8B) :: nbatches, nrows, b
      integer(I4B) :: ncols, k
      real(DP), dimension(:), allocatable :: t_col
      logical :: lexists
      character(len=*), dimension(2), parameter :: STREAMS = [character(len=16) :: "run_state.arrows", "frames.arrows"]

      lfound = .false.
      t = 0.0_DP
      do k = 1, size(STREAMS)
         fpath = join_path(dataset_dir, trim(STREAMS(k)))
         inquire(file=fpath, exist=lexists)
         if (.not. lexists) cycle
         call reader%open(fpath, nbatches, ncols, "last_frame_time")
         do b = nbatches, 1_I8B, -1_I8B
            call reader%read_batch(b, nrows, "last_frame_time")
            if (nrows <= 0_I8B) cycle
            allocate(t_col(nrows))
            call reader%get_col("time", t_col, "last_frame_time")
            t = t_col(nrows)
            lfound = .true.
            deallocate(t_col)
            exit
         end do
         call reader%close()
         if (lfound) return
      end do
   end subroutine swiftest_arrow_last_frame_time


   function swiftest_arrow_has_frame(dataset_dir, t, dt) result(lfound)
      !! author: David A. Minton
      !!
      !! Whether a dataset has an output frame at time t, from run_state.arrows (whose time is always double precision),
      !! or from frames.arrows for output written before it existed
      implicit none
      character(len=*), intent(in) :: dataset_dir
         !! Arrow dataset directory
      real(DP),         intent(in) :: t, dt
         !! Time of the frame, and the step size (sets the time-matching tolerance)
      logical                      :: lfound
         !! .true. if the dataset has a frame at t
      type(arrow_reader) :: reader
      character(len=:), allocatable :: fpath
      integer(I8B) :: nbatches, b, r
      integer(I4B) :: ncols, k
      real(DP) :: tfound
      logical :: lexists
      character(len=*), dimension(2), parameter :: STREAMS = [character(len=16) :: "run_state.arrows", "frames.arrows"]

      lfound = .false.
      do k = 1, size(STREAMS)
         fpath = join_path(dataset_dir, trim(STREAMS(k)))
         inquire(file=fpath, exist=lexists)
         if (.not. lexists) cycle
         call reader%open(fpath, nbatches, ncols, "has_frame")
         if (nbatches > 0_I8B) then
            call find_time_row(reader, t, dt, b, r, tfound, .true., lfound)
            lfound = lfound .and. (abs(tfound - t) <= time_tol(t, dt))
         end if
         call reader%close()
         return
      end do
   end function swiftest_arrow_has_frame


   subroutine swiftest_arrow_read_run_state(dataset_dir, param)
      !! author: David A. Minton
      !!
      !! Restores the run state recorded with the frame at param%tstart in run_state.arrows: param%lfirstkick,
      !! param%lfirstenergy and the state of the random number generator. Output written before run_state.arrows existed
      !! has none, and then the values from the parameter file stand.
      implicit none
      character(len=*),           intent(in)    :: dataset_dir
         !! Arrow dataset directory
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      type(arrow_reader) :: reader
      character(len=:), allocatable :: fpath
      integer(I8B) :: nbatches, nrows, b, r
      integer(I4B) :: ncols, n, nnow
      real(DP) :: tfound
      logical :: lexists, lfound
      integer(I4B), dimension(:), allocatable :: kick, energy, state
      character(len=STRMAX), dimension(:), allocatable :: rng

      fpath = join_path(dataset_dir, "run_state.arrows")
      inquire(file=fpath, exist=lexists)
      if (.not. lexists) return
      call reader%open(fpath, nbatches, ncols, "read_run_state")
      call find_time_row(reader, param%tstart, param%dt, b, r, tfound, .true., lfound)
      if (.not. lfound .or. abs(tfound - param%tstart) > time_tol(param%tstart, param%dt)) then
         call reader%close()
         return
      end if
      call reader%read_batch(b, nrows, "read_run_state")
      allocate(kick(nrows), energy(nrows), rng(nrows))
      call reader%get_col("firstkick",   kick,   "read_run_state")
      call reader%get_col("firstenergy", energy, "read_run_state")
      call reader%get_col("rng_state",   rng,    "read_run_state")
      call reader%close()

      param%lfirstkick   = (kick(r) /= 0_I4B)
      param%lfirstenergy = (energy(r) /= 0_I4B)
      if (len_trim(rng(r)) > 0) then
         read(rng(r), *) n
         call random_seed(size=nnow)
         if (n == nnow) then
            allocate(state(n))
            read(rng(r), *) n, state(:)
            call random_seed(put=state)
         else
            ! Another compiler's generator: the run goes on, but its random draws differ from the original run's
            write(param%display_unit, *) "Warning: the random number generator state of the restart frame does not fit ", &
                                         "this build's generator, so random draws will differ from the original run"
         end if
      end if
   end subroutine swiftest_arrow_read_run_state


   subroutine swiftest_arrow_read_step_grid(dataset_dir, param)
      !! author: David A. Minton
      !!
      !! Sets the grid of steps of a restart from the frame at param%tstart: the step of the run it continues and the
      !! origin of that run's grid (param%dt_prev and param%tgrid_prev) as run_state.arrows records them with the frame.
      !! A restart with the same step goes on on the same grid, so it repeats the run. One with another step starts its
      !! grid afresh at the restart time (param%lregrid), as the frame is generally not on the grid of the new step. A new
      !! run, or output written before the step was recorded, has its grid start at T0.
      implicit none
      character(len=*),           intent(in)    :: dataset_dir
         !! Arrow dataset directory
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      type(arrow_reader) :: reader
      character(len=:), allocatable :: fpath
      integer(I8B) :: nbatches, nrows, b, r
      integer(I4B) :: ncols
      real(DP) :: tfound
      logical :: lfound
      real(DP), dimension(:), allocatable :: dt, tgrid

      param%tgrid = param%t0
      param%tgrid_prev = param%t0
      param%dt_prev = param%dt
      param%lregrid = .false.
      if (.not. param%lrestart) return
      fpath = join_path(dataset_dir, "run_state.arrows")
      if (.not. stream_has_column(fpath, "tgrid", "read_step_grid")) return
      call reader%open(fpath, nbatches, ncols, "read_step_grid")
      call find_time_row(reader, param%tstart, param%dt, b, r, tfound, .true., lfound)
      if (.not. lfound .or. abs(tfound - param%tstart) > time_tol(param%tstart, param%dt)) then
         call reader%close()
         return
      end if
      call reader%read_batch(b, nrows, "read_step_grid")
      allocate(dt(nrows), tgrid(nrows))
      call reader%get_col("dt",    dt,    "read_step_grid")
      call reader%get_col("tgrid", tgrid, "read_step_grid")
      call reader%close()

      param%dt_prev = dt(r)
      param%tgrid_prev = tgrid(r)
      param%lregrid = abs(param%dt - param%dt_prev) > 1e-12_DP * abs(param%dt)
      if (param%lregrid) then
         param%tgrid = param%tstart
      else
         param%tgrid = param%tgrid_prev
      end if
   end subroutine swiftest_arrow_read_step_grid

end module swiftest_arrow_store
