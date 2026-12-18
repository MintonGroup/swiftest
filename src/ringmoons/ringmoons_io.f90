! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(ringmoons) s_ringmoons_io
   !! The Ringmoons output, through the add-on output hooks (see swiftest_addon): `ring_states.arrows`, one row per frame
   !! with the ring's radial profiles, and `seed_states.arrows`, one row per seed per frame. Each frame's seeds are found
   !! through the nseed and seed_offset columns that Ringmoons adds to `frames.arrows`. Also reads the ring and seeds back.
   use, intrinsic :: iso_fortran_env, only: ERROR_UNIT
   use arrow_io
   use swiftest_arrow_store
   implicit none

contains

   module function ringmoons_io_output_streams(self) result(names)
      !! author: David A. Minton
      !!
      !! The Ringmoons stream with a frame_id column: ring_states.arrows. The rows of seed_states.arrows are found through
      !! frames.arrows instead (ringmoons_io_prepare_restart_output).
      implicit none
      ! Arguments
      class(ringmoons_addon), intent(in) :: self
         !! Ringmoons add-on
      ! Result
      character(len=STRMAX), dimension(:), allocatable :: names
         !! File names

      allocate(names(1))
      names(1) = "ring_states.arrows"

      return
   end function ringmoons_io_output_streams


   module subroutine ringmoons_io_frame_columns(self, names, nbits)
      !! author: David A. Minton
      !!
      !! The columns Ringmoons adds to frames.arrows: nseed, the number of seeds in the frame, and seed_offset, the row of
      !! seed_states.arrows where they start.
      implicit none
      ! Arguments
      class(ringmoons_addon),                            intent(in)  :: self
         !! Ringmoons add-on
      character(len=NAMELEN), dimension(:), allocatable, intent(out) :: names
         !! Column names
      integer(I4B),           dimension(:), allocatable, intent(out) :: nbits
         !! Width of each column, 32 or 64 bits

      allocate(names(2), nbits(2))
      names(1) = "nseed"
      nbits(1) = 32
      names(2) = "seed_offset"
      nbits(2) = 64

      return
   end subroutine ringmoons_io_frame_columns


   module subroutine ringmoons_io_initialize_output(self, nbody_system, param)
      !! author: David A. Minton
      !!
      !! Starts ring_states.arrows, once the number of ring bins is known, and seed_states.arrows on a new run.
      implicit none
      ! Arguments
      class(ringmoons_addon),       target, intent(inout) :: self
         !! Ringmoons add-on
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),           intent(inout) :: param
         !! Current run configuration parameters
      ! Internals
      type(arrow_schema) :: schema
      character(len=:), allocatable :: outdir

#ifdef COARRAY
      if (param%lcoarray .and. this_image() /= 1) return
#endif
      self%arrow_seed_offset = 0_I8B
      outdir = trim(adjustl(param%outfile))
      if (allocated(self%ring)) then
         if (self%ring%nbins > 0) then
            call build_ring_schema(schema, self%ring%nbins, param)
            call swiftest_arrow_init_empty_stream(swiftest_arrow_join_path(outdir, "ring_states.arrows"), schema, &
                                                  "init ring_states.arrows")
         end if
      end if
      call build_seed_schema(schema, param, .true.)
      call swiftest_arrow_init_empty_stream(swiftest_arrow_join_path(outdir, "seed_states.arrows"), schema, &
                                            "init seed_states.arrows")
      call schema%destroy()

      return
   end subroutine ringmoons_io_initialize_output


   module subroutine ringmoons_io_dump_output(self, system_history, islot, nframes, frame_id0, frame_values, param)
      !! author: David A. Minton
      !!
      !! Writes the ring of each buffered frame to ring_states.arrows and its seeds, in order of id, to seed_states.arrows,
      !! and gives each frame's nseed and seed_offset for frames.arrows.
      implicit none
      ! Arguments
      class(ringmoons_addon),                 intent(inout) :: self
         !! Ringmoons add-on on the live system, which keeps the seed row count
      class(swiftest_storage),        target, intent(inout) :: system_history
         !! The buffered frames
      integer(I4B),                           intent(in)    :: islot
         !! The add-on's slot in each snapshot's list of add-ons
      integer(I4B),                           intent(in)    :: nframes
         !! Number of buffered frames to write
      integer(I8B),                           intent(in)    :: frame_id0
         !! frame_id of the first of them
      integer(I8B), dimension(:,:),           intent(out)   :: frame_values
         !! nseed and seed_offset of each frame
      class(swiftest_parameters),             intent(inout) :: param
         !! Current run configuration parameters
      ! Internals
      type(arrow_schema) :: schema
      type(arrow_writer) :: writer
      character(len=:), allocatable :: outdir, rpath
      class(ringmoons_addon), pointer :: rm
      integer(I4B) :: iframe, nbins, nseed_f, i, j, c
      integer(I8B) :: tot_seed, pos_seed
      logical :: lexists
      integer(I4B), dimension(:), allocatable :: ind
      integer(I8B), dimension(:), allocatable :: f_id
      real(DP), dimension(:), allocatable :: f_time, r_inner, r_outer, r_alb, r_emis, r_rk, r_gam
      real(DP), dimension(:,:), allocatable :: r_r, r_sig, r_rp, r_mp, r_tau, r_nu, r_Q, r_vrel
      integer(I4B), dimension(:), allocatable :: s_id, s_stat
      real(DP), dimension(:), allocatable :: s_a, s_mass, s_Gmass, s_rad, s_rhill, s_dens

      frame_values(:,:) = 0_I8B
      if (nframes <= 0) return
      outdir = trim(adjustl(param%outfile))

      nbins = 0
      tot_seed = 0_I8B
      do iframe = 1, nframes
         rm => snapshot_addon(system_history, iframe, islot)
         if (.not. associated(rm)) cycle
         if (allocated(rm%ring)) nbins = max(nbins, rm%ring%nbins)
         if (allocated(rm%seed)) tot_seed = tot_seed + int(rm%seed%nbody, I8B)
      end do

      allocate(f_id(nframes), f_time(nframes))
      if (nbins > 0) then
         allocate(r_inner(nframes), r_outer(nframes))
         allocate(r_r(nbins, nframes), r_sig(nbins, nframes), r_rp(nbins, nframes), r_mp(nbins, nframes))
         allocate(r_tau(nbins, nframes), r_nu(nbins, nframes), r_Q(nbins, nframes), r_vrel(nbins, nframes))
         if (param%lyarkovsky_schach) allocate(r_alb(nframes), r_emis(nframes), r_rk(nframes), r_gam(nframes))
      end if
      if (tot_seed > 0_I8B) then
         allocate(s_id(tot_seed), s_stat(tot_seed), s_a(tot_seed), s_mass(tot_seed), &
                  s_Gmass(tot_seed), s_rad(tot_seed), s_rhill(tot_seed), s_dens(tot_seed))
      end if

      pos_seed = 0_I8B
      do iframe = 1, nframes
         f_id(iframe) = frame_id0 + int(iframe - 1, I8B)
         f_time(iframe) = 0.0_DP
         select type(snap => system_history%frame(iframe)%item)
         class is (swiftest_nbody_system)
            f_time(iframe) = snap%t
         end select
         frame_values(iframe, 2) = self%arrow_seed_offset + pos_seed
         rm => snapshot_addon(system_history, iframe, islot)
         if (.not. associated(rm)) cycle
         nseed_f = 0
         if (allocated(rm%seed)) nseed_f = rm%seed%nbody
         frame_values(iframe, 1) = int(nseed_f, I8B)

         if (allocated(rm%ring) .and. nbins > 0) then
            r_inner(iframe)   = rm%ring%r_inner
            r_outer(iframe)   = rm%ring%r_outer
            r_r(:, iframe)    = rm%ring%r(1:nbins)
            r_sig(:, iframe)  = rm%ring%sigma(1:nbins)
            r_rp(:, iframe)   = rm%ring%r_p(1:nbins)
            r_mp(:, iframe)   = rm%ring%m_p(1:nbins)
            r_tau(:, iframe)  = rm%ring%tau(1:nbins)
            r_nu(:, iframe)   = rm%ring%nu(1:nbins)
            r_Q(:, iframe)    = rm%ring%Q(1:nbins)
            r_vrel(:, iframe) = rm%ring%vrel_p(1:nbins)
            if (param%lyarkovsky_schach) then
               r_alb(iframe)  = rm%ring%albedo
               r_emis(iframe) = rm%ring%emissivity
               r_rk(iframe)   = rm%ring%rot_k
               r_gam(iframe)  = rm%ring%gamma
            end if
         end if

         if (nseed_f > 0) then
            call util_sort(rm%seed%id(1:nseed_f), ind)
            do i = 1, nseed_f
               j = ind(i)
               pos_seed = pos_seed + 1_I8B
               s_id(pos_seed)    = rm%seed%id(j)
               s_stat(pos_seed)  = rm%seed%status(j)
               s_a(pos_seed)     = rm%seed%a(j)
               s_mass(pos_seed)  = rm%seed%mass(j)
               s_Gmass(pos_seed) = rm%seed%Gmass(j)
               s_rad(pos_seed)   = rm%seed%radius(j)
               s_dens(pos_seed)  = rm%seed%density(j)
               s_rhill(pos_seed) = rm%seed%rhill(j)
            end do
            deallocate(ind)
         end if
      end do

      if (nbins > 0) then
         rpath = swiftest_arrow_join_path(outdir, "ring_states.arrows")
         call build_ring_schema(schema, nbins, param)
         inquire(file=rpath, exist=lexists)
         call writer%open(rpath, schema, lappend=lexists, call_identifier="dump ring_states.arrows")
         call writer%begin_batch(int(nframes, I8B), "dump ring_states.arrows")
         c = 0
         c = c + 1; call writer%set_col(c, f_id,    "dump ring_states.arrows")
         c = c + 1; call writer%set_col(c, f_time,  "dump ring_states.arrows")
         c = c + 1; call writer%set_col(c, r_inner, "dump ring_states.arrows")
         c = c + 1; call writer%set_col(c, r_outer, "dump ring_states.arrows")
         c = c + 1; call writer%set_col(c, r_r,     "dump ring_states.arrows")
         c = c + 1; call writer%set_col(c, r_sig,   "dump ring_states.arrows")
         c = c + 1; call writer%set_col(c, r_rp,    "dump ring_states.arrows")
         c = c + 1; call writer%set_col(c, r_mp,    "dump ring_states.arrows")
         c = c + 1; call writer%set_col(c, r_tau,   "dump ring_states.arrows")
         c = c + 1; call writer%set_col(c, r_nu,    "dump ring_states.arrows")
         c = c + 1; call writer%set_col(c, r_Q,     "dump ring_states.arrows")
         c = c + 1; call writer%set_col(c, r_vrel,  "dump ring_states.arrows")
         if (param%lyarkovsky_schach) then
            c = c + 1; call writer%set_col(c, r_alb,  "dump ring_states.arrows")
            c = c + 1; call writer%set_col(c, r_emis, "dump ring_states.arrows")
            c = c + 1; call writer%set_col(c, r_rk,   "dump ring_states.arrows")
            c = c + 1; call writer%set_col(c, r_gam,  "dump ring_states.arrows")
         end if
         call writer%write_batch("dump ring_states.arrows")
         call writer%close("dump ring_states.arrows")
      end if

      if (tot_seed > 0_I8B) then
         call build_seed_schema(schema, param, system_history%larrow_density)
         call writer%open(swiftest_arrow_join_path(outdir, "seed_states.arrows"), schema, lappend=.true., &
                          call_identifier="dump seed_states.arrows")
         call writer%begin_batch(tot_seed, "dump seed_states.arrows")
         call writer%set_col(1_I4B, s_id,    "dump seed_states.arrows")
         call writer%set_col(2_I4B, s_stat,  "dump seed_states.arrows")
         call writer%set_col(3_I4B, s_a,     "dump seed_states.arrows")
         call writer%set_col(4_I4B, s_mass,  "dump seed_states.arrows")
         call writer%set_col(5_I4B, s_Gmass, "dump seed_states.arrows")
         call writer%set_col(6_I4B, s_rad,   "dump seed_states.arrows")
         call writer%set_col(7_I4B, s_rhill, "dump seed_states.arrows")
         if (system_history%larrow_density) call writer%set_col(8_I4B, s_dens, "dump seed_states.arrows")
         call writer%write_batch("dump seed_states.arrows")
         call writer%close("dump seed_states.arrows")
      end if
      call schema%destroy()

      self%arrow_seed_offset = self%arrow_seed_offset + tot_seed

      return
   end subroutine ringmoons_io_dump_output


   module subroutine ringmoons_io_prepare_restart_output(self, nbody_system, keep_frames, param)
      !! author: David A. Minton
      !!
      !! Cuts ring_states.arrows back by frame_id, and seed_states.arrows back to the seeds of the frames frames.arrows
      !! keeps (it has been cut back already), which also gives the row where the restart's seeds start.
      implicit none
      ! Arguments
      class(ringmoons_addon),       target, intent(inout) :: self
         !! Ringmoons add-on on the live system
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      integer(I8B),                         intent(in)    :: keep_frames
         !! Number of frames the restart keeps
      class(swiftest_parameters),           intent(inout) :: param
         !! Current run configuration parameters
      ! Internals
      type(arrow_reader) :: reader
      character(len=:), allocatable :: outdir, fpath
      logical :: lexists
      integer(I8B) :: nbatches, nrows, b, r, keep_seed
      integer(I4B) :: ncols
      integer(I8B), dimension(:), allocatable :: id_col, off_col
      integer(I4B), dimension(:), allocatable :: n_col

      outdir = trim(adjustl(param%outfile))
      call swiftest_arrow_truncate_by_frame_id(swiftest_arrow_join_path(outdir, "ring_states.arrows"), keep_frames, &
                                               "truncate ring_states.arrows")

      keep_seed = 0_I8B
      fpath = swiftest_arrow_join_path(outdir, "frames.arrows")
      inquire(file=fpath, exist=lexists)
      if (lexists) then
         call reader%open(fpath, nbatches, ncols, "prepare_restart ringmoons frames")
         if (reader%has_col("nseed") .and. reader%has_col("seed_offset")) then
            outer: do b = 1_I8B, nbatches
               call reader%read_batch(b, nrows, "prepare_restart ringmoons frames")
               if (nrows <= 0_I8B) cycle
               allocate(id_col(nrows), off_col(nrows), n_col(nrows))
               call reader%get_col("frame_id",    id_col,  "prepare_restart ringmoons frames")
               call reader%get_col("nseed",       n_col,   "prepare_restart ringmoons frames")
               call reader%get_col("seed_offset", off_col, "prepare_restart ringmoons frames")
               do r = 1_I8B, nrows
                  if (id_col(r) >= keep_frames) then
                     deallocate(id_col, off_col, n_col)
                     exit outer
                  end if
                  keep_seed = off_col(r) + int(n_col(r), I8B)
               end do
               deallocate(id_col, off_col, n_col)
            end do outer
         end if
         call reader%close()
      end if

      fpath = swiftest_arrow_join_path(outdir, "seed_states.arrows")
      inquire(file=fpath, exist=lexists)
      if (lexists) call arrow_io_truncate_rows(fpath, keep_seed, "truncate seed_states.arrows")
      self%arrow_seed_offset = keep_seed

      return
   end subroutine ringmoons_io_prepare_restart_output


   function snapshot_addon(system_history, iframe, islot) result(rm)
      !! author: David A. Minton
      !!
      !! The Ringmoons add-on in slot islot of buffered frame iframe, or null if that slot holds another add-on.
      implicit none
      class(swiftest_storage), target, intent(in) :: system_history
         !! The buffered frames
      integer(I4B),                    intent(in) :: iframe, islot
         !! Frame and add-on slot
      class(ringmoons_addon), pointer :: rm
         !! The add-on

      rm => null()
      if (.not. allocated(system_history%frame(iframe)%item)) return
      select type(snap => system_history%frame(iframe)%item)
      class is (swiftest_nbody_system)
         if (allocated(snap%addons)) then
            if (islot <= size(snap%addons)) then
               select type(addon => snap%addons(islot)%item)
               class is (ringmoons_addon)
                  rm => addon
               end select
            end if
         end if
      end select
   end function snapshot_addon


   subroutine build_ring_schema(schema, nbins, param)
      !! author: David A. Minton
      !!
      !! Schema of ring_states.arrows: one row per output frame with the Ringmoons ring's radial profiles as fixed-size
      !! list columns, plus Schach Yarkovsky columns when that model is enabled.
      implicit none
      type(arrow_schema), intent(inout) :: schema
         !! Schema to build
      integer(I4B), intent(in) :: nbins
         !! Number of ring radial bins (length of the list columns)
      class(swiftest_parameters), intent(in) :: param
         !! Current run configuration parameters
      integer(I4B) :: s_type, v3_type, vlist_type, ncols, c

      call swiftest_arrow_float_types(param%out_type, s_type, v3_type, vlist_type)
      ncols = 12
      if (param%lyarkovsky_schach) ncols = ncols + 4

      call schema%init(ncols, "build_ring_schema")
      c = 0
      c = c + 1; call schema%set_col(c, "frame_id", ARROW_INT64)
      c = c + 1; call schema%set_col(c, "time",     s_type)
      c = c + 1; call schema%set_col(c, "r_inner",  s_type)
      c = c + 1; call schema%set_col(c, "r_outer",  s_type)
      c = c + 1; call schema%set_col(c, "r",        vlist_type, nbins)
      c = c + 1; call schema%set_col(c, "sigma",    vlist_type, nbins)
      c = c + 1; call schema%set_col(c, "r_p",      vlist_type, nbins)
      c = c + 1; call schema%set_col(c, "m_p",      vlist_type, nbins)
      c = c + 1; call schema%set_col(c, "tau",      vlist_type, nbins)
      c = c + 1; call schema%set_col(c, "nu",       vlist_type, nbins)
      c = c + 1; call schema%set_col(c, "Q_toomre", vlist_type, nbins)
      c = c + 1; call schema%set_col(c, "vrel_p",   vlist_type, nbins)
      if (param%lyarkovsky_schach) then
         c = c + 1; call schema%set_col(c, "albedo",     s_type)
         c = c + 1; call schema%set_col(c, "emissivity", s_type)
         c = c + 1; call schema%set_col(c, "rot_k",      s_type)
         c = c + 1; call schema%set_col(c, "gamma",      s_type)
      end if
   end subroutine build_ring_schema




   subroutine build_seed_schema(schema, param, ldensity)
      !! author: David A. Minton
      !!
      !! Schema of seed_states.arrows: one row per Ringmoons satellite seed per output frame.
      implicit none
      type(arrow_schema), intent(inout) :: schema
         !! Schema to build
      class(swiftest_parameters), intent(in) :: param
         !! Current run configuration parameters
      logical, intent(in) :: ldensity
         !! Whether to include the density (see swiftest_storage%larrow_density)
      integer(I4B) :: s_type, v3_type

      call swiftest_arrow_float_types(param%out_type, s_type, v3_type)
      call schema%init(merge(8_I4B, 7_I4B, ldensity), "build_seed_schema")
      call schema%set_col(1_I4B, "id",     ARROW_INT32)
      call schema%set_col(2_I4B, "status", ARROW_INT32)
      call schema%set_col(3_I4B, "a",      s_type)
      call schema%set_col(4_I4B, "mass",   s_type)
      call schema%set_col(5_I4B, "Gmass",  s_type)
      call schema%set_col(6_I4B, "radius", s_type)
      call schema%set_col(7_I4B, "rhill",  s_type)
      if (ldensity) call schema%set_col(8_I4B, "density", s_type)
   end subroutine build_seed_schema








   module subroutine ringmoons_io_read_ring_and_seed(ring, seed, t, dataset_dir, param, reg_opt)
      !! author: David A. Minton
      !!
      !! Reads Ringmoons `ring_states.arrows` and `seed_states.arrows` at time `t` from an Arrow dataset directory: the initial
      !! conditions, or the output a restart continues.
      implicit none
      class(ringmoons_ring),                 intent(inout) :: ring
         !! Ringmoons ring object that receives the ring state
      class(ringmoons_seed),                 intent(inout) :: seed
         !! Ringmoons seed object that receives the seed states
      real(DP),                              intent(in)    :: t
         !! Time to read
      character(len=*),                      intent(in)    :: dataset_dir
         !! Arrow dataset directory
      class(swiftest_parameters),            intent(in)    :: param
         !! Current run configuration parameters
      type(swiftest_body_registry), optional, intent(in)   :: reg_opt
         !! Body genealogy registry

      type(arrow_reader) :: reader
      character(len=:), allocatable :: rpath, fpath, spath
      logical :: lexists, lfound
      integer(I8B) :: nbatches, nrows, f_batch, f_row, seed_off, b, cum, lo_g, hi_g, lo_b, hi_b, copied, ncopy, d1, d2
      integer(I4B) :: ncols, ctype, nbins, nseed, i, idx
      real(DP) :: found_t
      integer(I4B), dimension(:), allocatable :: i_buf
      integer(I8B), dimension(:), allocatable :: i8_buf
      real(DP), dimension(:), allocatable :: r_buf
      real(DP), dimension(:,:), allocatable :: m_buf

      ! 1. Read ring_states.arrows (check dataset_dir first, fallback to param%ring_file)
      rpath = swiftest_arrow_join_path(dataset_dir, "ring_states.arrows")
      inquire(file=rpath, exist=lexists)
      if (.not. lexists) then
         rpath = swiftest_arrow_join_path(trim(adjustl(param%ring_file)), "ring_states.arrows")
         inquire(file=rpath, exist=lexists)
      end if
      if (.not. lexists) then
         write(ERROR_UNIT, *) "Error reading Arrow Ringmoons dataset: ring_states.arrows not found in ", trim(dataset_dir)
         call base_util_exit(FAILURE, param%display_unit)
      end if

      call reader%open(rpath, nbatches, ncols, "arrow_read_ring")
      if (.not. reader%has_col("r", ctype, nbins) .or. nbins <= 0) then
         call reader%close()
         write(ERROR_UNIT, *) "Error reading Arrow ring_states.arrows: invalid ring bin count"
         call base_util_exit(FAILURE, param%display_unit)
      end if

      call swiftest_arrow_find_time_row(reader, t, param%dt, f_batch, f_row, found_t, lfrom_end=param%lrestart, lfound=lfound)
      if (.not. lfound) then
         call reader%close()
         write(ERROR_UNIT, *) "Error reading Arrow ring_states.arrows: no time rows found"
         call base_util_exit(FAILURE, param%display_unit)
      end if

      call ring%setup(nbins, param)
      ring%t = found_t
      nrows = reader%current_nrows
      allocate(r_buf(nrows), m_buf(nbins, nrows))

      call reader%get_col("r_inner", r_buf, "arrow_read_ring"); ring%r_inner = r_buf(f_row)
      call reader%get_col("r_outer", r_buf, "arrow_read_ring"); ring%r_outer = r_buf(f_row)
      call reader%get_col("r",       m_buf, "arrow_read_ring"); ring%r(1:nbins)     = m_buf(:, f_row)
      call reader%get_col("sigma",   m_buf, "arrow_read_ring"); ring%sigma(1:nbins) = m_buf(:, f_row)
      call reader%get_col("r_p",     m_buf, "arrow_read_ring"); ring%r_p(1:nbins)   = m_buf(:, f_row)
      call reader%get_col("m_p",     m_buf, "arrow_read_ring"); ring%m_p(1:nbins)   = m_buf(:, f_row)
      if (reader%has_col("tau")) then
         call reader%get_col("tau", m_buf, "arrow_read_ring"); ring%tau(1:nbins) = m_buf(:, f_row)
      end if
      if (reader%has_col("nu")) then
         call reader%get_col("nu", m_buf, "arrow_read_ring"); ring%nu(1:nbins) = m_buf(:, f_row)
      end if
      if (reader%has_col("Q_toomre")) then
         call reader%get_col("Q_toomre", m_buf, "arrow_read_ring"); ring%Q(1:nbins) = m_buf(:, f_row)
      end if
      if (reader%has_col("vrel_p")) then
         call reader%get_col("vrel_p", m_buf, "arrow_read_ring"); ring%vrel_p(1:nbins) = m_buf(:, f_row)
      end if

      if (param%lyarkovsky_schach) then
         call reader%get_col("albedo",     r_buf, "arrow_read_ring"); ring%albedo     = r_buf(f_row)
         call reader%get_col("emissivity", r_buf, "arrow_read_ring"); ring%emissivity = r_buf(f_row)
         call reader%get_col("rot_k",      r_buf, "arrow_read_ring"); ring%rot_k      = r_buf(f_row)
         call reader%get_col("gamma",      r_buf, "arrow_read_ring"); ring%gamma      = r_buf(f_row)
      end if
      deallocate(r_buf, m_buf)
      call reader%close()

      ! 2. Read seed_states.arrows if nseed > 0 in frames.arrows
      nseed = 0
      seed_off = 0_I8B
      fpath = swiftest_arrow_join_path(dataset_dir, "frames.arrows")
      inquire(file=fpath, exist=lexists)
      if (lexists) then
         call reader%open(fpath, nbatches, ncols, "arrow_read_seed frames")
         if (nbatches > 0_I8B .and. reader%has_col("nseed") .and. reader%has_col("seed_offset")) then
            call swiftest_arrow_find_time_row(reader, t, param%dt, f_batch, f_row, found_t, lfrom_end=param%lrestart, lfound=lfound)
            if (lfound) then
               nrows = reader%current_nrows
               allocate(i_buf(nrows), i8_buf(nrows))
               call reader%get_col("nseed",       i_buf,  "arrow_read_seed nseed");       nseed    = i_buf(f_row)
               call reader%get_col("seed_offset", i8_buf, "arrow_read_seed seed_offset"); seed_off = i8_buf(f_row)
               deallocate(i_buf, i8_buf)
            end if
         end if
         call reader%close()
      end if

      call seed%setup(nseed, param)
      if (nseed <= 0) return

      spath = swiftest_arrow_join_path(dataset_dir, "seed_states.arrows")
      inquire(file=spath, exist=lexists)
      if (.not. lexists) return

      call reader%open(spath, nbatches, ncols, "arrow_read_seed")
      cum    = 0_I8B
      copied = 0_I8B
      lo_g   = seed_off
      hi_g   = seed_off + int(nseed, I8B)

      do b = 1_I8B, nbatches
         call reader%read_batch(b, nrows, "arrow_read_seed")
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

         allocate(i_buf(nrows), r_buf(nrows))
         call reader%get_col("id",     i_buf, "arrow_read_seed"); seed%id(d1:d2)     = i_buf(lo_b:hi_b)
         call reader%get_col("status", i_buf, "arrow_read_seed"); seed%status(d1:d2) = i_buf(lo_b:hi_b)
         call reader%get_col("a",      r_buf, "arrow_read_seed"); seed%a(d1:d2)      = r_buf(lo_b:hi_b)
         call reader%get_col("mass",   r_buf, "arrow_read_seed"); seed%mass(d1:d2)   = r_buf(lo_b:hi_b)
         call reader%get_col("Gmass",  r_buf, "arrow_read_seed"); seed%Gmass(d1:d2)  = r_buf(lo_b:hi_b)
         call reader%get_col("radius", r_buf, "arrow_read_seed"); seed%radius(d1:d2) = r_buf(lo_b:hi_b)
         call reader%get_col("rhill",  r_buf, "arrow_read_seed"); seed%rhill(d1:d2)  = r_buf(lo_b:hi_b)
         if (reader%has_col("density")) then
            call reader%get_col("density", r_buf, "arrow_read_seed"); seed%density(d1:d2) = r_buf(lo_b:hi_b)
         else
            seed%density(d1:d2) = 0.0_DP
         end if
         deallocate(i_buf, r_buf)

         copied = copied + ncopy
         cum = cum + nrows
         if (copied >= int(nseed, I8B)) exit
      end do
      call reader%close()

      do i = 1, nseed
         ! A saved density is kept as it is (see read_pl_slice); without one it follows from the mass and radius
         if (.not. (seed%density(i) > 0.0_DP)) then
            if (seed%radius(i) > tiny(1.0_DP)) then
               seed%density(i) = seed%mass(i) / ((4.0_DP / 3.0_DP) * PI * seed%radius(i)**3)
            else
               seed%density(i) = 0.0_DP
            end if
         end if
         idx = 0
         if (present(reg_opt)) then
            if (reg_opt%n > 0) idx = findloc(reg_opt%id(1:reg_opt%n), seed%id(i), dim=1)
         end if
         if (idx > 0) then
            call seed%info(i)%copy(reg_opt%info(idx))
            call seed%info(i)%set_value(status="ACTIVE")
         else
            call seed%info(i)%set_value(particle_type=SEED_TYPE_NAME, status="ACTIVE")
         end if
      end do
      seed%maxid = max(seed%maxid, maxval(seed%id(1:nseed)))
   end subroutine ringmoons_io_read_ring_and_seed

end submodule s_ringmoons_io
