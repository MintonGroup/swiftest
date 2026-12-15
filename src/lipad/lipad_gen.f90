! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(lipad) s_lipad_gen
   !! author: David A. Minton
   !!
   !! Tracers generated during a run from a schedule (LIPAD_GEN_FILE), as a source of planetesimals or pebbles: for
   !! example the pebbles that form and drift in from the outer disk in the simulations of Kretke & Levison (2014) and
   !! Levison, Kretke & Duncan (2015).
   !!
   !! Each line of the file gives a time, the planetesimal radius of a tracer, and its heliocentric position and velocity,
   !! in system units; the times must not decrease, and lines starting with # are skipped. At the opening of each
   !! statistical block, every entry whose time has come joins the run as a tracer of mass LIPAD_GEN_MASS. The index of
   !! the next entry and the tracer mass are written to restart files (LIPAD_GEN_NEXT, LIPAD_GEN_MASS), so a restarted
   !! run generates the same tracers at the same times. The energy, angular momentum and mass the new tracers bring are
   !! booked in the ledger entry "tracer_generation".
   !!
   !! Adapted from Hal Levison's LIPAD routines io_init_gen, gen_part, gen_part1 and io_dump_gen (swift_lipadBC.f), with
   !! these differences:
   !!
   !! - LIPAD's file opens with the time and a flag that seeds its dust reservoir (dust_acc); here it holds only the
   !!   schedule.
   !! - LIPAD generates after each N-body step; here at the opening of the next statistical block, at most
   !!   LIPAD_NSTAT_RATIO - 1 steps later.
   !! - LIPAD stops generating for good at an entry with a time not above zero, and its restart file loses the last
   !!   entry when one is left; neither happens here.
   !!
   !! With LIPAD_DUST_ACCRETION, the entries still to come also stand for dust (LIPAD's lpgrowd). When a run starts, each
   !! adds the mass of a tracer to the dust reservoir of its annulus of the disk grid. Pebbles sweep the dust up
   !! (lipad_gas_dust_sweep_system), and a tracer whose mass has doubled is split into copies on its orbit, each paid for
   !! by cancelling an entry still to come in its annulus or the next two outward (lipad_gen_dust_split_system). A
   !! generated tracer takes its mass out of the reservoir; a cancelled entry is skipped. The reservoir and the counts of
   !! cancelled entries go to restart files (LIPAD_DUST_RESERVOIR_<n>, LIPAD_GEN_CANCEL_<n>). Adapted from Hal Levison's
   !! LIPAD routines dust_acc_init, dust_acc_gen and dust_acc_donors, with these corrections:
   !!
   !! - dust_acc_init leaves the first entry out of the reservoir; here every entry still to come is in it.
   !! - dust_acc takes the swept-up dust out of the reservoir and dust_acc_gen takes it out again for each copy, and also
   !!   cancels entries whose mass the reservoir still holds; here the copies take nothing more out, since their mass was
   !!   taken when it was swept up and the cancelled entries pay for it.
   !! - dust_acc_gen places a copy at a mean anomaly that is never set; here it has the mean anomaly of the tracer it is
   !!   copied from, on an orbit turned to a random node, as LIPAD intends.
   !! - dust_acc_gen resets the growth of a split tracer to 1, losing the fraction of a copy left over and all of it when
   !!   too few entries can be cancelled; here the growth left over is kept for a later split.
   use swiftest
   integer(I4B), parameter :: NRES_BLOCK = 16
      !! Values of the dust reservoir per restart-file key (25 characters each, within the 512 of a value)
   integer(I4B), parameter :: NCAN_BLOCK = 32
      !! Counts of cancelled entries per restart-file key
contains

   module subroutine lipad_gen_read_system(self, param)
      !! author: David A. Minton
      !!
      !! Reads the generation file and, unless LIPAD_GEN_MASS is given, sets the mass of a generated tracer to that of the
      !! last tracer of the initial conditions, or to just under the tracer limit GMTINY if there is none (LIPAD's
      !! mtracer). Keeps LIPAD_GEN_MASS and LIPAD_GEN_NEXT with the LIPAD_* keys, so that they are written to restart files.
      implicit none
      ! Arguments
      class(lipad_nbody_system),  target, intent(inout) :: self
         !! LIPAD nbody system object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      ! Internals
      integer(I4B) :: unit, ios, n, i, j
      character(len=1024) :: line
      real(DP) :: tv, rv
      real(DP), dimension(6) :: xv
      real(DP), dimension(:), allocatable :: tl, rl
      real(DP), dimension(:,:), allocatable :: xl
      character(STRMAX) :: val
      integer(I4B) :: ir
      logical :: lreservoir

      associate(lp => self%lipad_param)
         open(newunit=unit, file=trim(lp%gen_file), status="old", action="read", iostat=ios)
         if (ios /= 0) then
            write(*,*) "Cannot open LIPAD_GEN_FILE " // trim(lp%gen_file)
            call base_util_exit(FAILURE, param%display_unit)
         end if
         allocate(tl(64), rl(64), xl(6, 64))
         n = 0
         do
            read(unit, '(A)', iostat=ios) line
            if (ios /= 0) exit
            line = adjustl(line)
            if ((len_trim(line) == 0) .or. (line(1:1) == "#")) cycle
            read(line, *, iostat=ios) tv, rv, xv(:)
            if (ios /= 0) then
               write(*,*) "Bad line in LIPAD_GEN_FILE: " // trim(line)
               call base_util_exit(FAILURE, param%display_unit)
            end if
            if ((n > 0) .and. (tv < tl(max(n, 1)))) then
               write(*,*) "The times in LIPAD_GEN_FILE must not decrease"
               call base_util_exit(FAILURE, param%display_unit)
            end if
            if (rv <= 0.0_DP) then
               write(*,*) "The planetesimal radii in LIPAD_GEN_FILE must be positive"
               call base_util_exit(FAILURE, param%display_unit)
            end if
            n = n + 1
            if (n > size(tl)) then
               tl = [tl, tl]
               rl = [rl, rl]
               xl = reshape([xl, xl], [6, 2 * size(xl, 2)])
            end if
            tl(n) = tv
            rl(n) = rv
            xl(:, n) = xv(:)
         end do
         close(unit)
         self%gen_t = tl(1:n)
         self%gen_radius_ps = rl(1:n)
         self%gen_rv = xl(:, 1:n)
         if ((lp%gen_next < 1) .or. (lp%gen_next > n + 1)) then
            write(*,*) "LIPAD_GEN_NEXT is outside LIPAD_GEN_FILE"
            call base_util_exit(FAILURE, param%display_unit)
         end if

         if (lp%gen_mass <= 0.0_DP) then
            lp%gen_mass = param%GMTINY / param%GU * (1.0_DP - 1.0e-8_DP)
            select type(pl => self%pl)
            class is (lipad_pl)
               do i = pl%nbody, 1, -1
                  if ((pl%status(i) /= INACTIVE) .and. (pl%lipad_class(i) == LIPAD_CLASS_TRACER)) then
                     lp%gen_mass = pl%mass(i)
                     exit
                  end if
               end do
            end select
         end if
         write(val, '(ES25.17E3)') lp%gen_mass
         call set_ext_param(param, "LIPAD_GEN_MASS", val)
         write(val, '(I0)') lp%gen_next
         call set_ext_param(param, "LIPAD_GEN_NEXT", val)

         if (lp%ldust_accretion) then
            ! The reservoir of a restarted run is read back; that of a new run is seeded by the entries still to come
            call read_blocks(param, self%disk%nbin_r, self%dust_reservoir, self%gen_cancel, lreservoir)
            if (.not. lreservoir) then
               self%dust_reservoir(:) = 0.0_DP
               do j = lp%gen_next, n
                  ir = gen_annulus(self, j)
                  if (ir > 0) self%dust_reservoir(ir) = self%dust_reservoir(ir) + lp%gen_mass
               end do
            end if
            call store_blocks(self, param)
         end if
      end associate

      return
   end subroutine lipad_gen_read_system


   module subroutine lipad_gen_tracers_system(self, param, t)
      !! author: David A. Minton
      !!
      !! Adds as tracers the entries of the generation file whose time is not after t (to within a millionth of a step),
      !! and books what they bring in the ledger entry "tracer_generation". A generated tracer has the planetesimal radius,
      !! position and velocity of its entry, the mass LIPAD_GEN_MASS, and the radius of a body of that mass at the
      !! planetesimal density (LIPAD's gen_part1).
      implicit none
      ! Arguments
      class(lipad_nbody_system),  target, intent(inout) :: self
         !! LIPAD nbody system object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                   intent(in)    :: t
         !! Simulation time
      ! Internals
      integer(I4B) :: j, k, n, npl, id, ir, nnew, id_new
      integer(I4B), dimension(:), allocatable :: jnew
      real(DP) :: E_before, pe_pairs_before, GM_before, GM_after, m, rho
      real(DP), dimension(NDIM) :: L_before
      logical, dimension(:), allocatable :: lsource
      class(lipad_pl), allocatable :: adds
      character(STRMAX) :: val, newname
      character(len=*), parameter :: GENFMT = '("Gen",I0.8)'

      if (.not. allocated(self%gen_t)) return
      associate(lp => self%lipad_param, cb => self%cb)
         n = 0
         do j = lp%gen_next, size(self%gen_t)
            if (self%gen_t(j) > t + 1.0e-6_DP * param%dt) exit
            n = n + 1
         end do
         if (n == 0) return

         ! With dust accretion, an entry cancelled to pay for a copy of a tracer is skipped, and a generated tracer takes
         ! its mass out of the reservoir
         allocate(jnew(n))
         nnew = 0
         do j = lp%gen_next, lp%gen_next + n - 1
            ir = 0
            if (lp%ldust_accretion) ir = gen_annulus(self, j)
            if (ir > 0) then
               if (self%gen_cancel(ir) > 0) then
                  self%gen_cancel(ir) = self%gen_cancel(ir) - 1
                  cycle
               end if
               self%dust_reservoir(ir) = max(self%dust_reservoir(ir) - lp%gen_mass, 0.0_DP)
            end if
            nnew = nnew + 1
            jnew(nnew) = j
         end do
         lp%gen_next = lp%gen_next + n
         write(val, '(I0)') lp%gen_next
         call set_ext_param(param, "LIPAD_GEN_NEXT", val)
         if (lp%ldust_accretion) call store_blocks(self, param)
         if (nnew == 0) return

         select type(pl => self%pl)
         class is (lipad_pl)
            npl = pl%nbody
            if (param%lenergy) then
               call self%get_energy_and_momentum(param)
               E_before = self%te
               L_before(:) = self%L_total(:)
               pe_pairs_before = self%pe_pairs
            end if
            GM_before = sum(pl%Gmass(1:npl), pl%status(1:npl) /= INACTIVE)
            id_new = self%maxid + 1

            ! Each new tracer starts as a copy of an existing body, whose state is then replaced
            allocate(adds, mold=pl)
            call adds%setup(0, param)
            allocate(lsource(npl), source=.false.)
            lsource(1) = .true.
            m = lp%gen_mass
            rho = lp%density_ps
            do n = 1, nnew
               j = jnew(n)
               call adds%append(pl, lsource)
               k = adds%nbody
               adds%rh(:, k) = self%gen_rv(1:3, j)
               adds%vh(:, k) = self%gen_rv(4:6, j)
               ! Mass and radius as a restarted run derives them from G m
               adds%Gmass(k) = param%GU * m
               adds%mass(k) = adds%Gmass(k) / param%GU
               adds%density(k) = rho
               adds%radius(k) = (3 * adds%mass(k) / (4 * PI * rho))**THIRD
               ! The radius is derived back from the mass, as at start-up, so that a restarted run reads the same value
               adds%mass_ps(k) = 4 * PI * rho * self%gen_radius_ps(j)**3 / 3
               adds%radius_ps(k) = (3 * adds%mass_ps(k) / (4 * PI * rho))**THIRD
               adds%mass_ps_comp(k) = 0.0_DP
               adds%tstop(k) = LIPAD_TSTOP_NONE
               adds%lz_pending(k) = 0.0_DP
               adds%dust_growth(k) = 1.0_DP
               adds%migr_count(k) = 0
               adds%migr_accel(k) = 0.0_DP
               if (size(adds%migr_dadt, 1) > 0) adds%migr_dadt(:, k) = 0.0_DP
               adds%emfrag_partner(k) = 0
               adds%emfrag_mass(k) = 0.0_DP
               adds%emfrag_radius_ps(k) = 0.0_DP
               adds%emfrag_q(k) = 0.0_DP
               if (param%lrotation) then
                  adds%rot(:, k) = 0.0_DP
                  adds%Ip(:, k) = 0.4_DP
               end if
               self%maxid = self%maxid + 1
               adds%id(k) = self%maxid
               adds%status(k) = ACTIVE
               write(newname, GENFMT) adds%id(k)
               call adds%info(k)%set_value(name=newname, status="ACTIVE", origin_type="Generated", origin_time=t, &
                                           origin_rh=adds%rh(:, k), origin_vh=adds%vh(:, k))
            end do
            if (allocated(self%pl_adds)) deallocate(self%pl_adds)
            allocate(self%pl_adds, source=adds)
            call pl%rearray(self, param)
            call self%pl_adds%setup(0, param)
            call pl%rh2rb(cb)
            call pl%vh2vb(cb)
            call pl%classify(param, lp)
            self%lfield_current = .false.

            GM_after = sum(pl%Gmass(1:pl%nbody), pl%status(1:pl%nbody) /= INACTIVE)
            if (param%lenergy) then
               call self%get_energy_and_momentum(param, pe_pairs=pe_pairs_with_new(pl, id_new, pe_pairs_before))
               id = self%get_ledger_id("tracer_generation")
               call self%book_ledger(id, dE=self%te - E_before, dL=self%L_total(:) - L_before(:), dGM=GM_after - GM_before)
            end if
         end select
      end associate

      return
   end subroutine lipad_gen_tracers_system


   module subroutine lipad_gen_dust_split_system(self, param, t)
      !! author: David A. Minton
      !!
      !! Splits each tracer whose mass has grown by a factor of 2 or more with dust (dust_growth) into whole copies: a tracer
      !! that has grown by g makes int(g) - 1 copies with its planetesimal size, and keeps the growth left over. Each copy
      !! is paid for by cancelling an entry of the generation file still to come, in the tracer's annulus or else the next
      !! two outward, and as many copies are made as entries can be found. A copy has the orbital elements of its tracer
      !! but a random node, and with LIPAD_DUST_SPLIT_SIGMA_A a semimajor axis spread by that fraction (rms). What the
      !! copies bring is booked in the ledger entry "dust_accretion".
      !!
      !! Adapted from Hal Levison's LIPAD routines dust_acc_gen and dust_acc_donors (swift_lipadBC.f); see the submodule
      !! header for the corrections.
      implicit none
      ! Arguments
      class(lipad_nbody_system),  target, intent(inout) :: self
         !! LIPAD nbody system object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                   intent(in)    :: t
         !! Simulation time
      ! Internals
      integer, parameter :: IUOFF = 2
         !! Number of annuli outward of a tracer's own in which entries may be cancelled (LIPAD's IUOFF)
      integer(I4B), parameter :: STREAM_DUST_SPLIT = 9
         !! Stream of the counter-based random number generator for the copies
      integer(I4B) :: i, j, k, n, npl, id, ir, ir0, nwant, nmade, ntake, ncopy, id_new
      integer(I4B), dimension(:), allocatable :: npending
      real(DP) :: E_before, pe_pairs_before, GM_before, GM_after, mu, a, e, inc, capom, omega, capm, varpi, lam, f, cape, capf, u1, u2
      real(DP), dimension(NDIM) :: L_before, r, v
      integer(I8B) :: tword
      integer(I8B), dimension(4) :: bits
      logical, dimension(:), allocatable :: lsource
      class(lipad_pl), allocatable :: adds
      character(STRMAX) :: newname
      character(len=*), parameter :: DUSTFMT = '("Dust",I0.8)'

      if (.not. self%lipad_param%ldust_accretion) return
      select type(pl => self%pl)
      class is (lipad_pl)
         npl = pl%nbody
         if (npl == 0) return
         if (.not. any((pl%dust_growth(1:npl) >= 2.0_DP) .and. (pl%status(1:npl) /= INACTIVE) &
                       .and. (pl%lipad_class(1:npl) == LIPAD_CLASS_TRACER))) return
         associate(lp => self%lipad_param, cb => self%cb, nr => self%disk%nbin_r)
            ! Entries still to come in each annulus that have not been cancelled
            allocate(npending(nr))
            npending(:) = -self%gen_cancel(:)
            do j = lp%gen_next, size(self%gen_t)
               ir = gen_annulus(self, j)
               if (ir > 0) npending(ir) = npending(ir) + 1
            end do

            if (param%lenergy) then
               call self%get_energy_and_momentum(param)
               E_before = self%te
               L_before(:) = self%L_total(:)
               pe_pairs_before = self%pe_pairs
            end if
            GM_before = sum(pl%Gmass(1:npl), pl%status(1:npl) /= INACTIVE)
            id_new = self%maxid + 1
            tword = self%rng_counter(param, t)
            mu = cb%Gmass

            allocate(adds, mold=pl)
            call adds%setup(0, param)
            allocate(lsource(npl))
            ncopy = 0
            ! The bodies are in a fixed order (by mass, then id; lipad_util_rearray_pl), so the cancellations do not depend
            ! on the number of threads or on a restart
            do i = 1, npl
               if ((pl%status(i) == INACTIVE) .or. (pl%lipad_class(i) /= LIPAD_CLASS_TRACER)) cycle
               if (pl%dust_growth(i) < 2.0_DP) cycle
               nwant = int(pl%dust_growth(i)) - 1
               ir0 = self%disk%bin_r(hypot(pl%rh(1, i), pl%rh(2, i)))
               nmade = 0
               if (ir0 > 0) then
                  do ir = ir0, min(ir0 + IUOFF, nr)
                     ntake = min(nwant - nmade, max(npending(ir), 0))
                     npending(ir) = npending(ir) - ntake
                     self%gen_cancel(ir) = self%gen_cancel(ir) + ntake
                     nmade = nmade + ntake
                     if (nmade == nwant) exit
                  end do
               end if
               if (nmade < nwant) then
                  write(*, '(A,I0,A,I0,A,I0,A)') " LIPAD: tracer ", pl%id(i), " found entries to pay for ", nmade, " of ", &
                     nwant, " copies; the rest of its growth is kept"
               end if
               if (nmade == 0) cycle
               pl%dust_growth(i) = pl%dust_growth(i) - nmade

               call swiftest_orbel_xv2el(mu, pl%rh(1, i), pl%rh(2, i), pl%rh(3, i), pl%vh(1, i), pl%vh(2, i), &
                                         pl%vh(3, i), a, e, inc, capom, omega, capm, varpi, lam, f, cape, capf)
               lsource(:) = .false.
               lsource(i) = .true.
               do n = 1, nmade
                  bits = lipad_kernel_philox4x32([int(pl%id(i), I8B), tword, &
                                                  int(STREAM_DUST_SPLIT, I8B) * 65536_I8B + int(n, I8B), 0_I8B], &
                                                  lp%rng_key)
                  capom = 360.0_DP * lipad_kernel_uniform53(bits(1), bits(2))
                  if (lp%dust_split_sigma_a > 0.0_DP) then
                     u1 = lipad_kernel_uniform53(bits(3), bits(4))
                     bits = lipad_kernel_philox4x32([int(pl%id(i), I8B), tword, &
                                                     int(STREAM_DUST_SPLIT, I8B) * 65536_I8B + int(n, I8B), 1_I8B], &
                                                     lp%rng_key)
                     u2 = lipad_kernel_uniform53(bits(1), bits(2))
                     a = a * (1.0_DP + lp%dust_split_sigma_a * sqrt(-2 * log(u1)) * cos(2 * PI * u2))
                  end if
                  call swiftest_orbel_el2xv(mu, a, e, inc, capom, omega, capm, r(1), r(2), r(3), v(1), v(2), v(3))
                  call adds%append(pl, lsource)
                  k = adds%nbody
                  adds%rh(:, k) = r(:)
                  adds%vh(:, k) = v(:)
                  adds%dust_growth(k) = 1.0_DP
                  adds%lz_pending(k) = 0.0_DP
                  adds%migr_count(k) = 0
                  adds%migr_accel(k) = 0.0_DP
                  if (size(adds%migr_dadt, 1) > 0) adds%migr_dadt(:, k) = 0.0_DP
                  adds%emfrag_partner(k) = 0
                  adds%emfrag_mass(k) = 0.0_DP
                  adds%emfrag_radius_ps(k) = 0.0_DP
                  adds%emfrag_q(k) = 0.0_DP
                  self%maxid = self%maxid + 1
                  adds%id(k) = self%maxid
                  adds%status(k) = ACTIVE
                  write(newname, DUSTFMT) adds%id(k)
                  call adds%info(k)%set_value(name=newname, status="ACTIVE", origin_type="Dust", origin_time=t, &
                                              origin_rh=adds%rh(:, k), origin_vh=adds%vh(:, k), parent_id=pl%id(i))
               end do
               ncopy = ncopy + nmade
            end do
            call store_blocks(self, param)
            if (ncopy == 0) return

            if (allocated(self%pl_adds)) deallocate(self%pl_adds)
            allocate(self%pl_adds, source=adds)
            call pl%rearray(self, param)
            call self%pl_adds%setup(0, param)
            call pl%rh2rb(cb)
            call pl%vh2vb(cb)
            call pl%classify(param, lp)
            self%lfield_current = .false.

            GM_after = sum(pl%Gmass(1:pl%nbody), pl%status(1:pl%nbody) /= INACTIVE)
            if (param%lenergy) then
               call self%get_energy_and_momentum(param, pe_pairs=pe_pairs_with_new(pl, id_new, pe_pairs_before))
               id = self%get_ledger_id("dust_accretion")
               call self%book_ledger(id, dE=self%te - E_before, dL=self%L_total(:) - L_before(:), dGM=GM_after - GM_before)
            end if
         end associate
      end select

      return
   end subroutine lipad_gen_dust_split_system


   pure function gen_annulus(self, j) result(ir)
      !! author: David A. Minton
      !!
      !! Annulus of the disk grid of entry j of the generation file, or 0 off the grid
      implicit none
      class(lipad_nbody_system), target, intent(in) :: self
         !! LIPAD nbody system object
      integer(I4B),              intent(in) :: j
         !! Index of the entry of the generation file
      integer(I4B)                          :: ir
         !! Annulus of the disk grid holding the entry, or 0 off the grid

      ir = self%disk%bin_r(hypot(self%gen_rv(1, j), self%gen_rv(2, j)))

      return
   end function gen_annulus


   subroutine read_blocks(param, nr, reservoir, cancel, lfound)
      !! author: David A. Minton
      !!
      !! Reads the dust reservoir and the counts of cancelled entries from the LIPAD_DUST_RESERVOIR_<n> and
      !! LIPAD_GEN_CANCEL_<n> keys of a restart file, if it has them
      implicit none
      class(swiftest_parameters),              intent(in)  :: param
         !! Current run configuration parameters
      integer(I4B),                            intent(in)  :: nr
         !! Number of annuli of the disk grid
      real(DP),     dimension(:), allocatable, intent(out) :: reservoir
         !! Mass of dust in each annulus (nr)
      integer(I4B), dimension(:), allocatable, intent(out) :: cancel
         !! Number of cancelled entries of the generation file in each annulus (nr)
      logical,                                 intent(out) :: lfound
         !! .true. if the LIPAD_DUST_SEEDED key is present
      integer(I4B) :: k, ib, i1, i2, ios
      character(STRMAX) :: name

      allocate(reservoir(nr), cancel(nr))
      reservoir(:) = 0.0_DP
      cancel(:) = 0
      lfound = .false.
      if (.not. allocated(param%ext_param_name)) return
      do k = 1, size(param%ext_param_name)
         name = adjustl(param%ext_param_name(k))
         if (trim(name) == "LIPAD_DUST_SEEDED") then
            lfound = .true.
         else if (index(name, "LIPAD_DUST_RESERVOIR_") == 1) then
            read(name(22:), *) ib
            i1 = (ib - 1) * NRES_BLOCK + 1
            i2 = min(ib * NRES_BLOCK, nr)
            read(param%ext_param_value(k), *, iostat=ios) reservoir(i1:i2)
         else if (index(name, "LIPAD_GEN_CANCEL_") == 1) then
            read(name(18:), *) ib
            i1 = (ib - 1) * NCAN_BLOCK + 1
            i2 = min(ib * NCAN_BLOCK, nr)
            read(param%ext_param_value(k), *, iostat=ios) cancel(i1:i2)
         end if
      end do

      return
   end subroutine read_blocks


   module subroutine lipad_gen_store_dust_system(self, param)
      !! author: David A. Minton
      !!
      !! Keeps the dust reservoir and the counts of cancelled entries of the generation file with the LIPAD_* keys, so that
      !! they are written to restart files
      implicit none
      class(lipad_nbody_system),  target, intent(in)    :: self
         !! LIPAD nbody system object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters

      if (allocated(self%dust_reservoir)) call store_blocks(self, param)

      return
   end subroutine lipad_gen_store_dust_system


   subroutine store_blocks(self, param)
      !! author: David A. Minton
      !!
      !! Keeps the dust reservoir and the counts of cancelled entries with the LIPAD_* keys, in blocks short enough for a
      !! parameter value, so that they are written to restart files. Only the blocks that hold something, or have held
      !! something, are kept; LIPAD_DUST_SEEDED marks that the reservoir has been seeded, so that it is read back even
      !! when empty.
      implicit none
      class(lipad_nbody_system),  target, intent(in)    :: self
         !! LIPAD nbody system object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      integer(I4B) :: ib, i1, i2, nr, i
      character(STRMAX) :: name, val
      character(len=32) :: num

      call set_ext_param(param, "LIPAD_DUST_SEEDED", "T")
      nr = size(self%dust_reservoir)
      do ib = 1, (nr + NRES_BLOCK - 1) / NRES_BLOCK
         i1 = (ib - 1) * NRES_BLOCK + 1
         i2 = min(ib * NRES_BLOCK, nr)
         write(name, '("LIPAD_DUST_RESERVOIR_",I0)') ib
         if (all(self%dust_reservoir(i1:i2) == 0.0_DP) .and. (.not. has_ext_param(param, trim(name)))) cycle
         val = ""
         do i = i1, i2
            write(num, '(ES24.17E3)') self%dust_reservoir(i)
            if (i > i1) val = trim(val) // ","
            val = trim(val) // trim(adjustl(num))
         end do
         call set_ext_param(param, trim(name), val)
      end do
      do ib = 1, (nr + NCAN_BLOCK - 1) / NCAN_BLOCK
         i1 = (ib - 1) * NCAN_BLOCK + 1
         i2 = min(ib * NCAN_BLOCK, nr)
         write(name, '("LIPAD_GEN_CANCEL_",I0)') ib
         if (all(self%gen_cancel(i1:i2) == 0) .and. (.not. has_ext_param(param, trim(name)))) cycle
         write(val, '(*(I0,:,","))') self%gen_cancel(i1:i2)
         call set_ext_param(param, trim(name), val)
      end do

      return
   end subroutine store_blocks


   function has_ext_param(param, name) result(lhas)
      !! author: David A. Minton
      !!
      !! True if the LIPAD_* keys written to restart files hold name
      implicit none
      class(swiftest_parameters), intent(in) :: param
         !! Current run configuration parameters
      character(len=*),           intent(in) :: name
         !! Name of the key
      logical                                :: lhas
         !! .true. if `param%ext_param_name` holds the key
      integer(I4B) :: k

      lhas = .false.
      if (.not. allocated(param%ext_param_name)) return
      do k = 1, size(param%ext_param_name)
         if (trim(adjustl(param%ext_param_name(k))) == name) then
            lhas = .true.
            return
         end if
      end do

      return
   end function has_ext_param


   subroutine set_ext_param(param, name, val)
      !! author: David A. Minton
      !!
      !! Keeps a value with the LIPAD_* keys, so that it is written to restart files
      implicit none
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      character(len=*),           intent(in)    :: name, val
         !! Name of the key and its value, replaced if the key is already present
      integer(I4B) :: k

      if (.not. allocated(param%ext_param_name)) allocate(param%ext_param_name(0), param%ext_param_value(0))
      do k = 1, size(param%ext_param_name)
         if (trim(adjustl(param%ext_param_name(k))) == name) then
            param%ext_param_value(k) = adjustl(val)
            return
         end if
      end do
      param%ext_param_name = [param%ext_param_name, [character(STRMAX) :: name]]
      param%ext_param_value = [param%ext_param_value, [character(STRMAX) :: adjustl(val)]]

      return
   end subroutine set_ext_param


   function pe_pairs_with_new(pl, id_new, pe_pairs_before) result(pe_pairs)
      !! author: David A. Minton
      !!
      !! The pair potential energy after bodies were added, from the sum before: adding bodies leaves the other bodies where
      !! they were and their masses unchanged, so the new sum is the old one plus the pairs that include a new body (an id 
      !! of id_new or above), each counted once, with the pair rule and the form of the full sum 
      !! (swiftest_util_get_potential_energy). This costs O(N * nnew) instead of a second O(N^2) sum, as in symba_discard_pl.
      implicit none
      ! Arguments
      class(lipad_pl), intent(in) :: pl
         !! LIPAD massive body object, after the new bodies were added
      integer(I4B),    intent(in) :: id_new
         !! Lowest id of the new bodies
      real(DP),        intent(in) :: pe_pairs_before
         !! Pair potential energy before the bodies were added
      ! Result
      real(DP)                    :: pe_pairs
         !! Pair potential energy with the new bodies
      ! Internals
      integer(I4B) :: i, j

      pe_pairs = pe_pairs_before
      do i = 1, pl%nbody
         if ((pl%id(i) < id_new) .or. (pl%status(i) == INACTIVE)) cycle
         do j = 1, pl%nbody
            if ((j == i) .or. (pl%status(j) == INACTIVE)) cycle
            if ((pl%id(j) >= id_new) .and. (j < i)) cycle ! A pair of new bodies is counted once
            if (.not. swiftest_util_pair_interacts(pl%Gmass(i), pl%Gmass(j), pl%GMtiny, pl%GMfull)) cycle
            pe_pairs = pe_pairs - pl%Gmass(min(i, j)) * pl%mass(max(i, j)) / norm2(pl%rh(:, i) - pl%rh(:, j))
         end do
      end do

   end function pe_pairs_with_new

end submodule s_lipad_gen
