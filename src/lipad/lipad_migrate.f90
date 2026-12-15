! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(lipad) s_lipad_migrate
   !! author: David A. Minton
   !!
   !! Planetesimal-driven migration of sub-embryos (Levison, Duncan & Thommes 2012, Section 2.2.1).
   !!
   !! An embryo migrates through a disk of planetesimals only if they are much less massive than it is (Kirsh et al. 2009
   !! put the limit near 150 times). A sub-embryo is often no heavier than the tracers around it, and it does not feel
   !! their gravity in the N-body step, so LIPAD splits the tracers back into the planetesimals they stand for and finds
   !! the sub-embryo's migration from encounters with single planetesimals, integrated as three-body problems.
   !!
   !! Every LIPAD_MIGRATION_DT, and after any tracer is promoted, each sub-embryo is tested, then its migration rate found:
   !!
   !! 1. It migrates only if the cold planetesimals near it (those with rms eccentricity below 5 Hill eccentricities, in
   !!    a band 5 Hill radii wide) weigh at least 3 times as much as it does, and if it is not hemmed in on both sides,
   !!    within 15 Hill radii, by sub-embryos more than a quarter of its mass (the criteria of Minton & Levison 2014).
   !!    A sub-embryo that fails starts its average over.
   !! 2. Each tracer whose orbit comes near the sub-embryo's is split into nclone clones, each with the tracer's semimajor
   !!    axis, eccentricity, and inclination and 1/nclone of its mass, where nclone is the number of its planetesimals but
   !!    at most 200, and at most 200 times the ratio of the tracer's mass to the sub-embryo's. Tracers within 0.1 A Hill
   !!    radii of the sub-embryo's semimajor axis are left out.
   !! 3. For each clone, the rate p of entry into a sphere about the sub-embryo, and a state with which it enters, are
   !!    drawn (lipad_kernel_migr_entry). Over the interval \( \Delta t \) the clone has an encounter with probability
   !!    \( p \Delta t \), and an encounter counts \( \max(p \Delta t, 1) \) times.
   !! 4. Each encounter is integrated from the entry state, with the sub-embryo on a circular orbit, until the clone leaves
   !!    the sphere (or a larger Henon & Petit sphere, for clones near the sub-embryo's orbit), for at most 10 synodic
   !!    periods divided by 2 pi. Encounters that end in an impact on the sub-embryo, in the clone's ejection, or with its
   !!    perihelion inside RMIN do not count.
   !! 5. The sub-embryo's orbital energy changes by minus the sum of the clones' weighted energy changes, which gives the
   !!    change in its semimajor axis over \( \Delta t \).
   !!
   !! The rates of the last LIPAD_MIGRATION_NAVG evaluations are averaged, and the average is applied as a tangential
   !! acceleration \( a_t = \frac{1}{2} n \langle \dot{a} \rangle \) along the sub-embryo's heliocentric velocity in each
   !! statistical half step. The energy and angular momentum it gives the sub-embryo are booked to the ledger entry
   !! "subembryo_migration". The planetesimals are not changed.
   !!
   !! Adapted from LIPAD routines smem_migr, smem_migr_getde, smem_migr_test, smem_migr_getde2, migr_encntr, and
   !! migr_integrate (swift_lipadBC.f), with these differences:
   !!
   !! - The paper describes moving the pair back for 10 synodic periods and integrating for 20, within A Hill radii. The
   !!   source, which is followed here, starts the clone where it enters a sphere of radius A^2 Hill radii (the radius
   !!   smem_migr_getde2 passes to migr_lifetime), integrates until it leaves the sphere, and stops after 10 synodic
   !!   periods divided by 2 pi. The later LIPAD papers (Walsh & Levison 2016, 2019) do not describe the algorithm.
   !! - The encounters are integrated with a Bulirsch-Stoer integrator, checked for the end of the encounter every 1/103
   !!   of the sub-embryo's orbital period (LIPAD's SyMBA step).
   !! - LIPAD ends the run when the backward drift of an encounter starting inside the sphere lasts too long; here the
   !!   encounter does not count.
   !! - The tracers' orbital elements are taken with their own G(M + m), not the sub-embryo's.
   !! - The acceleration is applied in the statistical half steps rather than before every N-body step, and the history of
   !!   rates follows each body rather than its position in a mass-sorted array.
   !! - Deviates come from the counter-based generator, keyed on (sub-embryo, statistical half step, tracer, clone, draw).
   !!
   !! References:
   !!
   !!    Kirsh, D.R., Duncan, M., Brasser, R., Levison, H.F., 2009. Simulations of planet migration driven by planetesimal
   !!       scattering. Icarus 199, 197-209.
   !!
   !!    Minton, D.A., Levison, H.F., 2014. Planetary migration in a planetesimal disk: Why did Uranus and Neptune not
   !!       migrate? Icarus 232, 118-132.
   use swiftest
   implicit none

   integer(I4B), parameter :: STREAM_MIGRATE = 4
      !! Event stream of the random number counter for sub-embryo migration
   integer(I4B), parameter :: NCLONE_MAX = 200
      !! Most clones a tracer is split into (LIPAD's NCLONEMAX)
   real(DP),     parameter :: DAMIN = 0.1_DP
      !! Tracers within DAMIN * A Hill radii of the sub-embryo's semimajor axis are left out (LIPAD's DAMIN)
   real(DP),     parameter :: EHFAC = 5.0_DP
      !! Planetesimals colder than EHFAC Hill eccentricities count as the sub-embryo's neighbors (LIPAD's EHFAC)
   real(DP),     parameter :: MENCF = 3.0_DP
      !! A sub-embryo migrates only if its cold neighbors weigh MENCF times as much as it does (LIPAD's MENCF)
   real(DP),     parameter :: RHFAC = 15.0_DP
      !! Width, in Hill radii, within which other sub-embryos can hem a sub-embryo in (LIPAD's RHFAC)
   real(DP),     parameter :: MPACKF = 4.0_DP
      !! A sub-embryo is hemmed in by sub-embryos heavier than 1/MPACKF of its mass (LIPAD's MPACKF)
   integer(I4B), parameter :: NENTRY_TRY = 4
      !! Attempts to find an entry state for a clone
   real(DP),     parameter :: FPER = 103.0_DP
      !! The end of an encounter is checked FPER times per orbital period of the sub-embryo (LIPAD's FPER)
   real(DP),     parameter :: TOTORB = 10.0_DP
      !! An encounter lasts at most TOTORB synodic periods divided by 2 pi (LIPAD's TOTORB)
   integer(I8B), parameter :: DRAW_BITS = 1024_I8B
      !! The last counter word is (tracer id) * DRAW_BITS + draw
   integer(I8B), parameter :: ID_MASK = 4194303_I8B
      !! The tracer id in the last counter word is taken modulo 2**22

contains

   module subroutine lipad_migrate_system(self, param, t, dt)
      !! author: David A. Minton
      !!
      !! Evaluates the migration rates of sub-embryos when they are due (every LIPAD_MIGRATION_DT, and after a promotion),
      !! then applies the tangential acceleration of each sub-embryo over the interval dt.
      implicit none
      ! Arguments
      class(lipad_nbody_system),  target, intent(inout) :: self
         !! LIPAD nbody system object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                   intent(in)    :: t
         !! Simulation time
      real(DP),                   intent(in)    :: dt
         !! Time interval covered by this application of the operator
      ! Internals
      integer(I4B) :: i, npl
      real(DP) :: vmag, dtm
      real(DP), dimension(:,:), allocatable :: dv
      logical, dimension(:), allocatable :: lkicked
      logical :: ldue

      if (dt <= 0.0_DP) return
      if (.not. self%lipad_param%lmigration) return
      if (self%lipad_param%GMEMBRYO <= param%GMTINY) return

      select type(pl => self%pl)
      class is (lipad_pl)
         npl = pl%nbody
         if (npl == 0) return

         ! Evaluate the rates when due. A promotion brings a new sub-embryo, and LIPAD evaluates right away
         dtm = self%lipad_param%migration_dt
         associate(tnext => self%lipad_param%migration_tnext)
            ldue = .false.
            if ((tnext == -huge(1.0_DP)) .or. self%lpromoted) then
               ldue = .true.
               tnext = t + dtm
            else if (t >= tnext - 0.5_DP * param%dt) then
               ldue = .true.
               tnext = tnext + dtm
            end if
            if (ldue) then
               call migration_rates(self, pl, param, t)
               call set_tnext_param(param, tnext)
            end if
         end associate

         allocate(dv(NDIM, npl), lkicked(npl))
         dv(:,:) = 0.0_DP
         lkicked(:) = .false.
         do i = 1, npl
            if (pl%status(i) == INACTIVE) cycle
            if (pl%lipad_class(i) /= LIPAD_CLASS_SUBEMBRYO) cycle
            if (pl%migr_accel(i) == 0.0_DP) cycle
            vmag = norm2(pl%vh(:, i))
            if (vmag <= 0.0_DP) cycle
            dv(:, i) = pl%vh(:, i) * (dt * pl%migr_accel(i) / vmag)
            lkicked(i) = .true.
         end do
         call self%apply_kicks(param, dv, lkicked, "subembryo_migration")
      end select

      return
   end subroutine lipad_migrate_system


   subroutine set_tnext_param(param, tnext)
      !! author: David A. Minton
      !!
      !! Keeps the time of the next evaluation with the LIPAD_* keys, so that it is written to restart files
      implicit none
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters; `LIPAD_MIGRATION_TNEXT` is set in its extra parameter lists
      real(DP),                   intent(in)    :: tnext
         !! Time of the next migration evaluation
      character(STRMAX) :: val
      integer(I4B) :: k

      write(val, '(ES25.17E3)') tnext
      if (.not. allocated(param%ext_param_name)) allocate(param%ext_param_name(0), param%ext_param_value(0))
      do k = 1, size(param%ext_param_name)
         if (trim(adjustl(param%ext_param_name(k))) == "LIPAD_MIGRATION_TNEXT") then
            param%ext_param_value(k) = adjustl(val)
            return
         end if
      end do
      param%ext_param_name = [param%ext_param_name, [character(STRMAX) :: "LIPAD_MIGRATION_TNEXT"]]
      param%ext_param_value = [param%ext_param_value, [character(STRMAX) :: adjustl(val)]]

      return
   end subroutine set_tnext_param


   subroutine migration_rates(self, pl, param, t)
      !! author: David A. Minton
      !!
      !! Tests each sub-embryo for migration (Minton & Levison 2014 criteria) and finds the migration rate of each that
      !! passes from statistical encounters with the planetesimals of the tracers. Adds the rate to the sub-embryo's history
      !! and sets its acceleration to the history's average. Bodies that do not migrate have their history cleared.
      !!
      !! Adapted from LIPAD routines smem_migr_getde and smem_migr_test.
      implicit none
      ! Arguments
      class(lipad_nbody_system),  target, intent(inout) :: self
         !! LIPAD nbody system object
      class(lipad_pl),            intent(inout) :: pl
         !! LIPAD massive body object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                   intent(in)    :: t
         !! Simulation time
      ! Internals
      integer(I4B) :: npl, nsub, ntr, i, j, jj, k, ir, nbad, navg, cnt, slot, nuse
      integer(I4B), dimension(:), allocatable :: isub, itr, ind
      real(DP), dimension(:), allocatable :: po, eh
      logical,  dimension(:), allocatable :: lmig, lin, lout, lmigrate_body
      real(DP) :: GMcb, sden, rhs, menc, lim, dpo, a0, e0, q0, deltaa, dtm, tstop
      integer(I8B) :: step_word

      npl = pl%nbody
      GMcb = self%cb%Gmass
      dtm = self%lipad_param%migration_dt
      navg = self%lipad_param%migration_navg

      nsub = count((pl%status(1:npl) /= INACTIVE) .and. (pl%lipad_class(1:npl) == LIPAD_CLASS_SUBEMBRYO))
      if (nsub == 0) return
      allocate(isub(nsub), po(nsub), eh(nsub), lmig(nsub), lin(nsub), lout(nsub))
      isub(:) = pack([(i, i = 1, npl)], (pl%status(1:npl) /= INACTIVE) .and. &
                                         (pl%lipad_class(1:npl) == LIPAD_CLASS_SUBEMBRYO))

      ! Enough cold planetesimals nearby (Minton & Levison 2014)
      nbad = 0
      do j = 1, nsub
         i = isub(j)
         lmig(j) = .true.
         po(j) = hypot(pl%rh(1, i), pl%rh(2, i))
         eh(j) = (pl%Gmass(i) / (3 * GMcb))**THIRD
         rhs = po(j) * eh(j)
         ir = self%disk%bin_r(po(j))
         if (ir == 0) cycle
         sden = 0.0_DP
         do k = 1, self%disk%nbin_s
            if ((self%disk%n0(ir, k) /= 0.0_DP) .and. (self%disk%e_rms(ir, k) < EHFAC * eh(j))) then
               sden = sden + self%disk%Gmass(ir, k) / self%disk%area(ir)
            end if
         end do
         menc = 5 * rhs * PI * sden * po(j)
         if ((menc / pl%Gmass(i) < MENCF) .or. (menc == 0.0_DP)) then
            lmig(j) = .false.
            nbad = nbad + 1
         end if
      end do

      ! Not hemmed in on both sides by other sub-embryos of comparable mass
      if ((nsub > 2) .and. (nbad < nsub)) then
         call util_sort(po, ind)
         lin(:) = .true.
         lout(:) = .true.
         do jj = 1, nsub
            j = ind(jj)
            if (.not. lmig(j)) cycle
            lim = po(j) * eh(j) * RHFAC
            k = jj - 1
            dpo = 0.0_DP
            do while ((dpo <= lim) .and. (k > 0))
               dpo = abs(po(ind(k)) - po(j))
               if ((MPACKF * pl%Gmass(isub(ind(k))) > pl%Gmass(isub(j))) .and. (dpo <= lim)) lin(j) = .false.
               k = k - 1
            end do
            k = jj + 1
            dpo = 0.0_DP
            do while ((dpo <= lim) .and. (k <= nsub))
               dpo = abs(po(ind(k)) - po(j))
               if ((MPACKF * pl%Gmass(isub(ind(k))) > pl%Gmass(isub(j))) .and. (dpo <= lim)) lout(j) = .false.
               k = k + 1
            end do
         end do
         where ((.not. lin(:)) .and. (.not. lout(:))) lmig(:) = .false.
      end if

      ! The history of every body that does not migrate now is cleared
      allocate(lmigrate_body(npl))
      lmigrate_body(:) = .false.
      do j = 1, nsub
         if (lmig(j)) lmigrate_body(isub(j)) = .true.
      end do
      do i = 1, npl
         if (lmigrate_body(i)) cycle
         pl%migr_count(i) = 0
         pl%migr_accel(i) = 0.0_DP
      end do
      if (.not. any(lmig(:))) return

      ! The tracers, with their elements as of the last field build
      ntr = count((pl%status(1:npl) /= INACTIVE) .and. ((pl%lipad_class(1:npl) == LIPAD_CLASS_TRACER) .or. &
                                                        (pl%lipad_class(1:npl) == LIPAD_CLASS_DUST)))
      allocate(itr(ntr))
      itr(:) = pack([(i, i = 1, npl)], (pl%status(1:npl) /= INACTIVE) .and. &
                    ((pl%lipad_class(1:npl) == LIPAD_CLASS_TRACER) .or. (pl%lipad_class(1:npl) == LIPAD_CLASS_DUST)))

      step_word = self%rng_counter(param, t)
      tstop = sqrt(GMcb) * dtm
      do j = 1, nsub
         if (.not. lmig(j)) cycle
         i = isub(j)
         call swiftest_orbel_xv2aeq(GMcb + pl%Gmass(i), pl%rh(1, i), pl%rh(2, i), pl%rh(3, i), &
                                    pl%vh(1, i), pl%vh(2, i), pl%vh(3, i), a0, e0, q0)
         if (a0 <= 0.0_DP) then
            deltaa = 0.0_DP
         else
            deltaa = semimajor_axis_change(self, pl, param, i, a0, itr, tstop, step_word)
         end if

         ! Add the rate to the history and average it (LIPAD's ide, lde1st, and nde)
         cnt = pl%migr_count(i) + 1
         if (cnt > 2 * navg) cnt = cnt - navg
         slot = mod(cnt - 1, navg) + 1
         pl%migr_dadt(slot, i) = deltaa / dtm
         pl%migr_count(i) = cnt
         nuse = min(cnt, navg)
         if (a0 > 0.0_DP) then
            pl%migr_accel(i) = 0.5_DP * sqrt(GMcb / a0**3) * sum(pl%migr_dadt(1:nuse, i)) / nuse
         else
            pl%migr_accel(i) = 0.0_DP
         end if
      end do

      return
   end subroutine migration_rates


   function semimajor_axis_change(self, pl, param, i, a0, itr, tstop, step_word) result(deltaa)
      !! author: David A. Minton
      !!
      !! Change in the semimajor axis of sub-embryo i over one migration interval, from statistical encounters with the
      !! planetesimals of the tracers itr. Computed in units with G times the central body's mass equal to one; tstop is
      !! the migration interval in those units. Parallel over clones; the sum is serial, so the result does not depend on
      !! the number of threads.
      !!
      !! Adapted from LIPAD routine smem_migr_getde2.
      implicit none
      ! Arguments
      class(lipad_nbody_system),  target, intent(in) :: self
         !! LIPAD nbody system object
      class(lipad_pl),            intent(in) :: pl
         !! LIPAD massive body object
      class(swiftest_parameters), intent(in) :: param
         !! Current run configuration parameters
      integer(I4B),               intent(in) :: i
         !! Index of the sub-embryo
      real(DP),                   intent(in) :: a0
         !! Semimajor axis of the sub-embryo
      integer(I4B), dimension(:), intent(in) :: itr
         !! Indices of the tracers
      real(DP),                   intent(in) :: tstop
         !! Migration interval, in units with G times the central body's mass equal to one
      integer(I8B),               intent(in) :: step_word
         !! Counter word naming the statistical half step
      ! Result
      real(DP)                               :: deltaa
         !! Change in the semimajor axis
      ! Internals
      integer(I4B) :: ntr, it, jt, nc, c, ic, itry, idraw, m
      integer(I4B), dimension(:), allocatable :: ctr_tr, ctr_clone, ctr_n, nclone_tr
      real(DP), dimension(:), allocatable :: dE
      real(DP) :: GMcb, mpl, rpl, hill_a, ruse, ratio, msmall, mtr, rmin, desum
      real(DP) :: prob, mc, anew, enew, e_old, wt
      real(DP), dimension(NDIM) :: x, v
      real(DP), dimension(LIPAD_MIGR_NDEV) :: u
      integer(I8B) :: id_word
      logical :: lok

      deltaa = 0.0_DP
      GMcb = self%cb%Gmass
      mpl = pl%Gmass(i) / GMcb
      rpl = pl%radius(i)
      rmin = param%rmin
      associate(A => self%lipad_param%migration_nhill)
         hill_a = A * a0 * (mpl / 3)**THIRD
         ruse = A * hill_a

         ! Split the tracers that can meet the sub-embryo into clones
         ntr = size(itr)
         allocate(nclone_tr(ntr))
         nclone_tr(:) = 0
         do it = 1, ntr
            jt = itr(it)
            if ((pl%a(jt) <= 0.0_DP) .or. (pl%e(jt) >= 1.0_DP)) cycle
            if (abs(pl%a(jt) - a0) <= DAMIN * hill_a) cycle
            if (.not. lipad_kernel_migr_overlap(a0, mpl, A, pl%a(jt), pl%e(jt))) cycle
            mtr = pl%Gmass(jt) / GMcb
            msmall = param%GU * (pl%mass_ps(jt) - pl%mass_ps_comp(jt)) / GMcb
            if (msmall <= 0.0_DP) cycle
            ratio = min(mtr / msmall, real(NCLONE_MAX, DP), mtr * NCLONE_MAX / mpl)
            nclone_tr(it) = int(ratio, kind=I4B)
         end do
         nc = sum(nclone_tr(:))
         if (nc == 0) return
         allocate(ctr_tr(nc), ctr_clone(nc), ctr_n(nc))
         ic = 0
         do it = 1, ntr
            do c = 1, nclone_tr(it)
               ic = ic + 1
               ctr_tr(ic) = itr(it)
               ctr_clone(ic) = c
               ctr_n(ic) = nclone_tr(it)
            end do
         end do

         id_word = iand(int(pl%id(i), kind=I8B), 4294967295_I8B)
         allocate(dE(nc))

         !$omp parallel do default(shared) schedule(dynamic) &
         !$omp private(ic, jt, mc, itry, idraw, m, u, prob, x, v, e_old, anew, enew, lok, wt)
         do ic = 1, nc
            dE(ic) = 0.0_DP
            jt = ctr_tr(ic)
            mc = pl%Gmass(jt) / GMcb / ctr_n(ic)
            idraw = 0
            prob = 0.0_DP
            do itry = 1, NENTRY_TRY
               do m = 1, LIPAD_MIGR_NDEV
                  u(m) = uniform(ic, idraw)
               end do
               call lipad_kernel_migr_entry(pl%a(jt), pl%e(jt), pl%inc(jt), a0, ruse, u, prob, x, v)
               if (prob /= 0.0_DP) exit
            end do
            if (prob <= 0.0_DP) cycle
            if (prob * tstop <= uniform(ic, idraw)) cycle

            e_old = -mc / (2 * pl%a(jt))
            call migr_encounter(a0, mpl, rpl, A, pl%a(jt), mc, x, v, lok, anew, enew)
            if (.not. lok) cycle
            if ((rmin > 0.0_DP) .and. (anew * (1.0_DP - enew) < rmin)) cycle
            wt = max(prob * tstop, 1.0_DP)
            dE(ic) = wt * (-mc / (2 * anew) - e_old)
         end do
         !$omp end parallel do

         desum = 0.0_DP
         do ic = 1, nc
            desum = desum + dE(ic)
         end do
         deltaa = 1.0_DP / (1.0_DP / a0 + 2 * desum / mpl) - a0
      end associate

      return

   contains

      function uniform(ic, idraw) result(uval)
         !! author: David A. Minton
         !!
         !! The next uniform deviate of clone ic
         implicit none
         integer(I4B), intent(in)    :: ic
            !! Clone index
         integer(I4B), intent(inout) :: idraw
            !! Draw counter of the clone; incremented on return
         real(DP)                    :: uval
            !! Uniform deviate in the open interval $(0, 1)$
         integer(I8B), dimension(4) :: ctr, bits

         ctr = [id_word, step_word, int(STREAM_MIGRATE, I8B) * 65536_I8B + int(ctr_clone(ic), I8B), &
                iand(int(pl%id(ctr_tr(ic)), I8B), ID_MASK) * DRAW_BITS + int(idraw, I8B)]
         bits = lipad_kernel_philox4x32(ctr, self%lipad_param%rng_key)
         uval = lipad_kernel_uniform53(bits(1), bits(2))
         idraw = idraw + 1

         return
      end function uniform

   end function semimajor_axis_change


   subroutine migr_encounter(apl, mpl, rpl, nhill, a, mtp, xtp, vtp, lok, anew, enew)
      !! author: David A. Minton
      !!
      !! Integrates the encounter of a planetesimal with a sub-embryo on a circular orbit of radius apl, at (apl, 0, 0), in
      !! units with G times the central body's mass equal to one. The planetesimal starts at xtp with velocity vtp, on the
      !! encounter sphere. If it starts well inside the sphere of the encounter's end, both bodies are first moved back
      !! along their Kepler orbits until it is outside. The encounter is integrated until the planetesimal moves out
      !! through that sphere, which is enlarged to the Henon & Petit radius of the planetesimal's new orbit when that is
      !! larger, for at most 10 synodic periods divided by 2 pi.
      !!
      !! Adapted from LIPAD routines migr_encntr and migr_integrate.
      implicit none
      ! Arguments
      real(DP),                  intent(in)  :: apl, mpl, rpl
         !! Orbital radius, mass (in units of the central body's), and radius of the sub-embryo
      real(DP),                  intent(in)  :: nhill
         !! Encounter radius in Hill radii (LIPAD's ArnldK)
      real(DP),                  intent(in)  :: a
         !! Semimajor axis of the planetesimal before the encounter
      real(DP),                  intent(in)  :: mtp
         !! Mass of the planetesimal in units of the central body's
      real(DP), dimension(NDIM), intent(in)  :: xtp, vtp
         !! Heliocentric position and velocity of the planetesimal on entry
      logical,                   intent(out) :: lok
         !! .false. if the planetesimal hit the sub-embryo, was ejected, or the encounter did not end
      real(DP),                  intent(out) :: anew, enew
         !! Semimajor axis and eccentricity of the planetesimal after the encounter
      ! Internals
      real(DP), dimension(NDIM) :: x0, w0, x1, w1
      real(DP) :: vc, ruse, rhp, tsyn, h, tstop, ruse2, rrel2, vdotr, t, dtb, at, et, qt, hguess
      integer(I4B) :: iflag0, iflag1
      logical :: lbad

      lok = .false.
      anew = 0.0_DP
      enew = 0.0_DP
      vc = sqrt(1.0_DP / apl)
      ruse = nhill * apl * (mpl / 3)**THIRD
      rhp = lipad_kernel_migr_hp_radius(apl, mpl, a)
      if (rhp > ruse) ruse = rhp
      if (a == apl) return
      tsyn = 1.0_DP / abs(apl**(-1.5_DP) - a**(-1.5_DP))
      h = TWOPI * apl**1.5_DP / FPER
      tstop = TOTORB * tsyn

      x0(:) = [apl, 0.0_DP, 0.0_DP]
      w0(:) = [0.0_DP, vc, 0.0_DP]
      x1(:) = xtp(:)
      w1(:) = vtp(:)
      ruse2 = ruse**2
      rrel2 = sum((x1(:) - x0(:))**2)

      ! Too close: move both back along their Kepler orbits until the planetesimal is outside the sphere
      if (rrel2 < 0.99_DP * ruse2) then
         dtb = 3 * h
         t = 0.0_DP
         do while (t < tstop)
            call swiftest_drift_one(1.0_DP, x0(1), x0(2), x0(3), w0(1), w0(2), w0(3), -dtb, iflag0)
            call swiftest_drift_one(1.0_DP, x1(1), x1(2), x1(3), w1(1), w1(2), w1(3), -dtb, iflag1)
            if ((iflag0 /= 0) .or. (iflag1 /= 0)) return
            t = t + dtb
            if (sum((x1(:) - x0(:))**2) >= ruse2) exit
         end do
         if (t >= tstop) return
      end if
      ruse2 = sum((x1(:) - x0(:))**2)

      ! Forward, checking for the end of the encounter every h
      t = 0.0_DP
      hguess = 0.0_DP
      do while (t < tstop)
         call lipad_kernel_integrate_three_body(1.0_DP, mpl, mtp, rpl, x0, w0, x1, w1, h, lbad, hguess=hguess)
         if (lbad) return
         t = t + h
         rrel2 = sum((x1(:) - x0(:))**2)
         vdotr = dot_product(x1(:) - x0(:), w1(:) - w0(:))
         if ((rrel2 > ruse2) .and. (vdotr > 0.0_DP)) then
            call swiftest_orbel_xv2aeq(1.0_DP, x1(1), x1(2), x1(3), w1(1), w1(2), w1(3), at, et, qt)
            if (at <= 0.0_DP) exit
            rhp = lipad_kernel_migr_hp_radius(apl, mpl, at)
            if (rhp**2 > ruse2) then
               ruse2 = 1.1_DP * rhp**2
               if (at == apl) return
               tsyn = 1.0_DP / abs(apl**(-1.5_DP) - at**(-1.5_DP))
               tstop = TOTORB * tsyn
            else
               exit
            end if
         end if
      end do
      if (t >= tstop) return

      call swiftest_orbel_xv2aeq(1.0_DP, x1(1), x1(2), x1(3), w1(1), w1(2), w1(3), anew, enew, qt)
      if ((anew <= 0.0_DP) .or. (enew >= 1.0_DP)) return
      lok = .true.

      return
   end subroutine migr_encounter

end submodule s_lipad_migrate
