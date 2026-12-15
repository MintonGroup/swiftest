! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(lipad) s_lipad_collide
   !! author: David A. Minton
   !!
   !! Statistical collisions between tracers.
   !!
   !! Each tracer stands for many planetesimals of one size. In a statistical step of length dt, a planetesimal of radius
   !! \( s_t \) suffers \( p = n \sigma w \, dt \) collisions with the planetesimals of each size bin, where n is their
   !! number density at the tracer's position, \( \sigma \) the gravitationally focused cross-section, and w the encounter
   !! speed (the particle-in-a-box approximation, Levison, Duncan & Thommes 2012, Section 2.1.1). Since all the
   !! planetesimals of a tracer are alike, p is also the fraction of them that collide, and it is applied to the tracer as a
   !! whole: a collision happens with probability p (or round(p) collisions happen when p > 1).
   !!
   !! A colliding tracer meets a planetesimal of another tracer that crosses the same cell of the disk field. In the limit
   !! of a vanishing coefficient of restitution, which LIPAD assumes, the target's velocity becomes the mass-weighted mean
   !! of its own and the impactor's (Section 2.1.2). This damps the random velocities of the tracers. To avoid counting a
   !! collision twice, a tracer only collides with planetesimals no larger than its own; the larger body's damping is
   !! counted when it is the target.
   !!
   !! Since only the target's velocity changes, each collision changes the angular momentum of the system. As LIPAD does
   !! (routine lz_fix), the change in its z component is taken back from the tracers that share the target's annulus and
   !! nearby size bins, in proportion to their mass there, so that the operator conserves \( L_z \) exactly. The kinetic
   !! energy dissipated is booked to the ledger entry "collisional_damping".
   !!
   !! Adapted from LIPAD routines col_disk, col_ran_vel_r, and lz_fix (Levison, Duncan & Thommes 2012; swift_lipadBC.f),
   !! with these differences:
   !!
   !! - LIPAD draws the impactor's velocity from a history of tracer states recorded as they crossed each cell, taking the
   !!   one closest in longitude to the target. Here the impactor is a tracer crossing the cell now, and its velocity is
   !!   that of its Keplerian orbit at the target's longitude, so eccentric rings are supported without a history. The
   !!   velocity is then moved to the target's distance from the Sun, as LIPAD does, by the Keplerian scaling
   !!   \( v \propto r^{-1/2} \), and the vertical speed follows from the impactor's maximum height.
   !! - LIPAD draws the impactor's size and its velocity from two separate history entries. Here both come from one tracer,
   !!   chosen with probability proportional to its number of planetesimals in the cell times \( (s_t + s_i)^2 \).
   !! - Deviates come from a counter-based generator keyed on (body, statistical half step, size bin, collision), so that
   !!   results do not depend on the number of threads.
   !!
   !! Populations that are both isolated (lipad_disk_find_isolation) do not collide, as in LIPAD.
   !!
   !! Growth and fragmentation (Section 2.1.2): with LIPAD_FRAGMENTATION on, each collision also changes the size of the
   !! target's planetesimals (lipad_collide_size_evol). The ratio of the specific impact energy to the catastrophic
   !! disruption threshold \( Q^*_D \) gives the mass of the largest remnant and the size distribution of the fragments
   !! (Morbidelli et al. 2009). With probability equal to the largest remnant's share of the colliding mass, the target's
   !! planetesimals become largest remnants; otherwise they become fragments drawn from the fragment distribution. The
   !! tracer's own mass never changes, only the number of planetesimals it stands for. Planetesimals that grow to the
   !! tracer's whole mass stop there (the tracer then stands for a single body), and those that shrink below the smallest
   !! fragment radius become dust. As in LIPAD:
   !!
   !! - once a target's planetesimals drop into a smaller size bin than they started the step in, its collisions with the
   !!   remaining bins are skipped;
   !! - when a target would suffer more than NCOL_MAX collisions with a size bin and they are gentle (Q < 0.01 Q*_D, LIPAD's
   !!   lperf), it accretes all the impactors at once, and its horizontal velocity takes the mass-weighted mean of its own
   !!   and the circular velocity;
   !! - collisions with the unresolved tail of fragments below the smallest size bin are included if LIPAD_FRAG_TAIL is on
   !!   (routine size_evol_tail): a tail of differential power-law index -3.5, extrapolated from the smallest size bin, of
   !!   impactors just able to crater the target (Q = Q*_D / 2 in the strength regime).
   !!
   !! Collisional damping and growth are switched on separately: without damping, collisions change sizes but not
   !! velocities, as in the tests of Levison et al. (2012, Section 3.2).
   !!
   !! Tracers whose planetesimals reach the tracer's mass are promoted to sub-embryos at the start of the next statistical
   !! step (lipad_util_promote_system).
   !!
   !! Short stopping times (LIPAD_SHORT_TSTOP): the planetesimals of a size bin whose mean Stokes number is at most
   !! LIPAD_TAUS_CUT move with the gas (lipad_disk_coupled). The encounter speed with them is the target's speed relative to
   !! their mean flow, combined with their velocity dispersion about it, and the impactors of a bulk accretion bring the
   !! drift velocity of their size in the gas (lipad_gas_flow), as in LIPAD's col_disk.
   !!
   !! Small planetesimals (LIPAD_RADIUS_COLLIDE_MIN; LIPAD's rcmin): a target whose planetesimals are smaller than this 
   !! neither damps nor fragments. With LIPAD_FRAGMENTATION and LIPAD_PEBBLE_GROWTH on, it grows by sweeping up the
   !! expected number of impactors of each size bin (a Bernoulli draw when that is below one), sticking perfectly, as in 
   !! LIPAD's "simple grow and leave". Dust tracers, whose planetesimals are below LIPAD_RADIUS_FRAG_MIN, take no part.
   !!
   !! Gas-assisted capture by tracers (LIPAD_BONDI with LIPAD_BONDI_RADIUS_MIN): a target whose planetesimals are at least
   !! LIPAD_BONDI_RADIUS_MIN captures the planetesimals of smaller size bins at the Bondi radius
   !! (lipad_collide_bondi_radius_tracer), which then replaces its radius in the focusing, the cross section and the draw
   !! of interlopers. A capture beyond its radius sticks perfectly, and many of them (more than NCOL_MAX) are accreted at
   !! once, as in LIPAD's col_disk.
   !!
   !! Test kernel: with LIPAD_COLLISION_KERNEL = PRODUCT, the physical collisions are replaced by the coagulation kernel
   !! \( A_{ij} = \gamma (m_i/m_0)(m_j/m_0) \) of Wetherill (1990), for which the coagulation equation has an analytic
   !! solution with a runaway (Levison et al. 2012, Section 3.3). See lipad_collide_product_kernel_system.
   !!
   !! References:
   !!
   !!    Morbidelli, A., Bottke, W. F., Nesvorny, D., Levison, H. F., 2009. Asteroids were born big. Icarus 204, 558-573.
   !!
   !!    Wetherill, G. W., 1990. Comparison of analytical and physical modeling of planetesimal accumulation. Icarus 88,
   !!    336-354.
   use swiftest
   implicit none

   integer(I4B), parameter :: STREAM_COLLIDE = 1
      !! Event stream of the random number counter for collisions
   integer(I4B), parameter :: NCOL_MAX = 1000
      !! Largest number of collisions applied to one tracer with one size bin in one step. After a few tens of collisions
      !! with equal-mass impactors the velocity has forgotten its initial value, so more add nothing
   real(DP), parameter :: QRATIO_BULK = 0.01_DP
      !! Q / Q*_D below which more than NCOL_MAX collisions are applied as one accretion of all the impactors (LIPAD's lperf)
   real(DP), parameter :: TAIL_SLOPE = 2.5_DP
      !! Cumulative power-law index of the unresolved fragment tail, N(>s) ~ s**(-TAIL_SLOPE) (LIPAD's QSLOPE)
   integer(I8B), parameter :: DRAW_STRIDE = 1048576_I8B
      !! Offset of the counter's last word between the deviates drawn for one collision
   integer(I4B), parameter :: STREAM_PRODUCT = 3
      !! Event stream of the random number counter for the product test kernel
   integer(I4B), parameter :: NBIN_PRODUCT = 64
      !! Number of logarithmic mass bins the product kernel sorts the tracers into
   real(DP), parameter :: DLNM_SUB = 0.02_DP
      !! Largest expected fractional growth of a planetesimal, by accreting smaller ones, in one substep of the product
      !! kernel
   real(DP), parameter :: PMERGE_SUB = 0.1_DP
      !! Largest probability of a planetesimal meeting one of its own or a larger mass bin in one substep of the product
      !! kernel
   integer(I8B), parameter :: SUB_STRIDE = 1024_I8B
      !! Offset of the counter's last word between substeps of the product kernel (more than NCOL_MAX)
   integer(I4B), parameter :: IDELR = 1
      !! The angular momentum an operator changes in a disk cell is taken from the tracers within IDELR size bins of the
      !! cell's (LIPAD's IDELR)

contains

   module subroutine lipad_collide_damping_system(self, param, t, dt)
      !! author: David A. Minton
      !!
      !! Statistical collisions of tracers with smaller planetesimals over the interval dt, which damp their random
      !! velocities (if LIPAD_COLLISIONAL_DAMPING is on) and change the size of their planetesimals (if LIPAD_FRAGMENTATION
      !! is on). The disk field must reflect the current state of the tracers.
      !!
      !! The collisions of each tracer are found against a snapshot of the state (gather phase, parallel over tracers), then
      !! the angular momentum is restored and all velocity and size changes applied together (serial), so the result does
      !! not depend on the order of the tracers or the number of threads.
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
      integer(I8B) :: step_word
      integer(I8B), dimension(2) :: key
      real(DP), dimension(:,:), allocatable :: dv
      real(DP), dimension(:),   allocatable :: sini, dlz, mps, mps_comp, frac
      real(DP), dimension(:,:), allocatable :: dmx
      integer(I4B), dimension(:), allocatable :: tcell
      logical, dimension(:), allocatable :: lkicked, lsize, lmx_reset
      real(DP) :: fac
      class(lipad_pl), pointer :: pl

      if (dt <= 0.0_DP) return
      if (.not. (self%lipad_param%lcollisional_damping .or. self%lipad_param%lfragmentation)) return
      if (self%lipad_param%collision_kernel /= LIPAD_KERNEL_PHYSICAL) return

      call lipad_parts(self, pl=pl)
      npl = pl%nbody
      if (npl == 0) return
      if (self%disk%nmember == 0) return

      key = self%lipad_param%rng_key
      step_word = self%rng_counter(param, t)
      allocate(dv(NDIM, npl), sini(npl), tcell(npl), lkicked(npl), mps(npl), mps_comp(npl), lsize(npl), frac(npl), &
               dmx(self%disk%nbin_s, npl), lmx_reset(npl))
      fac = 0.0_DP
      if (self%lipad_param%lshort_tstop) fac = self%lipad_param%gas_factor(t)

      ! Sine of the inclination of each tracer, which limits how far from the midplane it can be met
      do concurrent(i = 1:npl)
         sini(i) = lipad_collide_sine_inclination(pl%rh(:, i), pl%vh(:, i))
      end do

      !$omp parallel do default(shared) schedule(dynamic) private(i)
      do i = 1, npl
         call collide_one(self, pl, param, i, dt, fac, key, step_word, sini, dv(:, i), tcell(i), lkicked(i), mps(i), &
                          mps_comp(i), lsize(i), frac(i), dmx(:, i), lmx_reset(i))
      end do
      !$omp end parallel do

      ! New planetesimal sizes. The tracers' masses do not change, so neither does the energy, but the disk field must be
      ! rebuilt before it is used again
      if (any(lsize(1:npl))) then
         do i = 1, npl
            if (.not. lsize(i)) cycle
            ! The compensation carries the small changes of many collisions within the step; it is folded into the
            ! mass at the end of the step so that the state is exactly what an output frame or a restart holds
            pl%mass_ps(i) = mps(i) - mps_comp(i)
            pl%mass_ps_comp(i) = 0.0_DP
            if (self%lipad_param%lmass_transfer) then
               pl%mxfer_frac(i) = frac(i)
               if (lmx_reset(i)) then
                  pl%mxfer_dm(:, i) = 0.0_DP
               else
                  pl%mxfer_dm(:, i) = pl%mxfer_dm(:, i) + dmx(:, i)
               end if
            end if
         end do
         ! The radii are computed in lipad_util, built without value-changing optimizations, as they are when a run is
         ! restarted, so that a restarted run continues exactly
         call pl%set_radius_ps()
         self%lfield_current = .false.
      end if

      if (.not. any(lkicked(1:npl))) return

      ! The change in the z component of angular momentum, by the disk cell of the target (serial, so that the sums do
      ! not depend on the number of threads)
      allocate(dlz(self%disk%nbin_r * self%disk%nbin_s))
      dlz(:) = 0.0_DP
      do i = 1, npl
         if (.not. lkicked(i)) cycle
         if (tcell(i) == 0) cycle
         dlz(tcell(i)) = dlz(tcell(i)) + pl%mass(i) * (pl%rh(1, i) * dv(2, i) - pl%rh(2, i) * dv(1, i))
      end do
      call lipad_collide_restore_lz(self%disk, pl, dlz, dv, lkicked)
      call self%apply_kicks(param, dv, lkicked, "collisional_damping")

      return
   end subroutine lipad_collide_damping_system


   module subroutine lipad_collide_product_kernel_system(self, param, t, dt)
      !! author: David A. Minton
      !!
      !! Growth of the tracers' planetesimals by perfect merging under the test kernel of Wetherill (1990), in which a body
      !! of mass \( m_i \) and one of mass \( m_j \) collide at the rate \( A_{ij} = \gamma (m_i/m_0)(m_j/m_0) \) whatever
      !! their positions and velocities. Used for the runaway growth test of Levison et al. (2012, Section 3.3) in place of
      !! the physical collisions (LIPAD_COLLISION_KERNEL = PRODUCT).
      !!
      !! A planetesimal of mass \( m_t \) collides with those of tracer j, which stands for \( M_j / m_j \) of them, at the
      !! rate \( \gamma (m_t/m_0)(M_j/m_0) \): the impactor's tracer is chosen in proportion to its mass \( M_j \), and the
      !! impactor is one of its planetesimals (a tracer's own planetesimals collide with each other, the target excepted).
      !! Each tracer's planetesimals evolve as one, a representative of the mass in them, so they meet the planetesimals of
      !! every size: a mass element in a small planetesimal swept up by a larger one moves to the larger size. (The
      !! physical collisions meet only planetesimals no larger than the target's, as in LIPAD, which under this kernel
      !! would miss most of the growth of the small planetesimals.) The tracers are sorted into logarithmic mass bins; a
      !! target suffers floor(p) collisions with a bin, plus one with probability p - floor(p), where p is the
      !! expected number, or, when p exceeds NCOL_MAX, accretes the expected mass p times the mass-weighted mean
      !! planetesimal mass of the bin.
      !!
      !! With this kernel the planetesimals grow at a fractional rate near \( \gamma \sum_j M_j m_j / m_0^2 \), which
      !! diverges as the runaway forms. The interval is therefore split into substeps short enough that planetesimals grow
      !! by a fraction DLNM_SUB by accreting smaller ones, and meet one of their own bin with probability PMERGE_SUB, in each
      !! (LIPAD used a variable time step for this test). The largest bin, the runaway, sets no limit, since its rates grow
      !! without bound as it nears the tracer's mass. Positions and velocities are not used or changed, and the tracers'
      !! masses do not change, so neither does the energy.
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
      integer(I4B) :: i, n, k, nt, npl, isub
      integer(I8B) :: step_word
      integer(I8B), dimension(2) :: key
      integer(I4B), dimension(:), allocatable :: itr, kbin, bin_start, order, pos, fill
      integer(I8B), dimension(:), allocatable :: id_word
      real(DP), dimension(:), allocatable :: mps, comp, mcum, mbin, wbin, mmax, gain
      real(DP) :: m0, gam, h, tdone, wsum, mlo, mhi, dlnm_inv, rate, mabove
      integer(I4B) :: ktop
      logical :: llast
      class(lipad_pl), pointer :: pl

      if (dt <= 0.0_DP) return
      if (self%lipad_param%collision_kernel /= LIPAD_KERNEL_PRODUCT) return

      call lipad_parts(self, pl=pl)
      npl = pl%nbody
      if (npl == 0) return
      itr = pack([(i, i = 1, npl)], (pl%status(1:npl) /= INACTIVE) .and. (pl%lipad_class(1:npl) == LIPAD_CLASS_TRACER) &
                                    .and. (pl%mass_ps(1:npl) > 0.0_DP))
      nt = size(itr)
      if (nt == 0) return

      m0 = self%lipad_param%kernel_mass0
      gam = self%lipad_param%kernel_gamma
      key = self%lipad_param%rng_key
      step_word = self%rng_counter(param, t)
      allocate(mps(nt), comp(nt), gain(nt), kbin(nt), order(nt), pos(nt), mcum(nt), bin_start(NBIN_PRODUCT + 1), &
               fill(NBIN_PRODUCT), mbin(NBIN_PRODUCT), wbin(NBIN_PRODUCT), mmax(NBIN_PRODUCT))
      mps(:) = pl%mass_ps(itr(:))
      comp(:) = pl%mass_ps_comp(itr(:))
      id_word = iand(int(pl%id(itr(:)), kind=I8B), 4294967295_I8B)

      tdone = 0.0_DP
      isub = 0
      llast = .false.
      do while (.not. llast)
         ! Sort the tracers into logarithmic bins of planetesimal mass (a counting sort, which keeps the order of the
         ! tracers within a bin)
         mlo = minval(mps(:) - comp(:))
         mhi = maxval(mps(:) - comp(:))
         dlnm_inv = 0.0_DP
         if (mhi > mlo) dlnm_inv = NBIN_PRODUCT / (log(mhi / mlo) * (1.0_DP + 1.0e-12_DP))
         bin_start(:) = 0
         do n = 1, nt
            kbin(n) = min(NBIN_PRODUCT, 1 + int(log((mps(n) - comp(n)) / mlo) * dlnm_inv))
            bin_start(kbin(n) + 1) = bin_start(kbin(n) + 1) + 1
         end do
         bin_start(1) = 1
         do k = 1, NBIN_PRODUCT
            bin_start(k + 1) = bin_start(k + 1) + bin_start(k)
         end do
         fill(:) = bin_start(1:NBIN_PRODUCT)
         mbin(:) = 0.0_DP
         wbin(:) = 0.0_DP
         mmax(:) = 0.0_DP
         do n = 1, nt
            k = kbin(n)
            mmax(k) = max(mmax(k), mps(n) - comp(n))
            order(fill(k)) = n
            pos(n) = fill(k)
            mbin(k) = mbin(k) + pl%mass(itr(n))
            mcum(fill(k)) = mbin(k)
            wbin(k) = wbin(k) + pl%mass(itr(n)) * (mps(n) - comp(n))
            fill(k) = fill(k) + 1
         end do

         ! The substep: planetesimals grow by about DLNM_SUB by accreting smaller ones, and meet one of their own or a
         ! larger bin with probability PMERGE_SUB, except in the largest occupied bin
         ktop = 0
         do k = NBIN_PRODUCT, 1, -1
            if (bin_start(k + 1) > bin_start(k)) then
               ktop = k
               exit
            end if
         end do
         rate = 0.0_DP
         wsum = 0.0_DP
         mabove = sum(mbin(:))
         do k = 1, ktop
            if (bin_start(k + 1) == bin_start(k)) cycle
            rate = max(rate, gam * wsum / (DLNM_SUB * m0**2))
            if (k < ktop) rate = max(rate, gam * (mmax(k) / m0) * (mabove / m0) / PMERGE_SUB)
            wsum = wsum + wbin(k)
            mabove = mabove - mbin(k)
         end do
         h = dt - tdone
         if (rate * h > 1.0_DP) h = 1.0_DP / rate
         if (tdone + h >= dt * (1.0_DP - 1.0e-12_DP)) then
            h = dt - tdone
            llast = .true.
         end if
         if (isub * SUB_STRIDE >= 4294967296_I8B) then
            write(*,*) "LIPAD: the product kernel needs more substeps in one statistical step than the random number" &
                       // " counter allows; shorten the time step"
            call base_util_exit(FAILURE, param%display_unit)
         end if

         ! The collisions of every tracer against the state at the start of the substep
         !$omp parallel do default(shared) schedule(dynamic) private(n)
         do n = 1, nt
            gain(n) = grow_one(n)
         end do
         !$omp end parallel do
         do n = 1, nt
            if (gain(n) <= 0.0_DP) cycle
            call lipad_util_kahan_add(mps(n), comp(n), gain(n))
            ! A planetesimal that has grown to the tracer's whole mass stays there; the tracer is promoted
            if (mps(n) - comp(n) >= pl%mass(itr(n))) then
               mps(n) = pl%mass(itr(n))
               comp(n) = 0.0_DP
            end if
         end do

         tdone = tdone + h
         isub = isub + 1
      end do

      ! The compensation is folded into the mass at the end of the step, as in the physical collisions
      do n = 1, nt
         pl%mass_ps(itr(n)) = mps(n) - comp(n)
         pl%mass_ps_comp(itr(n)) = 0.0_DP
      end do
      call pl%set_radius_ps()
      self%lfield_current = .false.

      return

   contains

      function grow_one(n) result(dm)
         !! author: David A. Minton
         !!
         !! Mass accreted in one substep by the planetesimals of tracer n
         implicit none
         integer(I4B), intent(in) :: n
            !! Position of the target tracer in the list `itr` of active tracers
         real(DP)                 :: dm
            !! Mass accreted by one of the target's planetesimals in this substep
         integer(I4B) :: k, c, ncol, lo, hi, mid
         integer(I8B), dimension(4) :: bits
         real(DP) :: m_t, mk, wk, p, target, w

         dm = 0.0_DP
         m_t = mps(n) - comp(n)
         do k = 1, NBIN_PRODUCT
            if (bin_start(k + 1) == bin_start(k)) cycle
            mk = mbin(k)
            wk = wbin(k)
            ! The target is not its own impactor
            if (kbin(n) == k) then
               mk = mk - m_t
               wk = wk - m_t**2
            end if
            if (mk <= 0.0_DP) cycle
            p = gam * (m_t / m0) * (mk / m0) * h
            if (p > NCOL_MAX) then
               dm = dm + p * wk / mk
               cycle
            end if
            ncol = int(p)
            bits = lipad_kernel_philox4x32(counter(id_word(n), k, 0), key)
            if (lipad_kernel_uniform53(bits(1), bits(2)) < p - ncol) ncol = ncol + 1
            do c = 1, ncol
               ! The impactor's tracer, chosen in proportion to its mass (less the target's planetesimal if it is the
               ! target's own) by bisection of the running sum of mass over the bin, w
               bits = lipad_kernel_philox4x32(counter(id_word(n), k, c), key)
               target = lipad_kernel_uniform53(bits(1), bits(2)) * mk
               lo = bin_start(k)
               hi = bin_start(k + 1) - 1
               do while (lo < hi)
                  mid = (lo + hi) / 2
                  w = mcum(mid)
                  if ((kbin(n) == k) .and. (mid >= pos(n))) w = w - m_t
                  if (w < target) then
                     lo = mid + 1
                  else
                     hi = mid
                  end if
               end do
               dm = dm + (mps(order(lo)) - comp(order(lo)))
            end do
         end do

         return
      end function grow_one

      pure function counter(id, k, c) result(ctr)
         !! author: David A. Minton
         !!
         !! Counter of the deviates for collision c of a target with mass bin k in this substep (c = 0 rounds the number of
         !! collisions)
         implicit none
         integer(I8B), intent(in)   :: id
            !! Low 32 bits of the target tracer's id
         integer(I4B), intent(in)   :: k, c
            !! Impactor mass bin and collision number (0 for the draw that rounds the number of collisions)
         integer(I8B), dimension(4) :: ctr
            !! Philox counter for this draw

         ctr = [id, step_word, int(STREAM_PRODUCT, I8B) * 65536_I8B + int(k, I8B), &
                int(c, I8B) + int(isub, I8B) * SUB_STRIDE]

         return
      end function counter

   end subroutine lipad_collide_product_kernel_system


   subroutine collide_one(self, pl, param, i, dt, fac, key, step_word, sini, dv, tcell, lkicked, mps, mps_comp, lsize, &
                          frac, dmx, lmx_reset)
      !! author: David A. Minton
      !!
      !! Finds and applies the collisions of one tracer with the planetesimals of each size bin no larger than its own,
      !! against the snapshot of the state, and returns the change in its velocity and the new mass of its planetesimals.
      !! Reads the state of other tracers but writes nothing shared, so it can run in parallel over tracers.
      implicit none
      ! Arguments
      class(lipad_nbody_system),  target, intent(in)  :: self
         !! LIPAD nbody system object
      class(lipad_pl),            intent(in)  :: pl
         !! LIPAD massive body object
      class(swiftest_parameters), intent(in)  :: param
         !! Current run configuration parameters
      integer(I4B),               intent(in)  :: i
         !! Index of the target tracer
      real(DP),                   intent(in)  :: dt
         !! Time interval
      real(DP),                   intent(in)  :: fac
         !! Gas density relative to its initial value, for the drift velocities of LIPAD_SHORT_TSTOP (0 if it is off)
      integer(I8B), dimension(2), intent(in)  :: key
         !! Key of the random number generator
      integer(I8B),               intent(in)  :: step_word
         !! Counter word naming the statistical half step
      real(DP), dimension(:),     intent(in)  :: sini
         !! Sine of the inclination of each body
      real(DP), dimension(NDIM),  intent(out) :: dv
         !! Change in the target's heliocentric velocity
      integer(I4B),               intent(out) :: tcell
         !! Disk cell of the target, which the angular momentum it loses is taken back from
      logical,                    intent(out) :: lkicked
         !! .true. if the target's velocity changed
      real(DP),                   intent(out) :: mps, mps_comp
         !! New planetesimal mass of the target and its Kahan compensation
      logical,                    intent(out) :: lsize
         !! .true. if the target's planetesimal mass changed
      real(DP),                   intent(out) :: frac
         !! New mass transfer factor of the target (LIPAD's fracm), with LIPAD_MASS_TRANSFER
      real(DP), dimension(:),     intent(out) :: dmx
         !! Mass accreted from each size bin at least two bins below the target's, in units of the tracer's mass, to add
         !! to its mass transfer account (LIPAD's delm)
      logical,                    intent(out) :: lmx_reset
         !! .true. if the target's planetesimals ended the step in a smaller size bin, which closes its mass transfer
         !! account (as in LIPAD)
      ! Internals
      integer(I4B) :: ir, is_t, k, j, ncol, c
      integer(I8B) :: id_word
      integer(I8B), dimension(4) :: bits, bits2
      real(DP) :: GMcb, rcyl, cphi, sphi, z, vc, vr, vp, vz, vrel, vrel0, s_t, Gm_t, m_t, m_i, rho_t, m_tr, m_imp, Gm_imp, &
                  fg, sigma, n, p, u, vrel2, q, rimp, qstar, vflow_phi, vflow_r, tsdum, sgnz
      real(DP), dimension(NDIM) :: v, vimp
      real(DP), dimension(:), allocatable :: prob, wenc, rsl
      logical, dimension(:), allocatable :: latm
      logical :: ldamp, lfrag, ldust, ldone, lbondi_t, lpebble, lbulk

      dv(:) = 0.0_DP
      tcell = 0
      lkicked = .false.
      mps = pl%mass_ps(i)
      mps_comp = pl%mass_ps_comp(i)
      lsize = .false.
      frac = pl%mxfer_frac(i)
      dmx(:) = 0.0_DP
      lmx_reset = .false.
      if (pl%status(i) == INACTIVE) return
      if (pl%lipad_class(i) /= LIPAD_CLASS_TRACER) return

      associate(disk => self%disk, lp => self%lipad_param, r => pl%rh(:, i))
         ldamp = lp%lcollisional_damping
         lfrag = lp%lfragmentation
         rcyl = hypot(r(1), r(2))
         if (rcyl <= 0.0_DP) return
         ir = disk%bin_r(rcyl)
         if (ir == 0) return
         s_t = pl%radius_ps(i)
         if (s_t <= 0.0_DP) return
         is_t = disk%bin_s(s_t)
         tcell = disk%cell(ir, is_t)

         GMcb = self%cb%Gmass
         cphi = r(1) / rcyl
         sphi = r(2) / rcyl
         z = r(3)
         vc = sqrt(GMcb / rcyl)
         v(:) = pl%vh(:, i)
         vr = v(1) * cphi + v(2) * sphi
         vp = v(2) * cphi - v(1) * sphi
         vz = v(3)
         vrel = sqrt(vr**2 + vz**2 + (vp - vc)**2)
         vrel0 = vrel
         m_t = mps - mps_comp
         Gm_t = param%GU * m_t
         rho_t = pl%density(i)
         m_tr = pl%mass(i)
         id_word = iand(int(pl%id(i), kind=I8B), 4294967295_I8B)

         ! The expected number of collisions with each size bin, from the state at the start of the step (as LIPAD does)
         allocate(prob(disk%nbin_s), wenc(disk%nbin_s), rsl(disk%nbin_s), latm(disk%nbin_s))
         prob(:) = 0.0_DP
         wenc(:) = 0.0_DP
         rsl(:) = s_t
         latm(:) = .false.
         lbondi_t = lp%lbondi .and. disk%lflow .and. (lp%radius_bondi_min > 0.0_DP) .and. (s_t >= lp%radius_bondi_min)
         do k = disk%is_used_lo, min(is_t, disk%is_used_hi)
            rsl(k) = s_t
            if (disk%n0(ir, k) <= 0.0_DP) cycle
            ! Isolated populations do not cross orbits, so they do not collide
            if (disk%liso(ir, is_t) .and. disk%liso(ir, k)) cycle
            n = lipad_kernel_number_density(disk%n0(ir, k), z, disk%scale_height(ir, k))
            if (n <= 0.0_DP) cycle
            if (disk%coupled(ir, k)) then
               ! Planetesimals that move with the gas: the target's speed relative to their mean flow, combined with their
               ! velocity dispersion about it (LIPAD's col_disk with ltstop)
               sgnz = sign(1.0_DP, z)
               wenc(k) = sqrt(disk%vdisp(ir, k)**2 + (vr - disk%vr_mean(ir, k))**2 &
                              + (vp - vc * (1.0_DP + disk%eta_mean(ir, k)))**2 + (vz - sgnz * disk%vz_mean(ir, k))**2)
            else
               ! Encounter speed: the target's speed relative to a circular orbit, combined with the velocity dispersion
               ! of the size bin (rms of the radial, azimuthal and vertical epicyclic speeds)
               wenc(k) = sqrt(0.625_DP * (disk%e_rms(ir, k) * vc)**2 + 0.5_DP * (sin(disk%inc_rms(ir, k)) * vc)**2 &
                              + vrel**2)
            end if
            ! Gas-assisted capture of smaller planetesimals by a large one (not within its own size bin)
            if (lbondi_t .and. (k /= is_t)) &
               call lipad_collide_bondi_radius_tracer(disk, ir, k, GMcb, rcyl, vr, vp, vz, z, Gm_t, s_t, wenc(k), rsl(k), &
                                                      latm(k))
            Gm_imp = param%GU * (4 * PI / 3) * lp%density_ps * disk%radius_mean(ir, k)**3
            fg = lipad_kernel_focusing_factor(Gm_t, rsl(k), Gm_imp, disk%radius_mean(ir, k), rcyl, wenc(k), GMcb)
            sigma = lipad_kernel_cross_section_collision(rsl(k), disk%radius_mean(ir, k), disk%radius2_mean(ir, k), fg, &
                                                         disk%scale_height(ir, k))
            prob(k) = lipad_kernel_encounter_probability(n, sigma, wenc(k), dt)

            ! Small planetesimals sweep up their impactors and do nothing else (LIPAD's "simple grow and leave")
            lpebble = (s_t < lp%radius_collide_min)
            if (lpebble) then
               if (prob(k) > 1.0_DP) then
                  p = prob(k)
               else
                  bits = lipad_kernel_philox4x32(counter(k, 0, 0), key)
                  p = merge(1.0_DP, 0.0_DP, lipad_kernel_uniform53(bits(1), bits(2)) < prob(k))
               end if
               if (lfrag .and. lp%lpebble_growth .and. (p > 0.0_DP)) then
                  call lipad_util_kahan_add(mps, mps_comp, p * (Gm_imp / param%GU))
                  if (mps - mps_comp >= m_tr) then
                     mps = m_tr
                     mps_comp = 0.0_DP
                  end if
                  call new_size(k)
               end if
               prob(k) = 0.0_DP
            end if
         end do

         ldone = .false.
         kloop: do k = disk%is_used_lo, min(is_t, disk%is_used_hi)
            if (prob(k) <= 0.0_DP) cycle

            ! Many gas-assisted captures, or many gentle collisions, with one size bin: accrete all the impactors at once
            ! (LIPAD's latm and lperf)
            if (prob(k) > NCOL_MAX) then
               m_imp = (4 * PI / 3) * lp%density_ps * disk%radius_mean(ir, k)**3
               lbulk = latm(k)
               if (lfrag .and. (.not. lbulk)) then
                  qstar = lipad_kernel_qstar_d(s_t, rho_t, lp%qstar_Q0, lp%qstar_B, lp%qstar_alpha, lp%qstar_beta, &
                                               lp%qstar_radius_ref)
                  q = lipad_kernel_specific_impact_energy(m_t, m_imp, wenc(k)**2) / qstar
                  lbulk = (q < QRATIO_BULK)
               end if
               if (lbulk) then
                  m_i = prob(k) * m_imp
                  if (ldamp) then
                     ! The impactors move on circular orbits or, with LIPAD_SHORT_TSTOP, at the drift velocity in the gas
                     ! of planetesimals of their size moving with the mean flow of the cell (LIPAD's bondi_getVTs_1)
                     vflow_phi = vc
                     vflow_r = 0.0_DP
                     if (lp%lshort_tstop .and. disk%lflow) &
                        call lipad_gas_flow(lp, GMcb, fac, [rcyl, 0.0_DP, 0.0_DP], &
                                            [disk%vr_mean(ir, k), vc * (1.0_DP + disk%eta_mean(ir, k)), 0.0_DP], &
                                            disk%radius_mean(ir, k), lp%density_ps, tsdum, vflow_phi, vflow_r)
                     vr = v(1) * cphi + v(2) * sphi
                     vp = v(2) * cphi - v(1) * sphi
                     vr = (m_t * vr + m_i * vflow_r) / (m_t + m_i)
                     vp = (m_t * vp + m_i * vflow_phi) / (m_t + m_i)
                     v(1:2) = [vr * cphi - vp * sphi, vr * sphi + vp * cphi]
                  end if
                  if (lfrag) then
                     call lipad_util_kahan_add(mps, mps_comp, m_i)
                     if (mps - mps_comp >= m_tr) then
                        mps = m_tr
                        mps_comp = 0.0_DP
                     end if
                     call new_size(k)
                  end if
                  cycle kloop
               end if
            end if

            if (prob(k) >= 1.0_DP) then
               ncol = int(min(prob(k) + 0.5_DP, real(NCOL_MAX, DP)))
            else
               bits = lipad_kernel_philox4x32(counter(k, 0, 0), key)
               u = lipad_kernel_uniform53(bits(1), bits(2))
               ncol = merge(1, 0, u < prob(k))
            end if

            do c = 1, ncol
               bits = lipad_kernel_philox4x32(counter(k, c, 0), key)
               u = lipad_kernel_uniform53(bits(1), bits(2))
               j = lipad_collide_draw_interloper(disk, pl, disk%cell(ir, k), i, rsl(k), rcyl, abs(z), sini, u)
               vr = v(1) * cphi + v(2) * sphi
               vp = v(2) * cphi - v(1) * sphi
               vz = v(3)
               if (j == 0) then
                  ! No other tracer of the cell reaches the target. As LIPAD does, the impactor moves like one of the
                  ! target's own planetesimals, on the same orbit at another phase, crossing the target's position moving
                  ! inward or outward, upward or downward, and its size is drawn from the members of the cell regardless
                  ! of height (or is the cell's mean if the target is alone in it). LIPAD flips the radial and vertical
                  ! speeds independently, so a quarter of these impactors move exactly as the target does and merge with
                  ! it at zero speed; here one of the three combinations that differ from the target's is drawn
                  bits2 = lipad_kernel_philox4x32(counter(k, c, 2), key)
                  select case(int(3 * lipad_kernel_uniform53(bits2(1), bits2(2))))
                  case(0)
                     vimp(:) = [-vr, vp, vz]
                  case(1)
                     vimp(:) = [vr, vp, -vz]
                  case default
                     vimp(:) = [-vr, vp, -vz]
                  end select
                  j = lipad_collide_draw_interloper(disk, pl, disk%cell(ir, k), i, rsl(k), rcyl, 0.0_DP, sini, u)
                  if (j > 0) then
                     m_i = pl%mass_ps(j)
                  else if (k == is_t) then
                     ! The target's own planetesimals as they were when the disk field was built (as LIPAD's col_ran_vel_r
                     ! draws the size from the cell's members, the target among them), not as they have grown within this
                     ! step, which would let them double at each collision
                     m_i = pl%mass_ps(i)
                  else
                     m_i = (4 * PI / 3) * lp%density_ps * disk%radius_mean(ir, k)**3
                  end if
               else
                  vimp(:) = lipad_collide_interloper_velocity(GMcb, pl%rh(:, j), pl%vh(:, j), cphi, sphi, rcyl, z, sini(j), &
                                                btest(bits(3), 0))
                  m_i = pl%mass_ps(j)
               end if
               vrel2 = (vr - vimp(1))**2 + (vp - vimp(2))**2 + (vz - vimp(3))**2
               if (ldamp) then
                  ! Perfectly inelastic: the target takes the mass-weighted mean velocity, in cylindrical components
                  vr = (m_t * vr + m_i * vimp(1)) / (m_t + m_i)
                  vp = (m_t * vp + m_i * vimp(2)) / (m_t + m_i)
                  vz = (m_t * vz + m_i * vimp(3)) / (m_t + m_i)
                  v(:) = [vr * cphi - vp * sphi, vr * sphi + vp * cphi, vz]
               end if
               if (lfrag .and. latm(k)) then
                  ! A gas-assisted capture sticks perfectly (LIPAD's bondi_size_evol)
                  call lipad_util_kahan_add(mps, mps_comp, m_i)
                  if (mps - mps_comp >= m_tr) then
                     mps = m_tr
                     mps_comp = 0.0_DP
                  end if
                  call new_size(k)
               else if (lfrag) then
                  bits2 = lipad_kernel_philox4x32(counter(k, c, 1), key)
                  call lipad_collide_size_evol(lp, s_t, rho_t, m_tr, m_i, vrel2, lipad_kernel_uniform53(bits(3), bits(4)), &
                                               lipad_kernel_uniform53(bits2(1), bits2(2)), mps, mps_comp, ldust)
                  call new_size(k)
                  ! Planetesimals that have shrunk out of their size bin no longer meet the remaining bins (as in LIPAD)
                  if (ldust .or. (disk%bin_s(s_t) < is_t)) then
                     ldone = .true.
                     exit kloop
                  end if
               end if
            end do
         end do kloop

         ! Collisions with the unresolved tail of fragments below the smallest size bin (LIPAD routine size_evol_tail)
         if (lfrag .and. lp%lfrag_tail .and. (.not. ldone) .and. (disk%n0(ir, 1) > 0.0_DP) .and. (vrel0 > 0.0_DP)) then
            ! Impactors just able to crater the target, Q = Q*_D / 2 in the strength regime
            rimp = (lp%qstar_Q0 * (s_t / lp%qstar_radius_ref)**lp%qstar_alpha * s_t**3 / vrel0**2)**THIRD
            if (rimp < lp%radius_frag_min) then
               n = lipad_kernel_number_density(disk%n0(ir, 1), z, disk%scale_height(ir, 1)) &
                   * (disk%radius_mean(ir, 1) / rimp)**TAIL_SLOPE
               p = n * PI * s_t**2 * vrel0 * dt
               if (p >= 1.0_DP) then
                  ncol = int(min(p + 0.5_DP, real(NCOL_MAX, DP)))
               else
                  bits = lipad_kernel_philox4x32(counter(0, 0, 0), key)
                  ncol = merge(1, 0, lipad_kernel_uniform53(bits(1), bits(2)) < p)
               end if
               m_i = (4 * PI / 3) * rho_t * rimp**3
               do c = 1, ncol
                  bits = lipad_kernel_philox4x32(counter(0, c, 0), key)
                  call lipad_collide_size_evol(lp, s_t, rho_t, m_tr, m_i, vrel0**2, lipad_kernel_uniform53(bits(1), bits(2)), &
                                               lipad_kernel_uniform53(bits(3), bits(4)), mps, mps_comp, ldust)
                  call new_size(0)
                  if (ldust) exit
               end do
            end if
         end if

         ! Planetesimals that end the step in a smaller size bin than they started it in close their mass transfer account
         ! (as in LIPAD's col_disk)
         if (lp%lmass_transfer .and. lsize) then
            if (ldust .or. (disk%bin_s(s_t) < is_t)) then
               lmx_reset = .true.
               frac = 1.0_DP
               dmx(:) = 0.0_DP
            end if
         end if
      end associate

      dv(:) = v(:) - pl%vh(:, i)
      lkicked = any(dv(:) /= 0.0_DP)

      return

   contains

      pure function counter(k, c, draw) result(ctr)
         !! author: David A. Minton
         !!
         !! Counter of deviate set draw for collision c of this target with size bin k (c = 0 decides whether one happens;
         !! k = 0 is the unresolved tail)
         implicit none
         integer(I4B), intent(in)   :: k, c, draw
            !! Size bin, collision number and deviate set of the draw
         integer(I8B), dimension(4) :: ctr
            !! Philox counter for this draw

         ctr = [id_word, step_word, int(STREAM_COLLIDE, I8B) * 65536_I8B + int(k, I8B), &
                int(c, I8B) + int(draw, I8B) * DRAW_STRIDE]

         return
      end function counter

      subroutine new_size(kimp)
         !! author: David A. Minton
         !!
         !! Updates the target's planetesimal mass and radius after a change of mps. With LIPAD_MASS_TRANSFER, growth by
         !! impactors of a size bin at least two below the one the target started the step in is booked to its mass
         !! transfer account: the mass its planetesimals stand for grows by the same factor as each of them (LIPAD's fracm),
         !! and the mass gained is booked to the impactors' bin (LIPAD's delm)
         implicit none
         integer(I4B), intent(in) :: kimp
            !! Size bin of the impactors, or 0 for the unresolved fragment tail
         real(DP) :: m_old, fm

         lsize = .true.
         m_old = m_t
         m_t = mps - mps_comp
         Gm_t = param%GU * m_t
         s_t = (3 * m_t / (4 * PI * rho_t))**THIRD
         if (self%lipad_param%lmass_transfer .and. (kimp >= 1) .and. (is_t - kimp >= 2) .and. (m_t > m_old) &
             .and. (m_old > 0.0_DP)) then
            fm = m_t / m_old
            dmx(kimp) = dmx(kimp) + frac * (fm - 1.0_DP)
            frac = frac * fm
         end if

         return
      end subroutine new_size

   end subroutine collide_one


   pure module subroutine lipad_collide_size_evol(lp, s_t, rho_t, m_tr, m_i, vrel2, u1, u2, mps, mps_comp, ldust)
      !! author: David A. Minton
      !!
      !! The outcome of one collision for the target's planetesimals (Levison, Duncan & Thommes 2012, Section 2.1.2). The
      !! specific impact energy \( Q = m_i v^2 / 2 (m_t + m_i) \) is compared to the catastrophic disruption threshold
      !! \( Q^*_D \) of the target, which gives the mass fraction of the largest remnant, the largest fragment and the
      !! power-law index of the fragments (lipad_kernel_fragment_parameters). With probability equal to the largest
      !! remnant's share, the planetesimals become largest remnants; otherwise each becomes a fragment drawn from the
      !! fragment distribution (lipad_kernel_fragment_mass_icdf).
      !!
      !! For gentle collisions the largest remnant is nearly the whole colliding mass, so its mass is found as a small change
      !! to the target's, with compensated summation, so that the growth from many small impactors is not lost to rounding.
      !! Planetesimals are not allowed to grow beyond the mass of the tracer, and those below the smallest fragment radius
      !! become dust of radius LIPAD_RADIUS_DUST.
      !!
      !! Adapted from LIPAD routines size_evol and size_getfrag (Levison, Duncan & Thommes 2012; swift_lipadBC.f).
      implicit none
      ! Arguments
      type(lipad_parameters), intent(in)    :: lp
         !! LIPAD run configuration parameters
      real(DP),               intent(in)    :: s_t
         !! Radius of the target's planetesimals
      real(DP),               intent(in)    :: rho_t
         !! Bulk density of the target's planetesimals
      real(DP),               intent(in)    :: m_tr
         !! Mass of the tracer, the largest its planetesimals can become
      real(DP),               intent(in)    :: m_i
         !! Mass of the impactor
      real(DP),               intent(in)    :: vrel2
         !! Square of the impact speed
      real(DP),               intent(in)    :: u1
         !! Uniform deviate that decides between largest remnant and fragment
      real(DP),               intent(in)    :: u2
         !! Uniform deviate that draws the fragment's mass
      real(DP),               intent(inout) :: mps
         !! Mass of the target's planetesimals, updated
      real(DP),               intent(inout) :: mps_comp
         !! Kahan compensation of mps
      logical,                intent(out)   :: ldust
         !! .true. if the planetesimals became dust
      ! Internals
      real(DP) :: m_t, q, mlr, mlf, qpow, deficit

      m_t = mps - mps_comp
      q = lipad_kernel_specific_impact_energy(m_t, m_i, vrel2) &
          / lipad_kernel_qstar_d(s_t, rho_t, lp%qstar_Q0, lp%qstar_B, lp%qstar_alpha, lp%qstar_beta, lp%qstar_radius_ref)
      call lipad_kernel_fragment_parameters(q, mlr, mlf, qpow)

      if (u1 <= mlr) then
         ! Largest remnant, of mass mlr (m_t + m_i). Below Q*_D, mlr = 1 - q / 2, so the mass it lacks is computed directly
         if (q <= 1.0_DP) then
            deficit = 0.5_DP * q
         else
            deficit = 1.0_DP - mlr
         end if
         call lipad_util_kahan_add(mps, mps_comp, m_i - deficit * (m_t + m_i))
      else
         mps = lipad_kernel_fragment_mass_icdf(u2, qpow, mlr, mlf) * (m_t + m_i)
         mps_comp = 0.0_DP
      end if

      if (mps - mps_comp >= m_tr) then
         mps = m_tr
         mps_comp = 0.0_DP
      end if

      ldust = (mps - mps_comp) < (4 * PI / 3) * rho_t * lp%radius_frag_min**3
      if (ldust) then
         mps = (4 * PI / 3) * rho_t * lp%radius_dust**3
         mps_comp = 0.0_DP
      end if

      return
   end subroutine lipad_collide_size_evol


   module function lipad_collide_draw_interloper(disk, pl, cell, i, s_t, rcyl, zabs, sini, u) result(j)
      !! author: David A. Minton
      !!
      !! Draws the tracer whose planetesimal a target meets, from the members of a disk cell other than the target. A member
      !! is chosen with probability proportional to the number of its planetesimals in the cell times \( (s_t + s_i)^2 \), the
      !! geometric cross-section of the pair. Members that never rise to the target's height (\( r \sin i < |z| \)) cannot
      !! meet it and are skipped, as in LIPAD (routine col_ran_vel_r). For several draws with the same target, cell and
      !! height, build the cumulative weights once with lipad_collide_interloper_table and draw with
      !! lipad_collide_interloper_pick, which give the same tracer for the same deviate.
      implicit none
      ! Arguments
      class(lipad_disk),      intent(in) :: disk
         !! LIPAD disk field object
      class(lipad_pl),        intent(in) :: pl
         !! LIPAD massive body object
      integer(I4B),           intent(in) :: cell
         !! Disk cell to draw from
      integer(I4B),           intent(in) :: i
         !! Index of the target
      real(DP),               intent(in) :: s_t
         !! Planetesimal radius of the target
      real(DP),               intent(in) :: rcyl
         !! Cylindrical distance of the target from the central body
      real(DP),               intent(in) :: zabs
         !! Height of the target above or below the midplane
      real(DP), dimension(:), intent(in) :: sini
         !! Sine of the inclination of each body
      real(DP),               intent(in) :: u
         !! Uniform deviate in (0, 1)
      ! Result
      integer(I4B)                       :: j
         !! Index of the chosen tracer, or 0 if no other member can meet the target
      ! Internals
      integer(I4B) :: m
      real(DP) :: wsum, target, wt

      j = 0
      wsum = 0.0_DP
      do m = disk%cell_start(cell), disk%cell_start(cell + 1) - 1
         wsum = wsum + interloper_weight(disk, pl, m, i, s_t, rcyl, zabs, sini)
      end do
      if (wsum <= 0.0_DP) return

      target = u * wsum
      wsum = 0.0_DP
      do m = disk%cell_start(cell), disk%cell_start(cell + 1) - 1
         wt = interloper_weight(disk, pl, m, i, s_t, rcyl, zabs, sini)
         if (wt <= 0.0_DP) cycle
         wsum = wsum + wt
         j = disk%member(m)
         if (wsum >= target) exit
      end do

      return
   end function lipad_collide_draw_interloper


   module subroutine lipad_collide_interloper_table(disk, pl, cell, i, s_t, rcyl, zabs, sini, cumw, jmem, n)
      !! author: David A. Minton
      !!
      !! Builds the table from which lipad_collide_interloper_pick draws the interlopers of a target in a disk cell: the
      !! members that can meet the target, in cell order, with the running sum of their weights (see
      !! lipad_collide_draw_interloper). A target that draws several interlopers from the same cell at the same height
      !! builds this once, instead of summing the weights of every member twice for each draw. The work arrays grow as
      !! needed and are kept by the caller between calls.
      implicit none
      ! Arguments
      class(lipad_disk),                        intent(in)    :: disk
         !! LIPAD disk field object
      class(lipad_pl),                          intent(in)    :: pl
         !! LIPAD massive body object
      integer(I4B),                             intent(in)    :: cell
         !! Disk cell to draw from
      integer(I4B),                             intent(in)    :: i
         !! Index of the target
      real(DP),                                 intent(in)    :: s_t
         !! Planetesimal radius of the target
      real(DP),                                 intent(in)    :: rcyl
         !! Cylindrical distance of the target from the central body
      real(DP),                                 intent(in)    :: zabs
         !! Height of the target above or below the midplane
      real(DP),     dimension(:),               intent(in)    :: sini
         !! Sine of the inclination of each body
      real(DP),     dimension(:), allocatable,  intent(inout) :: cumw
         !! Running sum of the weights of the members that can meet the target
      integer(I4B), dimension(:), allocatable,  intent(inout) :: jmem
         !! Index of the tracer of each entry of cumw
      integer(I4B),                             intent(out)   :: n
         !! Number of entries in the table (0 if no other member can meet the target)
      ! Internals
      integer(I4B) :: m, m0, m1, nmax
      real(DP) :: wsum, wt

      m0 = disk%cell_start(cell)
      m1 = disk%cell_start(cell + 1) - 1
      nmax = m1 - m0 + 1
      if (.not. allocated(cumw)) then
         allocate(cumw(max(nmax, 64)), jmem(max(nmax, 64)))
      else if (size(cumw) < nmax) then
         deallocate(cumw, jmem)
         allocate(cumw(nmax), jmem(nmax))
      end if

      n = 0
      wsum = 0.0_DP
      do m = m0, m1
         wt = interloper_weight(disk, pl, m, i, s_t, rcyl, zabs, sini)
         if (wt <= 0.0_DP) cycle
         wsum = wsum + wt
         n = n + 1
         cumw(n) = wsum
         jmem(n) = disk%member(m)
      end do

      return
   end subroutine lipad_collide_interloper_table


   pure module function lipad_collide_interloper_pick(cumw, jmem, n, u) result(j)
      !! author: David A. Minton
      !!
      !! Draws an interloper from a table built by lipad_collide_interloper_table: the first entry whose running weight
      !! reaches u times the total, found by bisection. This is the tracer lipad_collide_draw_interloper returns for the same
      !! deviate.
      implicit none
      ! Arguments
      real(DP),     dimension(:), intent(in) :: cumw
         !! Running sum of the weights of the members that can meet the target
      integer(I4B), dimension(:), intent(in) :: jmem
         !! Index of the tracer of each entry of cumw
      integer(I4B),               intent(in) :: n
         !! Number of entries in the table
      real(DP),                   intent(in) :: u
         !! Uniform deviate in (0, 1)
      ! Result
      integer(I4B)                           :: j
         !! Index of the chosen tracer, or 0 if the table is empty
      ! Internals
      integer(I4B) :: lo, hi, mid
      real(DP) :: target

      j = 0
      if (n <= 0) return
      target = u * cumw(n)
      lo = 1
      hi = n
      do while (lo < hi)
         mid = (lo + hi) / 2
         if (cumw(mid) >= target) then
            hi = mid
         else
            lo = mid + 1
         end if
      end do
      j = jmem(lo)

      return
   end function lipad_collide_interloper_pick


   pure function interloper_weight(disk, pl, m, i, s_t, rcyl, zabs, sini) result(wt)
      !! author: David A. Minton
      !!
      !! Weight with which member m of a cell is drawn as the interloper of target i: its number of planetesimals in the
      !! cell times the geometric cross-section \( (s_t + s_j)^2 \), or zero for the target itself, inactive tracers and those
      !! that cannot reach the target's height.
      implicit none
      ! Arguments
      class(lipad_disk),      intent(in) :: disk
         !! LIPAD disk field object
      class(lipad_pl),        intent(in) :: pl
         !! LIPAD massive body object
      integer(I4B),           intent(in) :: m
         !! Index of the member in the cell's member list `disk%member`
      integer(I4B),           intent(in) :: i
         !! Index of the target
      real(DP),               intent(in) :: s_t
         !! Planetesimal radius of the target
      real(DP),               intent(in) :: rcyl
         !! Cylindrical distance of the target from the central body
      real(DP),               intent(in) :: zabs
         !! Height of the target above or below the midplane
      real(DP), dimension(:), intent(in) :: sini
         !! Sine of the inclination of each body
      ! Result
      real(DP)                           :: wt
         !! Selection weight of the member
      ! Internals
      integer(I4B) :: jj

      wt = 0.0_DP
      jj = disk%member(m)
      if (jj == i) return
      if (pl%status(jj) == INACTIVE) return
      if (rcyl * sini(jj) < zabs) return
      if (pl%mass_ps(jj) <= 0.0_DP) return
      wt = disk%member_frac(m) * (pl%mass(jj) / pl%mass_ps(jj)) * (s_t + pl%radius_ps(jj))**2

      return
   end function interloper_weight


   pure module function lipad_collide_interloper_velocity(GMcb, rj, vj, cphi, sphi, rcyl, z, sini_j, lupward) result(vimp)
      !! author: David A. Minton
      !!
      !! Velocity, in cylindrical components at the target's position, of a planetesimal on the orbit of tracer j that meets
      !! the target. The orbit is evaluated at the target's longitude: with semi-latus rectum p, eccentricity e, and true
      !! anomaly f there, its distance is \( r_f = p / (1 + e \cos f) \), its radial speed \( \sqrt{GM/p}\, e \sin f \), and
      !! its azimuthal speed \( h_z / r_f \). These are moved to the target's distance by the Keplerian scaling
      !! \( v \propto r^{-1/2} \), as LIPAD scales the velocities of its history entries (routine col_ran_vel_r). The
      !! vertical speed follows from the maximum height \( z_{max} = r_f \sin i \) of the orbit,
      !! \( v_z^2 = \Omega^2 (z_{max}^2 - z^2) \), upward or downward with equal probability.
      !!
      !! The longitude of pericenter is measured in the reference plane, which is accurate for the small inclinations of a
      !! planetesimal disk.
      implicit none
      ! Arguments
      real(DP),                  intent(in) :: GMcb
         !! G * mass of the central body
      real(DP), dimension(NDIM), intent(in) :: rj, vj
         !! Heliocentric position and velocity of tracer j
      real(DP),                  intent(in) :: cphi, sphi
         !! Cosine and sine of the target's longitude
      real(DP),                  intent(in) :: rcyl
         !! Cylindrical distance of the target
      real(DP),                  intent(in) :: z
         !! Height of the target
      real(DP),                  intent(in) :: sini_j
         !! Sine of the inclination of tracer j
      logical,                   intent(in) :: lupward
         !! .true. if the planetesimal moves upward
      ! Result
      real(DP), dimension(NDIM)             :: vimp
         !! Radial, azimuthal and vertical speed at the target's position
      ! Internals
      real(DP), dimension(NDIM) :: h, evec
      real(DP) :: hmag2, p, ecc, cosf, sinf, cvarpi, svarpi, rf, scale, vz2

      h(:) = rj(:) .cross. vj(:)
      hmag2 = dot_product(h, h)
      p = hmag2 / GMcb
      evec(:) = (vj(:) .cross. h(:)) / GMcb - rj(:) / norm2(rj)
      ecc = hypot(evec(1), evec(2))
      if (ecc > 0.0_DP) then
         ! f = phi - varpi, for a prograde orbit; the angle runs the other way on a retrograde one
         cvarpi = evec(1) / ecc
         svarpi = evec(2) / ecc
         cosf = cphi * cvarpi + sphi * svarpi
         sinf = sign(1.0_DP, h(3)) * (sphi * cvarpi - cphi * svarpi)
      else
         cosf = 1.0_DP
         sinf = 0.0_DP
      end if
      ecc = norm2(evec)
      rf = p / (1.0_DP + ecc * cosf)
      scale = sqrt(rf / rcyl)
      vimp(1) = sqrt(GMcb / p) * ecc * sinf * scale
      vimp(2) = h(3) / rf * scale
      vz2 = GMcb / rf**3 * ((rf * sini_j)**2 - z**2)
      vimp(3) = merge(1.0_DP, -1.0_DP, lupward) * sqrt(max(vz2, 0.0_DP)) * scale

      return
   end function lipad_collide_interloper_velocity


   pure module function lipad_collide_sine_inclination(r, v) result(sini)
      !! author: David A. Minton
      !!
      !! Sine of the inclination of an orbit, from its angular momentum
      implicit none
      real(DP), dimension(NDIM), intent(in) :: r, v
         !! Heliocentric position and velocity
      real(DP)                              :: sini
         !! Sine of the inclination of the orbit (0 if the angular momentum is zero)
      real(DP), dimension(NDIM) :: h
      real(DP) :: hmag

      h(:) = r(:) .cross. v(:)
      hmag = norm2(h)
      if (hmag > 0.0_DP) then
         sini = hypot(h(1), h(2)) / hmag
      else
         sini = 0.0_DP
      end if

      return
   end function lipad_collide_sine_inclination


   module subroutine lipad_collide_restore_lz(disk, pl, dlz, dv, lkicked)
      !! author: David A. Minton
      !!
      !! Takes the change in the z component of angular momentum that an operator caused in each disk cell back from the
      !! tracers of the same annulus and of size bins within IDELR of the cell's, in proportion to the mass each has in the
      !! annulus, by changing their azimuthal speed. The z component of the angular momentum is then conserved exactly.
      !! Adapted from LIPAD routine lz_fix, which spreads it equally over the tracers that recently crossed those cells.
      !! Serial, so the sums do not depend on the number of threads.
      implicit none
      ! Arguments
      class(lipad_disk),        intent(in)    :: disk
         !! LIPAD disk field object
      class(lipad_pl),          intent(in)    :: pl
         !! LIPAD massive body object
      real(DP), dimension(:),   intent(in)    :: dlz
         !! Change in the z component of angular momentum charged to each disk cell
      real(DP), dimension(:,:), intent(inout) :: dv
         !! Change in the heliocentric velocity of each body
      logical,  dimension(:),   intent(inout) :: lkicked
         !! .true. for the bodies whose velocity changes
      ! Internals
      integer(I4B) :: j, c, cc, ir, is, k, m, nc
      real(DP) :: wsum, dvphi, rcyl

      nc = disk%nbin_r * disk%nbin_s
      do c = 1, nc
         if (dlz(c) == 0.0_DP) cycle
         ir = mod(c - 1, disk%nbin_r) + 1
         is = (c - 1) / disk%nbin_r + 1
         wsum = 0.0_DP
         do k = max(is - IDELR, 1), min(is + IDELR, disk%nbin_s)
            cc = disk%cell(ir, k)
            do m = disk%cell_start(cc), disk%cell_start(cc + 1) - 1
               if (pl%status(disk%member(m)) == INACTIVE) cycle
               wsum = wsum + disk%member_frac(m) * pl%mass(disk%member(m))
            end do
         end do
         if (wsum <= 0.0_DP) cycle
         do k = max(is - IDELR, 1), min(is + IDELR, disk%nbin_s)
            cc = disk%cell(ir, k)
            do m = disk%cell_start(cc), disk%cell_start(cc + 1) - 1
               j = disk%member(m)
               if (pl%status(j) == INACTIVE) cycle
               rcyl = hypot(pl%rh(1, j), pl%rh(2, j))
               ! m_j r_j dvphi_j = -dlz * (frac_j m_j) / wsum, so the shares add up to -dlz
               dvphi = -dlz(c) * disk%member_frac(m) / (wsum * rcyl)
               dv(1, j) = dv(1, j) - dvphi * pl%rh(2, j) / rcyl
               dv(2, j) = dv(2, j) + dvphi * pl%rh(1, j) / rcyl
               lkicked(j) = .true.
            end do
         end do
      end do

      return
   end subroutine lipad_collide_restore_lz

   pure module subroutine lipad_collide_bondi_radius_tracer(disk, ir, k, GMcb, rcyl, vr, vp, vz, z, Gm_t, s_t, wenc, &
                                                            rcap, latm)
      !! author: David A. Minton
      !!
      !! Radius at which the planetesimal of a tracer captures the planetesimals of size bin k with the help of the gas
      !! (lipad_kernel_bondi_radius), with the bin's mean Stokes number as their stopping time, kept between the target's
      !! radius and its Hill radius. As in LIPAD, a first guess from the encounter speed is refined by measuring the target's
      !! speed from the bin's mean flow at the circular speed of the capture distance outside the target, from where the
      !! pebbles drift in.
      !!
      !! Adapted from Hal Levison's LIPAD routines col_disk and bondi_rpl_tr (swift_lipadBC.f), with this difference: LIPAD
      !! measures the second guess, and the encounter speed for the collision rate, from the mean flow of every bin, with
      !! the sign of z of an earlier target where the bin does not move with the gas. Here a bin that does not move with the
      !! gas keeps its encounter speed for both guesses; for such a bin the capture radius is the target's radius anyway,
      !! unless its stopping time is short compared to the Bondi time.
      implicit none
      ! Arguments
      class(lipad_disk), intent(in)    :: disk
         !! Disk field, with its mean flow
      integer(I4B),      intent(in)    :: ir, k
         !! Annulus of the target and size bin of the impactors
      real(DP),          intent(in)    :: GMcb
         !! G * mass of the central body
      real(DP),          intent(in)    :: rcyl, vr, vp, vz, z
         !! Target's distance from the axis, cylindrical velocity components and height
      real(DP),          intent(in)    :: Gm_t, s_t
         !! G * mass and radius of the target planetesimal
      real(DP),          intent(inout) :: wenc
         !! Encounter speed with the size bin; on return, the one measured from the bin's mean flow if it moves with gas
      real(DP),          intent(out)   :: rcap
         !! Capture radius, at least s_t
      logical,           intent(out)   :: latm
         !! .true. if the capture radius exceeds s_t (a gas-assisted capture: perfect sticking)
      ! Internals
      real(DP), parameter :: RS = 1.0001_DP
         !! Margin by which the capture radius must exceed the target's radius (LIPAD's RS)
      real(DP) :: ts, rhill, vcoff, sgnz

      ts = disk%taus_mean(ir, k) * sqrt(rcyl**3 / GMcb)
      rhill = rcyl * (Gm_t / (3 * GMcb))**THIRD
      rcap = min(max(lipad_kernel_bondi_radius(Gm_t, wenc, ts), s_t), rhill)
      if (disk%coupled(ir, k)) then
         vcoff = sqrt(GMcb / (rcyl + rcap))
         sgnz = sign(1.0_DP, z)
         wenc = sqrt(disk%vdisp(ir, k)**2 + (vr - disk%vr_mean(ir, k))**2 &
                     + (vp - vcoff * (1.0_DP + disk%eta_mean(ir, k)))**2 + (vz - sgnz * disk%vz_mean(ir, k))**2)
         rcap = min(max(lipad_kernel_bondi_radius(Gm_t, wenc, ts), s_t), rhill)
      end if
      rcap = max(rcap, s_t)
      latm = (rcap >= RS * s_t)

      return
   end subroutine lipad_collide_bondi_radius_tracer


   module subroutine lipad_collide_mass_transfer_system(self, param, t)
      !! author: David A. Minton
      !!
      !! Mass transfer between size bins (LIPAD's mxfer). A tracer's mass never changes in a statistical collision, only
      !! the size of its planetesimals, so when they grow by sweeping up smaller planetesimals the mass they accreted is not
      !! taken from the tracers of the impactors' size bin. For impactors in the next smaller bin the outcome draws of
      !! lipad_collide_size_evol stand in for that. For impactors at least two bins smaller, collide_one books the growth
      !! to the tracer's mass transfer account (lipad_pl%mxfer_frac and mxfer_dm, LIPAD's fracm and delm): the mass its
      !! planetesimals now stand for, in units of the tracer's mass, and how much of that came from each bin.
      !!
      !! Once the account reaches 2 or more tracers' worth, this operator turns int(mxfer_frac) - 1 other tracers into
      !! copies of the tracer's planetesimal size: their mass leaves the small bins and joins the grown tracer's. Each copy
      !! is taken from a size bin drawn in proportion to the mass accreted from it, among the tracers whose orbits cross the
      !! annuli of the grown tracer's orbit (and the annulus where it is now), with probability proportional to the number
      !! of planetesimals each has there times \( (s_j + s_t)^2 \), as LIPAD's col_ran_r_simp. Its planetesimal radius
      !! becomes the grown tracer's times \( 1 + 10^{-3} g \), with g a Gaussian deviate (LIPAD's RFAC), and its own
      !! account is closed. With LIPAD_MASS_TRANSFER_WIDEN, if no tracer of the accreted bins crosses those annuli, the
      !! search is widened by that many annuli on each side (LIPAD's imxferda). With LIPAD_MASS_TRANSFER_SIGMA_A, a copy
      !! also moves to the grown tracer's orbit, with its semimajor axis spread by that fraction (rms), unless the two
      !! semimajor axes already differ by less than twice that fraction; the z angular momentum it gains or loses is taken
      !! back from the tracers of its old disk cell and the neighboring size bins (lipad_collide_restore_lz), and both
      !! changes are booked in the ledger entry "mass_transfer". Without it, a copy keeps its orbit, as in LIPAD's
      !! production runs, and nothing changes but planetesimal sizes, so the energy is unchanged.
      !!
      !! Adapted from Hal Levison's LIPAD routines mxfer, col_ran_r_simp, and mxfer_lz_fix (swift_lipadBC.f), with these
      !! differences:
      !!
      !! - Corrected: col_ran_r_simp finds the tracer by bisection of the cumulative weights but then returns the last
      !!   candidate of its list instead of the one it found, so LIPAD always turns the same tracer of a cell. Here the
      !!   drawn tracer is turned.
      !! - Corrected: LIPAD resets the account to 1 after the copies are made, losing the fraction of a tracer's mass left
      !!   over (up to almost one tracer for each transfer). Here the account keeps it, as lipad_gen_dust_split_system does
      !!   for growth by dust, and the per-bin masses are scaled down to what is left.
      !! - Corrected: mxfer_lz_fix takes the size bins around that of rsmallo, which mxfer never sets. Here they are the
      !!   copy's size bin before it was turned.
      !! - LIPAD draws a size bin and retries up to NTRYL times if no tracer of it is found, giving up after that. Here the
      !!   size bin is drawn only among those with candidates, and the search is widened, if allowed, only when none has.
      !! - A copy must still be in the size bin it was recorded in when the disk field was built (LIPAD's history lists
      !!   may hold a tracer that has since changed size), and is not one already turned or used as a target in this call.
      !! - The orbital elements are heliocentric, where LIPAD's are barycentric.
      !!
      !! The disk field is rebuilt before its next use when any tracer is turned.
      implicit none
      ! Arguments
      class(lipad_nbody_system),  target, intent(inout) :: self
         !! LIPAD nbody system object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                   intent(in)    :: t
         !! Simulation time
      ! Internals
      integer(I4B), parameter :: STREAM_MXFER = 10
         !! Event stream of the random number counter for mass transfer
      real(DP), parameter :: RFAC = 1.0e-3_DP
         !! Relative spread of the planetesimal radius given to a copy (LIPAD's RFAC)
      integer(I4B) :: i, j, k, npl, ntr, itr, nmade, ns, nr, is_t, ir, irc, ir_lo, ir_hi, kpick, n, cc, nc, id
      integer(I8B) :: tword
      integer(I8B), dimension(4) :: bits
      real(DP) :: frac0, frac1, wk, u, g, mu, a, e, inc, capom, omega, capm, varpi, lam, f, cape, capf, a0, lz_old, lz_new
      real(DP) :: E_before, rcyl
      real(DP), dimension(NDIM) :: L_before, r, v
      real(DP), dimension(:),   allocatable :: wbin, cumk, cumw, dlz
      integer(I4B), dimension(:), allocatable :: kbin, jmem
      real(DP), dimension(:,:), allocatable :: dv
      logical,  dimension(:),   allocatable :: lchange, lkicked
      logical :: lwidened, lany, lmove
      class(lipad_pl), pointer :: pl

      if (.not. self%lipad_param%lmass_transfer) return
      call lipad_parts(self, pl=pl)
      npl = pl%nbody
      if (npl == 0) return
      if (self%disk%nmember == 0) return
      if (.not. any((pl%mxfer_frac(1:npl) >= 2.0_DP) .and. (pl%status(1:npl) /= INACTIVE) &
                    .and. (pl%lipad_class(1:npl) == LIPAD_CLASS_TRACER))) return

      associate(disk => self%disk, lp => self%lipad_param)
         ns = disk%nbin_s
         nr = disk%nbin_r
         nc = nr * ns
         lmove = (lp%mass_transfer_sigma_a > 0.0_DP)
         tword = self%rng_counter(param, t)
         mu = self%cb%Gmass
         allocate(lchange(npl), wbin(ns), cumk(ns), kbin(ns))
         lchange(:) = .false.
         lany = .false.
         if (lmove) then
            allocate(dlz(nc), dv(NDIM, npl), lkicked(npl))
            dlz(:) = 0.0_DP
            dv(:,:) = 0.0_DP
            lkicked(:) = .false.
            if (param%lenergy) then
               call self%get_energy_and_momentum(param)
               E_before = self%te
               L_before(:) = self%L_total(:)
            end if
         end if

         ! The bodies are in a fixed order (by mass, then id; lipad_util_rearray_pl), so the result does not depend on the
         ! number of threads or on a restart
         do i = 1, npl
            if ((pl%status(i) == INACTIVE) .or. (pl%lipad_class(i) /= LIPAD_CLASS_TRACER)) cycle
            if (pl%mxfer_frac(i) < 2.0_DP) cycle
            frac0 = pl%mxfer_frac(i)
            ntr = int(min(frac0, real(npl, DP))) - 1
            is_t = disk%bin_s(pl%radius_ps(i))
            rcyl = hypot(pl%rh(1, i), pl%rh(2, i))
            irc = disk%bin_r(rcyl)
            if ((is_t < 3) .or. (irc == 0)) cycle
            lchange(i) = .true.

            ! Annuli crossed by the tracer's orbit, and the one it is in now (LIPAD's iui, iuo and iu)
            ir_lo = disk%bin_r(max(pl%a(i) * (1.0_DP - pl%e(i)), disk%r_edge(0)))
            if (ir_lo == 0) ir_lo = 1
            if (pl%a(i) * (1.0_DP + pl%e(i)) >= disk%r_edge(nr)) then
               ir_hi = nr
            else
               ir_hi = max(disk%bin_r(pl%a(i) * (1.0_DP + pl%e(i))), 1)
            end if
            ir_lo = min(ir_lo, irc)
            ir_hi = max(ir_hi, irc)

            ! Weights of the size bins the copies come from: the mass accreted from each (LIPAD's delm)
            wbin(:) = 0.0_DP
            wbin(1:is_t - 2) = max(pl%mxfer_dm(1:is_t - 2, i), 0.0_DP)
            if (all(wbin(:) <= 0.0_DP)) cycle

            lwidened = .false.
            nmade = 0
            itr = 0
            do while (itr < ntr)
               ! Size bins with at least one candidate, weighted by the mass accreted from each
               n = 0
               do k = 1, is_t - 2
                  if (wbin(k) <= 0.0_DP) cycle
                  if (candidate_weight(k) <= 0.0_DP) cycle
                  n = n + 1
                  kbin(n) = k
                  if (n == 1) then
                     cumk(n) = wbin(k)
                  else
                     cumk(n) = cumk(n - 1) + wbin(k)
                  end if
               end do
               if (n == 0) then
                  if ((lp%mass_transfer_widen > 0) .and. (.not. lwidened)) then
                     ir_lo = max(ir_lo - lp%mass_transfer_widen, 1)
                     ir_hi = min(ir_hi + lp%mass_transfer_widen, nr)
                     lwidened = .true.
                     cycle
                  end if
                  write(*, '(A,I0,A,I0,A,I0,A)') " LIPAD: mass transfer found ", nmade, " of ", ntr, &
                     " tracers to turn for tracer ", pl%id(i), "; the rest of its growth is kept"
                  exit
               end if
               itr = itr + 1

               bits = lipad_kernel_philox4x32([int(pl%id(i), I8B), tword, &
                                               int(STREAM_MXFER, I8B) * 65536_I8B + int(itr, I8B), 0_I8B], lp%rng_key)
               u = lipad_kernel_uniform53(bits(1), bits(2))
               kpick = kbin(pick(cumk, n, u))

               ! A tracer of that size bin, by the weights of LIPAD's col_ran_r_simp
               call candidate_table(kpick)
               u = lipad_kernel_uniform53(bits(3), bits(4))
               j = jmem(pick(cumw, size(cumw), u))
               lchange(j) = .true.
               nmade = nmade + 1
               lany = .true.

               ! The copy gets the grown planetesimal size, spread a little
               bits = lipad_kernel_philox4x32([int(pl%id(i), I8B), tword, &
                                               int(STREAM_MXFER, I8B) * 65536_I8B + int(itr, I8B), 1_I8B], lp%rng_key)
               g = gaussian(bits)
               pl%mass_ps(j) = min(pl%mass_ps(i) * (1.0_DP + RFAC * g)**3, pl%mass(j))
               pl%mass_ps_comp(j) = 0.0_DP
               pl%mxfer_frac(j) = 1.0_DP
               pl%mxfer_dm(:, j) = 0.0_DP

               if (lmove) then
                  ! The copy moves to the grown tracer's orbit, with its own semimajor axis if that is already close
                  lz_old = pl%mass(j) * (pl%rh(1, j) * pl%vh(2, j) - pl%rh(2, j) * pl%vh(1, j))
                  ir = disk%bin_r(hypot(pl%rh(1, j), pl%rh(2, j)))
                  call swiftest_orbel_xv2el(mu, pl%rh(1, j), pl%rh(2, j), pl%rh(3, j), pl%vh(1, j), pl%vh(2, j), &
                                            pl%vh(3, j), a0, e, inc, capom, omega, capm, varpi, lam, f, cape, capf)
                  call swiftest_orbel_xv2el(mu, pl%rh(1, i), pl%rh(2, i), pl%rh(3, i), pl%vh(1, i), pl%vh(2, i), &
                                            pl%vh(3, i), a, e, inc, capom, omega, capm, varpi, lam, f, cape, capf)
                  if (abs(a - a0) / a > 2 * lp%mass_transfer_sigma_a) then
                     bits = lipad_kernel_philox4x32([int(pl%id(i), I8B), tword, &
                                                     int(STREAM_MXFER, I8B) * 65536_I8B + int(itr, I8B), 2_I8B], &
                                                     lp%rng_key)
                     a = a * (1.0_DP + lp%mass_transfer_sigma_a * gaussian(bits))
                  else
                     a = a0
                  end if
                  call swiftest_orbel_el2xv(mu, a, e, inc, capom, omega, capm, r(1), r(2), r(3), v(1), v(2), v(3))
                  pl%rh(:, j) = r(:)
                  pl%vh(:, j) = v(:)
                  lz_new = pl%mass(j) * (r(1) * v(2) - r(2) * v(1))
                  if (ir > 0) then
                     cc = disk%cell(ir, kpick)
                     dlz(cc) = dlz(cc) + (lz_new - lz_old)
                  end if
               end if
            end do

            ! The account keeps the growth not yet paid for, and the per-bin masses shrink in proportion
            if (nmade > 0) then
               frac1 = frac0 - nmade
               if (frac0 > 1.0_DP) pl%mxfer_dm(:, i) = pl%mxfer_dm(:, i) * (frac1 - 1.0_DP) / (frac0 - 1.0_DP)
               pl%mxfer_frac(i) = frac1
            end if
         end do

         if (.not. lany) return
         call pl%set_radius_ps()
         self%lfield_current = .false.

         if (lmove) then
            call pl%rh2rb(self%cb)
            call pl%vh2vb(self%cb)
            if (param%lenergy) then
               call self%get_energy_and_momentum(param)
               id = self%get_ledger_id("mass_transfer")
               call self%book_ledger(id, dE=self%te - E_before, dL=self%L_total(:) - L_before(:))
            end if
            call lipad_collide_restore_lz(disk, pl, dlz, dv, lkicked)
            if (any(lkicked)) call self%apply_kicks(param, dv, lkicked, "mass_transfer")
         end if
      end associate

      return

   contains

      function candidate_weight(kb) result(wsum)
         !! author: David A. Minton
         !!
         !! Total weight of the tracers of size bin kb that can be turned (see candidate_table)
         implicit none
         integer(I4B), intent(in) :: kb
            !! Size bin
         real(DP)                 :: wsum
            !! Total weight
         integer(I4B) :: irr, mm, jj

         wsum = 0.0_DP
         do irr = ir_lo, ir_hi
            associate(c => self%disk%cell(irr, kb))
               do mm = self%disk%cell_start(c), self%disk%cell_start(c + 1) - 1
                  jj = self%disk%member(mm)
                  wsum = wsum + candidate_one(mm, jj, kb)
               end do
            end associate
         end do

         return
      end function candidate_weight

      subroutine candidate_table(kb)
         !! author: David A. Minton
         !!
         !! Builds the running sum of the weights of the tracers of size bin kb that can be turned: their share of the
         !! annuli of the grown tracer's orbit, times their number of planetesimals, times \( (s_j + s_t)^2 \)
         implicit none
         integer(I4B), intent(in) :: kb
            !! Size bin
         integer(I4B) :: irr, mm, jj, nn
         real(DP) :: wsum, wt

         if (allocated(cumw)) deallocate(cumw)
         if (allocated(jmem)) deallocate(jmem)
         nn = 0
         do irr = ir_lo, ir_hi
            associate(c => self%disk%cell(irr, kb))
               nn = nn + self%disk%cell_start(c + 1) - self%disk%cell_start(c)
            end associate
         end do
         allocate(cumw(nn), jmem(nn))
         nn = 0
         wsum = 0.0_DP
         do irr = ir_lo, ir_hi
            associate(c => self%disk%cell(irr, kb))
               do mm = self%disk%cell_start(c), self%disk%cell_start(c + 1) - 1
                  jj = self%disk%member(mm)
                  wt = candidate_one(mm, jj, kb)
                  if (wt <= 0.0_DP) cycle
                  wsum = wsum + wt
                  nn = nn + 1
                  cumw(nn) = wsum
                  jmem(nn) = jj
               end do
            end associate
         end do
         cumw = cumw(1:nn)
         jmem = jmem(1:nn)

         return
      end subroutine candidate_table

      function candidate_one(mm, jj, kb) result(wt)
         !! author: David A. Minton
         !!
         !! Weight of member mm (tracer jj) of a cell of size bin kb, or 0 if it cannot be turned
         implicit none
         integer(I4B), intent(in) :: mm, jj, kb
            !! Member index, tracer index and size bin
         real(DP)                 :: wt
            !! Weight

         wt = 0.0_DP
         if (lchange(jj)) return
         if (pl%status(jj) == INACTIVE) return
         if (pl%lipad_class(jj) /= LIPAD_CLASS_TRACER) return
         if (pl%mass_ps(jj) <= 0.0_DP) return
         if (self%disk%bin_s(pl%radius_ps(jj)) /= kb) return
         wt = self%disk%member_frac(mm) * (pl%mass(jj) / pl%mass_ps(jj)) * (pl%radius_ps(jj) + pl%radius_ps(i))**2

         return
      end function candidate_one

      pure function pick(cum, nn, uu) result(idx)
         !! author: David A. Minton
         !!
         !! First entry of a running sum that reaches uu times its total, by bisection
         implicit none
         real(DP), dimension(:), intent(in) :: cum
            !! Running sum
         integer(I4B),           intent(in) :: nn
            !! Number of entries
         real(DP),               intent(in) :: uu
            !! Uniform deviate in (0, 1)
         integer(I4B)                       :: idx
            !! Index of the chosen entry
         integer(I4B) :: lo, hi, mid
         real(DP) :: tgt

         tgt = uu * cum(nn)
         lo = 1
         hi = nn
         do while (lo < hi)
            mid = (lo + hi) / 2
            if (cum(mid) >= tgt) then
               hi = mid
            else
               lo = mid + 1
            end if
         end do
         idx = lo

         return
      end function pick

      pure function gaussian(b) result(gg)
         !! author: David A. Minton
         !!
         !! Standard Gaussian deviate from four random words (Box-Muller)
         implicit none
         integer(I8B), dimension(4), intent(in) :: b
            !! Random words
         real(DP)                               :: gg
            !! Deviate
         real(DP) :: u1, u2

         u1 = lipad_kernel_uniform53(b(1), b(2))
         u2 = lipad_kernel_uniform53(b(3), b(4))
         gg = sqrt(-2 * log(max(u1, tiny(1.0_DP)))) * cos(2 * PI * u2)

         return
      end function gaussian

   end subroutine lipad_collide_mass_transfer_system

end submodule s_lipad_collide
