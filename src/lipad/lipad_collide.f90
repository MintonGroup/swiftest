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
   !! Prototype limitations: planetesimal sizes do not change in collisions yet (growth and fragmentation, LIPAD's
   !! size_evol), and the gas-coupled velocities LIPAD uses for bodies with short stopping times are not applied.
   use swiftest
   implicit none

   integer(I4B), parameter :: STREAM_COLLIDE = 1
      !! Event stream of the random number counter for collisions
   integer(I4B), parameter :: NCOL_MAX = 1000
      !! Largest number of collisions applied to one tracer with one size bin in one step. After a few tens of collisions
      !! with equal-mass impactors the velocity has forgotten its initial value, so more add nothing
   integer(I4B), parameter :: IDELR = 1
      !! The angular momentum an operator changes in a disk cell is taken from the tracers within IDELR size bins of the
      !! cell's (LIPAD's IDELR)

contains

   module subroutine lipad_collide_damping_system(self, param, t, dt)
      !! author: David A. Minton
      !!
      !! Damps the random velocities of tracers through statistical collisions with smaller planetesimals, over the interval
      !! dt. The disk field must reflect the current state of the tracers.
      !!
      !! The collisions of each tracer are found against a snapshot of the state (gather phase, parallel over tracers), then
      !! the angular momentum is restored and all velocity changes applied together (serial), so the result does not depend
      !! on the order of the tracers or the number of threads.
      implicit none
      ! Arguments
      class(lipad_nbody_system),  intent(inout) :: self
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
      real(DP), dimension(:),   allocatable :: sini, dlz
      integer(I4B), dimension(:), allocatable :: tcell
      logical, dimension(:), allocatable :: lkicked

      if (dt <= 0.0_DP) return
      if (.not. self%lipad_param%lcollisional_damping) return

      select type(pl => self%pl)
      class is (lipad_pl)
         npl = pl%nbody
         if (npl == 0) return
         if (self%disk%nmember == 0) return

         key = lipad_util_rng_key(param)
         step_word = self%rng_counter(param, t)
         allocate(dv(NDIM, npl), sini(npl), tcell(npl), lkicked(npl))

         ! Sine of the inclination of each tracer, which limits how far from the midplane it can be met
         do concurrent(i = 1:npl)
            sini(i) = lipad_collide_sine_inclination(pl%rh(:, i), pl%vh(:, i))
         end do

         !$omp parallel do default(shared) schedule(dynamic) private(i)
         do i = 1, npl
            call collide_one(self, pl, param, i, dt, key, step_word, sini, dv(:, i), tcell(i), lkicked(i))
         end do
         !$omp end parallel do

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
      end select

      return
   end subroutine lipad_collide_damping_system


   subroutine collide_one(self, pl, param, i, dt, key, step_word, sini, dv, tcell, lkicked)
      !! author: David A. Minton
      !!
      !! Finds and applies the collisions of one tracer with the planetesimals of each size bin no larger than its own,
      !! against the snapshot of the state, and returns the change in its velocity. Reads the state of other tracers but
      !! writes nothing shared, so it can run in parallel over tracers.
      implicit none
      ! Arguments
      class(lipad_nbody_system),  intent(in)  :: self
         !! LIPAD nbody system object
      class(lipad_pl),            intent(in)  :: pl
         !! LIPAD massive body object
      class(swiftest_parameters), intent(in)  :: param
         !! Current run configuration parameters
      integer(I4B),               intent(in)  :: i
         !! Index of the target tracer
      real(DP),                   intent(in)  :: dt
         !! Time interval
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
      ! Internals
      integer(I4B) :: ir, is_t, k, j, ncol, c
      integer(I8B) :: id_word
      integer(I8B), dimension(4) :: bits
      real(DP) :: GMcb, rcyl, cphi, sphi, z, vc, vr, vp, vz, vrel, w, s_t, Gm_t, m_t, m_i, Gm_imp, fg, sigma, n, p, u
      real(DP), dimension(NDIM) :: v, vimp
      real(DP), dimension(:), allocatable :: prob

      dv(:) = 0.0_DP
      tcell = 0
      lkicked = .false.
      if (pl%status(i) == INACTIVE) return
      if (pl%lipad_class(i) /= LIPAD_CLASS_TRACER) return

      associate(disk => self%disk, lp => self%lipad_param, r => pl%rh(:, i))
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
         Gm_t = param%GU * pl%mass_ps(i)
         m_t = pl%mass_ps(i)
         id_word = iand(int(pl%id(i), kind=I8B), 4294967295_I8B)

         ! The expected number of collisions with each size bin, from the state at the start of the step (as LIPAD does)
         allocate(prob(disk%nbin_s))
         prob(:) = 0.0_DP
         do k = disk%is_used_lo, min(is_t, disk%is_used_hi)
            if (disk%n0(ir, k) <= 0.0_DP) cycle
            ! Isolated populations do not cross orbits, so they do not collide
            if (disk%liso(ir, is_t) .and. disk%liso(ir, k)) cycle
            n = lipad_kernel_number_density(disk%n0(ir, k), z, disk%scale_height(ir, k))
            if (n <= 0.0_DP) cycle
            ! Encounter speed: the target's speed relative to a circular orbit, combined with the velocity dispersion of
            ! the size bin (rms of the radial, azimuthal and vertical epicyclic speeds)
            w = sqrt(0.625_DP * (disk%e_rms(ir, k) * vc)**2 + 0.5_DP * (sin(disk%inc_rms(ir, k)) * vc)**2 + vrel**2)
            Gm_imp = param%GU * (4 * PI / 3) * lp%density_ps * disk%radius_mean(ir, k)**3
            fg = lipad_kernel_focusing_factor(Gm_t, s_t, Gm_imp, disk%radius_mean(ir, k), rcyl, w, GMcb)
            sigma = lipad_kernel_cross_section_collision(s_t, disk%radius_mean(ir, k), disk%radius2_mean(ir, k), fg, &
                                                         disk%scale_height(ir, k))
            prob(k) = lipad_kernel_encounter_probability(n, sigma, w, dt)
         end do

         do k = disk%is_used_lo, min(is_t, disk%is_used_hi)
            if (prob(k) <= 0.0_DP) cycle
            if (prob(k) >= 1.0_DP) then
               ncol = int(min(prob(k) + 0.5_DP, real(NCOL_MAX, DP)))
            else
               bits = lipad_kernel_philox4x32(counter(k, 0), key)
               u = lipad_kernel_uniform53(bits(1), bits(2))
               ncol = merge(1, 0, u < prob(k))
            end if

            do c = 1, ncol
               bits = lipad_kernel_philox4x32(counter(k, c), key)
               u = lipad_kernel_uniform53(bits(1), bits(2))
               j = lipad_collide_draw_interloper(disk, pl, disk%cell(ir, k), i, s_t, rcyl, abs(z), sini, u)
               vr = v(1) * cphi + v(2) * sphi
               vp = v(2) * cphi - v(1) * sphi
               vz = v(3)
               if (j == 0) then
                  ! No other tracer of the cell reaches the target: it meets one of its own planetesimals, which is on the
                  ! same orbit at another phase, crossing the target's position moving inward or outward, upward or
                  ! downward (as LIPAD does)
                  vimp(1) = merge(vr, -vr, btest(bits(3), 0))
                  vimp(2) = vp
                  vimp(3) = merge(vz, -vz, btest(bits(4), 0))
                  m_i = m_t
               else
                  vimp(:) = lipad_collide_interloper_velocity(GMcb, pl%rh(:, j), pl%vh(:, j), cphi, sphi, rcyl, z, sini(j), &
                                                btest(bits(3), 0))
                  m_i = pl%mass_ps(j)
               end if
               ! Perfectly inelastic: the target takes the mass-weighted mean velocity, in cylindrical components
               vr = (m_t * vr + m_i * vimp(1)) / (m_t + m_i)
               vp = (m_t * vp + m_i * vimp(2)) / (m_t + m_i)
               vz = (m_t * vz + m_i * vimp(3)) / (m_t + m_i)
               v(:) = [vr * cphi - vp * sphi, vr * sphi + vp * cphi, vz]
            end do
         end do
      end associate

      dv(:) = v(:) - pl%vh(:, i)
      lkicked = any(dv(:) /= 0.0_DP)

      return

   contains

      pure function counter(k, c) result(ctr)
         !! Counter of the deviate for collision c of this target with size bin k (c = 0 decides whether one happens)
         implicit none
         integer(I4B), intent(in)   :: k, c
         integer(I8B), dimension(4) :: ctr

         ctr = [id_word, step_word, int(STREAM_COLLIDE, I8B) * 65536_I8B + int(k, I8B), int(c, I8B)]

         return
      end function counter

   end subroutine collide_one


   module function lipad_collide_draw_interloper(disk, pl, cell, i, s_t, rcyl, zabs, sini, u) result(j)
      !! author: David A. Minton
      !!
      !! Draws the tracer whose planetesimal a target meets, from the members of a disk cell other than the target. A member
      !! is chosen with probability proportional to the number of its planetesimals in the cell times \( (s_t + s_i)^2 \), the
      !! geometric cross-section of the pair. Members that never rise to the target's height (\( r \sin i < |z| \)) cannot
      !! meet it and are skipped, as in LIPAD (routine col_ran_vel_r).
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
      real(DP) :: wsum, target

      j = 0
      wsum = 0.0_DP
      do m = disk%cell_start(cell), disk%cell_start(cell + 1) - 1
         wsum = wsum + member_weight(m)
      end do
      if (wsum <= 0.0_DP) return

      target = u * wsum
      wsum = 0.0_DP
      do m = disk%cell_start(cell), disk%cell_start(cell + 1) - 1
         if (member_weight(m) <= 0.0_DP) cycle
         wsum = wsum + member_weight(m)
         j = disk%member(m)
         if (wsum >= target) exit
      end do

      return

   contains

      pure function member_weight(m) result(wt)
         implicit none
         integer(I4B), intent(in) :: m
         real(DP)                 :: wt
         integer(I4B) :: jj

         wt = 0.0_DP
         jj = disk%member(m)
         if (jj == i) return
         if (pl%status(jj) == INACTIVE) return
         if (rcyl * sini(jj) < zabs) return
         if (pl%mass_ps(jj) <= 0.0_DP) return
         wt = disk%member_frac(m) * (pl%mass(jj) / pl%mass_ps(jj)) * (s_t + pl%radius_ps(jj))**2

         return
      end function member_weight

   end function lipad_collide_draw_interloper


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
      !! Sine of the inclination of an orbit, from its angular momentum
      implicit none
      real(DP), dimension(NDIM), intent(in) :: r, v
      real(DP)                              :: sini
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

end submodule s_lipad_collide
