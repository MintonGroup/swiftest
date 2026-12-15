! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(lipad) s_lipad_stir
   !! author: David A. Minton
   !!
   !! Viscous stirring of tracers by gravitational encounters with planetesimals of their own size or larger.
   !!
   !! A planetesimal of a tracer meets the planetesimals of size bin k within an encounter radius of \( 2 r_H \), where
   !! \( r_H \) is the Hill radius of a planetesimal of mean mass in the bin. In a statistical step of length dt it has
   !! \( p = n \sigma w f_g \, dt \) such encounters, with n the number density of the bin at the tracer's position,
   !! \( \sigma \) the part of the encounter circle that the disk's thickness allows, w the encounter speed including the
   !! Keplerian shear across the circle, and \( f_g \) the gravitational focusing of the circle (Levison, Duncan & Thommes
   !! 2012, Section 2.1.3). As for collisions, the planetesimals of a tracer are alike, so p is applied to the tracer as a
   !! whole.
   !!
   !! For each encounter an interloper is chosen among five candidates drawn from the tracers crossing the cell, with
   !! probability proportional to \( w f_g \), and a point of closest approach is drawn in the encounter plane, outside
   !! the target's focused physical radius. Encounters slower than three Hill speeds of the bin are integrated numerically
   !! as a three-body problem with the Sun: both bodies are moved back along their Kepler orbits for \( 10 r_H / w \), the
   !! three bodies are integrated forward for twice as long, and the target is moved back along its new Kepler orbit to the
   !! time of closest approach. The change in its velocity there is applied to the tracer. Faster encounters use the
   !! impulse approximation for a two-body hyperbolic encounter.
   !!
   !! The z component of the angular momentum the targets gain is taken back from the tracers of the stirring bin and its
   !! neighbors in the same annulus (LIPAD routine lz_fix), so the operator conserves \( L_z \) exactly. The energy the
   !! stirring adds is booked to the ledger entry "viscous_stirring".
   !!
   !! Adapted from LIPAD routines col_disk, col_ran_vel, and vs_encounter (Levison, Duncan & Thommes 2012;
   !! swift_lipadBC.f), with these differences:
   !!
   !! - Interlopers are tracers crossing the cell now, with the velocity of their Kepler orbit at the target's longitude,
   !!   rather than entries of a history of cell crossings (see lipad_collide_interloper_velocity).
   !! - LIPAD gives the point of closest approach a random sign in each direction of the encounter plane only for the
   !!   integrated encounters. Here the impulse kicks get random signs too, so that their perpendicular kicks do not all
   !!   point to one side of the relative velocity.
   !! - The three-body encounter is integrated with a Bulirsch-Stoer integrator rather than SyMBA, to the end of the
   !!   interval rather than to the first step past it. An encounter that ends in a physical collision is drawn again with
   !!   a new point of closest approach, as in LIPAD.
   !! - Deviates come from the counter-based generator, keyed on (body, statistical half step, size bin, encounter, draw).
   !!
   !! Within a tracer's own size bin, impact parameters are limited from below by the spacing of the population
   !! (lipad_disk_find_isolation), and the bin does not stir it at all if that limit exceeds the encounter radius.
   !!
   !! Prototype limitation: the gas-coupled velocities LIPAD uses for bodies with short stopping times are not applied.
   use swiftest
   implicit none

   integer(I4B), parameter :: STREAM_STIR = 2
      !! Event stream of the random number counter for viscous stirring
   integer(I4B), parameter :: NVTRY = 5
      !! Number of candidate interlopers from which each encounter's interloper is chosen (LIPAD's NVTRY)
   integer(I4B), parameter :: NCOL_MAX = 1000
      !! Largest number of encounters applied to one tracer with one size bin in one step. When more are expected, the kicks
      !! of NCOL_MAX of them are scaled by the square root of the ratio, as for a random walk (as LIPAD does)
   integer(I4B), parameter :: NTRY_B = 1000
      !! Most trial points drawn for the point of closest approach of one encounter
   integer(I4B), parameter :: NTRY_ENC = 100
      !! Most new points of closest approach drawn when an integrated encounter ends in a physical collision
   real(DP),     parameter :: BHILL = 2.0_DP
      !! Encounter radius in Hill radii of the stirring bin (LIPAD's BHILL)
   real(DP),     parameter :: THILL = 1.0_DP
      !! The encounter circle is focused only if the disk is thicker than THILL Hill radii (LIPAD's THILL)
   real(DP),     parameter :: VHILLF = 3.0_DP
      !! Encounters slower than VHILLF Hill speeds are integrated numerically (LIPAD's VHILLF)
   real(DP),     parameter :: ZFAC = 1.0_DP
      !! Factor on the effective half-thickness of the encounter slab (LIPAD's ZFAC)
   real(DP),     parameter :: FACH = 10.0_DP
      !! An integrated encounter starts FACH Hill radii (of the pair) away, in units of the relative speed (LIPAD's FACH)
   real(DP),     parameter :: POPBIN_MIN = 1.9_DP
      !! A tracer of fewer planetesimals than this is not stirred by its own size bin (LIPAD's popbin limit)
   integer(I8B), parameter :: SUB_BITS = 1048576_I8B
      !! The last counter word is encounter * SUB_BITS + draw, so up to 2**20 draws per encounter

contains

   module subroutine lipad_stir_viscous_system(self, param, t, dt)
      !! author: David A. Minton
      !!
      !! Excites the random velocities of tracers through gravitational encounters with planetesimals of their own size or
      !! larger, over the interval dt. The disk field must reflect the tracers' orbits (it may predate the velocity changes
      !! of other operators in the same statistical step, as in LIPAD, which builds its field once per step).
      !!
      !! The encounters of each tracer are found against a snapshot of the state (gather phase, parallel over tracers), then
      !! the angular momentum is restored and all velocity changes applied together (serial), so the result does not depend
      !! on the order of the tracers or the number of threads.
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
      integer(I4B) :: i, k, npl
      integer(I8B) :: step_word
      integer(I8B), dimension(2) :: key
      real(DP), dimension(:,:), allocatable :: dv, dlzk
      real(DP), dimension(:),   allocatable :: sini, dlz
      integer(I4B), dimension(:), allocatable :: tir
      logical, dimension(:), allocatable :: lkicked

      if (dt <= 0.0_DP) return
      if (.not. self%lipad_param%lviscous_stirring) return

      select type(pl => self%pl)
      class is (lipad_pl)
         npl = pl%nbody
         if (npl == 0) return
         if (self%disk%nmember == 0) return

         key = self%lipad_param%rng_key
         step_word = self%rng_counter(param, t)
         allocate(dv(NDIM, npl), dlzk(self%disk%nbin_s, npl), sini(npl), tir(npl), lkicked(npl))

         do concurrent(i = 1:npl)
            sini(i) = lipad_collide_sine_inclination(pl%rh(:, i), pl%vh(:, i))
         end do

         !$omp parallel do default(shared) schedule(dynamic) private(i)
         do i = 1, npl
            call stir_one(self, pl, param, i, dt, key, step_word, sini, dv(:, i), tir(i), dlzk(:, i), lkicked(i))
         end do
         !$omp end parallel do

         if (.not. any(lkicked(1:npl))) return

         ! The change in the z component of angular momentum, charged to the cell of the stirring bin, whose planetesimals
         ! take the reaction (serial, so that the sums do not depend on the number of threads)
         allocate(dlz(self%disk%nbin_r * self%disk%nbin_s))
         dlz(:) = 0.0_DP
         do i = 1, npl
            if ((.not. lkicked(i)) .or. (tir(i) == 0)) cycle
            do k = 1, self%disk%nbin_s
               if (dlzk(k, i) /= 0.0_DP) dlz(self%disk%cell(tir(i), k)) = dlz(self%disk%cell(tir(i), k)) + dlzk(k, i)
            end do
         end do
         call lipad_collide_restore_lz(self%disk, pl, dlz, dv, lkicked)
         call self%apply_kicks(param, dv, lkicked, "viscous_stirring")
      end select

      return
   end subroutine lipad_stir_viscous_system


   subroutine stir_one(self, pl, param, i, dt, key, step_word, sini, dv, tir, dlzk, lkicked)
      !! author: David A. Minton
      !!
      !! Finds and applies the encounters of one tracer with the planetesimals of each size bin no smaller than its own,
      !! against the snapshot of the state, and returns the change in its velocity. Reads the state of other tracers but
      !! writes nothing shared, so it can run in parallel over tracers.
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
      integer(I8B), dimension(2), intent(in)  :: key
         !! Key of the random number generator
      integer(I8B),               intent(in)  :: step_word
         !! Counter word naming the statistical half step
      real(DP), dimension(:),     intent(in)  :: sini
         !! Sine of the inclination of each body
      real(DP), dimension(NDIM),  intent(out) :: dv
         !! Change in the target's heliocentric velocity
      integer(I4B),               intent(out) :: tir
         !! Annulus of the target (0 if it was not stirred)
      real(DP), dimension(:),     intent(out) :: dlzk
         !! Change in the z component of the target's angular momentum caused by each size bin
      logical,                    intent(out) :: lkicked
         !! .true. if the target's velocity changed
      ! Internals
      integer(I4B) :: ir, is_t, k, c, ncol, ncolu, iv, j, m, ndraw, ntab
      real(DP),     dimension(:), allocatable :: cumw
         !! Running weights of the members of cell (ir, k) that can meet the target, from which its interlopers are drawn
      integer(I4B), dimension(:), allocatable :: jmem
         !! Tracer of each entry of cumw
      integer(I8B) :: id_word
      integer(I8B), dimension(4) :: bits
      integer(I4B), dimension(NVTRY) :: jc
      real(DP), dimension(NDIM, NVTRY) :: vimp
      real(DP), dimension(NVTRY) :: wgt, wrel
      real(DP) :: GMcb, rcyl, cphi, sphi, z, zmax, vc, Gm_t, s_t, rh_t, Gm_bg, rhb, ruse, n, h, zheff, sigma, vshr, pvs
      real(DP) :: u, wsum, vrel, hor, bzmax, fg, bmin, bpo, bz, b, dvperp, dvpar, Gm_j, s_j
      real(DP), dimension(NDIM) :: vcyl, dvk, dvc, dvr, u1, u2, u3, dvenc
      logical :: lok, lbad

      dv(:) = 0.0_DP
      dlzk(:) = 0.0_DP
      tir = 0
      lkicked = .false.
      if (pl%status(i) == INACTIVE) return
      if (pl%lipad_class(i) /= LIPAD_CLASS_TRACER) return
      s_t = pl%radius_ps(i)
      if ((s_t <= 0.0_DP) .or. (pl%mass_ps(i) <= 0.0_DP)) return
      rcyl = hypot(pl%rh(1, i), pl%rh(2, i))
      if (rcyl <= 0.0_DP) return
      ir = self%disk%bin_r(rcyl)
      if (ir == 0) return
      is_t = self%disk%bin_s(s_t)
      tir = ir

      GMcb = self%cb%Gmass
      cphi = pl%rh(1, i) / rcyl
      sphi = pl%rh(2, i) / rcyl
      z = pl%rh(3, i)
      zmax = norm2(pl%rh(:, i)) * asin(min(sini(i), 1.0_DP))
      vc = sqrt(GMcb / rcyl)
      vcyl(:) = [pl%vh(1, i) * cphi + pl%vh(2, i) * sphi, pl%vh(2, i) * cphi - pl%vh(1, i) * sphi, pl%vh(3, i)]
      Gm_t = param%GU * pl%mass_ps(i)
      rh_t = lipad_kernel_hill_radius(rcyl, Gm_t, 0.0_DP, GMcb)
      id_word = iand(int(pl%id(i), kind=I8B), 4294967295_I8B)

      associate(disk => self%disk)
         do k = max(is_t, disk%is_used_lo), disk%is_used_hi
            if ((disk%n0(ir, k) <= 0.0_DP) .or. (disk%number(ir, k) <= 0.0_DP)) cycle
            Gm_bg = disk%Gmass(ir, k) / disk%number(ir, k)
            ! A tracer that is a single planetesimal is not stirred by its own bin
            if ((k == is_t) .and. (pl%Gmass(i) < POPBIN_MIN * Gm_bg)) cycle
            rhb = lipad_kernel_hill_radius(rcyl, Gm_bg, 0.0_DP, GMcb)
            ruse = BHILL * rhb
            ! Within its own population, a planetesimal does not meet others closer than their spacing allows
            if ((k == is_t) .and. (disk%bmin_iso(ir, k) > ruse)) cycle
            ! Size bins below LIPAD_RADIUS_COLLIDE_MIN do not stir (LIPAD's col_disk)
            if (disk%radius_mean(ir, k) < self%lipad_param%radius_collide_min) cycle
            h = disk%scale_height(ir, k)
            n = lipad_kernel_number_density(disk%n0(ir, k), z, h)
            if (n <= 0.0_DP) cycle
            zheff = ZFAC * (h + zmax)
            sigma = lipad_kernel_cross_section_scatter(ruse, zheff)
            vshr = ruse * vc / rcyl

            ! The expected number of encounters, averaged over NVTRY candidate interlopers, with the shear across the
            ! encounter circle included in the encounter speed. Every candidate drawn for this size bin comes from the same
            ! weights, so they are summed once here
            call lipad_collide_interloper_table(disk, pl, disk%cell(ir, k), i, s_t, rcyl, abs(z), sini, cumw, jmem, ntab)
            call draw_candidates(k, 0)
            if (jc(1) == 0) cycle
            pvs = 0.0_DP
            do iv = 1, NVTRY
               dvr(:) = vcyl(:) - vimp(:, iv)
               wrel(iv) = lipad_kernel_encounter_speed(dvr(1), dvr(3), dvr(2), vshr)
               pvs = pvs + n * wrel(iv) * sigma * circle_focusing(jc(iv), wrel(iv)) * dt / NVTRY
            end do
            if (pvs >= 1.0_DP) then
               ncol = int(min(pvs + 0.5_DP, 2.0e9_DP))
            else
               bits = lipad_kernel_philox4x32(counter(k, 0, NVTRY), key)
               u = lipad_kernel_uniform53(bits(1), bits(2))
               ncol = merge(1, 0, u < pvs)
            end if
            if (ncol == 0) cycle
            ncolu = min(ncol, NCOL_MAX)

            dvk(:) = 0.0_DP
            do c = 1, ncolu
               ! Choose the interloper among NVTRY candidates, in proportion to the flux w * f_g of each
               call draw_candidates(k, c)
               if (jc(1) == 0) cycle
               do iv = 1, NVTRY
                  wrel(iv) = norm2(vcyl(:) - vimp(:, iv))
                  wgt(iv) = wrel(iv) * circle_focusing(jc(iv), wrel(iv))
               end do
               wsum = sum(wgt(:))
               if (wsum <= 0.0_DP) cycle
               bits = lipad_kernel_philox4x32(counter(k, c, NVTRY), key)
               u = lipad_kernel_uniform53(bits(1), bits(2)) * wsum
               wsum = 0.0_DP
               do iv = 1, NVTRY
                  wsum = wsum + wgt(iv)
                  if (u < wsum) exit
               end do
               iv = min(iv, NVTRY)
               j = jc(iv)
               vrel = wrel(iv)
               if (vrel <= 0.0_DP) cycle
               dvr(:) = vcyl(:) - vimp(:, iv)
               Gm_j = param%GU * pl%mass_ps(j)
               s_j = pl%radius_ps(j)

               ! The encounter plane is limited to the disk's thickness, and the point of closest approach must lie outside
               ! the target's physical radius, focused
               hor = hypot(dvr(1), dvr(2))
               if (hor > 0.0_DP) then
                  bzmax = zheff * vrel / hor
               else
                  bzmax = huge(1.0_DP)
               end if
               fg = lipad_kernel_focusing_factor(Gm_t, s_t, Gm_j, s_j, rcyl, vrel, GMcb)
               bmin = s_t * sqrt(fg)
               if (k == is_t) bmin = max(bmin, self%disk%bmin_iso(ir, k))
               if (bmin >= ruse) cycle
               ndraw = NVTRY + 1
               call draw_impact_point(k, c, ndraw, bzmax, bmin, bpo, bz, lok)
               if (.not. lok) cycle

               if (vrel < VHILLF * rhb * vc / rcyl) then
                  ! Slow encounter: integrate it, drawing a new point of closest approach if the bodies collide
                  do m = 1, NTRY_ENC
                     call encounter_kick(GMcb, Gm_t, s_t, rh_t, rcyl, z, vcyl, Gm_j, s_j, rhb, vimp(:, iv), bpo, bz, &
                                         dvenc, lbad)
                     if (.not. lbad) exit
                     call draw_impact_point(k, c, ndraw, bzmax, bmin, bpo, bz, lok)
                     if (.not. lok) exit
                  end do
                  if (lbad) cycle
                  dvk(:) = dvk(:) + dvenc(:)
               else
                  ! Fast encounter: impulse approximation, with the deflection of the two-body hyperbola
                  u1(:) = dvr(:) / vrel
                  call encounter_plane(u1, u2, u3)
                  b = hypot(bpo, bz)
                  call lipad_kernel_impulse_kick(Gm_t, Gm_j, b, vrel, dvperp, dvpar)
                  dvk(:) = dvk(:) + dvperp * (bpo / b * u2(:) + bz / b * u3(:)) - dvpar * u1(:)
               end if
            end do
            if (ncolu < ncol) dvk(:) = dvk(:) * sqrt(real(ncol, DP) / ncolu)

            dvc(:) = [dvk(1) * cphi - dvk(2) * sphi, dvk(1) * sphi + dvk(2) * cphi, dvk(3)]
            dv(:) = dv(:) + dvc(:)
            dlzk(k) = pl%mass(i) * (pl%rh(1, i) * dvc(2) - pl%rh(2, i) * dvc(1))
         end do
      end associate

      lkicked = any(dv(:) /= 0.0_DP)

      return

   contains

      pure function counter(k, c, idraw) result(ctr)
         !! author: David A. Minton
         !!
         !! Counter of draw idraw of encounter c of this target with size bin k (c = 0: the expected number of encounters)
         implicit none
         integer(I4B), intent(in)   :: k, c, idraw
            !! Size bin, encounter number and draw number
         integer(I8B), dimension(4) :: ctr
            !! Philox counter for this draw

         ctr = [id_word, step_word, int(STREAM_STIR, I8B) * 65536_I8B + int(k, I8B), &
                int(c, I8B) * SUB_BITS + int(idraw, I8B)]

         return
      end function counter


      subroutine draw_candidates(k, c)
         !! author: David A. Minton
         !!
         !! Draws NVTRY candidate interlopers from the members of cell (ir, k), using the table of cumw, jmem and ntab built
         !! for that cell, with their velocities at the target. jc(1) is 0 if no member can meet the target
         implicit none
         integer(I4B), intent(in) :: k, c
            !! Size bin and encounter number (0 for the expected number of encounters)
         integer(I4B) :: iv

         do iv = 1, NVTRY
            bits = lipad_kernel_philox4x32(counter(k, c, iv - 1), key)
            u = lipad_kernel_uniform53(bits(1), bits(2))
            jc(iv) = lipad_collide_interloper_pick(cumw, jmem, ntab, u)
            if (jc(iv) == 0) return
            vimp(:, iv) = lipad_collide_interloper_velocity(GMcb, pl%rh(:, jc(iv)), pl%vh(:, jc(iv)), cphi, sphi, rcyl, &
                                                            z, sini(jc(iv)), btest(bits(3), 0))
         end do

         return
      end subroutine draw_candidates


      function circle_focusing(jj, w) result(fgc)
         !! author: David A. Minton
         !!
         !! Gravitational focusing of the encounter circle, applied only when the disk is thicker than THILL Hill radii
         implicit none
         integer(I4B), intent(in) :: jj
            !! Index of the interloper tracer
         real(DP),     intent(in) :: w
            !! Encounter speed
         real(DP)                 :: fgc
            !! Focusing factor of the encounter circle (1 if not applied)

         if ((zheff >= THILL * rhb) .and. (w > 0.0_DP)) then
            fgc = lipad_kernel_focusing_factor(Gm_t, ruse, param%GU * pl%mass_ps(jj), pl%radius_ps(jj), rcyl, w, GMcb)
         else
            fgc = 1.0_DP
         end if

         return
      end function circle_focusing


      subroutine draw_impact_point(k, c, ndraw, bzmax, bmin, bpo, bz, lok)
         !! author: David A. Minton
         !!
         !! Draws the point of closest approach uniformly in the allowed part of the encounter circle, with a random sign in
         !! each direction. ndraw is the next unused draw of this encounter
         implicit none
         integer(I4B), intent(in)    :: k, c
            !! Size bin and encounter number
         integer(I4B), intent(inout) :: ndraw
            !! Next unused draw of this encounter; advanced past the draws used
         real(DP),     intent(in)    :: bzmax, bmin
            !! Limit on the out-of-plane offset set by the disk's thickness, and the smallest allowed distance of closest
            !! approach
         real(DP),     intent(out)   :: bpo, bz
            !! Point of closest approach in the encounter plane, along its horizontal and its other axis
         logical,      intent(out)   :: lok
            !! .true. if a point was accepted within NTRY_B tries
         integer(I4B) :: itry

         lok = .false.
         do itry = 1, NTRY_B
            bits = lipad_kernel_philox4x32(counter(k, c, ndraw), key)
            ndraw = ndraw + 1
            bpo = lipad_kernel_uniform53(bits(1), bits(2)) * ruse
            bz = lipad_kernel_uniform53(bits(3), bits(4)) * ruse
            if (lipad_kernel_impact_accept(bpo, bz, ruse, bzmax, bmin)) then
               ! The lowest bits of the first and third words are not used by the uniform deviates
               if (btest(bits(1), 0)) bpo = -bpo
               if (btest(bits(3), 0)) bz = -bz
               lok = .true.
               return
            end if
         end do

         return
      end subroutine draw_impact_point

   end subroutine stir_one


   pure subroutine encounter_plane(u1, u2, u3)
      !! author: David A. Minton
      !!
      !! Unit vectors of the encounter plane perpendicular to the unit relative velocity u1: u2 is horizontal and u3 = u1 x u2
      implicit none
      real(DP), dimension(NDIM), intent(in)  :: u1
         !! Unit relative velocity
      real(DP), dimension(NDIM), intent(out) :: u2, u3
         !! Unit vectors spanning the encounter plane: u2 horizontal, u3 = u1 x u2
      real(DP) :: hor

      hor = hypot(u1(1), u1(2))
      if (hor > 0.0_DP) then
         u2(:) = [u1(2) / hor, -u1(1) / hor, 0.0_DP]
      else
         u2(:) = [1.0_DP, 0.0_DP, 0.0_DP]
      end if
      u3(:) = u1(:) .cross. u2(:)

      return
   end subroutine encounter_plane


   pure subroutine encounter_kick(GMcb, Gm0, rad0, rh0, po0, z0, v0, Gm1, rad1, rh1, v1, bpo, bz, dv, lbad)
      !! author: David A. Minton
      !!
      !! Velocity change of a target in a slow encounter with an interloper, integrated as a three-body problem with the
      !! central body. The target is at cylindrical distance po0 and height z0, at longitude zero, so that the cylindrical
      !! components of the velocities are Cartesian ones. The interloper is placed at (bpo, bz) in the plane perpendicular to
      !! the relative velocity. Both bodies are moved back along their Kepler orbits for \( t_s = 10 (r_{H0} + r_{H1}) / w \),
      !! the three bodies are integrated forward for \( 2 t_s \), and the target is moved back along its Kepler orbit by
      !! \( t_s \). Its new velocity, in cylindrical components at its new position, minus the old is the change applied.
      !! The vertical speed is first moved to the original height z0 along a vertical oscillation of the same amplitude.
      !!
      !! Adapted from LIPAD routine vs_encounter (Levison, Duncan & Thommes 2012; swift_lipadBC.f).
      implicit none
      ! Arguments
      real(DP),                  intent(in)  :: GMcb
         !! G * mass of the central body
      real(DP),                  intent(in)  :: Gm0, rad0, rh0
         !! G * mass, physical radius, and Hill radius of the target planetesimal
      real(DP),                  intent(in)  :: po0, z0
         !! Cylindrical distance and height of the target
      real(DP), dimension(NDIM), intent(in)  :: v0
         !! Radial, azimuthal, and vertical speed of the target
      real(DP),                  intent(in)  :: Gm1, rad1, rh1
         !! G * mass, physical radius, and Hill radius of the interloper planetesimal
      real(DP), dimension(NDIM), intent(in)  :: v1
         !! Radial, azimuthal, and vertical speed of the interloper at the target's position
      real(DP),                  intent(in)  :: bpo, bz
         !! Point of closest approach in the encounter plane, without focusing
      real(DP), dimension(NDIM), intent(out) :: dv
         !! Change in the target's radial, azimuthal, and vertical speed
      logical,                   intent(out) :: lbad
         !! .true. if the bodies collided or the integration failed; dv is then zero
      ! Internals
      real(DP), dimension(NDIM) :: x0, w0, x1, w1, u1, u2, u3
      real(DP) :: vrel, tstop, pof, cphi, sphi, zfreq2, vzcor2, vzcor
      integer(I4B) :: iflag0, iflag1

      dv(:) = 0.0_DP
      lbad = .true.
      vrel = norm2(v1(:) - v0(:))
      if (vrel <= 0.0_DP) return
      u1(:) = (v1(:) - v0(:)) / vrel
      call encounter_plane(u1, u2, u3)

      x0(:) = [po0, 0.0_DP, z0]
      w0(:) = v0(:)
      x1(:) = x0(:) + bpo * u2(:) + bz * u3(:)
      w1(:) = v1(:)
      tstop = (rh0 + rh1) * FACH / vrel

      ! Back along the Kepler orbits to the start of the encounter
      call swiftest_drift_one(GMcb + Gm0, x0(1), x0(2), x0(3), w0(1), w0(2), w0(3), -tstop, iflag0)
      call swiftest_drift_one(GMcb + Gm1, x1(1), x1(2), x1(3), w1(1), w1(2), w1(3), -tstop, iflag1)
      if ((iflag0 /= 0) .or. (iflag1 /= 0)) return

      call lipad_kernel_integrate_three_body(GMcb, Gm0, Gm1, rad0 + rad1, x0, w0, x1, w1, 2 * tstop, lbad)
      if (lbad) return

      ! Back along the target's new Kepler orbit to the time of closest approach
      call swiftest_drift_one(GMcb + Gm0, x0(1), x0(2), x0(3), w0(1), w0(2), w0(3), -tstop, iflag0)
      if (iflag0 /= 0) then
         lbad = .true.
         return
      end if

      pof = hypot(x0(1), x0(2))
      cphi = x0(1) / pof
      sphi = x0(2) / pof
      zfreq2 = GMcb / po0**3
      vzcor2 = w0(3)**2 + zfreq2 * (x0(3)**2 - z0**2)
      if (vzcor2 >= 0.0_DP) then
         vzcor = merge(sqrt(vzcor2), -sqrt(vzcor2), w0(3) > 0.0_DP)
      else
         vzcor = 0.0_DP
      end if

      dv(1) = w0(1) * cphi + w0(2) * sphi - v0(1)
      dv(2) = w0(2) * cphi - w0(1) * sphi - v0(2)
      dv(3) = vzcor - v0(3)

      return
   end subroutine encounter_kick


end submodule s_lipad_stir
