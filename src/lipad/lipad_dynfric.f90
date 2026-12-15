! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(lipad) s_lipad_dynfric
   !! author: David A. Minton
   !!
   !! Dynamical friction on tracers and sub-embryos from the planetesimals of the disk field.
   !!
   !! A body moving through a population of smaller planetesimals is decelerated relative to their mean flow, taken to be
   !! circular Keplerian motion, by the Chandrasekhar formula (lipad_kernel_dynfric_accel; Levison, Duncan & Thommes 2012,
   !! Eq. 10), with the shear-corrected encounter speed of lipad_kernel_dynfric_speed. Two kinds of body feel it here:
   !!
   !! - a tracer, from the size bins smaller than its own planetesimals (LIPAD routine col_disk); the friction acts on each
   !!   of its planetesimals, so the planetesimal's mass and radius are used;
   !! - a sub-embryo, from every size bin that at least LIPAD_DYNFRIC_NTRACER_MIN tracers cross (LIPAD routine
   !!   smem_dyfric). Sub-embryos and tracers do not feel each other's gravity in the N-body step, so this is how a
   !!   sub-embryo is cooled by the disk. Full embryos feel the tracers directly and need no friction.
   !!
   !! The friction of a size bin only acts while the body is hotter than energy equipartition with it: in the plane if its
   !! radial or azimuthal speed exceeds \( \sigma_r \sqrt{m_f / m} \), and vertically if its vertical speed amplitude
   !! exceeds \( \sigma_z \sqrt{m_f / m} \), so that large bodies are not cooled below the population that cools them.
   !!
   !! The decelerations of all bins are added and the velocity relative to the mean flow decays over the step as
   !! \( \exp(-a \, \delta t / v) \), which agrees with LIPAD's explicit step to first order but cannot overshoot. The change
   !! in the z component of angular momentum is taken back from the planetesimals of the bins that caused it, in proportion
   !! to their share of the deceleration (as LIPAD does for tracers through lz_fix), so the operator conserves \( L_z \). The
   !! energy removed is booked to the ledger entry "dynamical_friction".
   !!
   !! Differences from LIPAD: the field's dispersions come from its orbit-averaged rms eccentricity and inclination,
   !! \( \sigma_r = e_{rms} v_c / \sqrt{2} \) and \( \sigma_z = \sin(i_{rms}) v_c / \sqrt{2} \); LIPAD's smem_dyfric applies
   !! the running sum of the decelerations after each bin, which counts the first bins more than once; and it does not
   !! restore the angular momentum that sub-embryos lose.
   !!
   !! The mean flow is circular motion about the central body. With LIPAD_SELF_GRAVITY, for friction on a tracer, it is
   !! circular motion in the potential of the tracer disk as well, \( \sqrt{v_K^2 - a_r r} \), where \( a_r \) is the radial
   !! force of the tracers (lipad_pm_field_accel), as in LIPAD's col_disk. For friction on a sub-embryo it stays Keplerian;
   !! LIPAD's smem_dyfric uses the mean azimuthal velocity of each bin, or with its lvkep option the circular velocity in
   !! the potential of the embryos and sub-embryos.
   !!
   !! Short stopping times (LIPAD_SHORT_TSTOP): the mean flow of a size bin whose planetesimals move with the gas
   !! (lipad_disk_coupled) is their drift velocity in the gas (lipad_gas_bin_flow), as in LIPAD's col_disk and smem_dyfric,
   !! and such a bin exerts no friction if the encounter, of duration b_max / v, outlasts their stopping time (LIPAD's DFCUT
   !! test). Each bin k then pulls the body's velocity toward its own flow w_k at the rate c_k = a_k / |v - w_k|, so the
   !! velocity relaxes toward the rate-weighted flow \( \sum c_k w_k / \sum c_k \) at the rate \( \sum c_k \), the exact
   !! solution for rates held fixed over the step; with one flow this is the decay above.
   use swiftest
   implicit none

contains

   module subroutine lipad_dynfric_system(self, param, t, dt)
      !! author: David A. Minton
      !!
      !! Applies dynamical friction to tracers and sub-embryos over the interval dt. The decelerations are found against a
      !! snapshot of the state (parallel over bodies), then the angular momentum is restored and all velocity changes
      !! applied together (serial), so the result does not depend on the number of threads.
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
      real(DP), dimension(:,:), allocatable :: dv, dlzk
      real(DP), dimension(:),   allocatable :: dlz
      integer(I4B), dimension(:), allocatable :: tir
      logical, dimension(:), allocatable :: lkicked
      real(DP) :: fac

      if (dt <= 0.0_DP) return
      if (.not. self%lipad_param%ldynamical_friction) return
      fac = 0.0_DP
      if (self%lipad_param%lshort_tstop) fac = self%lipad_param%gas_factor(t)

      select type(pl => self%pl)
      class is (lipad_pl)
         npl = pl%nbody
         if (npl == 0) return
         if (self%disk%nmember == 0) return

         allocate(dv(NDIM, npl), dlzk(self%disk%nbin_s, npl), tir(npl), lkicked(npl))

         !$omp parallel do default(shared) schedule(dynamic) private(i)
         do i = 1, npl
            call dynfric_one(self, pl, param, i, dt, fac, dv(:, i), tir(i), dlzk(:, i), lkicked(i))
         end do
         !$omp end parallel do

         if (.not. any(lkicked(1:npl))) return

         allocate(dlz(self%disk%nbin_r * self%disk%nbin_s))
         dlz(:) = 0.0_DP
         do i = 1, npl
            if ((.not. lkicked(i)) .or. (tir(i) == 0)) cycle
            do k = 1, self%disk%nbin_s
               if (dlzk(k, i) /= 0.0_DP) dlz(self%disk%cell(tir(i), k)) = dlz(self%disk%cell(tir(i), k)) + dlzk(k, i)
            end do
         end do
         call lipad_collide_restore_lz(self%disk, pl, dlz, dv, lkicked)
         call self%apply_kicks(param, dv, lkicked, "dynamical_friction")
      end select

      return
   end subroutine lipad_dynfric_system


   subroutine dynfric_one(self, pl, param, i, dt, fac, dv, tir, dlzk, lkicked)
      !! author: David A. Minton
      !!
      !! Finds the dynamical friction on one body from the size bins of its annulus and returns the change in its velocity,
      !! with the change in its z angular momentum split among the bins in proportion to their deceleration. Writes nothing
      !! shared, so it can run in parallel over bodies.
      implicit none
      ! Arguments
      class(lipad_nbody_system),  target, intent(in)  :: self
         !! LIPAD nbody system object
      class(lipad_pl),            intent(in)  :: pl
         !! LIPAD massive body object
      class(swiftest_parameters), intent(in)  :: param
         !! Current run configuration parameters
      integer(I4B),               intent(in)  :: i
         !! Index of the body
      real(DP),                   intent(in)  :: dt
         !! Time interval
      real(DP),                   intent(in)  :: fac
         !! Gas density relative to its initial value, for the drift velocities of LIPAD_SHORT_TSTOP (0 if it is off)
      real(DP), dimension(NDIM),  intent(out) :: dv
         !! Change in the body's heliocentric velocity
      integer(I4B),               intent(out) :: tir
         !! Annulus of the body (0 if it feels no friction)
      real(DP), dimension(:),     intent(out) :: dlzk
         !! Change in the z component of the body's angular momentum caused by each size bin
      logical,                    intent(out) :: lkicked
         !! .true. if the body's velocity changed
      ! Internals
      integer(I4B) :: ir, k, khi
      real(DP) :: GMcb, rcyl, cphi, sphi, vc, vmean, omega, Gm_t, s_t, hill, vr, vp, vz, vrel, vz_amp, sini
      real(DP) :: Gm_f, s_f, n, h, sigr, sigz, sigrms, vcor, sigma, bmax, ak, a_h, a_z, fac_h, fac_z, dlz_tot, wsum
      real(DP), dimension(NDIM) :: dvc
      real(DP), dimension(:), allocatable :: ak_all
      logical :: ltracer, lhot_h, lhot_z, lcoupled, lany_coupled, lbondi_t, latm
      real(DP) :: s_k, wenc
      real(DP) :: vr0, vphi0, wr, wphi, ur, up, uk, vrel_c, ck, c_h, c_z, sum_wr, sum_wp, vflow_phi, vflow_r

      dv(:) = 0.0_DP
      dlzk(:) = 0.0_DP
      tir = 0
      lkicked = .false.
      if (pl%status(i) == INACTIVE) return
      select case(pl%lipad_class(i))
      case(LIPAD_CLASS_TRACER)
         ltracer = .true.
         if ((pl%radius_ps(i) <= 0.0_DP) .or. (pl%mass_ps(i) <= 0.0_DP)) return
         ! Planetesimals below LIPAD_RADIUS_COLLIDE_MIN feel no friction (LIPAD's col_disk)
         if (pl%radius_ps(i) < self%lipad_param%radius_collide_min) return
         Gm_t = param%GU * pl%mass_ps(i)
         s_t = pl%radius_ps(i)
      case(LIPAD_CLASS_SUBEMBRYO)
         ltracer = .false.
         Gm_t = pl%Gmass(i)
         s_t = pl%radius(i)
      case default
         return
      end select

      rcyl = hypot(pl%rh(1, i), pl%rh(2, i))
      if (rcyl <= 0.0_DP) return
      ir = self%disk%bin_r(rcyl)
      if (ir == 0) return

      GMcb = self%cb%Gmass
      cphi = pl%rh(1, i) / rcyl
      sphi = pl%rh(2, i) / rcyl
      vc = sqrt(GMcb / rcyl)
      omega = vc / rcyl
      hill = (Gm_t / (3 * GMcb))**THIRD
      ! Velocity relative to the mean flow of the field: circular motion, in the potential of the central body and, for a
      ! tracer with self-gravity on, of the tracer disk as well (LIPAD's col_disk)
      vmean = vc
      if (ltracer .and. self%lipad_param%lself_gravity) &
         vmean = sqrt(max(vc**2 - lipad_pm_field_accel(self%pm, rcyl) * rcyl, 0.0_DP))
      vr = pl%vh(1, i) * cphi + pl%vh(2, i) * sphi
      vp = pl%vh(2, i) * cphi - pl%vh(1, i) * sphi - vmean
      vz = pl%vh(3, i)
      vrel = sqrt(vr**2 + vp**2 + vz**2)
      vr0 = vr
      vphi0 = vp + vmean
      ! Speed relative to circular motion, by which LIPAD times an encounter with planetesimals that move with the gas
      vrel_c = sqrt(vr0**2 + (vphi0 - vc)**2 + vz**2)
      lany_coupled = .false.
      c_h = 0.0_DP
      c_z = 0.0_DP
      sum_wr = 0.0_DP
      sum_wp = 0.0_DP
      sini = lipad_collide_sine_inclination(pl%rh(:, i), pl%vh(:, i))
      vz_amp = vc * sini

      associate(disk => self%disk, lp => self%lipad_param)
         lbondi_t = ltracer .and. lp%lbondi .and. disk%lflow .and. (lp%radius_bondi_min > 0.0_DP) &
                    .and. (s_t >= lp%radius_bondi_min)
         if (ltracer) then
            khi = min(disk%bin_s(s_t) - 1, disk%is_used_hi)  ! strictly smaller planetesimals
         else
            khi = disk%is_used_hi
         end if
         allocate(ak_all(disk%nbin_s))
         ak_all(:) = 0.0_DP
         a_h = 0.0_DP
         a_z = 0.0_DP
         do k = disk%is_used_lo, khi
            if ((disk%n0(ir, k) <= 0.0_DP) .or. (disk%number(ir, k) <= 0.0_DP)) cycle
            if ((.not. ltracer) .and. (disk%ntracer(ir, k) < self%lipad_param%dynfric_ntracer_min)) cycle
            ! Size bins below LIPAD_RADIUS_COLLIDE_MIN act on tracers only with LIPAD_PEBBLE_FRICTION (LIPAD's ldyfrict)
            if (ltracer .and. (.not. lp%lpebble_friction) .and. (disk%radius_mean(ir, k) <= lp%radius_collide_min)) cycle
            h = disk%scale_height(ir, k)
            n = lipad_kernel_number_density(disk%n0(ir, k), pl%rh(3, i), h)
            if (n <= 0.0_DP) cycle
            Gm_f = disk%Gmass(ir, k) / disk%number(ir, k)
            s_f = disk%radius_mean(ir, k)
            sigr = disk%e_rms(ir, k) * vc / sqrt(2.0_DP)
            sigz = sin(disk%inc_rms(ir, k)) * vc / sqrt(2.0_DP)
            sigrms = sqrt((2 * sigr**2 + sigz**2) / 3)

            ! Mean flow of the bin: circular motion, or the drift velocity in the gas of planetesimals of its size if they
            ! move with the gas (LIPAD's bondi_getLocVc_1)
            lcoupled = disk%coupled(ir, k)
            if (lcoupled) then
               call lipad_gas_bin_flow(self%lipad_param, GMcb, fac, rcyl, 0.625_DP * (disk%e_rms(ir, k) * vc)**2, &
                                       0.5_DP * (sin(disk%inc_rms(ir, k)) * vc)**2, s_f, self%lipad_param%density_ps, &
                                       vflow_phi, vflow_r)
               wphi = vflow_phi
               if (ltracer .and. self%lipad_param%lself_gravity) &
                  wphi = sqrt(max(vflow_phi**2 - lipad_pm_field_accel(self%pm, rcyl) * rcyl, 0.0_DP))
               wr = vflow_r
               ur = vr0 - wr
               up = vphi0 - wphi
               uk = sqrt(ur**2 + up**2 + vz**2)
               if (uk <= 0.0_DP) cycle
            else
               wphi = vmean
               wr = 0.0_DP
               ur = vr
               up = vp
               uk = vrel
               if (uk <= 0.0_DP) cycle
            end if

            ! Only while hotter than equipartition with this bin
            lhot_h = (abs(ur) > sigr * sqrt(Gm_f / Gm_t)) .or. (abs(up) > sigr * sqrt(Gm_f / Gm_t))
            lhot_z = (vz_amp > sigz * sqrt(Gm_f / Gm_t))
            if (ltracer) lhot_h = lhot_h .or. lhot_z
            if (.not. (lhot_h .or. lhot_z)) cycle

            bmax = max(h, uk / omega)
            ! Planetesimals that return to the gas flow faster than an encounter lasts exert no friction (LIPAD's DFCUT
            ! test; LIPAD times the encounter of a tracer by its speed relative to circular motion)
            if (lcoupled) then
               if (ltracer) then
                  if (bmax / vrel_c > disk%taus_mean(ir, k) / omega) cycle
               else
                  if (bmax / uk > disk%taus_mean(ir, k) / omega) cycle
               end if
            end if
            vcor = lipad_kernel_dynfric_speed(uk, wphi, hill, sigr)
            sigma = max(vc * hill, sigrms)
            ! The smallest impact parameter is set by the capture radius, which the gas enlarges for a large tracer
            ! (LIPAD_BONDI_RADIUS_MIN), from the encounter speed of the collision operator
            s_k = s_t
            if (lbondi_t) then
               if (lcoupled) then
                  wenc = sqrt(disk%vdisp(ir, k)**2 + (vr0 - disk%vr_mean(ir, k))**2 &
                              + (vphi0 - vc * (1.0_DP + disk%eta_mean(ir, k)))**2 &
                              + (vz - sign(1.0_DP, pl%rh(3, i)) * disk%vz_mean(ir, k))**2)
               else
                  wenc = sqrt(0.625_DP * (disk%e_rms(ir, k) * vc)**2 + 0.5_DP * (sin(disk%inc_rms(ir, k)) * vc)**2 &
                              + vrel_c**2)
               end if
               call lipad_collide_bondi_radius_tracer(disk, ir, k, GMcb, rcyl, vr0, vphi0, vz, pl%rh(3, i), Gm_t, s_t, &
                                                      wenc, s_k, latm)
            end if
            ak = lipad_kernel_dynfric_accel(Gm_t, s_k, Gm_f, s_f, n, uk, vcor, sigma, bmax)
            if (ak <= 0.0_DP) cycle
            ak_all(k) = ak
            if (lhot_h) a_h = a_h + ak
            if (lhot_z) a_z = a_z + ak
            ! Relaxation rate toward this bin's mean flow, and the rate-weighted flow
            ck = ak / uk
            if (lcoupled) lany_coupled = .true.
            if (lhot_h) then
               c_h = c_h + ck
               sum_wr = sum_wr + ck * wr
               sum_wp = sum_wp + ck * wphi
            end if
            if (lhot_z) c_z = c_z + ck
         end do

         if ((a_h <= 0.0_DP) .and. (a_z <= 0.0_DP)) return
         tir = ir

         if (lany_coupled) then
            ! Several mean flows: each bin k pulls the velocity toward its own flow w_k at the rate c_k = a_k / |v - w_k|,
            ! so the velocity relaxes toward the rate-weighted flow sum(c_k w_k) / sum(c_k) at the rate sum(c_k)
            if (c_h > 0.0_DP) then
               fac_h = exp(-c_h * dt)
               vr = sum_wr / c_h + (vr0 - sum_wr / c_h) * fac_h
               vp = sum_wp / c_h + (vphi0 - sum_wp / c_h) * fac_h - vmean
            end if
            vz = vz * exp(-c_z * dt)
         else
            ! The velocity relative to the mean flow decays exponentially over the step
            fac_h = exp(-a_h * dt / vrel)
            fac_z = exp(-a_z * dt / vrel)
            vr = vr * fac_h
            vp = vp * fac_h
            vz = vz * fac_z
         end if
         dvc(1) = vr * cphi - (vp + vmean) * sphi - pl%vh(1, i)
         dvc(2) = vr * sphi + (vp + vmean) * cphi - pl%vh(2, i)
         dvc(3) = vz - pl%vh(3, i)
         dv(:) = dvc(:)

         dlz_tot = pl%mass(i) * (pl%rh(1, i) * dvc(2) - pl%rh(2, i) * dvc(1))
         wsum = sum(ak_all(:))
         if (wsum > 0.0_DP) dlzk(:) = dlz_tot * ak_all(:) / wsum
      end associate

      lkicked = any(dv(:) /= 0.0_DP)

      return
   end subroutine dynfric_one

end submodule s_lipad_dynfric
