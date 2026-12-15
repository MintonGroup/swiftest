! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(lipad) s_lipad_gas
   !! author: David A. Minton
   !!
   !! Operators that couple the bodies of a LIPAD run to the nebular gas disk.
   !!
   !! The gas disk is the power-law nebula of Hayashi et al. (1985) used by LIPAD (Levison, Duncan & Thommes 2012,
   !! Section 2.4): the midplane density falls off as \( r^{-\alpha} \), the vertical profile is \( \exp(-z^2/z_s^2) \) with
   !! a flared scale height \( z_s \propto r^f \), the gas is isothermal in z with a sound speed set by z_s, and it orbits
   !! at \( v_K (1 - \eta) \) because of its pressure support. Its density decays in time on an e-folding time, optionally
   !! followed by a linear ramp down to zero.
   !!
   !! Gas drag is integrated in one of three ways, chosen for each body at each statistical step from its stopping time
   !! t_s (lipad_gas_set_drag_regimes_system):
   !!
   !! 1. t_s of at least LIPAD_DRAG_TS_SPLIT statistical steps: drag acts in the statistical step, outside the symplectic
   !!    N-body map (lipad_gas_drag_system). This covers planetesimals in most runs.
   !! 2. Shorter t_s: drag acts inside the Kepler drift of the N-body step, which is split into substeps of at most an 
   !!    eighth of a stopping time with drag applied between them (lipad_gas_drift_pl). LIPAD does the same in 
   !!    drift_one_drag. The number of substeps per step is at most 8 / LIPAD_DRAG_TS_TERMINAL.
   !! 3. t_s below LIPAD_DRAG_TS_TERMINAL N-body steps: the body no longer follows a Kepler orbit but moves with the gas
   !!    at its terminal drift velocity (lipad_gas_drift_pl). Substeps would then be too many.
   !!
   !! Splitting drag from the orbital motion over a step longer than t_s would reset a body to the gas velocity each
   !! step and let it fall freely in between, so that it drifts inward and settles at rates set by the step rather than
   !! by t_s. Regimes 2 and 3 avoid this.
   !!
   !! The default thresholds were chosen by comparing single tracers of 30 microns to 15 m, in a gas disk ten times
   !! denser than the Hayashi nebula, against accurate integrations of gravity plus drag: with dt = 0.01 y and three
   !! N-body steps per statistical step, the semimajor axis after 10 y is within 4e-5 AU in every regime. The terminal 
   !! velocity approximation is first order in the Stokes number, so it is not used above Omega t_s ~ 0.003 (at 1 AU).
   !!
   !! References:
   !!
   !!    Nakagawa, Y., Sekiya, M., Hayashi, C., 1986. Settling and growth of dust particles in a laminar phase of a
   !!       low-mass solar nebula. Icarus 67, 375-390.
   !!
   !!    Youdin, A.N., Goodman, J., 2005. Streaming instabilities in protoplanetary disks. ApJ 620, 459-469.
   !!
   !!    Laibe, G., Price, D.J., 2014. Dusty gas with one fluid. MNRAS 440, 2136-2146.
   !!
   !! Adapted from LIPAD routines a_drag1, dragcoef, and drift_one_drag (Levison, Duncan & Thommes 2012; swift_lipadBC.f).
   use swiftest
   integer(I4B), parameter :: STREAM_TURB_STAT  = 7
      !! Event stream of the random number counter for turbulent kicks in the statistical step
   integer(I4B), parameter :: STREAM_TURB_DRIFT = 8
      !! Event stream of the random number counter for turbulent kicks within the drift

contains

   pure subroutine gas_local(gas, GMcb, fac, rh, rho_g, cs, mfp, vgas, lvalid, eta_out)
      !! author: David A. Minton
      !!
      !! Local state of the gas at a heliocentric position. lvalid is false outside the gas disk, in a gap, or where it has no
      !! gas.
      !!
      !! A body that opens a gap sits in its own gap, so it feels no drag, as in LIPAD. LIPAD also knows which body opened
      !! each gap and exempts that body even if it has moved out of the gap since the gaps were found; here only the 
      !! position counts, which differs only for a body whose radial excursion exceeds the half-width of its own gap.
      implicit none
      type(lipad_parameters),    intent(in)  :: gas
         !! LIPAD parameters, which hold the gas disk model
      real(DP),                  intent(in)  :: GMcb
         !! G * mass of the central body
      real(DP),                  intent(in)  :: fac
         !! Gas density relative to its initial value
      real(DP), dimension(NDIM), intent(in)  :: rh
         !! Heliocentric position
      real(DP),                  intent(out) :: rho_g
         !! Gas density
      real(DP),                  intent(out) :: cs
         !! Adiabatic sound speed
      real(DP),                  intent(out) :: mfp
         !! Mean free path of the gas molecules
      real(DP), dimension(NDIM), intent(out) :: vgas
         !! Heliocentric velocity of the gas
      logical,                   intent(out) :: lvalid
         !! True if there is gas at rh
      real(DP), optional,        intent(out) :: eta_out
         !! Pressure-support parameter of the gas at rh
      real(DP) :: rcyl, zs, eta
      integer(I4B) :: k

      lvalid = .false.
      rho_g = 0.0_DP; cs = 0.0_DP; mfp = 0.0_DP; vgas(:) = 0.0_DP
      if (present(eta_out)) eta_out = 0.0_DP
      rcyl = sqrt(rh(1)**2 + rh(2)**2)
      if ((rcyl < gas%gas_rin) .or. (rcyl > gas%gas_rout) .or. (rcyl <= 0.0_DP)) return
      ! No gas in a gap (LIPAD's gaps_test)
      do k = 1, gas%gaps%n
         if ((rcyl > gas%gaps%rin(k)) .and. (rcyl < gas%gaps%rout(k))) return
      end do
      zs = lipad_kernel_gas_scale_height(gas%gas_scale_height0, rcyl, gas%gas_r_ref, gas%gas_flare)
      rho_g = fac * lipad_kernel_gas_density(gas%gas_density0, rcyl, rh(3), gas%gas_r_ref, gas%gas_density_index, zs)
      if (rho_g <= 0.0_DP) return

      ! Isothermal sound speed zs * Omega / sqrt(2) in the exp(-z**2/zs**2) convention; the Mach number uses the
      ! adiabatic sound speed, as LIPAD's dragcoef does
      cs = sqrt(0.5_DP * gas%gas_gamma * GMcb / rcyl) * zs / rcyl
      ! Pressure support of an isothermal disk with T ~ r**(2 f - 3), so that P ~ r**(2 f - 3 - alpha)
      eta = lipad_kernel_gas_eta(zs / (sqrt(2.0_DP) * rcyl), 2 * gas%gas_flare - 3.0_DP - gas%gas_density_index)
      ! Reversed pressure gradient just outside a gap (LIPAD's gaps_replu)
      if (gas%lgaps_repulsive .and. (gas%gaps%n > 0)) then
         eta = eta * minval(lipad_kernel_gas_gap_eta_factor(rcyl, gas%gaps%rout(1:gas%gaps%n), gas%gaps%rrepul(1:gas%gaps%n)))
      end if
      vgas(:) = lipad_kernel_gas_velocity(rh, GMcb, eta)
      if (present(eta_out)) eta_out = eta
      mfp = gas%gas_mfp_coef / rho_g
      lvalid = .true.

      return
   end subroutine gas_local


   pure subroutine body_size(pl, i, s, rho_p, lvalid)
      !! author: David A. Minton
      !!
      !! Radius and bulk density of what feels the drag: one planetesimal of a tracer, or the whole body otherwise
      implicit none
      class(lipad_pl), intent(in)  :: pl
         !! LIPAD massive body object
      integer(I4B),    intent(in)  :: i
         !! Index of the body
      real(DP),        intent(out) :: s
         !! Radius
      real(DP),        intent(out) :: rho_p
         !! Bulk density
      logical,         intent(out) :: lvalid
         !! True if the body has a size
      real(DP) :: mps

      select case(pl%lipad_class(i))
      case(LIPAD_CLASS_TRACER, LIPAD_CLASS_DUST)
         s = pl%radius_ps(i)
         mps = pl%mass_ps(i) - pl%mass_ps_comp(i)
      case default
         s = pl%radius(i)
         mps = pl%mass(i)
      end select
      lvalid = (s > 0.0_DP) .and. (mps > 0.0_DP)
      rho_p = 0.0_DP
      if (lvalid) rho_p = 3 * mps / (4 * PI * s**3)

      return
   end subroutine body_size


   pure function relax_factor(gas, rho_g, cs, mfp, s, rho_p, umag0, dt) result(f)
      !! author: David A. Minton
      !!
      !! Factor by which drag reduces the speed umag0 of a body relative to the gas over dt, with the gas state fixed.
      !! Integrates \( du/dt = -u / t_s(u) \) on substeps no longer than the stopping time with the update
      !! \( u \leftarrow u \exp(-h / t_s(u_{1/2})) \), where \( u_{1/2} = u \exp(-h / 2 t_s(u)) \) estimates u at the
      !! middle of the substep: second-order accurate, exact for constant t_s, and stable and monotone for any t_s.
      implicit none
      type(lipad_parameters), intent(in) :: gas
         !! LIPAD parameters, which hold the gas disk model
      real(DP),               intent(in) :: rho_g, cs, mfp
         !! Gas density, sound speed, and mean free path
      real(DP),               intent(in) :: s, rho_p
         !! Radius and bulk density of the body
      real(DP),               intent(in) :: umag0
         !! Initial speed relative to the gas
      real(DP),               intent(in) :: dt
         !! Time interval
      real(DP)                           :: f
         !! Final over initial relative speed
      integer(I4B), parameter :: NSUB_MAX = 64
         !! Largest number of substeps: beyond it, the stopping time is so short that the body ends at the gas velocity
      real(DP) :: umag, rate, h, tleft

      f = 1.0_DP
      if ((umag0 <= 0.0_DP) .or. (dt <= 0.0_DP)) return
      umag = umag0
      tleft = dt
      do while (tleft > 0.0_DP)
         rate = lipad_kernel_gas_drag_rate(umag, rho_g, cs, mfp, s, rho_p, gas%gas_gamma)
         if (rate <= 0.0_DP) exit
         h = min(tleft, max(1.0_DP / rate, dt / NSUB_MAX))
         rate = lipad_kernel_gas_drag_rate(umag * exp(-0.5_DP * rate * h), rho_g, cs, mfp, s, rho_p, gas%gas_gamma)
         umag = umag * exp(-rate * h)
         tleft = tleft - h
      end do
      f = umag / umag0

      return
   end function relax_factor


   module subroutine lipad_gas_set_drag_regimes_system(self, param, t)
      !! author: David A. Minton
      !!
      !! Chooses how gas drag is integrated for each body over the next statistical step, from its stopping time t_s at
      !! its current speed relative to the gas (see the description of this submodule):
      !!
      !! - LIPAD_DRAG_SPLIT if t_s is at least LIPAD_DRAG_TS_SPLIT statistical steps, and for all embryos and sub-embryos;
      !! - LIPAD_DRAG_TERMINAL if t_s is below LIPAD_DRAG_TS_TERMINAL N-body steps and the Stokes number Omega t_s is
      !!   below 0.1, where the terminal velocity approximation holds;
      !! - LIPAD_DRAG_SUBCYCLE otherwise.
      !!
      !! Bodies where there is no gas use LIPAD_DRAG_SPLIT, which then does nothing.
      implicit none
      ! Arguments
      class(lipad_nbody_system),  target, intent(inout) :: self
         !! LIPAD nbody system object
      class(swiftest_parameters), intent(in)    :: param
         !! Current run configuration parameters
      real(DP),                   intent(in)    :: t
         !! Simulation time
      ! Internals
      real(DP), parameter :: STOKES_TERMINAL_MAX = 0.1_DP
         !! Largest Stokes number for the terminal velocity approximation
      integer(I4B) :: i, npl
      real(DP) :: fac, GMcb, dt_stat, rho_g, cs, mfp, s, rho_p, rate, ts, omega
      real(DP), dimension(NDIM) :: vgas
      logical :: lgas, lsize
      type(lipad_parameters) :: gas

      select type(pl => self%pl)
      class is (lipad_pl)
         npl = pl%nbody
         if (npl == 0) return
         pl%drag_regime(1:npl) = LIPAD_DRAG_SPLIT
         if (.not. self%lipad_param%lgas_drag) return
         fac = self%lipad_param%gas_factor(t)
         if (fac <= 0.0_DP) return

         gas = self%lipad_param
         GMcb = self%cb%Gmass
         dt_stat = gas%nstat_ratio * param%dt
         !$omp parallel do default(shared) schedule(static) &
         !$omp private(i, rho_g, cs, mfp, vgas, lgas, s, rho_p, lsize, rate, ts, omega)
         do i = 1, npl
            if (pl%status(i) == INACTIVE) cycle
            if ((pl%lipad_class(i) /= LIPAD_CLASS_TRACER) .and. (pl%lipad_class(i) /= LIPAD_CLASS_DUST)) cycle
            call gas_local(gas, GMcb, fac, pl%rh(:, i), rho_g, cs, mfp, vgas, lgas)
            if (.not. lgas) cycle
            call body_size(pl, i, s, rho_p, lsize)
            if (.not. lsize) cycle
            rate = lipad_kernel_gas_drag_rate(norm2(pl%vh(:, i) - vgas(:)), rho_g, cs, mfp, s, rho_p, gas%gas_gamma)
            if (rate <= 0.0_DP) cycle
            ts = 1.0_DP / rate
            omega = sqrt(GMcb / norm2(pl%rh(:, i))**3)
            if (ts >= gas%drag_ts_split * dt_stat) then
               pl%drag_regime(i) = LIPAD_DRAG_SPLIT
            else if ((ts < gas%drag_ts_terminal * param%dt) .and. (omega * ts < STOKES_TERMINAL_MAX)) then
               pl%drag_regime(i) = LIPAD_DRAG_TERMINAL
            else
               pl%drag_regime(i) = LIPAD_DRAG_SUBCYCLE
            end if
         end do
         !$omp end parallel do
      end select

      return
   end subroutine lipad_gas_set_drag_regimes_system


   pure module subroutine lipad_gas_flow(lp, GMcb, fac, rh, vh, s, rho_p, tstop, vphi, vr)
      !! author: David A. Minton
      !!
      !! Stopping time of a body at a given position and velocity, and the azimuthal and radial velocity of the steady
      !! drift of such a body through the gas (lipad_kernel_gas_drift_velocity). The stopping time is that of the drag law
      !! of lipad_kernel_gas_drag_rate at the body's speed relative to the gas. Where there is no gas, the stopping time is
      !! LIPAD_TSTOP_NONE and the drift is circular Keplerian motion at the distance from the z axis.
      !!
      !! Adapted from Hal Levison's LIPAD routines bondi_getAll_1 and bondi_getVTs_1 (Levison, Duncan & Thommes 2012;
      !! swift_lipadBC.f).
      implicit none
      ! Arguments
      type(lipad_parameters),    intent(in)  :: lp
         !! LIPAD parameters, which hold the gas disk model
      real(DP),                  intent(in)  :: GMcb
         !! G * mass of the central body
      real(DP),                  intent(in)  :: fac
         !! Gas density relative to its initial value
      real(DP), dimension(NDIM), intent(in)  :: rh, vh
         !! Heliocentric position and velocity of the body
      real(DP),                  intent(in)  :: s, rho_p
         !! Radius and bulk density of the body
      real(DP),                  intent(out) :: tstop
         !! Stopping time (LIPAD_TSTOP_NONE where there is no gas)
      real(DP),                  intent(out) :: vphi, vr
         !! Azimuthal and radial velocity of the steady drift of such bodies in the gas
      ! Internals
      real(DP) :: rcyl, rho_g, cs, mfp, eta, rate
      real(DP), dimension(NDIM) :: vgas
      logical :: lgas

      rcyl = hypot(rh(1), rh(2))
      tstop = LIPAD_TSTOP_NONE
      vr = 0.0_DP
      vphi = 0.0_DP
      if (rcyl <= 0.0_DP) return
      vphi = sqrt(GMcb / rcyl)
      if (fac <= 0.0_DP) return
      call gas_local(lp, GMcb, fac, rh, rho_g, cs, mfp, vgas, lgas, eta)
      if (.not. lgas) return
      rate = lipad_kernel_gas_drag_rate(norm2(vh(:) - vgas(:)), rho_g, cs, mfp, s, rho_p, lp%gas_gamma)
      if (rate <= 1.0_DP / LIPAD_TSTOP_NONE) return
      tstop = 1.0_DP / rate
      call lipad_kernel_gas_drift_velocity(sqrt(GMcb / norm2(rh)), rcyl, eta, tstop, vphi, vr)

      return
   end subroutine lipad_gas_flow


   pure module subroutine lipad_gas_bin_flow(lp, GMcb, fac, rcyl, hvel2, vvel2, s, rho_p, vphi, vr)
      !! author: David A. Minton
      !!
      !! Drift velocity through the gas of the planetesimals of a size bin, from their mean square random speeds. The
      !! random speeds are taken relative to the drift itself, which is not known in advance, so, as LIPAD does, the
      !! stopping time is first found for a body whose azimuthal velocity is the Keplerian speed plus the horizontal random
      !! speed, and then again with the drift velocity this gives in place of the Keplerian speed.
      !!
      !! Adapted from Hal Levison's LIPAD routine bondi_getLocVc_1 (Levison, Duncan & Thommes 2012; swift_lipadBC.f).
      implicit none
      ! Arguments
      type(lipad_parameters), intent(in)  :: lp
         !! LIPAD parameters, which hold the gas disk model
      real(DP),               intent(in)  :: GMcb
         !! G * mass of the central body
      real(DP),               intent(in)  :: fac
         !! Gas density relative to its initial value
      real(DP),               intent(in)  :: rcyl
         !! Distance from the central body, in the midplane
      real(DP),               intent(in)  :: hvel2, vvel2
         !! Mean square horizontal and vertical random speeds of the size bin
      real(DP),               intent(in)  :: s, rho_p
         !! Radius and bulk density of the bin's planetesimals
      real(DP),               intent(out) :: vphi, vr
         !! Azimuthal and radial velocity of the steady drift of the bin's planetesimals in the gas
      ! Internals
      real(DP) :: vh1, tstop
      real(DP), dimension(NDIM) :: rh, vh

      rh(:) = [rcyl, 0.0_DP, 0.0_DP]
      vh1 = sqrt(0.5_DP * hvel2)
      vh(:) = [vh1, vh1 + sqrt(GMcb / rcyl), sqrt(vvel2)]
      call lipad_gas_flow(lp, GMcb, fac, rh, vh, s, rho_p, tstop, vphi, vr)
      vh(2) = vh1 + vphi
      call lipad_gas_flow(lp, GMcb, fac, rh, vh, s, rho_p, tstop, vphi, vr)

      return
   end subroutine lipad_gas_bin_flow


   module subroutine lipad_gas_stopping_times_system(self, param, t)
      !! author: David A. Minton
      !!
      !! Finds the stopping time of each tracer's planetesimals in the gas at the tracer's current position and velocity
      !! (lipad_gas_flow), from which the disk field finds the mean Stokes number of each cell. With LIPAD_SHORT_TSTOP off,
      !! or no gas, every stopping time is LIPAD_TSTOP_NONE, so that no cell moves with the gas.
      !!
      !! Adapted from Hal Levison's LIPAD routine bondi_getTstop (Levison, Duncan & Thommes 2012; swift_lipadBC.f), which
      !! is called at each build of the disk field.
      implicit none
      ! Arguments
      class(lipad_nbody_system),  target, intent(inout) :: self
         !! LIPAD nbody system object
      class(swiftest_parameters), intent(in)    :: param
         !! Current run configuration parameters
      real(DP),                   intent(in)    :: t
         !! Simulation time
      ! Internals
      integer(I4B) :: i, npl
      real(DP) :: fac, GMcb, s, rho_p, vphi, vr
      logical :: lsize
      type(lipad_parameters) :: gas

      select type(pl => self%pl)
      class is (lipad_pl)
         npl = pl%nbody
         if (npl == 0) return
         pl%tstop(1:npl) = LIPAD_TSTOP_NONE
         if (.not. self%lipad_param%lshort_tstop) return
         fac = self%lipad_param%gas_factor(t)
         if (fac <= 0.0_DP) return
         gas = self%lipad_param
         GMcb = self%cb%Gmass
         !$omp parallel do default(shared) schedule(static) private(i, s, rho_p, lsize, vphi, vr)
         do i = 1, npl
            if (pl%status(i) == INACTIVE) cycle
            if ((pl%lipad_class(i) /= LIPAD_CLASS_TRACER) .and. (pl%lipad_class(i) /= LIPAD_CLASS_DUST)) cycle
            call body_size(pl, i, s, rho_p, lsize)
            if (.not. lsize) cycle
            call lipad_gas_flow(gas, GMcb, fac, pl%rh(:, i), pl%vh(:, i), s, rho_p, pl%tstop(i), vphi, vr)
         end do
         !$omp end parallel do
      end select

      return
   end subroutine lipad_gas_stopping_times_system


   module subroutine lipad_gas_drag_system(self, param, t, dt)
      !! author: David A. Minton
      !!
      !! Applies aerodynamic gas drag over the interval dt to the bodies whose stopping time is long compared to the
      !! statistical step (drag_regime = LIPAD_DRAG_SPLIT), and books the work done and torque applied by the drag in the
      !! "gas_drag" entry of the energy ledger. Bodies with shorter stopping times feel drag in lipad_gas_drift_pl.
      !!
      !! Tracers and dust feel the drag of one of their planetesimals (radius radius_ps and mass mass_ps), so the
      !! drag deceleration of a tracer does not depend on how many planetesimals it stands for. Embryos and sub-embryos feel
      !! the drag of their own radius and mass, which is tiny.
      !!
      !! Positions do not change in this operator, so the gas velocity and density at each body are fixed and the drag
      !! only relaxes the body's velocity relative to the gas, \( \mathbf{u} = \mathbf{v} - \mathbf{v}_g \), along a fixed
      !! direction (see relax_factor).
      !!
      !! The change in velocity is a heliocentric one. The barycentric velocities are recomputed from it, and the ledger
      !! gets the exact change in kinetic energy and angular momentum of the system that this causes (the central body
      !! takes up the momentum change of the bodies).
      implicit none
      ! Arguments
      class(lipad_nbody_system),  target, intent(inout) :: self
         !! LIPAD nbody system object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                   intent(in)    :: t
         !! Simulation time
      real(DP),                   intent(in)    :: dt
         !! Time interval over which drag acts
      ! Internals
      integer(I4B) :: i, npl
      real(DP) :: fac, GMcb, rho_g, cs, mfp, s, rho_p, umag
      real(DP), dimension(NDIM) :: vgas, u
      real(DP), dimension(:,:), allocatable :: dv
      logical, dimension(:), allocatable :: lkicked
      logical :: lgas, lsize
      type(lipad_parameters) :: gas

      if (dt <= 0.0_DP) return
      if (.not. self%lipad_param%lgas_drag) return
      fac = self%lipad_param%gas_factor(t)
      if (fac <= 0.0_DP) return

      select type(pl => self%pl)
      class is (lipad_pl)
         npl = pl%nbody
         if (npl == 0) return
         allocate(dv(NDIM, npl), lkicked(npl))

         gas = self%lipad_param
         GMcb = self%cb%Gmass
         !$omp parallel do default(shared) schedule(static) &
         !$omp private(i, rho_g, cs, mfp, vgas, lgas, s, rho_p, lsize, u, umag)
         do i = 1, npl
            dv(:, i) = 0.0_DP
            lkicked(i) = .false.
            if (pl%status(i) == INACTIVE) cycle
            if (pl%drag_regime(i) /= LIPAD_DRAG_SPLIT) cycle
            call gas_local(gas, GMcb, fac, pl%rh(:, i), rho_g, cs, mfp, vgas, lgas)
            if (.not. lgas) cycle
            call body_size(pl, i, s, rho_p, lsize)
            if (.not. lsize) cycle
            u(:) = pl%vh(:, i) - vgas(:)
            umag = norm2(u)
            dv(:, i) = (relax_factor(gas, rho_g, cs, mfp, s, rho_p, umag, dt) - 1.0_DP) * u(:)
            lkicked(i) = any(abs(dv(:, i)) > 0.0_DP)
         end do
         !$omp end parallel do

         call self%apply_kicks(param, dv, lkicked, "gas_drag")
      end select

      return
   end subroutine lipad_gas_drag_system


   pure subroutine opens_gap(gas, GMcb, Gm, rcyl, lopen, dgap, drepul)
      !! author: David A. Minton
      !!
      !! True if a body of G * mass Gm at cylindrical distance rcyl opens a gap in the gas disk, with the half-width and
      !! repulsive extent of the gap (LIPAD's gaps_gen). Only bodies inside the gas disk open gaps.
      implicit none
      type(lipad_parameters), intent(in)  :: gas
         !! LIPAD parameters, which hold the gas disk model
      real(DP),               intent(in)  :: GMcb, Gm, rcyl
         !! G * mass of the central body and of the body, and the body's cylindrical distance
      logical,                intent(out) :: lopen
         !! True if the body opens a gap
      real(DP),               intent(out) :: dgap, drepul
         !! Half-width of the gap, and distance from the body to the outer end of its repulsive region
      real(DP) :: zs

      lopen = .false.
      dgap = 0.0_DP
      drepul = 0.0_DP
      if (.not. gas%lgaps) return
      if (gas%gas_density0 <= 0.0_DP) return
      if ((rcyl < gas%gas_rin) .or. (rcyl > gas%gas_rout)) return
      zs = lipad_kernel_gas_scale_height(gas%gas_scale_height0, rcyl, gas%gas_r_ref, gas%gas_flare)
      call lipad_kernel_gas_gap(GMcb, Gm, rcyl, zs, gas%gas_gamma, gas%gaps_alpha, lopen, dgap, drepul)

      return
   end subroutine opens_gap


   module subroutine lipad_gas_find_gaps_system(self, param)
      !! author: David A. Minton
      !!
      !! Finds the gaps that embryos and sub-embryos open in the gas disk (LIPAD_GAPS), with the criterion of
      !! lipad_kernel_gas_gap applied at each body's present cylindrical distance. Inside a gap there is no gas drag
      !! (gas_local) and no Type I migration (lipad_gas_type1_system), and with LIPAD_GAPS_REPULSIVE the pressure gradient
      !! of the gas is reversed just outside it.
      !!
      !! The gaps are found at the start of each statistical block (before the drag regimes are chosen) and hold for the
      !! whole block: both statistical half steps and the N-body steps between them. LIPAD finds them at startup and
      !! whenever it rebuilds its disk grid (every dtupd). As in LIPAD, a gap does not depend on how much the gas has
      !! decayed.
      !!
      !! Adapted from LIPAD routines gaps_gen and gaps_test (swift_lipadBC.f).
      implicit none
      ! Arguments
      class(lipad_nbody_system),  target, intent(inout) :: self
         !! LIPAD nbody system object
      class(swiftest_parameters), intent(in)    :: param
         !! Current run configuration parameters
      ! Internals
      integer(I4B) :: i, n, npl
      real(DP) :: rcyl, dgap, drepul
      real(DP), dimension(:), allocatable :: rin, rout, rrepul
      logical :: lopen

      associate(gaps => self%lipad_param%gaps)
         gaps%n = 0
         if (.not. self%lipad_param%lgaps) return
         if (self%lipad_param%gas_density0 <= 0.0_DP) return

         select type(pl => self%pl)
         class is (lipad_pl)
            npl = pl%nbody
            allocate(rin(npl), rout(npl), rrepul(npl))
            n = 0
            do i = 1, npl
               if (pl%status(i) == INACTIVE) cycle
               if (pl%Gmass(i) < param%GMTINY) cycle
               rcyl = sqrt(pl%rh(1, i)**2 + pl%rh(2, i)**2)
               call opens_gap(self%lipad_param, self%cb%Gmass, pl%Gmass(i), rcyl, lopen, dgap, drepul)
               if (.not. lopen) cycle
               n = n + 1
               rin(n) = rcyl - dgap
               rout(n) = rcyl + dgap
               rrepul(n) = rcyl + drepul
            end do
            gaps%n = n
            gaps%rin = rin(1:n)
            gaps%rout = rout(1:n)
            gaps%rrepul = rrepul(1:n)
         end select
      end associate

      return
   end subroutine lipad_gas_find_gaps_system


   module subroutine lipad_gas_type1_system(self, param, t, dt)
      !! author: David A. Minton
      !!
      !! Applies Type I migration and the damping of eccentricity and inclination by the gas disk over the interval dt, 
      !! and books the change in energy and angular momentum in the "type1" entry of the energy ledger.
      !!
      !! As in LIPAD, the effect of the disk is the acceleration of Papaloizou & Larwood (2000),
      !! \[ \mathbf{a} = -\frac{\mathbf{v}}{2 t_a} - \frac{2 (\mathbf{v} \cdot \mathbf{r}) \mathbf{r}}{r^2 t_e} 
      !!     - \frac{2 v_z \hat{\mathbf{z}}}{t_i}, \]
      !! with the migration time of Tanaka et al. (2002) and the damping time of Tanaka & Ward (2004),
      !! \[ t_a = \frac{h^2}{C_a (2.7 + 1.1 \beta) \mu \mu_d \Omega}, \quad 
      !!     t_e = \frac{h^4}{0.78 C_e \mu \mu_d \Omega}, \quad t_i = 1.4 t_e, \]
      !! where \( h = z_s / (\sqrt{2} a) \) is the aspect ratio of the disk, \( \beta \) the power-law index of its 
      !! surface density \( \Sigma \), \( \mu \) the ratio of the body's mass to the central body's, and
      !! \( \mu_d = \Sigma a^2 / M_* \). Both times are corrected for the eccentricity, \( e/h \), as Papaloizou &
      !! Larwood (2000) give. In a band of width LIPAD_TYPE1_EDGE_WIDTH inside the inner edge of the gas disk the
      !! migration is outward, with efficiency LIPAD_TYPE1_CA_EDGE and without the eccentricity correction, which traps
      !! migrating bodies at the edge.
      !!
      !! A tracer feels Type I through the mass of one of its planetesimals, as it does drag, and only bodies with
      !! G * mass in (LIPAD_TYPE1_GMMIN, LIPAD_TYPE1_GMMAX] feel it. A body within LIPAD_TYPE1_RHILL_OFF Hill radii of an 
      !! embryo or sub-embryo does not (the sum of the two Hill radii if it is one itself).
      !!
      !! The positions do not change, and the acceleration is that at the start of the interval, so this is a velocity
      !! kick, which LIPAD also applies at the ends of each statistical step.
      !!
      !! Adapted from Hal Levison's LIPAD routines a_typeI and drag_kick (swift_lipadBC.f), with these differences:
      !!
      !! - there is no Type I outside the outer edge of the gas disk; LIPAD compares the distance with the square of the
      !!   outer edge, so in effect keeps Type I there;
      !! - none otherwise. With LIPAD_GAPS, a body in a gap, or one that opens a gap, has no Type I migration: with
      !!   LIPAD_GAPS_EDAMP its eccentricity and inclination are still damped, and without it there is no Type I at all.
      !!
      !! References:
      !!
      !!    Papaloizou, J.C.B., Larwood, J.D., 2000. On the orbital evolution and growth of protoplanets embedded in a 
      !!       gaseous disc. MNRAS 315, 823-833.
      !!
      !!    Tanaka, H., Takeuchi, T., Ward, W.R., 2002. Three-dimensional interaction between a planet and an isothermal
      !!       gaseous disk. I. ApJ 565, 1257-1274.
      !!
      !!    Tanaka, H., Ward, W.R., 2004. Three-dimensional interaction between a planet and an isothermal gaseous disk.
      !!       II. ApJ 602, 388-395.
      implicit none
      ! Arguments
      class(lipad_nbody_system),  target, intent(inout) :: self
         !! LIPAD nbody system object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                   intent(in)    :: t
         !! Simulation time
      real(DP),                   intent(in)    :: dt
         !! Time interval over which Type I acts
      ! Internals
      integer(I4B) :: i, j, npl
      real(DP) :: fac, GMcb, Gm, rcyl, sgn, ca, a, e, q, zs, h, sigma, spow, mu, mud, omega, ta, te, ti, erat, rlim
      real(DP) :: dgap, drepul
      logical :: lingap
      integer(I4B) :: k
      real(DP), dimension(NDIM) :: acc
      real(DP), dimension(:,:), allocatable :: dv
      logical, dimension(:), allocatable :: lkicked, lbig
      type(lipad_parameters) :: gas

      if (dt <= 0.0_DP) return
      if (.not. self%lipad_param%ltype1) return
      if (self%lipad_param%gas_density0 <= 0.0_DP) return
      fac = self%lipad_param%gas_factor(t)
      if (fac <= 0.0_DP) return

      select type(pl => self%pl)
      class is (lipad_pl)
         npl = pl%nbody
         if (npl == 0) return
         allocate(dv(NDIM, npl), lkicked(npl), lbig(npl))

         gas = self%lipad_param
         GMcb = self%cb%Gmass
         spow = gas%gas_density_index - gas%gas_flare
         lbig(1:npl) = (pl%status(1:npl) /= INACTIVE) .and. (pl%Gmass(1:npl) >= param%GMTINY)
         !$omp parallel do default(shared) schedule(static) &
         !$omp private(i, j, k, Gm, rcyl, sgn, ca, a, e, q, zs, h, sigma, mu, mud, omega, ta, te, ti, erat, rlim, acc) &
         !$omp private(dgap, drepul, lingap)
         do i = 1, npl
            dv(:, i) = 0.0_DP
            lkicked(i) = .false.
            if (pl%status(i) == INACTIVE) cycle

            ! What feels the disk: one planetesimal of a tracer, or the body itself
            if (lbig(i)) then
               Gm = pl%Gmass(i)
            else
               Gm = param%GU * (pl%mass_ps(i) - pl%mass_ps_comp(i))
            end if
            if ((Gm <= gas%type1_gmmin) .or. (Gm > gas%type1_gmmax)) cycle

            if (gas%type1_rhill_off > 0.0_DP) then
               do j = 1, npl
                  if ((j == i) .or. (.not. lbig(j))) cycle
                  rlim = pl%rhill(j)
                  if (lbig(i)) rlim = rlim + pl%rhill(i)
                  if (sum((pl%rh(:, i) - pl%rh(:, j))**2) < (gas%type1_rhill_off * rlim)**2) exit
               end do
               if (j <= npl) cycle
            end if

            rcyl = sqrt(pl%rh(1, i)**2 + pl%rh(2, i)**2)
            if ((rcyl < gas%gas_rin - gas%type1_edge_width) .or. (rcyl > gas%gas_rout)) cycle
            ! In a gap, or opening one (LIPAD's gaps_test)
            lingap = .false.
            if (gas%lgaps) then
               if (lbig(i)) call opens_gap(gas, GMcb, Gm, rcyl, lingap, dgap, drepul)
               do k = 1, gas%gaps%n
                  if ((rcyl > gas%gaps%rin(k)) .and. (rcyl < gas%gaps%rout(k))) lingap = .true.
               end do
               if (lingap .and. (.not. gas%lgaps_edamp)) cycle
            end if
            if (rcyl < gas%gas_rin) then
               sgn = 1.0_DP
               ca = gas%type1_ca_edge
            else
               sgn = -1.0_DP
               ca = gas%type1_ca
            end if
            if (lingap) ca = 0.0_DP   ! Damping only (LIPAD sets catIl = TINY)

            call swiftest_orbel_xv2aeq(GMcb + Gm, pl%rh(1, i), pl%rh(2, i), pl%rh(3, i), pl%vh(1, i), pl%vh(2, i), &
                                       pl%vh(3, i), a, e, q)
            if (a <= 0.0_DP) cycle
            zs = lipad_kernel_gas_scale_height(gas%gas_scale_height0, a, gas%gas_r_ref, gas%gas_flare)
            h = zs / (sqrt(2.0_DP) * a)
            sigma = sqrt(PI) * zs * fac &
                  * lipad_kernel_gas_density(gas%gas_density0, a, 0.0_DP, gas%gas_r_ref, gas%gas_density_index, zs)
            mu = Gm / GMcb
            mud = sigma * a**2 / self%cb%mass
            omega = sqrt((GMcb + Gm) / a**3)
            if (ca > 0.0_DP) then
               ta = h**2 / (ca * (2.7_DP + 1.1_DP * spow) * mu * mud * omega)
            else
               ta = huge(1.0_DP)
            end if
            if (gas%type1_ce > 0.0_DP) then
               te = h**4 / (0.78_DP * gas%type1_ce * mu * mud * omega)
            else
               te = huge(1.0_DP)
            end if
            if (sgn < 0.0_DP) then
               erat = e / h
               ta = ta * (1.0_DP + (erat / 1.3_DP)**5) / (1.0_DP - (erat / 1.1_DP)**4)
               te = te * (1.0_DP + 0.25_DP * erat**3)
            end if
            ti = 1.4_DP * te

            acc(:) = sgn * pl%vh(:, i) / (2 * ta) &
                   - 2 * dot_product(pl%vh(:, i), pl%rh(:, i)) * pl%rh(:, i) / (dot_product(pl%rh(:, i), pl%rh(:, i)) * te)
            acc(3) = acc(3) - 2 * pl%vh(3, i) / ti
            dv(:, i) = acc(:) * dt
            lkicked(i) = any(abs(dv(:, i)) > 0.0_DP)
         end do
         !$omp end parallel do

         call self%apply_kicks(param, dv, lkicked, "type1")
      end select

      return
   end subroutine lipad_gas_type1_system


   pure function turb_sqrt_diff(gas, disk, sqd, GMcb, fac, rh) result(sq)
      !! author: David A. Minton
      !!
      !! Square root of the turbulent diffusion coefficient at a heliocentric position, or a negative number where there
      !! is no turbulence: the larger of the alpha form, \( z_0 \sqrt{\alpha \Omega / 2} \) with z_0 the gas scale height
      !! in the exp(-z**2/z0**2) convention (so \( D = \alpha c_s H \)), and the shear form of the annulus. There is none
      !! where there is no gas, or in a gap.
      !!
      !! Adapted from Hal Levison's LIPAD routine turb_kick1_slow (swift_lipadBC.f), with this difference: LIPAD takes the
      !! shear form of the nearest annulus for a body outside its grid; here there is no shear form outside the disk field.
      implicit none
      type(lipad_parameters),           intent(in) :: gas
         !! LIPAD parameters, which hold the gas disk model
      class(lipad_disk),                intent(in) :: disk
         !! Disk field
      real(DP), dimension(:), allocatable, intent(in) :: sqd
         !! Shear form in each annulus of the disk field (negative for none), or unallocated
      real(DP),                         intent(in) :: GMcb, fac
         !! G * mass of the central body and gas density factor
      real(DP), dimension(NDIM),        intent(in) :: rh
         !! Heliocentric position
      real(DP)                                     :: sq
         !! Square root of the turbulent diffusion coefficient, or -1 where there is no turbulence
      real(DP) :: rho_g, cs, mfp, rcyl, z0
      real(DP), dimension(NDIM) :: vgas
      integer(I4B) :: ir
      logical :: lgas

      sq = -1.0_DP
      call gas_local(gas, GMcb, fac, rh, rho_g, cs, mfp, vgas, lgas)
      if (.not. lgas) return
      rcyl = sqrt(rh(1)**2 + rh(2)**2)
      if (gas%turb_alpha > 0.0_DP) then
         z0 = lipad_kernel_gas_scale_height(gas%gas_scale_height0, rcyl, gas%gas_r_ref, gas%gas_flare)
         sq = z0 * sqrt(0.5_DP * gas%turb_alpha * sqrt(GMcb / rcyl**3))
      end if
      if (gas%lturb_shear .and. allocated(sqd)) then
         ir = disk%bin_r(rcyl)
         if (ir > 0) sq = max(sq, sqd(ir))
      end if

      return
   end function turb_sqrt_diff


   pure function turb_direction(key, ctr) result(u)
      !! author: David A. Minton
      !!
      !! Unit vector in a random direction, uniform over the sphere, from one draw of the random number generator
      implicit none
      integer(I8B), dimension(2), intent(in) :: key
         !! Key of the random number generator
      integer(I8B), dimension(4), intent(in) :: ctr
         !! Counter of the draw
      real(DP), dimension(NDIM)              :: u
         !! Unit vector in a random direction
      integer(I8B), dimension(4) :: bits
      real(DP) :: cth, sth, phi

      bits = lipad_kernel_philox4x32(ctr, key)
      cth = 2 * lipad_kernel_uniform53(bits(1), bits(2)) - 1.0_DP
      phi = 2 * PI * lipad_kernel_uniform53(bits(3), bits(4))
      sth = sqrt(max(1.0_DP - cth**2, 0.0_DP))
      u(:) = [sth * cos(phi), sth * sin(phi), cth]

      return
   end function turb_direction


   pure subroutine drift_subcycle(pl, gas, GMcb, fac, vbcb, i, dt, dvturb, key, ctr0, r, v, dE, dL, dEt, dLt, iflag)
      !! author: David A. Minton
      !!
      !! Kepler drift of body i over dt (democratic heliocentric: heliocentric position, barycentric velocity) in substeps
      !! of at most an eighth of a stopping time, with drag for half a substep on either side of each, and after each a
      !! turbulent kick of dvturb sqrt(h) in a random direction, h being the substep (LIPAD's turb_kick1)
      implicit none
      class(lipad_pl),           intent(in)  :: pl
         !! LIPAD massive body object
      type(lipad_parameters),    intent(in)  :: gas
         !! LIPAD parameters, which hold the gas disk model
      real(DP),                  intent(in)  :: GMcb, fac, dt
         !! G * mass of the central body, gas density factor, and stepsize
      real(DP), dimension(NDIM), intent(in)  :: vbcb
         !! Barycentric velocity of the central body
      integer(I4B),              intent(in)  :: i
         !! Index of the body
      real(DP),                  intent(in)  :: dvturb
         !! Turbulent kick per square root of time, sqrt(D) / t_s (0 for none)
      integer(I8B), dimension(2), intent(in) :: key
         !! Key of the random number generator
      integer(I8B), dimension(4), intent(in) :: ctr0
         !! Counter of the body's turbulent kicks in this drift; the substep is added to its last word
      real(DP), dimension(NDIM), intent(out) :: r, v
         !! Position and barycentric velocity after the drift
      real(DP),                  intent(out) :: dE
         !! Work done by the drag
      real(DP), dimension(NDIM), intent(out) :: dL
         !! Torque times time applied by the drag
      real(DP),                  intent(out) :: dEt
         !! Work done by the turbulent kicks
      real(DP), dimension(NDIM), intent(out) :: dLt
         !! Change in angular momentum caused by the turbulent kicks
      integer(I4B),              intent(out) :: iflag
         !! Nonzero if the Kepler drift failed
      integer(I4B), parameter :: NSUB_MAX = 1000
         !! Most substeps per drift. The regime is chosen once per statistical step, so this guards against a body whose
         !! stopping time has since become much shorter
      integer(I4B), parameter :: NSUB_PER_TS = 8
         !! Substeps per stopping time
      integer(I4B) :: k, nsub
      real(DP) :: rho_g, cs, mfp, s, rho_p, rate, h
      real(DP), dimension(NDIM) :: vgas, dv
      logical :: lgas, lsize

      r(:) = pl%rh(:, i)
      v(:) = pl%vb(:, i)
      dE = 0.0_DP
      dL(:) = 0.0_DP
      dEt = 0.0_DP
      dLt(:) = 0.0_DP
      iflag = 0
      nsub = 1
      call body_size(pl, i, s, rho_p, lsize)
      call gas_local(gas, GMcb, fac, r, rho_g, cs, mfp, vgas, lgas)
      if (lsize .and. lgas) then
         rate = lipad_kernel_gas_drag_rate(norm2(v - vbcb - vgas), rho_g, cs, mfp, s, rho_p, gas%gas_gamma)
         if (rate > 0.0_DP) nsub = min(NSUB_MAX, max(1, ceiling(NSUB_PER_TS * dt * rate)))
      end if
      h = dt / nsub
      do k = 1, nsub
         if (lsize) call drag_kick(pl%mass(i), gas, GMcb, fac, vbcb, s, rho_p, r, 0.5_DP * h, v, dE, dL)
         call swiftest_drift_one(GMcb, r(1), r(2), r(3), v(1), v(2), v(3), h, iflag)
         if (iflag /= 0) return
         if (lsize) call drag_kick(pl%mass(i), gas, GMcb, fac, vbcb, s, rho_p, r, 0.5_DP * h, v, dE, dL)
         if (dvturb > 0.0_DP) then
            dv(:) = dvturb * sqrt(h) * turb_direction(key, [ctr0(1:3), ctr0(4) + int(k, I8B)])
            dEt = dEt + pl%mass(i) * dot_product(v(:) + 0.5_DP * dv(:) - vbcb(:), dv(:))
            dLt(:) = dLt(:) + pl%mass(i) * (r(:) .cross. dv(:))
            v(:) = v(:) + dv(:)
         end if
      end do

      return
   end subroutine drift_subcycle


   pure subroutine drag_kick(mass, gas, GMcb, fac, vbcb, s, rho_p, r, dt, v, dE, dL)
      !! author: David A. Minton
      !!
      !! Drag on a body over dt at a fixed position, adding its work and torque to dE and dL
      implicit none
      real(DP),                  intent(in)    :: mass
         !! Mass of the body
      type(lipad_parameters),    intent(in)    :: gas
         !! LIPAD parameters, which hold the gas disk model
      real(DP),                  intent(in)    :: GMcb, fac
         !! G * mass of the central body and gas density factor
      real(DP), dimension(NDIM), intent(in)    :: vbcb
         !! Barycentric velocity of the central body
      real(DP),                  intent(in)    :: s, rho_p
         !! Radius and bulk density of what feels the drag
      real(DP), dimension(NDIM), intent(in)    :: r
         !! Heliocentric position
      real(DP),                  intent(in)    :: dt
         !! Time interval
      real(DP), dimension(NDIM), intent(inout) :: v
         !! Barycentric velocity
      real(DP),                  intent(inout) :: dE
         !! Accumulated work
      real(DP), dimension(NDIM), intent(inout) :: dL
         !! Accumulated torque times time
      real(DP), dimension(NDIM) :: u, dv, vgas
      real(DP) :: rho_g, cs, mfp
      logical :: lgas

      call gas_local(gas, GMcb, fac, r, rho_g, cs, mfp, vgas, lgas)
      if (.not. lgas) return
      u(:) = v(:) - vbcb(:) - vgas(:)
      dv(:) = (relax_factor(gas, rho_g, cs, mfp, s, rho_p, norm2(u), dt) - 1.0_DP) * u(:)
      ! Exact kinetic energy change including the central body's share (see swiftest_util_book_ledger_kick_system)
      dE = dE + mass * dot_product(v(:) + 0.5_DP * dv(:) - vbcb(:), dv(:))
      dL(:) = dL(:) + mass * (r(:) .cross. dv(:))
      v(:) = v(:) + dv(:)

      return
   end subroutine drag_kick


   pure subroutine drift_terminal(pl, gas, GMcb, fac, vbcb, jemb, i, dt, drturb, key, ctr0, r1, v1, dE, dL, dEt, dLt, iflag)
      !! author: David A. Minton
      !!
      !! Moves body i over dt with the gas plus its terminal velocity relative to the gas (see lipad_gas_drift_pl), and
      !! by a turbulent step of length drturb in a random direction. Turbulent kicks of sqrt(D h) / t_s each substep h, as
      !! LIPAD's turb_kick1 gives, are erased by the drag within a stopping time and move the body by sqrt(D dt) over dt;
      !! the body here takes that step directly, with the velocity of the gas where it lands
      implicit none
      class(lipad_pl),            intent(in)  :: pl
         !! LIPAD massive body object
      type(lipad_parameters),     intent(in)  :: gas
         !! LIPAD parameters, which hold the gas disk model
      real(DP),                   intent(in)  :: GMcb, fac, dt
         !! G * mass of the central body, gas density factor, and stepsize
      real(DP), dimension(NDIM),  intent(in)  :: vbcb
         !! Barycentric velocity of the central body
      integer(I4B), dimension(:), intent(in)  :: jemb
         !! Indices of the bodies that interact with tracers
      integer(I4B),               intent(in)  :: i
         !! Index of the body
      real(DP),                   intent(in)  :: drturb
         !! Length of the turbulent step, sqrt(D dt) (0 for none)
      integer(I8B), dimension(2), intent(in)  :: key
         !! Key of the random number generator
      integer(I8B), dimension(4), intent(in)  :: ctr0
         !! Counter of the body's turbulent step in this drift
      real(DP), dimension(NDIM),  intent(out) :: r1, v1
         !! Position and barycentric velocity after the drift
      real(DP),                   intent(out) :: dE
         !! Change in the system energy
      real(DP), dimension(NDIM),  intent(out) :: dL
         !! Change in the system angular momentum
      real(DP),                   intent(out) :: dEt
         !! Part of dE caused by the turbulent step: the change in potential energy with the central body and the embryos
      real(DP), dimension(NDIM),  intent(out) :: dLt
         !! Part of dL caused by the turbulent step
      integer(I4B),               intent(out) :: iflag
         !! Nonzero if a Kepler drift (used where there is no gas) failed
      real(DP), dimension(NDIM) :: r0, v0, rhalf, vg, u, vg0, u0, vgh, uh, rate0, rateh, rate1, rpre
      real(DP) :: s, rho_p, rc, phi, z
      integer(I4B) :: k
      logical :: lsize, lok

      r0(:) = pl%rh(:, i)
      v0(:) = pl%vb(:, i)
      r1(:) = r0(:)
      v1(:) = v0(:)
      dE = 0.0_DP
      dL(:) = 0.0_DP
      dEt = 0.0_DP
      dLt(:) = 0.0_DP
      iflag = 0

      lok = .false.
      call body_size(pl, i, s, rho_p, lsize)
      if (lsize) call terminal_rates(pl, gas, GMcb, fac, jemb, s, rho_p, r0, rate0, vg0, u0, lok)
      if (.not. lok) then
         ! No gas here: an ordinary Kepler drift
         call swiftest_drift_one(GMcb, r1(1), r1(2), r1(3), v1(1), v1(2), v1(3), dt, iflag)
         return
      end if

      ! Midpoint method in cylindrical coordinates (R, phi, z), with rates (dR/dt, dphi/dt, dz/dt)
      rc = sqrt(r0(1)**2 + r0(2)**2)
      phi = atan2(r0(2), r0(1))
      z = r0(3)
      rhalf = cartesian(rc + 0.5_DP * dt * rate0(1), phi + 0.5_DP * dt * rate0(2), z + 0.5_DP * dt * rate0(3))
      call terminal_rates(pl, gas, GMcb, fac, jemb, s, rho_p, rhalf, rateh, vgh, uh, lok)
      if (.not. lok) then
         rateh(:) = rate0(:)
         vgh(:) = vg0(:)
         uh(:) = u0(:)
      end if
      r1 = cartesian(rc + dt * rateh(1), phi + dt * rateh(2), z + dt * rateh(3))
      rpre(:) = r1(:)
      if (drturb > 0.0_DP) r1(:) = r1(:) + drturb * turb_direction(key, ctr0)
      call terminal_rates(pl, gas, GMcb, fac, jemb, s, rho_p, r1, rate1, vg, u, lok)
      ! A body that has just left the gas (the disk, or into a gap) keeps the last velocity it had in the gas
      if (.not. lok) then
         vg(:) = vgh(:)
         u(:) = uh(:)
      end if
      v1(:) = vg(:) + u(:) + vbcb(:)

      ! Change in the system energy: kinetic (with the central body's share, see swiftest_util_book_ledger_kick_system),
      ! and potential with the central body and the embryos
      dE = pl%mass(i) * dot_product(0.5_DP * (v0(:) + v1(:)) - vbcb(:), v1(:) - v0(:)) &
           - GMcb * pl%mass(i) * (1.0_DP / norm2(r1) - 1.0_DP / norm2(r0))
      do k = 1, size(jemb)
         associate(j => jemb(k))
            dE = dE - pl%Gmass(j) * pl%mass(i) * (1.0_DP / norm2(r1 - pl%rh(:, j)) - 1.0_DP / norm2(r0 - pl%rh(:, j)))
         end associate
      end do
      dL(:) = pl%mass(i) * ((r1 .cross. v1) - (r0 .cross. v0))
      if (drturb > 0.0_DP) then
         dEt = -GMcb * pl%mass(i) * (1.0_DP / norm2(r1) - 1.0_DP / norm2(rpre))
         do k = 1, size(jemb)
            associate(j => jemb(k))
               dEt = dEt - pl%Gmass(j) * pl%mass(i) * (1.0_DP / norm2(r1 - pl%rh(:, j)) - 1.0_DP / norm2(rpre - pl%rh(:, j)))
            end associate
         end do
         dLt(:) = pl%mass(i) * ((r1 - rpre) .cross. v1)
      end if

      return
   end subroutine drift_terminal


   pure function cartesian(rc, phi, z) result(r)
      !! author: David A. Minton
      !!
      !! Cartesian position from cylindrical coordinates
      implicit none
      real(DP), intent(in) :: rc, phi, z
         !! Cylindrical distance (negative values are clamped to zero), azimuth in radians, and height
      real(DP), dimension(NDIM) :: r
         !! Cartesian position
      r = [max(rc, 0.0_DP) * cos(phi), max(rc, 0.0_DP) * sin(phi), z]
   end function cartesian


   pure subroutine terminal_rates(pl, gas, GMcb, fac, jemb, s, rho_p, r, rates, vg, u, lok)
      !! author: David A. Minton
      !!
      !! Gas velocity vg and terminal velocity u relative to it at r, and the resulting rates (dR/dt, dphi/dt, dz/dt).
      !! lok is false where there is no gas.
      implicit none
      class(lipad_pl),            intent(in)  :: pl
         !! LIPAD massive body object (for the embryo positions and masses)
      type(lipad_parameters),     intent(in)  :: gas
         !! LIPAD parameters, which hold the gas disk model
      real(DP),                   intent(in)  :: GMcb, fac
         !! G * mass of the central body and gas density factor
      integer(I4B), dimension(:), intent(in)  :: jemb
         !! Indices of the bodies that interact with tracers
      real(DP),                   intent(in)  :: s, rho_p
         !! Radius and bulk density of what feels the drag
      real(DP), dimension(NDIM),  intent(in)  :: r
         !! Heliocentric position
      real(DP), dimension(NDIM),  intent(out) :: rates, vg, u
         !! Cylindrical rates, gas velocity, and terminal velocity relative to the gas
      logical,                    intent(out) :: lok
         !! True if there is gas at r
      real(DP), dimension(NDIM) :: rhat, phihat, fp, arel, dr
      real(DP) :: rho_g, cs, mfp, rcyl, rmag, ts, rate
      integer(I4B) :: k, it

      rates(:) = 0.0_DP
      u(:) = 0.0_DP
      call gas_local(gas, GMcb, fac, r, rho_g, cs, mfp, vg, lok)
      if (.not. lok) return
      rcyl = sqrt(r(1)**2 + r(2)**2)
      rmag = norm2(r)
      rhat = [r(1) / rcyl, r(2) / rcyl, 0.0_DP]
      phihat = [-r(2) / rcyl, r(1) / rcyl, 0.0_DP]

      ! Pressure acceleration of the gas: what it needs besides the central body's gravity to move on its circle
      fp(:) = -(dot_product(vg, vg) / rcyl) * rhat(:) + GMcb * r(:) / rmag**3
      ! Acceleration from the embryos, direct and through the motion of the central body
      arel(:) = -fp(:)
      do k = 1, size(jemb)
         associate(j => jemb(k))
            dr(:) = pl%rh(:, j) - r(:)
            arel(:) = arel(:) + pl%Gmass(j) * (dr(:) / norm2(dr)**3 - pl%rh(:, j) / norm2(pl%rh(:, j))**3)
         end associate
      end do

      ! The stopping time depends on the terminal speed it sets: a few fixed-point iterations from the low-speed limit
      rate = lipad_kernel_gas_drag_rate(0.0_DP, rho_g, cs, mfp, s, rho_p, gas%gas_gamma)
      if (rate <= 0.0_DP) then
         lok = .false.
         return
      end if
      ts = 1.0_DP / rate
      do it = 1, 3
         rate = lipad_kernel_gas_drag_rate(norm2(arel) * ts, rho_g, cs, mfp, s, rho_p, gas%gas_gamma)
         ts = 1.0_DP / rate
      end do
      u(:) = ts * arel(:)

      rates(1) = dot_product(u, rhat)
      rates(2) = (norm2(vg) + dot_product(u, phihat)) / rcyl
      rates(3) = u(3)

      return
   end subroutine terminal_rates


   module subroutine lipad_gas_drift_pl(self, nbody_system, param, dt)
      !! author: David A. Minton
      !!
      !! Drifts the bodies at the current recursion level along their two-body orbits in democratic heliocentric
      !! coordinates, as SyMBA does, except for bodies whose stopping time in the gas is shorter than the statistical step:
      !!
      !! - LIPAD_DRAG_SUBCYCLE: the drift is split into substeps no longer than an eighth of a stopping time, with drag 
      !!   applied for half a substep on either side of each Kepler drift (as in LIPAD's drift_one_drag, but with the relaxation of
      !!   relax_factor in place of explicit kicks).
      !! - LIPAD_DRAG_TERMINAL: the body moves with the gas, on its circle about the z axis, plus its terminal velocity
      !!   relative to the gas, \( \mathbf{u} = t_s (\mathbf{a}_{emb} - \mathbf{f}_P) \), where
      !!   \( \mathbf{f}_P = \mathbf{a}_{gas} - \mathbf{g}_{cb} \) is the pressure acceleration that keeps the gas on its
      !!   sub-Keplerian circle and \( \mathbf{a}_{emb} \) the acceleration from the embryos relative to the central body
      !!   (Youdin & Goodman 2005; Laibe & Price 2014). Its radial part is the drift \( -2 \eta v_K \Omega t_s \) and its
      !!   vertical part the settling \( -\Omega^2 z t_s \) (Nakagawa et al. 1986, to first order in \( \Omega t_s \)). The
      !!   motion is integrated in cylindrical coordinates with the midpoint method, which follows the gas circle exactly,
      !!   and the velocity is then set to the gas velocity plus u.
      !!
      !! In both cases the energy and angular momentum the gas takes away are booked in the "gas_drag" ledger entry: the
      !! work of each drag substep, and for terminal-velocity bodies the full change in the system energy (kinetic, and
      !! potential with the central body and the embryos) and angular momentum caused by replacing the Kepler drift.
      !! The kick that SyMBA applies to a terminal-velocity body before the drift is overwritten by the drift, while the
      !! embryos keep their reaction to it; the difference is momentum given to the gas.
      implicit none
      ! Arguments
      class(lipad_pl),              intent(inout) :: self
         !! LIPAD massive body object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: dt
         !! Stepsize
      ! Internals
      integer(I4B) :: i, j, npl, nemb, id
      integer(I8B) :: step_word
      integer(I8B), dimension(2) :: key
      integer(I8B), parameter :: MASK32 = 4294967295_I8B
      real(DP) :: fac, GMcb, GMemb_min, dE, dEturb, sq
      real(DP), dimension(NDIM) :: vbcb, dLsum, dLturb
      integer(I4B), dimension(:),   allocatable :: jemb, iflag
      real(DP),     dimension(:),   allocatable :: dEi, dEti, wturb
      real(DP),     dimension(:,:), allocatable :: rnew, vnew, dLi, dLti
      logical :: lturb
      logical,      dimension(:),   allocatable :: lcoupled
      type(lipad_parameters) :: gas

      if (self%nbody == 0) return
      npl = self%nbody

      select type(nbody_system)
      class is (lipad_nbody_system)
         self%lmask(1:npl) = (self%status(1:npl) /= INACTIVE) .and. (self%levelg(1:npl) == nbody_system%irec)
         fac = 0.0_DP
         if (nbody_system%lipad_param%lgas_drag) fac = nbody_system%lipad_param%gas_factor(nbody_system%t)
         allocate(lcoupled(npl))
         lcoupled(1:npl) = self%lmask(1:npl) .and. (self%drag_regime(1:npl) /= LIPAD_DRAG_SPLIT) .and. (fac > 0.0_DP)
         self%lmask(1:npl) = self%lmask(1:npl) .and. .not. lcoupled(1:npl)
         call helio_drift_body(self, nbody_system, param, dt)

         if (any(lcoupled(1:npl))) then
            gas = nbody_system%lipad_param
            GMcb = nbody_system%cb%Gmass
            ! Velocity of the central body in the democratic heliocentric frame, so that v_h = v_b - vbcb
            vbcb(:) = 0.0_DP
            do i = 1, npl
               if (self%status(i) /= INACTIVE) vbcb(:) = vbcb(:) - self%Gmass(i) * self%vb(:, i)
            end do
            vbcb(:) = vbcb(:) / GMcb
            ! The bodies that tracers attract and are attracted by (see swiftest_util_pair_interacts)
            GMemb_min = max(param%GMTINY, self%GMfull)
            jemb = pack([(j, j = 1, npl)], (self%status(1:npl) /= INACTIVE) .and. (self%Gmass(1:npl) >= GMemb_min))
            nemb = size(jemb)

            allocate(rnew(NDIM, npl), vnew(NDIM, npl), dEi(npl), dLi(NDIM, npl), iflag(npl), dEti(npl), dLti(NDIM, npl))
            allocate(wturb(npl), source=0.0_DP)
            iflag(:) = 0
            ! Turbulent kicks on tracers, in the top-level drift only (bodies in close encounters miss them for that step).
            ! The counter is named by the N-body step, so a restarted run draws the same deviates
            lturb = gas%lturbulence .and. (nbody_system%irec == -1) .and. allocated(self%tstop)
            key = gas%rng_key
            step_word = iand(nint(nbody_system%t / param%dt, kind=I8B), MASK32)
            if (lturb) then
               do i = 1, npl
                  if (.not. lcoupled(i)) cycle
                  if (self%lipad_class(i) /= LIPAD_CLASS_TRACER) cycle
                  if ((self%tstop(i) <= 0.0_DP) .or. (self%tstop(i) >= LIPAD_TSTOP_NONE)) cycle
                  sq = turb_sqrt_diff(gas, nbody_system%disk, nbody_system%turb_sqrt_diff, GMcb, fac, self%rh(:, i))
                  if (sq <= 0.0_DP) cycle
                  if (self%drag_regime(i) == LIPAD_DRAG_TERMINAL) then
                     wturb(i) = sq * sqrt(dt)
                  else
                     wturb(i) = sq / self%tstop(i)
                  end if
               end do
            end if
            !$omp parallel do default(shared) private(i) schedule(dynamic)
            do i = 1, npl
               if (.not. lcoupled(i)) cycle
               select case(self%drag_regime(i))
               case(LIPAD_DRAG_TERMINAL)
                  call drift_terminal(self, gas, GMcb, fac, vbcb, jemb(1:nemb), i, dt, wturb(i), key, ctr(i), rnew(:, i), &
                                      vnew(:, i), dEi(i), dLi(:, i), dEti(i), dLti(:, i), iflag(i))
               case default
                  call drift_subcycle(self, gas, GMcb, fac, vbcb, i, dt, wturb(i), key, ctr(i), rnew(:, i), vnew(:, i), &
                                      dEi(i), dLi(:, i), dEti(i), dLti(:, i), iflag(i))
               end select
            end do
            !$omp end parallel do

            dE = 0.0_DP
            dLsum(:) = 0.0_DP
            dEturb = 0.0_DP
            dLturb(:) = 0.0_DP
            do i = 1, npl
               if (.not. lcoupled(i)) cycle
               if (iflag(i) /= 0) cycle
               self%rh(:, i) = rnew(:, i)
               self%vb(:, i) = vnew(:, i)
               ! For a terminal-velocity body, dEi is the whole change in energy, the turbulent step included
               dE = dE + dEi(i)
               dLsum(:) = dLsum(:) + dLi(:, i)
               if (self%drag_regime(i) == LIPAD_DRAG_TERMINAL) then
                  dE = dE - dEti(i)
                  dLsum(:) = dLsum(:) - dLti(:, i)
               end if
               dEturb = dEturb + dEti(i)
               dLturb(:) = dLturb(:) + dLti(:, i)
            end do
            if (param%lenergy) then
               id = nbody_system%get_ledger_id("gas_drag")
               call nbody_system%book_ledger(id, dE=dE, dL=dLsum)
               if (lturb) then
                  id = nbody_system%get_ledger_id("turbulence")
                  call nbody_system%book_ledger(id, dE=dEturb, dL=dLturb)
               end if
            end if
            if (any(iflag(1:npl) /= 0)) call swiftest_drift_discard_errors(self, nbody_system, iflag)
         end if

         self%lmask(1:npl) = self%status(1:npl) /= INACTIVE
      end select

      return

   contains

      pure function ctr(i) result(c)
         !! author: David A. Minton
         !!
         !! Counter of the turbulent kicks of body i in this drift
         implicit none
         integer(I4B), intent(in)   :: i
            !! Index of the body
         integer(I8B), dimension(4) :: c
            !! Counter of the random number generator for the body, with its last word zero

         c = [iand(int(self%id(i), kind=I8B), MASK32), step_word, int(STREAM_TURB_DRIFT, I8B) * 65536_I8B, 0_I8B]

         return
      end function ctr

   end subroutine lipad_gas_drift_pl

   module subroutine lipad_gas_pebble_lz_kick_system(self, param, dt)
      !! author: David A. Minton
      !!
      !! Gives embryos and sub-embryos part of the z angular momentum they are owed for the pebbles they accreted without
      !! taking their momentum (lipad_util_generate_collision_system): over dt, the fraction LIPAD_LZ_RELEASE_RATE dt / P of
      !! what is owed, with P the orbital period at the body's distance from the z axis, as a kick along the azimuth. What
      !! is owed thus decays over ten local orbits. The kicks are booked in the ledger entry "pebble_angmom".
      !!
      !! Adapted from Hal Levison's LIPAD routine bondi_migrate_kick (swift_lipadBC.f), which is applied, as here, in each
      !! half of the statistical step.
      implicit none
      ! Arguments
      class(lipad_nbody_system),  target, intent(inout) :: self
         !! LIPAD nbody system object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                   intent(in)    :: dt
         !! Time interval
      ! Internals
      integer(I4B) :: i
      real(DP) :: rcyl, period, dlz, dvphi
      real(DP), dimension(:,:), allocatable :: dv
      logical, dimension(:), allocatable :: lkicked

      if (lipad_nlz_state == 0) return
      select type(pl => self%pl)
      class is (lipad_pl)
         if (pl%nbody == 0) return
         if (.not. any(pl%lz_pending(1:pl%nbody) /= 0.0_DP)) return
         allocate(dv(NDIM, pl%nbody), source=0.0_DP)
         allocate(lkicked(pl%nbody), source=.false.)
         do i = 1, pl%nbody
            if ((pl%lz_pending(i) == 0.0_DP) .or. (pl%Gmass(i) < param%GMTINY) .or. (pl%mass(i) <= 0.0_DP)) cycle
            rcyl = norm2(pl%rh(1:2, i))
            if (rcyl <= 0.0_DP) cycle
            period = TWOPI * sqrt(rcyl**3 / self%cb%Gmass)
            dlz = LIPAD_LZ_RELEASE_RATE * pl%lz_pending(i) * dt / period
            dvphi = dlz / (rcyl * pl%mass(i))
            dv(1, i) = -dvphi * pl%rh(2, i) / rcyl
            dv(2, i) = dvphi * pl%rh(1, i) / rcyl
            pl%lz_pending(i) = pl%lz_pending(i) - dlz
            lkicked(i) = .true.
         end do
         if (any(lkicked(:))) call self%apply_kicks(param, dv, lkicked, "pebble_angmom")
      end select

      return
   end subroutine lipad_gas_pebble_lz_kick_system

   module subroutine lipad_gas_dust_sweep_system(self, param, t, dt)
      !! author: David A. Minton
      !!
      !! Pebbles sweep up dust (LIPAD_DUST_ACCRETION). Each planetesimal of a tracer below LIPAD_RADIUS_COLLIDE_MIN gains
      !!
      !! \( \Delta m = \rho_d \, \pi s^2 \, u \, \Delta t \),
      !!
      !! geometric sweep-up at its speed u relative to the gas, with which the dust moves. The dust of each annulus of the disk
      !! grid lies in a layer \( \rho_d = \Sigma_d \exp(-z^2/z_d^2) / (\sqrt{\pi} z_d) \), with \( \Sigma_d \) its reservoir over
      !! the annulus area and \( z_d \) LIPAD_DUST_SCALE_RATIO times the gas scale length. No pebble takes more than the
      !! reservoir holds: if together the pebbles of an annulus would, each takes the same fraction of its share. The
      !! tracer's mass stays the same, so the number of planetesimals it stands for falls; the growth of the mass it stands
      !! for is kept in dust_growth, and the tracer is split once that reaches 2 (lipad_gen_dust_split_system).
      !!
      !! Adapted from Hal Levison's LIPAD routine dust_acc (swift_lipadBC.f). LIPAD's midplane dust density,
      !! \( \Sigma_d / \sqrt{2 z_d} \), is not a density; the one used here is that of the layer above. LIPAD lets the reservoir
      !! go below zero and then resets it to zero, creating mass; here the pebbles take no more than it holds. LIPAD also
      !! takes from the reservoir only what the planetesimals in the tracer's own mass sweep up, though the tracer stands
      !! for dust_growth times as many; here the reservoir pays for all of them, so that the mass the tracers stand for
      !! plus the dust is conserved. LIPAD also
      !! takes from the reservoir only what the planetesimals in the tracer's own mass sweep up, though the tracer stands
      !! for dust_growth times as many; here the reservoir pays for all of them, so that the mass the tracers stand for
      !! plus the dust is conserved.
      implicit none
      ! Arguments
      class(lipad_nbody_system),  target, intent(inout) :: self
         !! LIPAD nbody system object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                   intent(in)    :: t
         !! Simulation time
      real(DP),                   intent(in)    :: dt
         !! Step
      ! Internals
      integer(I4B) :: i, npl, ir, nr
      real(DP) :: fac, GMcb, rcyl, zs, zd, rho_g, cs, mfp, rho_d, area, s, m_ps
      real(DP), dimension(NDIM) :: vgas
      real(DP), dimension(:), allocatable :: dm, total, frac
      integer(I4B), dimension(:), allocatable :: iann
      logical :: lvalid
      type(lipad_parameters) :: gas

      if (.not. self%lipad_param%ldust_accretion) return
      if (.not. allocated(self%dust_reservoir)) return
      fac = self%lipad_param%gas_factor(t)
      if (fac <= 0.0_DP) return
      select type(pl => self%pl)
      class is (lipad_pl)
         npl = pl%nbody
         if (npl == 0) return
         nr = self%disk%nbin_r
         gas = self%lipad_param
         GMcb = self%cb%Gmass
         allocate(dm(npl), iann(npl), total(nr), frac(nr))
         dm(:) = 0.0_DP
         iann(:) = 0
         !$omp parallel do default(shared) schedule(static) &
         !$omp private(i, rcyl, ir, zs, zd, rho_g, cs, mfp, vgas, lvalid, area, rho_d, s, m_ps)
         do i = 1, npl
            if (pl%status(i) == INACTIVE) cycle
            if ((pl%lipad_class(i) /= LIPAD_CLASS_TRACER) .and. (pl%lipad_class(i) /= LIPAD_CLASS_DUST)) cycle
            s = pl%radius_ps(i)
            if ((s <= 0.0_DP) .or. (s >= gas%radius_collide_min)) cycle
            rcyl = hypot(pl%rh(1, i), pl%rh(2, i))
            ir = self%disk%bin_r(rcyl)
            if (ir == 0) cycle
            if (self%dust_reservoir(ir) <= 0.0_DP) cycle
            call gas_local(gas, GMcb, fac, pl%rh(:, i), rho_g, cs, mfp, vgas, lvalid)
            if (.not. lvalid) cycle
            zs = lipad_kernel_gas_scale_height(gas%gas_scale_height0, rcyl, gas%gas_r_ref, gas%gas_flare)
            zd = gas%dust_scale_ratio * zs
            area = PI * (self%disk%r_edge(ir)**2 - self%disk%r_edge(ir - 1)**2)
            rho_d = self%dust_reservoir(ir) / area / (sqrt(PI) * zd) * exp(-(pl%rh(3, i) / zd)**2)
            m_ps = pl%mass_ps(i) - pl%mass_ps_comp(i)
            ! Mass swept up by all the planetesimals the tracer stands for, including those its growth by dust has added
            dm(i) = (pl%mass(i) * pl%dust_growth(i) / m_ps) * rho_d * PI * s**2 * norm2(pl%vh(:, i) - vgas(:)) * dt
            iann(i) = ir
         end do
         !$omp end parallel do
         if (.not. any(dm(:) > 0.0_DP)) return

         ! Shares of the reservoir, summed in body order so that they do not depend on the number of threads
         total(:) = 0.0_DP
         do i = 1, npl
            if (iann(i) > 0) total(iann(i)) = total(iann(i)) + dm(i)
         end do
         frac(:) = 1.0_DP
         where (total(:) > self%dust_reservoir(:)) frac(:) = self%dust_reservoir(:) / total(:)
         do i = 1, npl
            if (iann(i) == 0) cycle
            ir = iann(i)
            m_ps = pl%mass_ps(i) - pl%mass_ps_comp(i)
            ! Growth of each planetesimal. It is added plainly, leaving the compensation of the collisions as it is: a
            ! restart keeps only the compensated sum, so a compensated add here would depart from it in the last bits
            pl%mass_ps(i) = pl%mass_ps(i) + frac(ir) * dm(i) * m_ps / (pl%mass(i) * pl%dust_growth(i))
            pl%dust_growth(i) = pl%dust_growth(i) * (pl%mass_ps(i) - pl%mass_ps_comp(i)) / m_ps
            pl%radius_ps(i) = (3 * (pl%mass_ps(i) - pl%mass_ps_comp(i)) / (4 * PI * pl%density(i)))**THIRD
         end do
         where (total(:) > 0.0_DP) self%dust_reservoir(:) = max(self%dust_reservoir(:) - frac(:) * total(:), 0.0_DP)
         call self%store_dust(param)
         self%lfield_current = .false.
      end select

      return
   end subroutine lipad_gas_dust_sweep_system


   module subroutine lipad_gas_turbulence_field_system(self, param, t)
      !! author: David A. Minton
      !!
      !! Strength of the shear turbulence in each annulus of the disk field (LIPAD_TURB_SHEAR): the square root of the
      !! diffusion coefficient that holds the settled layers of the size bins with mean Stokes number up to
      !! LIPAD_TURB_TAUS_MAX at the midplane solid-to-gas density ratio LIPAD_TURB_DENSITY_RATIO,
      !!
      !! \[ \sqrt{D} = f \frac{\Omega}{\sqrt{\pi} \epsilon \rho_g} \sum_k \Sigma_k \sqrt{t_{s,k}
      !!      \frac{1 + \tau_k^2}{1 + 4 \tau_k^2}} \]
      !!
      !! with f = LIPAD_TURB_FACTOR, epsilon = LIPAD_TURB_DENSITY_RATIO, rho_g the midplane gas density at the centre of the
      !! annulus, and Sigma_k, t_s,k and tau_k the surface density, mean stopping time and mean Stokes number of size bin k.
      !! A layer of scale height \( h_k = \sqrt{D / (\Omega \tau_k f_k)} \), with \( f_k = (1+\tau_k^2)/(1+4\tau_k^2) \)
      !! (close to the form of Youdin & Lithwick 2007), has a midplane density Sigma_k / (sqrt(pi) h_k), so
      !! this D gives the layers together the density epsilon rho_g. The kicks (lipad_gas_turbulence_kick_system) are
      !! isotropic, so they diffuse each direction with D/6, and the factor \( \sqrt6 \) here makes the vertical diffusion
      !! the D the layers need. There is none where there are no such solids, where
      !! (with LIPAD_TURB_CUT) their midplane density already reaches epsilon rho_g, or where their surface density exceeds
      !! LIPAD_TURB_STOG_MAX times that of the gas.
      !!
      !! Adapted from Hal Levison's LIPAD routine build_disk (swift_lipadBC.f), with this difference: LIPAD has no factor
      !! \( \sqrt6 \), so its layers settle past the target ratio, about \( \sqrt6 \) thinner than intended (and with
      !! LIPAD_TURB_CUT the turbulence then switches off and the layers collapse). LIPAD_TURB_FACTOR = 1/sqrt(6)
      !! reproduces LIPAD.
      implicit none
      ! Arguments
      class(lipad_nbody_system),  target, intent(inout) :: self
         !! LIPAD nbody system object
      class(swiftest_parameters), intent(in)    :: param
         !! Current run configuration parameters
      real(DP),                   intent(in)    :: t
         !! Simulation time
      ! Internals
      real(DP), parameter :: SQRT6 = 2.449489742783178_DP
         !! Makes the vertical diffusion of the isotropic kicks the D the layers need
      integer(I4B) :: ir, k, nr
      real(DP) :: fac, GMcb, rc, omega, turbsum, solidden, sdtot, surf, tsl, tau, zs, rho_g, sig_g

      associate(lp => self%lipad_param, disk => self%disk)
         if (.not. (lp%lturbulence .and. lp%lturb_shear)) return
         nr = disk%nbin_r
         if (allocated(self%turb_sqrt_diff)) deallocate(self%turb_sqrt_diff)
         allocate(self%turb_sqrt_diff(nr), source=-1.0_DP)
         fac = lp%gas_factor(t)
         if (fac <= 0.0_DP) return
         GMcb = self%cb%Gmass
         do ir = 1, nr
            rc = disk%r_center(ir)
            omega = sqrt(GMcb / rc**3)
            turbsum = 0.0_DP
            solidden = 0.0_DP
            sdtot = 0.0_DP
            do k = 1, disk%nbin_s
               if ((disk%Gmass(ir, k) <= 0.0_DP) .or. (disk%number(ir, k) <= 0.0_DP)) cycle
               tau = disk%taus_mean(ir, k)
               if (tau > lp%turb_taus_max) cycle
               surf = disk%Gmass(ir, k) / param%GU / disk%area(ir)
               sdtot = sdtot + surf
               tsl = tau / omega
               turbsum = turbsum + surf * sqrt(tsl * (1.0_DP + tau**2) / (1.0_DP + 4 * tau**2))
               solidden = solidden + disk%n0(ir, k) * disk%Gmass(ir, k) / disk%number(ir, k) / param%GU
            end do
            if (solidden <= 0.0_DP) cycle
            zs = lipad_kernel_gas_scale_height(lp%gas_scale_height0, rc, lp%gas_r_ref, lp%gas_flare)
            rho_g = fac * lipad_kernel_gas_density(lp%gas_density0, rc, 0.0_DP, lp%gas_r_ref, lp%gas_density_index, zs)
            if (rho_g <= 0.0_DP) cycle
            sig_g = sqrt(PI) * zs * rho_g
            if ((lp%lturb_cut .and. (solidden / rho_g >= lp%turb_density_ratio)) .or. (sdtot / sig_g > lp%turb_stog_max)) cycle
            self%turb_sqrt_diff(ir) = SQRT6 * lp%turb_factor * turbsum * omega / (sqrt(PI) * lp%turb_density_ratio * rho_g)
         end do
      end associate

      return
   end subroutine lipad_gas_turbulence_field_system


   module subroutine lipad_gas_turbulence_kick_system(self, param, t, dt)
      !! author: David A. Minton
      !!
      !! Turbulent kicks over dt on the tracers whose drag acts in the statistical step (drag_regime = LIPAD_DRAG_SPLIT):
      !! \( \sqrt{D \Delta t} / t_s \) in a random direction, with t_s the tracer's stopping time and sqrt(D) from
      !! turb_sqrt_diff. Tracers with shorter stopping times are kicked within the drift (lipad_gas_drift_pl). The kicks are
      !! booked in the ledger entry "turbulence".
      !!
      !! Adapted from Hal Levison's LIPAD routine turb_kick1_slow (swift_lipadBC.f), which kicks every body after each drag
      !! substep of the N-body drift. For these tracers, whose stopping times are many statistical steps, one kick of the
      !! same rms size per half step diffuses their velocities in the same way.
      implicit none
      ! Arguments
      class(lipad_nbody_system),  target, intent(inout) :: self
         !! LIPAD nbody system object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                   intent(in)    :: t
         !! Simulation time
      real(DP),                   intent(in)    :: dt
         !! Time interval
      ! Internals
      integer(I4B) :: i, npl
      integer(I8B) :: step_word
      integer(I8B), dimension(2) :: key
      integer(I8B), parameter :: MASK32 = 4294967295_I8B
      real(DP) :: fac, GMcb, sq
      real(DP), dimension(:,:), allocatable :: dv
      logical, dimension(:), allocatable :: lkicked

      if (dt <= 0.0_DP) return
      if (.not. self%lipad_param%lturbulence) return
      select type(pl => self%pl)
      class is (lipad_pl)
         npl = pl%nbody
         if (npl == 0) return
         if (.not. allocated(pl%tstop)) return
         fac = self%lipad_param%gas_factor(t)
         if (fac <= 0.0_DP) return
         GMcb = self%cb%Gmass
         key = self%lipad_param%rng_key
         step_word = self%rng_counter(param, t)
         allocate(dv(NDIM, npl), source=0.0_DP)
         allocate(lkicked(npl), source=.false.)
         do i = 1, npl
            if (pl%status(i) == INACTIVE) cycle
            if (pl%lipad_class(i) /= LIPAD_CLASS_TRACER) cycle
            if (pl%drag_regime(i) /= LIPAD_DRAG_SPLIT) cycle
            if ((pl%tstop(i) <= 0.0_DP) .or. (pl%tstop(i) >= LIPAD_TSTOP_NONE)) cycle
            sq = turb_sqrt_diff(self%lipad_param, self%disk, self%turb_sqrt_diff, GMcb, fac, pl%rh(:, i))
            if (sq <= 0.0_DP) cycle
            dv(:, i) = sq * sqrt(dt) / pl%tstop(i) &
                       * turb_direction(key, [iand(int(pl%id(i), kind=I8B), MASK32), step_word, &
                                              int(STREAM_TURB_STAT, I8B) * 65536_I8B, 0_I8B])
            lkicked(i) = .true.
         end do
         if (any(lkicked)) call self%apply_kicks(param, dv, lkicked, "turbulence")
      end select

      return
   end subroutine lipad_gas_turbulence_kick_system

end submodule s_lipad_gas
