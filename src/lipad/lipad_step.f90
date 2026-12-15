! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(lipad) s_lipad_step
   !! author: David A. Minton
   !!
   !! Time stepping for the SyMBA-LIPAD integrator.
   use swiftest
contains

   module subroutine lipad_step_orbits(self, param, t, dt)
      !! author: David A. Minton
      !!
      !! Advance the orbits of the LIPAD nbody system by one N-body step. The spin and tide half-steps, the central body's
      !! rotation phase and the time update bracket this whole step, statistical operator included (swiftest_step_system).
      !!
      !! The statistical operator S acts on a longer step, dt_stat = nstat_ratio * dt, than the SyMBA map N. The two are
      !! combined by symmetric operator splitting over each block of nstat_ratio N-body steps:
      !! \( S(dt_{stat}/2) \, N(dt)^{n} \, S(dt_{stat}/2) \). The statistical operator sits outside the symplectic map, so
      !! dt_stat could later be made adaptive without affecting the SyMBA integration.
      !!
      !! With embryo fragmentation, each step opens by completing the exchanges of mass of the pairs that have bounced and
      !! separated (lipad_emfrag_update_system).
      !!
      !! How gas drag is integrated for each body (lipad_gas_set_drag_regimes_system) is chosen when a block opens and kept
      !! until it closes, so that a body in the statistical operator gets both of its half steps.
      !!
      !! In LIPAD the statistical step is likewise an integer multiple of the N-body step (ndtrat), with drag and
      !! self-gravity kicks applied in half steps around it (Levison, Duncan & Thommes 2012, Section 2.1.1; main program of
      !! swift_lipadBC.f).
      implicit none
      ! Arguments
      class(lipad_nbody_system),  target, intent(inout) :: self
         !! LIPAD nbody system object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                   intent(in)    :: t
         !! Simulation time
      real(DP),                   intent(in)    :: dt
         !! Current N-body stepsize
      ! Internals
      real(DP) :: dt_stat

      dt_stat = self%lipad_param%nstat_ratio * dt

      ! Pairs that bounced in the last step exchange mass once they have separated, as LIPAD does at the start of each 
      ! step (emfrac_update)
      call self%emfrag_update(param, t)

      if (self%istat_step == 0) then
         ! The block opens in phase 0 of the random number counters, as it does in a run restarted here
         self%stat_phase = 0
         ! Tracers scheduled in LIPAD_GEN_FILE join at the opening of a block, before the disk field is rebuilt (LIPAD's
         ! gen_part, called before its disk update)
         call self%generate(param, t)
         ! Tracers grown by dust are split (LIPAD's dust_acc_gen, after gen_part)
         call self%dust_split(param, t)
         ! The gaps and the drag regimes hold for the whole block, so that each body gets both half steps of the operator
         ! it is in
         call self%find_gaps(param)
         call self%set_drag_regimes(param, t)
         call self%stat_step(param, t, 0.5_DP * dt_stat)
      end if

      call symba_step_orbits(self, param, t, dt)
      self%lfield_current = .false.

      self%istat_step = self%istat_step + 1
      if (self%istat_step >= self%lipad_param%nstat_ratio) then
         self%stat_phase = 1
         call self%stat_step(param, t + dt, 0.5_DP * dt_stat)
         self%istat_step = 0
      end if

      return
   end subroutine lipad_step_orbits


   module subroutine lipad_step_statistical_system(self, param, t, dt)
      !! author: David A. Minton
      !!
      !! Apply the statistical (sub-grid) operator over the interval dt.
      !!
      !! The operator first removes dust tracers if LIPAD_DUST = DISCARD (lipad_util_discard_dust_system), and promotes to
      !! sub-embryos the tracers whose planetesimals have grown, in earlier collisions, to the tracer's whole mass
      !! (lipad_util_promote_system). It then applies
      !! the smooth velocity operators, which need only the gas disk model and the body states:
      !!
      !! - aerodynamic gas drag on bodies whose stopping time is long compared to the statistical step 
      !!   (lipad_gas_drag_system); shorter stopping times are handled in the N-body drift (lipad_gas_drift_pl)
      !! - with LIPAD_SHORT_TSTOP, the release of the angular momentum that sub-embryos are owed for accreted pebbles
      !!   (lipad_gas_pebble_lz_kick_system)
      !! - Type I migration and eccentricity and inclination damping by the gas disk (lipad_gas_type1_system)
      !! - the radial self-gravity of the tracer disk on tracers and sub-embryos (lipad_pm_kick_system)
      !!
      !! It then brings the derived state up to date: body classes (which change after collisions or discards in the N-body
      !! step), the orbital elements of tracers, and the disk field. The closing half step of one block and the opening half
      !! step of the next act on the same state, so this refresh is skipped when nothing has changed since the last one
      !! (lfield_current).
      !!
      !! Last come the discrete Monte Carlo events, sampled against the disk field:
      !!
      !! - statistical collisions between tracers, which damp their velocities and grow or fragment their planetesimals
      !!   (lipad_collide_damping_system), or, with LIPAD_COLLISION_KERNEL = PRODUCT, the mergers of Wetherill's (1990)
      !!   test kernel in their place (lipad_collide_product_kernel_system)
      !! - viscous stirring between tracers (lipad_stir_viscous_system)
      !! - dynamical friction on tracers and sub-embryos (lipad_dynfric_system)
      !!
      !! All three sample the same disk field, built before any of them acts, as LIPAD builds its field once per step.
      !!
      !! Last, sub-embryos migrate under the statistical encounters of their planetesimal neighbors
      !! (lipad_migrate_system); the migration rates are evaluated every LIPAD_MIGRATION_DT, and after any promotion.
      !! With LIPAD_MASS_TRANSFER, tracers whose planetesimals have grown by sweeping up planetesimals at least two size
      !! bins smaller then turn tracers of those bins into copies of their size (lipad_collide_mass_transfer_system).
      !! With LIPAD_BONDI, the mean flow of the disk field is then copied to the massive bodies for the N-body collision
      !! test (lipad_util_set_flow_system).
      !!
      !! Energy bookkeeping: the system energy counts only the pairs that interact (swiftest_util_pair_interacts, with
      !! GMfull = GMEMBRYO), so any operator that changes which pairs interact, or that changes velocities or masses,
      !! changes the energy by a known amount. Each operator books that change in its own ledger entry, so that the
      !! remaining energy error measures integration error alone.
      implicit none
      ! Arguments
      class(lipad_nbody_system),  target, intent(inout) :: self
         !! LIPAD nbody system object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                   intent(in)    :: t
         !! Simulation time
      real(DP),                   intent(in)    :: dt
         !! Time interval covered by this application of the statistical operator
      class(lipad_pl), pointer :: pl

      if (dt <= 0.0_DP) return

      if (self%lipad_param%ldust_discard) call self%discard_dust(param)
      self%lpromoted = .false.
      call self%promote(param)
      call self%gas_drag(param, t, dt)
      if (self%lipad_param%lshort_tstop) call self%pebble_lz_kick(param, dt)
      call self%type1(param, t, dt)
      call self%self_gravity(param, t, dt)

      ! Pebbles sweep up dust, which changes their stopping times, before the disk field is rebuilt (LIPAD's dust_acc,
      ! called with the disk update)
      call self%dust_sweep(param, t, dt)

      call lipad_parts(self, pl=pl)
      if (pl%nbody == 0) return
      if (.not. self%lfield_current) then
         call pl%classify(param, self%lipad_param)
         call pl%xv2aei(self%cb)
         if (self%lipad_param%lshort_tstop) then
            call self%stopping_times(param, t)
            call self%disk%build(pl, self%cb%Gmass, self%lipad_param%taus_cut)
         else
            call self%disk%build(pl)
         end if
         call self%disk%find_isolation(self%cb%Gmass, self%lipad_param%isolation_ch, self%lipad_param%isolation_nbin)
         call self%turbulence_field(param, t)
         self%lfield_current = .true.
      end if

      call self%turbulence_kick(param, t, dt)

      call self%collisional_damping(param, t, dt)
      call self%coagulate_product(param, t, dt)
      call self%viscous_stirring(param, t, dt)
      call self%dynamical_friction(param, t, dt)
      call self%migrate(param, t, dt)

      ! Tracers that have grown by sweeping up much smaller planetesimals take their mass from the tracers of those size
      ! bins (LIPAD's mxfer, which LIPAD calls just before it rebuilds the disk field)
      call self%mass_transfer(param, t)

      ! The N-body collision test sees the mean flow only through the bodies
      if (self%lipad_param%lbondi) call self%set_flow()

      return
   end subroutine lipad_step_statistical_system

end submodule s_lipad_step
