! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(ringmoons) s_ringmoons_step
   use swiftest
contains

   module subroutine ringmoons_step_restructure_seed(self, cb, ring, param)
      !! author: David A. Minton
      !!
      !! Turns seeds destroyed inside the rigid Roche limit into ring material, spreading their mass and angular momentum
      !! over the ring, and spawns new seeds in the ring bins beyond the fluid Roche limit that have enough mass.
      use, intrinsic :: ieee_exceptions
      implicit none
      ! Arguments
      class(ringmoons_seed),      intent(inout) :: self
         !! Ringmoons seed object
      class(swiftest_cb),         intent(inout) :: cb
         !! Swiftest central body object
      class(ringmoons_ring),      intent(inout) :: ring
         !! Ringmoons ring object
      class(swiftest_parameters), intent(in)    :: param
         !! Current run configuration parameters
      ! Internals
      integer(I4B)                        :: i, j, nbin, rbin
      logical                             :: destructo
      real(DP), parameter                 :: NOSPAWN_THRESHOLD_SIGMA = 0.1_DP
         !! Threshold surface mass density below which seeds cannot spawn in units of kg/m^2
      real(DP), parameter                 :: dzone_width = 0.025_DP
         !! Width of the destruction zone as a fraction of the RRL distance
      real(DP)                            :: Lseed_orig, c, dr, Lring, deltaL
      real(DP)                            :: dt, dtleft
      logical                             :: stepfail
      class(ringmoons_ring), allocatable  :: seedring
      real(DP), dimension(:), allocatable :: Tring
      integer(I4B)                        :: iter
      integer(I4B), parameter             :: MAX_TORQUE_PASSES = 1000
         !! Most ring steps used to put a destroyed seed's angular momentum into the ring
      logical, dimension(size(IEEE_ALL))      :: fpe_halting_modes

      ! Guard against underflow errors when rings surface mass density gets too small
      call ieee_get_halting_mode(IEEE_ALL, fpe_halting_modes)
      call ieee_set_halting_mode(ieee_underflow, .false.)

      ! First convert any recently destroyed satellites into ring material
      destructo = .false.
      associate(seed => self)
         if (seed%nbody > 0) then
            do i = 1, seed%nbody
               if (seed%status(i) == ACTIVE) then
                  if (seed%a(i) <= ring%RRL) then   ! Destroy the satellite!
                     write(*,*) 'We are on our way to destruction!'
                     ! DESTRUCTION_EVENT = .true.
                     ! DESTRUCTION_COUNTER = 0
                     seed%status(i) = INACTIVE
                  end if
               end if
            end do

            do i = 1, seed%nbody
               if ((seed%status(i) == INACTIVE).and.(seed%mass(i) > 0.0_DP)) then
                  destructo = .true.
                  Lseed_orig = seed%mass(i) * sqrt(seed%mu(i) * seed%a(i))

                  allocate(seedring, source=ring)
                  seedring%mass(:) = 0.0_DP
                  seedring%Torque_body(:) = 0.0_DP

                  ! Spread the mass over the ring in an approximately Gaussian distribution about the seed. The weights
                  ! are normalized over the bins, so that all of the seed's mass goes into the ring however coarsely the
                  ! bins sample the Gaussian
                  c = dzone_width * seed%a(i)
                  rbin = ring%find_bin(seed%a(i))
                  do nbin = seedring%inside + 1, seedring%nbins - 1
                     dr = 0.5_DP * seedring%X(nbin) * seedring%deltaX
                     seedring%mass(nbin) = dr * exp(-(seedring%r(nbin) - seed%a(i))**2 / (2 * c**2))
                  end do
                  if (sum(seedring%mass(:)) > 0.0_DP) then
                     seedring%mass(:) = seed%mass(i) * seedring%mass(:) / sum(seedring%mass(:))
                  else
                     seedring%mass(max(seedring%inside + 1, min(rbin, seedring%nbins - 1))) = seed%mass(i)
                  end if

                  ! Offset in angular momentum
                  Lring = sum(seedring%mass(:) * seedring%Iz(:) * seedring%nkep(:))
                  deltaL = Lseed_orig - Lring

                  ! Apply a torque to the temporary ring to bring it back to the seed's original angular momentum. The
                  ! torque is spread over the bins in proportion to their mass and taken up implicitly, like the bodies'
                  ! torques, so no bin can go negative. A ring step takes up only part of it where it thins a bin, so the
                  ! rest is applied again in the next step, until all of deltaL is in the ring
                  dt = 1._DP
                  seedring%nu(1:ring%nbins) =  1._DP / (16 * 12 * dt / (seedring%deltaX)**2) / seedring%X2(1:ring%nbins)
                  seedring%sigma(:) = seedring%mass(:) / seedring%deltaA(:)
                  seedring%Torque(:) = 0.0_DP
                  allocate(Tring(0:seedring%nbins+1))
                  dtleft = dt
                  dt =  seedring%get_dt(dt)
                  do iter = 1, MAX_TORQUE_PASSES
                     if ((dtleft <= 0.0_DP) .and. (abs(deltaL) <= 4 * epsilon(1.0_DP) * abs(Lseed_orig))) exit
                     Tring(:) = 0.0_DP
                     Tring(1:seedring%nbins) = deltaL / dt * seedring%mass(1:seedring%nbins) &
                                                  / sum(seedring%mass(1:seedring%nbins))
                     seedring%Torque_body(:) = Tring(:)
                     call seedring%step(cb, dt, param, stepfail)
                     deltaL = deltaL - dt * sum(seedring%torque_frac(:) * Tring(:))
                     dtleft = dtleft - dt
                  end do
                  deallocate(Tring)

                  ring%mass(:) = ring%mass(:) + seedring%mass(:)
                  ring%sigma(:) = ring%mass(:) / ring%deltaA(:)
                  seed%mass(i) = 0.0_DP
                  deallocate(seedring) ! frees the object itself (and runs its finalizer) so it can be reallocated
               end if
            end do
            call seed%compact(ring)
            if (size(seed%status) > seed%nbody) seed%ringbin(seed%nbody+1:size(seed%status)) = -1
         end if

         ! Check to see if we can spawn seeds beyond the FRL
         do j = ring%iFRL, ring%nbins
            ! skip bins that don't have enough mass
            if (ring%sigma(j) * param%MU2KG/param%DU2M**2 < NOSPAWN_THRESHOLD_SIGMA) cycle

            ! skip bins that already have a seed
            if (seed%nbody > 0) then
               if (any(seed%ringbin(1:seed%nbody) == j)) cycle
            end if
            call seed%spawn(cb, ring, j, param)
         end do
         if (seed%nbody > 0) then
            where (seed%status(:) == ACTIVE)
               seed%ringbin(:) = ring%find_bin(seed%a(:))
            elsewhere
               seed%ringbin(:) = -1
            end where
         end if
      end associate

      call ieee_set_halting_mode(IEEE_ALL, fpe_halting_modes)

      return
   end subroutine ringmoons_step_restructure_seed

   module subroutine ringmoons_step_ring(self, cb, dt, param, stepfail)
      !! author: David A. Minton
      !!
      !! Evolves the ring surface density over one step by viscous spreading and torques, keeping the mass that leaves the
      !! ring in the ghost bins.
      !!
      !! The step is written for \( S = \sigma X \), with \( X = 2\sqrt{r} \) on a uniform grid (Bath & Pringle 1981,
      !! as ported by Hesselbrock & Minton 2017). The specific angular momentum \( \sqrt{GMr} = \sqrt{GM} X/2 \) is linear
      !! in X, so every exchange of mass between neighbouring bins in the scheme below changes the ring's angular momentum
      !! by exactly the torque that drives it, and viscous exchanges change it by nothing.
      !!
      !! - Viscous spreading is backward Euler, with the viscosity of the start of the step.
      !! - The torque on a bin moves that bin's own material (donor cell): a positive torque moves it out to the next bin
      !!   and a negative one in to the bin before. Moving \( 2\,dt\,|T| / (\Delta X \sqrt{GM}) \) of mass by one bin
      !!   changes the ring's angular momentum by \( T\,dt \).
      !! - The bodies' Lindblad torques (Torque_body) are proportional to the bin's surface density, so they are taken as
      !!   \( \tau S \), with \( \tau \) from the start of the step and S from the end. A bin then takes up the fraction
      !!   torque_frac = \( S_{new}/S \) of the torque the bodies put on it, and ringmoons_step_return_torque gives each
      !!   body exactly that. The other torques (Torque) are explicit.
      !!
      !! With both implicit terms, the matrix is diagonally dominant by columns when weighted by bin mass and its inverse
      !! is non-negative, so no bin can go negative however long the step. Only the explicit torques can do that, by moving
      !! more out of a bin than it holds; the step then fails and is repeated with a shorter one.
      use, intrinsic :: ieee_exceptions
      implicit none
      ! Arguments
      class(ringmoons_ring),      intent(inout) :: self
         !! Ringmoons ring object
      class(swiftest_cb),         intent(in)    :: cb
         !! Swiftest central body object
      real(DP),                   intent(in)    :: dt
         !! Stepsize
      class(swiftest_parameters), intent(in)    :: param
         !! Current run configuration parameters
      logical,                    intent(out)   :: stepfail
         !! True if the explicit torques would empty a bin: the step is then too long
      ! Internals
      real(DP), dimension(0:self%nbins+1) :: S, Snew, Sn2, fac, tau
      real(DP), dimension(self%nbins)     :: tri_lo, tri_di, tri_up, tri_rhs
      real(DP)                            :: flux_in, mass_in, mass_before, kt
      integer(I4B)                        :: i
      logical, dimension(size(IEEE_ALL))  :: fpe_halting_modes

      ! Guard against underflow errors when rings surface mass density gets too small
      call ieee_get_halting_mode(IEEE_ALL, fpe_halting_modes)
      call ieee_set_halting_mode(ieee_underflow, .false.)

      ! The ghost bins carry no surface density. Their mass may hold material that has left the ring (see below), and a
      ! surface density computed from it would give them a viscosity
      self%sigma(0) = 0.0_DP
      self%sigma(self%nbins+1) = 0.0_DP
      self%Gsigma(0) = 0.0_DP
      self%Gsigma(self%nbins+1) = 0.0_DP
      call self%update(cb, param)
      stepfail = .false.

      associate(ring => self, N => self%nbins)
         ! calculate yarkovsky-schach torque if flag is set
         if (param%lyarkovsky_schach) then
            call ring%yark_schach_torque(cb, param, ring%Torque(:))
         end if

         S(0) = 0.0_DP
         S(1:N) = ring%sigma(1:N) * ring%X(1:N)
         S(N+1) = 0.0_DP
         ring%Torque(0) = 0.0_DP
         ring%Torque(N+1) = 0.0_DP
         ! The ghost bins are not part of the solve, so they take up none of the torque the bodies put on what they hold:
         ! it goes back to the bodies
         ring%torque_frac(:) = 1.0_DP
         if (ring%Torque_body(0) /= 0.0_DP) ring%torque_frac(0) = 0.0_DP
         if (ring%Torque_body(N+1) /= 0.0_DP) ring%torque_frac(N+1) = 0.0_DP
         ring%Torque_body(0) = 0.0_DP
         ring%Torque_body(N+1) = 0.0_DP
         ! The ghost bins 0 and N+1 have no surface density in the solve, but their mass holds what flows out across
         ! the inner and outer edges (see the end of this routine), so it is kept
         ring%sigma(0) = 0.0_DP
         ring%sigma(N+1) = 0.0_DP

         ! With deltaA = PI/4 X**3 deltaX, the mass change of bin i is 3 PI dt / deltaX times the change of
         ! S(i) / fac(i), so in these units a torque T moves kt T
         kt = 2._DP / (3 * PI * sqrt(cb%Gmass))
         fac(:)  = 12 * dt / (ring%deltaX)**2  / ring%X2(:)

         ! Explicit torques, donor cell
         Sn2(1:N) = abs(ring%Torque(1:N)) - max(ring%Torque(0:N-1), 0.0_DP) - max(-ring%Torque(2:N+1), 0.0_DP)
         Sn2(1:N) = Sn2(1:N) * kt
         tri_rhs(1:N) = S(1:N) - fac(1:N) * Sn2(1:N)
         if (any(tri_rhs(1:N) < -epsilon(1._DP) * maxval(S(1:N)))) then
            stepfail = .true.
            call ieee_set_halting_mode(IEEE_ALL, fpe_halting_modes)
            return
         end if
         tri_rhs(1:N) = max(tri_rhs(1:N), 0.0_DP)

         ! The bodies' torques per unit S. A bin that the bodies emptied before this step takes up none of their torque
         tau(:) = 0.0_DP
         where (S(1:N) > 0.0_DP) tau(1:N) = ring%Torque_body(1:N) / S(1:N)
         where ((S(1:N) <= 0.0_DP) .and. (ring%Torque_body(1:N) /= 0.0_DP)) ring%torque_frac(1:N) = 0.0_DP

         ! Tridiagonal system for the new S. The ghost bins have S = 0, so their terms drop out of the first and last rows
         tri_di(1:N) = 1.0_DP + fac(1:N) * (2 * ring%nu(1:N) + kt * abs(tau(1:N)))
         tri_lo(1:N) = -fac(1:N) * (ring%nu(0:N-1) + kt * max(tau(0:N-1), 0.0_DP))
         tri_up(1:N) = -fac(1:N) * (ring%nu(2:N+1) + kt * max(-tau(2:N+1), 0.0_DP))
         ! Thomas algorithm: tri_up becomes the modified upper diagonal and tri_rhs the modified right-hand side. The
         ! matrix is diagonally dominant, so no pivoting is needed
         tri_up(1) = tri_up(1) / tri_di(1)
         tri_rhs(1) = tri_rhs(1) / tri_di(1)
         do i = 2, N
            tri_di(i) = tri_di(i) - tri_lo(i) * tri_up(i-1)
            tri_up(i) = tri_up(i) / tri_di(i)
            tri_rhs(i) = (tri_rhs(i) - tri_lo(i) * tri_rhs(i-1)) / tri_di(i)
         end do
         Snew(N) = tri_rhs(N)
         do i = N - 1, 1, -1
            Snew(i) = tri_rhs(i) - tri_up(i) * Snew(i+1)
         end do
         ! The inverse is non-negative, so only rounding can leave a bin below zero
         Snew(1:N) = max(Snew(1:N), 0.0_DP)
         where ((S(1:N) > 0.0_DP) .and. (ring%Torque_body(1:N) /= 0.0_DP)) ring%torque_frac(1:N) = Snew(1:N) / S(1:N)

         ! Mass that crosses the inner edge, in units of S: the viscous flux and what a negative torque on bin 1 moves in
         mass_before = sum(ring%sigma(1:N) * ring%deltaA(1:N))
         flux_in = (ring%nu(1) + kt * max(-tau(1), 0.0_DP)) * Snew(1) + kt * max(-ring%Torque(1), 0.0_DP)

         ring%sigma(1:N) = Snew(1:N) / ring%X(1:N)
         ring%Gsigma(1:N) = param%GU * ring%sigma(1:N)
         ring%mass(1:N) = ring%sigma(1:N) * ring%deltaA(1:N)
         ring%Torque(:) = 0.0_DP
         ring%Torque_body(:) = 0.0_DP

         ! Keep the mass that left the ring. What crossed the inner edge goes to bin 0, where the central body's
         ! accretion (ringmoons_util_accrete_cb) collects it. Everything else the step lost, which is the flow across the
         ! outer edge, goes to bin N+1 for ringmoons_step_outer_edge_to_seed to take out of the ring.
         mass_in = 3 * PI * dt / ring%deltaX * flux_in
         ring%mass(0) = ring%mass(0) + mass_in
         ring%mass(N+1) = ring%mass(N+1) + (mass_before - sum(ring%mass(1:N))) - mass_in
      end associate

      call ieee_set_halting_mode(IEEE_ALL, fpe_halting_modes)

      return
   end subroutine ringmoons_step_ring

   module subroutine ringmoons_step_seed(self, cb, ring, dt, param, stepfail, dTorque_bin, dtnext)
      !! author: David A. Minton
      !!
      !! Step the seeds forward in time: they accrete ring material (ringmoons_step_bodies), and seeds inside each other's
      !! feeding zones merge. The Lindblad torques between the seeds and the ring are returned in dTorque_bin for the ring
      !! step to take up; ringmoons_step_return_torque then gives the seeds their share.
      use, intrinsic :: ieee_exceptions
      implicit none
      ! Arguments
      class(ringmoons_seed),      intent(inout) :: self
         !! Ringmoons seed object
      class(swiftest_cb),         intent(inout) :: cb
         !! Swiftest central body object
      class(ringmoons_ring),      intent(inout) :: ring
         !! Ringmoons ring object
      real(DP),                   intent(in)    :: dt
         !! Stepsize
      class(swiftest_parameters), intent(in)    :: param
         !! Current run configuration parameters
      logical,                    intent(out)   :: stepfail
         !! True if the step failed to converge
      real(DP), dimension(:,:), allocatable, intent(out), optional :: dTorque_bin
         !! Lindblad torque of each seed (second index) on each ring bin (first index, from 0), integrated over dt. The
         !! seeds do not take it up here: ringmoons_step_return_torque gives them what the ring step takes up
      real(DP),                   intent(out), optional :: dtnext
         !! Longest step the seeds allow next (see ringmoons_step_bodies). If dt was too long, the step fails and this is
         !! the step to repeat it with
      ! Internals
      integer(I4B)                              :: i, j, nold
      real(DP), dimension(:,:), allocatable     :: Tbin
      real(DP)                                  :: Li, Lj, impact_b, dtmax
      real(DP), dimension(0:ring%nbins+1)        :: dTorque_ring, mringf, Torquei
      real(DP), dimension(self%nbody)            :: af, mf
      logical                                   :: chomped
      logical, dimension(size(IEEE_ALL))      :: fpe_halting_modes
      ! Guard against underflow errors when rings surface mass density gets too small
      call ieee_get_halting_mode(IEEE_ALL, fpe_halting_modes)
      call ieee_set_halting_mode(ieee_underflow, .false.)
      if (present(dtnext)) dtnext = huge(1.0_DP)
      associate(seed => self, Ns => self%nbody)
         stepfail = .false.
         if (seed%nbody == 0) then
            call ieee_set_halting_mode(IEEE_ALL, fpe_halting_modes)
            return
         end if

         Torquei(:) = ring%Torque(:)
         af(1:Ns) = seed%a(1:Ns)
         mf(1:Ns) = seed%mass(1:Ns)
         allocate(Tbin(0:ring%nbins+1, Ns))
         call ringmoons_step_bodies(af, mf, seed%density(1:Ns), ring, cb, dt, param, dTorque_ring, mringf, Tbin, dtmax, &
                                    stepfail)
         if (present(dtnext)) dtnext = dtmax
         if (stepfail) then
            call ieee_set_halting_mode(IEEE_ALL, fpe_halting_modes)
            return
         end if

         seed%a(1:Ns) = af(1:Ns)
         seed%mass(1:Ns) = mf(1:Ns)
         seed%Gmass(1:Ns) = param%GU * seed%mass(1:Ns)
         seed%mu(1:Ns) = cb%Gmass + seed%Gmass(1:Ns)
         ! Keep each seed's radius in step with its mass. ringmoons_util_convert_to_symba_pl uses it for the new body's radius and
         ! escape velocity, and a seed that only grew by accretion would otherwise keep the ring particle radius it
         ! spawned with
         where ((seed%status(1:Ns) == ACTIVE) .and. (seed%density(1:Ns) > 0.0_DP))
            seed%radius(1:Ns) = (3 * seed%mass(1:Ns) / (4 * PI * seed%density(1:Ns)))**THIRD
         end where
         ring%mass(:) = mringf(:)
         ring%sigma(:) = ring%mass(:) / ring%deltaA(:)
         call ring%reset(seed, cb, param)
         call ring%update(cb, param)
         ring%Torque(:) = Torquei(:)
         ring%Torque_body(:) = ring%Torque_body(:) + dTorque_ring(:) / dt
         seed%Torque(:) = 0.0_DP
         seed%ringbin(1:Ns) = ring%find_bin(seed%a(1:Ns))

         !I'm hungry! What's there to eat?! Look for neighboring seed
         chomped = .false.
         do i = 1, Ns
            if (seed%status(i) == ACTIVE) then
               do j = i + 1, Ns
                  if (seed%status(j) == ACTIVE) then
                  impact_b =  0.5_DP*(seed%a(i)+seed%a(j)) * ((seed%mass(i)+seed%mass(j)) / (3 * cb%mass))**THIRD
                  impact_b = impact_b * seed%feeding_zone_factor
                  if (abs(seed%a(i) - seed%a(j)) < impact_b) then
                     ! The merged seed keeps the id and info of the heavier seed, so that a seed made from a SyMBA
                     ! body keeps its history when it absorbs smaller seeds
                     if (seed%mass(j) > seed%mass(i)) then
                        seed%id(i) = seed%id(j)
                        seed%info(i) = seed%info(j)
                     end if
                     ! conserve both mass and angular momentum
                     Li = seed%mass(i) * sqrt(seed%mu(i) * seed%a(i))
                     Lj = seed%mass(j) * sqrt(seed%mu(j) * seed%a(j))
                     ! The merged seed answers for the torque both seeds put on the ring
                     Tbin(:, i) = Tbin(:, i) + Tbin(:, j)
                     seed%mass(i) = seed%mass(i) + seed%mass(j)
                     seed%Gmass(i) = param%GU * seed%mass(i)
                     seed%mu(i) = cb%Gmass + seed%Gmass(i)
                     seed%a(i) = ((Li + Lj) / seed%mass(i))**2 / seed%mu(i)
                     seed%density(i) = 0.5_DP * (seed%density(i) + seed%density(j))
                     seed%radius(i) = (3*seed%mass(i) / (4 * PI * seed%density(i)))**THIRD
                     seed%rhill(i) = seed%a(i) * (seed%mass(i) / (3 * cb%mass))**THIRD
                     ! deactivate particle
                     seed%status(j) = INACTIVE
                     seed%a(j) = 0.0_DP
                     seed%mass(j) = 0.0_DP
                     seed%mu(j) = 0.0_DP
                     seed%Gmass(j) = 0.0_DP
                     seed%radius(j) = 0.0_DP
                     seed%density(j) = 0.0_DP
                     seed%rhill(j) = 0.0_DP
                     chomped = .true.
                  end if
               end if
               end do
            end if
         end do
         if (chomped) then
            nold = seed%nbody
            Tbin = Tbin(:, pack([(i, i = 1, nold)], seed%status(1:nold) == ACTIVE))
            call seed%compact(ring)
            if (size(seed%status) > seed%nbody) seed%ringbin(seed%nbody+1:size(seed%status)) = 0
         end if
         stepfail = .false.
         if (present(dTorque_bin)) call move_alloc(Tbin, dTorque_bin)
      end associate

      call ieee_set_halting_mode(IEEE_ALL, fpe_halting_modes)

      return
   end subroutine ringmoons_step_seed

   subroutine ringmoons_step_bodies(abody, mbody, density, ring, cb, dt, param, dTorque_ring, mringf, dTorque_bin, dtmax, &
                                    stepfail)
      !! author: David A. Minton
      !!
      !! Advances the masses of a set of bodies (seeds or SyMBA massive bodies) that accrete from the ring over dt, and
      !! returns the Lindblad torques between them and the ring, to be taken up by the ring step. Together with
      !! ringmoons_step_ring and ringmoons_step_return_torque this is one first-order implicit-explicit step of the bodies
      !! and the ring, which conserves mass and angular momentum exactly:
      !!
      !! - The Lindblad torques are evaluated once, at the start of the step. The ring takes them up implicitly, and each
      !!   body then gets exactly the angular momentum the ring took up from it (ringmoons_step_return_torque).
      !! - The bodies in a ring bin accrete at rates proportional to the bin's mass, so the bin empties exponentially. The
      !!   rates are taken at the middle of the step, which makes the update second order, and it cannot overdraw the bin.
      !!   The bin's loss is shared among its bodies by their rates, and carries the bin's specific angular momentum
      !!   Iz nkep.
      !!
      !! A body's angular momentum is m sqrt(mu a), with mu = G (M + m); its semimajor axis follows from its angular
      !! momentum and mass. The torques make the step first order, so dtmax limits the step: it is the time over which the
      !! fastest-changing body's mass or angular momentum would change by the fraction BODY_DT_FRAC. A step more than
      !! BODY_DT_SLACK times longer than that fails, and changes nothing.
      implicit none
      ! Arguments
      real(DP), dimension(:),        intent(inout) :: abody
         !! Semimajor axis of each body
      real(DP), dimension(:),        intent(inout) :: mbody
         !! Mass of each body
      real(DP), dimension(:),        intent(in)    :: density
         !! Mass density of each body
      class(ringmoons_ring),         intent(inout) :: ring
         !! Ringmoons ring object at the start of the step (not changed)
      class(swiftest_cb),            intent(in)    :: cb
         !! Swiftest central body object
      real(DP),                      intent(in)    :: dt
         !! Step size
      class(swiftest_parameters),    intent(in)    :: param
         !! Current run configuration parameters
      real(DP), dimension(0:),       intent(out)   :: dTorque_ring
         !! Lindblad torque on each ring bin, integrated over dt
      real(DP), dimension(0:),       intent(out)   :: mringf
         !! Mass of each ring bin at the end of dt
      real(DP), dimension(0:, :),     intent(out)   :: dTorque_bin
         !! Lindblad torque of each body (second index) on each ring bin (first index), integrated over dt
      real(DP),                      intent(out)   :: dtmax
         !! Longest next step for the accuracy the bodies need
      logical,                       intent(out)   :: stepfail
         !! Set to .true. if a body would end up with no angular momentum
      ! Internals
      integer(I4B) :: i, b, Ns
      integer(I4B), dimension(size(abody)) :: ringbin
      real(DP), dimension(size(abody))     :: Tbody, mdot, rate, dm, L, mu, frate
      real(DP), dimension(0:ring%nbins+1)  :: sumrate, dloss

      Ns = size(abody)
      stepfail = .false.
      dtmax = huge(1.0_DP)
      mringf(:) = ring%mass(:)
      dTorque_ring(:) = 0.0_DP
      dTorque_bin(:,:) = 0.0_DP
      if (Ns == 0) return

      ringbin(:) = ring%find_bin(abody(:))
      Tbody(:) = 0.0_DP
      dTorque_ring(:) = dt * ring%get_lindblad_torque(cb, abody(:), mbody(:), Tbody(:), param, dTorque_bin)
      dTorque_bin(:,:) = dt * dTorque_bin(:,:)

      ! Accretion, implicit in each bin
      mdot(:) = ringmoons_dMdt(abody(:), mbody(:), density(:), ringbin(:), ring, cb, param)
      rate(:) = 0.0_DP
      do i = 1, Ns
         if ((mdot(i) > 0.0_DP) .and. (ring%mass(ringbin(i)) > 0.0_DP)) rate(i) = mdot(i) / ring%mass(ringbin(i))
      end do
      ! The bin empties exponentially, at the rates taken at the middle of the step (second order, and it cannot
      ! overshoot). Each body's rate per unit bin mass, mdot / M_b, goes as m**(4/3) (ringmoons_dMdt), so its value at the
      ! middle of the step follows from the body's mass there. The bin's loss is shared among its bodies by their rates
      sumrate(:) = 0.0_DP
      do i = 1, Ns
         sumrate(ringbin(i)) = sumrate(ringbin(i)) + rate(i)
      end do
      do i = 1, Ns
         b = ringbin(i)
         if (rate(i) > 0.0_DP) then
            dm(i) = ring%mass(b) * one_minus_exp(0.5_DP * dt * sumrate(b)) * rate(i) / sumrate(b)
            rate(i) = rate(i) * (1.0_DP + dm(i) / mbody(i))**(4.0_DP / 3.0_DP)
         end if
      end do
      sumrate(:) = 0.0_DP
      do i = 1, Ns
         sumrate(ringbin(i)) = sumrate(ringbin(i)) + rate(i)
      end do
      dloss(:) = 0.0_DP
      where (sumrate(:) > 0.0_DP) dloss(:) = ring%mass(:) * one_minus_exp(dt * sumrate(:))
      mringf(:) = ring%mass(:) - dloss(:)
      dm(:) = 0.0_DP
      do i = 1, Ns
         b = ringbin(i)
         if (rate(i) > 0.0_DP) dm(i) = dloss(b) * rate(i) / sumrate(b)
      end do

      mu(:) = cb%Gmass + param%GU * mbody(:)
      L(:) = mbody(:) * sqrt(mu(:) * abody(:))
      do i = 1, Ns
         b = ringbin(i)
         L(i) = L(i) + dm(i) * ring%Iz(b) * ring%nkep(b)
      end do
      ! How fast each body's mass and angular momentum change, for the step size
      where ((mbody(:) > 0.0_DP) .and. (L(:) > 0.0_DP))
         frate(:) = max(dm(:) / mbody(:), abs(sum(dTorque_bin(:,:), dim=1)) / L(:)) / dt
      elsewhere
         frate(:) = 0.0_DP
      end where
      if (maxval(frate(:)) > 0.0_DP) dtmax = BODY_DT_FRAC / maxval(frate(:))
      ! Divided rather than multiplied, as dtmax may still be huge() and the product would overflow
      if (dt / BODY_DT_SLACK > dtmax) then
         stepfail = .true.
         return
      end if

      where (mbody(:) > 0.0_DP)
         mbody(:) = mbody(:) + dm(:)
         mu(:) = cb%Gmass + param%GU * mbody(:)
         abody(:) = (L(:) / mbody(:))**2 / mu(:)
      end where

      return
   contains
      elemental function one_minus_exp(x) result(y)
         !! 1 - exp(-x), without the loss of precision of the difference when x is small
         real(DP), intent(in) :: x
            !! Argument of the exponential
         real(DP)             :: y
            !! 1 - exp(-x)
         if (abs(x) < 1e-4_DP) then
            y = x * (1.0_DP - x * (0.5_DP - x * (1.0_DP / 6.0_DP - x / 24.0_DP)))
         else
            y = 1.0_DP - exp(-x)
         end if
      end function one_minus_exp
   end subroutine ringmoons_step_bodies

   subroutine ringmoons_step_return_torque(abody, mbody, mu, dTorque_bin, torque_frac)
      !! author: David A. Minton
      !!
      !! Gives each body the angular momentum that the ring step took up from its Lindblad torques. The torque of every body
      !! on a ring bin is proportional to the bin's surface density, so when the implicit ring step takes up the fraction
      !! torque_frac of the torque on a bin, each body's torque on that bin is scaled by the same fraction. A body that puts
      !! dTorque_bin on the ring gets -torque_frac dTorque_bin from each bin, so the ring and the bodies exchange exactly the
      !! same angular momentum. A body's angular momentum is m sqrt(mu a).
      implicit none
      ! Arguments
      real(DP), dimension(:),    intent(inout) :: abody
         !! Semimajor axis of each body
      real(DP), dimension(:),    intent(in)    :: mbody
         !! Mass of each body
      real(DP), dimension(:),    intent(in)    :: mu
         !! G * (central body mass + body mass) for each body
      real(DP), dimension(0:, :), intent(in)    :: dTorque_bin
         !! Lindblad torque of each body (second index) on each ring bin (first index), integrated over the step
      real(DP), dimension(0:),   intent(in)    :: torque_frac
         !! Fraction of the bodies' torque that the ring took up in each bin
      ! Internals
      integer(I4B) :: i
      real(DP)     :: dL, L

      do i = 1, size(abody)
         if (mbody(i) <= 0.0_DP) cycle
         dL = -sum(torque_frac(:) * dTorque_bin(:, i))
         if (dL == 0.0_DP) cycle
         L = mbody(i) * sqrt(mu(i) * abody(i)) + dL
         abody(i) = (L / mbody(i))**2 / mu(i)
      end do

      return
   end subroutine ringmoons_step_return_torque

   function ringmoons_dMdt(a, mass, density, ringbin, ring, cb, param) result(mdot)
      !! Rate at which each input body (seed or massive body) accretes mass from the ring bin it is in
      use, intrinsic :: ieee_exceptions
      implicit none
      ! Arguments
      real(DP),     dimension(:), intent(in) :: a
         !! Semimajor axis of each body
      real(DP),     dimension(:), intent(in) :: mass
         !! Mass of each body
      real(DP),     dimension(:), intent(in) :: density
         !! Mass density of each body
      integer(I4B), dimension(:), intent(in) :: ringbin
         !! Ring bin each body is in
      class(ringmoons_ring),      intent(in) :: ring
         !! Ringmoons ring object
      class(swiftest_cb),         intent(in) :: cb
         !! Swiftest central body object
      class(swiftest_parameters), intent(in) :: param
         !! Current run configuration parameters
      real(DP), dimension(size(a))           :: mdot
         !! Mass accretion rate of each body
      ! Internals
      real(DP), dimension(size(a))           :: C
      real(DP), parameter                     :: eff2   = 1e-7_DP ! This term gets the growth rate to match up closely to Andy's
      real(DP), parameter                     :: growth_exp = 4._DP / 3._DP
      logical, dimension(size(IEEE_ALL))     :: fpe_halting_modes

      ! Guard against underflow errors when rings surface mass density gets too small
      call ieee_get_halting_mode(IEEE_ALL, fpe_halting_modes)
      call ieee_set_halting_mode(ieee_underflow, .false.)

      associate(Ns => size(a))
         ! Executable code
         where((a(1:Ns) > VSMALL).and.ring%mass(ringbin(1:Ns))/mass(1:Ns) > epsilon(1.0_DP))
            C(1:Ns) = 12*PI**(2._DP/3._DP)*(3._DP/(4*density(1:Ns)))**(1._DP/3._DP)*sqrt(param%GU)/sqrt(cb%mass)
            mdot(1:Ns) = C(1:Ns)*ring%sigma(ringbin(1:Ns))/(eff2*sqrt(a(1:Ns)))*abs(mass(1:Ns))**(growth_exp)
         elsewhere
            mdot(1:Ns) = 0.0_DP
         end where
      end associate

      call ieee_set_halting_mode(IEEE_ALL, fpe_halting_modes)
      return
   end function ringmoons_dMdt

   module subroutine ringmoons_addon_before_orbits(self, nbody_system, param, t, dt)
      !! author: David A. Minton
      !!
      !! Advances the ring and seeds by the first half of the step, before the orbital step. With
      !! ringmoons_addon_after_orbits this makes a symmetric split around the orbital step, similar to Salmon and Canup, 2019
      !! https://doi.org/10.3847/1538-4357/ab2b96: ring and seeds for dt/2, the orbits for dt, ring and seeds for dt/2, so
      !! that the ring, seeds, and n-body system are all at t + dt at the end of every step. The order inside each ring/seed
      !! half (accrete, seed, ring) is not reversed in the second half because the ring step uses the torques computed by the
      !! seed step. The tides on the seeds bracket the two halves, as the tides on the massive bodies bracket the whole step
      !! (see ringmoons_addon_tides). The shared step (swiftest_step_system) brackets both halves with the spin and tides.
      !!
      !! Adapted from Andrew Hesselbrock's  RING-MOONS Python scripts
      implicit none
      ! Arguments
      class(ringmoons_addon),       target, intent(inout) :: self
         !! Ringmoons add-on
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),           intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                             intent(in)    :: t
         !! Time at the start of the step
      real(DP),                             intent(in)    :: dt
         !! Step size

      call ringmoons_addon_tides(self, nbody_system, param, 0.5_DP * dt)
      if (param%lyarkovsky_schach) call ringmoons_step_set_lighting(self%ring, nbody_system, t + 0.25_DP * dt)
      call ringmoons_step_ring_and_particles(self, nbody_system, param, 0.5_DP * dt)

      return
   end subroutine ringmoons_addon_before_orbits

   module subroutine ringmoons_addon_after_orbits(self, nbody_system, param, t, dt)
      !! author: David A. Minton
      !!
      !! Advances the ring and seeds by the second half of the step, after the orbital step (see
      !! ringmoons_addon_before_orbits), then converts seeds and massive bodies into each other and merges seeds into the
      !! bodies whose feeding zones they are in.
      !! Seeds and massive bodies are converted into each other only once per step, after the second ring/seed half, when
      !! the ring, seeds, and n-body system are all synchronized at t + dt. Converting inside the sub-step loop would skip
      !! the remainder of the converted object's evolution for that step, and bodies added to pl_adds before the SyMBA step
      !! would be cleared by symba_step_reset_system.
      implicit none
      ! Arguments
      class(ringmoons_addon),       target, intent(inout) :: self
         !! Ringmoons add-on
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),           intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                             intent(in)    :: t
         !! Time at the start of the step
      real(DP),                             intent(in)    :: dt
         !! Step size
      ! Internals
      logical  :: lbook
      real(DP) :: E_before

      if (param%lyarkovsky_schach) call ringmoons_step_set_lighting(self%ring, nbody_system, t + 0.75_DP * dt)
      call ringmoons_step_ring_and_particles(self, nbody_system, param, 0.5_DP * dt)
      call ringmoons_addon_tides(self, nbody_system, param, 0.5_DP * dt)

      self%ring%t = t + dt

      ! Convert massive bodies that are too small or inside the rigid Roche limit to seeds, merge seeds into the bodies
      ! whose feeding zones they are in, then convert any sufficiently large seeds to massive bodies. Neither conversion
      ! can undo the other in the same step. Only runs with RINGMOONS_CONVERSIONS convert.
      if (param%lringmoons_conversions) then
         if (nbody_system%pl%nbody > 0) call self%convert_to_seed(nbody_system, param, t + dt)
         ! A body that became a seed inside the rigid Roche limit is turned into ring material now, as seed%restructure
         ! does at the end of every sub-step, so that no seed is left inside the rigid Roche limit at the end of the step.
         ! So is a swarm handed over as ring material, which is an inactive seed that still has mass.
         associate(seed => self%seed, ring => self%ring)
            if (any(((seed%status(1:seed%nbody) == ACTIVE) .and. (seed%a(1:seed%nbody) <= ring%RRL)) &
                    .or. ((seed%status(1:seed%nbody) == INACTIVE) .and. (seed%mass(1:seed%nbody) > 0.0_DP)))) then
               lbook = param%lenergy .and. (self%ledger_id > 0)
               if (lbook) then
                  call nbody_system%get_energy_and_momentum(param)
                  E_before = nbody_system%te + nbody_system%dbe_cb
               end if
               call seed%restructure(nbody_system%cb, ring, param)
               if (lbook) then
                  call nbody_system%get_energy_and_momentum(param)
                  call nbody_system%book_ledger(self%ledger_id, dE=nbody_system%te + nbody_system%dbe_cb - E_before)
               end if
            end if
         end associate
         ! Seeds in a body's feeding zone merge into it, as they would into a seed
         if ((nbody_system%pl%nbody > 0) .and. (self%seed%nbody > 0)) call self%merge_into_pl(nbody_system, param)
         if (self%seed%nbody > 0) call self%convert_to_pl(nbody_system, param, t + dt)
      end if

      return
   end subroutine ringmoons_addon_after_orbits

   subroutine ringmoons_addon_tides(self, nbody_system, param, dt)
      !! author: David A. Minton
      !!
      !! The tide raised on the central body by each seed over dt. It comes from Swiftest's tide kernel
      !! (swiftest_tides_pair), in the run's tide model and with the central body's tidal parameters, exactly as for the
      !! massive bodies. A seed is on a circular, prograde, equatorial orbit, so it enters the kernel as a body at its
      !! semimajor axis moving at the circular speed. The kernel works with the two-body orbit (the reduced mass), while a
      !! seed's angular momentum and energy are m sqrt(mu a) and m (mu / 2 - G M) / a (see ringmoons_addon_add_conservation),
      !! which differ from it at order m / M. So the seed takes exactly the z angular momentum the central body's spin gives
      !! up, and the heat is the energy the seed and the spin lose between them. The heat goes to the tides ledger. Seeds
      !! are taken to rotate synchronously, so the tide the central body raises on a seed, which on a circular orbit
      !! dissipates nothing, is left out.
      implicit none
      ! Arguments
      class(ringmoons_addon),       intent(inout) :: self
         !! Ringmoons add-on
      class(swiftest_nbody_system), intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: dt
         !! Time over which the tides act
      ! Internals
      integer(I4B)              :: i
      real(DP)                  :: response, heat, heat_kernel, dLz_spin, Lz_seed, mred, mu_pair, E_pair, E_seed
      real(DP), dimension(NDIM) :: rcb, vcb, rseed, vseed, spin, delta_spin_momentum

      if (.not. param%ltides) return
      associate(cb => nbody_system%cb, seed => self%seed, Ns => self%seed%nbody)
         if (Ns == 0) return
         if (param%itide_model == TIDE_MODEL_CONSTANT_Q) then
            if (cb%Q <= 0.0_DP) return
            response = cb%k2 / cb%Q
         else
            response = cb%k2 * cb%tlag
         end if
         if (response <= 0.0_DP) return

         spin(:) = cb%rot(:) * DEG2RAD
         delta_spin_momentum(:) = 0.0_DP
         heat = 0.0_DP
         do i = 1, Ns
            if ((seed%status(i) /= ACTIVE) .or. (seed%mass(i) <= 0.0_DP) .or. (seed%a(i) <= 0.0_DP)) cycle
            rcb(:) = 0.0_DP
            vcb(:) = 0.0_DP
            rseed(:) = [seed%a(i), 0.0_DP, 0.0_DP]
            vseed(:) = [0.0_DP, sqrt(seed%mu(i) / seed%a(i)), 0.0_DP]
            ! The two-body orbital energy and the seed's own energy and angular momentum before the tide
            mred = cb%mass * seed%mass(i) / (cb%mass + seed%mass(i))
            mu_pair = param%GU * (cb%mass + seed%mass(i))
            E_pair = mred * (0.5_DP * dot_product(vseed, vseed) - mu_pair / sqrt(dot_product(rseed, rseed)))
            E_seed = seed%mass(i) * (0.5_DP * seed%mu(i) - cb%Gmass) / seed%a(i)
            Lz_seed = seed%mass(i) * sqrt(seed%mu(i) * seed%a(i))
            dLz_spin = delta_spin_momentum(3)
            heat_kernel = 0.0_DP
            call swiftest_tides_pair(param, cb%mass, cb%radius, cb%Ip(3), response, seed%mass(i), dt, rcb, rseed, vcb, &
                                     vseed, spin, delta_spin_momentum, heat_kernel)
            dLz_spin = delta_spin_momentum(3) - dLz_spin
            rseed(:) = rseed(:) - rcb(:)
            vseed(:) = vseed(:) - vcb(:)
            ! The kernel's heat less the energy the two-body orbit gave up is the work done on the spin
            E_pair = mred * (0.5_DP * dot_product(vseed, vseed) - mu_pair / sqrt(dot_product(rseed, rseed))) - E_pair
            seed%a(i) = ((Lz_seed - dLz_spin) / seed%mass(i))**2 / seed%mu(i)
            E_seed = seed%mass(i) * (0.5_DP * seed%mu(i) - cb%Gmass) / seed%a(i) - E_seed
            heat = heat + heat_kernel + E_pair - E_seed
            seed%rhill(i) = seed%a(i) * (seed%mass(i) / cb%mass / 3)**THIRD
            seed%ringbin(i) = self%ring%find_bin(seed%a(i))
         end do
         ! The spin is kept as its value at the start plus the change since then (see swiftest_obl_set_cb_rot)
         call swiftest_obl_add_cb_spin(cb, delta_spin_momentum)
      end associate

      if (param%lenergy) then
         if (nbody_system%ledger_id_tides == 0) nbody_system%ledger_id_tides = nbody_system%get_ledger_id("tides")
         call nbody_system%book_ledger(nbody_system%ledger_id_tides, dE=-heat)
      end if

      return
   end subroutine ringmoons_addon_tides

   subroutine ringmoons_step_set_lighting(ring, nbody_system, t)
      !! author: David A. Minton
      !!
      !! Sets the light sources that the ring's Yarkovsky-Schach torque uses over a half-step, at the middle of the half-step
      !! (t): every luminous body but the central body, which casts the shadow. The half-step is short against the planet's
      !! year, so the lighting is held fixed across its sub-steps.
      implicit none
      ! Arguments
      class(ringmoons_ring),        intent(inout) :: ring
         !! Ringmoons ring object
      class(swiftest_nbody_system), intent(in)    :: nbody_system
         !! Swiftest nbody system object
      real(DP),                     intent(in)    :: t
         !! Time at which to light the ring
      ! Internals
      integer(I4B) :: nsrc
      real(DP), dimension(:,:), allocatable :: rsrc
      real(DP), dimension(:),   allocatable :: lum, radius

      call swiftest_radiation_sources(nbody_system, t, .true., nsrc, rsrc, lum, radius)
      ring%nlight = nsrc
      if (allocated(ring%light_r)) deallocate(ring%light_r, ring%light_lum, ring%light_radius)
      allocate(ring%light_r(NDIM, nsrc), ring%light_lum(nsrc), ring%light_radius(nsrc))
      ring%light_r(:, :) = rsrc(:, 1:nsrc)
      ring%light_lum(:) = lum(1:nsrc)
      ring%light_radius(:) = radius(1:nsrc)

      return
   end subroutine ringmoons_step_set_lighting


   subroutine ringmoons_step_ring_and_particles(self, nbody_system, param, dtstep)
      !! author: David A. Minton
      !!
      !! Advance the ring and seeds (accretion onto the central body, seed evolution, ring evolution, and seed restructuring)
      !! forward by dtstep, sub-stepping as needed for stability. A failed sub-step is restarted from the saved state with a
      !! smaller sub-step size. When energy is tracked, the change in the system energy over the half-step is booked to the
      !! "ringmoons" ledger entry.
      implicit none
      ! Arguments
      class(ringmoons_addon),       target, intent(inout) :: self
         !! Ringmoons add-on
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),           intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                             intent(in)    :: dtstep
         !! Total time to advance the ring and seeds
      ! Internals
      real(DP),     parameter             :: DTMIN_FAC = 1e-16_DP
      integer(I4B), parameter             :: SUBMAX = 2
      logical                             :: stepfail
      real(DP)                            :: dtring, dtleft
      real(DP),     dimension(:,:), allocatable :: Tbin_seed, Tbin_pl
      integer(I4B), dimension(:),   allocatable :: iring_pl
      real(DP),     dimension(:),   allocatable :: atmp, mtmp
      real(DP)                            :: dt_bodies, dtnext
      integer(I4B)                        :: loop, subcount
      class(ringmoons_ring), allocatable  :: old_ring
      class(ringmoons_seed), allocatable  :: old_seed
      class(swiftest_cb),    allocatable  :: old_cb
      logical                             :: lbodies, lbook
      real(DP), dimension(:), allocatable :: apl, mpl, apl_save, mpl_save
      real(DP)                            :: E_before, Lz_before
      real(DP), dimension(NDIM)           :: L_before
      logical,  dimension(:), allocatable :: lswarm
      real(DP), dimension(:), allocatable :: radius_member

      ! With RINGMOONS_CONVERSIONS, the massive bodies feel the ring and the central body through the same Ringmoons torques and
      ! accretion as the seeds. ringmoons_step_ring_pl works on 1D copies of their semimajor axes and masses (apl, mpl), and
      ! pl itself is changed only once, by ringmoons_step_kick_pl after the half-step succeeds, so a failed sub-step never
      ! has to restore it.
      lbodies = param%lringmoons_conversions .and. (nbody_system%pl%nbody > 0)
      ! Swarms of small bodies (LIPAD tracers, say) do not feel the ring as one body (see swiftest_addon_swarm_bodies)
      if (lbodies) call nbody_system%get_swarm_bodies(lswarm, radius_member)

      ! The energy before the half-step. Its change over the half-step goes to the "ringmoons" ledger entry. Ring
      ! material that lands on the central body changes the central body's binding energy too, which is not part of te but
      ! is part of the energy budget (dbe_cb, as for bodies that hit it in SyMBA).
      lbook = param%lenergy .and. (self%ledger_id > 0)
      if (lbook .or. lbodies) then
         call nbody_system%get_energy_and_momentum(param)
         E_before = nbody_system%te + nbody_system%dbe_cb
         Lz_before = nbody_system%L_total(3)
         L_before(:) = nbody_system%L_total(:)
      end if

      subcount = 0
      dtleft = dtstep
      dtring = dtleft
      ! The longest sub-step the seeds and bodies allow, from the last sub-step. It starts unlimited in every step, so a
      ! run restarted from a dump takes the same sub-steps
      dt_bodies = huge(1.0_DP)

      allocate(old_ring, source=self%ring)
      allocate(old_seed, source=self%seed)
      allocate(old_cb,   source=nbody_system%cb)
      do loop = 1, LOOPMAX
         associate(ring => self%ring, seed => self%seed, cb => nbody_system%cb)
            if (loop == LOOPMAX) then
               write(*,*) 'LOOPMAX reached in seed evolution. Ringmoons_step failed'
               call base_util_exit(FAILURE)
            end if

            ring%Torque(:) = 0.0_DP
            ring%Torque_body(:) = 0.0_DP
            if (seed%nbody > 0) seed%Torque(:) = 0.0_DP

            call ring%update(cb, param)

            dtring = ring%get_dt(dtring)
            dtring = min(dtring, dt_bodies)

            call ringmoons_util_accrete_cb(cb, ring, seed, param, dtring)

            call seed%step(cb, ring, dtring, param, stepfail, Tbin_seed, dtnext)
            dt_bodies = dtnext
            if (stepfail) then
               ! The sub-step was too long for the seeds: repeat it with the one they allow
               dtring = min(dtring / SUBMAX, dtnext)
               subcount = 0
               call ringmoons_step_restart(self, nbody_system, old_ring, old_seed, old_cb)
               if (lbodies) call ringmoons_step_restore_pl(apl, mpl, apl_save, mpl_save)
               cycle
            end if

            ! After the seeds, the massive bodies interact with the ring as the seeds left it
            if (lbodies) then
               call ringmoons_step_ring_pl(nbody_system%pl, cb, ring, dtring, param, apl, mpl, stepfail, iring_pl, Tbin_pl, &
                                           dtnext, lswarm)
               dt_bodies = min(dt_bodies, dtnext)
               if (stepfail) then
                  dtring = min(dtring / SUBMAX, dtnext)
                  subcount = 0
                  call ringmoons_step_restart(self, nbody_system, old_ring, old_seed, old_cb)
                  call ringmoons_step_restore_pl(apl, mpl, apl_save, mpl_save)
                  cycle
               end if
            end if

            call ring%step(cb, dtring, param, stepfail)
            if (stepfail) then
               if (dtring > dtstep * DTMIN_FAC) then
                  dtring = dtring / SUBMAX
                  subcount = 0
                  call ringmoons_step_restart(self, nbody_system, old_ring, old_seed, old_cb)
                  if (lbodies) call ringmoons_step_restore_pl(apl, mpl, apl_save, mpl_save)
                  cycle
               end if
            end if

            ! The seeds and bodies get the angular momentum that the ring took up from their Lindblad torques
            if (allocated(Tbin_seed)) then
               if (size(Tbin_seed, 2) == seed%nbody) then
                  call ringmoons_step_return_torque(seed%a(1:seed%nbody), seed%mass(1:seed%nbody), seed%mu(1:seed%nbody), &
                                                    Tbin_seed, ring%torque_frac)
               end if
               deallocate(Tbin_seed)
            end if
            if (allocated(Tbin_pl) .and. allocated(iring_pl)) then
               atmp = apl(iring_pl)
               mtmp = mpl(iring_pl)
               call ringmoons_step_return_torque(atmp, mtmp, cb%Gmass + param%GU * mtmp, Tbin_pl, ring%torque_frac)
               apl(iring_pl) = atmp
               deallocate(Tbin_pl, iring_pl)
            end if

            call seed%restructure(cb, ring, param) ! Spawn new seed in any available bins outside the FRL
            subcount = subcount + 1

            call ringmoons_step_outer_edge_to_seed(seed, cb, ring, param)

            dtleft = dtleft - dtring
            ! Scale the change in the ring torques by the step size reduction in order to get the time-averaged Torque
            if (dtleft <= 0.0_DP) then
               ! Deposit what the last substep moved across the inner edge. Bin 0 is not written to the output, so
               ! leaving it there until the next step would lose it on a restart. The torque this sets is not used by
               ! any ring step: the rescaled orbits keep sqrt(G*M*r), so it only corrects second order terms
               call ringmoons_util_accrete_cb(cb, ring, seed, param, dtring)
               ring%Torque(:) = 0.0_DP
               exit
            end if
            if (subcount == 2 * SUBMAX) then
               dtring = min(dtleft, SUBMAX * dtring)
               subcount = 0
            end if
            dtring = min(dtleft, dtring)

            deallocate(old_cb, old_ring, old_seed)
            allocate(old_ring, source=self%ring)
            allocate(old_seed, source=self%seed)
            allocate(old_cb,   source=nbody_system%cb)
            if (lbodies) then
               apl_save = apl
               mpl_save = mpl
            end if
         end associate
      end do

      ! Kick the massive bodies with the semimajor axis and mass changes from the half-step. The ring step gives them the
      ! angular momentum m sqrt(mu a) of a seed, which differs from their share of the system's at order m / M, so they
      ! then take up the difference in proportion to their masses, and the half-step keeps the system's z angular
      ! momentum.
      if (lbodies .and. allocated(apl)) then
         call ringmoons_step_kick_pl(nbody_system%pl, nbody_system%cb, param, apl, mpl)
         associate(pl => nbody_system%pl)
            call ringmoons_util_restore_lz(nbody_system, param, Lz_before, pl%id(1:pl%nbody), pl%mass(1:pl%nbody))
         end associate
      end if

      ! Book the energy the half-step changed: the ring's viscous dissipation, the orbital energy of ring material and
      ! seeds that fall onto the central body or are destroyed inside the rigid Roche limit, the binding energy the
      ! central body gains from them, seed mergers, and the accretion and Lindblad torques that move energy between the
      ! ring, the seeds and the bodies. The kick moves the bodies in semimajor axis alone, which changes the x and y angular
      ! momentum of inclined orbits that the ring, in its plane, does not take up: that is booked too.
      if (lbook) then
         call nbody_system%get_energy_and_momentum(param)
         call nbody_system%book_ledger(self%ledger_id, dE=nbody_system%te + nbody_system%dbe_cb - E_before, &
                                       dL=[nbody_system%L_total(1) - L_before(1), nbody_system%L_total(2) - L_before(2), 0.0_DP])
      end if

      return
   end subroutine ringmoons_step_ring_and_particles

   module subroutine ringmoons_step_ring_pl(self, cb, ring, dt, param, apl, mpl, stepfail, iring_out, dTorque_bin, &
                                            dtnext, lswarm)
      !! author: Kaustub P. Anand
      !!
      !! Advances the SyMBA bodies' 1D semimajor axes and masses (apl, mpl) by dt through the same interactions with the ring
      !! as the seeds: accretion of ring mass and Lindblad torques. The ring loses the mass the bodies accrete and feels the
      !! opposite Lindblad torque. The tides on the bodies come from the shared tide operator. The bodies' orbits are not
      !! changed here; ringmoons_step_kick_pl applies apl and mpl to them at the end of the half-step.
      !! On the first call of a half-step (apl not allocated), apl and mpl are set from the bodies' osculating semimajor axes
      !! and masses. Their Gmass and mu are held fixed over the half-step (problem 15).
      !! Only bound, prograde bodies whose semimajor axis is outside the central body interact with the ring, since the
      !! ring physics treats every body like a seed on a circular, prograde, equatorial orbit. Prograde bodies outside the
      !! ring still feel the Lindblad torques. Unbound and retrograde bodies are left to SyMBA: their apl and mpl
      !! are not changed, so ringmoons_step_kick_pl leaves them as they are. The bodies' orbits only change in
      !! ringmoons_step_kick_pl at the end of the half-step, so the same bodies are chosen in every sub-step and retry.
      implicit none
      ! Arguments
      class(swiftest_pl),                  intent(in)    :: self
         !! Swiftest massive body object
      class(swiftest_cb),                  intent(in)    :: cb
         !! Swiftest central body object
      class(ringmoons_ring),               intent(inout) :: ring
         !! Ringmoons ring object
      real(DP),                            intent(in)    :: dt
         !! Time to advance the bodies and the ring
      class(swiftest_parameters),          intent(in)    :: param
         !! Current run configuration parameters
      real(DP), dimension(:), allocatable, intent(inout) :: apl
         !! 1D semimajor axis of each body for the current half-step. Set from the bodies' orbits if not allocated
      real(DP), dimension(:), allocatable, intent(inout) :: mpl
         !! 1D mass of each body for the current half-step. Set from the bodies' masses if not allocated
      logical,                             intent(out)   :: stepfail
         !! Set to .true. if the integration did not finish
      ! Internals
      integer(I4B)                         :: i, nring
      logical                              :: linit
      logical,      dimension(self%nbody)  :: lring
      integer(I4B), dimension(:), allocatable :: iring
      real(DP),     dimension(:), allocatable :: aring, mring
      real(DP), dimension(NDIM)            :: vh
      real(DP)                             :: a, e, inc, capom, omega, capm, varpi, lam, f, cape, capf, hz
      real(DP), dimension(0:ring%nbins+1)  :: dTorque_ring, mringf
      integer(I4B), dimension(:), allocatable, intent(out), optional :: iring_out
         !! Index of each body that interacts with the ring
      real(DP), dimension(:,:), allocatable, intent(out), optional :: dTorque_bin
         !! Lindblad torque of each body in iring_out (second index) on each ring bin (first index, from 0), integrated over dt
      real(DP),                             intent(out), optional :: dtnext
         !! Longest step the bodies allow next (see ringmoons_step_bodies). If dt was too long, the step fails and this is
         !! the step to repeat it with
      logical, dimension(:),                intent(in),  optional :: lswarm
         !! For each body, whether it is a swarm of smaller bodies (see swiftest_addon_swarm_bodies), which does not interact
         !! with the ring as one body
      real(DP), dimension(:,:), allocatable :: Tbin
      real(DP) :: dtmax

      stepfail = .false.
      if (present(dtnext)) dtnext = huge(1.0_DP)
      associate(pl => self, npl => self%nbody)
         if (npl == 0) return

         ! Choose the bodies that interact with the ring. On the first call of the half-step, also copy each body's
         ! osculating semimajor axis and mass.
         linit = .not. allocated(apl)
         if (linit) allocate(apl(npl), mpl(npl))
         do i = 1, npl
            if (param%lgr) then ! vh holds the GR pseudovelocity, so get the true velocity first
               call swiftest_gr_pseudovel2vel(param, pl%mu(i), pl%rh(:, i), pl%vh(:, i), vh(:))
            else
               vh(:) = pl%vh(:, i)
            end if
            call swiftest_orbel_xv2el(pl%mu(i), pl%rh(1, i), pl%rh(2, i), pl%rh(3, i), vh(1), vh(2), vh(3), &
                                      a, e, inc, capom, omega, capm, varpi, lam, f, cape, capf)
            if (linit) apl(i) = a
            hz = pl%rh(1, i) * vh(2) - pl%rh(2, i) * vh(1)
            lring(i) = (e < 1.0_DP) .and. (a > cb%radius) .and. (hz > 0.0_DP)
            ! A swarm stands for many small bodies (a LIPAD tracer, say), which the ring does not torque as one body
            if (present(lswarm)) lring(i) = lring(i) .and. (.not. lswarm(i))
         end do
         if (linit) mpl(1:npl) = pl%mass(1:npl)
         nring = count(lring(1:npl))
         if (nring == 0) return

         allocate(iring(nring), aring(nring), mring(nring))
         iring(:) = pack([(i, i = 1, npl)], lring(1:npl))
         aring(:) = apl(iring(:))
         mring(:) = mpl(iring(:))

         allocate(Tbin(0:ring%nbins+1, nring))
         call ringmoons_step_bodies(aring, mring, pl%density(iring(:)), ring, cb, dt, param, dTorque_ring, mringf, Tbin, &
                                    dtmax, stepfail)
         if (present(dtnext)) dtnext = dtmax
         if (stepfail) return
         apl(iring(:)) = aring(:)
         mpl(iring(:)) = mring(:)

         ring%mass(:) = mringf(:)
         ring%sigma(:) = ring%mass(:) / ring%deltaA(:)
         call ring%update(cb, param)
         ring%Torque_body(:) = ring%Torque_body(:) + dTorque_ring(:) / dt
         if (present(iring_out)) call move_alloc(iring, iring_out)
         if (present(dTorque_bin)) call move_alloc(Tbin, dTorque_bin)
      end associate

      return
   end subroutine ringmoons_step_ring_pl

   module subroutine ringmoons_step_kick_pl(self, cb, param, apl, mpl)
      !! author: Kaustub P. Anand
      !!
      !! Applies the 1D semimajor axis and mass changes from ringmoons_step_ring_pl to the SyMBA bodies. Each body's mass,
      !! Gmass, mu and radius are updated, and its semimajor axis is set to apl while its other orbital elements are kept,
      !! so the bodies change the same way seeds do. Only bodies whose semimajor axis or mass changed are kicked, and
      !! unbound bodies are skipped. Sets lfirstkick so that SyMBA rebuilds the barycentric velocities at the start of its
      !! next step.
      implicit none
      ! Arguments
      class(swiftest_pl),         intent(inout) :: self
         !! Swiftest massive body object
      class(swiftest_cb),         intent(inout) :: cb
         !! Swiftest central body object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      real(DP), dimension(:),     intent(in)    :: apl
         !! 1D semimajor axis of each body from ring_step
      real(DP), dimension(:),     intent(in)    :: mpl
         !! 1D mass of each body from ring_step
      ! Internals
      integer(I4B)              :: i
      logical                   :: lkicked
      real(DP), dimension(NDIM) :: vh
      real(DP)                  :: a, e, inc, capom, omega, capm, varpi, lam, f, cape, capf

      lkicked = .false.
      associate(pl => self, npl => self%nbody)
         do i = 1, npl
            if (param%lgr) then ! vh holds the GR pseudovelocity, so get the true velocity first
               call swiftest_gr_pseudovel2vel(param, pl%mu(i), pl%rh(:, i), pl%vh(:, i), vh(:))
            else
               vh(:) = pl%vh(:, i)
            end if
            call swiftest_orbel_xv2el(pl%mu(i), pl%rh(1, i), pl%rh(2, i), pl%rh(3, i), vh(1), vh(2), vh(3), &
                                      a, e, inc, capom, omega, capm, varpi, lam, f, cape, capf)
            if ((apl(i) == a) .and. (mpl(i) == pl%mass(i))) cycle ! Nothing changed
            if ((e >= 1.0_DP) .or. (a <= 0.0_DP)) cycle ! Unbound bodies are not kicked
            pl%mass(i) = mpl(i)
            pl%Gmass(i) = param%GU * mpl(i)
            pl%mu(i) = cb%Gmass + pl%Gmass(i)
            pl%radius(i) = (3 * pl%mass(i) / (4 * PI * pl%density(i)))**THIRD
            call swiftest_orbel_el2xv(pl%mu(i), apl(i), e, inc, capom, omega, capm, &
                                      pl%rh(1, i), pl%rh(2, i), pl%rh(3, i), vh(1), vh(2), vh(3))
            if (param%lgr) then
               call swiftest_gr_vel2pseudovel(param, pl%mu(i), pl%rh(:, i), vh(:), pl%vh(:, i))
            else
               pl%vh(:, i) = vh(:)
            end if
            lkicked = .true.
         end do
         if (lkicked) then
            call pl%set_rhill(cb)
            param%lfirstkick = .true.
         end if
      end associate

      return
   end subroutine ringmoons_step_kick_pl

   subroutine ringmoons_step_restore_pl(apl, mpl, apl_save, mpl_save)
      !! Restores the SyMBA bodies' 1D semimajor axes and masses after a failed ring/seed sub-step. If nothing was saved
      !! yet (the first sub-step of the half-step failed), they are deallocated so that ringmoons_step_ring_pl sets them
      !! up again.
      implicit none
      ! Arguments
      real(DP), dimension(:), allocatable, intent(inout) :: apl
         !! 1D semimajor axis of each body for the current half-step
      real(DP), dimension(:), allocatable, intent(inout) :: mpl
         !! 1D mass of each body for the current half-step
      real(DP), dimension(:), allocatable, intent(in)    :: apl_save
         !! Semimajor axes saved at the start of the sub-step
      real(DP), dimension(:), allocatable, intent(in)    :: mpl_save
         !! Masses saved at the start of the sub-step

      if (allocated(apl_save)) then
         apl(:) = apl_save(:)
         mpl(:) = mpl_save(:)
      else
         if (allocated(apl)) deallocate(apl)
         if (allocated(mpl)) deallocate(mpl)
      end if

      return
   end subroutine ringmoons_step_restore_pl

   subroutine ringmoons_step_restart(self, nbody_system, old_ring, old_seed, old_cb)
      !! Restores the ring, seeds and central body saved at the start of a failed ring/seed sub-step, and saves them again
      !! for the retry
      implicit none
      ! Arguments
      class(ringmoons_addon),             intent(inout) :: self
         !! Ringmoons add-on
      class(swiftest_nbody_system),       intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(ringmoons_ring), allocatable, intent(inout) :: old_ring
         !! The saved ring
      class(ringmoons_seed), allocatable, intent(inout) :: old_seed
         !! The saved seeds
      class(swiftest_cb),    allocatable, intent(inout) :: old_cb
         !! The saved central body

      call move_alloc(old_ring, self%ring)
      call move_alloc(old_seed, self%seed)
      call move_alloc(old_cb, nbody_system%cb)
      allocate(old_ring, source=self%ring)
      allocate(old_seed, source=self%seed)
      allocate(old_cb, source=nbody_system%cb)

      return
   end subroutine ringmoons_step_restart

   subroutine ringmoons_step_outer_edge_to_seed(seed, cb, ring, param)
      !! author: David A. Minton
      !!
      !! Turns the material in the outermost ring bin, and whatever has flowed out past it, into a seed.
      !!
      !! The ring has no bins beyond its outer edge, so material that reaches it has nowhere to go. In normal operation it
      !! never does: the outer edge lies well outside the fluid Roche limit (see ringmoons_util_reset_ring), and material
      !! there forms seeds long before it spreads that far. This keeps the mass in the system when it does. The material
      !! joins the seed already in the outermost bin, if there is one, and otherwise forms a new seed in the
      !! outermost bin. Mass and angular momentum are conserved: the seed's new orbit carries the total of both.
      implicit none
      ! Arguments
      class(ringmoons_seed),      intent(inout) :: seed
         !! Ringmoons seed object
      class(swiftest_cb),         intent(in)    :: cb
         !! Swiftest central body object
      class(ringmoons_ring),      intent(inout) :: ring
         !! Ringmoons ring object
      class(swiftest_parameters), intent(in)    :: param
         !! Current run configuration parameters
      ! Internals
      integer(I4B) :: i, k, N
      real(DP)     :: dm, dLz

      N = ring%nbins
      dm = ring%mass(N) + ring%mass(N+1)
      if (dm <= 0.0_DP) return
      dLz = ring%mass(N) * ring%Iz(N) * ring%nkep(N) + ring%mass(N+1) * ring%Iz(N+1) * ring%nkep(N+1)

      ! The outermost active seed in the outer bin, if there is one. Seeds beyond the ring's edge are left alone: the
      ! material would move to their orbits.
      i = 0
      do k = 1, seed%nbody
         if (seed%status(k) /= ACTIVE .or. seed%ringbin(k) /= N) cycle
         if (i == 0) then
            i = k
         else if (seed%a(k) > seed%a(i)) then
            i = k
         end if
      end do
      if (i == 0) then
         ! Start a new seed in the outer bin. Spawning takes up to one ring particle mass from the bin, with that
         ! mass's angular momentum, and the rest joins the seed below.
         call seed%spawn(cb, ring, N, param)
         i = seed%nbody
         dm = ring%mass(N) + ring%mass(N+1)
         dLz = ring%mass(N) * ring%Iz(N) * ring%nkep(N) + ring%mass(N+1) * ring%Iz(N+1) * ring%nkep(N+1)
      end if

      dLz = dLz + seed%mass(i) * sqrt(seed%mu(i) * seed%a(i))
      seed%mass(i) = seed%mass(i) + dm
      seed%Gmass(i) = param%GU * seed%mass(i)
      seed%mu(i) = cb%Gmass + seed%Gmass(i)
      seed%a(i) = (dLz / seed%mass(i))**2 / seed%mu(i)
      seed%radius(i) = (3 * seed%mass(i) / (4 * PI * seed%density(i)))**THIRD
      seed%rhill(i) = seed%a(i) * (seed%mass(i) / cb%mass / 3)**THIRD
      seed%ringbin(i) = ring%find_bin(seed%a(i))

      ring%mass(N:N+1) = 0.0_DP
      ring%sigma(N:N+1) = 0.0_DP
      ring%Gsigma(N:N+1) = 0.0_DP

      return
   end subroutine ringmoons_step_outer_edge_to_seed

end submodule s_ringmoons_step
