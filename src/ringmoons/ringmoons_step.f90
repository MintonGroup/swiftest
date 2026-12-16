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

                  ! Apply a torque to the temporary ring to bring it back to the seed's original angular momentum
                  dt = 1._DP
                  seedring%nu(1:ring%nbins) =  1._DP / (16 * 12 * dt / (seedring%deltaX)**2) / seedring%X2(1:ring%nbins)
                  seedring%sigma(:) = seedring%mass(:) / seedring%deltaA(:)
                  where (seedring%mass(:) > 0.0_DP)
                     seedring%Torque(:) = deltaL * seedring%mass(:) / sum(seedring%mass(:))
                  elsewhere
                     seedring%Torque(:) = 0.0_DP
                  end where
                  dtleft = dt
                  dt =  seedring%get_dt(dt)
                  do
                     call seedring%step(cb, dt, param, stepfail)
                     dtleft = dtleft - dt
                     if (dtleft <= 0.0_DP) exit
                     dt = min(dtleft, dt)
                  end do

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
      !! Evolves the ring surface density over one step by viscous spreading and satellite torques, keeping the mass that
      !! leaves the ring in the ghost bins.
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
         !! True if the step failed
      ! Internals
      real(DP), dimension(0:self%nbins+1) :: S, Snew, Sn1, Sn2, fac, artnu
      integer(I4B)                        :: loop
      logical, dimension(size(IEEE_ALL))      :: fpe_halting_modes
      integer(I4B), parameter :: MAX_LOOP_SOLVER = 10000
      real(DP), parameter :: ARTNU_FAC = 1.0_DP / 16.0_DP
         !! Artificial viscosity factor to prevent negative mass bins.
      real(DP) :: flux_in, mass_in, mass_before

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
         ! The ghost bins 0 and N+1 have no surface density in the solve, but their mass holds what flows out across
         ! the inner and outer edges (see the end of this routine), so it is kept
         ring%sigma(0) = 0.0_DP
         ring%sigma(N+1) = 0.0_DP

         fac(:)  = 12 * dt / (ring%deltaX)**2  / ring%X2(:)
         Sn1(1:N) = ring%nu(2:N+1) * S(2:N+1) - 2 * ring%nu(1:N) * S(1:N) + ring%nu(0:N-1) * S(0:N-1)
         Sn2(1:N) = ring%Torque(2:N+1) - ring%Torque(0:N-1)
         Sn2(1:N) = Sn2(1:N) * (1._DP / (3 * PI * sqrt(cb%Gmass)))
         Snew(1:N) = S(1:N) + fac(1:N) * (Sn1(1:N) - Sn2(1:N))
         ! Mass flux out across the inner edge, in units of S. With deltaA = PI/4 X**3 deltaX, the mass change of bin i is
         ! 3 PI dt / deltaX * (Sn1(i) - Sn2(i)), and summed over the bins these terms cancel except at the two edges
         mass_before = sum(ring%sigma(1:N) * ring%deltaA(1:N))
         flux_in = ring%nu(1) * S(1) - ring%Torque(1) / (3 * PI * sqrt(cb%Gmass))

         ! Prevent any bins from having negative mass by diffusing mass with an artificial viscosity
         loop = 1
         do while (any(Snew(1:N) < -epsilon(1._DP) * maxval(S(1:N))))
            Snew(0) = 0.0_DP
            Snew(N+1) = 0.0_DP
            artnu(:) = 0.0_DP
            where (Snew(1:N) < 0._DP)
               artnu(1:N) = ARTNU_FAC / fac(1:N)
               artnu(0:N-1) = ARTNU_FAC / fac(0:N-1)
               artnu(2:N+1) = ARTNU_FAC / fac(2:N+1)
            end where
            S(1:N) = Snew(1:N)
            Sn1(1:N) = artnu(2:N+1) * S(2:N+1) - 2 * artnu(1:N) * S(1:N) + artnu(0:N-1) * S(0:N-1)
            flux_in = flux_in + artnu(1) * S(1)
            Snew(1:N) = S(1:N) + fac(1:N) * Sn1(1:N)
            loop = loop + 1
            if (loop > MAX_LOOP_SOLVER) then
               ! Give up and set all negative mass bins to 0
               where(Snew(1:N) < epsilon(1.0_DP) * maxval(fac(1:N) * Sn1(1:N)))
                  Snew(1:N) = 0.0_DP
               end where
            end if
         end do
         ring%sigma(1:N) = Snew(1:N) / ring%X(1:N)
         ring%Gsigma(1:N) = param%GU * ring%sigma(1:N)
         ring%mass(1:N) = ring%sigma(1:N) * ring%deltaA(1:N)
         ring%Torque(:) = 0.0_DP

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

   module subroutine ringmoons_step_seed(self, cb, ring, dt, param, stepfail)
      !! author: David A. Minton
      !!
      !! Step the seed forward in time and handle any accretion events that occur during the step. The seeds' semimajor axes
      !! and masses are integrated together with the ring by ringmoons_step_rkf45; this routine then updates the seeds, the
      !! ring and the central body, and merges seeds that are inside each other's feeding zones.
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
      ! Internals
      integer(I4B)                              :: i, j
      real(DP)                                  :: Li, Lj, impact_b
      real(DP), dimension(0:ring%nbins+1)        :: dTorque_ring, mringf, Torquei
      real(DP), dimension(self%nbody)            :: af, mf
      logical                                   :: chomped
      logical, dimension(size(IEEE_ALL))      :: fpe_halting_modes
      ! Guard against underflow errors when rings surface mass density gets too small
      call ieee_get_halting_mode(IEEE_ALL, fpe_halting_modes)
      call ieee_set_halting_mode(ieee_underflow, .false.)
      associate(seed => self, Ns => self%nbody)
         stepfail = .false.
         if (seed%nbody == 0) then
            call ieee_set_halting_mode(IEEE_ALL, fpe_halting_modes)
            return
         end if

         Torquei(:) = ring%Torque(:)
         af(1:Ns) = seed%a(1:Ns)
         mf(1:Ns) = seed%mass(1:Ns)
         call ringmoons_step_rkf45(af, mf, seed%Gmass(1:Ns), seed%mu(1:Ns), seed%density(1:Ns), seed%rkf_tol, ring, cb, &
                                   dt, param, dTorque_ring, mringf, stepfail)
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
         ring%Torque(:) = Torquei(:) + dTorque_ring(:) / dt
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
            call seed%compact(ring)
            if (size(seed%status) > seed%nbody) seed%ringbin(seed%nbody+1:size(seed%status)) = 0
         end if
         stepfail = .false.
      end associate

      call ieee_set_halting_mode(IEEE_ALL, fpe_halting_modes)

      return
   end subroutine ringmoons_step_seed

   subroutine ringmoons_step_rkf45(abody, mbody, Gmass, mu, density, rkf_tol, ring, cb, dt, param, dTorque_ring, mringf, &
                                   stepfail)
      !! author: David A. Minton
      !!
      !! Integrates the semimajor axes and masses of a set of bodies (seeds or SyMBA massive bodies) together with the ring
      !! mass over dt, using an adaptive Runge-Kutta-Fehlberg 4(5) method. Each body accretes ring mass and exchanges
      !! Lindblad torques with the ring, and the ring loses the mass the bodies accrete. The tides are not part of this:
      !! Swiftest's tide kernel applies them (see ringmoons_addon_tides). The input ring is not changed: its new mass is
      !! returned in mringf, and the ring torque in dTorque_ring.
      use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
      use, intrinsic :: ieee_exceptions
      implicit none
      ! Arguments
      real(DP), dimension(:),        intent(inout) :: abody
         !! Semimajor axis of each body. Initial values on input, final values on output (unchanged if stepfail)
      real(DP), dimension(:),        intent(inout) :: mbody
         !! Mass of each body. Initial values on input, final values on output (unchanged if stepfail)
      real(DP), dimension(:),        intent(in)    :: Gmass
         !! G * mass of each body (held fixed over the step)
      real(DP), dimension(:),        intent(in)    :: mu
         !! G * (central body mass + body mass) for each body (held fixed over the step)
      real(DP), dimension(:),        intent(in)    :: density
         !! Mass density of each body
      real(DP),                      intent(in)    :: rkf_tol
         !! Error tolerance for the Runge-Kutta-Fehlberg integrator
      class(ringmoons_ring),         intent(in)    :: ring
         !! Ringmoons ring object at the start of the step
      class(swiftest_cb),            intent(in)    :: cb
         !! Swiftest central body object
      real(DP),                      intent(in)    :: dt
         !! Time to integrate over
      class(swiftest_parameters),    intent(in)    :: param
         !! Current run configuration parameters
      real(DP), dimension(0:),       intent(out)   :: dTorque_ring
         !! Lindblad torque on each ring bin, integrated over dt
      real(DP), dimension(0:),       intent(out)   :: mringf
         !! Mass of each ring bin at the end of dt
      logical,                       intent(out)   :: stepfail
         !! Set to .true. if the integration did not finish
      ! Internals
      !Runge-Kutta-Fehlberg parameters
      integer(I4B), parameter                      :: rkfo = 6
      real(DP), dimension(6, 5), parameter :: rkf45_btab = reshape([ &  ! Butcher tableau for Runge-Kutta-Fehlberg method
                                1.0_DP /  4.0_DP,     1.0_DP / 4.0_DP,       0.0_DP,                 0.0_DP,   &
                                0.0_DP,               0.0_DP,                                                  &
                                3.0_DP /  8.0_DP,     3.0_DP / 32.0_DP,      9.0_DP / 32.0_DP,       0.0_DP,   &
                                0.0_DP,               0.0_DP,                                                  &
                               12.0_DP / 13.0_DP,  1932.0_DP / 2197.0_DP, -7200.0_DP / 2197.0_DP, 7296.0_DP / 2197.0_DP, &
                                0.0_DP,               0.0_DP,                                                  &
                                1.0_DP,             439.0_DP / 216.0_DP,    -8.0_DP,              3680.0_DP / 513.0_DP, &
                             -845.0_DP / 4104.0_DP,   0.0_DP,                                                  &
                                1.0_DP /  2.0_DP,    -8.0_DP / 27.0_DP,      2.0_DP,             -3544.0_DP / 2565.0_DP, &
                             1859.0_DP / 4104.0_DP, -11.0_DP / 40.0_DP], shape(rkf45_btab))
      real(DP), dimension(6), parameter :: rkf5_coeff = [16.0_DP / 135.0_DP, 0.0_DP, 6656.0_DP / 12825.0_DP, &
                                                         28561.0_DP / 56430.0_DP, -9.0_DP / 50.0_DP, 2.0_DP / 55.0_DP]
      real(DP), dimension(6), parameter :: rkf4_coeff = [25.0_DP / 216.0_DP, 0.0_DP, 1408.0_DP / 2565.0_DP, &
                                                         2197.0_DP / 4104.0_DP, -1.0_DP / 5.0_DP, 0.0_DP]
      integer(I4B)                              :: i, rkn, loop, nloops, Ns
      real(DP)                                  :: dti, dtleft, dtmin, sarr, maxE
      class(ringmoons_ring), allocatable        :: iring
      real(DP), dimension(0:ring%nbins+1)        :: mringi, Torquef, Tlind
      real(DP), dimension(0:ring%nbins+1, rkfo)   :: kr, kL
      real(DP), dimension(size(abody), rkfo)          :: ka, km
      real(DP), dimension(size(abody))               :: Ea, Em, ascale, mscale
      real(DP), dimension(size(abody))               :: ai, af, mi, mf
      real(DP), dimension(size(abody))               :: Torque, mdot, adot
      real(DP), dimension(size(abody))               :: a, mass ! Values at each Runge-Kutta stage
      integer(I4B), dimension(size(abody))           :: ringbin
      logical                                   :: goodstep
      real(DP), parameter                        :: DTMIN_FAC = 1e-16_DP
      integer(I4B)                              :: Nnegative_seed, Nbig_error
      logical, dimension(size(IEEE_ALL))      :: fpe_halting_modes

      ! Guard against underflow errors when rings surface mass density gets too small
      call ieee_get_halting_mode(IEEE_ALL, fpe_halting_modes)
      call ieee_set_halting_mode(ieee_underflow, .false.)

      Ns = size(abody)
      stepfail = .false.
      dTorque_ring(:) = 0.0_DP
      mringf(:) = ring%mass(:)
      if (Ns == 0) then
         call ieee_set_halting_mode(IEEE_ALL, fpe_halting_modes)
         return
      end if
      dti = dt
      dtleft = dt
      dtmin = DTMIN_FAC * dt

      ! Save the initial state of the bodies and the ring
      allocate(iring, source=ring)
      ai(1:Ns) = abody(1:Ns)
      mi(1:Ns) = mbody(1:Ns)
      mringi(:) = ring%mass(:)

      Nnegative_seed = 0
      Nbig_error = 0

         steploop: do loop = 1, LOOPMAX
            nloops = loop
            if (loop == LOOPMAX) then
               stepfail = .true.
               write(*,*) 'max loop reached in seed_evolve'
               call ieee_set_halting_mode(IEEE_ALL, fpe_halting_modes)
               return
            end if

            stepfail = .false.

            ka(:,:) = 0._DP
            km(:,:) = 0._DP
            kr(:,:) = 0._DP
            kL(:,:) = 0.0_DP
            goodstep = .true.

            do rkn = 1, rkfo ! Runge-Kutta steps
               Torque(:) = 0.0_DP
               ! Allow seeds to have negative mass/semimajor axis during intermediate steps, but we'll check at the end to make
               ! sure that the final result isn't negative
               if (rkn == 1) then ! The first stage is evaluated at the initial state (the tableau has no column for it)
                  a(1:Ns) = ai(1:Ns)
                  mass(1:Ns) = mi(1:Ns)
                  iring%mass(:)  = mringi(:)
               else
                  a(1:Ns) = ai(1:Ns) + matmul(ka(1:Ns, 1:rkn-1), rkf45_btab(2:rkn, rkn-1))
                  mass(1:Ns) = mi(1:Ns) + matmul(km(1:Ns, 1:rkn-1), rkf45_btab(2:rkn, rkn-1))
                  iring%mass(:)  = mringi(:) + matmul(kr(:, 1:rkn-1), rkf45_btab(2:rkn, rkn-1))
                  ! A trial step too long for a fast-migrating body can carry a stage past the central body (a <= 0) or
                  ! to a negative mass. The ring bins, accretion and torques are not defined there, so take a shorter
                  ! step, as when the end of the step does this
                  if (any(.not. ieee_is_finite(a(1:Ns))) .or. any(a(1:Ns) <= 0.0_DP) .or. any(mass(1:Ns) < 0.0_DP)) then
                     Nnegative_seed = Nnegative_seed + 1
                     dti = 0.5_DP * dti
                     cycle steploop
                  end if
               end if
               iring%sigma(:) = iring%mass(:) / iring%deltaA(:)
               iring%Gsigma(:) = param%GU * iring%sigma(:)
               ringbin(1:Ns) = iring%find_bin(a(1:Ns))

               mdot(1:Ns) = ringmoons_dMdt(a(1:Ns), mass(1:Ns), density(1:Ns), ringbin(1:Ns), &
                                           iring, cb, param)
               Tlind(:) = iring%get_lindblad_torque(cb, a(1:Ns), mass(1:Ns), Torque(1:Ns), param)
               ! Add the correction factor that comes from conservation of angular momentum between the seed and the ring mass
               ! that it consumes
               where(mdot(1:Ns) > VSMALL)
                  Torque(1:Ns) = Torque(1:Ns) + mdot(1:Ns) * iring%Iz(ringbin(1:Ns)) * iring%nkep(ringbin(1:Ns))
               end where
               adot(:) = ringmoons_dadt(a(1:Ns), mass(1:Ns), Gmass(1:Ns), mu(1:Ns), &
                                        Torque(1:Ns), mdot(1:Ns))
               ! Set the RKF45 coefficients for this step
               ! Eat the ring. Loop over seeds so that two seeds in the same bin both take their mass from it
               ! (a vector subscript with repeated bins on the left-hand side is not valid Fortran).
               do i = 1, Ns
                  kr(ringbin(i), rkn) = kr(ringbin(i), rkn) - dti * mdot(i)
               end do
               km(:, rkn) = dti * mdot(:) ! Grow the seed
               ka(:, rkn) = dti * adot(:) ! Migrate the seed
               kL(:, rkn) = kL(:, rkn) + dti * Tlind(:) ! Lindblad torque on the ring
            end do

            ! Allow ring mass to go negative, as it will get filled in by sigma_solver
            mringf(:) = mringi(:) + matmul(kr(:, 1:rkfo), rkf5_coeff(1:rkfo))
            af(1:Ns) = ai(1:Ns) + matmul(ka(1:Ns, 1:rkfo), rkf5_coeff(1:rkfo))

            !Don't let seed semimajor axes go negative
            if (any(af(1:Ns) < 0.0_DP)) then
               Nnegative_seed = Nnegative_seed + 1
               dti = 0.5_DP * dti
               cycle steploop
            end if

            mf(1:Ns) = mi(1:Ns) + matmul(km(1:Ns, 1:rkfo), rkf5_coeff(1:rkfo))

            ! Don't let final masses go negative.
            if (any(mf(1:Ns) < 0.0_DP)) then
               Nnegative_seed = Nnegative_seed + 1
               dti = 0.5_DP * dti
               cycle steploop
            end if

            ! use the initial value and derivative for error scaling
            ascale(1:Ns) = abs(ai(1:Ns)) + abs(ka(1:Ns, 1))

            Ea(1:Ns) = abs(matmul(ka(1:Ns, :), (rkf5_coeff(:) - rkf4_coeff(:))))
            maxE = maxval(Ea(1:Ns) / ascale(1:Ns)) / rkf_tol

            if ((maxE > 1.0_DP).and.(dti > dtmin)) then
               ! seed a error is too high
               dti = 0.9_DP * dti / maxE**(0.25_DP)
               goodstep =.false.
               Nbig_error = Nbig_error + 1
               cycle steploop
            end if

            mscale(1:Ns) = abs(mi(1:Ns)) + abs(km(1:Ns, 1))
            Em(1:Ns) = abs(matmul(km(1:Ns, :), (rkf5_coeff(:) - rkf4_coeff(:))))
            maxE = max(maxE, maxval(Em(1:Ns) / mscale(1:Ns)) / rkf_tol)

            if (maxE > 1.0_DP) then
               if (dti > dtmin) then
                  ! seed m error is too high
                  dti = 0.9_DP * dti / maxE**(0.25_DP)
                  goodstep =.false.
                  Nbig_error = Nbig_error + 1
                  cycle steploop
               else
                  ! already at minimum step size
                  sarr = 1.0_DP
               end if
            else if (maxE < 2e-4_DP) then
               ! error very low
               sarr = 5._DP
            else
               ! adjust step size based on error estimate
               sarr = max(0.90_DP / maxE**(0.25_DP), 1._DP)
            end if

            ! save final state of seed and ring and average of torques
            Torquef(:) = matmul(kL(:, 1:rkfo), rkf5_coeff(1:rkfo))
            ai(1:Ns) = af(1:Ns)
            mi(1:Ns) = mf(1:Ns)
            mringi(:) = mringf(:)
            dTorque_ring(:) = dTorque_ring(:) + Torquef(:)

            dtleft = dtleft - dti

            if (dtleft <= 0.0_DP) exit steploop
            dti = min(sarr * dti, dtleft)
         end do steploop

      abody(1:Ns) = af(1:Ns)
      mbody(1:Ns) = mf(1:Ns)

      call ieee_set_halting_mode(IEEE_ALL, fpe_halting_modes)
      return
   end subroutine ringmoons_step_rkf45

   function ringmoons_dadt(a, mass, Gmass, mu, Torque, mdot) result(adot)
      !! Rate of change of semimajor axis of each input body (seed or massive body) from the torque on it and the rate at
      !! which it accretes ring mass
      use, intrinsic :: ieee_exceptions
      implicit none
      ! Arguments
      real(DP), dimension(:), intent(in) :: a
         !! Semimajor axis of each body
      real(DP), dimension(:), intent(in) :: mass
         !! Mass of each body
      real(DP), dimension(:), intent(in) :: Gmass
         !! G * mass of each body
      real(DP), dimension(:), intent(in) :: mu
         !! G * (central body mass + body mass) for each body
      real(DP), dimension(:), intent(in) :: Torque
         !! Total torque on each body
      real(DP), dimension(:), intent(in) :: mdot
         !! Mass accretion rate of each body
      real(DP), dimension(size(a))       :: adot
         !! Rate of change of the semimajor axis of each body
      ! Internals
      logical, dimension(size(IEEE_ALL)) :: fpe_halting_modes

      ! Guard against underflow errors when rings surface mass density gets too small
      call ieee_get_halting_mode(IEEE_ALL, fpe_halting_modes)
      call ieee_set_halting_mode(ieee_underflow, .false.)
      associate(Ns => size(a))
         adot(1:Ns) = Torque(1:Ns) / (sqrt(mu(1:Ns) * a(1:Ns))) &
                     - mdot(1:Ns) * (1._DP  + Gmass(1:Ns) / (2 *mu(1:Ns)))
         adot = 2 * adot * a(1:Ns) / mass(1:Ns)
      end associate

      call ieee_set_halting_mode(IEEE_ALL, fpe_halting_modes)
      return
   end function ringmoons_dadt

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

      call ringmoons_step_ring_and_particles(self, nbody_system, param, 0.5_DP * dt)
      call ringmoons_addon_tides(self, nbody_system, param, 0.5_DP * dt)

      self%ring%t = t + dt

      ! Convert massive bodies that are too small or inside the rigid Roche limit to seeds, merge seeds into the bodies
      ! whose feeding zones they are in, then convert any sufficiently large seeds to massive bodies. Neither conversion
      ! can undo the other in the same step. Only the ringmoons-symba integrator converts; plain ringmoons never does.
      if (param%integrator == INT_RINGMOONS_SYMBA) then
         if (nbody_system%pl%nbody > 0) call self%convert_to_seed(nbody_system, param, t + dt)
         ! A body that became a seed inside the rigid Roche limit is turned into ring material now, as seed%restructure
         ! does at the end of every sub-step, so that no seed is left inside the rigid Roche limit at the end of the step
         associate(seed => self%seed, ring => self%ring)
            if (any((seed%status(1:seed%nbody) == ACTIVE) .and. (seed%a(1:seed%nbody) <= ring%RRL))) then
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
            E_pair = mred * (0.5_DP * dot_product(vseed, vseed) - mu_pair / norm2(rseed))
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
            E_pair = mred * (0.5_DP * dot_product(vseed, vseed) - mu_pair / norm2(rseed)) - E_pair
            seed%a(i) = ((Lz_seed - dLz_spin) / seed%mass(i))**2 / seed%mu(i)
            E_seed = seed%mass(i) * (0.5_DP * seed%mu(i) - cb%Gmass) / seed%a(i) - E_seed
            heat = heat + heat_kernel + E_pair - E_seed
            seed%rhill(i) = seed%a(i) * (seed%mass(i) / cb%mass / 3)**THIRD
            seed%ringbin(i) = self%ring%find_bin(seed%a(i))
         end do
         cb%rot(:) = spin(:) * RAD2DEG
         cb%dL(:) = cb%dL(:) + delta_spin_momentum(:)
      end associate

      if (param%lenergy) then
         if (nbody_system%ledger_id_tides == 0) nbody_system%ledger_id_tides = nbody_system%get_ledger_id("tides")
         call nbody_system%book_ledger(nbody_system%ledger_id_tides, dE=-heat)
      end if

      return
   end subroutine ringmoons_addon_tides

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
      integer(I4B)                        :: loop, subcount
      class(ringmoons_ring), allocatable  :: old_ring
      class(ringmoons_seed), allocatable  :: old_seed
      class(swiftest_cb),    allocatable  :: old_cb
      logical                             :: lbodies, lbook
      real(DP), dimension(:), allocatable :: apl, mpl, apl_save, mpl_save
      real(DP)                            :: E_before, Lz_before

      ! Under ringmoons-symba, the massive bodies feel the ring and the central body through the same Ringmoons torques and
      ! accretion as the seeds. ringmoons_step_ring_pl works on 1D copies of their semimajor axes and masses (apl, mpl), and
      ! pl itself is changed only once, by ringmoons_step_kick_pl after the half-step succeeds, so a failed sub-step never
      ! has to restore it.
      lbodies = (param%integrator == INT_RINGMOONS_SYMBA) .and. (nbody_system%pl%nbody > 0)

      ! The energy before the half-step. Its change over the half-step goes to the "ringmoons" ledger entry. Ring
      ! material that lands on the central body changes the central body's binding energy too, which is not part of te but
      ! is part of the energy budget (dbe_cb, as for bodies that hit it in SyMBA).
      lbook = param%lenergy .and. (self%ledger_id > 0)
      if (lbook .or. lbodies) then
         call nbody_system%get_energy_and_momentum(param)
         E_before = nbody_system%te + nbody_system%dbe_cb
         Lz_before = nbody_system%L_total(3)
      end if

      subcount = 0
      dtleft = dtstep
      dtring = dtleft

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
            if (seed%nbody > 0) seed%Torque(:) = 0.0_DP

            call ring%update(cb, param)

            dtring = ring%get_dt(dtring)

            call ringmoons_util_accrete_cb(cb, ring, seed, param, dtring)

            call seed%step(cb, ring, dtring, param, stepfail)

            if (stepfail) then
               dtring = dtring / SUBMAX
               subcount = 0
               call ringmoons_step_restart(self, nbody_system, old_ring, old_seed, old_cb)
               if (lbodies) call ringmoons_step_restore_pl(apl, mpl, apl_save, mpl_save)
               cycle
            end if

            ! After the seeds, the massive bodies interact with the ring as the seeds left it
            if (lbodies) then
               call ringmoons_step_ring_pl(nbody_system%pl, cb, ring, dtring, param, apl, mpl, stepfail)
               if (stepfail) then
                  dtring = dtring / SUBMAX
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
      ! ring, the seeds and the bodies
      if (lbook) then
         call nbody_system%get_energy_and_momentum(param)
         call nbody_system%book_ledger(self%ledger_id, dE=nbody_system%te + nbody_system%dbe_cb - E_before)
      end if

      return
   end subroutine ringmoons_step_ring_and_particles

   module subroutine ringmoons_step_ring_pl(self, cb, ring, dt, param, apl, mpl, stepfail)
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

      stepfail = .false.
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
         end do
         if (linit) mpl(1:npl) = pl%mass(1:npl)
         nring = count(lring(1:npl))
         if (nring == 0) return

         allocate(iring(nring), aring(nring), mring(nring))
         iring(:) = pack([(i, i = 1, npl)], lring(1:npl))
         aring(:) = apl(iring(:))
         mring(:) = mpl(iring(:))

         call ringmoons_step_rkf45(aring, mring, pl%Gmass(iring(:)), pl%mu(iring(:)), pl%density(iring(:)), RKF_TOL_PL, &
                                   ring, cb, dt, param, dTorque_ring, mringf, stepfail)
         if (stepfail) return
         apl(iring(:)) = aring(:)
         mpl(iring(:)) = mring(:)

         ring%mass(:) = mringf(:)
         ring%sigma(:) = ring%mass(:) / ring%deltaA(:)
         call ring%update(cb, param)
         ring%Torque(:) = ring%Torque(:) + dTorque_ring(:) / dt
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
