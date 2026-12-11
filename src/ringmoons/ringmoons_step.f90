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

    module subroutine ringmoons_step_restructure_seed(self,cb,ring,param)
        use, intrinsic :: ieee_exceptions
        implicit none
        class(ringmoons_seed),      intent(inout) :: self
        class(ringmoons_cb),        intent(inout) :: cb
        class(ringmoons_ring),      intent(inout) :: ring
        class(swiftest_parameters), intent(in)    :: param

        integer(I4B)                        :: i,j,inner_outer_sign,nbin,rbin
        real(DP)                            :: a, delta_mass, mass_left
        logical                             :: open_space,destructo,spawnbin
        real(DP), parameter                 :: NOSPAWN_THRESHOLD_SIGMA = 0.1_DP
            !! Threshold surface mass density below which seeds cannot spawn in units of kg/m^2
        real(DP), parameter                 :: dzone_width = 0.025_DP 
            !! Width of the destruction zone as a fraction of the RRL distance
        integer(I4B)                        :: dzone_inner,dzone_outer ! inner and outer destruction zone bins
        real(DP)                            :: ndz,Lseed_orig,c,b,dr,Lring,deltaL
        real(DP)                            :: mass_min,R_min,dt,dtleft
        logical                             :: stepfail
        class(ringmoons_ring), allocatable  :: seedring
        logical, dimension(size(IEEE_ALL))      :: fpe_halting_modes

        ! Guard against underflow errors when rings surface mass density gets too small
        call ieee_get_halting_mode(IEEE_ALL,fpe_halting_modes)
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

                do i = 1,seed%nbody
                    if ((seed%status(i) == INACTIVE).and.(seed%mass(i) > 0.0_DP)) then
                        destructo = .true.
                        Lseed_orig = seed%mass(i) * sqrt(seed%mu(i) * seed%a(i)) 

                        allocate(seedring, source=ring)
                        seedring%mass(:) = 0.0_DP

                        mass_left = seed%mass(i)
                        c = dzone_width * seed%a(i) ! Create an approximately Gaussian distribution of mass
                        rbin = ring%find_bin(seed%a(i))
                        a = mass_left / (sqrt(2 * PI) * c)
                        do j = 0,(ring%nbins - rbin)
                            do inner_outer_sign = -1,1,2
                                nbin = rbin + inner_outer_sign * j
                                if ((nbin > seedring%inside).and.(nbin < seedring%nbins).and.(mass_left > 0.0_DP)) then
                                    dr = 0.5_DP * seedring%X(nbin) * seedring%deltaX
                                    delta_mass = min(mass_left,a * dr * exp(-(seedring%r(nbin) - seed%a(i))**2 / (2 * c**2)))
                                    seedring%mass(nbin) = seedring%mass(nbin) + delta_mass
                                    mass_left = mass_left - delta_mass
                                end if
                                if (j == 0) exit
                            end do
                            if (mass_left == 0.0_DP) exit
                        end do 
                        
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
                            call seedring%step(cb,dt,param,stepfail)
                            dtleft = dtleft - dt
                            if (dtleft <= 0.0_DP) exit
                            dt = min(dtleft,dt)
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
            do j = ring%iFRL,ring%nbins
                ! skip bins that don't have enough mass
                if (ring%sigma(j) * param%MU2KG/param%DU2M**2 < NOSPAWN_THRESHOLD_SIGMA) cycle
                    
                ! skip bins that already have a seed 
                if (seed%nbody > 0) then
                    if (any(seed%ringbin(1:seed%nbody) == j)) cycle
                end if
                call seed%spawn(cb,ring,j,param)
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

    module subroutine ringmoons_step_ring(self,cb,dt,param,stepfail)
        use, intrinsic :: ieee_exceptions
        implicit none
        ! Arguments
        class(ringmoons_ring),      intent(inout) :: self
        class(ringmoons_cb),        intent(in)    :: cb
        real(DP),                   intent(in)    :: dt
        class(swiftest_parameters), intent(in)    :: param
        logical,                    intent(out)   :: stepfail
        ! Internals
        real(DP),dimension(0:self%nbins+1) :: S,Snew,Sn1,Sn2,fac,artnu,L,dM1,dM2
        integer(I4B)                       :: i,N,j,loop
        logical, dimension(size(IEEE_ALL))      :: fpe_halting_modes
        integer(I4B), parameter :: MAX_LOOP_SOLVER = 10000
        real(DP), parameter :: ARTNU_FAC = 1.0_DP / 16.0_DP 
        real(DP), save :: mass_ring_orig
        real(DP) :: mass_ring
        real(DP) :: flux_in, mass_in, mass_before
        logical, save:: first_step = .true.
            !! Artificial viscosity factor to prevent negative mass bins. 
        if (first_step) then
            mass_ring_orig = sum(self%mass(:))
            first_step = .false.
        end if
        ! Guard against underflow errors when rings surface mass density gets too small
        call ieee_get_halting_mode(IEEE_ALL,fpe_halting_modes)
        call ieee_set_halting_mode(ieee_underflow, .false.)

        ! The ghost bins carry no surface density. Their mass may hold material that has left the ring (see below), and a 
        ! surface density computed from it would give them a viscosity
        self%sigma(0) = 0.0_DP
        self%sigma(self%nbins+1) = 0.0_DP
        self%Gsigma(0) = 0.0_DP
        self%Gsigma(self%nbins+1) = 0.0_DP
        call self%update(cb,param)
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
            ! outer edge, goes to bin N+1 for ringmoons_step_system to take out of the ring.
            mass_in = 3 * PI * dt / ring%deltaX * flux_in
            ring%mass(0) = ring%mass(0) + mass_in
            ring%mass(N+1) = ring%mass(N+1) + (mass_before - sum(ring%mass(1:N))) - mass_in

            mass_ring = sum(ring%mass(:))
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
        class(ringmoons_cb),        intent(inout) :: cb
        class(ringmoons_ring),      intent(inout) :: ring
        real(DP),                   intent(in)    :: dt
        class(swiftest_parameters), intent(in)    :: param
        logical,                    intent(out)   :: stepfail
        ! Internals
        integer(I4B)                              :: i, j, Ns
        real(DP)                                  :: Li, Lj, impact_b
        real(DP),dimension(0:ring%nbins+1)        :: dTorque_ring,mringf,Torquei
        real(DP),dimension(self%nbody)            :: af, mf, dTtide
        logical                                   :: chomped
        logical, dimension(size(IEEE_ALL))      :: fpe_halting_modes
        ! Guard against underflow errors when rings surface mass density gets too small
        call ieee_get_halting_mode(IEEE_ALL,fpe_halting_modes)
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
                                      dt, param, dTtide, dTorque_ring, mringf, stepfail)
            if (stepfail) then
                call ieee_set_halting_mode(IEEE_ALL, fpe_halting_modes)
                return
            end if

            seed%a(1:Ns) = af(1:Ns)
            seed%mass(1:Ns) = mf(1:Ns)
            seed%Gmass(1:Ns) = param%GU * seed%mass(1:Ns)
            seed%mu(1:Ns) = cb%Gmass + seed%Gmass(1:Ns)
            ! Keep each seed's radius in step with its mass. seed%convert_to_symba_pl uses it for the new body's radius and
            ! escape velocity, and a seed that only grew by accretion would otherwise keep the ring particle radius it
            ! spawned with
            where ((seed%status(1:Ns) == ACTIVE) .and. (seed%density(1:Ns) > 0.0_DP))
                seed%radius(1:Ns) = (3 * seed%mass(1:Ns) / (4 * PI * seed%density(1:Ns)))**THIRD
            end where
            ring%mass(:) = mringf(:)
            ring%sigma(:) = ring%mass(:) / ring%deltaA(:)
            call ring%reset(seed,cb,param)
            call ring%update(cb,param)
            cb%dL(3) = cb%dL(3) - sum(dTtide(1:Ns))
            ring%Torque(:) = Torquei(:) + dTorque_ring(:) / dt
            
            cb%rot(3) = (cb%L0(3) + cb%dL(3)) / (cb%Ip(3) * cb%mass * cb%radius**2) * RAD2DEG
            seed%Torque(:) = 0.0_DP
            seed%Ttide(:) = 0.0_DP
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

    subroutine ringmoons_step_rkf45(abody, mbody, Gmass, mu, density, rkf_tol, ring, cb, dt, param, dTtide, dTorque_ring, mringf, &
                                    stepfail)
        !! author: David A. Minton
        !!
        !! Integrates the semimajor axes and masses of a set of bodies (seeds or SyMBA massive bodies) together with the ring
        !! mass over dt, using an adaptive Runge-Kutta-Fehlberg 4(5) method. Each body feels the tidal torque from the central
        !! body, accretes ring mass, and exchanges Lindblad torques with the ring. The ring loses the mass the bodies accrete.
        !! The input ring is not changed: its new mass is returned in mringf, and the ring torque in dTorque_ring.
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
        class(ringmoons_cb),           intent(in)    :: cb
            !! Ringmoons central body object
        real(DP),                      intent(in)    :: dt
            !! Time to integrate over
        class(swiftest_parameters),    intent(in)    :: param
            !! Current run configuration parameters
        real(DP), dimension(:),        intent(out)   :: dTtide
            !! Tidal angular momentum given to each body over dt
        real(DP), dimension(0:),       intent(out)   :: dTorque_ring
            !! Lindblad torque on each ring bin, integrated over dt
        real(DP), dimension(0:),       intent(out)   :: mringf
            !! Mass of each ring bin at the end of dt
        logical,                       intent(out)   :: stepfail
            !! Set to .true. if the integration did not finish
        ! Internals
        !Runge-Kutta-Fehlberg parameters
        integer(I4B),parameter                      :: rkfo = 6
        real(DP),dimension(6,5),parameter           :: rkf45_btab = reshape( & ! Butcher tableau for Runge-Kutta-Fehlberg method
            [         1./4.,       1./4.,          0.,            0.,           0.,           0.,&
                        3./8.,      3./32.,      9./32.,            0.,           0.,           0.,&
                    12./13., 1932./2197., -7200./2197.,  7296./2197.,           0.,           0.,&
                        1.,   439./216.,          -8.,   3680./513.,   -845./4104.,          0.,&
                        1./2.,     -8./27.,           2., -3544./2565.,   1859./4104.,    -11./40.], shape(rkf45_btab))
        real(DP),dimension(6),parameter           :: rkf5_coeff =  [ 16./135., 0., 6656./12825., 28561./56430., -9./50., 2./55. ]
        real(DP),dimension(6),parameter           :: rkf4_coeff =  [ 25./216., 0., 1408./2565. ,  2197./4104. , -1./5. ,     0. ]
        integer(I4B)                              :: i, rkn, loop, nloops, Ns
        real(DP)                                  :: dti,dtleft,dtmin,sarr,maxE
        class(ringmoons_ring), allocatable        :: iring
        real(DP),dimension(0:ring%nbins+1)        :: mringi,Torquef,Tlind
        real(DP),dimension(0:ring%nbins+1,rkfo)   :: kr,kL
        real(DP),dimension(size(abody),rkfo)          :: ka,km,kT
        real(DP),dimension(size(abody))               :: Ea, Em,ascale,mscale
        real(DP),dimension(size(abody))               :: ai,af,mi,mf,Ttidef
        real(DP),dimension(size(abody))               :: Torque, Ttide, mdot, adot
        real(DP),dimension(size(abody))               :: a, mass ! Values at each Runge-Kutta stage
        integer(I4B),dimension(size(abody))           :: ringbin
        logical                                   :: goodstep
        real(DP),parameter                        :: DTMIN_FAC = 1e-16_DP
        integer(I4B)                              :: Nnegative_seed,Nbig_error
        logical, dimension(size(IEEE_ALL))      :: fpe_halting_modes

        ! Guard against underflow errors when rings surface mass density gets too small
        call ieee_get_halting_mode(IEEE_ALL,fpe_halting_modes)
        call ieee_set_halting_mode(ieee_underflow, .false.)

        Ns = size(abody)
        stepfail = .false.
        dTtide(:) = 0.0_DP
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
                kT(:,:) = 0.0_DP
                kL(:,:) = 0.0_DP
                goodstep = .true.

                do rkn = 1,rkfo ! Runge-Kutta steps 
                    Torque(:) = 0.0_DP
                    Ttide(:) = 0.0_DP
                    ! Allow seeds to have negative mass/semimajor axis during intermediate steps, but we'll check at the end to make
                    ! sure that the final result isn't negative
                    if (rkn == 1) then ! The first stage is evaluated at the initial state (the tableau has no column for it)
                        a(1:Ns) = ai(1:Ns)
                        mass(1:Ns) = mi(1:Ns)
                        iring%mass(:)  = mringi(:)
                    else
                        a(1:Ns) = ai(1:Ns) + matmul(ka(1:Ns,1:rkn-1), rkf45_btab(2:rkn,rkn-1))
                        mass(1:Ns) = mi(1:Ns) + matmul(km(1:Ns,1:rkn-1), rkf45_btab(2:rkn,rkn-1))
                        iring%mass(:)  = mringi(:) + matmul(kr(:,1:rkn-1),rkf45_btab(2:rkn,rkn-1))
                    end if
                    iring%sigma(:) = iring%mass(:) / iring%deltaA(:)
                    iring%Gsigma(:) = param%GU * iring%sigma(:)
                    ringbin(1:Ns) = iring%find_bin(a(1:Ns))

                    Ttide(1:Ns) = ringmoons_torque_tidal(cb, a(1:Ns), mass(1:Ns), mu(1:Ns))
                    Torque(1:Ns) = Torque(1:Ns) + Ttide(1:Ns)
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
                        kr(ringbin(i),rkn) = kr(ringbin(i),rkn) - dti * mdot(i)
                    end do
                    km(:,rkn) = dti * mdot(:) ! Grow the seed
                    ka(:,rkn) = dti * adot(:) ! Migrate the seed
                    kT(:,rkn) = dti * Ttide(:) ! Tidal torque on the seed
                    kL(:,rkn) = kL(:,rkn) + dti * Tlind(:) ! Lindblad torque on the ring
                end do
               
                ! Allow ring mass to go negative, as it will get filled in by sigma_solver
                mringf(:) = mringi(:) + matmul(kr(:,1:rkfo), rkf5_coeff(1:rkfo))
                af(1:Ns) = ai(1:Ns) + matmul(ka(1:Ns,1:rkfo), rkf5_coeff(1:rkfo))

                !Don't let seed semimajor axes go negative
                if (any(af(1:Ns) < 0.0_DP)) then
                    Nnegative_seed = Nnegative_seed + 1 
                    dti = 0.5_DP * dti
                    cycle steploop
                end if

                mf(1:Ns) = mi(1:Ns) + matmul(km(1:Ns,1:rkfo), rkf5_coeff(1:rkfo))

                ! Don't let final masses go netative.
                if (any(mf(1:Ns) < 0.0_DP)) then
                    Nnegative_seed = Nnegative_seed + 1 
                    dti = 0.5_DP * dti
                    cycle steploop
                end if

                ! use the initial value and derivative for error scaling
                ascale(1:Ns) = abs(ai(1:Ns)) + abs(ka(1:Ns,1)) 

                Ea(1:Ns) = abs(matmul(ka(1:Ns,:), (rkf5_coeff(:) - rkf4_coeff(:))))
                maxE = maxval(Ea(1:Ns) / ascale(1:Ns)) / rkf_tol

                if ((maxE > 1.0_DP).and.(dti > dtmin)) then
                    ! seed a error too high
                    dti = 0.9_DP * dti / maxE**(0.25_DP)
                    goodstep =.false.
                    Nbig_error = Nbig_error + 1
                    cycle steploop
                end if

                mscale(1:Ns) = abs(mi(1:Ns)) + abs(km(1:Ns,1)) 
                Em(1:Ns) = abs(matmul(km(1:Ns,:), (rkf5_coeff(:) - rkf4_coeff(:))))
                maxE = max(maxE, maxval(Em(1:Ns) / mscale(1:Ns)) / rkf_tol)

                if (maxE > 1.0_DP) then
                    if (dti > dtmin) then
                        ! seed m error too high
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
                    sarr = max(0.90_DP / maxE**(0.25_DP),1._DP)
                end if

                ! save final state of seed and ring and average of torques
                Torquef(:) = matmul(kL(:,1:rkfo), rkf5_coeff(1:rkfo))
                Ttidef(1:Ns) = matmul(kT(1:Ns,1:rkfo), rkf5_coeff(1:rkfo))
                ai(1:Ns) = af(1:Ns)
                mi(1:Ns) = mf(1:Ns)
                mringi(:) = mringf(:)
                dTtide(1:Ns) = dTtide(1:Ns) + Ttidef(1:Ns)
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

    function ringmoons_dadt(a,mass,Gmass,mu,Torque,mdot) result(adot)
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
        logical, dimension(size(IEEE_ALL))      :: fpe_halting_modes

        ! Guard against underflow errors when rings surface mass density gets too small
        call ieee_get_halting_mode(IEEE_ALL,fpe_halting_modes)
        call ieee_set_halting_mode(ieee_underflow, .false.)
        associate(Ns => size(a))
            adot(1:Ns) = Torque(1:Ns) / (sqrt(mu(1:Ns) * a(1:Ns))) &
                        - mdot(1:Ns) * (1._DP  + Gmass(1:Ns) / (2 *mu(1:Ns)))
            adot = 2 * adot * a(1:Ns) / mass(1:Ns)
        end associate

        call ieee_set_halting_mode(IEEE_ALL, fpe_halting_modes)
        return
    end function ringmoons_dadt

    function ringmoons_dMdt(a,mass,density,ringbin,ring,cb,param) result(mdot)
        !! Rate at which each input body (seed or massive body) accretes mass from the ring bin it is in
        use, intrinsic :: ieee_exceptions
        implicit none
        real(DP),     dimension(:), intent(in) :: a
            !! Semimajor axis of each body
        real(DP),     dimension(:), intent(in) :: mass
            !! Mass of each body
        real(DP),     dimension(:), intent(in) :: density
            !! Mass density of each body
        integer(I4B), dimension(:), intent(in) :: ringbin
            !! Ring bin each body is in
        class(ringmoons_ring), intent(in) :: ring
        class(ringmoons_cb), intent(in) :: cb 
        class(swiftest_parameters), intent(in) :: param
        real(DP), dimension(size(a)) :: mdot

        ! Internals
        integer(I4B)                           :: i
        real(DP), dimension(size(a))           :: C
        real(DP),parameter                     :: eff2   = 1e-7_DP ! This term gets the growth rate to match up closely to Andy's
        real(DP),parameter                     :: growth_exp = 4._DP / 3._DP
        real(DP), parameter                    :: SIGLIMIT = 1e-100_DP
        logical, dimension(size(IEEE_ALL))     :: fpe_halting_modes

        ! Guard against underflow errors when rings surface mass density gets too small
        call ieee_get_halting_mode(IEEE_ALL,fpe_halting_modes)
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

    module subroutine ringmoons_step_system(self, param, t, dt)
        !! author: David A. Minton
        !!
        !! Step the full nbody system forward in time and call the SyMBA step
        !!
        !! Adapted from Andrew Hesselbrock's  RING-MOONS Python scripts
        implicit none
        ! Arguments
        class(ringmoons_nbody_system), intent(inout) :: self
            !! Ringmoons nbody system object
        class(swiftest_parameters), intent(inout)    :: param
            !! Current run configuration parameters
        real(DP),                   intent(in)       :: t
            !! Simulation time
        real(DP),                   intent(in)       :: dt
            !! Current stepsize
        ! Internals
        real(DP)                            :: dth

        ! Symmetric split around the SyMBA step, similar to Salmon and Canup, 2019 https://doi.org/10.3847/1538-4357/ab2b96
        ! Ring/seed for dt/2, SyMBA for dt, ring/seed for dt/2, so that the ring, seeds, and n-body system are all at t + dt at
        ! the end of every step. The order inside each ring/seed half (accrete, seed, ring) is not reversed in the second half
        ! because the ring step uses the torques computed by the seed step.
        ! Seeds and SyMBA particles are converted into each other only once per step, after the second ring/seed half, when
        ! the ring, seeds, and n-body system are all synchronized at t + dt. Converting inside the sub-step loop would skip
        ! the remainder of the converted object's evolution for that step, and bodies added to pl_adds before the SyMBA step
        ! would be cleared by symba_step_reset_system.
        dth = 0.5_DP * dt

        call ringmoons_step_ring_and_particles(self, param, dth)

        call symba_step_system(self, param, t, dt)

        call ringmoons_step_ring_and_particles(self, param, dth)

        self%ring%t = t + dt

        ! Convert SyMBA particles that are too small or inside the rigid Roche limit to seeds, then any sufficiently large
        ! seeds to SyMBA particles. Neither conversion can undo the other in the same step. Only the ringmoons-symba
        ! integrator converts; plain ringmoons never does.
        if (param%integrator == INT_RINGMOONS_SYMBA) then
            select type(pl => self%pl)
            class is (ringmoons_pl)
                if (pl%nbody > 0) call pl%convert_to_seed(self, param, t + dt)
            end select
            ! A body that became a seed inside the rigid Roche limit is turned into ring material now, as seed%restructure
            ! does at the end of every sub-step, so that no seed is left inside the rigid Roche limit at the end of the step
            associate(seed => self%seed, ring => self%ring)
                if (any((seed%status(1:seed%nbody) == ACTIVE) .and. (seed%a(1:seed%nbody) <= ring%RRL))) then
                    select type(cb => self%cb)
                    class is (ringmoons_cb)
                        call seed%restructure(cb, ring, param)
                    end select
                end if
            end associate
            if (self%seed%nbody > 0) call self%seed%convert_to_symba_pl(self, param, t + dt)
        end if

        return
    end subroutine ringmoons_step_system

    subroutine ringmoons_step_ring_and_particles(self, param, dtstep)
        !! author: David A. Minton
        !!
        !! Advance the ring and seeds (accretion onto the central body, seed evolution, ring evolution, and seed restructuring)
        !! forward by dtstep, sub-stepping as needed for stability. A failed sub-step is restarted from the saved state with a
        !! smaller sub-step size.
        implicit none
        ! Arguments
        class(ringmoons_nbody_system), intent(inout) :: self
            !! Ringmoons nbody system object
        class(swiftest_parameters),    intent(inout) :: param
            !! Current run configuration parameters
        real(DP),                      intent(in)    :: dtstep
            !! Total time to advance the ring and seeds
        ! Internals
        real(DP),     parameter             :: DTMIN_FAC = 1e-16_DP
        integer(I4B), parameter             :: SUBMAX = 2
        logical                             :: stepfail
        real(DP)                            :: dtring,dtleft
        integer(I4B)                        :: loop,subcount
        class(ringmoons_nbody_system), allocatable  :: old_system
        logical                             :: lbodies
        real(DP), dimension(:), allocatable :: apl, mpl, apl_save, mpl_save
        real(DP)                            :: E_before

        allocate(old_system, mold=self)

        ! Under ringmoons-symba, the SyMBA bodies feel the ring and the central body through the same Ringmoons torques and
        ! accretion as the seeds. pl%ring_step works on 1D copies of their semimajor axes and masses (apl, mpl), and pl itself
        ! is changed only once, by pl%ring_kick after the half-step succeeds, so a failed sub-step never has to restore it.
        lbodies = (param%integrator == INT_RINGMOONS_SYMBA) .and. (self%pl%nbody > 0)

        subcount = 0
        dtleft = dtstep
        dtring = dtleft

        allocate(old_system%ring, source=self%ring)
        allocate(old_system%seed, source=self%seed)
        allocate(old_system%cb,   source=self%cb)
        do loop = 1, LOOPMAX
            select type(cb => self%cb)
            class is (ringmoons_cb)
            associate(ring => self%ring, seed => self%seed)
                if (loop == LOOPMAX) then
                    write(*,*) 'LOOPMAX reached in seed evolution. Ringmoons_step failed'
                    call base_util_exit(FAILURE)
                end if

                ring%Torque(:) = 0.0_DP
                if (seed%nbody > 0) seed%Torque(:) = 0.0_DP

                call ring%update(cb,param)
                
                dtring = ring%get_dt(dtring)

                call cb%accrete(ring, seed, param, dtring)

                call seed%step(cb, ring, dtring, param, stepfail)

                if (stepfail) then
                    dtring = dtring / SUBMAX
                    subcount = 0
                    call ringmoons_step_restart(self,old_system)
                    if (lbodies) call ringmoons_step_restore_pl(apl, mpl, apl_save, mpl_save)
                    cycle
                end if

                ! After the seeds, the SyMBA bodies interact with the ring as the seeds left it
                if (lbodies) then
                    select type(pl => self%pl)
                    class is (ringmoons_pl)
                        call pl%ring_step(cb, ring, dtring, param, apl, mpl, stepfail)
                    end select
                    if (stepfail) then
                        dtring = dtring / SUBMAX
                        subcount = 0
                        call ringmoons_step_restart(self,old_system)
                        call ringmoons_step_restore_pl(apl, mpl, apl_save, mpl_save)
                        cycle
                    end if
                end if

                call ring%step(cb, dtring, param, stepfail)
                if (stepfail) then
                    if (dtring > dtstep * DTMIN_FAC) then
                        dtring = dtring / submax
                        subcount = 0
                        call ringmoons_step_restart(self,old_system)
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
                    call cb%accrete(ring,seed,param,dtring)
                    ring%Torque(:) = 0.0_DP
                    exit
                end if
                if (subcount == 2 * submax) then
                    dtring = min(dtleft, submax * dtring)
                    subcount = 0
                end if
                dtring = min(dtleft, dtring)

                deallocate(old_system%cb, old_system%ring, old_system%seed)
                allocate(old_system%ring, source=self%ring)
                allocate(old_system%seed, source=self%seed)
                allocate(old_system%cb,   source=self%cb)
                if (lbodies) then
                    apl_save = apl
                    mpl_save = mpl
                end if
            end associate
            end select
        end do

        ! Kick the SyMBA bodies with the semimajor axis and mass changes from the half-step. The energy change goes into
        ! E_untracked.
        if (lbodies .and. allocated(apl)) then
            if (param%lenergy) then
                call self%get_energy_and_momentum(param)
                E_before = self%te
            end if
            select type(pl => self%pl)
            class is (ringmoons_pl)
                call pl%ring_kick(self%cb, param, apl, mpl)
            end select
            if (param%lenergy) then
                call self%get_energy_and_momentum(param)
                self%E_untracked = self%E_untracked + (self%te - E_before)
            end if
        end if

        return
    end subroutine ringmoons_step_ring_and_particles

    module subroutine ringmoons_step_ring_pl(self, cb, ring, dt, param, apl, mpl, stepfail)
        !! author: Kaustub P. Anand
        !!
        !! Advances the SyMBA bodies' 1D semimajor axes and masses (apl, mpl) by dt through the same interactions as the seeds:
        !! the tidal torque from the central body, accretion of ring mass, and Lindblad torques with the ring. The ring loses the
        !! mass the bodies accrete and feels the opposite Lindblad torque, and the central body's spin takes the opposite tidal
        !! torque. The bodies' orbits are not changed here; pl%ring_kick applies apl and mpl to them at the end of the half-step.
        !! On the first call of a half-step (apl not allocated), apl and mpl are set from the bodies' osculating semimajor axes
        !! and masses. Their Gmass and mu are held fixed over the half-step (problem 15).
        !! Only bound, prograde bodies whose semimajor axis is outside the central body interact with the ring, since the
        !! ring physics treats every body like a seed on a circular, prograde, equatorial orbit. Prograde bodies outside the
        !! ring still feel the tidal and Lindblad torques. Unbound and retrograde bodies are left to SyMBA: their apl and mpl
        !! are not changed, so pl%ring_kick leaves them as they are, and their ringbin is set to -1. The bodies' orbits only
        !! change in pl%ring_kick at the end of the half-step, so the same bodies are chosen in every sub-step and retry.
        implicit none
        ! Arguments
        class(ringmoons_pl),                 intent(inout) :: self
            !! Ringmoons massive body object
        class(ringmoons_cb),                 intent(inout) :: cb
            !! Ringmoons central body object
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
        real(DP),     dimension(:), allocatable :: aring, mring, dTtide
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
                    call swiftest_gr_pseudovel2vel(param, pl%mu(i), pl%rh(:,i), pl%vh(:,i), vh(:))
                else
                    vh(:) = pl%vh(:,i)
                end if
                call swiftest_orbel_xv2el(pl%mu(i), pl%rh(1,i), pl%rh(2,i), pl%rh(3,i), vh(1), vh(2), vh(3), &
                                          a, e, inc, capom, omega, capm, varpi, lam, f, cape, capf)
                if (linit) apl(i) = a
                hz = pl%rh(1,i) * vh(2) - pl%rh(2,i) * vh(1)
                lring(i) = (e < 1.0_DP) .and. (a > cb%radius) .and. (hz > 0.0_DP)
            end do
            if (linit) mpl(1:npl) = pl%mass(1:npl)
            where (.not. lring(1:npl)) pl%ringbin(1:npl) = -1
            nring = count(lring(1:npl))
            if (nring == 0) return

            allocate(iring(nring), aring(nring), mring(nring), dTtide(nring))
            iring(:) = pack([(i, i = 1, npl)], lring(1:npl))
            aring(:) = apl(iring(:))
            mring(:) = mpl(iring(:))
            pl%ringbin(iring(:)) = ring%find_bin(aring(:))

            call ringmoons_step_rkf45(aring, mring, pl%Gmass(iring(:)), pl%mu(iring(:)), pl%density(iring(:)), pl%rkf_tol, &
                                      ring, cb, dt, param, dTtide, dTorque_ring, mringf, stepfail)
            if (stepfail) return
            apl(iring(:)) = aring(:)
            mpl(iring(:)) = mring(:)

            ring%mass(:) = mringf(:)
            ring%sigma(:) = ring%mass(:) / ring%deltaA(:)
            call ring%update(cb,param)
            cb%dL(3) = cb%dL(3) - sum(dTtide(:))
            ring%Torque(:) = ring%Torque(:) + dTorque_ring(:) / dt
            cb%rot(3) = (cb%L0(3) + cb%dL(3)) / (cb%Ip(3) * cb%mass * cb%radius**2) * RAD2DEG
            pl%ringbin(iring(:)) = ring%find_bin(apl(iring(:)))
        end associate

        return
    end subroutine ringmoons_step_ring_pl

    module subroutine ringmoons_step_kick_pl(self, cb, param, apl, mpl)
        !! author: Kaustub P. Anand
        !!
        !! Applies the 1D semimajor axis and mass changes from pl%ring_step to the SyMBA bodies. Each body's mass, Gmass, mu and
        !! radius are updated, and its semimajor axis is set to apl while its other orbital elements are kept, so the bodies
        !! change the same way seeds do. Only bodies whose semimajor axis or mass changed are kicked, and unbound bodies are
        !! skipped. Sets lfirstkick so that SyMBA rebuilds the barycentric velocities at the start of its next step.
        implicit none
        ! Arguments
        class(ringmoons_pl),        intent(inout) :: self
            !! Ringmoons massive body object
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
                    call swiftest_gr_pseudovel2vel(param, pl%mu(i), pl%rh(:,i), pl%vh(:,i), vh(:))
                else
                    vh(:) = pl%vh(:,i)
                end if
                call swiftest_orbel_xv2el(pl%mu(i), pl%rh(1,i), pl%rh(2,i), pl%rh(3,i), vh(1), vh(2), vh(3), &
                                          a, e, inc, capom, omega, capm, varpi, lam, f, cape, capf)
                if ((apl(i) == a) .and. (mpl(i) == pl%mass(i))) cycle ! Nothing changed
                if ((e >= 1.0_DP) .or. (a <= 0.0_DP)) cycle ! Unbound bodies are not kicked
                pl%mass(i) = mpl(i)
                pl%Gmass(i) = param%GU * mpl(i)
                pl%mu(i) = cb%Gmass + pl%Gmass(i)
                pl%radius(i) = (3 * pl%mass(i) / (4 * PI * pl%density(i)))**THIRD
                call swiftest_orbel_el2xv(pl%mu(i), apl(i), e, inc, capom, omega, capm, &
                                          pl%rh(1,i), pl%rh(2,i), pl%rh(3,i), vh(1), vh(2), vh(3))
                if (param%lgr) then
                    call swiftest_gr_vel2pseudovel(param, pl%mu(i), pl%rh(:,i), vh(:), pl%vh(:,i))
                else
                    pl%vh(:,i) = vh(:)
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
        !! yet (the first sub-step of the half-step failed), they are deallocated so that pl%ring_step sets them up again.
        implicit none
        real(DP), dimension(:), allocatable, intent(inout) :: apl, mpl
        real(DP), dimension(:), allocatable, intent(in)    :: apl_save, mpl_save

        if (allocated(apl_save)) then
            apl(:) = apl_save(:)
            mpl(:) = mpl_save(:)
        else
            if (allocated(apl)) deallocate(apl)
            if (allocated(mpl)) deallocate(mpl)
        end if

        return
    end subroutine ringmoons_step_restore_pl

    subroutine ringmoons_step_restart(system, old_system)
        implicit none
        class(ringmoons_nbody_system), intent(inout) :: system
        class(ringmoons_nbody_system), intent(inout) :: old_system

        call move_alloc(old_system%ring, system%ring)
        call move_alloc(old_system%seed, system%seed)
        call move_alloc(old_system%cb, system%cb)
        allocate(old_system%ring, source=system%ring)
        allocate(old_system%seed, source=system%seed)
        allocate(old_system%cb, source=system%cb)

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
        class(ringmoons_cb),        intent(in)    :: cb
            !! Ringmoons central body object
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
