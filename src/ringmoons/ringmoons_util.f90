! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License 
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty 
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest. 
! If not, see: https://www.gnu.org/licenses. 

submodule(ringmoons) s_ringmoons_util
    use swiftest
    use swiftest_arrow_store
contains

    module subroutine ringmoons_util_accrete_cb(self,ring,seed,param,dt)
        use, intrinsic :: ieee_exceptions
        implicit none

        ! Arguments
        class(ringmoons_cb),        intent(inout) :: self
            !! Ringmoons central body object
        class(ringmoons_ring), intent(inout) :: ring
            !! Ringmoons ring object
        class(ringmoons_seed), intent(inout) :: seed
            !! Ringmoons seed obje3ct
        class(swiftest_parameters), intent(in) :: param
            !! Current run configuration parameters
        real(DP),intent(in)                :: dt
            !! Current time step size

        ! Internals
        integer(I4B) :: i,j,iin
        real(DP) :: Lplanet, Lring, Ltot,Rnew,Mnew, Lorig,Mring,dGMtot,Lnow,rfac
        real(DP),dimension(seed%nbody) :: afac
        real(DP),dimension(0:ring%nbins+1)        :: mtmp,Lring_orig,Lring_now,dL
        real(DP) :: Lp0,Ls0,Lp1,Ls1,Lr0,Lr1,drot0,drot1
        logical, dimension(size(IEEE_ALL))      :: fpe_halting_modes

        ! Guard against underflow errors when rings surface mass density gets too small
        call ieee_get_halting_mode(IEEE_ALL,fpe_halting_modes)
        call ieee_set_halting_mode(ieee_underflow, .false.)
        
        associate(cb => self)
            ring%inside = ring%find_bin(cb%radius)
            dGMtot = sum(param%GU*ring%mass(0:ring%inside))
            if (dGMtot <= epsilon(1.0_DP)*cb%dGM) then
                call ieee_set_halting_mode(IEEE_ALL, fpe_halting_modes)
                return
            end if
            !Add ring mass and angular momentum to planet
            Lring_orig(:) = ring%mass(:) * ring%Iz(:) * ring%nkep(:) 
            Lring = sum(Lring_orig(0:ring%inside))
            cb%dGM = cb%dGM + dGMtot 
            cb%dL(3) = Lring + cb%dL(3) 
            cb%Gmass = cb%dGM  + cb%GM0
            cb%mass = cb%Gmass / param%GU
            cb%radius = (3*cb%mass/(4*PI*cb%density))**THIRD
            cb%dR= cb%radius - cb%R0
            drot0 = cb%L0(3) * RAD2DEG / (cb%Ip(3) * cb%mass * cb%radius**2)  
            drot1 = cb%dL(3) * RAD2DEG / (cb%Ip(3) * cb%mass * cb%radius**2)
            cb%rot(3) = drot1 + drot0

            ring%mass(0:ring%inside) = 0.0_DP
            ring%sigma(0:ring%inside) = 0.0_DP

            if (seed%nbody > 0) then
                afac(1:seed%nbody) = 1._DP - dGMtot / seed%mu(1:seed%nbody)
                seed%a(1:seed%nbody) = seed%a(1:seed%nbody) * afac(1:seed%nbody)
            end if

            ! update body-dependent parameters as needed
            rfac = 1._DP - dGMtot / cb%Gmass
            ring%r_outer = ring%r_outer * rfac
            ring%r_inner = ring%r_inner * rfac

            ! Save the mass so that we can correct for the change in geometry
            mtmp(:) = ring%mass(:)
            call ring%reset(seed,cb,param)
            ring%mass(:) = mtmp(:)
            ring%sigma(:) = ring%mass(:) / ring%deltaA(:)
            ring%Gsigma(:) = param%GU * ring%sigma(:)
            
            ! Any difference in angular momentum in each ring bin will result in a torque in that bin
            Lring_now(:) = ring%mass(:) * ring%Iz(:) * ring%nkep(:) 
            dL(0:ring%inside) = 0.0_DP
            dL(ring%nbins+1) = 0.0_DP
            dL(ring%inside+1:ring%nbins) = (Lring_now(ring%inside+1:ring%nbins) - Lring_orig(ring%inside+1:ring%nbins)) / dt
            ring%Torque(:) = ring%Torque(:) - dL(:) 
        end associate

        call ieee_set_halting_mode(IEEE_ALL, fpe_halting_modes)
        return
    end subroutine ringmoons_util_accrete_cb

    module subroutine ringmoons_util_dealloc_ring(self)
        !! author: David A. Minton
        !!
        !! Deallocates all allocatabale arrays
        implicit none
        ! Arguments
        class(ringmoons_ring),  intent(inout) :: self 
            !! Ringmoons ring object

        self%nbins = 0
        if (allocated(self%r))       deallocate(self%r)
        if (allocated(self%X))       deallocate(self%X)
        if (allocated(self%X2))      deallocate(self%X2)
        if (allocated(self%r_hstar)) deallocate(self%r_hstar)
        if (allocated(self%deltaA))  deallocate(self%deltaA)
        if (allocated(self%sigma))   deallocate(self%sigma)
        if (allocated(self%Gsigma))  deallocate(self%Gsigma)
        if (allocated(self%mass))    deallocate(self%mass)
        if (allocated(self%tau))     deallocate(self%tau)
        if (allocated(self%nu))      deallocate(self%nu)
        if (allocated(self%Q))       deallocate(self%Q)
        if (allocated(self%Iz))      deallocate(self%Iz)
        if (allocated(self%nkep))    deallocate(self%nkep)
        if (allocated(self%Torque))  deallocate(self%Torque)
        if (allocated(self%r_p))     deallocate(self%r_p)
        if (allocated(self%m_p))     deallocate(self%m_p)
        if (allocated(self%rho_p))   deallocate(self%rho_p)
        if (allocated(self%vrel_p))  deallocate(self%vrel_p)
        if (allocated(self%Y_21))    deallocate(self%Y_21)
        if (allocated(self%delta))   deallocate(self%delta)

        return
    end subroutine ringmoons_util_dealloc_ring

    module subroutine ringmoons_util_dealloc_seed(self)
        !! author: David A. Minton
        !!
        !! Deallocates all allocatabale arrays
        implicit none
        ! Arguments
        class(ringmoons_seed),  intent(inout) :: self 
            !! Ringmoons ring object

        self%nbody = 0
        if (allocated(self%status))  deallocate(self%status)
        if (allocated(self%id))      deallocate(self%id)
        if (allocated(self%info))    deallocate(self%info)
        if (allocated(self%a))       deallocate(self%a)
        if (allocated(self%mu))      deallocate(self%mu)
        if (allocated(self%mass))    deallocate(self%mass)
        if (allocated(self%Gmass))   deallocate(self%Gmass)
        if (allocated(self%rhill))   deallocate(self%rhill)
        if (allocated(self%radius))  deallocate(self%radius)
        if (allocated(self%density)) deallocate(self%density)
        if (allocated(self%ringbin)) deallocate(self%ringbin)
        if (allocated(self%Torque))  deallocate(self%Torque)
        if (allocated(self%Ttide))   deallocate(self%Ttide)

        return
    end subroutine ringmoons_util_dealloc_seed

    module subroutine ringmoons_util_dealloc_system(self)
        !! author: David A. Minton
        !!
        !! Deallocates all allocatables and resets all values to defaults. Acts as a base for a finalizer
        implicit none
        class(ringmoons_nbody_system), intent(inout) :: self
            !! Ringmoons nbody system object to deallocate
        if (allocated(self%ring)) deallocate(self%ring)
        if (allocated(self%seed)) deallocate(self%seed)
        call self%symba_nbody_system%dealloc()

        return
    end subroutine ringmoons_util_dealloc_system

    pure elemental module function ringmoons_util_find_bin(self,r) result(bin)
        !! author: David A. Minton
        !!
        !! Returns the bin containing radius r from the input ring.
        implicit none
        class(ringmoons_ring), intent(in)      :: self
            !! Ringmoons ring object
        real(DP), intent(in)                   :: r
            !! Radial distance at which to search for the bin
        integer(I4B)                           :: bin
            !! The bin containing radial distance r

        if (r > self%r_outer) then
            bin = self%nbins+1
        else if (r < self%r_inner) then
            bin = 0
        else
            bin = ceiling(2 * (sqrt(r) - sqrt(self%r_inner)) / self%deltaX) 
        end if
        
        return
    end function ringmoons_util_find_bin

    module function ringmoons_util_get_dt_ring(self,dtin) result(dtout)
        !! author: David A. Minton
        !!
        !! Calculates the maximum stable timestep for the surface mass density evolution that is not larger than dtin.
        !!
        !! Adapted from Andrew Hesselbrock's  RING-MOONS Python scripts
        implicit none

        ! Arguments
        class(ringmoons_ring), intent(in)  :: self
        real(DP), intent(in)               :: dtin
        real(DP)                           :: dtout

        ! Internals
        integer(I4B)                           :: i
        real(DP)                               :: sig_max,nu_max
        real(DP)                               :: torque_term
       
        associate(ring => self)
            ! Start with viscous stability
            dtout = dtin
    
            nu_max = max(maxval(ring%nu(:) / ring%X2(:)),0.0_DP)
    
            if (nu_max > 0.0_DP) then
                sig_max = 16 * (12._DP / (ring%deltaX)**2) * nu_max
                dtout = min(dtin,(sig_max)**(-1))
            end if
        end associate
        
        return
    end function ringmoons_util_get_dt_ring

    module subroutine ringmoons_util_update_ring(self,cb,param)
        !! author: David A. Minton
        !!
        !! Updates the ring velocity dispersion, Toomre parameter, and viscosity values
        implicit none
        class(ringmoons_ring), intent(inout) :: self
        class(ringmoons_cb), intent(in) :: cb
        class(swiftest_parameters), intent(in) :: param
        ! Internals
        integer(I4B) :: i

        associate(ring => self)       
            call ring%set_velocity_dispersion(cb,param)
            where(ring%sigma(:) > 1000 * VSMALL) 
                ring%Q(:) = ring%nkep(:) * ring%vrel_p(:) / (3.36_DP * ring%Gsigma(:))
                ring%tau(:) = PI * ring%r_p(:)**2 * ring%sigma(:) / ring%m_p(:)
                ring%nu(:) = ringmoons_viscosity(ring%Gsigma(:), ring%m_p(:), (ring%vrel_p(:))**2, &
                                                ring%r_p(:), ring%r_hstar(:), ring%Q(:), ring%tau(:), ring%nkep(:))
            elsewhere
                ring%Q(:) = huge(1._DP) / 10._DP
                ring%tau(:) = 0.0_DP
                ring%nu(:) = 0.0_DP
            end where
        end associate

        return
    end subroutine ringmoons_util_update_ring

    module subroutine ringmoons_util_reset_ring(self,seed,cb,param)
        !! author: David A. Minton
        !!
        !!  Resets ring torques and recomputes all dimensional quantities, such as ring extent and limits based on the current
        !! surface mass density and central body properties.
        use, intrinsic :: ieee_exceptions
        implicit none
        ! Arguments
        class(ringmoons_ring), intent(inout) :: self
        class(ringmoons_seed), intent(inout) :: seed
        class(ringmoons_cb), intent(in) :: cb
        class(swiftest_parameters), intent(in) :: param
        ! Internals
        integer(I4B)                        :: i, iFRL, iRRL
        real(DP)                            :: Xlo, rho_p
        logical, dimension(size(IEEE_ALL))      :: fpe_halting_modes

        ! Guard against underflow errors when rings surface mass density gets too small
        call ieee_get_halting_mode(IEEE_ALL,fpe_halting_modes)
        call ieee_set_halting_mode(ieee_underflow, .false.)
        associate(ring => self)
            ring%nu = 0.0_DP
            ring%X_inner = 2 * sqrt(ring%r_inner)
            ring%X_outer = 2 * sqrt(ring%r_outer)
            ring%deltaX = (ring%X_outer - ring%X_inner) / ring%nbins
            where (ring%r_p(:) > tiny(1.0_DP))
                ring%rho_p(:) = ring%m_p(:) / ((4.0_DP / 3.0_DP) * PI * ring%r_p(:)**3)
            end where
            ring%iFRL = ring%nbins / 2
            ring%iRRL = ring%nbins / 2
            do i = 1, 10
                if (ring%rho_p(ring%iFRL) > tiny(1.0_DP)) then
                    rho_p = ring%rho_p(ring%iFRL)
                else
                    rho_p = ring%rho_p(ring%nbins / 2)
                end if
                ring%FRL = 2.456_DP * cb%radius * (cb%density / rho_p)**(1._DP / 3._DP)

                ! end if
                if (ring%rho_p(ring%iRRL) > tiny(1.0_DP)) then
                    rho_p = ring%rho_p(ring%iRRL)
                else
                    rho_p = ring%rho_p(ring%nbins / 2)
                end if
                ring%RRL = 1.44_DP  * cb%radius * (cb%density / rho_p)**(1._DP / 3._DP)
                iFRL = ring%find_bin(ring%FRL)
                iRRL = ring%find_bin(ring%RRL)
                if ((iFRL == ring%iFRL) .and. (iRRL == ring%iRRL)) exit
                ring%iFRL = iFRL
                ring%iRRL = iRRL
            end do

            do i = 0,ring%nbins + 1
                ! Set up X coordinate system (see Bath & Pringle 1981)
                Xlo = ring%X_inner + ring%deltaX * (i - 1)
        
                ring%X(i) = Xlo + 0.5_DP * ring%deltaX
            end do
            ring%X2(:) = ring%X(:)**2
            ring%deltaA(:) = 0.25_DP * PI * ring%X(:)**3 * ring%deltaX 
            ring%r(:) = 0.25_DP * (ring%X(:))**2

            ! Specific moment of inertia of the ring bin and ring angular velocity
            ring%Iz(:) = (ring%r(:))**2
            ring%nkep(:) = sqrt(cb%Gmass / ring%r(:)**3)
            ring%mass(:) = ring%sigma(:) * ring%deltaA(:)
            ring%Gsigma(:) = param%GU * ring%sigma(:)
            
            ring%Torque(:) = 0.0_DP

            if (seed%nbody > 0) then
                seed%rhill(:) = seed%a(:) * (seed%mass(:) / cb%mass / 3)**THIRD
                seed%mu(:) = cb%Gmass + seed%Gmass(:)
                where (seed%status(:) == ACTIVE)
                    seed%ringbin(:)   = ring%find_bin(seed%a(:))
                elsewhere
                    seed%ringbin(:)   = 0
                end where
            end if

        end associate
        call ieee_set_halting_mode(IEEE_ALL, fpe_halting_modes)
        return
    end subroutine ringmoons_util_reset_ring

    module subroutine ringmoons_util_setup_ring(self, n, param)
        !! author: David A. Minton
        !!
        !! Constructor for the ringmoons_ring class. 
        !! Allocates space for all bins and initializes all components with a value. 
        implicit none
        class(ringmoons_ring),      intent(inout) :: self  
            !! Ringmoons ring object
        integer(I4B),               intent(in)    :: n     
            !! Number of bins to allocate space for
        class(swiftest_parameters), intent(in)    :: param 
            !! Current run configuration parameters

        if (n < 0) return

        call self%dealloc()
        self%nbins = n

        if (n == 0) return

        allocate(self%r(0:n+1))
        allocate(self%X(0:n+1))
        allocate(self%X2(0:n+1))
        allocate(self%r_hstar(0:n+1))
        allocate(self%deltaA(0:n+1))
        allocate(self%sigma(0:n+1))
        allocate(self%Gsigma(0:n+1))
        allocate(self%mass(0:n+1))
        allocate(self%tau(0:n+1))
        allocate(self%nu(0:n+1))
        allocate(self%Q(0:n+1))
        allocate(self%Iz(0:n+1))
        allocate(self%nkep(0:n+1))
        allocate(self%Torque(0:n+1))
        allocate(self%r_p(0:n+1))
        allocate(self%m_p(0:n+1))
        allocate(self%rho_p(0:n+1))
        allocate(self%vrel_p(0:n+1))
        allocate(self%Y_21(0:n+1))
        allocate(self%delta(0:n+1))

        self%r(:) = 0.0_DP
        self%X(:) = 0.0_DP
        self%X2(:) = 0.0_DP
        self%r_hstar(:) = 0.0_DP
        self%deltaA(:) = 0.0_DP
        self%sigma(:) = 0.0_DP
        self%Gsigma(:) = 0.0_DP
        self%mass(:) = 0.0_DP
        self%tau(:) = 0.0_DP
        self%nu(:) = 0.0_DP
        self%Q(:) = 0.0_DP
        self%Iz(:) = 0.0_DP
        self%nkep(:) = 0.0_DP
        self%Torque(:) = 0.0_DP
        self%r_p(:) = 0.0_DP
        self%m_p(:) = 0.0_DP
        self%rho_p(:) = 0.0_DP
        self%vrel_p(:) = 0.0_DP
        self%Y_21(:) = 0.0_DP
        self%delta(:) = 0.0_DP

        return
    end subroutine ringmoons_util_setup_ring

    module subroutine ringmoons_util_setup_seed(self, n, param)
        !! author: David A. Minton
        !!
        !! Constructor for the ringmoons_seed class. 
        !! Allocates space for all bins and initializes all components with a value. 
        implicit none
        class(ringmoons_seed),     intent(inout) :: self  
            !! Ringmoons seed object
        integer(I4B),               intent(in)    :: n
            !! Number of seeds to allocate space for
        class(swiftest_parameters), intent(in)    :: param 
            !! Current run configuration parameters
        integer(I4B) :: i

        if (n < 0) return
        call self%dealloc()

        self%nbody = n

        allocate(self%id(n))
        allocate(swiftest_particle_info :: self%info(n))
        allocate(self%status(n))
        allocate(self%a(n))
        allocate(self%mass(n))
        allocate(self%Gmass(n))
        allocate(self%mu(n))
        allocate(self%rhill(n))
        allocate(self%radius(n))
        allocate(self%density(n))
        allocate(self%ringbin(n))
        allocate(self%Torque(n))
        allocate(self%Ttide(n))

        do i = 1, n
            call self%info(i)%set_value(&
                name = "UNNAMED", &
                particle_type = "UNKNOWN", &
                status = "INACTIVE", & 
                origin_type = "UNKNOWN", &
                collision_id = 0, &
                origin_time = -huge(1.0_DP), & 
                origin_rh = [0.0_DP, 0.0_DP, 0.0_DP], &
                origin_vh = [0.0_DP, 0.0_DP, 0.0_DP], &
                discard_time = huge(1.0_DP), & 
                discard_rh = [0.0_DP, 0.0_DP, 0.0_DP], &
                discard_vh = [0.0_DP, 0.0_DP, 0.0_DP], &
                discard_body_id = -1  &
            )
        end do
        self%id(:) = 0
        self%status(:) = INACTIVE
        self%a(:) = 0.0_DP
        self%mass(:) = 0.0_DP
        self%Gmass(:) = 0.0_DP
        self%mu(:) = 0.0_DP
        self%rhill(:) = 0.0_DP
        self%radius(:) = 0.0_DP
        self%density(:) = 0.0_DP
        self%ringbin(:) = 0
        self%Torque(:) = 0.0_DP
        self%Ttide(:) = 0.0_DP

        return
    end subroutine ringmoons_util_setup_seed

    module subroutine ringmoons_util_setup_initialize_system(self, system_history, param)
        !! author: David A. Minton
        !!
        !! Initialize an SyMBA nbody system from files and sets up the encounter and collision structures
        !! 
        implicit none
        ! Arguments
        class(ringmoons_nbody_system), intent(inout) :: self 
            !! SyMBA nbody_system object
        class(swiftest_storage),allocatable, intent(inout) :: system_history 
            !! Stores the system history between output dumps
        class(swiftest_parameters), intent(inout) :: param 
            !! Current run configuration parameters 

        ! Call parent method
        select type(cb => self%cb)
        class is (ringmoons_cb)
        associate(nbody_system => self, ring=>self%ring, seed=>self%seed)
            call symba_util_setup_initialize_system(nbody_system, system_history, param)
            if (.not. swiftest_arrow_is_arrow_type(param%in_type)) then
                write(*,*) trim(adjustl(param%in_type)), " is not supported for RINGMOONS (use ARROW)"
                call base_util_exit(FAILURE, param%display_unit)
            end if
            call swiftest_arrow_read_ring_and_seed(ring, seed, self%t, param%nc_in, param, self%body_registry)
            call ring%reset(seed,cb,param)
            if (param%lrestart) call ring%update(cb, param)
            if (.not. param%lrestart) then
                call ringmoons_util_check_outer_edge(ring)
                call swiftest_arrow_initialize_ring_output(ring, param)
            end if
        end associate
        end select

        return
    end subroutine ringmoons_util_setup_initialize_system

    module subroutine ringmoons_util_assign_ids_seed(self, maxid)
        !! Gives a permanent id, taken from the nbody system's maxid, to every active seed that still has the temporary id given
        !! at spawn (id < 0), and names it accordingly. This is called on the live system when a snapshot is taken for output, 
        !! so that only seeds that survive long enough to be recorded use up an id (output slots are indexed by id).
        implicit none
        ! Arguments
        class(ringmoons_seed), intent(inout) :: self
            !! Ringmoons seed object
        integer(I4B),          intent(inout) :: maxid
            !! Current maximum id of the nbody system. Incremented for each id assigned
        ! Internals
        integer(I4B)            :: i
        character(NAMELEN)      :: newname
        character(*), parameter :: SEEDFMT = '("Seed",I0.7)'

        do i = 1, self%nbody
            if ((self%status(i) == ACTIVE) .and. (self%id(i) < 0)) then
                maxid = maxid + 1
                self%id(i) = maxid
                write(newname, SEEDFMT) self%id(i)
                call self%info(i)%set_value(name=newname)
            end if
        end do
        self%maxid = maxid

        return
    end subroutine ringmoons_util_assign_ids_seed

    module subroutine ringmoons_util_compact_seed(self, ring)
        !! Removes inactive seeds by packing all active seeds into 1:nbody, preserving their order. Every per-seed property is
        !! moved together so that each slot stays self-consistent. The unused tail (nbody+1:size) is marked INACTIVE and its
        !! numerical properties zeroed. The tail's ringbin and info are left untouched; callers set ringbin as needed.
        implicit none
        ! Arguments
        class(ringmoons_seed), intent(inout) :: self
            !! Ringmoons seed object
        class(ringmoons_ring), intent(in)    :: ring
            !! Ringmoons ring object, used to reassign the ring bins of the active seeds
        ! Internals
        logical, dimension(:), allocatable :: lactive
        integer(I4B)                       :: n, Nactive

        if (.not. allocated(self%status)) return
        n = size(self%status)
        allocate(lactive(n))
        lactive(:) = self%status(:) == ACTIVE
        Nactive = count(lactive(:))

        self%id(1:Nactive)      = pack(self%id(:),      lactive(:))
        self%info(1:Nactive)    = pack(self%info(:),    lactive(:))
        self%a(1:Nactive)       = pack(self%a(:),       lactive(:))
        self%mass(1:Nactive)    = pack(self%mass(:),    lactive(:))
        self%Gmass(1:Nactive)   = pack(self%Gmass(:),   lactive(:))
        self%mu(1:Nactive)      = pack(self%mu(:),      lactive(:))
        self%rhill(1:Nactive)   = pack(self%rhill(:),   lactive(:))
        self%radius(1:Nactive)  = pack(self%radius(:),  lactive(:))
        self%density(1:Nactive) = pack(self%density(:), lactive(:))
        self%Torque(1:Nactive)  = pack(self%Torque(:),  lactive(:))
        self%Ttide(1:Nactive)   = pack(self%Ttide(:),   lactive(:))
        self%status(1:Nactive)  = ACTIVE

        if (n > Nactive) then
            self%status(Nactive+1:n)  = INACTIVE
            self%id(Nactive+1:n)      = 0
            self%a(Nactive+1:n)       = 0.0_DP
            self%mass(Nactive+1:n)    = 0.0_DP
            self%Gmass(Nactive+1:n)   = 0.0_DP
            self%mu(Nactive+1:n)      = 0.0_DP
            self%rhill(Nactive+1:n)   = 0.0_DP
            self%radius(Nactive+1:n)  = 0.0_DP
            self%density(Nactive+1:n) = 0.0_DP
            self%Torque(Nactive+1:n)  = 0.0_DP
            self%Ttide(Nactive+1:n)   = 0.0_DP
        end if

        self%nbody = Nactive
        if (Nactive > 0) self%ringbin(1:Nactive) = ring%find_bin(self%a(1:Nactive))

        return
    end subroutine ringmoons_util_compact_seed

    module subroutine ringmoons_util_append_seed(self, source, lsource_mask)
        !! author: Kaustub P. Anand
        !!
        !! Appends the seeds of source selected by lsource_mask to the end of this seed object. Only this object's seeds in
        !! 1:nbody are kept, so any inactive tail left by compact is dropped, and the arrays end up sized to the new nbody.
        implicit none
        ! Arguments
        class(ringmoons_seed), intent(inout) :: self
            !! Ringmoons seed object to append to
        class(ringmoons_seed), intent(in)    :: source
            !! Ringmoons seed object to append from
        logical, dimension(:), intent(in)    :: lsource_mask
            !! Which of the source's seeds (1:source%nbody) to append
        ! Internals
        integer(I4B) :: n, ns, nadd

        n = self%nbody
        ns = source%nbody
        if (ns == 0) return
        nadd = count(lsource_mask(1:ns))
        if (nadd == 0) return

        if (n == 0) then ! Start from empty arrays so that the concatenations below work
            call self%dealloc()
            allocate(self%id(0), self%info(0), self%status(0), self%a(0), self%mass(0), self%Gmass(0), self%mu(0), &
                     self%rhill(0), self%radius(0), self%density(0), self%ringbin(0), self%Torque(0), self%Ttide(0))
        end if

        self%id      = [self%id(1:n),      pack(source%id(1:ns),      lsource_mask(1:ns))]
        self%info    = [self%info(1:n),    pack(source%info(1:ns),    lsource_mask(1:ns))]
        self%status  = [self%status(1:n),  pack(source%status(1:ns),  lsource_mask(1:ns))]
        self%a       = [self%a(1:n),       pack(source%a(1:ns),       lsource_mask(1:ns))]
        self%mass    = [self%mass(1:n),    pack(source%mass(1:ns),    lsource_mask(1:ns))]
        self%Gmass   = [self%Gmass(1:n),   pack(source%Gmass(1:ns),   lsource_mask(1:ns))]
        self%mu      = [self%mu(1:n),      pack(source%mu(1:ns),      lsource_mask(1:ns))]
        self%rhill   = [self%rhill(1:n),   pack(source%rhill(1:ns),   lsource_mask(1:ns))]
        self%radius  = [self%radius(1:n),  pack(source%radius(1:ns),  lsource_mask(1:ns))]
        self%density = [self%density(1:n), pack(source%density(1:ns), lsource_mask(1:ns))]
        self%ringbin = [self%ringbin(1:n), pack(source%ringbin(1:ns), lsource_mask(1:ns))]
        self%Torque  = [self%Torque(1:n),  pack(source%Torque(1:ns),  lsource_mask(1:ns))]
        self%Ttide   = [self%Ttide(1:n),   pack(source%Ttide(1:ns),   lsource_mask(1:ns))]
        self%nbody = n + nadd

        return
    end subroutine ringmoons_util_append_seed

    module subroutine ringmoons_util_spawn_seed(self, cb, ring, ring_bin, param)
        implicit none
        ! Arguments
        class(ringmoons_seed),          intent(inout) :: self
        class(ringmoons_ring),          intent(inout) :: ring
        class(ringmoons_cb),            intent(in)    :: cb
        integer(I4B),                   intent(in)    :: ring_bin
        class(swiftest_parameters),     intent(in)    :: param
        ! Internals
        integer(I4B)        :: i,j,seed_bin,nfz
        type(ringmoons_seed)  :: new_seed
        character(*), parameter :: SEEDFMT = '("Seed",I0.7)'
        character(NAMELEN) :: newname
        real(DP) :: Lr0,Lr1,Ls,ker0,ker1,per0,per1,kes,pes,bes

        associate(seed => self, maxid => self%maxid)
            seed_bin = seed%nbody + 1 
            call new_seed%setup(seed_bin, param)
            if (seed%nbody > 0) then
                ! Copy over the old seed properties to the new
                new_seed%status(1:seed%nbody) = seed%status(1:seed%nbody)
                new_seed%id(1:seed%nbody) = seed%id(1:seed%nbody)
                new_seed%info(1:seed%nbody) = seed%info(1:seed%nbody)
                new_seed%a(1:seed%nbody) = seed%a(1:seed%nbody)
                new_seed%mu(1:seed%nbody) = seed%mu(1:seed%nbody)
                new_seed%mass(1:seed%nbody) = seed%mass(1:seed%nbody)
                new_seed%Gmass(1:seed%nbody) = seed%Gmass(1:seed%nbody)
                new_seed%density(1:seed%nbody) = seed%density(1:seed%nbody)
                new_seed%radius(1:seed%nbody) = seed%radius(1:seed%nbody)
                new_seed%rhill(1:seed%nbody) = seed%rhill(1:seed%nbody)
                new_seed%ringbin(1:seed%nbody) = seed%ringbin(1:seed%nbody)
                new_seed%Torque(1:seed%nbody) = seed%Torque(1:seed%nbody)
                new_seed%Ttide(1:seed%nbody) = seed%Ttide(1:seed%nbody)
                new_seed%ringbin(1:seed%nbody) = seed%ringbin(1:seed%nbody)
            end if
            call seed%setup(seed_bin, param)
            seed%id = new_seed%id
            seed%status = new_seed%status
            seed%info = new_seed%info
            seed%a = new_seed%a
            seed%mass = new_seed%mass
            seed%Gmass = new_seed%Gmass
            seed%mu = new_seed%mu
            seed%density = new_seed%density
            seed%radius = new_seed%radius
            seed%rhill = new_seed%rhill
            seed%ringbin = new_seed%ringbin
            seed%Torque = new_seed%Torque
            seed%Ttide = new_seed%Ttide
            seed%ringbin = new_seed%ringbin

            i = seed_bin 
            j = ring_bin
            seed%ringbin(i) = ring_bin
            seed%id(i) = -1 ! Temporary id. A permanent one is assigned by seed%assign_ids when the next output snapshot is taken
            seed%status(i) = ACTIVE
            seed%mass(i) = min(ring%mass(j),ring%m_p(j))
            seed%Gmass(i) = param%GU * seed%mass(i)
            seed%mu(i) = cb%Gmass + seed%Gmass(i)
            seed%a(i) = (ring%Iz(j) * ring%nkep(j))**2 / seed%mu(i)
            seed%density(i) = ring%rho_p(j)
            seed%radius(i) = (3 * seed%mass(i) / (4 * PI * seed%density(i)))**(1._DP / 3._DP)
            seed%rhill(i) = seed%a(i) * (seed%mass(i) / cb%mass / 3)**THIRD 
            write(newname, SEEDFMT) seed%id(i)
            call seed%info(i)%set_value(name=newname, particle_type=SEED_TYPE_NAME, status="ACTIVE")

            ! Testing angular momentum conservation and energy loss
            ! Lr0 = ring%mass(j) * ring%Iz(j) * ring%nkep(j)
            ! ker0 = 0.5_DP * ring%mass(j) * ring%Iz(j) * ring%nkep(j)**2
            ! per0 = -cb%Gmass*ring%mass(j) / ring%r(j)

            ! Take away the mass from the ring
            ring%mass(j) = ring%mass(j) - seed%mass(i)
            ring%sigma(j) = ring%mass(j) / ring%deltaA(j)
            ring%Gsigma(j) = param%GU * ring%sigma(j)
            seed%ringbin(i) = ring%find_bin(seed%a(i))

            ! Testing angular momentum conservation and energy loss
            ! ker1 = 0.5_DP * ring%mass(j) * ring%Iz(j) * ring%nkep(j)**2
            ! per1 = -cb%Gmass*ring%mass(j) / ring%r(j)
            ! kes = 0.5*seed%mass(i)*seed%mu(i)/seed%a(i)
            ! pes = -cb%Gmass*seed%mass(i)/seed%a(i)
            ! bes = -3*seed%Gmass(i)*seed%mass(i)/seed%a(i)
            ! Lr1 = ring%mass(j) * ring%Iz(j) * ring%nkep(j)
            ! Ls = seed%mass(i) * sqrt(seed%mu(i) * seed%a(i))

        end associate

        return
    end subroutine ringmoons_util_spawn_seed

    module subroutine ringmoons_util_setup_pl(self, n, param)
        !! Allocate Ringmoons massive body structure. Calls the SyMBA version for all inherited arrays, then allocates the
        !! Ringmoons arrays (ring bin and torques)
        implicit none
        ! Arguments
        class(ringmoons_pl),        intent(inout) :: self
            !! Ringmoons massive body object
        integer(I4B),               intent(in)    :: n
            !! Number of bodies to allocate space for
        class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parameters

        ! Call allocation method for parent class (pass polymorphic self so dealloc dispatches to ringmoons_util_dealloc_pl).
        call symba_util_setup_pl(self, n, param)
        if (n < 0) return

        allocate(self%ringbin(n))
        allocate(self%Torque(n))
        allocate(self%Ttide(n))

        self%ringbin(:) = -1
        self%Torque(:) = 0.0_DP
        self%Ttide(:) = 0.0_DP

        return
    end subroutine ringmoons_util_setup_pl

    module subroutine ringmoons_util_append_pl(self, source, lsource_mask)
        !! Append components from one Ringmoons massive body object to another.
        !! This method will automatically resize the destination body if it is too small
        implicit none
        ! Arguments
        class(ringmoons_pl),   intent(inout) :: self
            !! Ringmoons massive body object
        class(swiftest_body),  intent(in)    :: source
            !! Source object to append
        logical, dimension(:), intent(in)    :: lsource_mask
            !! Logical mask indicating which elements to append to

        select type(source)
        class is (ringmoons_pl)
            call util_append(self%ringbin, source%ringbin, lsource_mask=lsource_mask)
            call util_append(self%Torque,  source%Torque,  lsource_mask=lsource_mask)
            call util_append(self%Ttide,   source%Ttide,   lsource_mask=lsource_mask)
            call symba_util_append_pl(self, source, lsource_mask)
        class default
            write(*,*) "Invalid object passed to the append method. Source must be of class ringmoons_pl or its descendents!"
            call base_util_exit(FAILURE)
        end select

        return
    end subroutine ringmoons_util_append_pl

    module subroutine ringmoons_util_dealloc_pl(self)
        !! Deallocates all allocatable arrays
        implicit none
        ! Arguments
        class(ringmoons_pl), intent(inout) :: self
            !! Ringmoons massive body object

        if (allocated(self%ringbin)) deallocate(self%ringbin)
        if (allocated(self%Torque))  deallocate(self%Torque)
        if (allocated(self%Ttide))   deallocate(self%Ttide)

        call self%symba_pl%dealloc()

        return
    end subroutine ringmoons_util_dealloc_pl

    module subroutine ringmoons_util_fill_pl(self, inserts, lfill_list)
        !! Insert new Ringmoons massive body structure into an old one.
        !! This is the inverse of a spill operation.
        implicit none
        ! Arguments
        class(ringmoons_pl),   intent(inout) :: self
            !! Ringmoons massive body object
        class(swiftest_body),  intent(in)    :: inserts
            !! Inserted object
        logical, dimension(:), intent(in)    :: lfill_list
            !! Logical array of bodies to merge into the keeps

        associate(keeps => self)
            select type(inserts)
            class is (ringmoons_pl)
                call util_fill(keeps%ringbin, inserts%ringbin, lfill_list)
                call util_fill(keeps%Torque,  inserts%Torque,  lfill_list)
                call util_fill(keeps%Ttide,   inserts%Ttide,   lfill_list)
                call symba_util_fill_pl(keeps, inserts, lfill_list)
            class default
                write(*,*) "Invalid object passed to the fill method. Source must be of class ringmoons_pl or its descendents!"
                call base_util_exit(FAILURE)
            end select
        end associate

        return
    end subroutine ringmoons_util_fill_pl

    module subroutine ringmoons_util_resize_pl(self, nnew)
        !! Checks the current size of a Ringmoons massive body object against the requested size and resizes it if it is too
        !! small.
        implicit none
        ! Arguments
        class(ringmoons_pl), intent(inout) :: self
            !! Ringmoons massive body object
        integer(I4B),        intent(in)    :: nnew
            !! New size needed

        call util_resize(self%ringbin, nnew)
        call util_resize(self%Torque,  nnew)
        call util_resize(self%Ttide,   nnew)

        call symba_util_resize_pl(self, nnew)

        return
    end subroutine ringmoons_util_resize_pl

    module subroutine ringmoons_util_sort_rearrange_pl(self, ind)
        !! Rearrange Ringmoons massive body structure in-place from an index list.
        !! This is a helper utility used to make polymorphic sorting work on Swiftest structures.
        implicit none
        ! Arguments
        class(ringmoons_pl),        intent(inout) :: self
            !! Ringmoons massive body object
        integer(I4B), dimension(:), intent(in)    :: ind
            !! Index array used to restructure the body (should contain all 1:n index values in the desired order)

        associate(pl => self, npl => self%nbody)
            call util_sort_rearrange(pl%ringbin, ind, npl)
            call util_sort_rearrange(pl%Torque,  ind, npl)
            call util_sort_rearrange(pl%Ttide,   ind, npl)
            call symba_util_sort_rearrange_pl(pl, ind)
        end associate

        return
    end subroutine ringmoons_util_sort_rearrange_pl

    module subroutine ringmoons_util_spill_pl(self, discards, lspill_list, ldestructive)
        !! Move spilled (discarded) Ringmoons massive body particle structure from active list to discard list
        implicit none
        ! Arguments
        class(ringmoons_pl),   intent(inout) :: self
            !! Ringmoons massive body object
        class(swiftest_body),  intent(inout) :: discards
            !! Discarded object
        logical, dimension(:), intent(in)    :: lspill_list
            !! Logical array of bodies to spill into the discards
        logical,               intent(in)    :: ldestructive
            !! Logical flag indicating whether or not this operation should alter body by removing the discard list

        associate(keeps => self)
            select type(discards)
            class is (ringmoons_pl)
                call util_spill(keeps%ringbin, discards%ringbin, lspill_list, ldestructive)
                call util_spill(keeps%Torque,  discards%Torque,  lspill_list, ldestructive)
                call util_spill(keeps%Ttide,   discards%Ttide,   lspill_list, ldestructive)
                call symba_util_spill_pl(keeps, discards, lspill_list, ldestructive)
            class default
                write(*,*) "Invalid object passed to the spill method. Source must be of class ringmoons_pl or its descendents!"
                call base_util_exit(FAILURE)
            end select
        end associate

        return
    end subroutine ringmoons_util_spill_pl

    module subroutine ringmoons_util_convert_to_symba_pl(self, nbody_system, param, t)
        !! author: Kaustub P. Anand
        !!
        !! Converts seeds into SyMBA massive bodies (ringmoons_pl) once they are massive enough. A seed converts when its
        !! G * mass is at least param%min_GMfrag and its semimajor axis is outside the rigid Roche limit. The new body starts on
        !! an equatorial orbit with a random eccentricity e between 0 and v_esc / v_orb and a random node, argument of
        !! pericenter and mean anomaly, and the seed is removed. Its semimajor axis is the seed's a / (1 - e**2), so the
        !! seed's radius becomes the semi-latus rectum and the body keeps the seed's z angular momentum. The change in the system energy from the new
        !! bodies is added to E_untracked.
        implicit none
        ! Arguments
        class(ringmoons_seed),        intent(inout) :: self
            !! Ringmoons seed object
        class(swiftest_nbody_system), intent(inout) :: nbody_system
            !! Swiftest nbody system object
        class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
        real(DP),                     intent(in)    :: t
            !! Time of the conversion
        ! Internals
        class(swiftest_pl),         allocatable :: plnew
        logical,      dimension(:), allocatable :: lconvert
        integer(I4B), dimension(:), allocatable :: iconvert
        real(DP),     dimension(:), allocatable :: rand_e, rand_capom, rand_omega, rand_m
        integer(I4B)                            :: i, j, nconvert
        real(DP)                                :: E_before, vesc, vorb
        character(*), parameter                 :: SEEDFMT = '("Seed",I0.7)'
        character(NAMELEN)                      :: newname

        ! A non-positive min_GMfrag would convert every seed at once. The parameter reader switches ringmoons-symba to plain
        ! ringmoons in that case, so this check is only a safeguard.
        if (param%min_GMfrag <= 0.0_DP) return

        select type(nbody_system)
        class is (ringmoons_nbody_system)
        associate(seed => self, Ns => self%nbody, pl => nbody_system%pl, cb => nbody_system%cb, ring => nbody_system%ring)
            if (Ns == 0) return

            allocate(lconvert(Ns))
            lconvert(:) = (seed%status(1:Ns) == ACTIVE) .and. (seed%Gmass(1:Ns) >= param%min_GMfrag) &
                          .and. (seed%a(1:Ns) > ring%RRL)
            nconvert = count(lconvert(:))
            if (nconvert == 0) return

            allocate(iconvert(nconvert))
            iconvert(:) = pack([(i, i = 1, Ns)], lconvert(:))

            if (param%lenergy) then
                call nbody_system%get_energy_and_momentum(param)
                E_before = nbody_system%te
            end if

            ! Build the new bodies from the seeds
            allocate(plnew, mold=pl)
            call plnew%setup(nconvert, param)
            allocate(plnew%a(nconvert), plnew%e(nconvert), plnew%inc(nconvert), plnew%capom(nconvert), &
                     plnew%omega(nconvert), plnew%capm(nconvert))
            allocate(rand_e(nconvert), rand_capom(nconvert), rand_omega(nconvert), rand_m(nconvert))
            call random_number(rand_e)
            call random_number(rand_capom)
            call random_number(rand_omega)
            call random_number(rand_m)

            do j = 1, nconvert
                i = iconvert(j)
                ! A seed still has its temporary id if it was spawned after the last output, so give it a permanent one
                if (seed%id(i) < 0) then
                    nbody_system%maxid = nbody_system%maxid + 1
                    seed%id(i) = nbody_system%maxid
                    write(newname, SEEDFMT) seed%id(i)
                    call seed%info(i)%set_value(name=newname)
                end if
                plnew%id(j) = seed%id(i)
                plnew%info(j) = seed%info(i)
                plnew%status(j) = ACTIVE
                plnew%mass(j) = seed%mass(i)
                plnew%Gmass(j) = seed%Gmass(i)
                plnew%radius(j) = seed%radius(i)
                plnew%density(j) = seed%density(i)

                ! Equatorial orbit at the seed's semimajor axis. The eccentricity is random between 0 and the body's surface
                ! escape velocity divided by its orbital velocity; the node, argument of pericenter and mean anomaly are random
                ! between 0 and 360 degrees. The eccentricity range is derived from Salmon & Canup (2019),
                ! https://doi.org/10.3847/1538-4357/ab2b96
                vesc =sqrt(2 * seed%Gmass(i) / seed%radius(i))
                vorb = sqrt((cb%Gmass + seed%Gmass(i)) / seed%a(i))
                plnew%e(j) = anint(rand_e(j) * vesc / vorb * 1.0e6_DP) / 1.0e6_DP ! Rounded to 6 decimal places
                ! The seed's circular radius becomes the semi-latus rectum, so the body keeps the seed's z angular momentum
                plnew%a(j) = seed%a(i) / (1.0_DP - plnew%e(j)**2)
                plnew%inc(j) = 0.0_DP
                plnew%capom(j) = 360.0_DP * rand_capom(j) ! Swiftest orbital element angles are in degrees
                plnew%omega(j) = 360.0_DP * rand_omega(j)
                plnew%capm(j) = 360.0_DP * rand_m(j)
            end do
            seed%maxid = nbody_system%maxid

            ! Positions and velocities from the orbital elements. The elements are kept only if pl stores them, so that the
            ! arrays stay aligned when the bodies are appended.
            call plnew%el2xv(cb)
            if (.not. allocated(pl%a)) deallocate(plnew%a, plnew%e, plnew%inc, plnew%capom, plnew%omega, plnew%capm)
            do j = 1, nconvert
                call plnew%info(j)%set_value(particle_type=PL_TYPE_NAME, status="ACTIVE", origin_type="Seed conversion", &
                                             origin_time=t, origin_rh=plnew%rh(:,j), origin_vh=plnew%vh(:,j))
            end do
            call nbody_system%record_pl(plnew, param)

            plnew%ldiscard(1:nconvert) = .false.
            plnew%lcollision(1:nconvert) = .false.
            if (param%lgr) call plnew%v2pv(param)
            if (param%lrotation) then
                plnew%Ip(:,1:nconvert) = 0.4_DP
                plnew%rot(:,1:nconvert) = 0.0_DP
            end if

            select type(plnew)
            class is (ringmoons_pl)
                plnew%ringbin(1:nconvert) = seed%ringbin(iconvert(:))
            end select

            ! Remove the converted seeds. Their mass is zeroed first, because restructure turns any inactive seed that still
            ! has mass into ring material.
            seed%status(iconvert(:)) = INACTIVE
            seed%mass(iconvert(:)) = 0.0_DP
            seed%Gmass(iconvert(:)) = 0.0_DP
            call seed%compact(ring)

            ! Add the new bodies to the SyMBA system. rearray re-sorts the bodies and rebuilds the pair and encounter lists.
            call pl%append(plnew, lsource_mask=[(.true., j = 1, nconvert)])
            call pl%rearray(nbody_system, param)
            call pl%h2b(cb)
            param%lfirstkick = .true.

            if (param%lenergy) then
                call nbody_system%get_energy_and_momentum(param)
                nbody_system%E_untracked = nbody_system%E_untracked + (nbody_system%te - E_before)
            end if
        end associate
        end select

        return
    end subroutine ringmoons_util_convert_to_symba_pl

    module subroutine ringmoons_util_convert_to_ringmoons_seed(self, nbody_system, param, t)
        !! author: Kaustub P. Anand
        !!
        !! Converts SyMBA massive bodies back into Ringmoons seeds. A body converts when its G * mass is below param%min_GMfrag
        !! or its osculating semimajor axis is inside the rigid Roche limit. The seed is placed at a = h_z**2 / mu, which keeps
        !! the body's z angular momentum, and keeps the body's id, name, mass, radius and density. Unbound and retrograde bodies,
        !! and bodies whose seed orbit would be inside the central body, are left to SyMBA's own discard checks. A seed inside
        !! the rigid Roche limit is turned into ring material by seed%restructure in ringmoons_step_system, right after this
        !! conversion. The change in the system
        !! energy is added to E_untracked. The body's x and y angular momentum and its spin are not carried over (problem 22).
        implicit none
        ! Arguments
        class(ringmoons_pl),          intent(inout) :: self
            !! Ringmoons massive body object
        class(swiftest_nbody_system), intent(inout) :: nbody_system
            !! Swiftest nbody system object
        class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
        real(DP),                     intent(in)    :: t
            !! Time of the conversion
        ! Internals
        type(ringmoons_seed)                    :: seednew
        logical,      dimension(:), allocatable :: lconvert
        integer(I4B), dimension(:), allocatable :: iconvert
        real(DP),     dimension(:), allocatable :: aseed
        real(DP),     dimension(NDIM)           :: vh
        real(DP)                                :: a, e, inc, capom, omega, capm, varpi, lam, f, cape, capf, hz, E_before
        integer(I4B)                            :: i, j, nconvert

        select type(nbody_system)
        class is (ringmoons_nbody_system)
        associate(pl => self, npl => self%nbody, cb => nbody_system%cb, ring => nbody_system%ring, seed => nbody_system%seed)
            if (npl == 0) return

            allocate(lconvert(npl), aseed(npl))
            lconvert(:) = .false.
            aseed(:) = 0.0_DP
            do i = 1, npl
                if (pl%status(i) /= ACTIVE) cycle
                if (param%lgr) then ! vh holds the GR pseudovelocity, so get the true velocity first
                    call swiftest_gr_pseudovel2vel(param, pl%mu(i), pl%rh(:,i), pl%vh(:,i), vh(:))
                else
                    vh(:) = pl%vh(:,i)
                end if
                call swiftest_orbel_xv2el(pl%mu(i), pl%rh(1,i), pl%rh(2,i), pl%rh(3,i), vh(1), vh(2), vh(3), &
                                          a, e, inc, capom, omega, capm, varpi, lam, f, cape, capf)
                if ((pl%Gmass(i) >= param%min_GMfrag) .and. (a >= ring%RRL)) cycle ! Stays a SyMBA body
                if ((e >= 1.0_DP) .or. (a <= 0.0_DP)) cycle ! Unbound bodies are left to SyMBA's discard checks
                hz = pl%rh(1,i) * vh(2) - pl%rh(2,i) * vh(1)
                if (hz <= 0.0_DP) cycle ! Retrograde bodies are left to SyMBA's discard checks
                aseed(i) = hz**2 / pl%mu(i)
                if (aseed(i) <= cb%radius) cycle ! The seed orbit would be inside the central body
                lconvert(i) = .true.
            end do
            nconvert = count(lconvert(:))
            if (nconvert == 0) return

            allocate(iconvert(nconvert))
            iconvert(:) = pack([(i, i = 1, npl)], lconvert(:))

            if (param%lenergy) then
                call nbody_system%get_energy_and_momentum(param)
                E_before = nbody_system%te
            end if

            ! Build the new seeds from the bodies. Each seed keeps the body's id and name, so its history in the output
            ! continues as a seed.
            call seednew%setup(nconvert, param)
            do j = 1, nconvert
                i = iconvert(j)
                if (param%lgr) then
                    call swiftest_gr_pseudovel2vel(param, pl%mu(i), pl%rh(:,i), pl%vh(:,i), vh(:))
                else
                    vh(:) = pl%vh(:,i)
                end if
                seednew%id(j) = pl%id(i)
                seednew%info(j) = pl%info(i)
                call seednew%info(j)%set_value(particle_type=SEED_TYPE_NAME, status="ACTIVE", origin_type="Body conversion", &
                                               origin_time=t, origin_rh=pl%rh(:,i), origin_vh=vh(:))
                call nbody_system%body_registry%upsert(seednew%id(j), seednew%info(j))
                seednew%status(j) = ACTIVE
                seednew%a(j) = aseed(i)
                seednew%mass(j) = pl%mass(i)
                seednew%Gmass(j) = pl%Gmass(i)
                seednew%mu(j) = cb%Gmass + pl%Gmass(i)
                seednew%radius(j) = pl%radius(i)
                seednew%density(j) = pl%density(i)
                seednew%rhill(j) = seednew%a(j) * (seednew%mass(j) / cb%mass / 3)**THIRD
                seednew%ringbin(j) = ring%find_bin(seednew%a(j))
                seednew%Torque(j) = pl%Torque(i)
                seednew%Ttide(j) = pl%Ttide(i)
            end do
            call seed%append(seednew, [(.true., j = 1, nconvert)])

            ! Remove the converted bodies from the SyMBA system. rearray re-sorts the bodies and rebuilds the pair and encounter
            ! lists.
            pl%ldiscard(iconvert(:)) = .true.
            call pl%rearray(nbody_system, param)
            call pl%h2b(cb)
            param%lfirstkick = .true.

            if (param%lenergy) then
                call nbody_system%get_energy_and_momentum(param)
                nbody_system%E_untracked = nbody_system%E_untracked + (nbody_system%te - E_before)
            end if
        end associate
        end select

        return
    end subroutine ringmoons_util_convert_to_ringmoons_seed

    module subroutine ringmoons_util_velocity_dispersion_ring(self,cb,param)
        implicit none
        class(ringmoons_ring), intent(inout) :: self
        class(ringmoons_cb),   intent(in)    :: cb
        class(swiftest_parameters), intent(in) :: param
        ! Internals
        integer(I4B)                         :: i
        real(DP),dimension(0:self%nbins+1)   :: kappa_rhstar,eta_rhstar

        associate(ring => self)
            where(ring%mass(:) > N_DISK_FACTOR * ring%m_p(:))
                ring%r_hstar(:) = ring%r(:) * (2 * ring%m_p(:) /(3._DP * cb%mass))**(1._DP/3._DP) / (2 * ring%r_p(:)) 
                ! See Salmon et al. 2010 for this
                kappa_rhstar(:) = ringmoons_transition_function(ring%r_hstar(:))
                eta_rhstar(:) = 1._DP - kappa_rhstar(:)
                ring%vrel_p(:) = kappa_rhstar(:) * sqrt(param%GU * ring%m_p(:) / ring%r_p(:)) + eta_rhstar(:) * &
                                                    (2 * ring%r_p(:) * ring%nkep(:))
            end where
        end associate

        return
    end subroutine ringmoons_util_velocity_dispersion_ring

    elemental pure function ringmoons_viscosity(Gsigma, m_p, v2_p, r_p, r_hstar, Q, tau, w) result(nu)
        ! Arguments
        real(DP),intent(in) :: Gsigma, m_p, v2_p, r_p, r_hstar, Q, tau, w
        real(DP) :: nu
        ! Internals
        real(DP)       :: kappa_Q,eta_Q,y
        real(DP)       :: nu_trans_stable,nu_grav_stable,nu_trans_unstable,nu_grav_unstable
        real(DP)       :: nu_trans,nu_grav,nu_coll

        nu_trans_unstable = 13 * r_hstar**5 * Gsigma**2 / w**3
        nu_trans_stable = (v2_p / (2 * w)) * (0.46_DP * tau / (1._DP + tau**2))

        nu_grav_stable = 0.0_DP
        nu_grav_unstable = nu_trans_unstable

        y = 0.25_DP * Q 
        kappa_Q = ringmoons_transition_function(y)
        eta_Q = 1._DP - kappa_Q

        nu_trans = kappa_Q * nu_trans_stable + eta_Q * nu_trans_unstable
        nu_grav  = kappa_Q * nu_grav_stable  + eta_Q * nu_grav_unstable
        nu_coll = r_p**2 * w * tau

        nu = nu_trans + nu_grav + nu_coll
        return
    end function ringmoons_viscosity


    elemental pure module function ringmoons_transition_function(yin) result(kappa)
        implicit none
        ! Arguments
        real(DP),intent(in) ::yin
        real(DP) :: kappa
        ! Internals
        real(DP) :: y
        y = min(max(yin,epsilon(1._DP)),1.0_DP-epsilon(1._DP))
        kappa =  0.5_DP * (1._DP + tanh((2 * y - 1._DP) / (y * (1._DP - y)))) 
        return

    end function ringmoons_transition_function

    subroutine ringmoons_util_check_outer_edge(ring)
        !! author: David A. Minton
        !!
        !! Stops a new run whose ring does not reach well beyond the fluid Roche limit. Seeds form outside that limit, and 
        !! they must take up spreading material before it reaches the outer edge, where it can only be turned into a seed 
        !! on the spot (see ringmoons_step_outer_edge_to_seed). The outer edge must lie at least OUTER_EDGE_MARGIN times the
        !! fluid Roche limit out, with at least MIN_BINS_OUTSIDE_FRL bins between them.
        implicit none
        ! Arguments
        class(ringmoons_ring), intent(in) :: ring
            !! Ringmoons ring object
        ! Internals
        real(DP),     parameter :: OUTER_EDGE_MARGIN = 1.1_DP
        integer(I4B), parameter :: MIN_BINS_OUTSIDE_FRL = 2
        character(len=STRMAX)   :: errmsg

        if ((ring%r_outer >= OUTER_EDGE_MARGIN * ring%FRL) .and. (ring%nbins - ring%iFRL >= MIN_BINS_OUTSIDE_FRL)) return

        write(errmsg, '(A,ES12.5,A,ES12.5,A,I0,A)') "The ring's outer edge (r_outer = ", ring%r_outer, &
            ") is too close to the fluid Roche limit (", ring%FRL, "), with ", max(ring%nbins - ring%iFRL, 0), &
            " bins beyond it."
        write(*,'(1X,A)') trim(errmsg)
        write(*,'(A,F4.2,A,I0,A)') " The outer edge must be at least ", OUTER_EDGE_MARGIN, &
            " times the fluid Roche limit, with at least ", MIN_BINS_OUTSIDE_FRL, " bins between them, so that seeds form" &
            // " before the ring spreads to its edge."
        call base_util_exit(FAILURE)
    end subroutine ringmoons_util_check_outer_edge

end submodule s_ringmoons_util