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

   module function ringmoons_addon_of(nbody_system) result(addon)
      !! author: David A. Minton
      !!
      !! A pointer to the system's Ringmoons add-on, or null if it has none. The pointer stays associated as long as the
      !! system does, so the actual argument must have the target attribute.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(in) :: nbody_system
         !! Swiftest nbody system object
      class(ringmoons_addon), pointer                  :: addon
         !! The system's Ringmoons add-on, or null if it has none
      ! Internals
      integer(I4B) :: i

      addon => null()
      if (.not. allocated(nbody_system%addons)) return
      do i = 1, size(nbody_system%addons)
         select type(item => nbody_system%addons(i)%item)
         class is (ringmoons_addon)
            addon => item
            return
         end select
      end do

      return
   end function ringmoons_addon_of


   module subroutine ringmoons_util_accrete_cb(self, ring, seed, param, dt)
      !! author: David A. Minton
      !!
      !! Moves the ring material that is inside the central body onto it, along with its angular momentum, and updates the
      !! central body, the ring geometry and the seed orbits for the change in the central body's mass.
      use, intrinsic :: ieee_exceptions
      implicit none
      ! Arguments
      class(swiftest_cb),         intent(inout) :: self
         !! Swiftest central body object
      class(ringmoons_ring),      intent(inout) :: ring
         !! Ringmoons ring object
      class(ringmoons_seed),      intent(inout) :: seed
         !! Ringmoons seed object
      class(swiftest_parameters), intent(in)    :: param
         !! Current run configuration parameters
      real(DP),                   intent(in)    :: dt
         !! Current time step size
      ! Internals
      real(DP)                            :: Lring, dGMtot, rfac
      real(DP), dimension(seed%nbody)     :: afac
      real(DP), dimension(0:ring%nbins+1) :: mtmp, Lring_orig, Lring_now, dL
      logical, dimension(size(IEEE_ALL))  :: fpe_halting_modes

      ! Guard against underflow errors when rings surface mass density gets too small
      call ieee_get_halting_mode(IEEE_ALL, fpe_halting_modes)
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
         cb%Gmass = cb%dGM  + cb%GM0
         cb%mass = cb%Gmass / param%GU
         cb%radius = (3*cb%mass/(4*PI*cb%density))**THIRD
         cb%dR = cb%radius - cb%R0
         call swiftest_obl_add_cb_spin(cb, [0.0_DP, 0.0_DP, Lring])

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
         call ring%reset(seed, cb, param)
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
      !! Deallocates all allocatable arrays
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
      if (allocated(self%Torque_body)) deallocate(self%Torque_body)
      if (allocated(self%torque_frac)) deallocate(self%torque_frac)
      if (allocated(self%r_p))     deallocate(self%r_p)
      if (allocated(self%m_p))     deallocate(self%m_p)
      if (allocated(self%rho_p))   deallocate(self%rho_p)
      if (allocated(self%vrel_p))  deallocate(self%vrel_p)
      if (allocated(self%light_r)) deallocate(self%light_r, self%light_lum, self%light_radius)
      self%nlight = 0

      return
   end subroutine ringmoons_util_dealloc_ring

   module subroutine ringmoons_util_dealloc_seed(self)
      !! author: David A. Minton
      !!
      !! Deallocates all allocatable arrays
      implicit none
      ! Arguments
      class(ringmoons_seed),  intent(inout) :: self
         !! Ringmoons seed object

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

      return
   end subroutine ringmoons_util_dealloc_seed

   module subroutine ringmoons_addon_dealloc(self)
      !! author: David A. Minton
      !!
      !! Deallocates the ring and seeds
      implicit none
      ! Arguments
      class(ringmoons_addon), intent(inout) :: self
         !! Ringmoons add-on
      if (allocated(self%ring)) deallocate(self%ring)
      if (allocated(self%seed)) deallocate(self%seed)

      return
   end subroutine ringmoons_addon_dealloc

   pure elemental module function ringmoons_util_find_bin(self, r) result(bin)
      !! author: David A. Minton
      !!
      !! Returns the bin containing radius r from the input ring.
      implicit none
      ! Arguments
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

   module function ringmoons_util_get_dt_ring(self, dtin) result(dtout)
      !! author: David A. Minton
      !!
      !! Longest ring step, not longer than dtin, for an accurate viscous evolution. The implicit ring step
      !! (ringmoons_step_ring) is stable for any step, so this is a limit on accuracy, not stability: it keeps fac * nu, the
      !! viscous change of a bin per step relative to its neighbours, below RING_DT_FAC.
      !!
      !! Adapted from Andrew Hesselbrock's  RING-MOONS Python scripts
      implicit none
      ! Arguments
      class(ringmoons_ring), intent(in)  :: self
         !! Ringmoons ring object
      real(DP), intent(in)               :: dtin
         !! Input time step size, which serves as a maximum for dtout
      real(DP)                           :: dtout
         !! Output time step size, where dtout <= dtin
      ! Internals
      real(DP)                           :: nu_max

      associate(ring => self)
         dtout = dtin
         nu_max = max(maxval(ring%nu(:) / ring%X2(:)), 0.0_DP)
         if (nu_max > 0.0_DP) dtout = min(dtin, RING_DT_FAC * (ring%deltaX)**2 / (12 * nu_max))
      end associate

      return
   end function ringmoons_util_get_dt_ring

   module subroutine ringmoons_util_update_ring(self, cb, param)
      !! author: David A. Minton
      !!
      !! Updates the ring velocity dispersion, Toomre parameter, and viscosity values
      implicit none
      ! Arguments
      class(ringmoons_ring),      intent(inout) :: self
         !! Ringmoons ring object
      class(swiftest_cb),         intent(in)    :: cb
         !! Swiftest central body object
      class(swiftest_parameters), intent(in)    :: param
         !! Current run configuration parameters

      associate(ring => self)
         call ring%set_velocity_dispersion(cb, param)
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

   module subroutine ringmoons_util_reset_ring(self, seed, cb, param)
      !! author: David A. Minton
      !!
      !! Resets ring torques and recomputes all dimensional quantities, such as ring extent and limits based on the current
      !! surface mass density and central body properties.
      use, intrinsic :: ieee_exceptions
      implicit none
      ! Arguments
      class(ringmoons_ring),      intent(inout) :: self
         !! Ringmoons ring object
      class(ringmoons_seed),      intent(inout) :: seed
         !! Ringmoons seed object
      class(swiftest_cb),         intent(in)    :: cb
         !! Swiftest central body object
      class(swiftest_parameters), intent(in)    :: param
         !! Current run configuration parameters
      ! Internals
      integer(I4B)                        :: i, iFRL, iRRL
      real(DP)                            :: Xlo, rho_p
      logical, dimension(size(IEEE_ALL))      :: fpe_halting_modes

      ! Guard against underflow errors when rings surface mass density gets too small
      call ieee_get_halting_mode(IEEE_ALL, fpe_halting_modes)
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

         do i = 0, ring%nbins + 1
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
      ! Arguments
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
      allocate(self%Torque_body(0:n+1))
      allocate(self%torque_frac(0:n+1))
      allocate(self%r_p(0:n+1))
      allocate(self%m_p(0:n+1))
      allocate(self%rho_p(0:n+1))
      allocate(self%vrel_p(0:n+1))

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
      self%Torque_body(:) = 0.0_DP
      self%torque_frac(:) = 1.0_DP
      self%r_p(:) = 0.0_DP
      self%m_p(:) = 0.0_DP
      self%rho_p(:) = 0.0_DP
      self%vrel_p(:) = 0.0_DP

      return
   end subroutine ringmoons_util_setup_ring

   module subroutine ringmoons_util_setup_seed(self, n, param)
      !! author: David A. Minton
      !!
      !! Constructor for the ringmoons_seed class.
      !! Allocates space for all seeds and initializes all components with a value.
      implicit none
      ! Arguments
      class(ringmoons_seed),      intent(inout) :: self
         !! Ringmoons seed object
      integer(I4B),               intent(in)    :: n
         !! Number of seeds to allocate space for
      class(swiftest_parameters), intent(in)    :: param
         !! Current run configuration parameters
      ! Internals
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

      return
   end subroutine ringmoons_util_setup_seed

   module subroutine ringmoons_addon_initialize(self, nbody_system, system_history, param)
      !! author: David A. Minton
      !!
      !! Reads the ring and seeds at the system's time from the Arrow input and sets up the ring from them and the central
      !! body (a new run then starts the ring output: ringmoons_io_initialize_output). Registers the "ringmoons" ledger entry, and with
      !! RINGMOONS_CONVERSIONS the "ringmoons_conversions" entry, when energy is tracked.
      implicit none
      ! Arguments
      class(ringmoons_addon),               target, intent(inout) :: self
         !! Ringmoons add-on
      class(swiftest_nbody_system),         target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_storage), allocatable,         intent(inout) :: system_history
         !! Stores the system history between output dumps
      class(swiftest_parameters),                   intent(inout) :: param
         !! Current run configuration parameters

      if (.not. allocated(self%ring)) allocate(ringmoons_ring :: self%ring)
      if (.not. allocated(self%seed)) allocate(ringmoons_seed :: self%seed)
      associate(ring => self%ring, seed => self%seed, cb => nbody_system%cb)
         if (.not. swiftest_arrow_is_arrow_type(param%in_type)) then
            write(*,*) trim(adjustl(param%in_type)), " is not supported for RINGMOONS (use ARROW)"
            call base_util_exit(FAILURE, param%display_unit)
         end if
         call ringmoons_io_read_ring_and_seed(ring, seed, nbody_system%t, param%nc_in, param, nbody_system%body_registry)
         call check_configuration()
         call ring%reset(seed, cb, param)
         if (param%lrestart) call ring%update(cb, param)
         if (.not. param%lrestart) call ringmoons_util_check_outer_edge(ring)
      end associate

      ! Ledger entries for the energy Ringmoons changes. They are registered here, before a restart reads the ledger back
      ! and before the first output.
      if (param%lenergy) then
         self%ledger_id = nbody_system%register_ledger("ringmoons")
         if (param%lringmoons_conversions) then
            self%ledger_id_conversions = nbody_system%register_ledger("ringmoons_conversions")
         end if
      end if

      return

   contains

      subroutine check_configuration()
         !! The ring read in must be the one the configuration describes: the number of bins and the particles always,
         !! and the edges of the grid at the start of a new run (they follow the central body after that). A setting that
         !! is not given is not checked. The thermal properties of the particles are taken from the configuration.
         real(DP), parameter :: RTOL = 1e-6_DP
         real(DP) :: rho

         associate(ring => self%ring)
            if ((param%ringmoons_nbins > 0) .and. (ring%nbins /= param%ringmoons_nbins)) &
               call mismatch("RINGMOONS_NBINS", real(param%ringmoons_nbins, DP), real(ring%nbins, DP))
            if (param%ringmoons_particle_radius > 0.0_DP) then
               if (any(abs(ring%r_p(1:ring%nbins) - param%ringmoons_particle_radius) &
                       > RTOL * param%ringmoons_particle_radius)) &
                  call mismatch("RINGMOONS_PARTICLE_RADIUS", param%ringmoons_particle_radius, ring%r_p(1))
            end if
            if ((param%ringmoons_particle_density > 0.0_DP) .and. (ring%nbins > 0)) then
               rho = ring%m_p(1) / (4.0_DP / 3.0_DP * PI * ring%r_p(1)**3)
               if (abs(rho - param%ringmoons_particle_density) > RTOL * param%ringmoons_particle_density) &
                  call mismatch("RINGMOONS_PARTICLE_DENSITY", param%ringmoons_particle_density, rho)
            end if
            if (.not. param%lrestart) then
               if ((param%ringmoons_r_inner > 0.0_DP) .and. &
                   (abs(ring%r_inner - param%ringmoons_r_inner) > RTOL * param%ringmoons_r_inner)) &
                  call mismatch("RINGMOONS_R_INNER", param%ringmoons_r_inner, ring%r_inner)
               if ((param%ringmoons_r_outer > 0.0_DP) .and. &
                   (abs(ring%r_outer - param%ringmoons_r_outer) > RTOL * param%ringmoons_r_outer)) &
                  call mismatch("RINGMOONS_R_OUTER", param%ringmoons_r_outer, ring%r_outer)
            end if
            ! The thermal properties of the particles are settings, not state: the configured values replace the ring's
            if (param%ringmoons_albedo >= 0.0_DP) ring%albedo = param%ringmoons_albedo
            if (param%ringmoons_emissivity >= 0.0_DP) ring%emissivity = param%ringmoons_emissivity
            if (param%ringmoons_rot_k >= 0.0_DP) ring%rot_k = param%ringmoons_rot_k
            if (param%ringmoons_gamma >= 0.0_DP) ring%gamma = param%ringmoons_gamma
         end associate
         return
      end subroutine check_configuration

      subroutine mismatch(key, configured, found)
         !! Stops the run: the ring of the initial conditions does not match the configuration
         character(len=*), intent(in) :: key
            !! The parameter
         real(DP),         intent(in) :: configured, found
            !! Its value, and the ring's

         character(len=32) :: c_str, f_str

         write(c_str, '(g0)') configured
         write(f_str, '(g0)') found
         if (key == "RINGMOONS_NBINS") then
            write(c_str, '(i0)') nint(configured)
            write(f_str, '(i0)') nint(found)
         end if
         write(*,'(a)') "The ring in the initial conditions does not match " // key // ": " // trim(c_str) // &
                        " is configured, but the ring has " // trim(f_str) // &
                        ". Build the ring again (add_ring) after changing the Ringmoons settings."
         call base_util_exit(FAILURE, param%display_unit)
      end subroutine mismatch

   end subroutine ringmoons_addon_initialize


   module subroutine ringmoons_addon_body_counts(self, nbody_system, labels, counts)
      !! author: David A. Minton
      !!
      !! Counts the seeds, for the run's status line.
      implicit none
      ! Arguments
      class(ringmoons_addon),                            intent(in)  :: self
         !! Ringmoons add-on
      class(swiftest_nbody_system),                      intent(in)  :: nbody_system
         !! Swiftest nbody system object
      character(len=NAMELEN), dimension(:), allocatable, intent(out) :: labels
         !! "seeds"
      integer(I8B),           dimension(:), allocatable, intent(out) :: counts
         !! Number of seeds

      allocate(labels(1), counts(1))
      labels(1) = "seeds"
      counts(1) = 0_I8B
      if (allocated(self%seed)) counts(1) = int(self%seed%nbody, kind=I8B)

      return
   end subroutine ringmoons_addon_body_counts


   module subroutine ringmoons_addon_add_conservation(self, nbody_system, param)
      !! author: David A. Minton
      !!
      !! Adds the energy, angular momentum and mass of the ring and seeds to those of the system. The ring material and
      !! seeds are on circular, equatorial orbits, so they add only to the z angular momentum.
      implicit none
      ! Arguments
      class(ringmoons_addon),               intent(in)    :: self
         !! Ringmoons add-on
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object, whose energy, angular momentum and mass are added to
      class(swiftest_parameters),           intent(in)    :: param
         !! Current run configuration parameters
      ! Internals
      real(DP) :: Lzring, kering, pering, Lzseed, keseed, peseed, beseed

      if (.not. (allocated(self%ring) .and. allocated(self%seed))) return
      associate(ring => self%ring, seed => self%seed, cb => nbody_system%cb, Ns => self%seed%nbody)
         Lzring = sum(ring%mass(:) * ring%Iz(:) * ring%nkep(:))
         kering = 0.5_DP * sum(ring%mass(:) * ring%Iz(:) * ring%nkep(:)**2)
         pering = -sum(cb%Gmass * ring%mass(:) / ring%r(:))
         nbody_system%GMtot = nbody_system%GMtot + sum(param%GU * ring%mass(:))
         nbody_system%GMbodies = nbody_system%GMbodies + sum(param%GU * ring%mass(:))
         if (Ns > 0) then
            Lzseed = sum(seed%mass(1:Ns) * sqrt(seed%mu(1:Ns) * seed%a(1:Ns)))
            keseed = 0.5_DP * sum(seed%mass(1:Ns) * seed%mu(1:Ns) / seed%a(1:Ns))
            peseed = -sum(cb%Gmass * seed%mass(1:Ns) / seed%a(1:Ns))
            beseed = sum(-3*seed%Gmass(1:Ns)*seed%mass(1:Ns)/(5*seed%radius(1:Ns)))
            nbody_system%GMtot = nbody_system%GMtot + sum(seed%Gmass(1:Ns))
            nbody_system%GMbodies = nbody_system%GMbodies + sum(seed%Gmass(1:Ns))
         else
            Lzseed = 0.0_DP
            keseed = 0.0_DP
            peseed = 0.0_DP
            beseed = 0.0_DP
         end if
         nbody_system%L_orbit(3) = Lzseed + Lzring + nbody_system%L_orbit(3)
         nbody_system%ke_orbit = keseed + kering + nbody_system%ke_orbit
         nbody_system%pe = peseed + pering + nbody_system%pe
         nbody_system%be = beseed + nbody_system%be
      end associate

      return
   end subroutine ringmoons_addon_add_conservation


   module subroutine ringmoons_addon_prepare_snapshot(self, nbody_system, param)
      !! author: David A. Minton
      !!
      !! Gives permanent ids to any seeds spawned since the last snapshot, on the live system so that the ids persist, and
      !! records the active seeds in the body registry
      implicit none
      ! Arguments
      class(ringmoons_addon),       target, intent(inout) :: self
         !! Ringmoons add-on
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),           intent(inout) :: param
         !! Current run configuration parameters
      ! Internals
      integer(I4B) :: iseed

      if (.not. allocated(self%seed)) return
      associate(seed => self%seed)
         call seed%assign_ids(nbody_system%maxid)
         do iseed = 1, seed%nbody
            if (seed%status(iseed) == ACTIVE) call nbody_system%body_registry%upsert(seed%id(iseed), seed%info(iseed))
         end do
      end associate

      return
   end subroutine ringmoons_addon_prepare_snapshot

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
                  self%rhill(0), self%radius(0), self%density(0), self%ringbin(0), self%Torque(0))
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
      self%nbody = n + nadd

      return
   end subroutine ringmoons_util_append_seed

   module subroutine ringmoons_util_spawn_seed(self, cb, ring, ring_bin, param)
      !! author: David A. Minton
      !!
      !! Spawns a new seed from the ring bin ring_bin. The seed takes up to one ring particle mass from the bin, and is
      !! placed on the circular orbit with the angular momentum of that mass. It gets a temporary (negative) id until the
      !! next output snapshot.
      implicit none
      ! Arguments
      class(ringmoons_seed),      intent(inout) :: self
         !! Ringmoons seed object
      class(ringmoons_ring),      intent(inout) :: ring
         !! Ringmoons ring object
      class(swiftest_cb),         intent(in)    :: cb
         !! Swiftest central body object
      integer(I4B),               intent(in)    :: ring_bin
         !! Ring bin to spawn the seed from
      class(swiftest_parameters), intent(in)    :: param
         !! Current run configuration parameters
      ! Internals
      integer(I4B)            :: i, j, seed_bin
      type(ringmoons_seed)    :: new_seed
      character(*), parameter :: SEEDFMT = '("Seed",I0.7)'
      character(NAMELEN)      :: newname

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

         i = seed_bin
         j = ring_bin
         seed%ringbin(i) = ring_bin
         seed%id(i) = -1 ! Temporary id. A permanent one is assigned by seed%assign_ids when the next output snapshot is taken
         seed%status(i) = ACTIVE
         seed%mass(i) = min(ring%mass(j), ring%m_p(j))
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

   module subroutine ringmoons_util_convert_to_symba_pl(self, nbody_system, param, t)
      !! author: Kaustub P. Anand
      !!
      !! Converts seeds into massive bodies once they are massive enough. A seed converts when its
      !! G * mass is at least param%min_GMfrag and its semimajor axis is outside the rigid Roche limit. The new body starts on
      !! an equatorial orbit with a random eccentricity e between 0 and v_esc / v_orb and a random node, argument of
      !! pericenter and mean anomaly, and the seed is removed. Its semimajor axis is the seed's a / (1 - e**2), so the
      !! seed's radius becomes the semi-latus rectum and the body keeps the seed's z angular momentum. Each new body's
      !! velocity is then adjusted at order m / M so that the system keeps its z angular momentum. The change in the
      !! system energy from the new bodies is booked to the "ringmoons_conversions" ledger entry.
      implicit none
      ! Arguments
      class(ringmoons_addon),       target, intent(inout) :: self
         !! Ringmoons add-on
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),           intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                             intent(in)    :: t
         !! Time of the conversion
      ! Internals
      class(swiftest_pl),         allocatable :: plnew
      logical,      dimension(:), allocatable :: lconvert
      integer(I4B), dimension(:), allocatable :: iconvert
      real(DP),     dimension(:), allocatable :: rand_e, rand_capom, rand_omega, rand_m
      integer(I4B)                            :: i, j, nconvert
      real(DP)                                :: E_before, vesc, vorb, Lz_before
      real(DP),     dimension(NDIM)           :: L_before
      character(*), parameter                 :: SEEDFMT = '("Seed",I0.7)'
      character(NAMELEN)                      :: newname

      ! A non-positive min_GMfrag would convert every seed at once. The parameter reader turns RINGMOONS_CONVERSIONS off in
      ! that case, so this check is only a safeguard.
      if (param%min_GMfrag <= 0.0_DP) return

      associate(seed => self%seed, Ns => self%seed%nbody, pl => nbody_system%pl, cb => nbody_system%cb, ring => self%ring, &
                sys => nbody_system)
         if (Ns == 0) return

         allocate(lconvert(Ns))
         lconvert(:) = (seed%status(1:Ns) == ACTIVE) .and. (seed%Gmass(1:Ns) >= param%min_GMfrag) &
                       .and. (seed%a(1:Ns) > ring%RRL)
         nconvert = count(lconvert(:))
         if (nconvert == 0) return

         allocate(iconvert(nconvert))
         iconvert(:) = pack([(i, i = 1, Ns)], lconvert(:))

         ! The energy and the angular momentum before the conversion, which the conversion keeps
         call sys%get_energy_and_momentum(param)
         E_before = sys%te
         Lz_before = sys%L_total(3)
         L_before(:) = sys%L_total(:)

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
               sys%maxid = sys%maxid + 1
               seed%id(i) = sys%maxid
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
            vesc = sqrt(2 * seed%Gmass(i) / seed%radius(i))
            vorb = sqrt((cb%Gmass + seed%Gmass(i)) / seed%a(i))
            plnew%e(j) = anint(rand_e(j) * vesc / vorb * 1.0e6_DP) / 1.0e6_DP ! Rounded to 6 decimal places
            ! The seed's circular radius becomes the semi-latus rectum, so the body keeps the seed's z angular momentum
            plnew%a(j) = seed%a(i) / (1.0_DP - plnew%e(j)**2)
            plnew%inc(j) = 0.0_DP
            plnew%capom(j) = 360.0_DP * rand_capom(j) ! Swiftest orbital element angles are in degrees
            plnew%omega(j) = 360.0_DP * rand_omega(j)
            plnew%capm(j) = 360.0_DP * rand_m(j)
         end do
         seed%maxid = sys%maxid

         ! Positions and velocities from the orbital elements. The elements are kept only if pl stores them, so that the
         ! arrays stay aligned when the bodies are appended.
         call plnew%el2xv(cb)
         if (.not. allocated(pl%a)) deallocate(plnew%a, plnew%e, plnew%inc, plnew%capom, plnew%omega, plnew%capm)
         do j = 1, nconvert
            call plnew%info(j)%set_value(particle_type=PL_TYPE_NAME, status="ACTIVE", origin_type="Seed conversion", &
                                         origin_time=t, origin_rh=plnew%rh(:, j), origin_vh=plnew%vh(:, j))
         end do
         call sys%record_pl(plnew, param)

         plnew%ldiscard(1:nconvert) = .false.
         plnew%lcollision(1:nconvert) = .false.
         if (param%lgr) call plnew%v2pv(param)
         if (param%lrotation) then
            plnew%Ip(:, 1:nconvert) = 0.4_DP
            plnew%rot(:, 1:nconvert) = 0.0_DP
         end if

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

         ! A seed's angular momentum is m sqrt(mu a), while a body's share of the system's angular momentum is measured
         ! about the barycenter, so the two differ at order m / M. The new bodies take up the difference, in proportion to
         ! their masses.
         call ringmoons_util_restore_lz(nbody_system, param, Lz_before, plnew%id(1:nconvert), plnew%mass(1:nconvert))

         if (param%lenergy) then
            call sys%get_energy_and_momentum(param)
            call sys%book_ledger(self%ledger_id_conversions, dE=sys%te - E_before, &
                                 dL=[sys%L_total(1) - L_before(1), sys%L_total(2) - L_before(2), 0.0_DP])
         end if
      end associate

      return
   end subroutine ringmoons_util_convert_to_symba_pl

   module subroutine ringmoons_util_convert_to_ringmoons_seed(self, nbody_system, param, t)
      !! author: Kaustub P. Anand
      !!
      !! Converts SyMBA massive bodies back into Ringmoons seeds. A body converts when its G * mass is below
      !! self%demote_fraction * param%min_GMfrag or its osculating semimajor axis is inside the rigid Roche limit. The mass
      !! threshold is lower than the one for turning seeds into bodies (param%min_GMfrag), so that a body near min_GMfrag
      !! does not change back and forth. The seed is placed at a = h_z**2 / mu, which keeps the body's z angular momentum,
      !! and keeps the body's id, name, mass, radius and density. Unbound and retrograde bodies, and bodies whose seed orbit
      !! would be inside the central body, are left to SyMBA's own discard checks. A seed inside the rigid Roche limit is
      !! turned into ring material by seed%restructure in ringmoons_addon_after_orbits, right after this conversion. The
      !! change in the system energy is booked to the "ringmoons_conversions" ledger entry. The seeds' semimajor axes are
      !! then adjusted at order m / M to keep the system's z angular momentum. Seeds move in the ring plane and do not spin,
      !! so the x and y angular momentum of the body's orbit and spin, which they cannot hold, is booked to the same
      !! ledger entry (problem 22), as is the energy of its spin.
      !!
      !! A swarm, a body that stands for many smaller bodies such as a LIPAD tracer (see swiftest_addon_swarm_bodies), is
      !! light by design, so the mass threshold does not apply to it: it is handed to Ringmoons only once its osculating
      !! semimajor axis is inside the outer edge of the ring. Where its members are no larger than the ring particles, or
      !! inside the rigid Roche limit, where only aggregates held together by their strength survive, its mass becomes ring
      !! material, spread about its seed orbit by seed%restructure. Otherwise it becomes one seed with its total mass, as if
      !! its members had gathered into one body.
      implicit none
      ! Arguments
      class(ringmoons_addon),       target, intent(inout) :: self
         !! Ringmoons add-on
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),           intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                             intent(in)    :: t
         !! Time of the conversion
      ! Internals
      type(ringmoons_seed)                    :: seednew
      logical,      dimension(:), allocatable :: lconvert
      integer(I4B), dimension(:), allocatable :: iconvert
      real(DP),     dimension(:), allocatable :: aseed
      real(DP),     dimension(NDIM)           :: vh
      real(DP)                                :: a, e, inc, capom, omega, capm, varpi, lam, f, cape, capf, hz, E_before
      real(DP)                                :: Lz_before, dLz, Lz_seed
      real(DP),     dimension(NDIM)           :: L_before
      integer(I4B)                            :: i, j, k, k0, nconvert, ibin
      logical,      dimension(:), allocatable :: lswarm, ltoring
      real(DP),     dimension(:), allocatable :: radius_member

      associate(pl => nbody_system%pl, npl => nbody_system%pl%nbody, cb => nbody_system%cb, ring => self%ring, &
                seed => self%seed, sys => nbody_system)
         if (npl == 0) return

         allocate(lconvert(npl), aseed(npl), ltoring(npl))
         lconvert(:) = .false.
         ltoring(:) = .false.
         aseed(:) = 0.0_DP
         call sys%get_swarm_bodies(lswarm, radius_member)
         do i = 1, npl
            if (pl%status(i) /= ACTIVE) cycle
            if (param%lgr) then ! vh holds the GR pseudovelocity, so get the true velocity first
               call swiftest_gr_pseudovel2vel(param, pl%mu(i), pl%rh(:, i), pl%vh(:, i), vh(:))
            else
               vh(:) = pl%vh(:, i)
            end if
            call swiftest_orbel_xv2el(pl%mu(i), pl%rh(1, i), pl%rh(2, i), pl%rh(3, i), vh(1), vh(2), vh(3), &
                                      a, e, inc, capom, omega, capm, varpi, lam, f, cape, capf)
            if (lswarm(i)) then
               if (a >= ring%r_outer) cycle ! A swarm outside the ring stays a SyMBA body
            else
               if ((pl%Gmass(i) >= self%demote_fraction * param%min_GMfrag) .and. (a >= ring%RRL)) cycle ! Stays a SyMBA body
            end if
            if ((e >= 1.0_DP) .or. (a <= 0.0_DP)) cycle ! Unbound bodies are left to SyMBA's discard checks
            hz = pl%rh(1, i) * vh(2) - pl%rh(2, i) * vh(1)
            if (hz <= 0.0_DP) cycle ! Retrograde bodies are left to SyMBA's discard checks
            aseed(i) = hz**2 / pl%mu(i)
            if (aseed(i) <= cb%radius) cycle ! The seed orbit would be inside the central body
            lconvert(i) = .true.
            ! A swarm whose members are no larger than the ring particles there becomes ring material. One inside the rigid
            ! Roche limit does too, through seed%restructure, whatever the size of its members.
            if (lswarm(i)) then
               ibin = max(1, min(ring%nbins, ring%find_bin(aseed(i))))
               ltoring(i) = (radius_member(i) <= ring%r_p(ibin))
            end if
         end do
         nconvert = count(lconvert(:))
         if (nconvert == 0) return

         allocate(iconvert(nconvert))
         iconvert(:) = pack([(i, i = 1, npl)], lconvert(:))

         ! The angular momentum before the conversion, which the conversion keeps
         call sys%get_energy_and_momentum(param)
         E_before = sys%te
         Lz_before = sys%L_total(3)
         L_before(:) = sys%L_total(:)

         ! Build the new seeds from the bodies. Each seed keeps the body's id and name, so its history in the output
         ! continues as a seed.
         call seednew%setup(nconvert, param)
         do j = 1, nconvert
            i = iconvert(j)
            if (param%lgr) then
               call swiftest_gr_pseudovel2vel(param, pl%mu(i), pl%rh(:, i), pl%vh(:, i), vh(:))
            else
               vh(:) = pl%vh(:, i)
            end if
            seednew%id(j) = pl%id(i)
            seednew%info(j) = pl%info(i)
            call seednew%info(j)%set_value(particle_type=SEED_TYPE_NAME, status="ACTIVE", origin_type="Body conversion", &
                                           origin_time=t, origin_rh=pl%rh(:, i), origin_vh=vh(:))
            call sys%body_registry%upsert(seednew%id(j), seednew%info(j))
            seednew%status(j) = ACTIVE
            seednew%a(j) = aseed(i)
            seednew%mass(j) = pl%mass(i)
            seednew%Gmass(j) = pl%Gmass(i)
            seednew%mu(j) = cb%Gmass + pl%Gmass(i)
            seednew%radius(j) = pl%radius(i)
            seednew%density(j) = pl%density(i)
            if (lswarm(i)) then
               ! A swarm's members gather into one body of the swarm's mass and the members' density
               if (pl%density(i) > 0.0_DP) seednew%radius(j) = (3 * pl%mass(i) / (4 * PI * pl%density(i)))**THIRD
               ! An inactive seed that still has mass is ring material, which seed%restructure spreads into the ring
               if (ltoring(i)) seednew%status(j) = INACTIVE
            end if
            seednew%rhill(j) = seednew%a(j) * (seednew%mass(j) / cb%mass / 3)**THIRD
            seednew%ringbin(j) = ring%find_bin(seednew%a(j))
         end do
         call seed%append(seednew, [(.true., j = 1, nconvert)])

         ! Remove the converted bodies from the SyMBA system. rearray re-sorts the bodies and rebuilds the pair and encounter
         ! lists.
         pl%ldiscard(iconvert(:)) = .true.
         call pl%rearray(nbody_system, param)
         call pl%h2b(cb)
         param%lfirstkick = .true.

         ! A seed's angular momentum is m sqrt(mu a) with the body's specific angular momentum, while the body's share of
         ! the system's angular momentum is measured about the barycenter, so the two differ at order m / M. The new seeds
         ! share out the difference in proportion to their masses, which keeps the system's z angular momentum.
         call sys%get_energy_and_momentum(param)
         dLz = Lz_before - sys%L_total(3)
         k0 = seed%nbody - nconvert
         do j = 1, nconvert
            k = k0 + j
            Lz_seed = seed%mass(k) * sqrt(seed%mu(k) * seed%a(k)) + dLz * seed%mass(k) / sum(seednew%mass(1:nconvert))
            seed%a(k) = (Lz_seed / seed%mass(k))**2 / seed%mu(k)
            seed%rhill(k) = seed%a(k) * (seed%mass(k) / cb%mass / 3)**THIRD
            seed%ringbin(k) = ring%find_bin(seed%a(k))
         end do

         if (param%lenergy) then
            call sys%get_energy_and_momentum(param)
            call sys%book_ledger(self%ledger_id_conversions, dE=sys%te - E_before, &
                                 dL=[sys%L_total(1) - L_before(1), sys%L_total(2) - L_before(2), 0.0_DP])
         end if
      end associate

      return
   end subroutine ringmoons_util_convert_to_ringmoons_seed

   module subroutine ringmoons_util_restore_lz(nbody_system, param, Lz_target, id, weight)
      !! author: David A. Minton
      !!
      !! Sets the system's z angular momentum to Lz_target by changing the velocities of the massive bodies with the given
      !! ids along their transverse directions in the equatorial plane, each taking a share of the change in proportion to
      !! its weight. Ringmoons gives seeds, and bodies in the ring step, the angular momentum m sqrt(mu a), while a body's
      !! share of the system's angular momentum is measured about the barycenter, so the two differ at order m / M; this
      !! takes up the difference. As the barycentric positions sum to zero when weighted by mass, a change dv in one body's
      !! heliocentric velocity changes the system's angular momentum by m r_b x dv, where r_b is the body's barycentric
      !! position, so the change is exact.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),           intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                             intent(in)    :: Lz_target
         !! The system's z angular momentum to restore
      integer(I4B), dimension(:),           intent(in)    :: id
         !! Ids of the bodies that take up the change
      real(DP),     dimension(:),           intent(in)    :: weight
         !! Share of the change each of them takes, in proportion
      ! Internals
      integer(I4B)              :: i, k
      real(DP)                  :: dLz, wsum, rxy, Lz_unit
      real(DP), dimension(NDIM) :: that

      wsum = sum(weight(:))
      if ((size(id) == 0) .or. (wsum <= 0.0_DP)) return
      associate(pl => nbody_system%pl, cb => nbody_system%cb)
         call pl%h2b(cb)
         call nbody_system%get_energy_and_momentum(param)
         dLz = Lz_target - nbody_system%L_total(3)
         do i = 1, pl%nbody
            k = findloc(id(:), pl%id(i), dim=1)
            if (k == 0) cycle
            rxy = sqrt(dot_product(pl%rh(1:2, i), pl%rh(1:2, i)))
            if (rxy <= 0.0_DP) cycle
            that(:) = [-pl%rh(2, i), pl%rh(1, i), 0.0_DP] / rxy
            Lz_unit = pl%mass(i) * (pl%rb(1, i) * that(2) - pl%rb(2, i) * that(1))
            if (Lz_unit <= 0.0_DP) cycle
            pl%vh(:, i) = pl%vh(:, i) + (dLz * weight(k) / wsum / Lz_unit) * that(:)
         end do
         call pl%h2b(cb)
      end associate

      return
   end subroutine ringmoons_util_restore_lz

   module subroutine ringmoons_util_merge_seeds_into_pl(self, nbody_system, param)
      !! author: David A. Minton
      !!
      !! Hands seeds that run into SyMBA massive bodies to the run's collision model. The seeds do not feel the bodies'
      !! gravity, so without this a seed would pass through a body's orbit. A seed meets a body when its semimajor axis is
      !! within feeding_zone_factor mutual Hill radii of the body's, the rule seeds use with each other (see
      !! ringmoons_step_seed). The body's orbit sweeps radii from a (1 - e) to a (1 + e), so a e is added to the zone. A seed
      !! inside more than one zone meets the body whose semimajor axis is closest, relative to the size of its zone. Only
      !! bound, prograde bodies take part, as in the ring step, and not swarms of small bodies (see
      !! swiftest_addon_swarm_bodies), which do not sweep up a seed as one body.
      !!
      !! Each seed that meets a body becomes a massive body in contact with it, on the circular orbit through the point of
      !! contact that is closest to the equatorial plane (prograde, with its velocity parallel to the equator), which is
      !! the seed's own orbit when the point is in the plane. The point of contact is set by an impact parameter drawn
      !! uniformly over the target's cross section, about their relative velocity, so the impact speed comes from the
      !! body's eccentricity and inclination. The pair is then resolved as a collision by the run's collision model, or by
      !! an extension that takes it (LIPAD, for one), as for any other collision between massive bodies. The new bodies
      !! take up the difference between the seeds' angular momentum m sqrt(mu a) and their own, so the system keeps its z
      !! angular momentum, and the energy change of making them is booked to the "ringmoons_conversions" ledger entry; the
      !! collision books its own.
      implicit none
      ! Arguments
      class(ringmoons_addon),       target, intent(inout) :: self
         !! Ringmoons add-on
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),           intent(inout) :: param
         !! Current run configuration parameters
      ! Internals
      logical,      dimension(:), allocatable :: lbody, lswarm
      integer(I4B), dimension(:), allocatable :: itarget, idseed, idtarget
      real(DP),     dimension(:), allocatable :: apl, epl, radius_member, rand_b, rand_phi
      real(DP),     dimension(NDIM)           :: vh, rt, vt, rrel, vrel, vhat, phat, qhat, zhat
      real(DP)                                :: a, e, inc, capom, omega, capm, varpi, lam, f, cape, capf, hz
      real(DP)                                :: impact_b, best, rel, E_before, Lz_before, rsum, sintheta, costheta
      real(DP),     dimension(NDIM)           :: L_before
      integer(I4B)                            :: i, j, k, nimpact, i1, i2
      logical                                 :: lcollision
      class(swiftest_pl),         allocatable :: plnew
      type(collision_list_plpl)               :: impacts
      character(*), parameter                 :: SEEDFMT = '("Seed",I0.7)'
      character(NAMELEN)                      :: newname
      real(DP),                     parameter :: CONTACT = 1.0_DP - 1e-9_DP
         !! Separation of a seed from its target, as a fraction of the sum of their radii, so that the collision check
         !! finds them touching however the last bit rounds

      associate(pl => nbody_system%pl, npl => nbody_system%pl%nbody, cb => nbody_system%cb, ring => self%ring, &
                seed => self%seed, Ns => self%seed%nbody, sys => nbody_system)
         if ((npl == 0) .or. (Ns == 0)) return

         ! The bound, prograde bodies that are not swarms, and their osculating semimajor axes and eccentricities
         call sys%get_swarm_bodies(lswarm, radius_member)
         allocate(lbody(npl), apl(npl), epl(npl))
         lbody(:) = .false.
         apl(:) = 0.0_DP
         epl(:) = 0.0_DP
         do i = 1, npl
            if ((pl%status(i) /= ACTIVE) .or. lswarm(i)) cycle
            if (param%lgr) then ! vh holds the GR pseudovelocity, so get the true velocity first
               call swiftest_gr_pseudovel2vel(param, pl%mu(i), pl%rh(:, i), pl%vh(:, i), vh(:))
            else
               vh(:) = pl%vh(:, i)
            end if
            call swiftest_orbel_xv2el(pl%mu(i), pl%rh(1, i), pl%rh(2, i), pl%rh(3, i), vh(1), vh(2), vh(3), &
                                      a, e, inc, capom, omega, capm, varpi, lam, f, cape, capf)
            if ((e >= 1.0_DP) .or. (a <= 0.0_DP)) cycle
            hz = pl%rh(1, i) * vh(2) - pl%rh(2, i) * vh(1)
            if (hz <= 0.0_DP) cycle
            lbody(i) = .true.
            apl(i) = a
            epl(i) = e
         end do
         if (.not. any(lbody(:))) return

         ! The body each seed meets, if any
         allocate(itarget(Ns))
         itarget(:) = 0
         do k = 1, Ns
            if (seed%status(k) /= ACTIVE) cycle
            best = 1.0_DP
            do i = 1, npl
               if (.not. lbody(i)) cycle
               impact_b = seed%feeding_zone_factor * 0.5_DP * (seed%a(k) + apl(i)) &
                          * ((seed%mass(k) + pl%mass(i)) / (3 * cb%mass))**THIRD + apl(i) * epl(i)
               rel = abs(seed%a(k) - apl(i)) / impact_b
               if (rel < best) then
                  best = rel
                  itarget(k) = i
               end if
            end do
         end do
         if (all(itarget(:) == 0)) return

         nimpact = count(itarget(:) > 0)

         ! The energy and the angular momentum before the seeds become bodies
         call sys%get_energy_and_momentum(param)
         E_before = sys%te
         Lz_before = sys%L_total(3)
         L_before(:) = sys%L_total(:)

         ! Make a massive body of each seed, in contact with the body it meets
         allocate(plnew, mold=pl)
         call plnew%setup(nimpact, param)
         allocate(idseed(nimpact), idtarget(nimpact), rand_b(nimpact), rand_phi(nimpact))
         call random_number(rand_b)
         call random_number(rand_phi)
         zhat(:) = [0.0_DP, 0.0_DP, 1.0_DP]
         j = 0
         do k = 1, Ns
            if (itarget(k) == 0) cycle
            j = j + 1
            i = itarget(k)
            ! A seed still has its temporary id if it was spawned after the last output, so give it a permanent one
            if (seed%id(k) < 0) then
               sys%maxid = sys%maxid + 1
               seed%id(k) = sys%maxid
               write(newname, SEEDFMT) seed%id(k)
               call seed%info(k)%set_value(name=newname)
            end if
            idseed(j) = seed%id(k)
            idtarget(j) = pl%id(i)
            plnew%id(j) = seed%id(k)
            plnew%info(j) = seed%info(k)
            plnew%status(j) = ACTIVE
            plnew%mass(j) = seed%mass(k)
            plnew%Gmass(j) = seed%Gmass(k)
            plnew%radius(j) = seed%radius(k)
            plnew%density(j) = seed%density(k)
            plnew%mu(j) = cb%Gmass + seed%Gmass(k)

            ! The target's position and true velocity
            rt(:) = pl%rh(:, i)
            if (param%lgr) then
               call swiftest_gr_pseudovel2vel(param, pl%mu(i), pl%rh(:, i), pl%vh(:, i), vt(:))
            else
               vt(:) = pl%vh(:, i)
            end if

            ! The point of contact, from an impact parameter b = rsum sqrt(u), which is uniform over the cross section,
            ! about the relative velocity the seed would have at the target's position
            rsum = plnew%radius(j) + pl%radius(i)
            vrel(:) = circular_velocity(plnew%mu(j), rt) - vt(:)
            if (norm2(vrel(:)) > 0.0_DP) then
               vhat(:) = vrel(:) / norm2(vrel(:))
            else
               vhat(:) = -rt(:) / norm2(rt(:))
            end if
            ! Two directions perpendicular to the relative velocity
            phat(:) = zhat(:) .cross. vhat(:)
            if (norm2(phat(:)) <= 1e-8_DP) phat(:) = [1.0_DP, 0.0_DP, 0.0_DP] .cross. vhat(:)
            phat(:) = phat(:) / norm2(phat(:))
            qhat(:) = vhat(:) .cross. phat(:)
            sintheta = sqrt(rand_b(j))
            costheta = sqrt(1.0_DP - sintheta**2)
            rrel(:) = CONTACT * rsum * (-costheta * vhat(:) + sintheta * (cos(TWOPI * rand_phi(j)) * phat(:) &
                                                                        + sin(TWOPI * rand_phi(j)) * qhat(:)))
            plnew%rh(:, j) = rt(:) + rrel(:)
            plnew%vh(:, j) = circular_velocity(plnew%mu(j), plnew%rh(:, j))
         end do
         seed%maxid = sys%maxid

         ! Orbital elements, if the bodies store them, so that the arrays stay aligned when the bodies are appended
         if (allocated(pl%a)) call plnew%xv2el(cb)
         do j = 1, nimpact
            call plnew%info(j)%set_value(particle_type=PL_TYPE_NAME, status="ACTIVE", origin_type="Seed impact", &
                                         origin_time=sys%t, origin_rh=plnew%rh(:, j), origin_vh=plnew%vh(:, j))
         end do
         call sys%record_pl(plnew, param)
         plnew%ldiscard(1:nimpact) = .false.
         if (allocated(plnew%lcollision)) plnew%lcollision(1:nimpact) = .false.
         if (param%lgr) call plnew%v2pv(param)
         if (param%lrotation) then
            plnew%Ip(:, 1:nimpact) = 0.4_DP
            plnew%rot(:, 1:nimpact) = 0.0_DP
         end if

         ! Remove the seeds. Their mass is zeroed first, because restructure turns any inactive seed that still has mass
         ! into ring material.
         do k = 1, Ns
            if (itarget(k) == 0) cycle
            seed%status(k) = INACTIVE
            seed%mass(k) = 0.0_DP
            seed%Gmass(k) = 0.0_DP
         end do
         call seed%compact(ring)
         if (size(seed%status) > seed%nbody) seed%ringbin(seed%nbody+1:size(seed%status)) = 0

         ! Add the new bodies. rearray re-sorts the bodies and rebuilds the pair and encounter lists.
         call pl%append(plnew, lsource_mask=[(.true., j = 1, nimpact)])
         call pl%rearray(nbody_system, param)
         call pl%h2b(cb)
         param%lfirstkick = .true.
         call ringmoons_util_restore_lz(nbody_system, param, Lz_before, idseed(:), plnew%mass(1:nimpact))
         if (param%lenergy) then
            call sys%get_energy_and_momentum(param)
            call sys%book_ledger(self%ledger_id_conversions, dE=sys%te - E_before, &
                                 dL=[sys%L_total(1) - L_before(1), sys%L_total(2) - L_before(2), 0.0_DP])
         end if

         ! Resolve the impacts as collisions between massive bodies
         call impacts%setup(int(nimpact, kind=I8B))
         do j = 1, nimpact
            i1 = findloc(pl%id(1:npl), idseed(j), dim=1)
            i2 = findloc(pl%id(1:npl), idtarget(j), dim=1)
            impacts%index1(j) = i1
            impacts%index2(j) = i2
            impacts%id1(j) = idseed(j)
            impacts%id2(j) = idtarget(j)
            impacts%lvdotr(j) = (dot_product(pl%rh(:, i1) - pl%rh(:, i2), pl%vb(:, i1) - pl%vb(:, i2)) < 0.0_DP)
            impacts%status(j) = ACTIVE
         end do
         ! Outside a step, at recursion level -1: SyMBA tests only the bodies whose recursion level is at least the one
         ! given, and a new body's is -1
         call impacts%collision_check(sys, param, sys%t, param%dt, -1, lcollision)
         if (lcollision) call impacts%resolve_collision(sys, param, sys%t, param%dt, -1)
         call impacts%setup(0_I8B)
      end associate

      return

   contains

      pure function circular_velocity(mu, r) result(v)
         !! Velocity on the prograde circular orbit through r that is closest to the equatorial plane: speed sqrt(mu / |r|),
         !! parallel to the equator and perpendicular to r
         implicit none
         real(DP),               intent(in) :: mu !! G (M + m)
         real(DP), dimension(:), intent(in) :: r  !! Position
         real(DP), dimension(NDIM)          :: v  !! Velocity
         real(DP), dimension(NDIM)          :: t

         t(:) = [-r(2), r(1), 0.0_DP]
         v(:) = sqrt(mu / norm2(r(:))) * t(:) / norm2(t(:))
      end function circular_velocity

   end subroutine ringmoons_util_merge_seeds_into_pl

   module subroutine ringmoons_util_velocity_dispersion_ring(self, cb, param)
      !! author: David A. Minton
      !!
      !! Calculates the velocity dispersion of the ring particles in each bin that holds enough mass, and the normalized
      !! Hill's radius of the particles
      implicit none
      ! Arguments
      class(ringmoons_ring),      intent(inout) :: self
         !! Ringmoons ring object
      class(swiftest_cb),         intent(in)    :: cb
         !! Swiftest central body object
      class(swiftest_parameters), intent(in)    :: param
         !! Current run configuration parameters
      ! Internals
      real(DP), dimension(0:self%nbins+1) :: kappa_rhstar, eta_rhstar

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
      !! author: David A. Minton
      !!
      !! Viscosity of a ring bin: the sum of the translational, gravitational and collisional terms, blended between the
      !! gravitationally stable and unstable regimes with the Toomre parameter (see Salmon et al. 2010)
      implicit none
      ! Arguments
      real(DP), intent(in) :: Gsigma
         !! G * surface mass density
      real(DP), intent(in) :: m_p
         !! Ring particle mass
      real(DP), intent(in) :: v2_p
         !! Square of the ring particle velocity dispersion
      real(DP), intent(in) :: r_p
         !! Ring particle radius
      real(DP), intent(in) :: r_hstar
         !! Normalized Hill's radius of the ring particles
      real(DP), intent(in) :: Q
         !! Toomre parameter
      real(DP), intent(in) :: tau
         !! Optical depth
      real(DP), intent(in) :: w
         !! Keplerian angular velocity
      real(DP)             :: nu
         !! Viscosity
      ! Internals
      real(DP)       :: kappa_Q, eta_Q, y
      real(DP)       :: nu_trans_stable, nu_grav_stable, nu_trans_unstable, nu_grav_unstable
      real(DP)       :: nu_trans, nu_grav, nu_coll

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
      !! author: David A. Minton
      !!
      !! Smooth transition function between 0 and 1 (see Salmon et al. 2010)
      implicit none
      ! Arguments
      real(DP), intent(in) :: yin
         !! Transition variable
      real(DP)             :: kappa
         !! Transition function value, between 0 and 1
      ! Internals
      real(DP) :: y
      y = min(max(yin, epsilon(1._DP)), 1.0_DP-epsilon(1._DP))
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
      write(*, '(1X,A)') trim(errmsg)
      write(*, '(A,F4.2,A,I0,A)') " The outer edge must be at least ", OUTER_EDGE_MARGIN, &
          " times the fluid Roche limit, with at least ", MIN_BINS_OUTSIDE_FRL, " bins between them, so that seeds form" &
          // " before the ring spreads to its edge."
      call base_util_exit(FAILURE)
   end subroutine ringmoons_util_check_outer_edge

end submodule s_ringmoons_util