! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License 
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty 
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest. 
! If not, see: https://www.gnu.org/licenses. 

module ringmoons
    !! author: Andrew Hesselbrock and David A. Minton
    !!
    !! Definition of classes and methods specific to the Ringmoons integrator
    use swiftest
    use symba
    implicit none
    public

    integer(I4B), parameter        :: LOOPMAX = 2147483646 
    integer(I4B),public,parameter  :: N_DISK_FACTOR = 10000 

    !> Ringmoons central body particle class
    type, extends(symba_cb) :: ringmoons_cb
    contains
        procedure :: accrete => ringmoons_util_accrete_cb
    end type ringmoons_cb

    !> Ringmoons massive body class
    type, extends(symba_pl) :: ringmoons_pl
        ! keep characteristics of seeds
        integer(I4B),                 dimension(:), allocatable :: ringbin         
            !! Ring bin location of seed
        real(DP),                     dimension(:), allocatable :: Torque       
            !! Total torque acting on the seed
        real(DP),                     dimension(:), allocatable :: Ttide        
            !! Tidal torque acting on the seed
        real(DP)                                                :: feeding_zone_factor = 10._DP
            !! Width of feeding zone for seed mergers in units of mutual Hill's sphere
        real(DP)                                                :: rkf_tol   = 1.0e-6_DP
            !! Error tolerance for Runge-Kutta-Fehlberg integrator for seed evolution
        real(DP)                                                :: mass_init       
            !! initial mass of seeds
        integer(I4B)                                            :: maxid
            !! Current maximum id of the system, set automatically from the nbody_system object
    contains
        procedure :: convert_to_seed => ringmoons_util_convert_to_ringmoons_seed
            !! Converts SyMBA bodies that are too small or inside the rigid Roche limit into Ringmoons seeds
        procedure :: setup           => ringmoons_util_setup_pl
            !! Constructor method - Allocates space for the input number of bodies
        procedure :: append          => ringmoons_util_append_pl
            !! Appends elements from one structure to another
        procedure :: dealloc         => ringmoons_util_dealloc_pl
            !! Deallocates all allocatable arrays
        procedure :: fill            => ringmoons_util_fill_pl
            !! "Fills" bodies from one object into another depending on the results of a mask (uses the UNPACK intrinsic)
        procedure :: resize          => ringmoons_util_resize_pl
            !! Checks the current size of a Ringmoons massive body against the requested size and resizes it if it is too small
        procedure :: rearrange       => ringmoons_util_sort_rearrange_pl
            !! Rearranges the order of array elements of body based on an input index array. Used in sorting methods
        procedure :: spill           => ringmoons_util_spill_pl
            !! "Spills" bodies from one object to another depending on the results of a mask (uses the PACK intrinsic)
        procedure :: ring_step       => ringmoons_step_ring_pl
            !! Advances the bodies' 1D semimajor axes and masses through their interaction with the ring and central body
        procedure :: ring_kick       => ringmoons_step_kick_pl
            !! Applies the 1D semimajor axis and mass changes from ring_step to the bodies' orbits
    end type ringmoons_pl

    type, extends(base_object) :: ringmoons_seed
        integer(I4B)                                            :: nbody = 0       
            !! Number of seed bodies
        integer(I4B),                 dimension(:), allocatable :: id              
            !! Identifier 
        type(swiftest_particle_info), dimension(:), allocatable :: info            
            !! Particle metadata information
        integer(I4B),                 dimension(:), allocatable :: status          
            !! Active or inactive status indicator
        real(DP),                     dimension(:), allocatable :: a               
            !! Semimajor axis 
        real(DP),                     dimension(:), allocatable :: mass    
            !! Body mass (units MU)
        real(DP),                     dimension(:), allocatable :: Gmass   
            !! Mass gravitational term G * mass (units GU * MU)
        real(DP),                     dimension(:), allocatable :: mu
            !! Gravitational cononstant 
        real(DP),                     dimension(:), allocatable :: rhill   
            !! Hill's radius (units DU)
        real(DP),                     dimension(:), allocatable :: radius  
            !! Body radius (units DU)
        real(DP),                     dimension(:), allocatable :: density 
            !! Body mass density - calculated internally (units MU / DU**3)
        integer(I4B),                 dimension(:), allocatable :: ringbin         
            !! Ring bin location of seed
        real(DP),                     dimension(:), allocatable :: Torque       
            !! Total torque acting on the seed
        real(DP),                     dimension(:), allocatable :: Ttide        
            !! Tidal torque acting on the seed
        real(DP)                                                :: feeding_zone_factor = 10._DP
            !! Width of feeding zone for seed mergers in units of mutual Hill's sphere
        real(DP)                                                :: rkf_tol   = 1.0e-6_DP
            !! Error tolerance for Runge-Kutta-Fehlberg integrator for seed evolution
        real(DP)                                                :: mass_init       
            !! initial mass of seeds
        integer(I4B)                                            :: maxid
            !! Current maximum id of the system, set automatically from the nbody_system object
    contains
        procedure :: setup       => ringmoons_util_setup_seed
            !! Sets up a new seed system from an input file
        procedure :: dealloc     => ringmoons_util_dealloc_seed
            !! Deallocates all allocatable arrays
        procedure :: restructure => ringmoons_step_restructure_seed
            !! Restructures the seed system by merging seeds that are within each other's feeding zones and reassigning ring bins 
            !! based on current semimajor axes
        procedure :: step        => ringmoons_step_seed
            !! Advances the evolution of the seeds by one time step, including accretion and spawning events
        procedure :: spawn       => ringmoons_util_spawn_seed
            !! Spawn new seeds from the ring at the FRL
        procedure :: compact     => ringmoons_util_compact_seed
            !! Packs all active seeds into 1:nbody and zeroes the unused tail of the arrays
        procedure :: append      => ringmoons_util_append_seed
            !! Appends seeds from another seed object to the end of this one
        procedure :: assign_ids  => ringmoons_util_assign_ids_seed
            !! Gives permanent ids to any active seeds that still have a temporary (negative) id
        procedure :: convert_to_symba_pl => ringmoons_util_convert_to_symba_pl
            !! Convert a ringmoons seed to a Symba particle
        final     ::                ringmoons_final_seed
    end type ringmoons_seed

    !> Ringmoons test particle class
    type, extends(symba_tp) :: ringmoons_tp
    contains
    end type ringmoons_tp

    type, extends(base_object) :: ringmoons_ring
        integer(I4B) :: nbins               
            !! number of bins in ring
        integer(I4B) :: inside = 1          
            !! bin id of innermost ring bin (can increase if primary accretes a lot mass through updates)
        real(DP)     :: r_outer             
            !! outside radius of ring in simulation length units
        real(DP)     :: X_outer             
            !! outside radius of ring in X units (see Bath & Pringle 1981)
        real(DP)     :: r_inner             
            !! inside radius of ring in simulation length units
        real(DP)     :: X_inner            
            !! inside radius of ring in X units (see Bath & Pringle 1981)
        real(DP)     :: deltaX              
            !! variable changed bin width used for viscosity calculations in X units
        real(DP)     :: RRL,FRL             
            !! Rigid and fluid Roche limits
        integer(I4B) :: iRRL,iFRL           
            !! Indexes of Roche limit bins
        real(DP), dimension(:), allocatable :: r                 
            !! radial distance of center of bin in simulation length units
        real(DP), dimension(:), allocatable :: r_hstar           
            !! normalized ring Hill's radius in simulation length units
        real(DP), dimension(:), allocatable :: X                 
            !! distance variable X bin center used for viscosity calculations
        real(DP), dimension(:), allocatable :: X2                
            !! distance variable X**2 bin center  used for viscosity calculations
        real(DP), dimension(:), allocatable :: deltaA            
            !! differential surface area of ring
        real(DP), dimension(:), allocatable :: mass              
            !! mass of ring particles in bin
        real(DP), dimension(:), allocatable :: sigma 
            !! surface mass density of ring bin
        real(DP), dimension(:), allocatable :: Gsigma 
            !! G*surface mass density of ring bin
        real(DP), dimension(:), allocatable :: tau               
            !! ring optical depth
        real(DP), dimension(:), allocatable :: nu                
            !! viscocity of the ring bin
        real(DP), dimension(:), allocatable :: Q                 
            !! Toomre parameter of the ring bin
        real(DP), dimension(:), allocatable :: Iz                
            !! polar moment of inertia of ring bin
        real(DP), dimension(:), allocatable :: nkep             
            !! Keplerian angular velocity of ring bin
        real(DP), dimension(:), allocatable :: Torque            
            !! total satellite torque density acting on the ring bin
        real(DP), dimension(:), allocatable :: r_p
            !! ring particle radius per bin 
        real(DP), dimension(:), allocatable :: m_p
            !! ring particle mass per bin
        real(DP), dimension(:), allocatable :: rho_p
            !! ring particle mass density per bin
        real(DP), dimension(:), allocatable :: vrel_p
            !! ring particle relative velocity per bin
        real(DP), allocatable   :: albedo
            !! Bond albedo of ring particles for Yarkovsky acceleration calculations
        real(DP), allocatable   :: emissivity
            !! Emissivity for Yarkovsky acceleration calculations
        real(DP), allocatable   :: rot_k
            !! Constant based on rotation rate for Yarkovsky calculations
        real(DP), allocatable   :: gamma
            !! Thermal inertia for Yarkovsky-Schach calculations
        real(DP), dimension(:), allocatable   :: Y_21
            !! 2nd row-1st column term of the Yarkovsky directional matrix (Ferich, et al, 2022; Veras, et al, 2015)
        real(DP), allocatable   :: a_pl
            !! semi-major axis of the planet from the Sun
        real(DP), allocatable   :: obliquity
            !! obliquity of the planet from the Sun
        real(DP), dimension(:), allocatable :: delta
            !! planetary shadow width

        real(DP)                        :: t = -1.0_DP            
            !! Integration current time (set internally from the nbody_system)
    contains
        procedure :: setup                   => ringmoons_util_setup_ring
            !! Sets up a new ring system from an input file
        procedure :: reset                   => ringmoons_util_reset_ring
            !!  Resets ring torques and recomputes all dimensional quantities, such as ring extent and limits based on the current
            !! surface mass density and central body properties.
        procedure :: update                  => ringmoons_util_update_ring
            !! Updates the ring velocity dispersion, Toomre parameter, and viscosity values
        procedure :: step                    => ringmoons_step_ring
            !! Adnances the evolution of the ring by one time step.
        procedure :: find_bin                => ringmoons_util_find_bin
            !! Returns the bin containing radius r from the input ring.
        procedure :: get_dt                  => ringmoons_util_get_dt_ring
            !! Calculates the maximum stable timestep for the surface mass density evolution that is not larger than dtin.
        procedure :: set_velocity_dispersion => ringmoons_util_velocity_dispersion_ring
            !! Calculates the velocity 
        procedure :: get_lindblad_torque     => ringmoons_torque_lindblad_ring
            !! Calculates the lindblad torques between each ring element and an input body.
        procedure :: dealloc                 => ringmoons_util_dealloc_ring
            !! Deallocates allocatable arrays
        procedure :: yark_schach_torque      => ringmoons_torque_yarkovsky_schach_ring
            !! Calculates the torque from the Yarkovsky-Schach effect on the ring
        final     ::                            ringmoons_final_ring
            !! Finalizes the ringmoons ring object - deallocates all allocatables
    end type ringmoons_ring

    type, extends(symba_nbody_system) :: ringmoons_nbody_system
        class(ringmoons_ring),         allocatable :: ring
            !! Ringmoons ring object
        class(ringmoons_seed),         allocatable :: seed
            !! Ringmoons seed object
    contains
        procedure :: dealloc    => ringmoons_util_dealloc_system          
            !! Deallocates all allocatables
        procedure :: initialize => ringmoons_util_setup_initialize_system 
            !! Performs ringmoons-specific initilization steps
        procedure :: step_orbits => ringmoons_step_orbits                  
            !! Advance the ringmoons nbody system forward in time by one step
        final     ::               ringmoons_final_system
            !! Finalizes the ringmoons ring object - deallocates all allocatables
    end type ringmoons_nbody_system

   interface
      module subroutine ringmoons_parts(nbody_system, sys, cb, pl, tp)
         implicit none
         class(base_nbody_system), target, intent(inout) :: nbody_system
            !! The system, of any type
         class(ringmoons_nbody_system), pointer, optional, intent(out) :: sys
            !! The system, as its own type
         class(ringmoons_cb),           pointer, optional, intent(out) :: cb
            !! The central body
         class(ringmoons_pl),           pointer, optional, intent(out) :: pl
            !! The massive bodies
         class(ringmoons_tp),           pointer, optional, intent(out) :: tp
            !! The test particles
      end subroutine ringmoons_parts
   end interface

    interface
        module subroutine ringmoons_step_restructure_seed(self,cb,ring,param)
            implicit none
            class(ringmoons_seed),      intent(inout) :: self
            class(ringmoons_cb),        intent(inout) :: cb
            class(ringmoons_ring),      intent(inout) :: ring
            class(swiftest_parameters), intent(in)    :: param
        end subroutine ringmoons_step_restructure_seed

        module subroutine ringmoons_step_ring(self,cb,dt,param,stepfail)
            implicit none
            class(ringmoons_ring),      intent(inout) :: self
            class(ringmoons_cb),        intent(in)    :: cb
            real(DP),                   intent(in)    :: dt
            class(swiftest_parameters), intent(in)    :: param
            logical,                    intent(out)   :: stepfail
        end subroutine ringmoons_step_ring

        module subroutine ringmoons_step_seed(self, cb, ring, dt, param, stepfail)
            implicit none
            class(ringmoons_seed),      intent(inout) :: self
            class(ringmoons_cb),        intent(inout) :: cb
            class(ringmoons_ring),      intent(inout) :: ring
            real(DP),                   intent(in)    :: dt
            class(swiftest_parameters), intent(in)    :: param
            logical,                    intent(out)   :: stepfail
        end subroutine ringmoons_step_seed

        module subroutine ringmoons_step_ring_pl(self, cb, ring, dt, param, apl, mpl, stepfail)
            implicit none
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
        end subroutine ringmoons_step_ring_pl

        module subroutine ringmoons_step_kick_pl(self, cb, param, apl, mpl)
            implicit none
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
        end subroutine ringmoons_step_kick_pl

        module subroutine ringmoons_step_orbits(self, param, t, dt)
            implicit none
            class(ringmoons_nbody_system), target, intent(inout) :: self   
                !! Ringmoons nbody system object
            class(swiftest_parameters),    intent(inout) :: param  
                !! Current run configuration parameters
            real(DP),                      intent(in)    :: t      
                !! Simulation time
            real(DP),                      intent(in)    :: dt   
        end subroutine ringmoons_step_orbits

        module function ringmoons_torque_lindblad_ring(self,cb,a,mass,Tbody,param) result(Torque)
            implicit none
            class(ringmoons_ring),      intent(inout) :: self
            class(ringmoons_cb),        intent(in)    :: cb 
            real(DP), dimension(:),     intent(in)    :: a
                !! Semimajor axis of each body
            real(DP), dimension(:),     intent(in)    :: mass
                !! Mass of each body
            real(DP), dimension(:),     intent(inout) :: Tbody
                !! Torque on each body. The Lindblad torque from the ring is added to the body and vice versa
            class(swiftest_parameters), intent(in)    :: param
            real(DP),dimension(0:self%nbins+1)        :: Torque
        end function ringmoons_torque_lindblad_ring

        pure module function ringmoons_torque_tidal(cb,a,mass,mu) result(Ttide)
            implicit none
            class(ringmoons_cb),    intent(in) :: cb
            real(DP), dimension(:), intent(in) :: a
                !! Semimajor axis of each body
            real(DP), dimension(:), intent(in) :: mass
                !! Mass of each body
            real(DP), dimension(:), intent(in) :: mu
                !! G * (central body mass + body mass) for each body
            real(DP), dimension(size(a))       :: Ttide
                !! Tidal torque on each body
        end function ringmoons_torque_tidal

        module subroutine ringmoons_util_accrete_cb(self,ring,seed,param,dt)
            implicit none
            class(ringmoons_cb),        intent(inout) :: self
                !! Ringmoons central body object
            class(ringmoons_ring),      intent(inout) :: ring
                !! Ringmoons ring object
            class(ringmoons_seed),      intent(inout) :: seed
                !! Ringmoons seed obje3ct
            class(swiftest_parameters), intent(in)    :: param
                !! Current run configuration parameters
            real(DP),intent(in)                       :: dt
                !! Current time step size
        end subroutine ringmoons_util_accrete_cb

        module subroutine ringmoons_util_dealloc_system(self)
            implicit none
            class(ringmoons_nbody_system), target, intent(inout) :: self
                !! Ringmoons nbody system object to deallocate
        end subroutine ringmoons_util_dealloc_system

        module subroutine ringmoons_util_dealloc_ring(self)
            !! author: David A. Minton
            !!
            !! Deallocates all allocatabale arrays
            implicit none
            ! Arguments
            class(ringmoons_ring),  intent(inout) :: self 
                !! Ringmoons ring object
        end subroutine ringmoons_util_dealloc_ring

        module subroutine ringmoons_util_dealloc_seed(self)
            !! author: David A. Minton
            !!
            !! Deallocates all allocatabale arrays
            implicit none
            ! Arguments
            class(ringmoons_seed),  intent(inout) :: self 
                !! Ringmoons seed object
        end subroutine ringmoons_util_dealloc_seed

        pure elemental module function ringmoons_util_find_bin(self,r) result(bin)
            implicit none
            class(ringmoons_ring), intent(in)      :: self
                !! Ringmoons ring object
            real(DP), intent(in)                   :: r
                !! Radial distance at which to search for the bin
            integer(I4B)                           :: bin
                !! The bin containing radial distance r
        end function ringmoons_util_find_bin

        module function ringmoons_util_get_dt_ring(self,dtin) result(dtout)
            implicit none
            class(ringmoons_ring), intent(in)  :: self
                !! Ringmoons ring object
            real(DP), intent(in)               :: dtin
                !! Input time step size, which serves as a maximum for dtout
            real(DP)                           :: dtout
                !! Output time step size, where dtout <= dtin
        end function ringmoons_util_get_dt_ring

        module subroutine ringmoons_util_update_ring(self,cb,param)
            implicit none
            class(ringmoons_ring), intent(inout) :: self
            class(ringmoons_cb), intent(in) :: cb
            class(swiftest_parameters), intent(in) :: param
        end subroutine ringmoons_util_update_ring

        module subroutine ringmoons_util_reset_ring(self,seed,cb,param)
            implicit none
            class(ringmoons_ring), intent(inout) :: self
            class(ringmoons_seed), intent(inout) :: seed
            class(ringmoons_cb), intent(in) :: cb
            class(swiftest_parameters), intent(in) :: param
        end subroutine ringmoons_util_reset_ring

        module subroutine ringmoons_util_setup_initialize_system(self, system_history, param)
            implicit none
            class(ringmoons_nbody_system), target, intent(inout) :: self 
                !! SyMBA nbody_system object
            class(swiftest_storage),allocatable, intent(inout) :: system_history 
                !! Stores the system history between output dumps
            class(swiftest_parameters), intent(inout) :: param 
                !! Current run configuration parameters 
        end subroutine ringmoons_util_setup_initialize_system

        module subroutine ringmoons_util_setup_ring(self, n, param)
            implicit none
            class(ringmoons_ring),      intent(inout) :: self  
                !! Ringmoons ring object
            integer(I4B),               intent(in)    :: n     
                !! Number of bins to allocate space for
            class(swiftest_parameters), intent(in)    :: param 
                !! Current run configuration parameters
        end subroutine ringmoons_util_setup_ring

        module subroutine ringmoons_util_setup_pl(self, n, param)
            implicit none
            class(ringmoons_pl),     intent(inout) :: self
                !! Ringmoons massive body object
            integer(I4B),               intent(in)    :: n
                !! Number of bodies to allocate space for
            class(swiftest_parameters), intent(in)    :: param
                !! Current run configuration parameters
        end subroutine ringmoons_util_setup_pl

        module subroutine ringmoons_util_append_pl(self, source, lsource_mask)
            implicit none
            class(ringmoons_pl),   intent(inout) :: self
                !! Ringmoons massive body object
            class(swiftest_body),  intent(in)    :: source
                !! Source object to append
            logical, dimension(:), intent(in)    :: lsource_mask
                !! Logical mask indicating which elements to append to
        end subroutine ringmoons_util_append_pl

        module subroutine ringmoons_util_dealloc_pl(self)
            implicit none
            class(ringmoons_pl), intent(inout) :: self
                !! Ringmoons massive body object
        end subroutine ringmoons_util_dealloc_pl

        module subroutine ringmoons_util_fill_pl(self, inserts, lfill_list)
            implicit none
            class(ringmoons_pl),   intent(inout) :: self
                !! Ringmoons massive body object
            class(swiftest_body),  intent(in)    :: inserts
                !! Inserted object
            logical, dimension(:), intent(in)    :: lfill_list
                !! Logical array of bodies to merge into the keeps
        end subroutine ringmoons_util_fill_pl

        module subroutine ringmoons_util_resize_pl(self, nnew)
            implicit none
            class(ringmoons_pl), intent(inout) :: self
                !! Ringmoons massive body object
            integer(I4B),        intent(in)    :: nnew
                !! New size needed
        end subroutine ringmoons_util_resize_pl

        module subroutine ringmoons_util_sort_rearrange_pl(self, ind)
            implicit none
            class(ringmoons_pl),        intent(inout) :: self
                !! Ringmoons massive body object
            integer(I4B), dimension(:), intent(in)    :: ind
                !! Index array used to restructure the body (should contain all 1:n index values in the desired order)
        end subroutine ringmoons_util_sort_rearrange_pl

        module subroutine ringmoons_util_spill_pl(self, discards, lspill_list, ldestructive)
            implicit none
            class(ringmoons_pl),   intent(inout) :: self
                !! Ringmoons massive body object
            class(swiftest_body),  intent(inout) :: discards
                !! Discarded object
            logical, dimension(:), intent(in)    :: lspill_list
                !! Logical array of bodies to spill into the discards
            logical,               intent(in)    :: ldestructive
                !! Logical flag indicating whether or not this operation should alter body by removing the discard list
        end subroutine ringmoons_util_spill_pl

        module subroutine ringmoons_util_setup_seed(self, n, param)
            implicit none
            class(ringmoons_seed),     intent(inout) :: self  
                !! Ringmoons seed object
            integer(I4B),               intent(in)    :: n     
                !! Number of bins to allocate space for
            class(swiftest_parameters), intent(in)    :: param 
                !! Current run configuration parameters
        end subroutine ringmoons_util_setup_seed

        module subroutine ringmoons_util_assign_ids_seed(self, maxid)
            implicit none
            class(ringmoons_seed), intent(inout) :: self
                !! Ringmoons seed object
            integer(I4B),          intent(inout) :: maxid
                !! Current maximum id of the nbody system. Incremented for each id assigned
        end subroutine ringmoons_util_assign_ids_seed

        module subroutine ringmoons_util_compact_seed(self, ring)
            implicit none
            class(ringmoons_seed), intent(inout) :: self
                !! Ringmoons seed object
            class(ringmoons_ring), intent(in)    :: ring
                !! Ringmoons ring object, used to reassign the ring bins of the active seeds
        end subroutine ringmoons_util_compact_seed

        module subroutine ringmoons_util_append_seed(self, source, lsource_mask)
            implicit none
            class(ringmoons_seed),  intent(inout) :: self
                !! Ringmoons seed object to append to
            class(ringmoons_seed),  intent(in)    :: source
                !! Ringmoons seed object to append from
            logical, dimension(:),  intent(in)    :: lsource_mask
                !! Which of the source's seeds (1:source%nbody) to append
        end subroutine ringmoons_util_append_seed

        module subroutine ringmoons_util_spawn_seed(self, cb, ring, ring_bin, param)
            implicit none
            class(ringmoons_seed),          intent(inout) :: self
            class(ringmoons_ring),          intent(inout) :: ring
            class(ringmoons_cb),            intent(in)    :: cb
            integer(I4B),                   intent(in)    :: ring_bin
            class(swiftest_parameters),     intent(in)    :: param
        end subroutine ringmoons_util_spawn_seed

        module subroutine ringmoons_util_convert_to_symba_pl(self, nbody_system, param, t)
            implicit none
            class(ringmoons_seed),        intent(inout) :: self
                !! Ringmoons seed object
            class(swiftest_nbody_system), target, intent(inout) :: nbody_system
                !! Swiftest nbody system object
            class(swiftest_parameters),   intent(inout) :: param
                !! Current run configuration parameters
            real(DP),                     intent(in)    :: t
                !! Time of the conversion
        end subroutine ringmoons_util_convert_to_symba_pl

        module subroutine ringmoons_util_convert_to_ringmoons_seed(self, nbody_system, param, t)
            implicit none
            class(ringmoons_pl),          intent(inout) :: self
                !! Ringmoons massive body object
            class(swiftest_nbody_system), target, intent(inout) :: nbody_system
                !! Swiftest nbody system object
            class(swiftest_parameters),   intent(inout) :: param
                !! Current run configuration parameters
            real(DP),                     intent(in)    :: t
                !! Time of the conversion
        end subroutine ringmoons_util_convert_to_ringmoons_seed

        module subroutine ringmoons_util_velocity_dispersion_ring(self,cb,param)
            implicit none
            class(ringmoons_ring), intent(inout) :: self
            class(ringmoons_cb),   intent(in)    :: cb
            class(swiftest_parameters), intent(in) :: param
        end subroutine ringmoons_util_velocity_dispersion_ring

        elemental pure module function ringmoons_transition_function(yin) result(kappa)
            implicit none
            real(DP),intent(in) ::yin
            real(DP) :: kappa
        end function ringmoons_transition_function

        module subroutine ringmoons_torque_yarkovsky_schach_ring(self, cb, param, Torque)
            implicit none
        ! Arguments
        class(ringmoons_ring),      intent(inout)               :: self
        class(ringmoons_cb),        intent(in)                  :: cb 
        class(swiftest_parameters), intent(in)                  :: param
        real(DP),dimension(0:self%nbins+1), intent(out)         :: Torque
        end subroutine ringmoons_torque_yarkovsky_schach_ring


    end interface

    contains
        subroutine ringmoons_final_system(self)
            !! author: David A. Minton
            !!
            !! Finalize the ringmoons system object - deallocates all allocatables
            implicit none
            ! Argument
            type(ringmoons_nbody_system),  intent(inout) :: self 
                !! Ringmoons nbody system object
            call self%dealloc()
            return
        end subroutine ringmoons_final_system

        subroutine ringmoons_final_ring(self)
            !! author: David A. Minton
            !!
            !! Finalize the ringmoons ring object - deallocates all allocatables
            implicit none
            ! Argument
            type(ringmoons_ring),  intent(inout) :: self 
                !! Ringmoons ring object
            call self%dealloc()
            return
        end subroutine ringmoons_final_ring

        subroutine ringmoons_final_seed(self)
            !! author: David A. Minton
            !!
            !! Finalize the ringmoons seed object - deallocates all allocatables
            implicit none
            ! Argument
            type(ringmoons_seed),  intent(inout) :: self 
                !! Ringmoons seed object
            call self%dealloc()
            return
        end subroutine ringmoons_final_seed

end module ringmoons