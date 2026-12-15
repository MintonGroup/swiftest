! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

module lipad
   !! author: David A. Minton
   !!
   !! Definition of classes and methods specific to the SyMBA-LIPAD integrator.
   !!
   !! LIPAD follows a planetesimal disk with a modest number of *tracers*. Each tracer stands for many planetesimals of the
   !! same size on nearly the same orbit. Tracers interact gravitationally with the large bodies (embryos) through the
   !! SyMBA N-body integrator, and with each other through a statistical (particle-in-a-box) model of collisions, viscous
   !! stirring, and dynamical friction. Bodies move between four classes as they grow or grind down:
   !!
   !! - **Embryos** interact with everything through direct N-body forces.
   !! - **Sub-embryos** are N-body bodies too massive to be tracers but not massive enough to be stirred safely by
   !!   individual tracers. Tracers act on them only through analytic dynamical friction and planetesimal-driven migration.
   !! - **Tracers** feel embryos directly, and each other only statistically (they are Swiftest's semi-interacting bodies,
   !!   with Gmass < GMTINY).
   !! - **Dust** is tracers whose planetesimals are smaller than the smallest fragment size. They no longer fragment.
   !!
   !! This module holds the data layout and the operator layer. The physics itself is in the stateless module
   !! `lipad_kernels`.
   !!
   !! Adapted from LIPAD, the Lagrangian Integrator for Planetary Accretion and Dynamics, developed by Harold F. Levison,
   !! Martin J. Duncan, and Edward Thommes, and later extended by Kevin J. Walsh. This is a reimplementation of LIPAD's
   !! physical model on Swiftest's architecture, not a line-by-line port. Departures from LIPAD's algorithms are noted where
   !! they occur.
   !!
   !! References:
   !!
   !!    Levison, H.F., Duncan, M.J., Thommes, E., 2012. A Lagrangian Integrator for Planetary Accretion and Dynamics (LIPAD).
   !!       AJ 144, 119. https://doi.org/10.1088/0004-6256/144/4/119
   !!
   !!    Walsh, K.J., Levison, H.F., 2016. Terrestrial planet formation from an annulus. AJ 152, 68.
   !!
   !!    Walsh, K.J., Levison, H.F., 2019. Planetesimals to terrestrial planets: Collisional evolution amidst a dissipating
   !!       gas disk. Icarus 329, 88-100.
   use swiftest
   use symba
   use lipad_kernels
   implicit none
   public

   integer(I4B), parameter :: LIPAD_CLASS_UNSET      = 0
      !! Body has not been classified yet
   integer(I4B), parameter :: LIPAD_CLASS_EMBRYO     = 1
      !! Full embryo: direct N-body interactions with all bodies
   integer(I4B), parameter :: LIPAD_CLASS_SUBEMBRYO  = 2
      !! Sub-embryo: N-body with embryos, statistical coupling to tracers
   integer(I4B), parameter :: LIPAD_CLASS_TRACER     = 3
      !! Tracer: represents many planetesimals of one size
   integer(I4B), parameter :: LIPAD_CLASS_DUST       = 4
      !! Dust tracer: planetesimals below the smallest fragment size
   real(DP),     parameter :: LIPAD_TSTOP_NONE       = 1.0e30_DP
      !! Stopping time of a body that feels no gas drag (large but finite, so that sums and products of it stay finite)
   real(DP),     parameter :: LIPAD_LZ_RELEASE_RATE  = 0.1_DP
      !! Fraction of its withheld angular momentum that a sub-embryo receives per local orbital period (LIPAD's FLZ)

   integer(I4B), parameter :: LIPAD_DRAG_SPLIT       = 0
      !! Gas drag acts in the statistical step: the stopping time is long compared to the statistical step
   integer(I4B), parameter :: LIPAD_DRAG_SUBCYCLE    = 1
      !! Gas drag acts inside the N-body drift, on substeps shorter than the stopping time
   integer(I4B), parameter :: LIPAD_DRAG_TERMINAL    = 2
      !! The body moves with the gas at its terminal drift velocity instead of on a Kepler orbit

   integer(I4B), parameter :: LIPAD_KERNEL_PHYSICAL  = 0
      !! Collision rates from the encounter speeds, cross-sections and gravitational focusing of the disk field
   integer(I4B), parameter :: LIPAD_KERNEL_PRODUCT   = 1
      !! Test kernel A_ij = gamma (m_i / m0) (m_j / m0) of Wetherill (1990), with perfect merging and no dependence on position

   integer(I4B), parameter :: LIPAD_MIGR_NAVG_MAX    = 50
      !! Most migration rates a sub-embryo's average may cover (LIPAD's NDEMAX)

   integer(I4B), parameter :: LIPAD_EMFRAG_NSTATE    = 4
      !! Number of values of the pending exchange saved per body when embryo fragmentation is on

   integer(I4B) :: lipad_nmigr_state = 0
      !! Number of migration state values saved per body in pl_states.arrows: 0, or 2 + LIPAD_MIGRATION_NAVG when migration
      !! is on. A module variable rather than a component of lipad_pl, because the output writer asks a body object made
      !! with mold= (whose components are not set) for its columns
   integer(I4B) :: lipad_nemfrag_state = 0
      !! Number of values of the pending exchange of mass after an embryo collision saved per body in pl_states.arrows: 0,
      !! or LIPAD_EMFRAG_NSTATE when embryo fragmentation is on (a module variable for the same reason as lipad_nmigr_state)
   integer(I4B) :: lipad_nlz_state = 0
      !! Number of values of withheld angular momentum saved per body in pl_states.arrows: 0, or 1 when LIPAD_SHORT_TSTOP is
      !! on (a module variable for the same reason as lipad_nmigr_state)
   integer(I4B) :: lipad_ndust_state = 0
      !! Number of values of growth by dust saved per body in pl_states.arrows: 0, or 1 when LIPAD_DUST_ACCRETION is on (a
      !! module variable for the same reason as lipad_nmigr_state)
   integer(I4B) :: lipad_nmxfer_state = 0
      !! Number of values of the mass transfer bookkeeping saved per body in pl_states.arrows: 0, or 1 + LIPAD_NBIN_S when
      !! LIPAD_MASS_TRANSFER is on (a module variable for the same reason as lipad_nmigr_state)

   !> Copy of the parts of the disk field that the N-body collision test needs for the gas-assisted (Bondi) capture of
   !> pebbles: the grids and the mean flow of each cell. Refreshed at the end of each statistical step
   type :: lipad_flow_field
      logical      :: lbondi = .false.
         !! .true. if pebbles are captured at the Bondi radius (LIPAD_BONDI) and the field below is filled
      real(DP)     :: GMcb = 0.0_DP
         !! G * mass of the central body
      real(DP), dimension(NDIM) :: vbcb = 0.0_DP
         !! Barycentric velocity of the central body at the end of the last statistical step, which turns the barycentric
         !! velocities of the N-body step into heliocentric ones
      integer(I4B) :: nbin_r = 0
         !! Number of annuli
      integer(I4B) :: nbin_s = 0
         !! Number of size bins
      real(DP)     :: r_lo = 0.0_DP
         !! Inner edge of the annulus grid
      real(DP)     :: r_hi = 0.0_DP
         !! Outer edge of the annulus grid
      real(DP)     :: ln_r_min = 0.0_DP
         !! Natural log of the inner edge of the annulus grid
      real(DP)     :: dlnr_inv = 0.0_DP
         !! Inverse of the logarithmic annulus width
      real(DP)     :: s_lo = 0.0_DP
         !! Lower edge of the size grid
      real(DP)     :: ln_s_min = 0.0_DP
         !! Natural log of the lower edge of the size grid
      real(DP)     :: dlns_inv = 0.0_DP
         !! Inverse of the logarithmic size-bin width
      real(DP), dimension(:,:), allocatable :: vr_mean
         !! Mean radial velocity of each cell (lipad_disk%vr_mean)
      real(DP), dimension(:,:), allocatable :: vz_mean
         !! Mean vertical velocity times the sign of z (lipad_disk%vz_mean)
      real(DP), dimension(:,:), allocatable :: eta_mean
         !! Mean fractional departure from circular speed (lipad_disk%eta_mean)
      real(DP), dimension(:,:), allocatable :: vdisp
         !! Velocity dispersion about the mean flow (lipad_disk%vdisp)
   end type lipad_flow_field

   !> Gaps that massive bodies have opened in the gas disk, found at each statistical step (lipad_gas_find_gaps_system)
   type :: lipad_gas_gaps
      integer(I4B) :: n = 0
         !! Number of gaps
      real(DP), dimension(:), allocatable :: rin
         !! Inner edge of each gap
      real(DP), dimension(:), allocatable :: rout
         !! Outer edge of each gap
      real(DP), dimension(:), allocatable :: rrepul
         !! Outer end of the repulsive region beyond each gap
   end type lipad_gas_gaps

   !> Run configuration specific to LIPAD. All values are in the simulation's system of units once set_defaults is called.
   type :: lipad_parameters
      real(DP)     :: GMEMBRYO             = -1.0_DP
         !! G * mass at or above which a body is a full embryo (LIPAD's memx). Bodies with GMTINY <= Gmass < GMEMBRYO are
         !! sub-embryos. Levison et al. (2012) recommend at least 100 tracer masses
      real(DP)     :: radius_frag_min      = -1.0_DP
         !! Smallest fragment radius (LIPAD's rfmin). Tracers whose planetesimals fall below this become dust
      real(DP)     :: radius_dust          = -1.0_DP
         !! Radius assigned to the planetesimals of a dust tracer (LIPAD's s_dust)
      real(DP)     :: radius_ps_init       = -1.0_DP
         !! Planetesimal radius given to every tracer at startup until per-body sizes can be read from the initial conditions
      real(DP)     :: radius_ps_max        = -1.0_DP
         !! Radius of a planetesimal with Gmass = GMTINY at the default density; the top of the size grid (set internally)
      real(DP)     :: density_ps           = -1.0_DP
         !! Default bulk density of planetesimals, used where a body has no density of its own
      integer(I4B) :: nstat_ratio          = 3
         !! Number of N-body steps per statistical step (LIPAD's ndtrat)
      integer(I4B) :: nbin_r               = 1000
         !! Number of logarithmically spaced annuli in the disk field (LIPAD's N_ring)
      integer(I4B) :: nbin_s               = 30
         !! Number of logarithmically spaced planetesimal size bins in the disk field (LIPAD's N_s-bin)
      real(DP)     :: rmin_disk            = -1.0_DP
         !! Inner edge of the disk field
      real(DP)     :: rmax_disk            = -1.0_DP
         !! Outer edge of the disk field
      real(DP)     :: isolation_ch         = LIPAD_ISOLATION_CH
         !! Spacing coefficient, in mutual Hill radii, for the isolation criterion
      integer(I4B) :: isolation_nbin       = 5
         !! Number of annuli, centered on each, over which the isolation criterion counts planetesimals (odd; LIPAD's
         !! nbucombf)
      real(DP)     :: qstar_Q0             = -1.0_DP
         !! Strength-regime coefficient of Q*_D (specific energy)
      real(DP)     :: qstar_B              = -1.0_DP
         !! Gravity-regime coefficient of Q*_D (specific energy per unit density)
      real(DP)     :: qstar_alpha          = 0.0_DP
         !! Strength-regime exponent of Q*_D
      real(DP)     :: qstar_beta           = 0.0_DP
         !! Gravity-regime exponent of Q*_D
      real(DP)     :: qstar_radius_ref     = -1.0_DP
         !! Reference radius of the Q*_D power laws (1 cm for Benz & Asphaug 1999)
      logical      :: lcollisional_damping = .true.
         !! Include collisional damping between tracers
      logical      :: lviscous_stirring    = .true.
         !! Include viscous stirring between tracers
      logical      :: ldynamical_friction  = .true.
         !! Include dynamical friction on tracers and sub-embryos
      integer(I4B) :: dynfric_ntracer_min  = 3
         !! Fewest tracers a size bin needs in an annulus to exert dynamical friction on sub-embryos (LIPAD's mbinmin, which
         !! its sample input sets to the mass of three tracers)
      logical      :: lfragmentation       = .true.
         !! Include collisional growth and fragmentation of tracer planetesimals
      logical      :: lfrag_tail           = .true.
         !! Include erosion by the unresolved tail of fragments below the smallest size bin (LIPAD's lctail)
      real(DP)     :: gas_density0         = 0.0_DP
         !! Midplane gas density at gas_r_ref (LIPAD's deng0s). Zero or less means there is no gas disk
      real(DP)     :: gas_density_index    = 2.75_DP
         !! Power-law index of the midplane gas density, rho ~ r**(-gas_density_index) (LIPAD's gpower; 2.75 for Hayashi)
      real(DP)     :: gas_scale_height0    = -1.0_DP
         !! Gas scale height at gas_r_ref, in the convention rho ~ exp(-z**2 / zs**2) (LIPAD's zscale1)
      real(DP)     :: gas_flare            = 1.25_DP
         !! Flaring index of the gas scale height, zs ~ r**gas_flare (LIPAD's flarpow; 1.25 for Hayashi)
      real(DP)     :: gas_r_ref            = -1.0_DP
         !! Reference radius of the gas density and scale height power laws (1 AU in LIPAD)
      real(DP)     :: gas_rin              = 0.0_DP
         !! Inner edge of the gas disk (LIPAD's rgi)
      real(DP)     :: gas_rout             = huge(1.0_DP)
         !! Outer edge of the gas disk (LIPAD's rgf)
      real(DP)     :: gas_tdecay           = -1.0_DP
         !! e-folding time of the gas density (LIPAD's tgdecay). Zero or less means the gas does not decay
      real(DP)     :: gas_t_shutoff        = -1.0_DP
         !! Time at which a linear ramp of the gas density down to zero begins (LIPAD's tglinear0). Less than zero means 
         !! none
      real(DP)     :: gas_dt_shutoff       = -1.0_DP
         !! Duration of the linear ramp down of the gas density (LIPAD's dtglinear)
      real(DP)     :: gas_gamma            = LIPAD_GAMMA_GAS
         !! Adiabatic index of the gas
      real(DP)     :: gas_mfp_coef         = -1.0_DP
         !! Gas mean free path times gas density, mu m_H / sigma_mol (set internally)
      logical      :: lgas_drag            = .true.
         !! Include aerodynamic gas drag (only when there is a gas disk)
      logical      :: ltype1               = .false.
         !! Include Type I migration and damping of eccentricity and inclination by the gas disk (only when there is one)
      real(DP)     :: type1_ca             = 1.0_DP
         !! Efficiency of Type I migration relative to Tanaka et al. (2002) (LIPAD's catI)
      real(DP)     :: type1_ce             = 1.0_DP
         !! Efficiency of Type I eccentricity and inclination damping relative to Tanaka & Ward (2004) (LIPAD's cetI)
      real(DP)     :: type1_edge_width     = 0.0_DP
         !! Width of the band inside the inner edge of the gas disk where Type I migration is outward (LIPAD's darepl)
      real(DP)     :: type1_ca_edge        = 0.0_DP
         !! Efficiency of the outward Type I migration in that band (LIPAD's catIr)
      real(DP)     :: type1_gmmin          = 0.0_DP
         !! Type I acts on bodies with G * mass above this (LIPAD's mtypeIl); a tracer counts one planetesimal
      real(DP)     :: type1_gmmax          = huge(1.0_DP)
         !! Type I acts on bodies with G * mass at most this (LIPAD's mtypeIu)
      real(DP)     :: type1_rhill_off      = 0.0_DP
         !! Type I is switched off for a body within this many Hill radii of an embryo or sub-embryo (LIPAD's frhdragI)
      logical      :: lgaps                = .false.
         !! Let massive bodies open gaps in the gas disk (LIPAD_GAPS; LIPAD's lgaps)
      real(DP)     :: gaps_alpha           = -1.0_DP
         !! Viscosity parameter of the gas disk used by the gap-opening criterion (LIPAD_GAPS_ALPHA; LIPAD's alphagap).
         !! Required when LIPAD_GAPS is on
      logical      :: lgaps_repulsive      = .false.
         !! Reverse the pressure gradient of the gas just outside each gap (LIPAD_GAPS_REPULSIVE; LIPAD's lgrepul)
      logical      :: lgaps_edamp          = .true.
         !! In a gap, keep Type I damping of eccentricity and inclination but not migration (LIPAD_GAPS_EDAMP; LIPAD's 
         !! lgedamp). If false, there is no Type I at all in a gap
      type(lipad_gas_gaps) :: gaps
         !! The gaps in the gas disk now (not a parameter: found at each statistical step and not written to files)
      logical      :: lself_gravity        = .false.
         !! Radial self-gravity of the tracer disk, felt by tracers and sub-embryos, by the particle-mesh method 
         !! (LIPAD_SELF_GRAVITY; LIPAD's lpm)
      integer(I4B) :: self_gravity_nphi    = 0
         !! Cells around a ring in the Green's function of the particle-mesh method (LIPAD_SELF_GRAVITY_NPHI); 0 makes the
         !! cells as wide in azimuth as they are in ln r
      real(DP)     :: drag_ts_split        = 10.0_DP
         !! Bodies whose stopping time is at least this many statistical steps feel drag in the statistical step
      real(DP)     :: drag_ts_terminal     = 0.03_DP
         !! Bodies whose stopping time is less than this many N-body steps move at their terminal velocity
      logical      :: lshort_tstop         = .false.
         !! Treat size bins whose planetesimals have short stopping times as moving with the gas: their mean flow is the
         !! drift velocity of solids in the gas rather than circular Keplerian motion (LIPAD_SHORT_TSTOP; LIPAD's ltstop).
         !! Only when there is a gas disk
      real(DP)     :: taus_cut             = 1.0_DP
         !! Largest mean Stokes number Omega t_s of a size bin treated as moving with the gas (LIPAD_TAUS_CUT; LIPAD's
         !! tauscut)
      logical      :: lbondi               = .false.
         !! Embryos and sub-embryos capture pebbles at the gas-assisted (Bondi) radius when it exceeds the geometric one 
         !! (LIPAD_BONDI; LIPAD's lbondi). Turns LIPAD_SHORT_TSTOP on
      real(DP)     :: radius_bondi_min     = -1.0_DP
         !! Smallest planetesimal radius of a tracer that captures smaller planetesimals at the Bondi radius, with 
         !! LIPAD_BONDI (LIPAD_BONDI_RADIUS_MIN; LIPAD's rbondmin, read when lbondit is set). Negative: tracers do not
      character(STRMAX) :: gen_file        = ""
         !! File of tracers to generate during the run, one per line: time, planetesimal radius, heliocentric position and
         !! velocity (LIPAD_GEN_FILE; LIPAD's lgen and its generation file). Empty for none
      integer(I4B) :: gen_next             = 1
         !! Index of the next entry of the generation file (LIPAD_GEN_NEXT; written by the code to restart files)
      real(DP)     :: gen_mass             = -1.0_DP
         !! Mass of a generated tracer (LIPAD_GEN_MASS). Unless given, that of the last tracer of the initial conditions, or
         !! just under the tracer limit if there is none (LIPAD's mtracer); written by the code to restart files
      logical      :: ldust_accretion      = .false.
         !! Pebbles below LIPAD_RADIUS_COLLIDE_MIN sweep up dust from a reservoir seeded by the generation file
         !! (LIPAD_DUST_ACCRETION; LIPAD's lpgrowd)
      real(DP)     :: dust_scale_ratio     = 1.0_DP
         !! Scale height of the dust over that of the gas (LIPAD_DUST_SCALE_RATIO; LIPAD's hdtog)
      real(DP)     :: dust_split_sigma_a   = 0.0_DP
         !! Relative spread of the semimajor axes of the copies a tracer is split into (LIPAD_DUST_SPLIT_SIGMA_A; LIPAD's
         !! fsigmxfer)
      logical      :: lmass_transfer       = .false.
         !! A tracer whose planetesimals have grown by sweeping up planetesimals at least two size bins smaller turns tracers
         !! of those bins into copies of its own size, so that the mass it accreted leaves them (LIPAD_MASS_TRANSFER; LIPAD's
         !! lmxfer)
      real(DP)     :: mass_transfer_sigma_a = 0.0_DP
         !! If positive, a tracer turned by mass transfer is also moved to the orbit of the tracer it copies, with the
         !! semimajor axis spread by this fraction (rms) (LIPAD_MASS_TRANSFER_SIGMA_A; LIPAD's fsigmxfer)
      integer(I4B) :: mass_transfer_widen  = 0
         !! Annuli by which the search for tracers to turn is widened on each side when the orbit of the growing tracer
         !! holds none (LIPAD_MASS_TRANSFER_WIDEN; LIPAD's imxferda)
      logical      :: lturbulence          = .false.
         !! Turbulent velocity kicks on tracers with a stopping time in the gas (LIPAD_TURBULENCE; LIPAD's lturb). Turns
         !! LIPAD_SHORT_TSTOP on, and needs LIPAD_TURB_SHEAR or LIPAD_TURB_ALPHA
      logical      :: lturb_shear          = .false.
         !! Turbulence from the shear of a settled particle layer, as strong as needed for the layer to reach the
         !! solid-to-gas density ratio LIPAD_TURB_DENSITY_RATIO (LIPAD_TURB_SHEAR; LIPAD's lturbs)
      real(DP)     :: turb_density_ratio   = -1.0_DP
         !! Midplane solid-to-gas density ratio the shear turbulence maintains (LIPAD_TURB_DENSITY_RATIO; LIPAD's rdenturb)
      real(DP)     :: turb_taus_max        = 1.0_DP
         !! Largest mean Stokes number of the size bins that drive the shear turbulence (LIPAD_TURB_TAUS_MAX; LIPAD's
         !! tausumax)
      logical      :: lturb_cut            = .false.
         !! No shear turbulence where the midplane solid-to-gas ratio already reaches LIPAD_TURB_DENSITY_RATIO
         !! (LIPAD_TURB_CUT; LIPAD's ltcut)
      real(DP)     :: turb_stog_max        = huge(1.0_DP)
         !! No shear turbulence where the solid-to-gas surface density ratio exceeds this (LIPAD_TURB_STOG_MAX; LIPAD's
         !! stogmax)
      real(DP)     :: turb_factor          = 1.0_DP
         !! Scale factor of the shear turbulence (LIPAD_TURB_FACTOR; LIPAD's turbfac)
      real(DP)     :: turb_alpha           = 0.0_DP
         !! Alpha of a turbulent viscosity, which gives the diffusion coefficient alpha c_s H; 0 for none
         !! (LIPAD_TURB_ALPHA; LIPAD's alphat, with lturba)
      real(DP)     :: radius_collide_min   = 0.0_DP
         !! Planetesimals smaller than this neither damp nor fragment in collisions, but grow by sweeping up smaller ones, 
         !! and their size bins do not stir (LIPAD_RADIUS_COLLIDE_MIN; LIPAD's rcmin)
      logical      :: lpebble_growth       = .true.
         !! Planetesimals below LIPAD_RADIUS_COLLIDE_MIN grow by sweeping up smaller ones (LIPAD_PEBBLE_GROWTH; LIPAD's 
         !! lpgrow)
      logical      :: lpebble_friction     = .true.
         !! Size bins below LIPAD_RADIUS_COLLIDE_MIN exert dynamical friction on larger tracers (LIPAD_PEBBLE_FRICTION;
         !! LIPAD's ldyfrict)
      integer(I8B), dimension(2) :: rng_key = -1_I8B
         !! Key of the counter-based random number generator (LIPAD_RNG_KEY). Unless the parameter file gives it, it is
         !! taken from the first two words of SEED when the run starts, and it is written to every parameter file the run
         !! writes, so that a restarted run draws the same deviates whatever else uses the compiler's generator
      logical      :: ldust_discard        = .false.
         !! Discard dust tracers, as LIPAD's production runs do, instead of following them (LIPAD_DUST = DISCARD)
      integer(I4B) :: collision_kernel     = LIPAD_KERNEL_PHYSICAL
         !! Collision kernel of the tracers (LIPAD_COLLISION_KERNEL): LIPAD_KERNEL_PHYSICAL, or the test kernel
         !! LIPAD_KERNEL_PRODUCT
      real(DP)     :: kernel_gamma         = -1.0_DP
         !! Rate coefficient gamma of the product kernel, per unit time (LIPAD_KERNEL_GAMMA)
      real(DP)     :: kernel_mass0         = -1.0_DP
         !! Mass unit m0 of the product kernel (LIPAD_KERNEL_MASS0)
      logical      :: lmigration           = .true.
         !! Planetesimal-driven migration of sub-embryos (LIPAD_MIGRATION; LIPAD's lmigr)
      real(DP)     :: migration_dt         = -1.0_DP
         !! Time between evaluations of the migration rates of sub-embryos (LIPAD_MIGRATION_DT; LIPAD's dtmigr)
      real(DP)     :: migration_nhill      = 7.0_DP
         !! Size of the encounters, in Hill radii, from which the migration is found (LIPAD_MIGRATION_NHILL; LIPAD's ArnldK)
      integer(I4B) :: migration_navg       = 15
         !! Number of evaluations the migration rate is averaged over (LIPAD_MIGRATION_NAVG; LIPAD's nde)
      real(DP)     :: migration_tnext      = -huge(1.0_DP)
         !! Time of the next evaluation of the migration rates (LIPAD_MIGRATION_TNEXT). Set when a run starts and written to
         !! every parameter file the run writes
      logical      :: lemfrag              = .false.
         !! Collisions between embryos and sub-embryos, and of tracers with them, can fragment or bounce instead of always
         !! merging (LIPAD_EMBRYO_FRAGMENTATION; LIPAD's lemfrag)
      real(DP)     :: emfrag_gmmax         = -1.0_DP
         !! G * mass above which a body always merges in a collision (LIPAD_EMFRAG_GMMAX; LIPAD's mmaxfrac)
      real(DP)     :: emfrag_rhill         = 0.1_DP
         !! A colliding pair that is bound, with an apocenter separation below this fraction of the mutual Hill radius,
         !! always merges (LIPAD_EMFRAG_RHILL; LIPAD's rhfrac)
      real(DP), dimension(2) :: emfrag_restitution = [1.0_DP, 1.0_DP]
         !! Coefficients of restitution of a bounce, along the line of centers and across it (LIPAD_EMFRAG_RESTITUTION_N
         !! and LIPAD_EMFRAG_RESTITUTION_T; LIPAD's coefrest)
      logical      :: lemfrag_generate     = .true.
         !! Turn the mass ejected in a collision into new tracers (LIPAD_EMFRAG_GENERATE; LIPAD's lemgenfrag). If false, the
         !! impactor alone carries the ejecta away
      real(DP)     :: emfrag_vfrag         = 0.0_DP
         !! Dispersion of the velocities of generated tracers about the impactor's, in units of the circular speed
         !! (LIPAD_EMFRAG_VFRAG; LIPAD's fvfrag)
   contains
      procedure :: read_param   => lipad_util_read_param
         !! Reads the LIPAD_* keys of the parameter file
      procedure :: set_defaults => lipad_util_set_defaults_param
         !! Fills unset values with physical defaults converted to the simulation's units
      procedure :: gas_factor   => lipad_util_gas_factor_param
         !! Factor by which the gas density has decayed at a given time
   end type lipad_parameters


   !> LIPAD massive body class. Embryos, sub-embryos, tracers, and dust all live in this one structure-of-arrays,
   !> distinguished by lipad_class rather than by their position in a mass-sorted array.
   type, extends(symba_pl) :: lipad_pl
      integer(I4B), dimension(:), allocatable :: lipad_class
         !! Class of each body (LIPAD_CLASS_EMBRYO, LIPAD_CLASS_SUBEMBRYO, LIPAD_CLASS_TRACER, or LIPAD_CLASS_DUST)
      real(DP),     dimension(:), allocatable :: mass_ps
         !! Mass of one constituent planetesimal (units MU). Equal to mass for embryos and sub-embryos
      real(DP),     dimension(:), allocatable :: mass_ps_comp
         !! Running Kahan compensation for mass_ps. Many collisions each change a planetesimal's mass by a tiny fraction,
         !! and LIPAD stored sizes in quad precision to keep those changes. Compensated summation keeps them in double
         !! precision
      real(DP),     dimension(:), allocatable :: radius_ps
         !! Radius of one constituent planetesimal (units DU), derived from mass_ps and density
      integer(I4B), dimension(:), allocatable :: drag_regime
         !! How gas drag is integrated for each body (LIPAD_DRAG_SPLIT, LIPAD_DRAG_SUBCYCLE, or LIPAD_DRAG_TERMINAL), set at 
         !! each statistical step from the body's stopping time
      real(DP),     dimension(:), allocatable :: tstop
         !! Stopping time of each tracer's planetesimals in the gas at its current position and velocity (LIPAD's tstopg),
         !! updated before each build of the disk field; huge where there is no gas or LIPAD_SHORT_TSTOP is off
      real(DP),     dimension(:), allocatable :: lz_pending
         !! z angular momentum that a sub-embryo did not receive from the pebbles it accreted, released a little at each
         !! statistical step (lipad_gas_pebble_lz_kick_system; LIPAD's lzbmiss)
      real(DP),     dimension(:), allocatable :: dust_growth
         !! Factor by which the mass a tracer stands for has grown by sweeping up dust since it was last split (LIPAD's
         !! fracdm); at 2 or more the tracer is split
      real(DP),     dimension(:), allocatable :: mxfer_frac
         !! Mass transfer: mass the tracer's planetesimals stand for, in units of the tracer's mass, after their growth by
         !! sweeping up planetesimals at least two size bins smaller since the tracer last took part in a transfer (LIPAD's
         !! fracm); at 2 or more, tracers of those bins are turned into copies
      real(DP),   dimension(:,:), allocatable :: mxfer_dm
         !! Mass transfer: mass accreted from each size bin, (LIPAD_NBIN_S, n), in units of the tracer's mass (LIPAD's delm),
         !! which weights the size bins the copies are taken from
      integer(I4B), dimension(:), allocatable :: migr_count
         !! Number of migration rates of a sub-embryo kept in migr_dadt since its history was last reset (LIPAD's ide and
         !! lde1st). Kept below twice the length of the history
      real(DP),     dimension(:), allocatable :: migr_accel
         !! Tangential acceleration that drives a sub-embryo's planetesimal-driven migration (LIPAD's dvelm)
      real(DP),   dimension(:,:), allocatable :: migr_dadt
         !! Recent rates of change of a sub-embryo's semimajor axis, (LIPAD_MIGRATION_NAVG, n), used circularly (LIPAD's dadt)
      integer(I4B), dimension(:), allocatable :: emfrag_partner
         !! Embryo fragmentation: id of the target that this body, the impactor of a bounce, will exchange mass with once 
         !! the two have separated, or 0. The exchange is kept by the impactor alone, so a target can have several
         !! (LIPAD's iefid)
      real(DP),     dimension(:), allocatable :: emfrag_mass
         !! Mass the impactor carries away in the pending exchange, the ejecta (LIPAD's efmass)
      real(DP),     dimension(:), allocatable :: emfrag_radius_ps
         !! Planetesimal radius the impactor gets if it ends as a tracer, or less than zero (LIPAD's efrsm16)
      real(DP),     dimension(:), allocatable :: emfrag_q
         !! Ratio of the specific impact energy to Q*_D of the bounce, which sets the sizes of generated tracers (LIPAD's 
         !! efratq)
      real(DP)                                :: GMEMBRYO = 0.0_DP
         !! G*mass threshold for a full embryo, copied from lipad_parameters at initialization. Bodies between GMTINY and 
         !! GMEMBRYO are sub-embryos, which feel no force from tracers, and pull on tracers only during close encounters. 
         !! The default of zero makes every body above GMTINY a full embryo, which gives the same forces as plain SyMBA
      integer(I4B)                            :: id_ledger_encounter = 0
         !! Ledger entry ("subembryo_encounters") of the one-way pull of sub-embryos on tracers in close encounters, or 0
      type(lipad_flow_field)                  :: flow
         !! Mean flow of the disk field, for the Bondi capture of pebbles in the N-body collision test
   contains
      procedure :: drift             => lipad_gas_drift_pl
         !! Kepler drift, with gas drag for bodies whose stopping time is shorter than the statistical step
      procedure :: accel_int         => lipad_kick_getacch_int_pl
         !! Direct pairwise accelerations, skipping sub-embryo-tracer and tracer-tracer pairs
      procedure :: get_nembryo       => lipad_kick_get_nembryo
         !! Number of full embryos, which lead the mass-sorted body arrays
      procedure :: collision_radius  => lipad_util_collision_radius
      procedure :: shell_radius      => lipad_util_shell_radius
         !! Tracers collide at the radius of one of their planetesimals rather than at the superparticle radius
      procedure :: bondi_radius      => lipad_util_bondi_radius
         !! Gas-assisted capture radius of a pebble tracer by an embryo or sub-embryo (LIPAD_BONDI)
      procedure :: encounter_pair_gm => lipad_kick_encounter_pair_gm
         !! In close encounters, a sub-embryo pulls a tracer but feels no pull from it, as in LIPAD
      procedure :: classify          => lipad_util_classify_pl
         !! Assigns each body its LIPAD class from its mass and planetesimal size
      procedure :: get_nplanetesimal => lipad_util_get_nplanetesimal_pl
         !! Number of planetesimals each body represents
      procedure :: add_mass_ps       => lipad_util_add_mass_ps_pl
         !! Adds mass to the planetesimals of one body with compensated summation, and updates their radius
      procedure :: set_radius_ps     => lipad_util_set_radius_ps_pl
         !! Recomputes the planetesimal radius from the planetesimal mass and density
      procedure :: xv2aei            => lipad_util_xv2aei_pl
         !! Updates the semimajor axis, eccentricity, and inclination of tracers and dust, the only elements the disk field 
         !! needs
      procedure :: setup             => lipad_util_setup_pl
         !! Constructor method - Allocates space for the input number of bodies
      procedure :: dealloc           => lipad_util_dealloc_pl
         !! Deallocates all allocatable arrays
      procedure :: append            => lipad_util_append_pl
         !! Appends elements from one structure to another
      procedure :: fill              => lipad_util_fill_pl
         !! "Fills" bodies from one object into another depending on the results of a mask (uses the UNPACK intrinsic)
      procedure :: resize            => lipad_util_resize_pl
         !! Checks the current size of a LIPAD body against the requested size and resizes it if it is too small
      procedure :: sort              => lipad_util_sort_pl
         !! Sorts body arrays by a sortable component
      procedure :: rearrange         => lipad_util_sort_rearrange_pl
         !! Rearranges the order of array elements of body based on an input index array. Used in sorting methods
      procedure :: rearray           => lipad_util_rearray_pl
         !! Removes discarded bodies and adds new ones, and marks the disk field as out of date
      procedure :: spill             => lipad_util_spill_pl
         !! "Spills" bodies from one object to another depending on the results of a mask (uses the PACK intrinsic)
      procedure :: nextra_state      => lipad_util_nextra_state_pl
         !! LIPAD saves each body's planetesimal mass and radius in pl_states.arrows
      procedure :: extra_state_name  => lipad_util_extra_state_name_pl
         !! Column names: mass_ps and radius_ps
      procedure :: get_extra_state   => lipad_util_get_extra_state_pl
         !! Planetesimal mass or radius of one body
      procedure :: set_extra_state   => lipad_util_set_extra_state_pl
         !! Sets the planetesimal mass or radius of a range of bodies
   end type lipad_pl


   !> The grid of the particle-mesh (PM) self-gravity of the tracer disk: the annuli of the disk field, evenly spaced in
   !> u = ln r, and the Green's function of the axisymmetric convolution (lipad_pm.f90)
   type :: lipad_pm_grid
      integer(I4B) :: n = 0
         !! Number of annuli
      integer(I4B) :: nphi = 0
         !! Number of cells around a ring in the Green's function
      real(DP)     :: uin = 0.0_DP
         !! ln r of the inner edge of the grid
      real(DP)     :: du = 0.0_DP
         !! Width of the annuli in ln r
      real(DP), dimension(:), allocatable :: ucent
         !! ln r of the annulus centers, indexed 0:n+1 (the two outside the grid extrapolated)
      real(DP), dimension(:), allocatable :: po
         !! Radius of the annulus centers
      real(DP), dimension(:), allocatable :: scale
         !! Reduced mass of an annulus per unit G * mass in it (Levison, Duncan & Thommes 2012, Equation 23)
      real(DP), dimension(:), allocatable :: sqrpoi
         !! 1 / sqrt(po), which turns the reduced potential into the potential
      real(DP), dimension(:), allocatable :: gt
         !! Green's function at separations of 0 to n - 1 annuli
      real(DP), dimension(:), allocatable :: pot_field
         !! Potential of the tracers alone at the annulus centers, found by the last self-gravity kick, which sets the mean
         !! flow of dynamical friction on tracers
      logical      :: lfield = .false.
         !! .true. once pot_field has been found
   end type lipad_pm_grid


   !> The statistical state of the planetesimal disk on a grid of annuli (index ir) and planetesimal sizes (index is).
   !> Each tracer is spread over the annuli its orbit crosses, weighted by the time it spends in each, so the field is
   !> rebuilt from the current tracer orbits alone.
   type, extends(base_object) :: lipad_disk
      integer(I4B) :: nbin_r = 0
         !! Number of annuli
      integer(I4B) :: nbin_s = 0
         !! Number of planetesimal size bins
      real(DP),     dimension(:),   allocatable :: r_edge
         !! Annulus edges, indexed 0:nbin_r
      real(DP),     dimension(:),   allocatable :: r_center
         !! Geometric center of each annulus
      real(DP),     dimension(:),   allocatable :: area
         !! Area of each annulus
      real(DP),     dimension(:),   allocatable :: s_edge
         !! Size-bin edges, indexed 0:nbin_s
      real(DP)     :: ln_r_min = 0.0_DP
         !! Natural log of the inner edge of the annulus grid
      real(DP)     :: dlnr_inv = 0.0_DP
         !! Inverse of the logarithmic annulus width
      real(DP)     :: ln_s_min = 0.0_DP
         !! Natural log of the lower edge of the size grid
      real(DP)     :: dlns_inv = 0.0_DP
         !! Inverse of the logarithmic size-bin width
      integer(I4B) :: ir_used_lo = 1
         !! First annulus that may hold nonzero field values. Annuli outside ir_used_lo:ir_used_hi are zero, so reset and 
         !! finalize work only on the annuli that tracers actually reach
      integer(I4B) :: ir_used_hi = 0
         !! Last annulus that may hold nonzero field values
      integer(I4B) :: is_used_lo = 1
         !! First size bin that may hold nonzero field values
      integer(I4B) :: is_used_hi = 0
         !! Last size bin that may hold nonzero field values
      real(DP),     dimension(:,:), allocatable :: number
         !! Number of planetesimals in each (annulus, size) cell
      real(DP),     dimension(:,:), allocatable :: Gmass
         !! G * total mass in each cell
      real(DP),     dimension(:,:), allocatable :: radius_mean
         !! Number-weighted mean planetesimal radius, <s>
      real(DP),     dimension(:,:), allocatable :: radius2_mean
         !! Number-weighted mean square planetesimal radius, <s**2>
      real(DP),     dimension(:,:), allocatable :: e_rms
         !! Mass-weighted rms eccentricity
      real(DP),     dimension(:,:), allocatable :: inc_rms
         !! Mass-weighted rms inclination
      real(DP),     dimension(:,:), allocatable :: scale_height
         !! Gaussian vertical scale height of the population
      real(DP),     dimension(:,:), allocatable :: n0
         !! Midplane number density
      integer(I4B), dimension(:,:), allocatable :: ntracer
         !! Number of distinct tracers contributing to each cell (a measure of how well the cell is resolved)
      real(DP),     dimension(:,:), allocatable :: taus_mean
         !! Number-weighted mean Stokes number Omega t_s (LIPAD's tausm). Huge unless LIPAD_SHORT_TSTOP is on
      real(DP),     dimension(:,:), allocatable :: vr_mean
         !! Number-weighted mean radial velocity (LIPAD's vpom)
      real(DP),     dimension(:,:), allocatable :: vz_mean
         !! Number-weighted mean of the vertical velocity times the sign of z, negative for settling (LIPAD's vzm)
      real(DP),     dimension(:,:), allocatable :: eta_mean
         !! Number-weighted mean of (v_phi - v_c) / v_c, the fractional departure from circular speed (LIPAD's etam)
      real(DP),     dimension(:,:), allocatable :: z_mean
         !! Number-weighted mean of |z| (LIPAD's zm); the scale height of size bins that move with the gas
      real(DP),     dimension(:,:), allocatable :: vdisp
         !! One-dimensional velocity dispersion about the mean flow, from the radial and vertical velocities (LIPAD's
         !! vdisp1d)
      logical      :: lflow = .false.
         !! .true. if the mean-flow arrays were filled by the last build
      real(DP)     :: taus_cut = 1.0_DP
         !! Largest mean Stokes number of a cell that moves with the gas, as given to the last build
      integer(I4B), dimension(:),   allocatable :: cell_start
         !! Members of cell (ir, is), with cell index c = (is - 1) * nbin_r + ir, are member(cell_start(c):cell_start(c+1)-1)
      integer(I4B), dimension(:),   allocatable :: member
         !! Index (in pl) of each tracer whose orbit crosses a cell, grouped by cell
      real(DP),     dimension(:),   allocatable :: member_frac
         !! Fraction of the member's orbital period spent in the cell's annulus
      integer(I4B)                              :: nmember = 0
         !! Number of (tracer, cell) memberships
      real(DP),     dimension(:,:), allocatable :: bmin_iso
         !! Smallest impact parameter for encounters within the population of a cell: the mean radial spacing of its
         !! planetesimals less their radial excursions (Levison, Duncan & Thommes 2012, Eq. 13), never negative
      logical,      dimension(:,:), allocatable :: liso
         !! .true. if the planetesimals of a cell, with those of all larger sizes, are isolated: too far apart to cross
         !! orbits (Eq. 12)
   contains
      procedure :: setup   => lipad_disk_setup
         !! Builds the annulus and size grids and allocates the field arrays
      procedure :: dealloc => lipad_disk_dealloc
         !! Deallocates all allocatable arrays
      procedure :: reset   => lipad_disk_reset
         !! Zeros the accumulated field
      procedure :: build   => lipad_disk_build
         !! Rebuilds the field from the current tracer orbits
      procedure :: coupled => lipad_disk_coupled
         !! .true. if the planetesimals of a cell move with the gas (LIPAD_SHORT_TSTOP)
      procedure :: bin_r   => lipad_disk_bin_r
         !! Annulus index of a heliocentric distance (0 if off the grid)
      procedure :: bin_s   => lipad_disk_bin_s
         !! Size-bin index of a planetesimal radius (clamped to the grid)
      procedure :: cell    => lipad_disk_cell
         !! Index of the cell (ir, is) in the member lists
      procedure :: find_isolation => lipad_disk_find_isolation
         !! Applies the isolation criterion to each cell of the field
   end type lipad_disk


   !> SyMBA-LIPAD nbody system
   type, extends(symba_nbody_system) :: lipad_nbody_system
      type(lipad_parameters)         :: lipad_param
         !! LIPAD-specific run configuration
      class(lipad_disk), allocatable :: disk
         !! Statistical state of the planetesimal disk
      integer(I4B)                   :: istat_step = 0
         !! Number of N-body steps taken since the last statistical step
      logical                        :: lfield_current = .false.
         !! .true. while the disk field, orbital elements, and classes reflect the current state of the bodies. Cleared by 
         !! every N-body step, and must be cleared by any statistical operator that changes the tracers
      logical                        :: lpromote_warned = .false.
         !! .true. once the warning that a tracer is too light to be promoted has been written
      logical                        :: lpromoted = .false.
         !! .true. if tracers were promoted in the current statistical half step
      type(lipad_pm_grid)            :: pm
         !! Grid and Green's function of the particle-mesh self-gravity of the tracer disk (built when first needed)
      integer(I4B)                   :: stat_phase = 0
         !! 0 for the half step that opens a block of N-body steps, 1 for the one that closes it. With the time, it names the
         !! statistical half step in the counter of the random number generator
      real(DP), dimension(:), allocatable :: gen_t
         !! Times of the entries of the generation file
      real(DP), dimension(:), allocatable :: gen_radius_ps
         !! Planetesimal radii of the entries of the generation file
      real(DP), dimension(:,:), allocatable :: gen_rv
         !! Heliocentric positions and velocities (6, n) of the entries of the generation file
      real(DP), dimension(:), allocatable :: dust_reservoir
         !! Mass of dust in each annulus of the disk grid (LIPAD's mdustf; LIPAD_DUST_RESERVOIR in restart files)
      integer(I4B), dimension(:), allocatable :: gen_cancel
         !! Number of entries of the generation file still to come in each annulus that are cancelled, because their mass
         !! was swept up as dust and has gone into copies of tracers (LIPAD's lkillgen; LIPAD_GEN_CANCEL in restart files)
      real(DP), dimension(:), allocatable :: turb_sqrt_diff
         !! Square root of the diffusion coefficient of the shear turbulence in each annulus of the disk field, or -1 where
         !! there is none (LIPAD_TURB_SHEAR; LIPAD's sqrcapdg). Found with the disk field
      logical                        :: lemfrag_reclassify = .false.
         !! .true. after a collision has turned embryos or sub-embryos into tracers in place, which the next
         !! lipad_emfrag_update_system reclassifies
   contains
      procedure :: dealloc    => lipad_util_dealloc_system
         !! Deallocates all allocatables
      procedure :: initialize => lipad_util_setup_initialize_system
         !! Performs LIPAD-specific initialization steps
      procedure :: step_orbits => lipad_step_orbits
         !! Advance the orbits of the LIPAD nbody system by one N-body step, applying the statistical operator as needed
      procedure :: stat_step  => lipad_step_statistical_system
         !! Apply the statistical (sub-grid) operator over a time interval
      procedure :: gas_drag   => lipad_gas_drag_system
         !! Apply aerodynamic gas drag over a time interval and book its work in the energy ledger
      procedure :: set_drag_regimes => lipad_gas_set_drag_regimes_system
         !! Chooses how gas drag is integrated for each body from its stopping time
      procedure :: stopping_times   => lipad_gas_stopping_times_system
         !! Finds the stopping time of each tracer's planetesimals (LIPAD_SHORT_TSTOP)
      procedure :: pebble_lz_kick   => lipad_gas_pebble_lz_kick_system
         !! Releases part of the angular momentum that sub-embryos did not receive from the pebbles they accreted
      procedure :: read_gen         => lipad_gen_read_system
         !! Reads the generation file (LIPAD_GEN_FILE)
      procedure :: generate         => lipad_gen_tracers_system
         !! Adds the tracers of the generation file whose time has come
      procedure :: dust_sweep       => lipad_gas_dust_sweep_system
         !! Pebbles sweep up dust from the reservoir
      procedure :: dust_split       => lipad_gen_dust_split_system
         !! Splits tracers that have doubled their mass with dust
      procedure :: store_dust       => lipad_gen_store_dust_system
         !! Keeps the dust reservoir with the LIPAD_* keys written to restart files
      procedure :: turbulence_field => lipad_gas_turbulence_field_system
         !! Finds the strength of the shear turbulence in each annulus of the disk field (LIPAD_TURB_SHEAR)
      procedure :: turbulence_kick  => lipad_gas_turbulence_kick_system
         !! Turbulent velocity kicks on tracers whose drag acts in the statistical step (LIPAD_TURBULENCE)
      procedure :: set_flow         => lipad_util_set_flow_system
         !! Copies the mean flow of the disk field to the massive bodies, for the Bondi capture of pebbles
      procedure :: find_gaps  => lipad_gas_find_gaps_system
         !! Finds the gaps that massive bodies open in the gas disk
      procedure :: type1      => lipad_gas_type1_system
         !! Apply Type I migration and eccentricity and inclination damping by the gas disk over a time interval
      procedure :: discard_dust => lipad_util_discard_dust_system
         !! Removes dust tracers (LIPAD_DUST = DISCARD) and books what they carried in the energy ledger
      procedure :: promote      => lipad_util_promote_system
         !! Promotes to sub-embryos the tracers whose planetesimals have grown to the tracer's whole mass
      procedure :: collisional_damping => lipad_collide_damping_system
         !! Statistical collisions of tracers: damping of random velocities, growth and fragmentation
      procedure :: mass_transfer => lipad_collide_mass_transfer_system
         !! Turns tracers of small size bins into copies of tracers that have grown by sweeping up their planetesimals
      procedure :: coagulate_product => lipad_collide_product_kernel_system
         !! Growth of tracers' planetesimals under the product test kernel (LIPAD_COLLISION_KERNEL = PRODUCT)
      procedure :: viscous_stirring => lipad_stir_viscous_system
         !! Excites the random velocities of tracers through statistical gravitational encounters with larger planetesimals
      procedure :: dynamical_friction => lipad_dynfric_system
         !! Decelerates tracers and sub-embryos relative to the planetesimals of smaller sizes around them
      procedure :: migrate => lipad_migrate_system
         !! Planetesimal-driven migration of sub-embryos, from statistical encounters with the planetesimals of the tracers
      procedure :: self_gravity => lipad_pm_kick_system
         !! Radial self-gravity of the tracer disk on tracers and sub-embryos, by the particle-mesh method
      procedure :: apply_kicks => lipad_util_apply_kicks_system
         !! Adds velocity changes to bodies and books the change in energy and angular momentum to a ledger entry
      procedure :: generate_collision => lipad_util_generate_collision_system
         !! Resolves a collision: tracers always merge, and a sub-embryo keeps its velocity when it accretes one
      procedure :: emfrag_collide => lipad_emfrag_collide_system
         !! Embryo fragmentation: decides whether a colliding pair merges, bounces, or is disrupted, and does the latter two
      procedure :: emfrag_update => lipad_emfrag_update_system
         !! Embryo fragmentation: exchanges the mass of bounced pairs once they have separated, and generates tracers
      procedure :: rng_counter => lipad_util_rng_counter_system
         !! Counter word that names the current statistical half step for the random number generator
      procedure :: register_ledger_entries => lipad_util_register_ledger_entries_system
         !! Registers the ledger entries of a SyMBA run plus those of the active LIPAD processes
   end type lipad_nbody_system


   interface
      module subroutine lipad_parts(nbody_system, sys, cb, pl, tp, plpl_encounter, pltp_encounter)
         implicit none
         class(base_nbody_system), target, intent(inout) :: nbody_system
            !! The system, of any type
         class(lipad_nbody_system), pointer, optional, intent(out) :: sys
            !! The system, as its own type
         class(symba_cb),           pointer, optional, intent(out) :: cb
            !! The central body
         class(lipad_pl),           pointer, optional, intent(out) :: pl
            !! The massive bodies
         class(symba_tp),           pointer, optional, intent(out) :: tp
            !! The test particles
         class(symba_list_plpl),    pointer, optional, intent(out) :: plpl_encounter
            !! The pl-pl encounter list
         class(symba_list_pltp),    pointer, optional, intent(out) :: pltp_encounter
            !! The pl-tp encounter list
      end subroutine lipad_parts
   end interface

   interface
      module subroutine lipad_kick_getacch_int_pl(self, param)
         implicit none
         class(lipad_pl),            intent(inout) :: self  
            !! LIPAD massive body object
         class(swiftest_parameters), intent(inout) :: param 
            !! Current Swiftest run configuration parameters
      end subroutine lipad_kick_getacch_int_pl

      pure module subroutine lipad_kick_encounter_pair_gm(self, i, j, Gm_on_i, Gm_on_j, id)
         implicit none
         class(lipad_pl), intent(in)  :: self
            !! LIPAD massive body object
         integer(I4B),    intent(in)  :: i, j
            !! Indices of the pair of bodies
         real(DP),        intent(out) :: Gm_on_i
            !! G*mass whose attraction body i feels from body j
         real(DP),        intent(out) :: Gm_on_j
            !! G*mass whose attraction body j feels from body i
         integer(I4B),    intent(out) :: id
            !! Ledger entry to book the pair's force to if it is not conservative, or 0
      end subroutine lipad_kick_encounter_pair_gm

      pure module function lipad_kick_get_nembryo(self) result(nemb)
         implicit none
         class(lipad_pl), intent(in) :: self 
            !! LIPAD massive body object
         integer(I4B)                :: nemb 
            !! Number of full embryos
      end function lipad_kick_get_nembryo

      pure module function lipad_util_shell_radius(self, i) result(r)
         implicit none
         class(lipad_pl), intent(in) :: self
            !! LIPAD massive body object
         integer(I4B),    intent(in) :: i
            !! Index of the body
         real(DP)                    :: r
            !! The body's share of the outermost encounter radius of a pair
      end function lipad_util_shell_radius

      pure module function lipad_util_collision_radius(self, i, j) result(rlim)
         implicit none
         class(lipad_pl), intent(in) :: self 
            !! LIPAD massive body object
         integer(I4B),    intent(in) :: i, j 
            !! Indices of the pair of bodies
         real(DP)                    :: rlim 
            !! Separation at which the pair is considered to collide
      end function lipad_util_collision_radius

      pure module subroutine lipad_util_bondi_radius(self, i, j, rcap, latm)
         implicit none
         class(lipad_pl), intent(in)  :: self
            !! LIPAD massive body object
         integer(I4B),    intent(in)  :: i, j
            !! Indices of the pair of bodies: one embryo or sub-embryo and one tracer, in either order
         logical,         intent(out) :: latm
            !! .true. if the capture radius exceeds the geometric collision radius of the pair
         real(DP),        intent(out) :: rcap
            !! Capture radius, or the geometric collision radius when the pair is not an embryo and a tracer
      end subroutine lipad_util_bondi_radius

      module subroutine lipad_util_set_flow_system(self)
         implicit none
         class(lipad_nbody_system), target, intent(inout) :: self
            !! LIPAD nbody system object
      end subroutine lipad_util_set_flow_system

      module subroutine lipad_util_read_param(self, param)
         implicit none
         class(lipad_parameters),    intent(inout) :: self
            !! LIPAD parameters
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parameters (holds the LIPAD_* keys of the parameter file)
      end subroutine lipad_util_read_param

      pure module function lipad_util_gas_factor_param(self, t) result(fac)
         implicit none
         class(lipad_parameters), intent(in) :: self
            !! LIPAD parameters
         real(DP),                intent(in) :: t
            !! Simulation time
         real(DP)                            :: fac
            !! Gas density at time t relative to its initial value
      end function lipad_util_gas_factor_param

      module subroutine lipad_util_register_ledger_entries_system(self, param)
         implicit none
         class(lipad_nbody_system),  target, intent(inout) :: self
            !! LIPAD nbody system object
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parameters
      end subroutine lipad_util_register_ledger_entries_system

      module subroutine lipad_gas_set_drag_regimes_system(self, param, t)
         implicit none
         class(lipad_nbody_system),  target, intent(inout) :: self
            !! LIPAD nbody system object
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: t
            !! Simulation time
      end subroutine lipad_gas_set_drag_regimes_system

      module subroutine lipad_gas_stopping_times_system(self, param, t)
         implicit none
         class(lipad_nbody_system),  target, intent(inout) :: self
            !! LIPAD nbody system object
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: t
            !! Simulation time
      end subroutine lipad_gas_stopping_times_system

      module subroutine lipad_gas_dust_sweep_system(self, param, t, dt)
         implicit none
         class(lipad_nbody_system),  target, intent(inout) :: self
            !! LIPAD nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: t
            !! Simulation time
         real(DP),                   intent(in)    :: dt
            !! Step
      end subroutine lipad_gas_dust_sweep_system

      module subroutine lipad_gen_dust_split_system(self, param, t)
         implicit none
         class(lipad_nbody_system),  target, intent(inout) :: self
            !! LIPAD nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: t
            !! Simulation time
      end subroutine lipad_gen_dust_split_system

      module subroutine lipad_gen_store_dust_system(self, param)
         implicit none
         class(lipad_nbody_system),  target, intent(in)    :: self
            !! LIPAD nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
      end subroutine lipad_gen_store_dust_system

      module subroutine lipad_gen_read_system(self, param)
         implicit none
         class(lipad_nbody_system),  target, intent(inout) :: self
            !! LIPAD nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
      end subroutine lipad_gen_read_system

      module subroutine lipad_gen_tracers_system(self, param, t)
         implicit none
         class(lipad_nbody_system),  target, intent(inout) :: self
            !! LIPAD nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: t
            !! Simulation time
      end subroutine lipad_gen_tracers_system

      module subroutine lipad_gas_turbulence_field_system(self, param, t)
         implicit none
         class(lipad_nbody_system),  target, intent(inout) :: self
            !! LIPAD nbody system object
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: t
            !! Simulation time
      end subroutine lipad_gas_turbulence_field_system

      module subroutine lipad_gas_turbulence_kick_system(self, param, t, dt)
         implicit none
         class(lipad_nbody_system),  target, intent(inout) :: self
            !! LIPAD nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: t
            !! Simulation time
         real(DP),                   intent(in)    :: dt
            !! Time interval
      end subroutine lipad_gas_turbulence_kick_system

      module subroutine lipad_gas_pebble_lz_kick_system(self, param, dt)
         implicit none
         class(lipad_nbody_system),  target, intent(inout) :: self
            !! LIPAD nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: dt
            !! Time interval
      end subroutine lipad_gas_pebble_lz_kick_system

      pure module subroutine lipad_gas_flow(lp, GMcb, fac, rh, vh, s, rho_p, tstop, vphi, vr)
         implicit none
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
            !! Stopping time (huge where there is no gas)
         real(DP),                  intent(out) :: vphi, vr
            !! Azimuthal and radial velocity of the steady drift of such bodies in the gas
      end subroutine lipad_gas_flow

      pure module subroutine lipad_gas_bin_flow(lp, GMcb, fac, rcyl, hvel2, vvel2, s, rho_p, vphi, vr)
         implicit none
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
      end subroutine lipad_gas_bin_flow

      module subroutine lipad_gas_drift_pl(self, nbody_system, param, dt)
         implicit none
         class(lipad_pl),              intent(inout) :: self
            !! LIPAD massive body object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: dt
            !! Stepsize
      end subroutine lipad_gas_drift_pl

      pure module subroutine lipad_collide_bondi_radius_tracer(disk, ir, k, GMcb, rcyl, vr, vp, vz, z, Gm_t, s_t, wenc, &
                                                               rcap, latm)
         implicit none
         class(lipad_disk), intent(in)    :: disk
            !! Disk field, with its mean flow
         integer(I4B),      intent(in)    :: ir, k
            !! Annulus of the target and size bin of the impactors
         real(DP),          intent(in)    :: GMcb
            !! G * mass of the central body
         real(DP),          intent(in)    :: rcyl, vr, vp, vz, z
            !! Target's distance from the axis, cylindrical velocity components and height
         real(DP),          intent(in)    :: Gm_t, s_t
            !! G * mass and radius of the target planetesimal
         real(DP),          intent(inout) :: wenc
            !! Encounter speed with the size bin; on return, the one measured from the bin's mean flow if it moves with gas
         real(DP),          intent(out)   :: rcap
            !! Capture radius, at least s_t
         logical,           intent(out)   :: latm
            !! .true. if the capture radius exceeds s_t (a gas-assisted capture: perfect sticking)
      end subroutine lipad_collide_bondi_radius_tracer

      module subroutine lipad_collide_damping_system(self, param, t, dt)
         implicit none
         class(lipad_nbody_system),  target, intent(inout) :: self
            !! LIPAD nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: t
            !! Simulation time
         real(DP),                   intent(in)    :: dt
            !! Time interval covered by this application of the operator
      end subroutine lipad_collide_damping_system

      module subroutine lipad_collide_mass_transfer_system(self, param, t)
         implicit none
         class(lipad_nbody_system),  target, intent(inout) :: self
            !! LIPAD nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: t
            !! Simulation time
      end subroutine lipad_collide_mass_transfer_system

      module subroutine lipad_collide_product_kernel_system(self, param, t, dt)
         implicit none
         class(lipad_nbody_system),  target, intent(inout) :: self
            !! LIPAD nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: t
            !! Simulation time
         real(DP),                   intent(in)    :: dt
            !! Time interval covered by this application of the operator
      end subroutine lipad_collide_product_kernel_system

      module function lipad_collide_draw_interloper(disk, pl, cell, i, s_t, rcyl, zabs, sini, u) result(j)
         implicit none
         class(lipad_disk),      intent(in) :: disk
            !! LIPAD disk field object
         class(lipad_pl),        intent(in) :: pl
            !! LIPAD massive body object
         integer(I4B),           intent(in) :: cell
            !! Disk cell to draw from
         integer(I4B),           intent(in) :: i
            !! Index of the target
         real(DP),               intent(in) :: s_t
            !! Planetesimal radius of the target
         real(DP),               intent(in) :: rcyl
            !! Cylindrical distance of the target from the central body
         real(DP),               intent(in) :: zabs
            !! Height of the target above or below the midplane
         real(DP), dimension(:), intent(in) :: sini
            !! Sine of the inclination of each body
         real(DP),               intent(in) :: u
            !! Uniform deviate in (0, 1)
         integer(I4B)                       :: j
            !! Index of the chosen tracer, or 0 if no other member can meet the target
      end function lipad_collide_draw_interloper

      module subroutine lipad_collide_interloper_table(disk, pl, cell, i, s_t, rcyl, zabs, sini, cumw, jmem, n)
         implicit none
         class(lipad_disk),                        intent(in)    :: disk
            !! LIPAD disk field object
         class(lipad_pl),                          intent(in)    :: pl
            !! LIPAD massive body object
         integer(I4B),                             intent(in)    :: cell
            !! Disk cell to draw from
         integer(I4B),                             intent(in)    :: i
            !! Index of the target
         real(DP),                                 intent(in)    :: s_t
            !! Planetesimal radius of the target
         real(DP),                                 intent(in)    :: rcyl
            !! Cylindrical distance of the target from the central body
         real(DP),                                 intent(in)    :: zabs
            !! Height of the target above or below the midplane
         real(DP),     dimension(:),               intent(in)    :: sini
            !! Sine of the inclination of each body
         real(DP),     dimension(:), allocatable,  intent(inout) :: cumw
            !! Running sum of the weights of the members that can meet the target
         integer(I4B), dimension(:), allocatable,  intent(inout) :: jmem
            !! Index of the tracer of each entry of cumw
         integer(I4B),                             intent(out)   :: n
            !! Number of entries in the table (0 if no other member can meet the target)
      end subroutine lipad_collide_interloper_table

      pure module function lipad_collide_interloper_pick(cumw, jmem, n, u) result(j)
         implicit none
         real(DP),     dimension(:), intent(in) :: cumw
            !! Running sum of the weights of the members that can meet the target
         integer(I4B), dimension(:), intent(in) :: jmem
            !! Index of the tracer of each entry of cumw
         integer(I4B),               intent(in) :: n
            !! Number of entries in the table
         real(DP),                   intent(in) :: u
            !! Uniform deviate in (0, 1)
         integer(I4B)                           :: j
            !! Index of the chosen tracer, or 0 if the table is empty
      end function lipad_collide_interloper_pick

      pure module function lipad_collide_interloper_velocity(GMcb, rj, vj, cphi, sphi, rcyl, z, sini_j, lupward) &
                                                            result(vimp)
         implicit none
         real(DP),                  intent(in) :: GMcb
            !! G * mass of the central body
         real(DP), dimension(NDIM), intent(in) :: rj, vj
            !! Heliocentric position and velocity of tracer j
         real(DP),                  intent(in) :: cphi, sphi
            !! Cosine and sine of the target's longitude
         real(DP),                  intent(in) :: rcyl
            !! Cylindrical distance of the target
         real(DP),                  intent(in) :: z
            !! Height of the target
         real(DP),                  intent(in) :: sini_j
            !! Sine of the inclination of tracer j
         logical,                   intent(in) :: lupward
            !! .true. if the planetesimal moves upward
         real(DP), dimension(NDIM)             :: vimp
            !! Radial, azimuthal and vertical speed at the target's position
      end function lipad_collide_interloper_velocity

      pure module function lipad_collide_sine_inclination(r, v) result(sini)
         implicit none
         real(DP), dimension(NDIM), intent(in) :: r, v
            !! Heliocentric position and velocity
         real(DP)                              :: sini
            !! Sine of the inclination of the orbit
      end function lipad_collide_sine_inclination

      pure module subroutine lipad_collide_size_evol(lp, s_t, rho_t, m_tr, m_i, vrel2, u1, u2, mps, mps_comp, ldust)
         implicit none
         type(lipad_parameters), intent(in)    :: lp
            !! LIPAD run configuration parameters
         real(DP),               intent(in)    :: s_t, rho_t, m_tr, m_i, vrel2, u1, u2
            !! Target planetesimal radius and density, tracer mass, impactor mass, squared impact speed, two uniform deviates
         real(DP),               intent(inout) :: mps, mps_comp
            !! Mass of the target's planetesimals and its Kahan compensation, updated
         logical,                intent(out)   :: ldust
            !! .true. if the planetesimals became dust
      end subroutine lipad_collide_size_evol

      module subroutine lipad_collide_restore_lz(disk, pl, dlz, dv, lkicked)
         implicit none
         class(lipad_disk),        intent(in)    :: disk
            !! LIPAD disk field object
         class(lipad_pl),          intent(in)    :: pl
            !! LIPAD massive body object
         real(DP), dimension(:),   intent(in)    :: dlz
            !! Change in the z component of angular momentum charged to each disk cell
         real(DP), dimension(:,:), intent(inout) :: dv
            !! Change in the heliocentric velocity of each body
         logical,  dimension(:),   intent(inout) :: lkicked
            !! .true. for the bodies whose velocity changes
      end subroutine lipad_collide_restore_lz

      module subroutine lipad_dynfric_system(self, param, t, dt)
         implicit none
         class(lipad_nbody_system),  target, intent(inout) :: self
            !! LIPAD nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: t
            !! Simulation time
         real(DP),                   intent(in)    :: dt
            !! Time interval covered by this application of the operator
      end subroutine lipad_dynfric_system

      module subroutine lipad_migrate_system(self, param, t, dt)
         implicit none
         class(lipad_nbody_system),  target, intent(inout) :: self
            !! LIPAD nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: t
            !! Simulation time
         real(DP),                   intent(in)    :: dt
            !! Time interval covered by this application of the operator
      end subroutine lipad_migrate_system

      module subroutine lipad_stir_viscous_system(self, param, t, dt)
         implicit none
         class(lipad_nbody_system),  target, intent(inout) :: self
            !! LIPAD nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: t
            !! Simulation time
         real(DP),                   intent(in)    :: dt
            !! Time interval covered by this application of the operator
      end subroutine lipad_stir_viscous_system

      module subroutine lipad_util_generate_collision_system(self, param, t)
         implicit none
         class(lipad_nbody_system),  target, intent(inout) :: self
            !! LIPAD nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: t
            !! Time of the collision
      end subroutine lipad_util_generate_collision_system

      module subroutine lipad_emfrag_collide_system(self, param, t, lmerge)
         implicit none
         class(lipad_nbody_system),  target, intent(inout) :: self
            !! LIPAD nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: t
            !! Time of the collision
         logical,                    intent(out)   :: lmerge
            !! .true. if the pair is to merge, which the caller then does
      end subroutine lipad_emfrag_collide_system

      module subroutine lipad_emfrag_update_system(self, param, t)
         implicit none
         class(lipad_nbody_system),  target, intent(inout) :: self
            !! LIPAD nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: t
            !! Simulation time
      end subroutine lipad_emfrag_update_system

      module subroutine lipad_util_apply_kicks_system(self, param, dv, lkicked, ledger_name)
         implicit none
         class(lipad_nbody_system),  target, intent(inout) :: self
            !! LIPAD nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         real(DP), dimension(:,:),   intent(in)    :: dv
            !! Change in the heliocentric velocity of each body
         logical,  dimension(:),     intent(in)    :: lkicked
            !! .true. for the bodies whose velocity changes
         character(len=*),           intent(in)    :: ledger_name
            !! Ledger entry the change in energy and angular momentum is booked to
      end subroutine lipad_util_apply_kicks_system

      pure module function lipad_util_rng_counter_system(self, param, t) result(word)
         implicit none
         class(lipad_nbody_system),  target, intent(in) :: self
            !! LIPAD nbody system object
         class(swiftest_parameters), intent(in) :: param
            !! Current run configuration parameters
         real(DP),                   intent(in) :: t
            !! Simulation time
         integer(I8B)                           :: word
            !! Counter word in [0, 2**32) naming the statistical half step
      end function lipad_util_rng_counter_system

      pure module function lipad_util_rng_key(param) result(key)
         implicit none
         class(swiftest_parameters), intent(in) :: param
            !! Current run configuration parameters
         integer(I8B), dimension(2)             :: key
            !! Key of the random number generator, from the run's SEED
      end function lipad_util_rng_key

      module subroutine lipad_util_promote_system(self, param)
         implicit none
         class(lipad_nbody_system),  target, intent(inout) :: self
            !! LIPAD nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
      end subroutine lipad_util_promote_system

      module subroutine lipad_util_discard_dust_system(self, param)
         implicit none
         class(lipad_nbody_system),  target, intent(inout) :: self
            !! LIPAD nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
      end subroutine lipad_util_discard_dust_system

      module subroutine lipad_pm_kick_system(self, param, t, dt)
         implicit none
         class(lipad_nbody_system),  target, intent(inout) :: self
            !! LIPAD nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: t
            !! Simulation time
         real(DP),                   intent(in)    :: dt
            !! Time interval over which the kick acts
      end subroutine lipad_pm_kick_system

      pure module function lipad_pm_field_accel(pm, rcyl) result(ar)
         implicit none
         type(lipad_pm_grid), intent(in) :: pm
            !! Particle-mesh grid, with the potential of the tracers
         real(DP),            intent(in) :: rcyl
            !! Cylindrical radius
         real(DP)                        :: ar
            !! Radial acceleration (negative inward)
      end function lipad_pm_field_accel

      module subroutine lipad_gas_find_gaps_system(self, param)
         implicit none
         class(lipad_nbody_system),  target, intent(inout) :: self
            !! LIPAD nbody system object
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parameters
      end subroutine lipad_gas_find_gaps_system

      module subroutine lipad_gas_type1_system(self, param, t, dt)
         implicit none
         class(lipad_nbody_system),  target, intent(inout) :: self
            !! LIPAD nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: t
            !! Simulation time
         real(DP),                   intent(in)    :: dt
            !! Time interval over which Type I acts
      end subroutine lipad_gas_type1_system

      module subroutine lipad_gas_drag_system(self, param, t, dt)
         implicit none
         class(lipad_nbody_system),  target, intent(inout) :: self
            !! LIPAD nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: t
            !! Simulation time
         real(DP),                   intent(in)    :: dt
            !! Time interval over which drag acts
      end subroutine lipad_gas_drag_system

      pure module function lipad_util_nextra_state_pl(self) result(n)
         implicit none
         class(lipad_pl), intent(in) :: self
            !! LIPAD massive body object
         integer(I4B)                :: n
            !! Number of extra per-body state values
      end function lipad_util_nextra_state_pl

      pure module function lipad_util_extra_state_name_pl(self, k) result(name)
         implicit none
         class(lipad_pl), intent(in)   :: self
            !! LIPAD massive body object
         integer(I4B),    intent(in)   :: k
            !! Index of the extra state value
         character(len=:), allocatable :: name
            !! Column name in pl_states.arrows
      end function lipad_util_extra_state_name_pl

      pure module function lipad_util_get_extra_state_pl(self, k, i) result(val)
         implicit none
         class(lipad_pl), intent(in) :: self
            !! LIPAD massive body object
         integer(I4B),    intent(in) :: k
            !! Index of the extra state value
         integer(I4B),    intent(in) :: i
            !! Index of the body
         real(DP)                    :: val
            !! The value
      end function lipad_util_get_extra_state_pl

      module subroutine lipad_util_set_extra_state_pl(self, k, i1, i2, vals)
         implicit none
         class(lipad_pl),        intent(inout) :: self
            !! LIPAD massive body object
         integer(I4B),           intent(in)    :: k
            !! Index of the extra state value
         integer(I4B),           intent(in)    :: i1, i2
            !! First and last index of the bodies to set
         real(DP), dimension(:), intent(in)    :: vals
            !! Values for bodies i1 to i2
      end subroutine lipad_util_set_extra_state_pl

      module subroutine lipad_util_set_defaults_param(self, param)
         implicit none
         class(lipad_parameters),    intent(inout) :: self
            !! LIPAD parameters
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parameters (supplies the unit system and GMTINY)
      end subroutine lipad_util_set_defaults_param

      elemental module subroutine lipad_util_kahan_add(sum, comp, x)
         implicit none
         real(DP), intent(inout) :: sum
            !! Running sum
         real(DP), intent(inout) :: comp
            !! Running compensation (the low-order part lost from sum)
         real(DP), intent(in)    :: x
            !! Value to add
      end subroutine lipad_util_kahan_add

      module subroutine lipad_util_classify_pl(self, param, lipad_param)
         implicit none
         class(lipad_pl),            intent(inout) :: self
            !! LIPAD massive body object
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parameters
         type(lipad_parameters),     intent(in)    :: lipad_param
            !! LIPAD run configuration parameters
      end subroutine lipad_util_classify_pl

      module function lipad_util_get_nplanetesimal_pl(self) result(nps)
         implicit none
         class(lipad_pl), intent(in) :: self
            !! LIPAD massive body object
         real(DP), dimension(self%nbody) :: nps
            !! Number of planetesimals each body represents (1 for embryos and sub-embryos)
      end function lipad_util_get_nplanetesimal_pl

      module subroutine lipad_util_add_mass_ps_pl(self, i, dmass)
         implicit none
         class(lipad_pl), intent(inout) :: self
            !! LIPAD massive body object
         integer(I4B),    intent(in)    :: i
            !! Index of the body
         real(DP),        intent(in)    :: dmass
            !! Mass to add to each of its planetesimals (negative to remove)
      end subroutine lipad_util_add_mass_ps_pl

      module subroutine lipad_util_set_radius_ps_pl(self)
         implicit none
         class(lipad_pl), intent(inout) :: self
            !! LIPAD massive body object
      end subroutine lipad_util_set_radius_ps_pl

      module subroutine lipad_util_xv2aei_pl(self, cb)
         implicit none
         class(lipad_pl),    intent(inout) :: self
            !! LIPAD massive body object
         class(swiftest_cb), intent(inout) :: cb
            !! Central body object
      end subroutine lipad_util_xv2aei_pl

      module subroutine lipad_util_setup_pl(self, n, param)
         implicit none
         class(lipad_pl),            intent(inout) :: self
            !! LIPAD massive body object
         integer(I4B),               intent(in)    :: n
            !! Number of particles to allocate space for
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parameters
      end subroutine lipad_util_setup_pl

      module subroutine lipad_util_dealloc_pl(self)
         implicit none
         class(lipad_pl), intent(inout) :: self
            !! LIPAD massive body object
      end subroutine lipad_util_dealloc_pl

      module subroutine lipad_util_append_pl(self, source, lsource_mask)
         implicit none
         class(lipad_pl),       intent(inout) :: self
            !! LIPAD massive body object
         class(swiftest_body),  intent(in)    :: source
            !! Source object to append
         logical, dimension(:), intent(in)    :: lsource_mask
            !! Logical mask indicating which elements to append to
      end subroutine lipad_util_append_pl

      module subroutine lipad_util_fill_pl(self, inserts, lfill_list)
         implicit none
         class(lipad_pl),       intent(inout) :: self
            !! LIPAD massive body object
         class(swiftest_body),  intent(in)    :: inserts
            !! Inserted object
         logical, dimension(:), intent(in)    :: lfill_list
            !! Logical array of bodies to merge into the keeps
      end subroutine lipad_util_fill_pl

      module subroutine lipad_util_resize_pl(self, nnew)
         implicit none
         class(lipad_pl), intent(inout) :: self
            !! LIPAD massive body object
         integer(I4B),    intent(in)    :: nnew
            !! New size needed
      end subroutine lipad_util_resize_pl

      module subroutine lipad_util_sort_pl(self, sortby, ascending)
         implicit none
         class(lipad_pl), intent(inout) :: self
            !! LIPAD massive body object
         character(*),    intent(in)    :: sortby
            !! Sorting attribute
         logical,         intent(in)    :: ascending
            !! Logical flag indicating whether or not the sorting should be in ascending or descending order
      end subroutine lipad_util_sort_pl

      module subroutine lipad_util_sort_rearrange_pl(self, ind)
         implicit none
         class(lipad_pl),               intent(inout) :: self
            !! LIPAD massive body object
         integer(I4B),    dimension(:), intent(in)    :: ind
            !! Index array used to restructure the body (should contain all 1:n index values in the desired order)
      end subroutine lipad_util_sort_rearrange_pl

      module subroutine lipad_util_rearray_pl(self, nbody_system, param)
         implicit none
         class(lipad_pl),              intent(inout) :: self
            !! LIPAD massive body object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
      end subroutine lipad_util_rearray_pl

      module subroutine lipad_util_spill_pl(self, discards, lspill_list, ldestructive)
         implicit none
         class(lipad_pl),       intent(inout) :: self
            !! LIPAD massive body object
         class(swiftest_body),  intent(inout) :: discards
            !! Discarded object
         logical, dimension(:), intent(in)    :: lspill_list
            !! Logical array of bodies to spill into the discards
         logical,               intent(in)    :: ldestructive
            !! Logical flag indicating whether or not this operation should alter the keeps array or not
      end subroutine lipad_util_spill_pl

      module subroutine lipad_util_dealloc_system(self)
         implicit none
         class(lipad_nbody_system), target, intent(inout) :: self
            !! LIPAD nbody system object
      end subroutine lipad_util_dealloc_system

      module subroutine lipad_util_setup_initialize_system(self, system_history, param)
         implicit none
         class(lipad_nbody_system),               target, intent(inout) :: self
            !! LIPAD nbody system object
         class(swiftest_storage),    allocatable, intent(inout) :: system_history
            !! Stores the system history between output dumps
         class(swiftest_parameters),              intent(inout) :: param
            !! Current run configuration parameters
      end subroutine lipad_util_setup_initialize_system
   end interface


   interface
      module subroutine lipad_disk_setup(self, lipad_param)
         implicit none
         class(lipad_disk),      intent(inout) :: self
            !! LIPAD disk field object
         type(lipad_parameters), intent(in)    :: lipad_param
            !! LIPAD run configuration parameters
      end subroutine lipad_disk_setup

      module subroutine lipad_disk_dealloc(self)
         implicit none
         class(lipad_disk), intent(inout) :: self
            !! LIPAD disk field object
      end subroutine lipad_disk_dealloc

      module subroutine lipad_disk_reset(self)
         implicit none
         class(lipad_disk), intent(inout) :: self
            !! LIPAD disk field object
      end subroutine lipad_disk_reset

      module subroutine lipad_disk_build(self, pl, GMcb, taus_cut)
         implicit none
         class(lipad_disk), intent(inout)        :: self
            !! LIPAD disk field object
         class(lipad_pl),   intent(in)           :: pl
            !! LIPAD massive body object, with current orbital elements
         real(DP),          intent(in), optional :: GMcb
            !! G * mass of the central body. If present, the mean flow of each cell is also found (LIPAD_SHORT_TSTOP)
         real(DP),          intent(in), optional :: taus_cut
            !! Largest mean Stokes number of a cell that moves with the gas (default 1)
      end subroutine lipad_disk_build

      pure module function lipad_disk_coupled(self, ir, is) result(lcoupled)
         implicit none
         class(lipad_disk), intent(in) :: self
            !! LIPAD disk field object
         integer(I4B),      intent(in) :: ir, is
            !! Annulus and size-bin indices
         logical                       :: lcoupled
            !! .true. if the planetesimals of the cell move with the gas
      end function lipad_disk_coupled

      pure module function lipad_disk_bin_r(self, r) result(ir)
         implicit none
         class(lipad_disk), intent(in) :: self
            !! LIPAD disk field object
         real(DP),          intent(in) :: r
            !! Heliocentric distance
         integer(I4B)                  :: ir
            !! Annulus index, or 0 if r is outside the grid
      end function lipad_disk_bin_r

      pure module function lipad_disk_bin_s(self, s) result(is)
         implicit none
         class(lipad_disk), intent(in) :: self
            !! LIPAD disk field object
         real(DP),          intent(in) :: s
            !! Planetesimal radius
         integer(I4B)                  :: is
            !! Size-bin index, clamped to 1:nbin_s
      end function lipad_disk_bin_s

      module subroutine lipad_disk_find_isolation(self, GMcb, c_h, nbin_iso)
         implicit none
         class(lipad_disk), intent(inout) :: self
            !! LIPAD disk field object
         real(DP),          intent(in)    :: GMcb
            !! G * mass of the central body
         real(DP),          intent(in)    :: c_h
            !! Spacing coefficient, in mutual Hill radii (LIPAD_ISOLATION_CH)
         integer(I4B),      intent(in)    :: nbin_iso
            !! Number of annuli, centered on each, over which planetesimals are counted (LIPAD_ISOLATION_NBIN)
      end subroutine lipad_disk_find_isolation

      pure module function lipad_disk_cell(self, ir, is) result(c)
         implicit none
         class(lipad_disk), intent(in) :: self
            !! LIPAD disk field object
         integer(I4B),      intent(in) :: ir, is
            !! Annulus and size-bin indices
         integer(I4B)                  :: c
            !! Cell index
      end function lipad_disk_cell
   end interface


   interface
      module subroutine lipad_step_orbits(self, param, t, dt)
         implicit none
         class(lipad_nbody_system),  target, intent(inout) :: self
            !! LIPAD nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: t
            !! Simulation time
         real(DP),                   intent(in)    :: dt
            !! Current N-body stepsize
      end subroutine lipad_step_orbits

      module subroutine lipad_step_statistical_system(self, param, t, dt)
         implicit none
         class(lipad_nbody_system),  target, intent(inout) :: self
            !! LIPAD nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: t
            !! Simulation time
         real(DP),                   intent(in)    :: dt
            !! Time interval covered by this application of the statistical operator
      end subroutine lipad_step_statistical_system
   end interface

end module lipad
