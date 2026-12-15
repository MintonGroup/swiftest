! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(lipad) s_lipad_util
   !! author: David A. Minton
   !!
   !! Bookkeeping methods for LIPAD bodies, parameters, and the nbody system.
   !!
   !! This file must be compiled without value-unsafe floating point optimizations (it belongs in STRICT_MATH_FILES).
   !! Reassociation lets the compiler simplify away the compensation term in lipad_util_kahan_add.
   use swiftest
contains

   module subroutine lipad_parts(nbody_system, sys, cb, pl, tp, plpl_encounter, pltp_encounter)
      !! author: David A. Minton
      !!
      !! Pointers to a LIPAD system and its parts, as their LIPAD types (the central body, test particles and encounter
      !! lists are those of SyMBA). A system is passed around as its base class, and its parts are declared as the base
      !! classes of the bodies, so a procedure that needs the LIPAD components would otherwise open a select type for
      !! each (see symba_parts). Ask for only the parts needed. A system or part of another type is an error. The
      !! pointers stay associated as long as the system does, so the actual argument must have the target attribute (as
      !! every dummy argument that holds a system does).
      implicit none
      ! Arguments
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

      select type(s => nbody_system)
      class is (lipad_nbody_system)
         if (present(sys)) sys => s
         if (present(cb)) then
            select type(x => s%cb)
            class is (symba_cb)
               cb => x
            class default
               call lipad_parts_error("central body")
            end select
         end if
         if (present(pl)) then
            select type(x => s%pl)
            class is (lipad_pl)
               pl => x
            class default
               call lipad_parts_error("massive bodies")
            end select
         end if
         if (present(tp)) then
            select type(x => s%tp)
            class is (symba_tp)
               tp => x
            class default
               call lipad_parts_error("test particles")
            end select
         end if
         if (present(plpl_encounter)) then
            select type(x => s%plpl_encounter)
            class is (symba_list_plpl)
               plpl_encounter => x
            class default
               call lipad_parts_error("pl-pl encounter list")
            end select
         end if
         if (present(pltp_encounter)) then
            select type(x => s%pltp_encounter)
            class is (symba_list_pltp)
               pltp_encounter => x
            class default
               call lipad_parts_error("pl-tp encounter list")
            end select
         end if
      class default
         call lipad_parts_error("system")
      end select

      return

   contains

      subroutine lipad_parts_error(what)
         !! Stop the run: a part of the system is not of the expected type
         character(len=*), intent(in) :: what
            !! The part
         write(*,*) "lipad_parts: the " // what // " is not of the LIPAD type"
         call base_util_exit(FAILURE)
      end subroutine lipad_parts_error

   end subroutine lipad_parts


   pure module function lipad_util_shell_radius(self, i) result(r)
      !! author: David A. Minton
      !!
      !! The share of body i of the outermost encounter radius of a pair: RHSCALE = 6.5 Hill radii, as in LIPAD, in place of
      !! the free-fall radius of SyMBA (symba_util_shell_radius). A pebble is tested for capture at the gas-assisted radius 
      !! (lipad_util_bondi_radius), which can reach the Hill radius, only while it is in an encounter, so the shells must 
      !! enclose the Hill sphere at every step size; the free-fall radius falls below the Hill radius for short steps.
      !!
      !! Adapted from Hal Levison's LIPAD (swift_lipadBC.f), whose encounter radii are RHSCALE * rhill * RSHELL**irec.
      implicit none
      ! Arguments
      class(lipad_pl), intent(in) :: self
         !! LIPAD massive body object
      integer(I4B),    intent(in) :: i
         !! Index of the body
      ! Result
      real(DP)                    :: r
         !! The body's share of the outermost encounter radius of a pair
      ! Internals
      real(DP), parameter :: RHSCALE = 6.5_DP
         !! Encounter radius in Hill radii (LIPAD's RHSCALE)

      r = RHSCALE * self%rhill(i)

   end function lipad_util_shell_radius


   pure module function lipad_util_collision_radius(self, i, j) result(rlim)
      !! author: David A. Minton
      !!
      !! Returns the separation at which the encountering pair (i, j) collides. A tracer is a swarm of planetesimals, so it
      !! collides when one of its planetesimals touches the other body: its contribution is the planetesimal radius, not the
      !! radius of the superparticle. Embryos and sub-embryos contribute their own radius. A tracer whose planetesimal
      !! radius is unset (for instance, one just created by a collision) falls back to its own radius.
      !!
      !! With LIPAD_BONDI, an embryo or sub-embryo captures the planetesimals of a tracer at the gas-assisted (Bondi) radius
      !! when that is larger (lipad_util_bondi_radius).
      !!
      !! LIPAD can also enlarge an embryo's capture radius by a gas envelope; that option is not yet implemented here.
      !!
      !! A pair that has bounced off each other (embryo fragmentation) does not collide again until it has separated and
      !! exchanged mass (lipad_emfrag_update_system): its collision radius is zero, as LIPAD skips such pairs (emfrac_lchk).
      !!
      !! Adapted from Hal Levison's LIPAD routines symba6_merge, env_rpl, and emfrac_lchk
      implicit none
      ! Arguments
      class(lipad_pl), intent(in) :: self
         !! LIPAD massive body object
      integer(I4B),    intent(in) :: i, j
         !! Indices of the pair of bodies
      real(DP)                    :: rlim
         !! Separation at which the pair is considered to collide
      ! Internals
      logical :: latm

      if (((self%emfrag_partner(i) /= 0) .and. (self%emfrag_partner(i) == self%id(j))) .or. &
          ((self%emfrag_partner(j) /= 0) .and. (self%emfrag_partner(j) == self%id(i)))) then
         rlim = 0.0_DP
      else
         call self%bondi_radius(i, j, rlim, latm)
      end if

      return
   end function lipad_util_collision_radius


   pure module subroutine lipad_util_bondi_radius(self, i, j, rcap, latm)
      !! author: David A. Minton
      !!
      !! Separation at which an embryo or sub-embryo captures the planetesimals of a tracer: the larger of the geometric
      !! collision radius (the body's radius plus the planetesimal radius) and, with LIPAD_BONDI, the gas-assisted capture
      !! radius of lipad_kernel_bondi_radius. The latter uses the planetesimals' stopping time and the body's speed relative
      !! to the mean flow of the cell of the disk field at the body's distance from the z axis and in the planetesimals' size
      !! bin, and is kept between the body's radius and its Hill radius. For any other pair, and off the grid of the field,
      !! it returns the geometric collision radius.
      !!
      !! Adapted from Hal Levison's LIPAD routines bondi_rpl and symba6_merge (swift_lipadBC.f), with these differences:
      !!
      !! - The capture counts as an atmosphere-assisted one (latm: always a merger, LIPAD's latm) when it exceeds the
      !!   geometric collision radius of this pair. LIPAD compares it with the body's radius plus the radius of the tracer
      !!   superparticle (rpl), which its own geometric test (env_rpl) does not use.
      !! - The mean flow is the copy taken at the end of the last statistical step (lipad_util_set_flow_system), and the
      !!   body's heliocentric velocity is its barycentric one less the central body's velocity at that time.
      implicit none
      ! Arguments
      class(lipad_pl), intent(in)  :: self
         !! LIPAD massive body object
      integer(I4B),    intent(in)  :: i, j
         !! Indices of the pair of bodies: one embryo or sub-embryo and one tracer, in either order
      logical,         intent(out) :: latm
         !! .true. if the capture radius exceeds the geometric collision radius of the pair
      real(DP),        intent(out) :: rcap
         !! Capture radius, or the geometric collision radius when the pair is not an embryo and a tracer
      ! Internals
      real(DP), parameter :: RS = 1.0001_DP
         !! Margin by which the capture radius must exceed the geometric one to count as a gas-assisted capture (LIPAD's RS)
      integer(I4B) :: ie, ip, ir, is
      real(DP) :: rgeo, rcyl, cphi, sphi, vpo, vphi, vz, vc, signz, vrel, rc
      real(DP), dimension(NDIM) :: vh

      latm = .false.
      rgeo = body_radius(i) + body_radius(j)
      rcap = rgeo
      if (.not. self%flow%lbondi) return
      if (self%lmtiny(i) .eqv. self%lmtiny(j)) return
      if (self%lmtiny(i)) then
         ip = i
         ie = j
      else
         ip = j
         ie = i
      end if
      if (self%tstop(ip) >= LIPAD_TSTOP_NONE) return

      associate(fl => self%flow)
         rcyl = norm2(self%rh(1:2, ie))
         if ((rcyl < fl%r_lo) .or. (rcyl >= fl%r_hi)) return
         ir = int((log(rcyl) - fl%ln_r_min) * fl%dlnr_inv) + 1
         ir = max(1, min(ir, fl%nbin_r))
         if (self%radius_ps(ip) <= fl%s_lo) then
            is = 1
         else
            is = int((log(self%radius_ps(ip)) - fl%ln_s_min) * fl%dlns_inv) + 1
            is = max(1, min(is, fl%nbin_s))
         end if

         vh(:) = self%vb(:, ie) - fl%vbcb(:)
         cphi = self%rh(1, ie) / rcyl
         sphi = self%rh(2, ie) / rcyl
         vpo = vh(1) * cphi + vh(2) * sphi
         vphi = vh(2) * cphi - vh(1) * sphi
         vz = vh(3)
         signz = sign(1.0_DP, self%rh(3, ie))
         vc = sqrt(fl%GMcb / rcyl)
         vrel = sqrt(fl%vdisp(ir, is)**2 + (vpo - fl%vr_mean(ir, is))**2 + (vphi - vc * (1.0_DP + fl%eta_mean(ir, is)))**2 &
                     + (vz - signz * fl%vz_mean(ir, is))**2)
      end associate

      rc = lipad_kernel_bondi_radius(self%Gmass(ie), vrel, self%tstop(ip))
      rc = min(max(rc, self%radius(ie)), self%rhill(ie))
      latm = (rc >= RS * rgeo)
      rcap = max(rgeo, rc)

      return

   contains

      pure function body_radius(k) result(r)
         !! author: David A. Minton
         !!
         !! Collision radius of one body
         implicit none
         integer(I4B), intent(in) :: k
            !! Index of the body
         real(DP)                 :: r
            !! Collision radius

         if (self%lmtiny(k) .and. self%radius_ps(k) > 0.0_DP) then
            r = self%radius_ps(k)
         else
            r = self%radius(k)
         end if
      end function body_radius

   end subroutine lipad_util_bondi_radius


   module subroutine lipad_util_set_flow_system(self)
      !! author: David A. Minton
      !!
      !! Copies the grids and the mean flow of the disk field, the central body's mass and barycentric velocity, to the
      !! massive bodies, for the Bondi capture of pebbles in the N-body collision test (lipad_util_bondi_radius), which sees
      !! only the bodies. Called at the end of each statistical step.
      implicit none
      ! Arguments
      class(lipad_nbody_system), target, intent(inout) :: self
         !! LIPAD nbody system object
      class(lipad_pl), pointer :: pl

      call lipad_parts(self, pl=pl)
      associate(fl => pl%flow, disk => self%disk)
         fl%lbondi = .false.
         if (.not. self%lipad_param%lbondi) return
         if (.not. allocated(self%disk)) return
         if (.not. disk%lflow) return
         fl%lbondi = .true.
         fl%GMcb = self%cb%Gmass
         fl%vbcb(:) = self%cb%vb(:)
         fl%nbin_r = disk%nbin_r
         fl%nbin_s = disk%nbin_s
         fl%r_lo = disk%r_edge(0)
         fl%r_hi = disk%r_edge(disk%nbin_r)
         fl%ln_r_min = disk%ln_r_min
         fl%dlnr_inv = disk%dlnr_inv
         fl%s_lo = disk%s_edge(0)
         fl%ln_s_min = disk%ln_s_min
         fl%dlns_inv = disk%dlns_inv
         fl%vr_mean = disk%vr_mean
         fl%vz_mean = disk%vz_mean
         fl%eta_mean = disk%eta_mean
         fl%vdisp = disk%vdisp
      end associate

      return
   end subroutine lipad_util_set_flow_system


   module subroutine lipad_util_read_param(self, param)
      !! author: David A. Minton
      !!
      !! Reads the LIPAD settings from the LIPAD_* keys of the parameter file, which the Swiftest parameter reader keeps
      !! for this purpose (param%ext_param_name and ext_param_value) and writes back into each restart parameter file.
      !! Keys left out keep their unset values, which set_defaults then replaces with physical defaults. Values are in the
      !! simulation's units:
      !!
      !! | Key | Meaning | Default |
      !! |---|---|---|
      !! | LIPAD_GMEMBRYO | G*mass at or above which a body is a full embryo (LIPAD's memx) | 100 GMTINY |
      !! | LIPAD_DENSITY_PS | Bulk density of tracer planetesimals | 3000 kg/m^3 |
      !! | LIPAD_RADIUS_PS_INIT | Planetesimal radius of tracers whose initial conditions give none | one planetesimal per tracer |
      !! | LIPAD_RADIUS_FRAG_MIN | Smallest fragment radius; smaller planetesimals are dust (LIPAD's rfmin) | 1 m |
      !! | LIPAD_RADIUS_DUST | Planetesimal radius of dust tracers (LIPAD's s_dust) | 30 micron |
      !! | LIPAD_NSTAT_RATIO | N-body steps per statistical step (LIPAD's ndtrat) | 3 |
      !! | LIPAD_NBIN_R, LIPAD_NBIN_S | Radial and size bins of the disk field | 1000, 30 |
      !! | LIPAD_RMIN_DISK, LIPAD_RMAX_DISK | Inner and outer edge of the disk field | 0.5, 60 AU |
      !! | LIPAD_ISOLATION_CH | Isolation spacing, in mutual Hill radii | LIPAD_ISOLATION_CH |
      !! | LIPAD_DYNFRIC_NTRACER_MIN | Fewest tracers a size bin needs in an annulus to exert dynamical friction on sub-embryos | 3 |
      !! | LIPAD_ISOLATION_NBIN | Annuli, centered on each, over which the isolation criterion counts planetesimals (odd; LIPAD's nbucombf) | 5 |
      !! | LIPAD_QSTAR_Q0, LIPAD_QSTAR_ALPHA | Strength term of Q*_D: coefficient (specific energy) and exponent | Benz & Asphaug (1999) basalt |
      !! | LIPAD_QSTAR_B, LIPAD_QSTAR_BETA | Gravity term of Q*_D: coefficient (specific energy per density) and exponent | Benz & Asphaug (1999) basalt |
      !! | LIPAD_QSTAR_RADIUS_REF | Reference radius of the Q*_D power laws | 1 cm |
      !! | LIPAD_COLLISIONAL_DAMPING, LIPAD_VISCOUS_STIRRING, LIPAD_DYNAMICAL_FRICTION, LIPAD_FRAGMENTATION | Switch each process on (T) or off (F) | T |
      !! | LIPAD_FRAG_TAIL | Switch on (T) or off (F) erosion by the unresolved fragments below the smallest size bin (LIPAD's lctail) | T |
      !! | LIPAD_GAS_DENSITY0 | Midplane gas density at LIPAD_GAS_R_REF (LIPAD's deng0s); zero or less for no gas disk | 0 |
      !! | LIPAD_GAS_DENSITY_INDEX | Midplane density power-law index, rho ~ r^(-index) (LIPAD's gpower) | 2.75 (Hayashi) |
      !! | LIPAD_GAS_SCALE_HEIGHT0 | Scale height zs at LIPAD_GAS_R_REF, with rho ~ exp(-z^2/zs^2) (LIPAD's zscale1) | 0.047 AU |
      !! | LIPAD_GAS_FLARE | Flaring index, zs ~ r^flare (LIPAD's flarpow) | 1.25 (Hayashi) |
      !! | LIPAD_GAS_R_REF | Reference radius of the density and scale height power laws | 1 AU |
      !! | LIPAD_GAS_RIN, LIPAD_GAS_ROUT | Inner and outer edge of the gas disk (LIPAD's rgi, rgf) | 0, unbounded |
      !! | LIPAD_GAS_TDECAY | e-folding time of the gas density (LIPAD's tgdecay); zero or less for none | none |
      !! | LIPAD_GAS_T_SHUTOFF, LIPAD_GAS_DT_SHUTOFF | Start and duration of a linear ramp of the gas density to zero (LIPAD's tglinear0, dtglinear) | none |
      !! | LIPAD_GAS_GAMMA | Adiabatic index of the gas | 1.4 |
      !! | LIPAD_GAS_DRAG | Switch aerodynamic drag on (T) or off (F) when there is a gas disk | T |
      !! | LIPAD_TYPE1 | Switch Type I migration and eccentricity and inclination damping on (T) or off (F) when there is a gas disk | F |
      !! | LIPAD_TYPE1_CA, LIPAD_TYPE1_CE | Efficiencies of Type I migration and of damping relative to Tanaka et al. (2002) and Tanaka & Ward (2004) (LIPAD's catI, cetI) | 1, 1 |
      !! | LIPAD_TYPE1_EDGE_WIDTH, LIPAD_TYPE1_CA_EDGE | Width of the band inside LIPAD_GAS_RIN where Type I migration is outward, and its efficiency there (LIPAD's darepl, catIr) | 0, 0 |
      !! | LIPAD_TYPE1_GMMIN, LIPAD_TYPE1_GMMAX | Type I acts on bodies with G * mass above the first and at most the second; a tracer counts one planetesimal (LIPAD's mtypeIl, mtypeIu); with LIPAD_GAPS there is no maximum, as in LIPAD | 0, unbounded |
      !! | LIPAD_TYPE1_RHILL_OFF | Type I is off for a body within this many Hill radii of an embryo or sub-embryo (LIPAD's frhdragI) | 0 |
      !! | LIPAD_GAPS | Let embryos and sub-embryos open gaps in the gas disk, where there is no gas drag and no Type I migration (LIPAD's lgaps) | F |
      !! | LIPAD_GAPS_ALPHA | Viscosity parameter alpha of the gas disk in the gap-opening criterion (LIPAD's alphagap); required with LIPAD_GAPS | none |
      !! | LIPAD_GAPS_REPULSIVE | Reverse the pressure gradient of the gas just outside each gap, which traps drifting solids (LIPAD's lgrepul) | F |
      !! | LIPAD_GAPS_EDAMP | Keep Type I damping of eccentricity and inclination, but not migration, in a gap (LIPAD's lgedamp) | T |
      !! | LIPAD_SELF_GRAVITY | Radial self-gravity of the tracer disk on tracers and sub-embryos, by the particle-mesh method on the annuli of the disk field (LIPAD's lpm) | F |
      !! | LIPAD_SELF_GRAVITY_NPHI | Cells around a ring in the Green's function of the particle-mesh method; 0 makes them as wide in azimuth as the annuli are in ln r | 0 |
      !! | LIPAD_DRAG_TS_SPLIT | Stopping time, in statistical steps, above which drag acts in the statistical step | 10 |
      !! | LIPAD_DRAG_TS_TERMINAL | Stopping time, in N-body steps, below which bodies move at their terminal velocity | 0.03 |
      !! | LIPAD_DUST | DYNAMIC to follow dust tracers, or DISCARD to remove them as LIPAD's production runs do | DYNAMIC |
      !! | LIPAD_SHORT_TSTOP | Treat size bins whose planetesimals have short stopping times as moving with the gas, at their drift velocity, in the collision and friction operators (LIPAD's ltstop); only with a gas disk | F |
      !! | LIPAD_TAUS_CUT | Largest mean Stokes number Omega t_s of a size bin that moves with the gas (LIPAD's tauscut) | 1 |
      !! | LIPAD_BONDI | Let embryos and sub-embryos capture pebbles at the gas-assisted (Bondi) radius when it exceeds the geometric one (LIPAD's lbondi); turns LIPAD_SHORT_TSTOP on | F |
      !! | LIPAD_GEN_FILE | File of tracers to generate during the run (LIPAD's lgen): one line per tracer with its time, planetesimal radius, and heliocentric position and velocity, in system units; times nondecreasing; lines starting with # are skipped | none |
      !! | LIPAD_DUST_ACCRETION | Pebbles with planetesimals below LIPAD_RADIUS_COLLIDE_MIN sweep up dust from a reservoir seeded by the tracers of LIPAD_GEN_FILE still to come, and tracers that double their mass are split (LIPAD's lpgrowd) | F |
      !! | LIPAD_DUST_SCALE_RATIO | Scale height of the dust over that of the gas (LIPAD's hdtog) | 1 |
      !! | LIPAD_DUST_SPLIT_SIGMA_A | Relative spread of the semimajor axes of the copies a tracer is split into (LIPAD's fsigmxfer) | 0 |
      !! | LIPAD_MASS_TRANSFER | A tracer whose planetesimals grow by sweeping up planetesimals at least two size bins smaller turns tracers of those bins into copies of its size, so that the mass it accreted leaves them (LIPAD's lmxfer; T in LIPAD's production runs) | F |
      !! | LIPAD_MASS_TRANSFER_SIGMA_A | If positive, a tracer turned by mass transfer also moves to the orbit of the tracer it copies, with the semimajor axis spread by this fraction (rms) (LIPAD's fsigmxfer) | 0 |
      !! | LIPAD_MASS_TRANSFER_WIDEN | Annuli by which the search for tracers to turn is widened on each side if the growing tracer's orbit holds none (LIPAD's imxferda) | 0 |
      !! | LIPAD_DUST_RESERVOIR_<n> | Mass of dust in each annulus of the disk grid, in blocks of 16; written by the code to restart files | from LIPAD_GEN_FILE |
      !! | LIPAD_DUST_SEEDED | T once the dust reservoir has been seeded; written by the code to restart files | none |
      !! | LIPAD_GEN_CANCEL_<n> | Number of cancelled entries of LIPAD_GEN_FILE still to come in each annulus, in blocks of 32; written by the code to restart files | 0 |
      !! | LIPAD_GEN_MASS | Mass of a generated tracer; written by the code to restart files | last tracer of the initial conditions |
      !! | LIPAD_GEN_NEXT | Index of the next entry of LIPAD_GEN_FILE; written by the code to restart files | 1 |
      !! | LIPAD_TURBULENCE | Turbulent velocity kicks on tracers with a stopping time in the gas (LIPAD's lturb); turns LIPAD_SHORT_TSTOP on and needs LIPAD_TURB_SHEAR or LIPAD_TURB_ALPHA | F |
      !! | LIPAD_TURB_SHEAR | Turbulence from the shear of a settled particle layer (LIPAD's lturbs) | F |
      !! | LIPAD_TURB_DENSITY_RATIO | Midplane solid-to-gas density ratio the shear turbulence maintains (LIPAD's rdenturb) | none |
      !! | LIPAD_TURB_TAUS_MAX | Largest mean Stokes number of the size bins that drive the shear turbulence (LIPAD's tausumax) | 1 |
      !! | LIPAD_TURB_CUT | No shear turbulence where the midplane solid-to-gas ratio already reaches LIPAD_TURB_DENSITY_RATIO (LIPAD's ltcut) | F |
      !! | LIPAD_TURB_STOG_MAX | No shear turbulence where the solid-to-gas surface density ratio exceeds this (LIPAD's stogmax) | no limit |
      !! | LIPAD_TURB_FACTOR | Scale factor of the shear turbulence (LIPAD's turbfac; 1/sqrt(6) reproduces LIPAD) | 1 |
      !! | LIPAD_TURB_ALPHA | Alpha of the turbulent diffusion coefficient alpha c_s H (LIPAD's alphat); 0 for none | 0 |
      !! | LIPAD_BONDI_RADIUS_MIN | With LIPAD_BONDI, smallest planetesimal radius of a tracer that captures smaller planetesimals at the Bondi radius (LIPAD's rbondmin, with lbondit); system distance units | off |
      !! | LIPAD_RADIUS_COLLIDE_MIN | Planetesimals smaller than this neither damp nor fragment in collisions but grow by sweeping up smaller ones, and their size bins do not stir (LIPAD's rcmin); system distance units | 0 |
      !! | LIPAD_PEBBLE_GROWTH | Planetesimals below LIPAD_RADIUS_COLLIDE_MIN grow by sweeping up smaller ones (LIPAD's lpgrow) | T |
      !! | LIPAD_PEBBLE_FRICTION | Size bins below LIPAD_RADIUS_COLLIDE_MIN exert dynamical friction on larger tracers (LIPAD's ldyfrict) | T |
      !! | LIPAD_COLLISION_KERNEL | PHYSICAL for collision rates from the disk field, or PRODUCT for the test kernel of Wetherill (1990), A_ij = gamma (m_i/m0)(m_j/m0) with perfect merging, which replaces collisional damping and fragmentation | PHYSICAL |
      !! | LIPAD_KERNEL_GAMMA, LIPAD_KERNEL_MASS0 | gamma (per unit time) and m0 of the PRODUCT kernel | none |
      !! | LIPAD_RNG_KEY | Two integers separated by a comma, the key of the random number generator; written by the code to restart files | from SEED |
      !! | LIPAD_MIGRATION | Switch on (T) or off (F) the planetesimal-driven migration of sub-embryos (LIPAD's lmigr) | T |
      !! | LIPAD_MIGRATION_DT | Time between evaluations of the migration rates (LIPAD's dtmigr) | 25 y |
      !! | LIPAD_MIGRATION_NHILL | Encounter size, in Hill radii of the sub-embryo, for the migration (LIPAD's ArnldK) | 7 |
      !! | LIPAD_MIGRATION_NAVG | Number of evaluations the migration rate is averaged over, at most 50 (LIPAD's nde) | 15 |
      !! | LIPAD_MIGRATION_TNEXT | Time of the next evaluation of the migration rates; written by the code to restart files | start of run |
      !! | LIPAD_EMBRYO_FRAGMENTATION | Let collisions of embryos and sub-embryos, with each other and with tracers, bounce or fragment instead of always merging (LIPAD's lemfrag); needs COLLISION_MODEL = MERGE | F |
      !! | LIPAD_EMFRAG_GMMAX | Bodies with G * mass above this always merge (LIPAD's mmaxfrac) | G * 10^-3 solar masses |
      !! | LIPAD_EMFRAG_RHILL | A bound colliding pair whose apocenter separation is below this fraction of the mutual Hill radius always merges (LIPAD's rhfrac) | 0.1 |
      !! | LIPAD_EMFRAG_RESTITUTION_N, LIPAD_EMFRAG_RESTITUTION_T | Coefficients of restitution of a bounce along and across the line of centers (LIPAD's coefrest) | 1, 1 |
      !! | LIPAD_EMFRAG_GENERATE | Turn the ejected mass into new tracers; if F, the impactor alone carries it away (LIPAD's lemgenfrag) | T |
      !! | LIPAD_EMFRAG_VFRAG | Dispersion of the velocities of generated tracers, in units of the circular speed (LIPAD's fvfrag) | 0 |
      !!
      !! A coefficient of Q*_D and its exponent must be given together, since the defaults of the two belong together. An
      !! unknown LIPAD_* key or a value that cannot be read stops the run, so that a misspelled key is not silently ignored.
      implicit none
      ! Arguments
      class(lipad_parameters),    intent(inout) :: self
         !! LIPAD parameters
      class(swiftest_parameters), intent(in)    :: param
         !! Current run configuration parameters (holds the LIPAD_* keys of the parameter file)
      ! Internals
      integer(I4B) :: i, ios
      character(STRMAX) :: name, val
      logical :: lQ0, lalpha, lB, lbeta, ltshut, ldtshut

      lQ0 = .false.; lalpha = .false.; lB = .false.; lbeta = .false.; ltshut = .false.; ldtshut = .false.
      if (.not. allocated(param%ext_param_name)) return

      do i = 1, size(param%ext_param_name)
         name = param%ext_param_name(i)
         val = param%ext_param_value(i)
         ios = 0
         select case(trim(name))
         case("LIPAD_GMEMBRYO");          read(val, *, iostat=ios) self%GMEMBRYO
         case("LIPAD_DENSITY_PS");        read(val, *, iostat=ios) self%density_ps
         case("LIPAD_RADIUS_PS_INIT");    read(val, *, iostat=ios) self%radius_ps_init
         case("LIPAD_RADIUS_FRAG_MIN");   read(val, *, iostat=ios) self%radius_frag_min
         case("LIPAD_RADIUS_DUST");       read(val, *, iostat=ios) self%radius_dust
         case("LIPAD_NSTAT_RATIO");       read(val, *, iostat=ios) self%nstat_ratio
         case("LIPAD_NBIN_R");            read(val, *, iostat=ios) self%nbin_r
         case("LIPAD_NBIN_S");            read(val, *, iostat=ios) self%nbin_s
         case("LIPAD_RMIN_DISK");         read(val, *, iostat=ios) self%rmin_disk
         case("LIPAD_RMAX_DISK");         read(val, *, iostat=ios) self%rmax_disk
         case("LIPAD_ISOLATION_CH");      read(val, *, iostat=ios) self%isolation_ch
         case("LIPAD_ISOLATION_NBIN");    read(val, *, iostat=ios) self%isolation_nbin
         case("LIPAD_DYNFRIC_NTRACER_MIN"); read(val, *, iostat=ios) self%dynfric_ntracer_min
         case("LIPAD_QSTAR_Q0");          read(val, *, iostat=ios) self%qstar_Q0;    lQ0 = .true.
         case("LIPAD_QSTAR_ALPHA");       read(val, *, iostat=ios) self%qstar_alpha; lalpha = .true.
         case("LIPAD_QSTAR_B");           read(val, *, iostat=ios) self%qstar_B;     lB = .true.
         case("LIPAD_QSTAR_BETA");        read(val, *, iostat=ios) self%qstar_beta;  lbeta = .true.
         case("LIPAD_QSTAR_RADIUS_REF");  read(val, *, iostat=ios) self%qstar_radius_ref
         case("LIPAD_COLLISIONAL_DAMPING"); call read_switch(val, self%lcollisional_damping, ios)
         case("LIPAD_VISCOUS_STIRRING");    call read_switch(val, self%lviscous_stirring, ios)
         case("LIPAD_DYNAMICAL_FRICTION");  call read_switch(val, self%ldynamical_friction, ios)
         case("LIPAD_FRAGMENTATION");       call read_switch(val, self%lfragmentation, ios)
         case("LIPAD_FRAG_TAIL");           call read_switch(val, self%lfrag_tail, ios)
         case("LIPAD_RNG_KEY");           read(val, *, iostat=ios) self%rng_key
         case("LIPAD_MIGRATION");           call read_switch(val, self%lmigration, ios)
         case("LIPAD_MIGRATION_DT");      read(val, *, iostat=ios) self%migration_dt
         case("LIPAD_MIGRATION_NHILL");   read(val, *, iostat=ios) self%migration_nhill
         case("LIPAD_MIGRATION_NAVG");    read(val, *, iostat=ios) self%migration_navg
         case("LIPAD_MIGRATION_TNEXT");   read(val, *, iostat=ios) self%migration_tnext
         case("LIPAD_EMBRYO_FRAGMENTATION"); call read_switch(val, self%lemfrag, ios)
         case("LIPAD_EMFRAG_GMMAX");      read(val, *, iostat=ios) self%emfrag_gmmax
         case("LIPAD_EMFRAG_RHILL");      read(val, *, iostat=ios) self%emfrag_rhill
         case("LIPAD_EMFRAG_RESTITUTION_N"); read(val, *, iostat=ios) self%emfrag_restitution(1)
         case("LIPAD_EMFRAG_RESTITUTION_T"); read(val, *, iostat=ios) self%emfrag_restitution(2)
         case("LIPAD_EMFRAG_GENERATE");   call read_switch(val, self%lemfrag_generate, ios)
         case("LIPAD_EMFRAG_VFRAG");      read(val, *, iostat=ios) self%emfrag_vfrag
         case("LIPAD_GAS_DENSITY0");      read(val, *, iostat=ios) self%gas_density0
         case("LIPAD_GAS_DENSITY_INDEX"); read(val, *, iostat=ios) self%gas_density_index
         case("LIPAD_GAS_SCALE_HEIGHT0"); read(val, *, iostat=ios) self%gas_scale_height0
         case("LIPAD_GAS_FLARE");         read(val, *, iostat=ios) self%gas_flare
         case("LIPAD_GAS_R_REF");         read(val, *, iostat=ios) self%gas_r_ref
         case("LIPAD_GAS_RIN");           read(val, *, iostat=ios) self%gas_rin
         case("LIPAD_GAS_ROUT");          read(val, *, iostat=ios) self%gas_rout
         case("LIPAD_GAS_TDECAY");        read(val, *, iostat=ios) self%gas_tdecay
         case("LIPAD_GAS_T_SHUTOFF");     read(val, *, iostat=ios) self%gas_t_shutoff;  ltshut = .true.
         case("LIPAD_GAS_DT_SHUTOFF");    read(val, *, iostat=ios) self%gas_dt_shutoff; ldtshut = .true.
         case("LIPAD_GAS_GAMMA");         read(val, *, iostat=ios) self%gas_gamma
         case("LIPAD_GAS_DRAG");            call read_switch(val, self%lgas_drag, ios)
         case("LIPAD_TYPE1");             call read_switch(val, self%ltype1, ios)
         case("LIPAD_TYPE1_CA");          read(val, *, iostat=ios) self%type1_ca
         case("LIPAD_TYPE1_CE");          read(val, *, iostat=ios) self%type1_ce
         case("LIPAD_TYPE1_EDGE_WIDTH");  read(val, *, iostat=ios) self%type1_edge_width
         case("LIPAD_TYPE1_CA_EDGE");     read(val, *, iostat=ios) self%type1_ca_edge
         case("LIPAD_TYPE1_GMMIN");       read(val, *, iostat=ios) self%type1_gmmin
         case("LIPAD_TYPE1_GMMAX");       read(val, *, iostat=ios) self%type1_gmmax
         case("LIPAD_TYPE1_RHILL_OFF");   read(val, *, iostat=ios) self%type1_rhill_off
         case("LIPAD_GAPS");              call read_switch(val, self%lgaps, ios)
         case("LIPAD_GAPS_ALPHA");        read(val, *, iostat=ios) self%gaps_alpha
         case("LIPAD_GAPS_REPULSIVE");    call read_switch(val, self%lgaps_repulsive, ios)
         case("LIPAD_GAPS_EDAMP");        call read_switch(val, self%lgaps_edamp, ios)
         case("LIPAD_SELF_GRAVITY");      call read_switch(val, self%lself_gravity, ios)
         case("LIPAD_SELF_GRAVITY_NPHI"); read(val, *, iostat=ios) self%self_gravity_nphi
         case("LIPAD_DRAG_TS_SPLIT");     read(val, *, iostat=ios) self%drag_ts_split
         case("LIPAD_DRAG_TS_TERMINAL");  read(val, *, iostat=ios) self%drag_ts_terminal
         case("LIPAD_SHORT_TSTOP");       call read_switch(val, self%lshort_tstop, ios)
         case("LIPAD_TAUS_CUT");          read(val, *, iostat=ios) self%taus_cut
         case("LIPAD_BONDI");             call read_switch(val, self%lbondi, ios)
         case("LIPAD_GEN_FILE");          self%gen_file = trim(adjustl(val))
         case("LIPAD_GEN_NEXT");          read(val, *, iostat=ios) self%gen_next
         case("LIPAD_GEN_MASS");          read(val, *, iostat=ios) self%gen_mass
         case("LIPAD_DUST_ACCRETION");    call read_switch(val, self%ldust_accretion, ios)
         case("LIPAD_DUST_SCALE_RATIO");  read(val, *, iostat=ios) self%dust_scale_ratio
         case("LIPAD_DUST_SPLIT_SIGMA_A"); read(val, *, iostat=ios) self%dust_split_sigma_a
         case("LIPAD_MASS_TRANSFER");     call read_switch(val, self%lmass_transfer, ios)
         case("LIPAD_MASS_TRANSFER_SIGMA_A"); read(val, *, iostat=ios) self%mass_transfer_sigma_a
         case("LIPAD_MASS_TRANSFER_WIDEN"); read(val, *, iostat=ios) self%mass_transfer_widen
         case("LIPAD_TURBULENCE");        call read_switch(val, self%lturbulence, ios)
         case("LIPAD_TURB_SHEAR");        call read_switch(val, self%lturb_shear, ios)
         case("LIPAD_TURB_DENSITY_RATIO"); read(val, *, iostat=ios) self%turb_density_ratio
         case("LIPAD_TURB_TAUS_MAX");     read(val, *, iostat=ios) self%turb_taus_max
         case("LIPAD_TURB_CUT");          call read_switch(val, self%lturb_cut, ios)
         case("LIPAD_TURB_STOG_MAX");     read(val, *, iostat=ios) self%turb_stog_max
         case("LIPAD_TURB_FACTOR");       read(val, *, iostat=ios) self%turb_factor
         case("LIPAD_TURB_ALPHA");        read(val, *, iostat=ios) self%turb_alpha
         case("LIPAD_BONDI_RADIUS_MIN");  read(val, *, iostat=ios) self%radius_bondi_min
         case("LIPAD_RADIUS_COLLIDE_MIN"); read(val, *, iostat=ios) self%radius_collide_min
         case("LIPAD_PEBBLE_GROWTH");     call read_switch(val, self%lpebble_growth, ios)
         case("LIPAD_PEBBLE_FRICTION");   call read_switch(val, self%lpebble_friction, ios)
         case("LIPAD_KERNEL_GAMMA");      read(val, *, iostat=ios) self%kernel_gamma
         case("LIPAD_KERNEL_MASS0");      read(val, *, iostat=ios) self%kernel_mass0
         case("LIPAD_COLLISION_KERNEL")
            select case(upper(val))
            case("PHYSICAL")
               self%collision_kernel = LIPAD_KERNEL_PHYSICAL
            case("PRODUCT")
               self%collision_kernel = LIPAD_KERNEL_PRODUCT
            case default
               ios = 1
            end select
         case("LIPAD_DUST")
            select case(upper(val))
            case("DYNAMIC")
               self%ldust_discard = .false.
            case("DISCARD")
               self%ldust_discard = .true.
            case default
               ios = 1
            end select
         case default
            ! Blocks of the dust reservoir and the cancelled entries, read with the generation file (lipad_gen_read_system)
            if ((index(name, "LIPAD_DUST_RESERVOIR_") /= 1) .and. (index(name, "LIPAD_GEN_CANCEL_") /= 1) &
                .and. (trim(name) /= "LIPAD_DUST_SEEDED")) then
               write(*,*) "Unknown LIPAD parameter: ", trim(name)
               call base_util_exit(FAILURE, param%display_unit)
            end if
         end select
         if (ios /= 0) then
            write(*,*) "Invalid value for LIPAD parameter ", trim(name), ": ", trim(val)
            call base_util_exit(FAILURE, param%display_unit)
         end if
      end do

      if ((lQ0 .neqv. lalpha) .or. (lB .neqv. lbeta)) then
         write(*,*) "LIPAD_QSTAR_Q0 and LIPAD_QSTAR_ALPHA, and LIPAD_QSTAR_B and LIPAD_QSTAR_BETA, must be given in pairs"
         call base_util_exit(FAILURE, param%display_unit)
      end if
      if ((self%isolation_nbin < 1) .or. (mod(self%isolation_nbin, 2) == 0)) then
         write(*,*) "LIPAD_ISOLATION_NBIN must be an odd number of at least 1"
         call base_util_exit(FAILURE, param%display_unit)
      end if
      if ((self%nstat_ratio < 1) .or. (self%nbin_r < 1) .or. (self%nbin_s < 1)) then
         write(*,*) "LIPAD_NSTAT_RATIO, LIPAD_NBIN_R and LIPAD_NBIN_S must be at least 1"
         call base_util_exit(FAILURE, param%display_unit)
      end if
      if ((self%rmin_disk > 0.0_DP) .and. (self%rmax_disk > 0.0_DP) .and. (self%rmin_disk >= self%rmax_disk)) then
         write(*,*) "LIPAD_RMIN_DISK must be smaller than LIPAD_RMAX_DISK"
         call base_util_exit(FAILURE, param%display_unit)
      end if
      if ((self%collision_kernel == LIPAD_KERNEL_PRODUCT) .and. &
          ((self%kernel_gamma <= 0.0_DP) .or. (self%kernel_mass0 <= 0.0_DP))) then
         write(*,*) "LIPAD_COLLISION_KERNEL = PRODUCT needs positive LIPAD_KERNEL_GAMMA and LIPAD_KERNEL_MASS0"
         call base_util_exit(FAILURE, param%display_unit)
      end if
      if (ltshut .neqv. ldtshut) then
         write(*,*) "LIPAD_GAS_T_SHUTOFF and LIPAD_GAS_DT_SHUTOFF must be given together"
         call base_util_exit(FAILURE, param%display_unit)
      end if
      if (ltshut .and. (self%gas_t_shutoff >= 0.0_DP) .and. (self%gas_dt_shutoff <= 0.0_DP)) then
         write(*,*) "LIPAD_GAS_DT_SHUTOFF must be positive"
         call base_util_exit(FAILURE, param%display_unit)
      end if
      if ((self%gas_rin < 0.0_DP) .or. (self%gas_rin >= self%gas_rout)) then
         write(*,*) "LIPAD_GAS_RIN must be at least zero and smaller than LIPAD_GAS_ROUT"
         call base_util_exit(FAILURE, param%display_unit)
      end if
      if (self%gas_gamma <= 0.0_DP) then
         write(*,*) "LIPAD_GAS_GAMMA must be positive"
         call base_util_exit(FAILURE, param%display_unit)
      end if
      if ((self%migration_navg < 1) .or. (self%migration_navg > LIPAD_MIGR_NAVG_MAX)) then
         write(*, '(A,I0)') " LIPAD_MIGRATION_NAVG must be at least 1 and at most ", LIPAD_MIGR_NAVG_MAX
         call base_util_exit(FAILURE, param%display_unit)
      end if
      if (self%migration_nhill <= 0.0_DP) then
         write(*,*) "LIPAD_MIGRATION_NHILL must be positive"
         call base_util_exit(FAILURE, param%display_unit)
      end if
      if ((self%type1_ca < 0.0_DP) .or. (self%type1_ce < 0.0_DP) .or. (self%type1_ca_edge < 0.0_DP) .or. &
          (self%type1_edge_width < 0.0_DP) .or. (self%type1_rhill_off < 0.0_DP) .or. &
          (self%type1_gmmin >= self%type1_gmmax)) then
         write(*,*) "LIPAD_TYPE1_* values must not be negative, and LIPAD_TYPE1_GMMIN must be below LIPAD_TYPE1_GMMAX"
         call base_util_exit(FAILURE, param%display_unit)
      end if
      if (self%lgaps .and. (self%gaps_alpha <= 0.0_DP)) then
         write(*,*) "LIPAD_GAPS needs a positive LIPAD_GAPS_ALPHA"
         call base_util_exit(FAILURE, param%display_unit)
      end if
      if (self%lself_gravity .and. ((self%nbin_r < 2) .or. (self%self_gravity_nphi < 0))) then
         write(*,*) "LIPAD_SELF_GRAVITY needs LIPAD_NBIN_R of at least 2 and a LIPAD_SELF_GRAVITY_NPHI that is not negative"
         call base_util_exit(FAILURE, param%display_unit)
      end if
      if (self%lgaps .and. (self%type1_gmmax < huge(1.0_DP))) then
         ! As in LIPAD, which does not read a maximum mass for Type I when gaps are on
         write(*,*) "LIPAD_TYPE1_GMMAX cannot be used with LIPAD_GAPS: the gaps decide which bodies are too big for Type I"
         call base_util_exit(FAILURE, param%display_unit)
      end if
      if (self%lemfrag .and. (upper(param%collision_model) /= "MERGE")) then
         ! Embryo fragmentation is LIPAD's own collision model for embryos and sub-embryos; Fraggle and the bounce model 
         ! are the alternatives to it
         write(*,*) "LIPAD_EMBRYO_FRAGMENTATION needs COLLISION_MODEL = MERGE: it replaces the collision model"
         call base_util_exit(FAILURE, param%display_unit)
      end if
      if ((self%emfrag_rhill < 0.0_DP) .or. any(self%emfrag_restitution(:) < 0.0_DP) .or. (self%emfrag_vfrag < 0.0_DP)) then
         write(*,*) "LIPAD_EMFRAG_RHILL, LIPAD_EMFRAG_RESTITUTION_N and _T, and LIPAD_EMFRAG_VFRAG must not be negative"
         call base_util_exit(FAILURE, param%display_unit)
      end if
      if (self%taus_cut <= 0.0_DP) then
         write(*,*) "LIPAD_TAUS_CUT must be positive"
         call base_util_exit(FAILURE, param%display_unit)
      end if
      ! The Bondi radius needs the stopping times and the mean flow of the pebbles, so it turns on the short stopping times,
      ! as in LIPAD
      if (self%lbondi) self%lshort_tstop = .true.
      ! Turbulence acts through the stopping times, so it too turns them on (LIPAD)
      if (self%lturbulence) then
         if (.not. (self%lturb_shear .or. (self%turb_alpha > 0.0_DP))) then
            write(*,*) "LIPAD_TURBULENCE needs LIPAD_TURB_SHEAR or a positive LIPAD_TURB_ALPHA"
            call base_util_exit(FAILURE, param%display_unit)
         end if
         if (self%lturb_shear .and. ((self%turb_density_ratio <= 0.0_DP) .or. (self%turb_taus_max <= 0.0_DP) &
                                     .or. (self%turb_factor <= 0.0_DP) .or. (self%turb_stog_max <= 0.0_DP))) then
            write(*,*) "LIPAD_TURB_SHEAR needs positive LIPAD_TURB_DENSITY_RATIO, LIPAD_TURB_TAUS_MAX, LIPAD_TURB_FACTOR"
            write(*,*) "and LIPAD_TURB_STOG_MAX"
            call base_util_exit(FAILURE, param%display_unit)
         end if
         self%lshort_tstop = .true.
      end if
      if (self%ldust_accretion) then
         if ((len_trim(self%gen_file) == 0) .or. (self%radius_collide_min <= 0.0_DP) .or. (self%gas_density0 <= 0.0_DP) &
             .or. (self%dust_scale_ratio <= 0.0_DP) .or. (self%dust_split_sigma_a < 0.0_DP)) then
            write(*,*) "LIPAD_DUST_ACCRETION needs LIPAD_GEN_FILE, which seeds the dust, a positive LIPAD_RADIUS_COLLIDE_MIN,"
            write(*,*) "a gas disk, a positive LIPAD_DUST_SCALE_RATIO, and LIPAD_DUST_SPLIT_SIGMA_A not negative"
            call base_util_exit(FAILURE, param%display_unit)
         end if
      end if
      if ((self%mass_transfer_sigma_a < 0.0_DP) .or. (self%mass_transfer_widen < 0)) then
         write(*,*) "LIPAD_MASS_TRANSFER_SIGMA_A and LIPAD_MASS_TRANSFER_WIDEN must not be negative"
         call base_util_exit(FAILURE, param%display_unit)
      end if
      if ((self%drag_ts_split <= 0.0_DP) .or. (self%drag_ts_terminal <= 0.0_DP)) then
         write(*,*) "LIPAD_DRAG_TS_SPLIT and LIPAD_DRAG_TS_TERMINAL must be positive"
         call base_util_exit(FAILURE, param%display_unit)
      end if
      if (self%drag_ts_terminal >= self%drag_ts_split * self%nstat_ratio) then
         write(*,*) "LIPAD_DRAG_TS_TERMINAL N-body steps must be shorter than LIPAD_DRAG_TS_SPLIT statistical steps"
         call base_util_exit(FAILURE, param%display_unit)
      end if

      return

   contains

      function upper(text) result(word)
         !! author: David A. Minton
         !!
         !! Upper-case copy of a value, without surrounding blanks
         implicit none
         character(len=*), intent(in)  :: text
            !! Text of the value
         character(len=:), allocatable :: word
            !! Upper-case value with leading and trailing blanks removed
         word = trim(adjustl(text))
         call swiftest_io_toupper(word)
      end function upper

      subroutine read_switch(text, lval, iostat)
         !! author: David A. Minton
         !!
         !! Reads a T/F switch the way the Swiftest parameter reader does (T, YES, TRUE, or F, NO, FALSE)
         implicit none
         character(len=*), intent(in)  :: text
            !! Text of the value
         logical,          intent(out) :: lval
            !! Value of the switch (false if the text is not recognized)
         integer(I4B),     intent(out) :: iostat
            !! 0 on success, 1 if the text is not a recognized switch
         character(len=:), allocatable :: word

         word = trim(adjustl(text))
         call swiftest_io_toupper(word)
         iostat = 0
         select case(word)
         case("T", "YES", "TRUE", ".TRUE.")
            lval = .true.
         case("F", "NO", "FALSE", ".FALSE.")
            lval = .false.
         case default
            lval = .false.
            iostat = 1
         end select
      end subroutine read_switch

   end subroutine lipad_util_read_param


   module subroutine lipad_util_set_defaults_param(self, param)
      !! author: David A. Minton
      !!
      !! Fills any LIPAD parameter that has not been set with a physical default, converted to the simulation's units.
      !!
      !! The defaults follow the production runs described in Levison, Duncan & Thommes (2012), Section 4, and the input
      !! file distributed with LIPAD version BC: rocky planetesimals of density 3 g/cm^3, a smallest fragment of 1 m, dust
      !! of 30 microns, a disk field from 0.5 to 60 AU, the Benz & Asphaug (1999) disruption law for basalt at 5 km/s, and
      !! sub-embryo migration rates evaluated every 25 y from encounters of 7 Hill radii, averaged over 15 evaluations.
      !! With embryo fragmentation, bodies above 10^-3 solar masses (about 3 Earth masses) always merge, as in that input 
      !! file.
      !! The gas disk shape defaults to the Hayashi (1981) nebula, with a scale height of 0.047 AU at 1 AU.
      !!
      !! The gas mean free path is \( \lambda = \mu m_H / (\sigma_{mol} \rho_g) \). The coefficient \( \mu m_H / \sigma_{mol} \)
      !! is the one built into LIPAD's dragcoef, \( \lambda \rho_g = 8.85 \times 10^{-15} \) in LIPAD's units (solar
      !! masses times G, AU, and years), about 2.0e-8 kg/m^2, which corresponds to molecular hydrogen.
      !!
      !! Reference:
      !!
      !!    Benz, W., Asphaug, E., 1999. Catastrophic disruptions revisited. Icarus 142, 5-20.
      implicit none
      ! Arguments
      class(lipad_parameters),    intent(inout) :: self
         !! LIPAD parameters
      class(swiftest_parameters), intent(in)    :: param
         !! Current run configuration parameters (supplies the unit system and GMTINY)
      ! Internals
      real(DP), parameter :: AU2M         = 1.495978707e11_DP
         !! Astronomical unit in meters (IAU 2012 Resolution B2)
      real(DP), parameter :: DENSITY_SI   = 3000.0_DP
         !! Default planetesimal bulk density (kg/m^3)
      real(DP), parameter :: RFRAG_SI     = 1.0_DP
         !! Default smallest fragment radius (m)
      real(DP), parameter :: RDUST_SI     = 30.0e-6_DP
         !! Default dust radius (m)
      real(DP), parameter :: RMIN_AU      = 0.5_DP
         !! Default inner edge of the disk field (AU)
      real(DP), parameter :: RMAX_AU      = 60.0_DP
         !! Default outer edge of the disk field (AU)
      real(DP), parameter :: QSTAR_Q0_CGS = 9.0e7_DP
         !! Benz & Asphaug (1999) basalt at 5 km/s, strength coefficient (erg/g)
      real(DP), parameter :: QSTAR_B_CGS  = 0.5_DP
         !! Benz & Asphaug (1999) basalt at 5 km/s, gravity coefficient (erg cm^3 / g^2)
      real(DP), parameter :: QSTAR_ALPHA  = -0.36_DP
         !! Benz & Asphaug (1999) basalt at 5 km/s, strength exponent
      real(DP), parameter :: QSTAR_BETA   = 1.36_DP
         !! Benz & Asphaug (1999) basalt at 5 km/s, gravity exponent
      real(DP), parameter :: ERG_PER_G_TO_SI = 1.0e-4_DP
         !! erg/g -> J/kg
      real(DP), parameter :: QSTAR_B_CGS_TO_SI = 1.0e-7_DP
         !! erg cm^3 g^-2 -> (J/kg) / (kg/m^3)
      real(DP), parameter :: NEMBRYO_TRACER = 100.0_DP
         !! Default embryo threshold in units of GMTINY (Levison, Duncan & Thommes 2012, Section 2)
      real(DP), parameter :: GAS_ZS_AU = 0.047_DP
         !! Default gas scale height at 1 AU (AU), as in LIPAD
      real(DP), parameter :: MSUN_KG = 1.98892e30_DP
         !! Solar mass assumed by LIPAD's unit conversions (kg)
      real(DP), parameter :: MIGRATION_DT_Y = 25.0_DP
         !! Default time between evaluations of the migration rates (y), from the input file distributed with LIPAD
      real(DP), parameter :: EMFRAG_MMAX_MSUN = 1.0e-3_DP
         !! Default mass above which bodies always merge (solar masses), from the input file distributed with LIPAD
      real(DP), parameter :: YEAR_S = 365.25_DP * 86400.0_DP
         !! Julian year (s)
      real(DP), parameter :: GAS_MFP_COEF_SI = 8.85e-15_DP / (4 * PI**2) * MSUN_KG / AU2M**2
         !! Gas mean free path times density (kg/m^2), from LIPAD's dragcoef (see above)
      real(DP) :: du2m, mu2kg, tu2s, density_si2sys, spec_energy_si2sys

      du2m = real(param%DU2M, kind=DP)
      mu2kg = real(param%MU2KG, kind=DP)
      tu2s = real(param%TU2S, kind=DP)
      density_si2sys = du2m**3 / mu2kg
      spec_energy_si2sys = (tu2s / du2m)**2

      if (self%density_ps <= 0.0_DP) self%density_ps = DENSITY_SI * density_si2sys
      if (self%radius_frag_min <= 0.0_DP) self%radius_frag_min = RFRAG_SI / du2m
      if (self%radius_dust <= 0.0_DP) self%radius_dust = RDUST_SI / du2m
      if (self%rmin_disk <= 0.0_DP) self%rmin_disk = RMIN_AU * AU2M / du2m
      if (self%rmax_disk <= 0.0_DP) self%rmax_disk = RMAX_AU * AU2M / du2m
      if (self%qstar_radius_ref <= 0.0_DP) self%qstar_radius_ref = 0.01_DP / du2m
      if (self%qstar_Q0 <= 0.0_DP) then
         self%qstar_Q0 = QSTAR_Q0_CGS * ERG_PER_G_TO_SI * spec_energy_si2sys
         self%qstar_alpha = QSTAR_ALPHA
      end if
      if (self%qstar_B <= 0.0_DP) then
         self%qstar_B = QSTAR_B_CGS * QSTAR_B_CGS_TO_SI * spec_energy_si2sys / density_si2sys
         self%qstar_beta = QSTAR_BETA
      end if
      if (self%GMEMBRYO <= 0.0_DP) self%GMEMBRYO = NEMBRYO_TRACER * param%GMTINY
      if (self%gas_r_ref <= 0.0_DP) self%gas_r_ref = AU2M / du2m
      if (self%migration_dt <= 0.0_DP) self%migration_dt = MIGRATION_DT_Y * YEAR_S / tu2s
      if (self%gas_scale_height0 <= 0.0_DP) self%gas_scale_height0 = GAS_ZS_AU * AU2M / du2m
      if (self%emfrag_gmmax <= 0.0_DP) self%emfrag_gmmax = param%GU * EMFRAG_MMAX_MSUN * MSUN_KG / mu2kg
      self%gas_mfp_coef = GAS_MFP_COEF_SI * du2m**2 / mu2kg

      ! The largest planetesimal a tracer can hold is one with the tracer threshold mass
      self%radius_ps_max = (3 * param%GMTINY / (4 * PI * param%GU * self%density_ps))**THIRD

      return
   end subroutine lipad_util_set_defaults_param


   pure module function lipad_util_gas_factor_param(self, t) result(fac)
      !! author: David A. Minton
      !!
      !! Gas density at time t relative to its initial value: an exponential decay on gas_tdecay, times a linear ramp down
      !! to zero that starts at gas_t_shutoff and lasts gas_dt_shutoff. Zero when there is no gas disk.
      !!
      !! Adapted from LIPAD routine a_drag1 (Levison, Duncan & Thommes 2012; swift_lipadBC.f).
      implicit none
      ! Arguments
      class(lipad_parameters), intent(in) :: self
         !! LIPAD parameters
      real(DP),                intent(in) :: t
         !! Simulation time
      ! Result
      real(DP)                            :: fac
         !! Gas density at time t relative to its initial value

      fac = 0.0_DP
      if (self%gas_density0 <= 0.0_DP) return
      fac = 1.0_DP
      if (self%gas_tdecay > 0.0_DP) fac = exp(-t / self%gas_tdecay)
      if ((self%gas_t_shutoff >= 0.0_DP) .and. (t > self%gas_t_shutoff)) then
         fac = fac * max(1.0_DP - (t - self%gas_t_shutoff) / self%gas_dt_shutoff, 0.0_DP)
      end if

      return
   end function lipad_util_gas_factor_param


   module subroutine lipad_util_register_ledger_entries_system(self, param)
      !! author: David A. Minton
      !!
      !! Registers the ledger entries of a SyMBA run, plus one for each active LIPAD process that changes the energy or 
      !! angular momentum of the system:
      !!
      !! - "gas_drag": aerodynamic drag from the gas disk (lipad_gas_drag_system and lipad_gas_drift_pl)
      !! - "type1": Type I migration and eccentricity and inclination damping by the gas disk (lipad_gas_type1_system)
      !! - "dust_discard": the dust tracers removed when LIPAD_DUST = DISCARD (lipad_util_discard_dust_system)
      !! - "collisional_damping": the kinetic energy dissipated in statistical collisions between tracers
      !!   (lipad_collide_damping_system)
      !! - "viscous_stirring": the energy that statistical gravitational encounters give to tracers (lipad_stir_viscous_system)
      !! - "dynamical_friction": the energy that dynamical friction takes from tracers and sub-embryos (lipad_dynfric_system)
      !! - "promotion": the small changes in mass and energy when tracers become sub-embryos (lipad_util_promote_system)
      !! - "subembryo_encounters": the energy and angular momentum that sub-embryos give tracers in close encounters, where
      !!   the tracer is pulled and the sub-embryo is not (lipad_kick_encounter_pair_gm)
      !! - "subembryo_migration": the energy and angular momentum that planetesimal-driven migration gives sub-embryos
      !!   (lipad_migrate_system)
      !! - "subembryo_accretion": the energy and angular momentum the tracers lose when a sub-embryo accretes them, because
      !!   the sub-embryo keeps its own velocity (lipad_util_generate_collision_system)
      !! - "embryo_fragmentation": the changes in energy, angular momentum, and mass when bounced pairs exchange mass,
      !!   tracers are generated from the ejecta, and disrupted bodies become tracers (lipad_emfrag_update_system and
      !!   lipad_emfrag_collide_system). The bounces themselves are collisions, booked with them
      !! - "dust_accretion": the tracers that pebbles grown by dust are split into
      !! - "tracer_generation": the energy, angular momentum and mass of the tracers added from LIPAD_GEN_FILE
      !! - "turbulence": the turbulent kicks on tracers, in the statistical step and within the drift (lipad_gas)
      !! - "pebble_angmom": the angular momentum that sub-embryos receive, a little at each statistical step, in place of
      !!   what they did not get from the pebbles they accreted (lipad_gas_pebble_lz_kick_system)
      !! - "mass_transfer": with LIPAD_MASS_TRANSFER_SIGMA_A, the tracers moved to the orbits of the tracers they copy, and
      !!   the angular momentum given back to their neighbors (lipad_collide_mass_transfer_system)
      !!
      !! Nothing is registered unless energy is tracked (param%lenergy). The LIPAD parameters must already be read.
      implicit none
      ! Arguments
      class(lipad_nbody_system),  target, intent(inout) :: self
         !! LIPAD nbody system object
      class(swiftest_parameters), intent(in)    :: param
         !! Current run configuration parameters
      ! Internals
      integer(I4B) :: id

      call symba_util_register_ledger_entries_system(self, param)
      if (.not. param%lenergy) return
      if ((self%lipad_param%gas_density0 > 0.0_DP) .and. self%lipad_param%lgas_drag) id = self%register_ledger("gas_drag")
      if ((self%lipad_param%gas_density0 > 0.0_DP) .and. self%lipad_param%ltype1) id = self%register_ledger("type1")
      if (self%lipad_param%ldust_discard) id = self%register_ledger("dust_discard")
      if (self%lipad_param%lcollisional_damping) id = self%register_ledger("collisional_damping")
      if (self%lipad_param%lviscous_stirring) id = self%register_ledger("viscous_stirring")
      if (self%lipad_param%ldynamical_friction) id = self%register_ledger("dynamical_friction")
      if (self%lipad_param%lself_gravity) id = self%register_ledger("self_gravity")
      if (self%lipad_param%lfragmentation .or. (self%lipad_param%collision_kernel == LIPAD_KERNEL_PRODUCT)) &
         id = self%register_ledger("promotion")
      if (self%lipad_param%GMEMBRYO > param%GMTINY) id = self%register_ledger("subembryo_encounters")
      if (self%lipad_param%lmigration .and. (self%lipad_param%GMEMBRYO > param%GMTINY)) &
         id = self%register_ledger("subembryo_migration")
      if (self%lipad_param%GMEMBRYO > param%GMTINY) id = self%register_ledger("subembryo_accretion")
      if (self%lipad_param%lemfrag) id = self%register_ledger("embryo_fragmentation")
      if (self%lipad_param%lturbulence) id = self%register_ledger("turbulence")
      if (len_trim(self%lipad_param%gen_file) > 0) id = self%register_ledger("tracer_generation")
      if (self%lipad_param%ldust_accretion) id = self%register_ledger("dust_accretion")
      if (self%lipad_param%lmass_transfer .and. (self%lipad_param%mass_transfer_sigma_a > 0.0_DP)) &
         id = self%register_ledger("mass_transfer")
      if (self%lipad_param%lshort_tstop .and. (self%lipad_param%GMEMBRYO > param%GMTINY)) &
         id = self%register_ledger("pebble_angmom")

      return
   end subroutine lipad_util_register_ledger_entries_system


   module subroutine lipad_util_discard_dust_system(self, param)
      !! author: David A. Minton
      !!
      !! Removes every dust tracer (planetesimals smaller than the smallest fragment) from the system, as LIPAD's
      !! production runs do with the input option to discard the smallest fragments. The energy, angular momentum, and 
      !! mass the dust carried are booked in the "dust_discard" ledger entry.
      !!
      !! This is for runs that do not need the dust, and for comparisons with LIPAD. With LIPAD_DUST = DYNAMIC (the 
      !! default) dust is followed instead, using the terminal velocity approximation of lipad_gas_drift_pl.
      implicit none
      ! Arguments
      class(lipad_nbody_system),  target, intent(inout) :: self
         !! LIPAD nbody system object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      ! Internals
      integer(I4B) :: i, npl, id
      real(DP) :: E_before, GM_discard
      real(DP), dimension(NDIM) :: L_before
      logical, dimension(:), allocatable :: ldust
      class(lipad_pl), pointer :: pl

      call lipad_parts(self, pl=pl)
      npl = pl%nbody
      if (npl == 0) return
      call pl%classify(param, self%lipad_param)
      allocate(ldust(npl))
      ldust(1:npl) = (pl%status(1:npl) /= INACTIVE) .and. (pl%lipad_class(1:npl) == LIPAD_CLASS_DUST)
      if (.not. any(ldust)) return

      if (param%lenergy) then
         call self%get_energy_and_momentum(param)
         E_before = self%te
         L_before(:) = self%L_total(:)
         GM_discard = sum(pl%Gmass(1:npl), ldust)
      end if

      do i = 1, npl
         if (.not. ldust(i)) cycle
         pl%ldiscard(i) = .true.
         pl%status(i) = INACTIVE
         call pl%info(i)%set_value(status="DISCARDED_DUST", discard_time=self%t, discard_rh=pl%rh(:, i), &
                                   discard_vh=pl%vh(:, i))
      end do
      call pl%rearray(self, param)
      ! The heliocentric velocities are the state between steps; the barycentric ones follow from them
      call pl%vh2vb(self%cb)

      if (param%lenergy) then
         call self%get_energy_and_momentum(param)
         id = self%get_ledger_id("dust_discard")
         call self%book_ledger(id, dE=self%te - E_before, dL=self%L_total(:) - L_before(:), dGM=-GM_discard)
      end if

      self%lfield_current = .false.

      return
   end subroutine lipad_util_discard_dust_system


   module subroutine lipad_util_promote_system(self, param)
      !! author: David A. Minton
      !!
      !! Promotes to sub-embryos the tracers whose planetesimals have grown to the tracer's whole mass, so that each stands
      !! for a single body (LIPAD routine discard_promo). From then on the body is followed by the N-body integrator: it
      !! pulls on and is pulled by the other sub-embryos and embryos, and it no longer takes part in the statistical
      !! operators as a tracer.
      !!
      !! Body classes are decided by mass, so a promoted body's mass is raised to just above GMTINY, as LIPAD does. This is
      !! only a small change when tracers are given masses just below GMTINY, which LIPAD requires (to a part in 1e10). A
      !! tracer more than a part in 1e6 below GMTINY is not promoted, so that its mass never changes by more than that,
      !! and a warning is written the first time this happens. The changes in mass, energy and angular momentum, which
      !! include the new gravitational pairs, are booked in the "promotion" ledger entry.
      implicit none
      ! Arguments
      class(lipad_nbody_system),  target, intent(inout) :: self
         !! LIPAD nbody system object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      ! Internals
      real(DP), parameter :: MOFF = 1.0e-10_DP
         !! The promoted mass is GMTINY * (1 + 2 MOFF) (LIPAD's MOFF)
      real(DP), parameter :: PROMOTE_TOL = 1.0e-6_DP
         !! Tracers lighter than GMTINY * (1 - PROMOTE_TOL) are not promoted
      integer(I4B) :: i, npl, id
      real(DP) :: E_before, GM_before, GM_new
      real(DP), dimension(NDIM) :: L_before
      logical, dimension(:), allocatable :: lpromote
      class(lipad_pl), pointer :: pl

      if (.not. (self%lipad_param%lfragmentation .or. (self%lipad_param%collision_kernel == LIPAD_KERNEL_PRODUCT))) return
      call lipad_parts(self, pl=pl)
      npl = pl%nbody
      if (npl == 0) return
      allocate(lpromote(npl))
      lpromote(1:npl) = (pl%status(1:npl) /= INACTIVE) .and. (pl%Gmass(1:npl) < param%GMTINY) &
                        .and. (pl%mass_ps(1:npl) >= pl%mass(1:npl))
      if (.not. any(lpromote)) return
      if (any(lpromote(1:npl) .and. (pl%Gmass(1:npl) < param%GMTINY * (1.0_DP - PROMOTE_TOL)))) then
         if (.not. self%lpromote_warned) then
            write(*, '(A)') " LIPAD: a tracer stands for a single body (its planetesimal mass equals its mass) but is " &
               // "too light to be promoted to a sub-embryo; give tracers masses just below GMTINY for them to be " &
               // "promoted."
            self%lpromote_warned = .true.
         end if
         lpromote(1:npl) = lpromote(1:npl) .and. (pl%Gmass(1:npl) >= param%GMTINY * (1.0_DP - PROMOTE_TOL))
         if (.not. any(lpromote)) return
      end if

      if (param%lenergy) then
         call self%get_energy_and_momentum(param)
         E_before = self%te
         L_before(:) = self%L_total(:)
      end if
      GM_before = sum(pl%Gmass(1:npl), lpromote)

      GM_new = param%GMTINY * (1.0_DP + 2 * MOFF)
      do i = 1, npl
         if (.not. lpromote(i)) cycle
         pl%Gmass(i) = GM_new
         pl%mass(i) = GM_new / param%GU
         pl%radius(i) = (3 * pl%mass(i) / (4 * PI * pl%density(i)))**THIRD
         ! A sub-embryo has no mass transfer account (LIPAD resets fracm and delm on promotion)
         pl%mxfer_frac(i) = 1.0_DP
         if (size(pl%mxfer_dm, 1) > 0) pl%mxfer_dm(:, i) = 0.0_DP
      end do
      call pl%classify(param, self%lipad_param)
      ! Re-sorts by mass and rebuilds the lists of interacting pairs, as after a collision
      call pl%rearray(self, param)
      call pl%vh2vb(self%cb)
      self%lpromoted = .true.

      if (param%lenergy) then
         call self%get_energy_and_momentum(param)
         id = self%get_ledger_id("promotion")
         call self%book_ledger(id, dE=self%te - E_before, dL=self%L_total(:) - L_before(:), &
                               dGM=count(lpromote) * GM_new - GM_before)
      end if

      self%lfield_current = .false.

      return
   end subroutine lipad_util_promote_system


   elemental module subroutine lipad_util_kahan_add(sum, comp, x)
      !! author: David A. Minton
      !!
      !! Adds x to a running sum with Kahan compensated summation. The true sum is approximately sum - comp.
      !!
      !! Reference:
      !!
      !!    Kahan, W., 1965. Further remarks on reducing truncation errors. Commun. ACM 8, 40.
      implicit none
      ! Arguments
      real(DP), intent(inout) :: sum
         !! Running sum
      real(DP), intent(inout) :: comp
         !! Running compensation (the low-order part lost from sum)
      real(DP), intent(in)    :: x
         !! Value to add
      ! Internals
      real(DP) :: y, t

      y = x - comp
      t = sum + y
      comp = (t - sum) - y
      sum = t

      return
   end subroutine lipad_util_kahan_add


   module subroutine lipad_util_classify_pl(self, param, lipad_param)
      !! author: David A. Minton
      !!
      !! Assigns each body its LIPAD class. Bodies at or above GMEMBRYO are embryos and those between GMTINY and GMEMBRYO are
      !! sub-embryos. Below GMTINY a body is a tracer, or dust if its planetesimals are smaller than the smallest fragment.
      !! Embryos and sub-embryos represent exactly one body, so their planetesimal mass and radius are their own.
      !!
      !! In LIPAD the class is implicit in a body's position in an array sorted by mass, so the array is re-sorted whenever
      !! a body changes class. Here the class is an explicit flag and no reordering is needed.
      implicit none
      ! Arguments
      class(lipad_pl),            intent(inout) :: self
         !! LIPAD massive body object
      class(swiftest_parameters), intent(in)    :: param
         !! Current run configuration parameters
      type(lipad_parameters),     intent(in)    :: lipad_param
         !! LIPAD run configuration parameters
      ! Internals
      integer(I4B) :: i

      associate(pl => self, npl => self%nbody)
         do i = 1, npl
            if (pl%Gmass(i) >= lipad_param%GMEMBRYO) then
               pl%lipad_class(i) = LIPAD_CLASS_EMBRYO
            else if (pl%Gmass(i) >= param%GMTINY) then
               pl%lipad_class(i) = LIPAD_CLASS_SUBEMBRYO
            else if (pl%radius_ps(i) < lipad_param%radius_frag_min) then
               pl%lipad_class(i) = LIPAD_CLASS_DUST
            else
               pl%lipad_class(i) = LIPAD_CLASS_TRACER
            end if

            if ((pl%lipad_class(i) == LIPAD_CLASS_EMBRYO) .or. (pl%lipad_class(i) == LIPAD_CLASS_SUBEMBRYO)) then
               pl%mass_ps(i) = pl%mass(i)
               pl%mass_ps_comp(i) = 0.0_DP
               pl%radius_ps(i) = pl%radius(i)
            end if
         end do
      end associate

      return
   end subroutine lipad_util_classify_pl


   module function lipad_util_get_nplanetesimal_pl(self) result(nps)
      !! author: David A. Minton
      !!
      !! Number of planetesimals each body represents, \( N = m_{tr} / m_{ps} \). This is a real number, not an integer,
      !! because a tracer statistically represents part of a size distribution (Levison, Duncan & Thommes 2012, Section 2).
      !! It is 1 for embryos and sub-embryos.
      implicit none
      ! Arguments
      class(lipad_pl), intent(in) :: self
         !! LIPAD massive body object
      ! Result
      real(DP), dimension(self%nbody) :: nps
         !! Number of planetesimals each body represents (1 for embryos and sub-embryos)

      associate(pl => self, npl => self%nbody)
         where(((pl%lipad_class(1:npl) == LIPAD_CLASS_TRACER) .or. (pl%lipad_class(1:npl) == LIPAD_CLASS_DUST)) &
               .and. (pl%mass_ps(1:npl) > 0.0_DP))
            nps(:) = pl%mass(1:npl) / pl%mass_ps(1:npl)
         elsewhere
            nps(:) = 1.0_DP
         end where
      end associate

      return
   end function lipad_util_get_nplanetesimal_pl


   module subroutine lipad_util_add_mass_ps_pl(self, i, dmass)
      !! author: David A. Minton
      !!
      !! Changes the mass of each planetesimal a body represents, using compensated summation so that the many small changes
      !! from repeated collisions are not lost, and updates the planetesimal radius. The tracer's own mass does not change:
      !! growth or erosion changes the number of planetesimals it represents, not the mass it carries.
      implicit none
      ! Arguments
      class(lipad_pl), intent(inout) :: self
         !! LIPAD massive body object
      integer(I4B),    intent(in)    :: i
         !! Index of the body
      real(DP),        intent(in)    :: dmass
         !! Mass to add to each of its planetesimals (negative to remove)

      associate(pl => self)
         call lipad_util_kahan_add(pl%mass_ps(i), pl%mass_ps_comp(i), dmass)
         pl%radius_ps(i) = (3 * (pl%mass_ps(i) - pl%mass_ps_comp(i)) / (4 * PI * pl%density(i)))**THIRD
      end associate

      return
   end subroutine lipad_util_add_mass_ps_pl


   module subroutine lipad_util_set_radius_ps_pl(self)
      !! author: David A. Minton
      !!
      !! Recomputes the planetesimal radius of every tracer and dust tracer from its planetesimal mass and bulk density.
      implicit none
      ! Arguments
      class(lipad_pl), intent(inout) :: self
         !! LIPAD massive body object

      associate(pl => self, npl => self%nbody)
         where(((pl%lipad_class(1:npl) == LIPAD_CLASS_TRACER) .or. (pl%lipad_class(1:npl) == LIPAD_CLASS_DUST)) &
               .and. (pl%density(1:npl) > 0.0_DP))
            pl%radius_ps(1:npl) = (3 * (pl%mass_ps(1:npl) - pl%mass_ps_comp(1:npl)) / (4 * PI * pl%density(1:npl)))**THIRD
         end where
      end associate

      return
   end subroutine lipad_util_set_radius_ps_pl


   module subroutine lipad_util_setup_pl(self, n, param)
      !! author: David A. Minton
      !!
      !! Allocate LIPAD massive body structure
      implicit none
      ! Arguments
      class(lipad_pl),            intent(inout) :: self
         !! LIPAD massive body object
      integer(I4B),               intent(in)    :: n
         !! Number of particles to allocate space for
      class(swiftest_parameters), intent(in)    :: param
         !! Current run configuration parameters

      ! Call allocation method for parent class (pass polymorphic self so dealloc dispatches to lipad_util_dealloc_pl)
      call symba_util_setup_pl(self, n, param)
      if (n < 0) return

      allocate(self%lipad_class(n))
      allocate(self%drag_regime(n))
      allocate(self%tstop(n))
      allocate(self%lz_pending(n))
      allocate(self%dust_growth(n))
      allocate(self%mxfer_frac(n))
      allocate(self%mxfer_dm(max(lipad_nmxfer_state - 1, 0), n))
      allocate(self%mass_ps(n))
      allocate(self%mass_ps_comp(n))
      allocate(self%radius_ps(n))
      allocate(self%migr_count(n))
      allocate(self%migr_accel(n))
      allocate(self%migr_dadt(max(lipad_nmigr_state - 2, 0), n))
      allocate(self%emfrag_partner(n))
      allocate(self%emfrag_mass(n))
      allocate(self%emfrag_radius_ps(n))
      allocate(self%emfrag_q(n))

      self%lipad_class(:) = LIPAD_CLASS_UNSET
      self%drag_regime(:) = LIPAD_DRAG_SPLIT
      self%tstop(:) = LIPAD_TSTOP_NONE
      self%lz_pending(:) = 0.0_DP
      self%dust_growth(:) = 1.0_DP
      self%mxfer_frac(:) = 1.0_DP
      self%mxfer_dm(:,:) = 0.0_DP
      self%mass_ps(:) = 0.0_DP
      self%mass_ps_comp(:) = 0.0_DP
      self%radius_ps(:) = 0.0_DP
      self%migr_count(:) = 0
      self%migr_accel(:) = 0.0_DP
      self%migr_dadt(:,:) = 0.0_DP
      self%emfrag_partner(:) = 0
      self%emfrag_mass(:) = 0.0_DP
      self%emfrag_radius_ps(:) = -1.0_DP
      self%emfrag_q(:) = 0.0_DP

      return
   end subroutine lipad_util_setup_pl


   module subroutine lipad_util_dealloc_pl(self)
      !! author: David A. Minton
      !!
      !! Deallocates all allocatable arrays
      implicit none
      ! Arguments
      class(lipad_pl), intent(inout) :: self
         !! LIPAD massive body object

      if (allocated(self%lipad_class)) deallocate(self%lipad_class)
      if (allocated(self%drag_regime)) deallocate(self%drag_regime)
      if (allocated(self%tstop)) deallocate(self%tstop)
      if (allocated(self%lz_pending)) deallocate(self%lz_pending)
      if (allocated(self%dust_growth)) deallocate(self%dust_growth)
      if (allocated(self%mxfer_frac)) deallocate(self%mxfer_frac)
      if (allocated(self%mxfer_dm)) deallocate(self%mxfer_dm)
      if (allocated(self%mass_ps)) deallocate(self%mass_ps)
      if (allocated(self%mass_ps_comp)) deallocate(self%mass_ps_comp)
      if (allocated(self%radius_ps)) deallocate(self%radius_ps)
      if (allocated(self%migr_count)) deallocate(self%migr_count)
      if (allocated(self%migr_accel)) deallocate(self%migr_accel)
      if (allocated(self%migr_dadt)) deallocate(self%migr_dadt)
      if (allocated(self%emfrag_partner)) deallocate(self%emfrag_partner)
      if (allocated(self%emfrag_mass)) deallocate(self%emfrag_mass)
      if (allocated(self%emfrag_radius_ps)) deallocate(self%emfrag_radius_ps)
      if (allocated(self%emfrag_q)) deallocate(self%emfrag_q)

      call self%symba_pl%dealloc()

      return
   end subroutine lipad_util_dealloc_pl


   module subroutine lipad_util_append_pl(self, source, lsource_mask)
      !! author: David A. Minton
      !!
      !! Append components from one massive body object to another.
      !! This method will automatically resize the destination body if it is too small
      implicit none
      ! Arguments
      class(lipad_pl),       intent(inout) :: self
         !! LIPAD massive body object
      class(swiftest_body),  intent(in)    :: source
         !! Source object to append
      logical, dimension(:), intent(in)    :: lsource_mask
         !! Logical mask indicating which elements to append to

      select type(source)
      class is (lipad_pl)
         call util_append(self%lipad_class, source%lipad_class, lsource_mask=lsource_mask)
         call util_append(self%drag_regime, source%drag_regime, lsource_mask=lsource_mask)
         call util_append(self%tstop, source%tstop, lsource_mask=lsource_mask)
         call util_append(self%lz_pending, source%lz_pending, lsource_mask=lsource_mask)
         call util_append(self%dust_growth, source%dust_growth, lsource_mask=lsource_mask)
         call util_append(self%mxfer_frac, source%mxfer_frac, lsource_mask=lsource_mask)
         call lipad_util_append_rows(self%mxfer_dm, source%mxfer_dm, lsource_mask)
         call util_append(self%mass_ps, source%mass_ps, lsource_mask=lsource_mask)
         call util_append(self%mass_ps_comp, source%mass_ps_comp, lsource_mask=lsource_mask)
         call util_append(self%radius_ps, source%radius_ps, lsource_mask=lsource_mask)
         call util_append(self%migr_count, source%migr_count, lsource_mask=lsource_mask)
         call util_append(self%migr_accel, source%migr_accel, lsource_mask=lsource_mask)
         call lipad_util_append_rows(self%migr_dadt, source%migr_dadt, lsource_mask)
         call util_append(self%emfrag_partner, source%emfrag_partner, lsource_mask=lsource_mask)
         call util_append(self%emfrag_mass, source%emfrag_mass, lsource_mask=lsource_mask)
         call util_append(self%emfrag_radius_ps, source%emfrag_radius_ps, lsource_mask=lsource_mask)
         call util_append(self%emfrag_q, source%emfrag_q, lsource_mask=lsource_mask)
         call symba_util_append_pl(self, source, lsource_mask)
      class default
         write(*,*) "Invalid object passed to the append method. Source must be of class lipad_pl or its descendents!"
         call base_util_exit(FAILURE)
      end select

      return
   end subroutine lipad_util_append_pl


   module subroutine lipad_util_fill_pl(self, inserts, lfill_list)
      !! author: David A. Minton
      !!
      !! Insert new LIPAD massive body structure into an old one.
      !! This is the inverse of a spill operation.
      implicit none
      ! Arguments
      class(lipad_pl),       intent(inout) :: self
         !! LIPAD massive body object
      class(swiftest_body),  intent(in)    :: inserts
         !! Inserted object
      logical, dimension(:), intent(in)    :: lfill_list
         !! Logical array of bodies to merge into the keeps

      associate(keeps => self)
         select type(inserts)
         class is (lipad_pl)
            call util_fill(keeps%lipad_class, inserts%lipad_class, lfill_list)
            call util_fill(keeps%drag_regime, inserts%drag_regime, lfill_list)
            call util_fill(keeps%tstop, inserts%tstop, lfill_list)
            call util_fill(keeps%lz_pending, inserts%lz_pending, lfill_list)
            call util_fill(keeps%dust_growth, inserts%dust_growth, lfill_list)
            call util_fill(keeps%mxfer_frac, inserts%mxfer_frac, lfill_list)
            call lipad_util_fill_rows(keeps%mxfer_dm, inserts%mxfer_dm, lfill_list)
            call util_fill(keeps%mass_ps, inserts%mass_ps, lfill_list)
            call util_fill(keeps%mass_ps_comp, inserts%mass_ps_comp, lfill_list)
            call util_fill(keeps%radius_ps, inserts%radius_ps, lfill_list)
            call util_fill(keeps%migr_count, inserts%migr_count, lfill_list)
            call util_fill(keeps%migr_accel, inserts%migr_accel, lfill_list)
            call lipad_util_fill_rows(keeps%migr_dadt, inserts%migr_dadt, lfill_list)
            call util_fill(keeps%emfrag_partner, inserts%emfrag_partner, lfill_list)
            call util_fill(keeps%emfrag_mass, inserts%emfrag_mass, lfill_list)
            call util_fill(keeps%emfrag_radius_ps, inserts%emfrag_radius_ps, lfill_list)
            call util_fill(keeps%emfrag_q, inserts%emfrag_q, lfill_list)
            call symba_util_fill_pl(keeps, inserts, lfill_list)
         class default
            write(*,*) "Invalid object passed to the fill method. Source must be of class lipad_pl or its descendents!"
            call base_util_exit(FAILURE)
         end select
      end associate

      return
   end subroutine lipad_util_fill_pl


   module subroutine lipad_util_resize_pl(self, nnew)
      !! author: David A. Minton
      !!
      !! Checks the current size of a LIPAD massive body object against the requested size and resizes it if it is too small.
      implicit none
      ! Arguments
      class(lipad_pl), intent(inout) :: self
         !! LIPAD massive body object
      integer(I4B),    intent(in)    :: nnew
         !! New size needed

      call util_resize(self%lipad_class, nnew)
      call util_resize(self%drag_regime, nnew)
      call util_resize(self%tstop, nnew)
      call util_resize(self%lz_pending, nnew)
      call util_resize(self%dust_growth, nnew)
      call util_resize(self%mxfer_frac, nnew)
      call lipad_util_resize_rows(self%mxfer_dm, nnew)
      call util_resize(self%mass_ps, nnew)
      call util_resize(self%mass_ps_comp, nnew)
      call util_resize(self%radius_ps, nnew)
      call util_resize(self%migr_count, nnew)
      call util_resize(self%migr_accel, nnew)
      call lipad_util_resize_rows(self%migr_dadt, nnew)
      call util_resize(self%emfrag_partner, nnew)
      call util_resize(self%emfrag_mass, nnew)
      call util_resize(self%emfrag_radius_ps, nnew)
      call util_resize(self%emfrag_q, nnew)

      call symba_util_resize_pl(self, nnew)

      return
   end subroutine lipad_util_resize_pl


   module subroutine lipad_util_sort_pl(self, sortby, ascending)
      !! author: David A. Minton
      !!
      !! Sort a LIPAD massive body object in-place.
      !! sortby is a string indicating which array component to sort.
      implicit none
      ! Arguments
      class(lipad_pl), intent(inout) :: self
         !! LIPAD massive body object
      character(*),    intent(in)    :: sortby
         !! Sorting attribute
      logical,         intent(in)    :: ascending
         !! Logical flag indicating whether or not the sorting should be in ascending or descending order
      ! Internals
      integer(I4B), dimension(:), allocatable :: ind
      integer(I4B)                            :: direction

      if (self%nbody == 0) return

      if (ascending) then
         direction = 1
      else
         direction = -1
      end if

      associate(pl => self, npl => self%nbody)
         select case(sortby)
         case("lipad_class")
            call util_sort(direction * pl%lipad_class(1:npl), ind)
         case("mass_ps")
            call util_sort(direction * pl%mass_ps(1:npl), ind)
         case("radius_ps")
            call util_sort(direction * pl%radius_ps(1:npl), ind)
         case default ! Look for components in the parent class
            call symba_util_sort_pl(pl, sortby, ascending)
            return
         end select

         call pl%rearrange(ind)
      end associate

      return
   end subroutine lipad_util_sort_pl


   module subroutine lipad_util_sort_rearrange_pl(self, ind)
      !! author: David A. Minton
      !!
      !! Rearrange LIPAD massive body structure in-place from an index list.
      !! This is a helper utility used to make polymorphic sorting work on Swiftest structures.
      implicit none
      ! Arguments
      class(lipad_pl),               intent(inout) :: self
         !! LIPAD massive body object
      integer(I4B),    dimension(:), intent(in)    :: ind
         !! Index array used to restructure the body (should contain all 1:n index values in the desired order)

      associate(pl => self, npl => self%nbody)
         call util_sort_rearrange(pl%lipad_class, ind, npl)
         call util_sort_rearrange(pl%drag_regime, ind, npl)
         call util_sort_rearrange(pl%tstop, ind, npl)
         call util_sort_rearrange(pl%lz_pending, ind, npl)
         call util_sort_rearrange(pl%dust_growth, ind, npl)
         call util_sort_rearrange(pl%mxfer_frac, ind, npl)
         if (allocated(pl%mxfer_dm) .and. (npl > 0)) pl%mxfer_dm(:, 1:npl) = pl%mxfer_dm(:, ind(1:npl))
         call util_sort_rearrange(pl%mass_ps, ind, npl)
         call util_sort_rearrange(pl%mass_ps_comp, ind, npl)
         call util_sort_rearrange(pl%radius_ps, ind, npl)
         call util_sort_rearrange(pl%migr_count, ind, npl)
         call util_sort_rearrange(pl%migr_accel, ind, npl)
         if (allocated(pl%migr_dadt) .and. (npl > 0)) pl%migr_dadt(:, 1:npl) = pl%migr_dadt(:, ind(1:npl))
         call util_sort_rearrange(pl%emfrag_partner, ind, npl)
         call util_sort_rearrange(pl%emfrag_mass, ind, npl)
         call util_sort_rearrange(pl%emfrag_radius_ps, ind, npl)
         call util_sort_rearrange(pl%emfrag_q, ind, npl)
         call symba_util_sort_rearrange_pl(pl, ind)
      end associate

      return
   end subroutine lipad_util_sort_rearrange_pl


   module subroutine lipad_util_xv2aei_pl(self, cb)
      !! author: David A. Minton
      !!
      !! Updates the semimajor axis, eccentricity, and inclination of tracers and dust from their heliocentric position and 
      !! velocity. These are the only orbital elements the disk field uses, so the node, argument of pericenter, and anomaly 
      !! that a full conversion (xv2el) computes are skipped. Elements of embryos and sub-embryos are left unchanged.
      implicit none
      ! Arguments
      class(lipad_pl),    intent(inout) :: self
         !! LIPAD massive body object
      class(swiftest_cb), intent(inout) :: cb
         !! Central body object
      ! Internals
      integer(I4B) :: i
      real(DP)     :: q, hx, hy, hz, h

      if (self%nbody == 0) return
      call self%set_mu(cb)
      call ensure_size(self%a)
      call ensure_size(self%e)
      call ensure_size(self%inc)

      associate(pl => self, npl => self%nbody)
         do i = 1, npl
            if ((pl%lipad_class(i) /= LIPAD_CLASS_TRACER) .and. (pl%lipad_class(i) /= LIPAD_CLASS_DUST)) cycle
            call swiftest_orbel_xv2aeq(pl%mu(i), pl%rh(1, i), pl%rh(2, i), pl%rh(3, i), pl%vh(1, i), pl%vh(2, i), pl%vh(3, i), &
                                       pl%a(i), pl%e(i), q)
            hx = pl%rh(2, i) * pl%vh(3, i) - pl%rh(3, i) * pl%vh(2, i)
            hy = pl%rh(3, i) * pl%vh(1, i) - pl%rh(1, i) * pl%vh(3, i)
            hz = pl%rh(1, i) * pl%vh(2, i) - pl%rh(2, i) * pl%vh(1, i)
            h = sqrt(hx * hx + hy * hy + hz * hz)
            if (h > 0.0_DP) then
               pl%inc(i) = acos(max(-1.0_DP, min(1.0_DP, hz / h)))
            else
               pl%inc(i) = 0.0_DP
            end if
         end do
      end associate

      return

   contains

      subroutine ensure_size(arr)
         !! author: David A. Minton
         !!
         !! Allocates an element array if it is missing or too small. Unlike xv2el, an array that is already large enough 
         !! is reused rather than reallocated on every call
         implicit none
         real(DP), dimension(:), allocatable, intent(inout) :: arr
            !! Orbital element array

         if (allocated(arr)) then
            if (size(arr) >= self%nbody) return
            deallocate(arr)
         end if
         allocate(arr(self%nbody))
         arr(:) = 0.0_DP
      end subroutine ensure_size

   end subroutine lipad_util_xv2aei_pl


   module subroutine lipad_util_rearray_pl(self, nbody_system, param)
      !! author: David A. Minton
      !!
      !! Removes discarded bodies and adds the products of collisions, as in SyMBA, then marks the disk field, orbital 
      !! elements, and classes as out of date so that the next statistical step rebuilds them. SyMBA sorts the bodies by id
      !! before it sorts them by mass, so that tracers of equal mass keep the order a restarted run reads them in.
      implicit none
      ! Arguments
      class(lipad_pl),              intent(inout) :: self
         !! LIPAD massive body object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      ! Internals
      class(lipad_nbody_system), pointer :: sys

      ! Called with self, not self%symba_pl: the spill and sort inside must dispatch to lipad_pl, or the LIPAD arrays 
      ! would not follow the bodies they belong to
      call swiftest_util_rearray_pl(self, nbody_system, param)

      call lipad_parts(nbody_system, sys=sys)
      sys%lfield_current = .false.

      return
   end subroutine lipad_util_rearray_pl


   module subroutine lipad_util_spill_pl(self, discards, lspill_list, ldestructive)
      !! author: David A. Minton
      !!
      !! Move spilled (discarded) LIPAD massive body structure from active list to discard list
      implicit none
      ! Arguments
      class(lipad_pl),       intent(inout) :: self
         !! LIPAD massive body object
      class(swiftest_body),  intent(inout) :: discards
         !! Discarded object
      logical, dimension(:), intent(in)    :: lspill_list
         !! Logical array of bodies to spill into the discards
      logical,               intent(in)    :: ldestructive
         !! Logical flag indicating whether or not this operation should alter body by removing the discard list

      associate(keeps => self)
         select type(discards)
         class is (lipad_pl)
            call util_spill(keeps%lipad_class, discards%lipad_class, lspill_list, ldestructive)
            call util_spill(keeps%drag_regime, discards%drag_regime, lspill_list, ldestructive)
            call util_spill(keeps%tstop, discards%tstop, lspill_list, ldestructive)
            call util_spill(keeps%lz_pending, discards%lz_pending, lspill_list, ldestructive)
            call util_spill(keeps%dust_growth, discards%dust_growth, lspill_list, ldestructive)
            call util_spill(keeps%mxfer_frac, discards%mxfer_frac, lspill_list, ldestructive)
            call lipad_util_spill_rows(keeps%mxfer_dm, discards%mxfer_dm, lspill_list, ldestructive)
            call util_spill(keeps%mass_ps, discards%mass_ps, lspill_list, ldestructive)
            call util_spill(keeps%mass_ps_comp, discards%mass_ps_comp, lspill_list, ldestructive)
            call util_spill(keeps%radius_ps, discards%radius_ps, lspill_list, ldestructive)
            call util_spill(keeps%migr_count, discards%migr_count, lspill_list, ldestructive)
            call util_spill(keeps%migr_accel, discards%migr_accel, lspill_list, ldestructive)
            call lipad_util_spill_rows(keeps%migr_dadt, discards%migr_dadt, lspill_list, ldestructive)
            call util_spill(keeps%emfrag_partner, discards%emfrag_partner, lspill_list, ldestructive)
            call util_spill(keeps%emfrag_mass, discards%emfrag_mass, lspill_list, ldestructive)
            call util_spill(keeps%emfrag_radius_ps, discards%emfrag_radius_ps, lspill_list, ldestructive)
            call util_spill(keeps%emfrag_q, discards%emfrag_q, lspill_list, ldestructive)
            call symba_util_spill_pl(keeps, discards, lspill_list, ldestructive)
         class default
            write(*,*) "Invalid object passed to the spill method. Source must be of class lipad_pl or its descendents!"
            call base_util_exit(FAILURE)
         end select
      end associate

      return
   end subroutine lipad_util_spill_pl


   pure module function lipad_util_nextra_state_pl(self) result(n)
      !! author: David A. Minton
      !!
      !! LIPAD saves two extra values per body in pl_states.arrows: mass_ps, the mass of one of the body's planetesimals,
      !! which is the state that the statistical operators evolve, and radius_ps, its radius. Both are read back from the
      !! initial conditions and on restart; mass_ps takes precedence. Embryos and sub-embryos are a single body, so for them
      !! these equal the body's own mass and radius.
      !!
      !! With planetesimal-driven migration on, the migration state of each sub-embryo follows (lipad_nmigr_state values):
      !! migr_count, migr_accel, and migr_dadt_1 to migr_dadt_<LIPAD_MIGRATION_NAVG>, so that a restarted run continues
      !! the same average.
      !!
      !! With embryo fragmentation on, the pending exchange of mass of a bounced pair follows (lipad_nemfrag_state values):
      !! emfrag_partner, emfrag_mass, emfrag_radius_ps, and emfrag_q, so that a restarted run completes it.
      !!
      !! With LIPAD_SHORT_TSTOP on, the angular momentum each sub-embryo has yet to receive from accreted pebbles follows
      !! (lz_pending), which LIPAD does not save.
      !!
      !! With LIPAD_DUST_ACCRETION on, the growth of each tracer by dust since it was last split follows (dust_growth).
      !!
      !! With LIPAD_MASS_TRANSFER on, the mass transfer bookkeeping follows (lipad_nmxfer_state values): mxfer_frac, and
      !! mxfer_dm_1 to mxfer_dm_<LIPAD_NBIN_S>, which LIPAD saves in its dump_mxfer.dat.
      implicit none
      ! Arguments
      class(lipad_pl), intent(in) :: self
         !! LIPAD massive body object
      integer(I4B)                :: n
         !! Number of extra per-body state values

      n = 2 + lipad_nmigr_state + lipad_nemfrag_state + lipad_nlz_state + lipad_ndust_state + lipad_nmxfer_state

      return
   end function lipad_util_nextra_state_pl


   pure module function lipad_util_extra_state_name_pl(self, k) result(name)
      !! author: David A. Minton
      !!
      !! Column names of LIPAD's extra per-body state values: 1 = mass_ps, 2 = radius_ps, then the migration state, then the
      !! pending exchange of mass of embryo fragmentation.
      implicit none
      ! Arguments
      class(lipad_pl), intent(in)   :: self
         !! LIPAD massive body object
      integer(I4B),    intent(in)   :: k
         !! Index of the extra state value
      character(len=:), allocatable :: name
         !! Column name in pl_states.arrows
      ! Internals
      character(len=16) :: num

      if (k == 1) then
         name = "mass_ps"
      else if (k == 2) then
         name = "radius_ps"
      else if (k <= 2 + lipad_nmigr_state) then
         select case(k)
         case(3)
            name = "migr_count"
         case(4)
            name = "migr_accel"
         case default
            write(num, '(I0)') k - 4
            name = "migr_dadt_" // trim(num)
         end select
      else if (k <= 2 + lipad_nmigr_state + lipad_nemfrag_state) then
         select case(k - 2 - lipad_nmigr_state)
         case(1)
            name = "emfrag_partner"
         case(2)
            name = "emfrag_mass"
         case(3)
            name = "emfrag_radius_ps"
         case default
            name = "emfrag_q"
         end select
      else if (k <= 2 + lipad_nmigr_state + lipad_nemfrag_state + lipad_nlz_state) then
         name = "lz_pending"
      else if (k <= 2 + lipad_nmigr_state + lipad_nemfrag_state + lipad_nlz_state + lipad_ndust_state) then
         name = "dust_growth"
      else if (k == 2 + lipad_nmigr_state + lipad_nemfrag_state + lipad_nlz_state + lipad_ndust_state + 1) then
         name = "mxfer_frac"
      else if (k <= 2 + lipad_nmigr_state + lipad_nemfrag_state + lipad_nlz_state + lipad_ndust_state + lipad_nmxfer_state) then
         write(num, '(I0)') k - (2 + lipad_nmigr_state + lipad_nemfrag_state + lipad_nlz_state + lipad_ndust_state + 1)
         name = "mxfer_dm_" // trim(num)
      else
         name = ""
      end if

      return
   end function lipad_util_extra_state_name_pl


   pure module function lipad_util_get_extra_state_pl(self, k, i) result(val)
      !! author: David A. Minton
      !!
      !! Planetesimal mass (k = 1) or radius (k = 2) of body i, or its migration state (k > 2).
      implicit none
      ! Arguments
      class(lipad_pl), intent(in) :: self
         !! LIPAD massive body object
      integer(I4B),    intent(in) :: k
         !! Index of the extra state value
      integer(I4B),    intent(in) :: i
         !! Index of the body
      real(DP)                    :: val
         !! The value

      select case(k)
      case(1)
         ! The compensation holds the low-order part that the running sum has not absorbed yet (true sum = sum - comp)
         val = self%mass_ps(i) - self%mass_ps_comp(i)
      case(2)
         val = self%radius_ps(i)
      case default
         val = 0.0_DP
         if (k <= 2 + lipad_nmigr_state) then
            select case(k)
            case(3)
               val = real(self%migr_count(i), DP)
            case(4)
               val = self%migr_accel(i)
            case default
               if (k - 4 <= size(self%migr_dadt, 1)) val = self%migr_dadt(k - 4, i)
            end select
         else if (k <= 2 + lipad_nmigr_state + lipad_nemfrag_state) then
            select case(k - 2 - lipad_nmigr_state)
            case(1)
               val = real(self%emfrag_partner(i), DP)
            case(2)
               val = self%emfrag_mass(i)
            case(3)
               val = self%emfrag_radius_ps(i)
            case default
               val = self%emfrag_q(i)
            end select
         else if (k <= 2 + lipad_nmigr_state + lipad_nemfrag_state + lipad_nlz_state) then
            val = self%lz_pending(i)
         else if (k <= 2 + lipad_nmigr_state + lipad_nemfrag_state + lipad_nlz_state + lipad_ndust_state) then
            val = self%dust_growth(i)
         else if (k == 2 + lipad_nmigr_state + lipad_nemfrag_state + lipad_nlz_state + lipad_ndust_state + 1) then
            val = self%mxfer_frac(i)
         else if (k <= 2 + lipad_nmigr_state + lipad_nemfrag_state + lipad_nlz_state + lipad_ndust_state + lipad_nmxfer_state) then
            if (k - (2 + lipad_nmigr_state + lipad_nemfrag_state + lipad_nlz_state + lipad_ndust_state + 1) <= size(self%mxfer_dm, 1)) val = self%mxfer_dm(k - (2 + lipad_nmigr_state + lipad_nemfrag_state + lipad_nlz_state + lipad_ndust_state + 1), i)
         end if
      end select

      return
   end function lipad_util_get_extra_state_pl


   module subroutine lipad_util_set_extra_state_pl(self, k, i1, i2, vals)
      !! author: David A. Minton
      !!
      !! Sets the planetesimal mass (k = 1) or radius (k = 2) of bodies i1 to i2, or their migration state (k > 2), from
      !! input. The Kahan compensation of a planetesimal mass read back starts at zero.
      implicit none
      ! Arguments
      class(lipad_pl),        intent(inout) :: self
         !! LIPAD massive body object
      integer(I4B),           intent(in)    :: k
         !! Index of the extra state value
      integer(I4B),           intent(in)    :: i1, i2
         !! First and last index of the bodies to set
      real(DP), dimension(:), intent(in)    :: vals
         !! Values for bodies i1 to i2

      select case(k)
      case(1)
         self%mass_ps(i1:i2) = vals(1:i2 - i1 + 1)
         self%mass_ps_comp(i1:i2) = 0.0_DP
      case(2)
         self%radius_ps(i1:i2) = vals(1:i2 - i1 + 1)
      case default
         if (k <= 2 + lipad_nmigr_state) then
            select case(k)
            case(3)
               self%migr_count(i1:i2) = nint(vals(1:i2 - i1 + 1), kind=I4B)
            case(4)
               self%migr_accel(i1:i2) = vals(1:i2 - i1 + 1)
            case default
               if (k - 4 <= size(self%migr_dadt, 1)) self%migr_dadt(k - 4, i1:i2) = vals(1:i2 - i1 + 1)
            end select
         else if (k <= 2 + lipad_nmigr_state + lipad_nemfrag_state) then
            select case(k - 2 - lipad_nmigr_state)
            case(1)
               self%emfrag_partner(i1:i2) = nint(vals(1:i2 - i1 + 1), kind=I4B)
            case(2)
               self%emfrag_mass(i1:i2) = vals(1:i2 - i1 + 1)
            case(3)
               self%emfrag_radius_ps(i1:i2) = vals(1:i2 - i1 + 1)
            case default
               self%emfrag_q(i1:i2) = vals(1:i2 - i1 + 1)
            end select
         else if (k <= 2 + lipad_nmigr_state + lipad_nemfrag_state + lipad_nlz_state) then
            self%lz_pending(i1:i2) = vals(1:i2 - i1 + 1)
         else if (k <= 2 + lipad_nmigr_state + lipad_nemfrag_state + lipad_nlz_state + lipad_ndust_state) then
            self%dust_growth(i1:i2) = vals(1:i2 - i1 + 1)
         else if (k == 2 + lipad_nmigr_state + lipad_nemfrag_state + lipad_nlz_state + lipad_ndust_state + 1) then
            self%mxfer_frac(i1:i2) = vals(1:i2 - i1 + 1)
         else if (k <= 2 + lipad_nmigr_state + lipad_nemfrag_state + lipad_nlz_state + lipad_ndust_state + lipad_nmxfer_state) then
            if (k - (2 + lipad_nmigr_state + lipad_nemfrag_state + lipad_nlz_state + lipad_ndust_state + 1) <= size(self%mxfer_dm, 1)) &
               self%mxfer_dm(k - (2 + lipad_nmigr_state + lipad_nemfrag_state + lipad_nlz_state + lipad_ndust_state + 1), i1:i2) = vals(1:i2 - i1 + 1)
         end if
      end select

      return
   end subroutine lipad_util_set_extra_state_pl


   module subroutine lipad_util_dealloc_system(self)
      !! author: David A. Minton
      !!
      !! Deallocates all allocatables and resets all values to defaults. Acts as a base for a finalizer
      implicit none
      ! Arguments
      class(lipad_nbody_system), target, intent(inout) :: self
         !! LIPAD nbody system object

      if (allocated(self%disk)) then
         call self%disk%dealloc()
         deallocate(self%disk)
      end if
      if (allocated(self%turb_sqrt_diff)) deallocate(self%turb_sqrt_diff)
      if (allocated(self%gen_t)) deallocate(self%gen_t)
      if (allocated(self%gen_radius_ps)) deallocate(self%gen_radius_ps)
      if (allocated(self%gen_rv)) deallocate(self%gen_rv)
      if (allocated(self%dust_reservoir)) deallocate(self%dust_reservoir)
      if (allocated(self%gen_cancel)) deallocate(self%gen_cancel)
      self%istat_step = 0
      self%lfield_current = .false.

      call self%symba_nbody_system%dealloc()

      return
   end subroutine lipad_util_dealloc_system


   module subroutine lipad_util_setup_initialize_system(self, system_history, param)
      !! author: David A. Minton
      !!
      !! Initialize a LIPAD nbody system: perform the SyMBA initialization, fill in LIPAD parameters, assign every body its
      !! planetesimal properties and class, and build the initial disk field.
      !!
      !! Each tracer is given the default planetesimal density, and its own radius is reset to that of a single body of the
      !! tracer's mass at that density. This matches LIPAD's option to force the density of tracer superparticles.
      !!
      !! A tracer's planetesimal size comes, in order of precedence, from the mass_ps or radius_ps column of the initial
      !! conditions (or of the output, on a restart), from LIPAD_RADIUS_PS_INIT, or else the tracer represents a single
      !! planetesimal.
      implicit none
      ! Arguments
      class(lipad_nbody_system),               target, intent(inout) :: self
         !! LIPAD nbody system object
      class(swiftest_storage),    allocatable, intent(inout) :: system_history
         !! Stores the system history between output dumps
      class(swiftest_parameters),              intent(inout) :: param
         !! Current run configuration parameters
      ! Internals
      integer(I4B) :: i, nunsized
      character(STRMAX) :: keyval
      class(lipad_pl), pointer :: pl

      ! The LIPAD parameters decide which ledger entries exist, and those are registered during the SyMBA initialization
      call self%lipad_param%read_param(param)
      call self%lipad_param%set_defaults(param)
      ! The number of migration state values each body saves must be known before any body is set up or read
      if (self%lipad_param%lmigration) then
         lipad_nmigr_state = 2 + self%lipad_param%migration_navg
      else
         lipad_nmigr_state = 0
      end if
      if (self%lipad_param%lemfrag) then
         lipad_nemfrag_state = LIPAD_EMFRAG_NSTATE
      else
         lipad_nemfrag_state = 0
      end if
      if (self%lipad_param%lshort_tstop) then
         lipad_nlz_state = 1
      else
         lipad_nlz_state = 0
      end if
      if (self%lipad_param%ldust_accretion) then
         lipad_ndust_state = 1
      else
         lipad_ndust_state = 0
      end if
      if (self%lipad_param%lmass_transfer) then
         lipad_nmxfer_state = 1 + self%lipad_param%nbin_s
      else
         lipad_nmxfer_state = 0
      end if
      if (any(self%lipad_param%rng_key(:) < 0_I8B)) then
         ! A new run: take the key from SEED, and keep it with the LIPAD_* keys so that it is written to restart files
         self%lipad_param%rng_key(:) = lipad_util_rng_key(param)
         write(keyval, '(I0,",",I0)') self%lipad_param%rng_key(:)
         if (.not. allocated(param%ext_param_name)) allocate(param%ext_param_name(0), param%ext_param_value(0))
         param%ext_param_name = [param%ext_param_name, [character(STRMAX) :: "LIPAD_RNG_KEY"]]
         param%ext_param_value = [param%ext_param_value, [character(STRMAX) :: keyval]]
      end if
      call symba_util_setup_initialize_system(self, system_history, param)

      call lipad_parts(self, pl=pl)
      associate(npl => pl%nbody, lipad_param => self%lipad_param)
         nunsized = 0
         do i = 1, npl
            if (pl%Gmass(i) >= param%GMTINY) cycle
            pl%density(i) = lipad_param%density_ps
            pl%radius(i) = (3 * pl%mass(i) / (4 * PI * pl%density(i)))**THIRD
            if (pl%mass_ps(i) > 0.0_DP) then
               ! Read from the initial conditions or the restart frame
               continue
            else if (pl%radius_ps(i) > 0.0_DP) then
               pl%mass_ps(i) = 4 * PI * pl%density(i) * pl%radius_ps(i)**3 / 3
            else if (lipad_param%radius_ps_init > 0.0_DP) then
               pl%mass_ps(i) = 4 * PI * pl%density(i) * lipad_param%radius_ps_init**3 / 3
            else
               pl%mass_ps(i) = pl%mass(i)
               nunsized = nunsized + 1
            end if
            pl%mass_ps_comp(i) = 0.0_DP
            pl%radius_ps(i) = (3 * pl%mass_ps(i) / (4 * PI * pl%density(i)))**THIRD
         end do
         if (nunsized > 0) then
            write(*, '(A,I0,A)') " LIPAD: ", nunsized, " tracers have no planetesimal size (mass_ps or radius_ps in the " &
               // "initial conditions, or LIPAD_RADIUS_PS_INIT); each represents a single planetesimal."
         end if

         call pl%classify(param, lipad_param)
         pl%GMEMBRYO = lipad_param%GMEMBRYO
         ! Sub-embryos and tracers do not attract each other as a pair: the pair rule swiftest_util_pair_interacts then
         ! gives exactly the pairs that lipad_kick_getacch_int_pl computes, for the potential energy, the escape energy
         ! and the collisional fragments alike. The one-way pull of a sub-embryo on a tracer in a close encounter is
         ! outside the Hamiltonian, and is booked to its own ledger entry
         pl%GMfull = lipad_param%GMEMBRYO
         pl%id_ledger_encounter = self%get_ledger_id("subembryo_encounters")
      end associate

      if (allocated(self%disk)) then
         call self%disk%dealloc()
         deallocate(self%disk)
      end if
      allocate(lipad_disk :: self%disk)
      call self%disk%setup(self%lipad_param)

      call pl%xv2aei(self%cb)
      if (self%lipad_param%lshort_tstop) then
         call self%stopping_times(param, self%t)
         call self%disk%build(pl, self%cb%Gmass, self%lipad_param%taus_cut)
      else
         call self%disk%build(pl)
      end if
      call self%turbulence_field(param, self%t)
      self%lfield_current = .true.

      if (len_trim(self%lipad_param%gen_file) > 0) call self%read_gen(param)
      self%istat_step = 0

      return
   end subroutine lipad_util_setup_initialize_system

   module subroutine lipad_util_generate_collision_system(self, param, t)
      !! author: David A. Minton
      !!
      !! Resolves one collision found by the N-body integrator. Without embryo fragmentation, a collision involving a tracer
      !! is always a merger, whatever the collision model of the run: the tracer's planetesimals are absorbed by the larger
      !! body. Collisions between embryos and sub-embryos follow the collision model (merge, bounce, or Fraggle).
      !!
      !! With embryo fragmentation (LIPAD_EMBRYO_FRAGMENTATION), LIPAD's own model decides whether a pair merges, bounces,
      !! or is disrupted (lipad_emfrag_collide_system), and the pairs it merges are merged here as below.
      !!
      !! As in LIPAD, a sub-embryo that accretes a tracer keeps its own velocity: the tracer's momentum is not transferred,
      !! just as the tracers do not pull on sub-embryos (lipad_kick_encounter_pair_gm). This is done by giving the tracer the
      !! sub-embryo's velocity before the merger, which then conserves momentum. The energy and angular momentum this takes
      !! from the system are booked in the ledger entry "subembryo_accretion", not with the collisions. A full embryo that
      !! accretes a tracer conserves momentum.
      !!
      !! The merged body keeps the migration history (lipad_migrate_system) of the more massive impactor, as the target
      !! keeps its own in LIPAD.
      !!
      !! With LIPAD_SHORT_TSTOP, a sub-embryo that accretes a tracer moving with the gas (Omega t_s <= LIPAD_TAUS_CUT, a
      !! pebble) is owed the z angular momentum it did not receive, m_p (h_p - h_s) with h the specific z angular momentum
      !! of each body (LIPAD's lzbmiss). It is released over about ten local orbits (lipad_gas_pebble_lz_kick_system).
      !! A merged body is owed the sum of what its impactors were owed. A capture at the Bondi radius (LIPAD_BONDI) is
      !! always a merger, even with embryo fragmentation, as in LIPAD.
      !!
      !! Adapted from Hal Levison's LIPAD routines discard_mass_merge5_mtiny_nogen and bondi_migrate_add (swift_lipadBC.f),
      !! with these differences:
      !!
      !! - the merged body is placed at the center of mass of the pair, not at the target's position.
      implicit none
      ! Arguments
      class(lipad_nbody_system),  target, intent(inout) :: self
         !! LIPAD nbody system object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                   intent(in)    :: t
         !! Time of the collision
      ! Internals
      integer(I4B) :: j, itr, isub, ibig, inew, id
      real(DP) :: E0, dlz, rcyl, rcap
      real(DP), dimension(NDIM) :: xcom, vcom
      real(DP), dimension(NDIM, 2) :: mxc, vcc
      real(DP), dimension(:,:), allocatable :: dv
      logical, dimension(:), allocatable :: lkicked
      logical :: ltracer, lmerge, lforce_merge, latm
      class(lipad_pl), pointer :: pl

      call lipad_parts(self, pl=pl)
      associate(impactors => self%collider%impactors, idx => self%collider%impactors%id)
         lforce_merge = .false.
         dlz = 0.0_DP
         if (self%lipad_param%lemfrag .and. (impactors%ncoll == 2)) then
            latm = .false.
            if (pl%flow%lbondi) call pl%bondi_radius(idx(1), idx(2), rcap, latm)
            if (.not. latm) then
               call self%emfrag_collide(param, t, lmerge)
               if (.not. lmerge) return
            end if
            lforce_merge = .true.
         end if
         ltracer = any(pl%Gmass(idx(:)) < param%GMTINY)
         if (.not. (ltracer .or. lforce_merge)) then
            call self%collider%generate(self, param, t)
         else
            ! A tracer and a sub-embryo, each without a collisional family: the tracer takes the sub-embryo's velocity
            if (ltracer .and. (impactors%ncoll == 2)) then
               if (pl%Gmass(idx(1)) < param%GMTINY) then
                  itr = 1
               else
                  itr = 2
               end if
               isub = 3 - itr
               if ((pl%Gmass(idx(isub)) >= param%GMTINY) .and. (pl%Gmass(idx(isub)) < self%lipad_param%GMEMBRYO)) then
                  ! The z angular momentum the sub-embryo is owed for a pebble, before the pebble takes its velocity
                  if (lipad_nlz_state > 0) then
                     rcyl = norm2(pl%rh(1:2, idx(itr)))
                     if (pl%tstop(idx(itr)) * sqrt(self%cb%Gmass / rcyl**3) <= self%lipad_param%taus_cut) then
                        dlz = pl%mass(idx(itr)) &
                            * ((pl%rh(1, idx(itr)) * pl%vh(2, idx(itr)) - pl%rh(2, idx(itr)) * pl%vh(1, idx(itr))) &
                             - (pl%rh(1, idx(isub)) * pl%vh(2, idx(isub)) - pl%rh(2, idx(isub)) * pl%vh(1, idx(isub))))
                     end if
                  end if
                  allocate(dv(NDIM, pl%nbody), source=0.0_DP)
                  allocate(lkicked(pl%nbody), source=.false.)
                  dv(:, idx(itr)) = pl%vh(:, idx(isub)) - pl%vh(:, idx(itr))
                  lkicked(idx(itr)) = .true.
                  id = self%get_ledger_id("subembryo_accretion")
                  E0 = 0.0_DP
                  if (id > 0) E0 = self%ledger(id)%E
                  call self%apply_kicks(param, dv, lkicked, "subembryo_accretion")
                  ! collision_resolve_plpl books the whole change in energy over the collisions to E_collisions; this 
                  ! part belongs to the ledger instead
                  if (id > 0) self%E_collisions = self%E_collisions - (self%ledger(id)%E - E0)

                  ! The kick moved the barycenter, so refresh both velocities and the orbital angular momentum of the pair
                  do j = 1, 2
                     impactors%vb(:, j) = pl%vb(:, idx(j))
                  end do
                  xcom(:) = (impactors%mass(1) * impactors%rb(:, 1) + impactors%mass(2) * impactors%rb(:, 2)) &
                          / sum(impactors%mass(1:2))
                  vcom(:) = (impactors%mass(1) * impactors%vb(:, 1) + impactors%mass(2) * impactors%vb(:, 2)) &
                          / sum(impactors%mass(1:2))
                  do j = 1, 2
                     mxc(:, j) = impactors%mass(j) * (impactors%rb(:, j) - xcom(:))
                     vcc(:, j) = impactors%vb(:, j) - vcom(:)
                     impactors%L_orbit(:, j) = mxc(:, j) .cross. vcc(:, j)
                  end do
                  ! The merged body takes the center of mass of the pair after the kick
                  impactors%rbcom(:) = xcom(:)
                  impactors%vbcom(:) = vcom(:)
               end if
            end if
            call self%collider%merge(self, param, t)
         end if

         ! The merged body keeps the migration history of the more massive impactor
         if ((self%collider%status == MERGED) .and. (self%pl_adds%nbody > 0) .and. (lipad_nmigr_state > 0)) then
            select type(adds => self%pl_adds)
            class is (lipad_pl)
               ibig = idx(maxloc(pl%Gmass(idx(:)), dim=1))
               inew = adds%nbody
               adds%migr_count(inew) = pl%migr_count(ibig)
               adds%migr_accel(inew) = pl%migr_accel(ibig)
               if (size(adds%migr_dadt, 1) > 0) adds%migr_dadt(:, inew) = pl%migr_dadt(:, ibig)
            end select
         end if

         ! A merged body starts a new mass transfer account (as LIPAD's merge routines reset fracm and delm)
         if ((self%collider%status == MERGED) .and. (self%pl_adds%nbody > 0) .and. (lipad_nmxfer_state > 0)) then
            select type(adds => self%pl_adds)
            class is (lipad_pl)
               inew = adds%nbody
               adds%mxfer_frac(inew) = 1.0_DP
               if (size(adds%mxfer_dm, 1) > 0) adds%mxfer_dm(:, inew) = 0.0_DP
            end select
         end if

         ! The merged body is owed what its impactors were owed, and what a pebble did not give it
         if ((self%collider%status == MERGED) .and. (self%pl_adds%nbody > 0) .and. (lipad_nlz_state > 0)) then
            select type(adds => self%pl_adds)
            class is (lipad_pl)
               adds%lz_pending(adds%nbody) = sum(pl%lz_pending(idx(:))) + dlz
            end select
         end if
      end associate

      return
   end subroutine lipad_util_generate_collision_system


   module subroutine lipad_util_apply_kicks_system(self, param, dv, lkicked, ledger_name)
      !! author: David A. Minton
      !!
      !! Adds velocity changes to bodies and books the change in the energy and angular momentum of the system to a ledger 
      !! entry. The velocity changes are heliocentric; the barycentric velocities, and with them the central body's, follow
      !! from vh2vb.
      !!
      !! The change in kinetic energy is exact, not a difference of two large energies (see swiftest_util_book_ledger_kick_system).
      !! A kick \( \Delta v_i \) to the heliocentric velocities changes the barycentric velocity of every body by 
      !! \( \Delta v_i - \Delta w \), with \( \Delta w = \sum_j m_j \Delta v_j / M \), so the kinetic energy changes by
      !! \( \sum_i m_i (v_i + \Delta v_i / 2 - w_{mid}) \cdot \Delta v_i \), where \( w_{mid} \) is the mass-weighted mean heliocentric
      !! velocity halfway through the kick. The angular momentum changes by \( \sum_i m_i (r_i - c) \times \Delta v_i \) about the
      !! center of mass c. The sums are done serially, so that they do not depend on the number of threads.
      implicit none
      ! Arguments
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
      ! Internals
      integer(I4B) :: i, npl, id
      real(DP) :: GMtot, dE
      real(DP), dimension(NDIM) :: wmid, c, dL
      class(lipad_pl), pointer :: pl

      call lipad_parts(self, pl=pl)
      npl = pl%nbody
      if (npl == 0) return
      if (.not. any(lkicked(1:npl))) return

      if (param%lenergy) then
         GMtot = self%cb%Gmass
         wmid(:) = 0.0_DP
         c(:) = 0.0_DP
         do i = 1, npl
            if (pl%status(i) == INACTIVE) cycle
            GMtot = GMtot + pl%Gmass(i)
            if (lkicked(i)) then
               wmid(:) = wmid(:) + pl%Gmass(i) * (pl%vh(:, i) + 0.5_DP * dv(:, i))
            else
               wmid(:) = wmid(:) + pl%Gmass(i) * pl%vh(:, i)
            end if
            c(:) = c(:) + pl%Gmass(i) * pl%rh(:, i)
         end do
         wmid(:) = wmid(:) / GMtot
         c(:) = c(:) / GMtot
         dE = 0.0_DP
         dL(:) = 0.0_DP
         do i = 1, npl
            if (.not. lkicked(i)) cycle
            dE = dE + pl%mass(i) * dot_product(pl%vh(:, i) + 0.5_DP * dv(:, i) - wmid(:), dv(:, i))
            dL(:) = dL(:) + pl%mass(i) * ((pl%rh(:, i) - c(:)) .cross. dv(:, i))
         end do
         id = self%get_ledger_id(ledger_name)
         call self%book_ledger(id, dE=dE, dL=dL)
      end if

      do i = 1, npl
         if (lkicked(i)) pl%vh(:, i) = pl%vh(:, i) + dv(:, i)
      end do
      call pl%vh2vb(self%cb)

      ! The tracer orbits have changed
      self%lfield_current = .false.

      return
   end subroutine lipad_util_apply_kicks_system


   pure module function lipad_util_rng_counter_system(self, param, t) result(word)
      !! author: David A. Minton
      !!
      !! Counter word that names the current statistical half step for the random number generator: twice the number of
      !! N-body steps since time zero, plus one for the half step that closes a block. The closing half step of one block 
      !! and the opening half step of the next happen at the same time but get different words. The word depends only on 
      !! the time, so a restarted run draws the same deviates.
      implicit none
      ! Arguments
      class(lipad_nbody_system),  target, intent(in) :: self
         !! LIPAD nbody system object
      class(swiftest_parameters), intent(in) :: param
         !! Current run configuration parameters
      real(DP),                   intent(in) :: t
         !! Simulation time
      ! Result
      integer(I8B)                           :: word
         !! Counter word in [0, 2**32) naming the statistical half step
      ! Internals
      integer(I8B), parameter :: MASK32 = 4294967295_I8B

      word = iand(2_I8B * nint(t / param%dt, kind=I8B) + self%stat_phase, MASK32)

      return
   end function lipad_util_rng_counter_system


   pure module function lipad_util_rng_key(param) result(key)
      !! author: David A. Minton
      !!
      !! Key of the counter-based random number generator, from the first two words of the run's SEED. Runs with the same
      !! SEED draw the same deviates. Used once, when a run starts; the key is then kept as LIPAD_RNG_KEY.
      implicit none
      ! Arguments
      class(swiftest_parameters), intent(in) :: param
         !! Current run configuration parameters
      ! Result
      integer(I8B), dimension(2)             :: key
         !! Key of the random number generator
      ! Internals
      integer(I8B), parameter :: MASK32 = 4294967295_I8B

      key(:) = 0_I8B
      if (.not. allocated(param%seed)) return
      if (size(param%seed) >= 1) key(1) = iand(int(param%seed(1), kind=I8B), MASK32)
      if (size(param%seed) >= 2) key(2) = iand(int(param%seed(2), kind=I8B), MASK32)

      return
   end function lipad_util_rng_key


   subroutine lipad_util_append_rows(arr, source, lsource_mask)
      !! author: David A. Minton
      !!
      !! Appends the columns of source selected by lsource_mask to arr, both of shape (nrow, n). The per-body arrays of a
      !! fixed number of rows other than NDIM have no generic utility.
      implicit none
      real(DP), dimension(:,:), allocatable, intent(inout) :: arr
         !! Destination array
      real(DP), dimension(:,:), allocatable, intent(in)    :: source
         !! Array to append from
      logical,  dimension(:),                intent(in)    :: lsource_mask
         !! Columns of source to append
      integer(I4B) :: nsrc, nold, nlist, k

      if (.not. allocated(source)) return
      nlist = min(size(lsource_mask), size(source, 2))
      nsrc = count(lsource_mask(1:nlist))
      if (nsrc == 0) return
      if (allocated(arr)) then
         nold = size(arr, 2)
      else
         nold = 0
         allocate(arr(size(source, 1), 0))
      end if
      call lipad_util_resize_rows(arr, nold + nsrc)
      do k = 1, size(arr, 1)
         arr(k, nold + 1:nold + nsrc) = pack(source(k, 1:nlist), lsource_mask(1:nlist))
      end do

      return
   end subroutine lipad_util_append_rows


   subroutine lipad_util_fill_rows(keeps, inserts, lfill_list)
      !! author: David A. Minton
      !!
      !! Inserts the columns of inserts into keeps where lfill_list is .true. (the inverse of lipad_util_spill_rows)
      implicit none
      real(DP), dimension(:,:), allocatable, intent(inout) :: keeps
         !! Array of values to keep
      real(DP), dimension(:,:), allocatable, intent(in)    :: inserts
         !! Array of values to insert
      logical,  dimension(:),                intent(in)    :: lfill_list
         !! Columns of keeps to fill
      integer(I4B) :: k

      if (.not. allocated(keeps) .or. .not. allocated(inserts)) return
      do k = 1, min(size(keeps, 1), size(inserts, 1))
         keeps(k, :) = unpack(keeps(k, :), .not. lfill_list(:), keeps(k, :))
         keeps(k, :) = unpack(inserts(k, :), lfill_list(:), keeps(k, :))
      end do

      return
   end subroutine lipad_util_fill_rows


   subroutine lipad_util_resize_rows(arr, nnew)
      !! author: David A. Minton
      !!
      !! Resizes the second dimension of an array of shape (nrow, n), keeping its values and setting new columns to zero
      implicit none
      real(DP), dimension(:,:), allocatable, intent(inout) :: arr
         !! Array to resize
      integer(I4B),                          intent(in)    :: nnew
         !! New number of columns
      real(DP), dimension(:,:), allocatable :: tmp
      integer(I4B) :: nold

      if (nnew < 0) return
      if (.not. allocated(arr)) return
      nold = size(arr, 2)
      if (nnew == nold) return
      allocate(tmp(size(arr, 1), nnew))
      tmp(:, :) = 0.0_DP
      tmp(:, 1:min(nold, nnew)) = arr(:, 1:min(nold, nnew))
      call move_alloc(tmp, arr)

      return
   end subroutine lipad_util_resize_rows


   subroutine lipad_util_spill_rows(keeps, discards, lspill_list, ldestructive)
      !! author: David A. Minton
      !!
      !! Moves the columns of keeps where lspill_list is .true. to discards, removing them from keeps if ldestructive
      implicit none
      real(DP), dimension(:,:), allocatable, intent(inout) :: keeps
         !! Array of values to keep
      real(DP), dimension(:,:), allocatable, intent(inout) :: discards
         !! Array of discards
      logical,  dimension(:),                intent(in)    :: lspill_list
         !! Columns to spill
      logical,                               intent(in)    :: ldestructive
         !! Remove the spilled columns from keeps
      real(DP), dimension(:,:), allocatable :: tmp
      integer(I4B) :: k, nspill, nkeep, nlist, nrow

      if (.not. allocated(keeps)) return
      nlist = size(lspill_list)
      nspill = count(lspill_list(:))
      nkeep = nlist - nspill
      if (nspill == 0) return
      if (size(keeps, 2) < nlist) return
      nrow = size(keeps, 1)
      if (allocated(discards)) deallocate(discards)
      allocate(discards(nrow, nspill))
      do k = 1, nrow
         discards(k, :) = pack(keeps(k, 1:nlist), lspill_list(1:nlist))
      end do
      if (ldestructive) then
         allocate(tmp(nrow, nkeep))
         do k = 1, nrow
            tmp(k, :) = pack(keeps(k, 1:nlist), .not. lspill_list(1:nlist))
         end do
         call move_alloc(tmp, keeps)
      end if

      return
   end subroutine lipad_util_spill_rows

end submodule s_lipad_util
