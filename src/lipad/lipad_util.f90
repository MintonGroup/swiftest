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

   pure module function lipad_util_collision_radius(self, i, j) result(rlim)
      !! author: David A. Minton
      !!
      !! Returns the separation at which the encountering pair (i, j) collides. A tracer is a swarm of planetesimals, so it
      !! collides when one of its planetesimals touches the other body: its contribution is the planetesimal radius, not the
      !! radius of the superparticle. Embryos and sub-embryos contribute their own radius. A tracer whose planetesimal
      !! radius is unset (for instance, one just created by a collision) falls back to its own radius.
      !!
      !! LIPAD can also enlarge an embryo's capture radius by a gas envelope; that option is not yet implemented here.
      !!
      !! Adapted from Hal Levison's LIPAD routines symba6_merge and env_rpl
      implicit none
      ! Arguments
      class(lipad_pl), intent(in) :: self
         !! LIPAD massive body object
      integer(I4B),    intent(in) :: i, j
         !! Indices of the pair of bodies
      real(DP)                    :: rlim
         !! Separation at which the pair is considered to collide

      rlim = body_radius(i) + body_radius(j)

      return

   contains

      pure function body_radius(k) result(r)
         !! Collision radius of one body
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

   end function lipad_util_collision_radius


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
      !! | LIPAD_QSTAR_Q0, LIPAD_QSTAR_ALPHA | Strength term of Q*_D: coefficient (specific energy) and exponent | Benz & Asphaug (1999) basalt |
      !! | LIPAD_QSTAR_B, LIPAD_QSTAR_BETA | Gravity term of Q*_D: coefficient (specific energy per density) and exponent | Benz & Asphaug (1999) basalt |
      !! | LIPAD_QSTAR_RADIUS_REF | Reference radius of the Q*_D power laws | 1 cm |
      !! | LIPAD_COLLISIONAL_DAMPING, LIPAD_VISCOUS_STIRRING, LIPAD_DYNAMICAL_FRICTION, LIPAD_FRAGMENTATION | Switch each process on (T) or off (F) | T |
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
      logical :: lQ0, lalpha, lB, lbeta

      lQ0 = .false.; lalpha = .false.; lB = .false.; lbeta = .false.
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
         case("LIPAD_QSTAR_Q0");          read(val, *, iostat=ios) self%qstar_Q0;    lQ0 = .true.
         case("LIPAD_QSTAR_ALPHA");       read(val, *, iostat=ios) self%qstar_alpha; lalpha = .true.
         case("LIPAD_QSTAR_B");           read(val, *, iostat=ios) self%qstar_B;     lB = .true.
         case("LIPAD_QSTAR_BETA");        read(val, *, iostat=ios) self%qstar_beta;  lbeta = .true.
         case("LIPAD_QSTAR_RADIUS_REF");  read(val, *, iostat=ios) self%qstar_radius_ref
         case("LIPAD_COLLISIONAL_DAMPING"); call read_switch(val, self%lcollisional_damping, ios)
         case("LIPAD_VISCOUS_STIRRING");    call read_switch(val, self%lviscous_stirring, ios)
         case("LIPAD_DYNAMICAL_FRICTION");  call read_switch(val, self%ldynamical_friction, ios)
         case("LIPAD_FRAGMENTATION");       call read_switch(val, self%lfragmentation, ios)
         case default
            write(*,*) "Unknown LIPAD parameter: ", trim(name)
            call base_util_exit(FAILURE, param%display_unit)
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
      if ((self%nstat_ratio < 1) .or. (self%nbin_r < 1) .or. (self%nbin_s < 1)) then
         write(*,*) "LIPAD_NSTAT_RATIO, LIPAD_NBIN_R and LIPAD_NBIN_S must be at least 1"
         call base_util_exit(FAILURE, param%display_unit)
      end if
      if ((self%rmin_disk > 0.0_DP) .and. (self%rmax_disk > 0.0_DP) .and. (self%rmin_disk >= self%rmax_disk)) then
         write(*,*) "LIPAD_RMIN_DISK must be smaller than LIPAD_RMAX_DISK"
         call base_util_exit(FAILURE, param%display_unit)
      end if

      return

   contains

      subroutine read_switch(text, lval, iostat)
         !! Reads a T/F switch the way the Swiftest parameter reader does (T, YES, TRUE, or F, NO, FALSE)
         character(len=*), intent(in)  :: text
         logical,          intent(out) :: lval
         integer(I4B),     intent(out) :: iostat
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
      !! of 30 microns, a disk field from 0.5 to 60 AU, and the Benz & Asphaug (1999) disruption law for basalt at 5 km/s.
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

      ! The largest planetesimal a tracer can hold is one with the tracer threshold mass
      self%radius_ps_max = (3 * param%GMTINY / (4 * PI * param%GU * self%density_ps))**THIRD

      return
   end subroutine lipad_util_set_defaults_param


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
      allocate(self%mass_ps(n))
      allocate(self%mass_ps_comp(n))
      allocate(self%radius_ps(n))

      self%lipad_class(:) = LIPAD_CLASS_UNSET
      self%mass_ps(:) = 0.0_DP
      self%mass_ps_comp(:) = 0.0_DP
      self%radius_ps(:) = 0.0_DP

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
      if (allocated(self%mass_ps)) deallocate(self%mass_ps)
      if (allocated(self%mass_ps_comp)) deallocate(self%mass_ps_comp)
      if (allocated(self%radius_ps)) deallocate(self%radius_ps)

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
         call util_append(self%mass_ps, source%mass_ps, lsource_mask=lsource_mask)
         call util_append(self%mass_ps_comp, source%mass_ps_comp, lsource_mask=lsource_mask)
         call util_append(self%radius_ps, source%radius_ps, lsource_mask=lsource_mask)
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
            call util_fill(keeps%mass_ps, inserts%mass_ps, lfill_list)
            call util_fill(keeps%mass_ps_comp, inserts%mass_ps_comp, lfill_list)
            call util_fill(keeps%radius_ps, inserts%radius_ps, lfill_list)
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
      call util_resize(self%mass_ps, nnew)
      call util_resize(self%mass_ps_comp, nnew)
      call util_resize(self%radius_ps, nnew)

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
         call util_sort_rearrange(pl%mass_ps, ind, npl)
         call util_sort_rearrange(pl%mass_ps_comp, ind, npl)
         call util_sort_rearrange(pl%radius_ps, ind, npl)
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
            call swiftest_orbel_xv2aeq(pl%mu(i), pl%rh(1,i), pl%rh(2,i), pl%rh(3,i), pl%vh(1,i), pl%vh(2,i), pl%vh(3,i), &
                                       pl%a(i), pl%e(i), q)
            hx = pl%rh(2,i) * pl%vh(3,i) - pl%rh(3,i) * pl%vh(2,i)
            hy = pl%rh(3,i) * pl%vh(1,i) - pl%rh(1,i) * pl%vh(3,i)
            hz = pl%rh(1,i) * pl%vh(2,i) - pl%rh(2,i) * pl%vh(1,i)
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
         !! Allocates an element array if it is missing or too small. Unlike xv2el, an array that is already large enough 
         !! is reused rather than reallocated on every call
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
      !! elements, and classes as out of date so that the next statistical step rebuilds them.
      implicit none
      ! Arguments
      class(lipad_pl),              intent(inout) :: self
         !! LIPAD massive body object
      class(swiftest_nbody_system), intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters

      call self%symba_pl%rearray(nbody_system, param)

      select type(nbody_system)
      class is (lipad_nbody_system)
         nbody_system%lfield_current = .false.
      end select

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
            call util_spill(keeps%mass_ps, discards%mass_ps, lspill_list, ldestructive)
            call util_spill(keeps%mass_ps_comp, discards%mass_ps_comp, lspill_list, ldestructive)
            call util_spill(keeps%radius_ps, discards%radius_ps, lspill_list, ldestructive)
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
      implicit none
      ! Arguments
      class(lipad_pl), intent(in) :: self
         !! LIPAD massive body object
      integer(I4B)                :: n
         !! Number of extra per-body state values

      n = 2

      return
   end function lipad_util_nextra_state_pl


   pure module function lipad_util_extra_state_name_pl(self, k) result(name)
      !! author: David A. Minton
      !!
      !! Column names of LIPAD's extra per-body state values: 1 = mass_ps, 2 = radius_ps.
      implicit none
      ! Arguments
      class(lipad_pl), intent(in)   :: self
         !! LIPAD massive body object
      integer(I4B),    intent(in)   :: k
         !! Index of the extra state value
      character(len=:), allocatable :: name
         !! Column name in pl_states.arrows

      select case(k)
      case(1)
         name = "mass_ps"
      case(2)
         name = "radius_ps"
      case default
         name = ""
      end select

      return
   end function lipad_util_extra_state_name_pl


   pure module function lipad_util_get_extra_state_pl(self, k, i) result(val)
      !! author: David A. Minton
      !!
      !! Planetesimal mass (k = 1) or radius (k = 2) of body i.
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
      end select

      return
   end function lipad_util_get_extra_state_pl


   module subroutine lipad_util_set_extra_state_pl(self, k, i1, i2, vals)
      !! author: David A. Minton
      !!
      !! Sets the planetesimal mass (k = 1) or radius (k = 2) of bodies i1 to i2, from input. The Kahan compensation of a
      !! planetesimal mass read back starts at zero.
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
      end select

      return
   end subroutine lipad_util_set_extra_state_pl


   module subroutine lipad_util_dealloc_system(self)
      !! author: David A. Minton
      !!
      !! Deallocates all allocatables and resets all values to defaults. Acts as a base for a finalizer
      implicit none
      ! Arguments
      class(lipad_nbody_system), intent(inout) :: self
         !! LIPAD nbody system object

      if (allocated(self%disk)) then
         call self%disk%dealloc()
         deallocate(self%disk)
      end if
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
      class(lipad_nbody_system),               intent(inout) :: self
         !! LIPAD nbody system object
      class(swiftest_storage),    allocatable, intent(inout) :: system_history
         !! Stores the system history between output dumps
      class(swiftest_parameters),              intent(inout) :: param
         !! Current run configuration parameters
      ! Internals
      integer(I4B) :: i, nunsized

      call symba_util_setup_initialize_system(self, system_history, param)
      call self%lipad_param%read_param(param)
      call self%lipad_param%set_defaults(param)

      select type(pl => self%pl)
      class is (lipad_pl)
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
               write(*,'(A,I0,A)') " LIPAD: ", nunsized, " tracers have no planetesimal size (mass_ps or radius_ps in the " &
                  // "initial conditions, or LIPAD_RADIUS_PS_INIT); each represents a single planetesimal."
            end if

            call pl%classify(param, lipad_param)
            pl%GMEMBRYO = lipad_param%GMEMBRYO
            ! Sub-embryos do not interact with tracers: the pair rule swiftest_util_pair_interacts then gives exactly the
            ! pairs that lipad_kick_getacch_int_pl computes, for the encounter forces, the escape energy, the potential
            ! energy and the collisional fragments alike
            pl%GMfull = lipad_param%GMEMBRYO
         end associate

         if (allocated(self%disk)) then
            call self%disk%dealloc()
            deallocate(self%disk)
         end if
         allocate(lipad_disk :: self%disk)
         call self%disk%setup(self%lipad_param)

         call pl%xv2aei(self%cb)
         call self%disk%build(pl)
         self%lfield_current = .true.
      class default
         write(*,*) "The SyMBA-LIPAD integrator requires massive bodies of class lipad_pl"
         call base_util_exit(FAILURE, param%display_unit)
      end select

      self%istat_step = 0

      return
   end subroutine lipad_util_setup_initialize_system

end submodule s_lipad_util
