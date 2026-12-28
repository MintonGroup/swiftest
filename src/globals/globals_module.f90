!! Copyright 2026 - The Minton Group at Purdue University
!! This file is part of Swiftest.
!! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
!! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
!! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
!! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
!! You should have received a copy of the GNU General Public License along with Swiftest.
!! If not, see: https://www.gnu.org/licenses.

module globals
   !! author: David A. Minton
   !! graph: false
   !!
   !! Basic parameters, definitions, and global type definitions used throughout the Swiftest project
   !! Adapted from David E. Kaufmann's Swifter routine: globals.f90 and module_swifter.f90
   use, intrinsic :: iso_c_binding  ! Use the intrinsic kind definitions
   use, intrinsic :: iso_fortran_env, only: OUTPUT_UNIT, real128
   use build_info, only: VERSION  ! Swiftest version, from the build (re-exported: this module is public)
   implicit none
   public

   integer, parameter :: I8B = c_int_least64_t !! Symbolic name for kind types of 8-byte integers
   integer, parameter :: I4B = c_int_least32_t !! Symbolic name for kind types of 4-byte integers
   integer, parameter :: I2B = c_int_least16_t !! Symbolic name for kind types of 2-byte integers
   integer, parameter :: I1B = c_int_least8_t  !! Symbolic name for kind types of 1-byte integers

   integer, parameter :: SP = c_float  !! Symbolic name for kind types of single-precision reals
   integer, parameter :: DP = c_double  !! Symbolic name for kind types of double-precision reals
#ifdef QUADPREC
   integer, parameter :: QP = real128 !! Symbolic name for kind types of quad-precision reals
#else
   integer, parameter :: QP = c_double !! No support for quad precision. Defining QP as the same as DP
#endif

   real(DP), parameter :: PIBY2  = 1.570796326794896619231321691639751442099_DP !! Definition of /(\pi / 2\)
   real(DP), parameter :: PI     = 3.141592653589793238462643383279502884197_DP !! Definition of /(\pi\)
   real(DP), parameter :: PI3BY2 = 4.712388980384689857693965074919254326296_DP !! Definition of /(3 \pi / 2\)
   real(DP), parameter :: TWOPI  = 6.283185307179586476925286766559005768394_DP !! Definition of 2 \pi
   real(DP), parameter :: THIRD  = 0.333333333333333333333333333333333333333_DP !! Definition of 1 / 3
   real(DP), parameter :: SIXTH  = 0.166666666666666666666666666666666666667_DP !! Definition of 1 / 3
   real(DP), parameter :: DEG2RAD = PI / 180.0_DP !! Definition of conversion factor from degrees to radians
   real(DP), parameter :: RAD2DEG = 180.0_DP / PI !! Definition of conversion factor from degrees to radians
   real(DP), parameter :: GC        = 6.6743E-11_DP   !! Universal gravitational constant in SI units
   real(DP), parameter :: einsteinC = 299792458.0_DP  !! Speed of light in SI units
   real(DP), parameter :: L_SUN     = 3.828e26_DP     !! Solar luminosity in SI units; Mamajek, et al (2015). IAU 2015 Resolution B3. https://doi.org/10.48550/arXiv.1510.07674
   real(DP), parameter :: SIGMA     = 5.670374419e-8_DP  !! Stefan-Boltzmann constant in SI units
   real(DP), parameter :: YARK_RADIUS_THRESHOLD = 2.5e4_DP !! Radius threshold for yarkovsky effects.Yarkovsky effect is negligible for bodies with R > 25 km = 2.5e4 m (Bottke, et al, 2006; doi:10.1146/annurev.earth.34.031405.125154)

   integer(I4B), parameter :: LOWERCASE_BEGIN  = iachar('a') !! ASCII character set parameter for lower to upper conversion - start
                                                             !! of lowercase
   integer(I4B), parameter :: LOWERCASE_END    = iachar('z') !! ASCII character set parameter for lower to upper conversion - end of
                                                             !! lowercase
   integer(I4B), parameter :: UPPERCASE_OFFSET = iachar('A') - iachar('a') !! ASCII character set parameter for lower to upper
                                                                           !! conversion - offset between upper and lower

   !> Symbolic name for integrator types
   character(*), parameter :: UNKNOWN_INTEGRATOR = "UKNOWN INTEGRATOR"
   character(*), parameter :: INT_HELIO              = "Democratic Heliocentric"
   character(*), parameter :: INT_IAS15              = "IAS15"
   character(*), parameter :: INT_TU4                = "T+U 4th order"
   character(*), parameter :: INT_WHM                = "Wisdom-Holman Method"
   character(*), parameter :: INT_RMVS               = "Regularized Mixed Variable Symplectic"
   character(*), parameter :: INT_SYMBA              = "SyMBA"

   integer(I4B), parameter :: STRMAX = 512 !! Maximum size of character strings
   integer(I4B), parameter :: NAMELEN = 32 !! Maximum size of name strings

   character(*), parameter :: CB_TYPE_NAME = "Central Body"
   character(*), parameter :: PL_TYPE_NAME = "Massive Body"
   character(*), parameter :: TP_TYPE_NAME = "Test Particle"
   character(*), parameter :: PL_TINY_TYPE_NAME = "Semi-Interacting Massive Body"
   character(*), parameter :: SEED_TYPE_NAME = "Ringmoons Seed"

   ! OpenMP Parameters
   integer(I4B)            :: nthreads = 1            !! Number of OpenMP threads

   integer(I4B), parameter :: SUCCESS =  0 !! Symbolic name for function return/flag code for success
   integer(I4B), parameter :: FAILURE = -1 !! Symbolic name for function return/flag code for failure
   integer(I4B), parameter :: USAGE = -2 !! Symbolic name for function return/flag code for printing the usage message
   integer(I4B), parameter :: HELP  = -3 !! Symbolic name for function return/flag code for printing the usage message

   integer(I4B), parameter :: TIDE_MODEL_CONSTANT_TIME_LAG = 1 !! Integer code of the TIDE_MODEL option CONSTANT_TIME_LAG
   integer(I4B), parameter :: TIDE_MODEL_CONSTANT_Q        = 2 !! Integer code of the TIDE_MODEL option CONSTANT_Q
   integer(I4B), parameter :: COLLISION_GEOMETRY_SPHERE    = 1 !! Integer code of the COLLISION_GEOMETRY option SPHERE
   integer(I4B), parameter :: COLLISION_GEOMETRY_ELLIPSOID = 2 !! Integer code of the COLLISION_GEOMETRY option ELLIPSOID
   integer(I4B), parameter :: COLLISION_GEOMETRY_SHAPE     = 3 !! Integer code of the COLLISION_GEOMETRY option SHAPE
   integer(I4B), parameter :: FACET_SELF_NONE      = 0 !! Integer code of the FACET_SELF_INTERACTION option NONE
   integer(I4B), parameter :: FACET_SELF_SHADOW    = 1 !! Integer code of the FACET_SELF_INTERACTION option SHADOW
   integer(I4B), parameter :: FACET_SELF_RECAPTURE = 2 !! Integer code of the FACET_SELF_INTERACTION option RECAPTURE
   integer(I4B), parameter :: FACET_SELF_HEATING   = 3 !! Integer code of the FACET_SELF_INTERACTION option HEATING
   integer(I4B), parameter :: YARKOVSKY_MODEL_VOKROUHLICKY = 1 !! Integer code of the YARKOVSKY_MODEL option VOKROUHLICKY
   integer(I4B), parameter :: YARKOVSKY_MODEL_VERAS        = 2 !! Integer code of the YARKOVSKY_MODEL option VERAS
   integer(I4B), parameter :: THERMAL_D1    = 1 !! Row of the thermal state: thickness of the surface layer (DU; 0 = not set)
   integer(I4B), parameter :: THERMAL_RATIO = 2 !! Row of the thermal state: ratio of the thickness of each layer to the next
   integer(I4B), parameter :: THERMAL_FLUX  = 3 !! Row of the thermal state: mean absorbed flux over the cross-section
   integer(I4B), parameter :: THERMAL_FLUX1 = 4 !! Row of the thermal state: first stage of the mean of the absorbed flux
   integer(I4B), parameter :: THERMAL_Q     = 5 !! Row of the thermal state: heating along the spin axis at the saved time
   integer(I4B), parameter :: THERMAL_U     = 6 !! Row of the thermal state: temperature of the first (surface) layer (K), followed by the
      !! others down to the deepest: the thermal state has THERMAL_U - 1 + YARKOVSKY_NLAYER rows
   real(DP),     parameter :: YARKOVSKY_FLUX_ORBITS = 8.0_DP
      !! Number of orbital periods over which the mean absorbed flux of the thermal state relaxes (the mean lag of its two
      !! stages, each of half this time)

   integer(I4B), parameter :: ELLIPSE   = -1 !! Symbolic names for orbit types - ellipse
   integer(I4B), parameter :: PARABOLA  =  0 !! Symbolic names for orbit types - parabola
   integer(I4B), parameter :: HYPERBOLA =  1 !! Symbolic names for orbit types - hyperbola

   !> Symbolic names for body/particle status codes:
   integer(I4B), parameter :: ACTIVE              =  0
   integer(I4B), parameter :: INACTIVE            =  1
   integer(I4B), parameter :: DISCARDED_RMAX      = -1
   integer(I4B), parameter :: DISCARDED_RMIN      = -2
   integer(I4B), parameter :: DISCARDED_RMAXU     = -3
   integer(I4B), parameter :: DISCARDED_PERI      = -4
   integer(I4B), parameter :: DISCARDED_PLR       = -5
   integer(I4B), parameter :: DISCARDED_PLQ       = -6
   integer(I4B), parameter :: DISCARDED_DRIFTERR  = -7
   integer(I4B), parameter :: MERGED              = -8
   integer(I4B), parameter :: DISRUPTED           = -9
   integer(I4B), parameter :: SUPERCATASTROPHIC   = -10
   integer(I4B), parameter :: GRAZE_AND_MERGE     = -11
   integer(I4B), parameter :: HIT_AND_RUN_DISRUPT = -12
   integer(I4B), parameter :: HIT_AND_RUN_PURE    = -13
   integer(I4B), parameter :: COLLIDED            = -14
   integer(I4B), parameter :: NEW_PARTICLE        = -15
   integer(I4B), parameter :: OLD_PARTICLE        = -16

   !> String labels for body/particle addition/subtraction in discard file
   character(*), parameter :: ADD = '+1'
   character(*), parameter :: SUB = '-1'

   !> Standard file names
   integer(I4B), parameter :: NDUMPFILES = 2
#ifdef COARRAY
   character(STRMAX)       :: SWIFTEST_LOG_FILE                  !! Name of file to use to log output when using "COMPACT" or
                                                                 !! "PROGRESS" display style (each co-image gets its own log file)
#else
   character(*), parameter :: SWIFTEST_LOG_FILE = "swiftest.log" !! Name of file to use to log output when using "COMPACT" or
                                                                 !! "PROGRESS" display style
#endif
   integer(I4B), parameter :: SWIFTEST_LOG_OUT = 33 !! File unit for log file when using "COMPACT" display style

   !> Default file names that can be changed by the user in the parameters file
   character(*), parameter :: CB_INFILE        = 'cb.in'
   character(*), parameter :: PL_INFILE        = 'pl.in'
   character(*), parameter :: TP_INFILE        = 'tp.in'
   character(*), parameter :: NC_INFILE        = 'init_cond.swiftest'
   character(*), parameter :: BIN_OUTFILE      = 'data.swiftest'
   character(*), parameter :: RING_FILE        = 'data.swiftest'
   integer(I4B), parameter :: BINUNIT          = 20 !! File unit number for the binary output file
   integer(I4B), parameter :: PARTICLEUNIT     = 44 !! File unit number for the binary particle info output file
   integer(I4B), parameter :: LUN              = 42 !! File unit number for files that are opened and closed within a single
                                                    !! subroutine call, and therefore should not collide

   !> Miscellaneous constants:
   integer(I4B), parameter :: NDIM   = 3                  !! Number of dimensions in our reality
   integer(I4B), parameter :: NDIM2  = 2 * NDIM           !! 2x the number of dimensions
   real(DP),     parameter :: VSMALL = sqrt(TINY(1._DP)) !! Very small number used to prevent floating underflow
   integer(I4B), parameter :: ROUNDOFF_MAXITER = 20                !! Most passes of an iteration that converges to round-off
   real(DP),     parameter :: ROUNDOFF_TOL     = 4 * epsilon(1.0_DP) !! Relative change that ends such an iteration

   !> The outermost encounter shell of SyMBA (see symba_util_shell_radius and symba_util_shell_radius_pl):
   real(DP),     parameter :: SYMBA_SHELL_G1 = 30.0_DP
      !! Ratio of the free-fall time to the step size at the outermost encounter shell (Hernandez & Dehnen 2024, MNRAS 530,
      !! 3870). A pair enters the encounter at level L when sqrt(r**3 / G(m1 + m2)) < SYMBA_SHELL_G1 * dt / NTENC**L. With a step
      !! of 1/20 of an orbit this matches the 6.5 mutual Hill radii that SyMBA used before (Duncan et al. 1998)
   real(DP),     parameter :: SYMBA_RHSCALE = 6.5_DP
      !! The smallest outermost encounter radius, in Hill radii (Duncan et al. 1998). It keeps the shells from shrinking
      !! inside the Hill sphere when the step is short (see symba_util_shell_radius_pl)

end module globals
