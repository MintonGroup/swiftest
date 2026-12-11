! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(lipad) s_lipad_kick
   !! author: David A. Minton
   !!
   !! Pairwise gravity for LIPAD bodies.
   !!
   !! LIPAD divides the bodies above GMTINY into full embryos and sub-embryos. A tracer feels, and pulls on, full embryos
   !! only; tracers interact with each other and with sub-embryos solely through the statistical operators. Sub-embryos
   !! still interact gravitationally with each other and with full embryos, and they still collide with tracers.
   !!
   !! With bodies sorted by decreasing mass, the three classes occupy contiguous blocks:
   !!
   !!     1 .. nemb          full embryos       Gmass >= GMEMBRYO
   !!     nemb+1 .. nplm     sub-embryos        GMTINY <= Gmass < GMEMBRYO
   !!     nplm+1 .. npl      tracers            Gmass < GMTINY
   !!
   !! so the interacting pairs are two triangular blocks: every pair with at least one full embryo, and every pair of
   !! sub-embryos. Each block is computed by the same triangular kernel that SyMBA uses. Skipping the sub-embryo-tracer
   !! block also removes work: with nsub sub-embryos and ntp tracers, nsub*ntp pair evaluations are saved each kick.
   !!
   !! Adapted from Hal Levison's LIPAD routine symba6_helio_getacch (Levison, Duncan & Thommes 2012), which in turn adapts
   !! Hal Levison's Swift routine symba5_helio_getacch.f
   use swiftest
contains

   module subroutine lipad_kick_getacch_int_pl(self, param)
      !! author: David A. Minton
      !!
      !! Compute the direct cross (third) term heliocentric accelerations of LIPAD massive bodies. Pairs in which both bodies
      !! are below GMEMBRYO and at least one is below GMTINY do not interact.
      !!
      !! The flattened pair list is not used here: the two triangular blocks already cover exactly the interacting pairs.
      !!
      !! Adapted from Hal Levison's LIPAD routine symba6_helio_getacch
      implicit none
      ! Arguments
      class(lipad_pl),            intent(inout) :: self
         !! LIPAD massive body object
      class(swiftest_parameters), intent(inout) :: param
         !! Current Swiftest run configuration parameters
      ! Internals
      integer(I4B) :: nemb, nsub

      associate(npl => self%nbody, nplm => self%nplm)
         if (npl <= 1) return

         nemb = self%get_nembryo()
         nsub = nplm - nemb

         ! Every pair that contains at least one full embryo
         if (nemb > 0) call swiftest_kick_getacch_int_all(npl, nemb, self%rh, self%Gmass, self%radius, self%ah)

         ! Pairs of sub-embryos
         if (nsub > 1) call swiftest_kick_getacch_int_all(nsub, nsub, self%rh(:, nemb+1:nplm), self%Gmass(nemb+1:nplm), &
                                                          self%radius(nemb+1:nplm), self%ah(:, nemb+1:nplm))
      end associate

      return
   end subroutine lipad_kick_getacch_int_pl


   pure module function lipad_kick_get_nembryo(self) result(nemb)
      !! author: David A. Minton
      !!
      !! Number of full embryos. Bodies are sorted by decreasing mass, so the full embryos are the leading block of the 
      !! bodies above GMTINY. The force and the potential energy both use this count, so they always agree on which pairs 
      !! interact.
      implicit none
      ! Arguments
      class(lipad_pl), intent(in) :: self 
         !! LIPAD massive body object
      integer(I4B)                :: nemb 
         !! Number of full embryos

      nemb = 0
      do while (nemb < self%nplm)
         if (self%Gmass(nemb + 1) < self%GMEMBRYO) exit
         nemb = nemb + 1
      end do

      return
   end function lipad_kick_get_nembryo


   pure module function lipad_kick_lpair_gravity(self, i, j) result(lgrav)
      !! author: David A. Minton
      !!
      !! Returns .true. unless the pair (i, j) is a tracer and a sub-embryo, or two tracers. Used by the SyMBA encounter-list 
      !! force loops and the escape energy accounting so that they agree with lipad_kick_getacch_int_pl and 
      !! lipad_util_get_potential_energy_pl.
      implicit none
      ! Arguments
      class(lipad_pl), intent(in) :: self
         !! LIPAD massive body object
      integer(I4B),    intent(in) :: i, j
         !! Indices of the pair of bodies
      logical                     :: lgrav
         !! .true. if the pair interacts gravitationally

      lgrav = .not. ((self%lmtiny(i) .or. self%lmtiny(j)) .and. (max(self%Gmass(i), self%Gmass(j)) < self%GMEMBRYO))

      return
   end function lipad_kick_lpair_gravity

end submodule s_lipad_kick
