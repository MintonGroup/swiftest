! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

module shgrav
   !! author: David A. Minton and Kaustub Anand
   !!
   !! This module defines functions used for the computation of accelerations based on spherical harmonics representation of the
   !! gravitational potential of the central body. It uses the SHTOOLS library https://shtools.github.io/SHTOOLS/
   use swiftest
   implicit none
   public

   interface
      module function shgrav_body_frame(rot) result(E)
         !! Returns the body-fixed frame of the central body from its spin vector.
         implicit none
         real(DP), dimension(NDIM), intent(in) :: rot
            !! Spin vector of the central body (any units)
         real(DP), dimension(NDIM, NDIM) :: E
            !! Rows: the node of the equator, the direction 90 degrees ahead of it, and the spin axis
      end function shgrav_body_frame

      module subroutine shgrav_g_acc_one(GMcb, r_0, phi_cb, rh, c_lm, g_sph, GMpl, aoblcb, rot)
      !! author: Kaustub P. Anand
      !!
      !! Calculate the acceleration terms for one pair of bodies given c_lm, theta, phi, r
      implicit none
      ! Arguments
      real(DP), intent(in) :: GMcb
         !! GMass of the central body
      real(DP), intent(in) :: r_0
         !! radius of the central body
      real(DP), intent(in) :: phi_cb
         !! rotation phase angle of the central body
      real(DP), intent(in), dimension(:) :: rh
         !! distance vector of body
      real(DP), intent(in), dimension(:, :, :) :: c_lm
         !! Spherical Harmonic coefficients
      real(DP), intent(out), dimension(NDIM) :: g_sph
         !! acceleration vector
      real(DP), intent(in),  optional :: GMpl
         !! Mass of input body if it is not a test particle
      real(DP), dimension(:), intent(inout), optional :: aoblcb
         !! Barycentric acceleration of central body (only for massive input b
      real(DP), dimension(:), intent(in), optional :: rot
         !! Spin vector of the central body, which sets its pole

      end subroutine shgrav_g_acc_one

      module subroutine shgrav_acc_points(GMcb, r_0, phase, rot, c_lm, r, acc, lmask, pot)
         implicit none
         real(DP), intent(in) :: GMcb, r_0
            !! G * mass and radius of the central body
         real(DP), intent(in) :: phase
            !! Rotation phase of the central body (radians)
         real(DP), dimension(:), intent(in) :: rot
            !! Spin vector of the central body, which sets its pole (zero: the pole is the z axis)
         real(DP), dimension(:,:,:), intent(in) :: c_lm
            !! Spherical harmonic coefficients
         real(DP), dimension(:,:), intent(in) :: r
            !! Positions relative to the central body (NDIM, n)
         real(DP), dimension(:,:), intent(inout) :: acc
            !! Accelerations (NDIM, n); left alone at masked points
         logical, dimension(:), intent(in), optional :: lmask
            !! The points to compute (default: all)
         real(DP), dimension(:), intent(inout), optional :: pot
            !! Potential energies per unit mass of the degree 1 and up terms (n), with the same degrees as the
            !! accelerations; left alone at masked points
      end subroutine shgrav_acc_points

      module subroutine shgrav_acc(body, nbody_system, t)
         implicit none
         class(swiftest_body), intent(inout) :: body
            !! Swiftest body object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         real(DP),             intent(in)    :: t
            !! Time of the accelerations, which sets the central body's rotation phase
      end subroutine shgrav_acc

      module subroutine shgrav_pot_system(self)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system object
      end subroutine shgrav_pot_system

      module function shgrav_pot_one(GMcb, Mpl, r_0, phi_cb, rh, c_lm, rot) result(oblpot)
         implicit none
         real(DP), intent(in) :: GMcb
            !! G * mass of the central body
         real(DP), intent(in), optional :: Mpl
            !! Mass of the body (default: the potential per unit mass)
         real(DP), intent(in) :: r_0
            !! Radius of the central body
         real(DP), intent(in) :: phi_cb
            !! Rotation phase of the central body (radians)
         real(DP), intent(in), dimension(:) :: rh
            !! Position of the body relative to the central body
         real(DP), intent(in), dimension(:, :, :) :: c_lm
            !! Spherical harmonic coefficients
         real(DP), intent(in), dimension(:), optional :: rot
            !! Spin vector of the central body, which sets its pole
         real(DP) :: oblpot
            !! Potential energy of the body in the non-spherical part of the field
      end function shgrav_pot_one

   end interface

end module shgrav

