! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(operators) s_operator_mag
   !! author: David A. Minton
   !!
   !! Contains implementations for the .mag. operator for all defined real types
   !! Computes the magnitude of a vector or array of vectors using norm2
   !! Single vector implementations:  B   = .mag. A(1:3)
   !! Vector list implementations:   B(:) = .mag. A(1:3, :)
contains

   pure module function operator_mag_sp(A) result(B)
      implicit none
      real(SP), dimension(:), intent(in) :: A
         !! Input vector
      real(SP)                           :: B
         !! Magnitude of A
      B = sqrt(dot_product(A(:), A(:)))
      return
   end function operator_mag_sp

   pure module function operator_mag_dp(A) result(B)
      implicit none
      real(DP), dimension(:), intent(in) :: A
         !! Input vector
      real(DP)                           :: B
         !! Magnitude of A
      B = sqrt(dot_product(A(:), A(:)))
      return
   end function operator_mag_dp

#ifdef QUADPREC
   pure module function operator_mag_qp(A) result(B)
      !! author: David A. Minton
      !!
      !! Computes the magnitude of a quad precision vector.
      implicit none
      real(QP), dimension(:), intent(in) :: A !! Input vector
      real(QP)                           :: B !! Magnitude of A
      B = sqrt(dot_product(A(:), A(:)))
      return
   end function operator_mag_qp
#endif

   pure module function operator_mag_el_sp(A) result(B)
      implicit none
      real(SP), dimension(:,:), intent(in) :: A
         !! Input array of vectors, shape (NDIM, n)
      real(SP), dimension(:), allocatable  :: B
         !! Magnitude of each column of A
      integer(I4B)  :: i, n
      n = size(A, 2)
      if (allocated(B)) deallocate(B)
      allocate(B(n))
      do i = 1, n
         B(i) = sqrt(dot_product(A(:, i), A(:, i)))
      end do
      return
   end function operator_mag_el_sp

   pure module function operator_mag_el_dp(A) result(B)
      implicit none
      real(DP), dimension(:,:), intent(in) :: A
         !! Input array of vectors, shape (NDIM, n)
      real(DP), dimension(:), allocatable  :: B
         !! Magnitude of each column of A
      integer(I4B)  :: i, n
      n = size(A, 2)
      if (allocated(B)) deallocate(B)
      allocate(B(n))
      do i = 1, n
         B(i) = sqrt(dot_product(A(:, i), A(:, i)))
      end do
      return
   end function operator_mag_el_dp

#ifdef QUADPREC
   pure module function operator_mag_el_qp(A) result(B)
      implicit none
      real(QP), dimension(:,:), intent(in) :: A
         !! Input array of vectors, shape (NDIM, n)
      real(QP), dimension(:), allocatable  :: B
         !! Magnitude of each column of A
      integer(I4B)  :: i, n
      n = size(A, 2)
      if (allocated(B)) deallocate(B)
      allocate(B(n))
      do i = 1, n
         B(i) = sqrt(dot_product(A(:, i), A(:, i)))
      end do
      return
   end function operator_mag_el_qp
#endif

end submodule s_operator_mag

