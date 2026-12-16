! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (coarray) s_coarray_clone
   use swiftest
contains


   module subroutine coarray_component_clone_char(var, src_img)
      !! author: David A. Minton
      !!
      !! Broadcasts a character variable from the specified source image to all images.
      !! The default source image is 1.
      implicit none
      ! Arguments
      character(len=*), intent(inout) :: var !! Variable to broadcast; overwritten on all images with the source image's value
      integer(I4B), intent(in), optional :: src_img !! Index of the source image (default 1)
      ! Internals
      integer(I4B) :: si

      if (present(src_img)) then
         si = src_img
      else
         si = 1
      end if

      call co_broadcast(var, si)

      return
   end subroutine coarray_component_clone_char


   module subroutine coarray_component_clone_DP_arr1D(var, src_img)
      !! author: David A. Minton
      !!
      !! Broadcasts a real(DP) 1D allocatable array from the specified source image to all images.
      !! The default source image is 1.
      implicit none
      ! Arguments
      real(DP), dimension(:), allocatable, intent(inout) :: var
         !! Array to broadcast; overwritten on all images with the source image's array
      integer(I4B), intent(in), optional :: src_img !! Index of the source image (default 1)
      ! Internals
      integer(I4B) :: si, n
      logical :: lalloc

      if (present(src_img)) then
         si = src_img
      else
         si = 1
      end if

      lalloc = allocated(var)
      if (lalloc) then
         n = size(var)
      else
         n = 0
      end if
      call co_broadcast(lalloc, si)
      call co_broadcast(n, si)

      if (.not. lalloc) then
         if (this_image() /= si .and. allocated(var)) deallocate(var)
         return
      end if

      if (this_image() /= si) then
         if (allocated(var)) deallocate(var)
         allocate(var(n))
      end if
      if (n > 0) call co_broadcast(var, si)

      return
   end subroutine coarray_component_clone_DP_arr1D


   module subroutine coarray_component_clone_DP_vec2D(var, src_img)
      !! author: David A. Minton
      !!
      !! Broadcasts a real(DP) 2D allocatable array from the specified source image to all images.
      !! The default source image is 1.
      implicit none
      ! Arguments
      real(DP), dimension(:,:), allocatable, intent(inout) :: var
         !! Array to broadcast; overwritten on all images with the source image's array
      integer(I4B), intent(in), optional :: src_img !! Index of the source image (default 1)
      ! Internals
      integer(I4B) :: si, n1, n2
      logical :: lalloc

      if (present(src_img)) then
         si = src_img
      else
         si = 1
      end if

      lalloc = allocated(var)
      if (lalloc) then
         n1 = size(var, dim=1)
         n2 = size(var, dim=2)
      else
         n1 = 0
         n2 = 0
      end if
      call co_broadcast(lalloc, si)
      call co_broadcast(n1, si)
      call co_broadcast(n2, si)

      if (.not. lalloc) then
         if (this_image() /= si .and. allocated(var)) deallocate(var)
         return
      end if

      if (this_image() /= si) then
         if (allocated(var)) deallocate(var)
         allocate(var(n1, n2))
      end if
      if (n1 > 0 .and. n2 > 0) call co_broadcast(var, si)

      return
   end subroutine coarray_component_clone_DP_vec2D


   module subroutine coarray_component_clone_I4B_arr1D(var, src_img)
      !! author: David A. Minton
      !!
      !! Broadcasts an integer(I4B) 1D allocatable array from the specified source image to all images.
      !! The default source image is 1.
      implicit none
      ! Arguments
      integer(I4B), dimension(:), allocatable, intent(inout) :: var
         !! Array to broadcast; overwritten on all images with the source image's array
      integer(I4B), intent(in), optional :: src_img !! Index of the source image (default 1)
      ! Internals
      integer(I4B) :: si, n
      logical :: lalloc

      if (present(src_img)) then
         si = src_img
      else
         si = 1
      end if

      lalloc = allocated(var)
      if (lalloc) then
         n = size(var)
      else
         n = 0
      end if
      call co_broadcast(lalloc, si)
      call co_broadcast(n, si)

      if (.not. lalloc) then
         if (this_image() /= si .and. allocated(var)) deallocate(var)
         return
      end if

      if (this_image() /= si) then
         if (allocated(var)) deallocate(var)
         allocate(var(n))
      end if
      if (n > 0) call co_broadcast(var, si)

      return
   end subroutine coarray_component_clone_I4B_arr1D


   module subroutine coarray_component_clone_lgt_arr1D(var, src_img)
      !! author: David A. Minton
      !!
      !! Broadcasts a logical 1D allocatable array from the specified source image to all images.
      !! The default source image is 1.
      implicit none
      ! Arguments
      logical, dimension(:), allocatable, intent(inout) :: var
         !! Array to broadcast; overwritten on all images with the source image's array
      integer(I4B), intent(in), optional :: src_img !! Index of the source image (default 1)
      ! Internals
      integer(I4B) :: si, n
      logical :: lalloc

      if (present(src_img)) then
         si = src_img
      else
         si = 1
      end if

      lalloc = allocated(var)
      if (lalloc) then
         n = size(var)
      else
         n = 0
      end if
      call co_broadcast(lalloc, si)
      call co_broadcast(n, si)

      if (.not. lalloc) then
         if (this_image() /= si .and. allocated(var)) deallocate(var)
         return
      end if

      if (this_image() /= si) then
         if (allocated(var)) deallocate(var)
         allocate(var(n))
      end if
      if (n > 0) call co_broadcast(var, si)

      return
   end subroutine coarray_component_clone_lgt_arr1D

end submodule s_coarray_clone
