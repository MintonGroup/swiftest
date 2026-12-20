! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (coarray) s_coarray_scatter
   !! Scatters body arrays from one image so that each image receives only its own block of bodies. Image i gets the
   !! counts(i) bodies that follow those of images 1 to i-1. This sends each body's data once, where a broadcast followed
   !! by a spill sends every body's data to every image.
   !!
   !! An array that is not allocated on the source image ends up deallocated everywhere. An array that is allocated but
   !! holds fewer than sum(counts) bodies is not a per-body array: it is broadcast whole, as coclone does.
   use swiftest
contains

   module subroutine coarray_component_scatter_DP_arr1D(var, counts, src_img, width)
      !! author: David A. Minton
      !!
      !! Scatters a real(DP) 1D allocatable array from the source image (default 1), so that each image keeps only its own
      !! block of bodies.
      implicit none
      ! Arguments
      real(DP), dimension(:), allocatable, intent(inout) :: var
         !! Array to scatter; on exit, each image holds only its own block of the source image's array
      integer(I4B), dimension(:), intent(in) :: counts
         !! Number of bodies that go to each image (the same on all images)
      integer(I4B), intent(in), optional :: src_img !! Index of the source image (default 1)
      integer(I4B), intent(in), optional :: width   !! Number of array entries per body (default 1)
      ! Internals
      real(DP), dimension(:), codimension[:], allocatable :: tmp
      real(DP), dimension(:), allocatable :: mine
      integer(I4B) :: si, w, img, pos, n, mode

      if (present(src_img)) then
         si = src_img
      else
         si = 1
      end if
      if (present(width)) then
         w = width
      else
         w = 1
      end if

      ! mode 0: not allocated; mode 1: not a per-body array, so broadcast it whole; mode 2: scatter
      if (this_image() == si) then
         if (.not. allocated(var)) then
            mode = 0
         else if (size(var) < w * sum(counts)) then
            mode = 1
         else
            mode = 2
         end if
      end if
      call co_broadcast(mode, si)

      select case(mode)
      case(0)
         if (allocated(var)) deallocate(var)
         return
      case(1)
         call coclone(var, si)
         return
      end select

      allocate(tmp(w * max(maxval(counts), 1))[*])
      if (this_image() == si) then
         pos = 0
         do img = 1, num_images()
            n = w * counts(img)
            if (img == si) then
               allocate(mine(n))
               if (n > 0) mine(:) = var(pos + 1:pos + n)
            else if (n > 0) then
               tmp(1:n)[img] = var(pos + 1:pos + n)
            end if
            pos = pos + n
         end do
      end if
      sync all

      if (this_image() /= si) then
         n = w * counts(this_image())
         allocate(mine(n))
         if (n > 0) mine(:) = tmp(1:n)
      end if
      call move_alloc(mine, var)
      deallocate(tmp)

      return
   end subroutine coarray_component_scatter_DP_arr1D


   module subroutine coarray_component_scatter_DP_vec2D(var, counts, src_img)
      !! author: David A. Minton
      !!
      !! Scatters a real(DP) 2D allocatable array along its second (body) dimension from the source image (default 1), so
      !! that each image keeps only its own block of bodies.
      implicit none
      ! Arguments
      real(DP), dimension(:,:), allocatable, intent(inout) :: var
         !! Array to scatter along its second dimension; on exit, each image holds only its own block
      integer(I4B), dimension(:), intent(in) :: counts
         !! Number of bodies that go to each image (the same on all images)
      integer(I4B), intent(in), optional :: src_img !! Index of the source image (default 1)
      ! Internals
      real(DP), dimension(:,:), codimension[:], allocatable :: tmp
      real(DP), dimension(:,:), allocatable :: mine
      integer(I4B) :: si, img, pos, n, n1, mode

      if (present(src_img)) then
         si = src_img
      else
         si = 1
      end if

      ! mode 0: not allocated; mode 1: not a per-body array, so broadcast it whole; mode 2: scatter
      n1 = 0
      if (this_image() == si) then
         if (.not. allocated(var)) then
            mode = 0
         else if (size(var, dim=2) < sum(counts)) then
            mode = 1
         else
            mode = 2
            n1 = size(var, dim=1)
         end if
      end if
      call co_broadcast(mode, si)

      select case(mode)
      case(0)
         if (allocated(var)) deallocate(var)
         return
      case(1)
         call coclone(var, si)
         return
      end select

      call co_broadcast(n1, si)
      allocate(tmp(max(n1, 1), max(maxval(counts), 1))[*])
      if (this_image() == si) then
         pos = 0
         do img = 1, num_images()
            n = counts(img)
            if (img == si) then
               allocate(mine(n1, n))
               if (n > 0 .and. n1 > 0) mine(:,:) = var(:, pos + 1:pos + n)
            else if (n > 0 .and. n1 > 0) then
               tmp(1:n1, 1:n)[img] = var(:, pos + 1:pos + n)
            end if
            pos = pos + n
         end do
      end if
      sync all

      if (this_image() /= si) then
         n = counts(this_image())
         allocate(mine(n1, n))
         if (n > 0 .and. n1 > 0) mine(:,:) = tmp(1:n1, 1:n)
      end if
      call move_alloc(mine, var)
      deallocate(tmp)

      return
   end subroutine coarray_component_scatter_DP_vec2D


   module subroutine coarray_component_scatter_I4B_arr1D(var, counts, src_img, width)
      !! author: David A. Minton
      !!
      !! Scatters an integer(I4B) 1D allocatable array from the source image (default 1), so that each image keeps only its own
      !! block of bodies.
      implicit none
      ! Arguments
      integer(I4B), dimension(:), allocatable, intent(inout) :: var
         !! Array to scatter; on exit, each image holds only its own block of the source image's array
      integer(I4B), dimension(:), intent(in) :: counts
         !! Number of bodies that go to each image (the same on all images)
      integer(I4B), intent(in), optional :: src_img !! Index of the source image (default 1)
      integer(I4B), intent(in), optional :: width   !! Number of array entries per body (default 1)
      ! Internals
      integer(I4B), dimension(:), codimension[:], allocatable :: tmp
      integer(I4B), dimension(:), allocatable :: mine
      integer(I4B) :: si, w, img, pos, n, mode

      if (present(src_img)) then
         si = src_img
      else
         si = 1
      end if
      if (present(width)) then
         w = width
      else
         w = 1
      end if

      ! mode 0: not allocated; mode 1: not a per-body array, so broadcast it whole; mode 2: scatter
      if (this_image() == si) then
         if (.not. allocated(var)) then
            mode = 0
         else if (size(var) < w * sum(counts)) then
            mode = 1
         else
            mode = 2
         end if
      end if
      call co_broadcast(mode, si)

      select case(mode)
      case(0)
         if (allocated(var)) deallocate(var)
         return
      case(1)
         call coclone(var, si)
         return
      end select

      allocate(tmp(w * max(maxval(counts), 1))[*])
      if (this_image() == si) then
         pos = 0
         do img = 1, num_images()
            n = w * counts(img)
            if (img == si) then
               allocate(mine(n))
               if (n > 0) mine(:) = var(pos + 1:pos + n)
            else if (n > 0) then
               tmp(1:n)[img] = var(pos + 1:pos + n)
            end if
            pos = pos + n
         end do
      end if
      sync all

      if (this_image() /= si) then
         n = w * counts(this_image())
         allocate(mine(n))
         if (n > 0) mine(:) = tmp(1:n)
      end if
      call move_alloc(mine, var)
      deallocate(tmp)

      return
   end subroutine coarray_component_scatter_I4B_arr1D


   module subroutine coarray_component_scatter_lgt_arr1D(var, counts, src_img)
      !! author: David A. Minton
      !!
      !! Scatters a logical 1D allocatable array from the source image (default 1), so that each image keeps only its own
      !! block of bodies.
      implicit none
      ! Arguments
      logical, dimension(:), allocatable, intent(inout) :: var
         !! Array to scatter; on exit, each image holds only its own block of the source image's array
      integer(I4B), dimension(:), intent(in) :: counts
         !! Number of bodies that go to each image (the same on all images)
      integer(I4B), intent(in), optional :: src_img !! Index of the source image (default 1)
      ! Internals
      logical, dimension(:), codimension[:], allocatable :: tmp
      logical, dimension(:), allocatable :: mine
      integer(I4B) :: si, w, img, pos, n, mode

      if (present(src_img)) then
         si = src_img
      else
         si = 1
      end if
      w = 1

      ! mode 0: not allocated; mode 1: not a per-body array, so broadcast it whole; mode 2: scatter
      if (this_image() == si) then
         if (.not. allocated(var)) then
            mode = 0
         else if (size(var) < w * sum(counts)) then
            mode = 1
         else
            mode = 2
         end if
      end if
      call co_broadcast(mode, si)

      select case(mode)
      case(0)
         if (allocated(var)) deallocate(var)
         return
      case(1)
         call coclone(var, si)
         return
      end select

      allocate(tmp(w * max(maxval(counts), 1))[*])
      if (this_image() == si) then
         pos = 0
         do img = 1, num_images()
            n = w * counts(img)
            if (img == si) then
               allocate(mine(n))
               if (n > 0) mine(:) = var(pos + 1:pos + n)
            else if (n > 0) then
               tmp(1:n)[img] = var(pos + 1:pos + n)
            end if
            pos = pos + n
         end do
      end if
      sync all

      if (this_image() /= si) then
         n = w * counts(this_image())
         allocate(mine(n))
         if (n > 0) mine(:) = tmp(1:n)
      end if
      call move_alloc(mine, var)
      deallocate(tmp)

      return
   end subroutine coarray_component_scatter_lgt_arr1D

end submodule s_coarray_scatter
