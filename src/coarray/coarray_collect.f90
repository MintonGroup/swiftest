! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (coarray) s_coarray_collect
   use swiftest
contains

   module subroutine coarray_component_collect_DP_arr1D(var, dest_img)
      !! author: David A. Minton
      !!
      !! Collects a real(DP) 1D allocatable array from all images into destination image.
      !! The default destination image is 1.
      implicit none
      ! Arguments
      real(DP), dimension(:), allocatable, intent(inout) :: var
         !! Local array; on exit, all images' arrays concatenated on the destination image (deallocated elsewhere)
      integer(I4B), intent(in), optional :: dest_img !! Index of the destination image (default 1)
      ! Internals
      real(DP), dimension(:), codimension[:], allocatable :: tmp
      integer(I4B), dimension(:), allocatable :: counts
      real(DP), dimension(:), allocatable :: gathered
      integer(I4B) :: img, di, nimg, nmax, ntot, pos

      if (present(dest_img)) then
         di = dest_img
      else
         di = 1
      end if

      allocate(counts(num_images()))
      counts = 0
      if (allocated(var)) then
         counts(this_image()) = size(var)
      else
         counts(this_image()) = -1
      end if
      call co_sum(counts)

      if (all(counts < 0)) return

      ntot = sum(counts, mask=(counts > 0))
      if (ntot == 0) then
         if (this_image() == di) then
            if (.not. allocated(var)) allocate(var(0))
         else
            if (allocated(var)) deallocate(var)
         end if
         return
      end if

      nmax = maxval(counts)
      allocate(tmp(nmax)[*])
      nimg = counts(this_image())
      if (nimg > 0) tmp(1:nimg) = var(1:nimg)
      sync all

      if (this_image() == di) then
         allocate(gathered(ntot))
         pos = 1
         do img = 1, num_images()
            nimg = counts(img)
            if (nimg > 0) then
               gathered(pos:pos + nimg - 1) = tmp(1:nimg)[img]
               pos = pos + nimg
            end if
         end do
         call move_alloc(gathered, var)
      else
         if (allocated(var)) deallocate(var)
      end if

      sync all
      deallocate(tmp)

      return
   end subroutine coarray_component_collect_DP_arr1D


   module subroutine coarray_component_collect_DP_vec2D(var, dest_img)
      !! author: David A. Minton
      !!
      !! Collects a real(DP) 2D allocatable array from all images into destination image.
      !! The default destination image is 1.
      implicit none
      ! Arguments
      real(DP), dimension(:,:), allocatable, intent(inout) :: var
         !! Local array; on exit, all images' arrays concatenated on the destination image (deallocated elsewhere)
      integer(I4B), intent(in), optional :: dest_img !! Index of the destination image (default 1)
      ! Internals
      real(DP), dimension(:,:), codimension[:], allocatable :: tmp
      integer(I4B), dimension(:), allocatable :: counts
      real(DP), dimension(:,:), allocatable :: gathered
      integer(I4B) :: img, di, nimg, nmax, ntot, pos, n1

      if (present(dest_img)) then
         di = dest_img
      else
         di = 1
      end if

      allocate(counts(num_images()))
      counts = 0
      n1 = 0
      if (allocated(var)) then
         n1 = size(var, dim=1)
         counts(this_image()) = size(var, dim=2)
      else
         counts(this_image()) = -1
      end if
      call co_sum(counts)
      call co_max(n1)

      if (all(counts < 0)) return
      if (n1 == 0) n1 = NDIM

      ntot = sum(counts, mask=(counts > 0))
      if (ntot == 0) then
         if (this_image() == di) then
            if (.not. allocated(var)) allocate(var(n1, 0))
         else
            if (allocated(var)) deallocate(var)
         end if
         return
      end if

      nmax = maxval(counts)
      allocate(tmp(n1, nmax)[*])
      nimg = counts(this_image())
      if (nimg > 0) tmp(:, 1:nimg) = var(:, 1:nimg)
      sync all

      if (this_image() == di) then
         allocate(gathered(n1, ntot))
         pos = 1
         do img = 1, num_images()
            nimg = counts(img)
            if (nimg > 0) then
               gathered(:, pos:pos + nimg - 1) = tmp(:, 1:nimg)[img]
               pos = pos + nimg
            end if
         end do
         call move_alloc(gathered, var)
      else
         if (allocated(var)) deallocate(var)
      end if

      sync all
      deallocate(tmp)

      return
   end subroutine coarray_component_collect_DP_vec2D


   module subroutine coarray_component_collect_I4B_arr1D(var, dest_img)
      !! author: David A. Minton
      !!
      !! Collects an integer(I4B) 1D allocatable array from all images into destination image.
      !! The default destination image is 1.
      implicit none
      ! Arguments
      integer(I4B), dimension(:), allocatable, intent(inout) :: var
         !! Local array; on exit, all images' arrays concatenated on the destination image (deallocated elsewhere)
      integer(I4B), intent(in), optional :: dest_img !! Index of the destination image (default 1)
      ! Internals
      integer(I4B), dimension(:), codimension[:], allocatable :: tmp
      integer(I4B), dimension(:), allocatable :: counts
      integer(I4B), dimension(:), allocatable :: gathered
      integer(I4B) :: img, di, nimg, nmax, ntot, pos

      if (present(dest_img)) then
         di = dest_img
      else
         di = 1
      end if

      allocate(counts(num_images()))
      counts = 0
      if (allocated(var)) then
         counts(this_image()) = size(var)
      else
         counts(this_image()) = -1
      end if
      call co_sum(counts)

      if (all(counts < 0)) return

      ntot = sum(counts, mask=(counts > 0))
      if (ntot == 0) then
         if (this_image() == di) then
            if (.not. allocated(var)) allocate(var(0))
         else
            if (allocated(var)) deallocate(var)
         end if
         return
      end if

      nmax = maxval(counts)
      allocate(tmp(nmax)[*])
      nimg = counts(this_image())
      if (nimg > 0) tmp(1:nimg) = var(1:nimg)
      sync all

      if (this_image() == di) then
         allocate(gathered(ntot))
         pos = 1
         do img = 1, num_images()
            nimg = counts(img)
            if (nimg > 0) then
               gathered(pos:pos + nimg - 1) = tmp(1:nimg)[img]
               pos = pos + nimg
            end if
         end do
         call move_alloc(gathered, var)
      else
         if (allocated(var)) deallocate(var)
      end if

      sync all
      deallocate(tmp)

      return
   end subroutine coarray_component_collect_I4B_arr1D


   module subroutine coarray_component_collect_lgt_arr1D(var, dest_img)
      !! author: David A. Minton
      !!
      !! Collects a logical 1D allocatable array from all images into destination image.
      !! The default destination image is 1.
      implicit none
      ! Arguments
      logical, dimension(:), allocatable, intent(inout) :: var
         !! Local array; on exit, all images' arrays concatenated on the destination image (deallocated elsewhere)
      integer(I4B), intent(in), optional :: dest_img !! Index of the destination image (default 1)
      ! Internals
      logical, dimension(:), codimension[:], allocatable :: tmp
      integer(I4B), dimension(:), allocatable :: counts
      logical, dimension(:), allocatable :: gathered
      integer(I4B) :: img, di, nimg, nmax, ntot, pos

      if (present(dest_img)) then
         di = dest_img
      else
         di = 1
      end if

      allocate(counts(num_images()))
      counts = 0
      if (allocated(var)) then
         counts(this_image()) = size(var)
      else
         counts(this_image()) = -1
      end if
      call co_sum(counts)

      if (all(counts < 0)) return

      ntot = sum(counts, mask=(counts > 0))
      if (ntot == 0) then
         if (this_image() == di) then
            if (.not. allocated(var)) allocate(var(0))
         else
            if (allocated(var)) deallocate(var)
         end if
         return
      end if

      nmax = maxval(counts)
      allocate(tmp(nmax)[*])
      nimg = counts(this_image())
      if (nimg > 0) tmp(1:nimg) = var(1:nimg)
      sync all

      if (this_image() == di) then
         allocate(gathered(ntot))
         pos = 1
         do img = 1, num_images()
            nimg = counts(img)
            if (nimg > 0) then
               gathered(pos:pos + nimg - 1) = tmp(1:nimg)[img]
               pos = pos + nimg
            end if
         end do
         call move_alloc(gathered, var)
      else
         if (allocated(var)) deallocate(var)
      end if

      sync all
      deallocate(tmp)

      return
   end subroutine coarray_component_collect_lgt_arr1D

end submodule s_coarray_collect
