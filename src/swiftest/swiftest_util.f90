! Copyright 2026 - David Minton
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (swiftest) s_swiftest_util
   use whm
   use rmvs
   use helio
   use symba
   use fraggle
   use ringmoons
   use tu4
   use ias15
   use swiftest_arrow_store
   use omp_tuning, only: omp_tuning_nthreads
contains

   module subroutine swiftest_parts(nbody_system, sys, cb, pl, tp)
      !! author: David A. Minton
      !!
      !! Pointers to a Swiftest system and its parts, as their Swiftest types. A system is passed around as its base class,
      !! and its parts are declared as the base classes of the bodies, so a procedure that needs the Swiftest components
      !! would otherwise open a select type for each. Ask for only the parts needed. A system of another type is an
      !! error. The pointers stay associated as long as the system does, so the actual argument must have the target
      !! attribute (as every dummy argument that holds a system does).
      implicit none
      ! Arguments
      class(base_nbody_system), target, intent(inout) :: nbody_system
         !! The system, of any type
      class(swiftest_nbody_system), pointer, optional, intent(out) :: sys
         !! The system, as its own type
      class(swiftest_cb),           pointer, optional, intent(out) :: cb
         !! The central body
      class(swiftest_pl),           pointer, optional, intent(out) :: pl
         !! The massive bodies
      class(swiftest_tp),           pointer, optional, intent(out) :: tp
         !! The test particles

      select type(s => nbody_system)
      class is (swiftest_nbody_system)
         if (present(sys)) sys => s
         if (present(cb)) cb => s%cb
         if (present(pl)) pl => s%pl
         if (present(tp)) tp => s%tp
      class default
         call swiftest_parts_error("system")
      end select

      return

   contains

      subroutine swiftest_parts_error(what)
         !! Stop the run: a part of the system is not of the expected type
         character(len=*), intent(in) :: what
            !! The part
         write(*,*) "swiftest_parts: the " // what // " is not of the Swiftest type"
         call base_util_exit(FAILURE)
      end subroutine swiftest_parts_error

   end subroutine swiftest_parts



   module subroutine swiftest_util_append_arr_info(arr, source, nold, lsource_mask)
      !! author: David A. Minton
      !!
      !! Append a single array of particle information type onto another. If the destination array is not allocated, or is not big
      !! enough, this will allocate space for it.
      implicit none
      ! Arguments
      type(swiftest_particle_info), dimension(:), allocatable, intent(inout) :: arr
         !! Destination array
      type(swiftest_particle_info), dimension(:), allocatable, intent(in) :: source
         !! Array to append
      integer(I4B), intent(in), optional :: nold
         !! Extent of original array. If passed the source array will begin at arr(nold+1). Otherwise, the size of arr will be used.
      logical, dimension(:), intent(in), optional :: lsource_mask
         !! Logical mask indicating which elements to append to
      ! Internals
      integer(I4B) :: nnew, nsrc, nend_orig, i
      integer(I4B), dimension(:), allocatable :: idx

      if (.not.allocated(source)) return

      if (present(lsource_mask)) then
         nsrc = count(lsource_mask(:))
      else
         nsrc = size(source)
      end if
      if (nsrc == 0) return

      if (.not.allocated(arr)) then
         nend_orig = 0
         allocate(arr(nsrc))
      else
         if (present(nold)) then
            nend_orig = nold
         else
            nend_orig = size(arr)
         end if
         call util_resize(arr, nend_orig + nsrc)
      end if
      nnew = nend_orig + nsrc

      allocate(idx(nsrc))
      if (present(lsource_mask)) then
         idx = pack([(i, i = 1, size(lsource_mask))], lsource_mask(:))
      else
         idx = [(i, i = 1, nsrc)]
      end  if

      call swiftest_util_copy_particle_info_arr(source(:), arr(nend_orig+1:nnew), idx)

      return
   end subroutine swiftest_util_append_arr_info


   module subroutine swiftest_util_append_arr_kin(arr, source, nold, lsource_mask)
      !! author: David A. Minton
      !!
      !! Append a single array of kinship type onto another. If the destination array is not allocated, or is not big enough, this
      !! will allocate space for it.
      implicit none
      ! Arguments
      type(swiftest_kinship), dimension(:), allocatable, intent(inout) :: arr
         !! Destination array
      type(swiftest_kinship), dimension(:), allocatable, intent(in) :: source
         !! Array to append
      integer(I4B), intent(in), optional :: nold
         !! Extent of original array. If passed the source array will begin at arr(nold+1). Otherwise, the size of arr will be used.
      logical, dimension(:), intent(in), optional :: lsource_mask
         !! Logical mask indicating which elements to append to
      ! Internals
      integer(I4B) :: nnew, nsrc, nend_orig

      if (.not.allocated(source)) return

      if (present(lsource_mask)) then
         nsrc = count(lsource_mask(:))
      else
         nsrc = size(source)
      end if
      if (nsrc == 0) return

      if (.not.allocated(arr)) then
         nend_orig = 0
         allocate(arr(nsrc))
      else
         if (present(nold)) then
            nend_orig = nold
         else
            nend_orig = size(arr)
         end if
         call util_resize(arr, nend_orig + nsrc)
      end if
      nnew = nend_orig + nsrc

      if (present(lsource_mask)) then
         arr(nend_orig + 1:nnew) = pack(source(1:size(lsource_mask)), lsource_mask(:))
      else
         arr(nend_orig + 1:nnew) = source(1:nsrc)
      end if

      return
   end subroutine swiftest_util_append_arr_kin


   module subroutine swiftest_util_append_body(self, source, lsource_mask)
      !! author: David A. Minton
      !!
      !! Append components from one Swiftest body object to another.
      !! This method will automatically resize the destination body if it is too small
      implicit none
      ! Arguments
      class(swiftest_body),  intent(inout) :: self
         !! Swiftest body object
      class(swiftest_body),  intent(in) :: source
         !! Source object to append
      logical, dimension(:), intent(in) :: lsource_mask
         !! Logical mask indicating which elements to append to

      call util_append(self%id, source%id, lsource_mask=lsource_mask)
      call util_append(self%info, source%info, lsource_mask=lsource_mask)
      call util_append(self%lmask, source%lmask, lsource_mask=lsource_mask)
      call util_append(self%status, source%status, lsource_mask=lsource_mask)
      call util_append(self%ldiscard, source%ldiscard, lsource_mask=lsource_mask)
      call util_append(self%lencounter, source%lencounter, lsource_mask=lsource_mask)
      call util_append(self%lcollision, source%lcollision, lsource_mask=lsource_mask)
      call util_append(self%mu, source%mu, lsource_mask=lsource_mask)
      call util_append(self%rh, source%rh, lsource_mask=lsource_mask)
      call util_append(self%vh, source%vh, lsource_mask=lsource_mask)
      call util_append(self%rb, source%rb, lsource_mask=lsource_mask)
      call util_append(self%vb, source%vb, lsource_mask=lsource_mask)
      call util_append(self%ah, source%ah, lsource_mask=lsource_mask)
      call util_append(self%aobl, source%aobl, lsource_mask=lsource_mask)
      call util_append(self%agr, source%agr, lsource_mask=lsource_mask)
      call util_append(self%ir3h, source%ir3h, lsource_mask=lsource_mask)
      call util_append(self%isperi, source%isperi, lsource_mask=lsource_mask)
      call util_append(self%peri, source%peri, lsource_mask=lsource_mask)
      call util_append(self%atp, source%atp, lsource_mask=lsource_mask)
      ! Orbital elements are computed on demand (xv2el), so either object may lack them. Append them only when the
      ! result covers every body: if the destination lacks them (and is not empty) or the source does, appending would
      ! leave element arrays shorter than nbody, which the next sort/rearrange would overrun. In that case drop the
      ! destination's elements; they are recomputed the next time they are needed.
      if (allocated(source%a) .and. (allocated(self%a) .or. self%nbody == 0)) then
         call util_append(self%a, source%a, lsource_mask=lsource_mask)
         call util_append(self%e, source%e, lsource_mask=lsource_mask)
         call util_append(self%inc, source%inc, lsource_mask=lsource_mask)
         call util_append(self%capom, source%capom, lsource_mask=lsource_mask)
         call util_append(self%omega, source%omega, lsource_mask=lsource_mask)
         call util_append(self%capm, source%capm, lsource_mask=lsource_mask)
      else
         if (allocated(self%a)) deallocate(self%a)
         if (allocated(self%e)) deallocate(self%e)
         if (allocated(self%inc)) deallocate(self%inc)
         if (allocated(self%capom)) deallocate(self%capom)
         if (allocated(self%omega)) deallocate(self%omega)
         if (allocated(self%capm)) deallocate(self%capm)
      end if

      self%nbody = self%nbody + count(lsource_mask(:))

      return
   end subroutine swiftest_util_append_body


   module subroutine swiftest_util_append_pl(self, source, lsource_mask)
      !! author: David A. Minton
      !!
      !! Append components from one Swiftest body object to another.
      !! This method will automatically resize the destination body if it is too small
      implicit none
      ! Arguments
      class(swiftest_pl), intent(inout) :: self
         !! Swiftest massive body object
      class(swiftest_body),  intent(in) :: source
         !! Source object to append
      logical, dimension(:), intent(in) :: lsource_mask
         !! Logical mask indicating which elements to append to

      select type(source)
      class is (swiftest_pl)
         call util_append(self%mass, source%mass, lsource_mask=lsource_mask)
         call util_append(self%Gmass, source%Gmass, lsource_mask=lsource_mask)
         call util_append(self%rhill, source%rhill, lsource_mask=lsource_mask)
         call util_append(self%renc, source%renc, lsource_mask=lsource_mask)
         call util_append(self%radius, source%radius, lsource_mask=lsource_mask)
         call util_append(self%density, source%density, lsource_mask=lsource_mask)
         call util_append(self%albedo, source%albedo, lsource_mask=lsource_mask)
         call util_append(self%emissivity, source%emissivity, lsource_mask=lsource_mask)
         call util_append(self%rot_k, source%rot_k, lsource_mask=lsource_mask)
         call util_append(self%gamma, source%gamma, lsource_mask=lsource_mask)
         call util_append(self%heat_capacity, source%heat_capacity, lsource_mask=lsource_mask)
         call util_append(self%luminosity, source%luminosity, lsource_mask=lsource_mask)
         call util_append(self%Ip, source%Ip, lsource_mask=lsource_mask)
         call util_append(self%rot, source%rot, lsource_mask=lsource_mask)
         call util_append(self%attitude, source%attitude, lsource_mask=lsource_mask)
         call util_append(self%thermal, source%thermal, lsource_mask=lsource_mask)
         call util_append(self%k2, source%k2, lsource_mask=lsource_mask)
         call util_append(self%Q, source%Q, lsource_mask=lsource_mask)
         call util_append(self%tlag, source%tlag, lsource_mask=lsource_mask)
         call util_append(self%kin, source%kin, lsource_mask=lsource_mask)
         call util_append(self%lmtiny, source%lmtiny, lsource_mask=lsource_mask)
         call util_append(self%nplenc, source%nplenc, lsource_mask=lsource_mask)
         call util_append(self%ntpenc, source%ntpenc, lsource_mask=lsource_mask)

         if (allocated(self%k_plpl)) deallocate(self%k_plpl)

         call swiftest_util_append_body(self, source, lsource_mask)
      class default
         write(*,*) "Invalid object passed to the append method. Source must be of class swiftest_pl or its descendents"
         call base_util_exit(FAILURE)
      end select

      return
   end subroutine swiftest_util_append_pl


   module subroutine swiftest_util_append_tp(self, source, lsource_mask)
      !! author: David A. Minton
      !!
      !! Append components from one Swiftest body object to another.
      !! This method will automatically resize the destination body if it is too small
      implicit none
      ! Arguments
      class(swiftest_tp), intent(inout) :: self
         !! Swiftest test particle object
      class(swiftest_body), intent(in) :: source
         !! Source object to append
      logical, dimension(:), intent(in):: lsource_mask
         !! Logical mask indicating which elements to append to

      select type(source)
      class is (swiftest_tp)
         call util_append(self%nplenc, source%nplenc, lsource_mask=lsource_mask)
         call util_append(self%radius, source%radius, lsource_mask=lsource_mask)
         call util_append(self%density, source%density, lsource_mask=lsource_mask)
         call util_append(self%albedo, source%albedo, lsource_mask=lsource_mask)
         call util_append(self%emissivity, source%emissivity, lsource_mask=lsource_mask)
         call util_append(self%rot_k, source%rot_k, lsource_mask=lsource_mask)
         call util_append(self%gamma, source%gamma, lsource_mask=lsource_mask)
         call util_append(self%heat_capacity, source%heat_capacity, lsource_mask=lsource_mask)
         call util_append(self%rot, source%rot, lsource_mask=lsource_mask)
         call util_append(self%thermal, source%thermal, lsource_mask=lsource_mask)
         call util_append(self%tau_a, source%tau_a, lsource_mask=lsource_mask)

         call swiftest_util_append_body(self, source, lsource_mask)
      class default
         write(*,*) "Invalid object passed to the append method. Source must be of class swiftest_tp or its descendents"
         call base_util_exit(FAILURE)
      end select

      return
   end subroutine swiftest_util_append_tp


   module subroutine swiftest_util_coord_h2b_pl(self, cb)
      !! author: David A. Minton
      !!
      !! Convert massive bodies from heliocentric to barycentric coordinates (position and velocity)
      !!
      !! Adapted from David E. Kaufmann's Swifter routine coord_h2b.f90
      !! Adapted from Hal Levison's Swift routine coord_h2b.f
      implicit none
      ! Arguments
      class(swiftest_pl), intent(inout) :: self
         !! Swiftest massive body object
      class(swiftest_cb), intent(inout) :: cb
         !! Swiftest central body object
      ! Internals
      integer(I4B)  :: i
      real(DP)      :: Gmtot
      real(DP), dimension(NDIM) :: xtmp, vtmp

      if (self%nbody == 0) then
         cb%rb(:) = 0.0_DP
         cb%vb(:) = 0.0_DP
         return
      end if
      associate(pl => self, npl => self%nbody)
         Gmtot = cb%Gmass
         xtmp(:) = 0.0_DP
         vtmp(:) = 0.0_DP
         do i = 1, npl
            if (pl%status(i) == INACTIVE) cycle
            Gmtot = Gmtot + pl%Gmass(i)
            xtmp(:) = xtmp(:) + pl%Gmass(i) * pl%rh(:, i)
            vtmp(:) = vtmp(:) + pl%Gmass(i) * pl%vh(:, i)
         end do
         cb%rb(:) = -xtmp(:) / Gmtot
         cb%vb(:) = -vtmp(:) / Gmtot
         do i = 1, npl
            if (pl%status(i) == INACTIVE) cycle
            pl%rb(:, i) = pl%rh(:, i) + cb%rb(:)
            pl%vb(:, i) = pl%vh(:, i) + cb%vb(:)
         end do
      end associate

      return
   end subroutine swiftest_util_coord_h2b_pl


   module subroutine swiftest_util_coord_h2b_tp(self, cb)
      !! author: David A. Minton
      !!
      !! Convert test particles from heliocentric to barycentric coordinates (position and velocity)
      !!
      !! Adapted from David E. Kaufmann's Swifter routine coord_h2b_tp.f90
      !! Adapted from Hal Levison's Swift routine coord_h2b_tp.f
      implicit none
      ! Arguments
      class(swiftest_tp), intent(inout) :: self !! Swiftest test particle object
      class(swiftest_cb), intent(in) :: cb   !! Swiftest central body object
      ! Internals
      integer(I4B) :: i, ntp

      if (self%nbody == 0) return
      associate(tp => self)
         ntp = self%nbody
#ifdef DOCONLOC
         do concurrent (i = 1:ntp) shared(cb, tp)
#else
         do concurrent (i = 1:ntp)
#endif
            if (tp%status(i) /= INACTIVE) then
               tp%rb(:, i) = tp%rh(:, i) + cb%rb(:)
               tp%vb(:, i) = tp%vh(:, i) + cb%vb(:)
            end if
         end do
      end associate

      return
   end subroutine swiftest_util_coord_h2b_tp


   module subroutine swiftest_util_coord_b2h_pl(self, cb)
      !! author: David A. Minton
      !!
      !! Convert massive bodies from barycentric to heliocentric coordinates (position and velocity)
      !!
      !! Adapted from David E. Kaufmann's Swifter routine coord_b2h.f90
      !! Adapted from Hal Levison's Swift routine coord_b2h.f
      implicit none
      ! Arguments
      class(swiftest_pl),  intent(inout) :: self
         !! Swiftest massive body object
      class(swiftest_cb),  intent(inout) :: cb
         !! Swiftest central body object
      ! Internals
      integer(I4B)          :: i, npl

      if (self%nbody == 0) return

      associate(pl => self)
         npl = self%nbody
#ifdef DOCONLOC
         do concurrent (i = 1:npl) shared(cb, pl)
#else
         do concurrent (i = 1:npl)
#endif
            if (pl%status(i) /= INACTIVE) then
               pl%rh(:, i) = pl%rb(:, i) - cb%rb(:)
               pl%vh(:, i) = pl%vb(:, i) - cb%vb(:)
            end if
         end do
      end associate

      return
   end subroutine swiftest_util_coord_b2h_pl


   module subroutine swiftest_util_coord_b2h_tp(self, cb)
      !! author: David A. Minton
      !!
      !! Convert test particles from barycentric to heliocentric coordinates (position and velocity)
      !!
      !! Adapted from David E. Kaufmann's Swifter routine coord_b2h_tp.f90
      !! Adapted from Hal Levison's Swift routine coord_b2h_tp.f
      implicit none
      ! Arguments
      class(swiftest_tp),  intent(inout) :: self
         !! Swiftest massive body object
      class(swiftest_cb),  intent(in)    :: cb
         !! Swiftest central body object
      ! Internals
      integer(I4B) :: i, ntp

      if (self%nbody == 0) return

      associate(tp => self)
         ntp = self%nbody
#ifdef DOCONLOC
         do concurrent(i = 1:ntp) shared(cb, tp)
#else
         do concurrent(i = 1:ntp)
#endif
            if (tp%status(i) /= INACTIVE) then
               tp%rh(:, i) = tp%rb(:, i) - cb%rb(:)
               tp%vh(:, i) = tp%vb(:, i) - cb%vb(:)
            end if
         end do
      end associate

      return
   end subroutine swiftest_util_coord_b2h_tp


   module subroutine swiftest_util_coord_vb2vh_pl(self, cb)
      !! author: David A. Minton
      !!
      !! Convert massive bodies from barycentric to heliocentric coordinates (velocity only)
      !!
      !! Adapted from David E. Kaufmann's Swifter routine coord_vb2vh.f90
      !! Adapted from Hal Levison's Swift routine coord_vb2vh.f
      implicit none
      ! Arguments
      class(swiftest_pl), intent(inout) :: self
         !! Swiftest massive body object
      class(swiftest_cb), intent(inout) :: cb
         !! Swiftest central body object
      ! Internals
      integer(I4B)              :: i, npl

      if (self%nbody == 0) then
         cb%vb(:) = 0.0_DP
         return
      end if

      associate(pl => self)
         npl = self%nbody
         cb%vb(:) = 0.0_DP
         do i = npl, 1, -1
            if (pl%status(i) /= INACTIVE) cb%vb(:) = cb%vb(:) - pl%Gmass(i) * pl%vb(:, i) / cb%Gmass
         end do
#ifdef DOCONLOC
         do concurrent(i = 1:npl) shared(cb, pl)
#else
         do concurrent(i = 1:npl)
#endif
            pl%vh(:, i) = pl%vb(:, i) - cb%vb(:)
         end do
      end associate

      return
   end subroutine swiftest_util_coord_vb2vh_pl


   module subroutine swiftest_util_coord_vb2vh_tp(self, vbcb)
      !! author: David A. Minton
      !!
      !! Convert test particles from barycentric to heliocentric coordinates (velocity only)
      !!
      !! Adapted from David E. Kaufmann's Swifter routine coord_vb2vh_tp.f90
      !! Adapted from Hal Levison's Swift routine coord_vb2h_tp.f
      implicit none
      ! Arguments
      class(swiftest_tp),     intent(inout) :: self
         !! Swiftest test particle object
      real(DP), dimension(:), intent(in)    :: vbcb
         !! Barycentric velocity of the central body
      ! Internals
      integer(I4B) :: i
      real(DP)     :: vx0, vy0, vz0

      if (self%nbody == 0) return

      associate(tp => self, ntp => self%nbody)
         vx0 = vbcb(1); vy0 = vbcb(2); vz0 = vbcb(3)
         do i = 1, ntp
            if (tp%lmask(i)) then
               tp%vh(1, i) = tp%vb(1, i) - vx0
               tp%vh(2, i) = tp%vb(2, i) - vy0
               tp%vh(3, i) = tp%vb(3, i) - vz0
            end if
         end do
      end associate

      return
   end subroutine swiftest_util_coord_vb2vh_tp


   module subroutine swiftest_util_coord_vh2vb_pl(self, cb)
      !! author: David A. Minton
      !!
      !! Convert massive bodies from heliocentric to barycentric coordinates (velocity only)
      !!
      !! Adapted from David E. Kaufmann's Swifter routine coord_vh2vb.f90
      !! Adapted from Hal Levison's Swift routine coord_vh2b.f
      implicit none
      ! Arguments
      class(swiftest_pl), intent(inout) :: self
         !! Swiftest massive body object
      class(swiftest_cb), intent(inout) :: cb
         !! Swiftest central body object
      ! Internals
      integer(I4B)  :: i, npl
      real(DP)      :: Gmtot

      if (self%nbody == 0) then
         cb%vb(:) = 0.0_DP
         return
      end if

      associate(pl => self)
         npl = self%nbody
         Gmtot = cb%Gmass + sum(pl%Gmass(1:npl))
         cb%vb(:) = 0.0_DP
         do i = 1, npl
            cb%vb(:) = cb%vb(:) - pl%Gmass(i) * pl%vh(:, i)
         end do
         cb%vb(:) = cb%vb(:) / Gmtot
#ifdef DOCONLOC
         do concurrent(i = 1:npl) shared(cb, pl)
#else
         do concurrent(i = 1:npl)
#endif
            pl%vb(:, i) = pl%vh(:, i) + cb%vb(:)
         end do
      end associate

      return
   end subroutine swiftest_util_coord_vh2vb_pl


   module subroutine swiftest_util_coord_vh2vb_tp(self, vbcb)
      !! author: David A. Minton
      !!
      !! Convert test particles from heliocentric to barycentric coordinates (velocity only)
      !!
      !! Adapted from David E. Kaufmann's Swifter routine coord_vh2vb_tp.f90
      !! Adapted from Hal Levison's Swift routine coord_vh2b_tp.f
      implicit none
      ! Arguments
      class(swiftest_tp),     intent(inout) :: self
         !! Swiftest test particle object
      real(DP), dimension(:), intent(in)    :: vbcb
         !! Barycentric velocity of the central body
      ! Internals
      integer(I4B) :: i
      real(DP)     :: vx0, vy0, vz0

      if (self%nbody == 0) return

      associate(tp => self, ntp => self%nbody)
         vx0 = vbcb(1); vy0 = vbcb(2); vz0 = vbcb(3)
         do i = 1, ntp
            if (tp%lmask(i)) then
               tp%vb(1, i) = tp%vh(1, i) + vx0
               tp%vb(2, i) = tp%vh(2, i) + vy0
               tp%vb(3, i) = tp%vh(3, i) + vz0
            end if
         end do
      end associate

      return
   end subroutine swiftest_util_coord_vh2vb_tp


   module subroutine swiftest_util_coord_rh2rb_pl(self, cb)
      !! author: David A. Minton
      !!
      !! Convert position vectors of massive bodies from heliocentric to barycentric coordinates (position only)
      !!
      !! Adapted from David E. Kaufmann's Swifter routine coord_h2b.f90
      !! Adapted from Hal Levison's Swift routine coord_h2b.f
      implicit none
      ! Arguments
      class(swiftest_pl), intent(inout) :: self
         !! Swiftest massive body object
      class(swiftest_cb), intent(inout) :: cb
         !! Swiftest central body object
      ! Internals
      integer(I4B)  :: i
      real(DP)      :: Gmtot
      real(DP), dimension(NDIM) :: xtmp

      if (self%nbody == 0) then
         cb%rb(:) = 0.0_DP
         return
      end if
      associate(pl => self, npl => self%nbody)
         Gmtot = cb%Gmass
         xtmp(:) = 0.0_DP
         do i = 1, npl
            if (pl%status(i) == INACTIVE) cycle
            Gmtot = Gmtot + pl%Gmass(i)
            xtmp(:) = xtmp(:) + pl%Gmass(i) * pl%rh(:, i)
         end do
         cb%rb(:) = -xtmp(:) / Gmtot
         do i = 1, npl
            if (pl%status(i) == INACTIVE) cycle
            pl%rb(:, i) = pl%rh(:, i) + cb%rb(:)
         end do
      end associate

      return
   end subroutine swiftest_util_coord_rh2rb_pl


   module subroutine swiftest_util_coord_rh2rb_tp(self, cb)
      !! author: David A. Minton
      !!
      !! Convert test particles from heliocentric to barycentric coordinates (position only)
      !!
      !! Adapted from David E. Kaufmann's Swifter routine coord_h2b_tp.f90
      !! Adapted from Hal Levison's Swift routine coord_h2b_tp.f
      implicit none
      ! Arguments
      class(swiftest_tp), intent(inout) :: self
         !! Swiftest test particle object
      class(swiftest_cb), intent(in) :: cb
         !! Swiftest central body object
      ! Internals
      integer(I4B) :: i, ntp

      if (self%nbody == 0) return
      associate(tp => self)
         ntp = self%nbody
#ifdef DOCONLOC
         do concurrent (i = 1:ntp) shared(cb, tp)
#else
         do concurrent (i = 1:ntp)
#endif
            if (tp%status(i) /= INACTIVE) then
               tp%rb(:, i) = tp%rh(:, i) + cb%rb(:)
            end if
         end do
      end associate

      return
   end subroutine swiftest_util_coord_rh2rb_tp


   module subroutine swiftest_util_copy_particle_info(self, source)
      !! author: David A. Minton
      !!
      !! Copies one set of information object components into another, component-by-component
      implicit none
      class(swiftest_particle_info),  intent(inout) :: self !! Particle information object to copy into
      class(swiftest_particle_info),  intent(in)    :: source !! Particle information object to copy from

      call self%set_value(&
         name = source%name, &
         particle_type = source%particle_type, &
         status = source%status, &
         origin_type = source%origin_type, &
         origin_time = source%origin_time, &
         collision_id = source%collision_id, &
         origin_rh = source%origin_rh(:), &
         origin_vh = source%origin_vh(:), &
         discard_time = source%discard_time, &
         discard_rh = source%discard_rh(:), &
         discard_vh = source%discard_vh(:), &
         discard_body_id = source%discard_body_id, &
         parent_id = source%parent_id, &
         discard_collision_id = source%discard_collision_id &
      )

      return
   end subroutine swiftest_util_copy_particle_info


   module subroutine swiftest_util_copy_particle_info_arr(source, dest, idx)
      !! author: David A. Minton
      !!
      !! Copies contents from an array of one particle information objects to another.
      implicit none
      class(swiftest_particle_info), dimension(:), intent(in)             :: source
         !! Source object to copy into
      class(swiftest_particle_info), dimension(:), intent(inout)          :: dest
         !! Swiftest body object with particle metadata information object
      integer(I4B),                  dimension(:), intent(in),   optional :: idx
         !! Optional array of indices to draw the source object
      ! Internals
      integer(I4B) :: i, j, n, nsource, ndest

      if (size(source) == 0) return

      if (present(idx)) then
         n = size(idx)
      else
         n = size(source)
      end if

      nsource = size(source)
      ndest = size(dest)

      if ((n == 0) .or. (n > ndest) .or. (n > nsource)) then
         write(*,*) 'Particle info copy operation failed. n, nsource, ndest: ', n, nsource, ndest
         return
      end if

      do i = 1, n
         if (present(idx)) then
            j = idx(i)
         else
            j = i
         end if
         call dest(i)%copy(source(j))
      end do

      return
   end subroutine swiftest_util_copy_particle_info_arr


   module subroutine swiftest_util_dealloc_body(self)
      !! author: David A. Minton
      !!
      !! Finalize the Swiftest body object - deallocates all allocatables
      implicit none
      ! Argument
      class(swiftest_body),  intent(inout) :: self
         !! Swiftest body object

      self%lfirst = .true.
      self%nbody = 0
      if (allocated(self%id)) deallocate(self%id)
      if (allocated(self%info)) deallocate(self%info)
      if (allocated(self%status)) deallocate(self%status)
      if (allocated(self%lmask)) deallocate(self%lmask)
      if (allocated(self%ldiscard)) deallocate(self%ldiscard)
      if (allocated(self%lcollision)) deallocate(self%lcollision)
      if (allocated(self%lencounter)) deallocate(self%lencounter)
      if (allocated(self%mu)) deallocate(self%mu)
      if (allocated(self%rh)) deallocate(self%rh)
      if (allocated(self%vh)) deallocate(self%vh)
      if (allocated(self%rb)) deallocate(self%rb)
      if (allocated(self%vb)) deallocate(self%vb)
      if (allocated(self%ah)) deallocate(self%ah)
      if (allocated(self%aobl)) deallocate(self%aobl)
      if (allocated(self%agr)) deallocate(self%agr)
      if (allocated(self%ir3h)) deallocate(self%ir3h)
      if (allocated(self%isperi)) deallocate(self%isperi)
      if (allocated(self%peri)) deallocate(self%peri)
      if (allocated(self%atp)) deallocate(self%atp)
      if (allocated(self%a)) deallocate(self%a)
      if (allocated(self%e)) deallocate(self%e)
      if (allocated(self%inc)) deallocate(self%inc)
      if (allocated(self%capom)) deallocate(self%capom)
      if (allocated(self%omega)) deallocate(self%omega)
      if (allocated(self%capm)) deallocate(self%capm)

      return
   end subroutine swiftest_util_dealloc_body


   module subroutine swiftest_util_dealloc_cb(self)
      !! author: David A. Minton
      !!
      !! Finalize the Swiftest central body object - deallocates all allocatables
      implicit none
      ! Arguments
      class(swiftest_cb), intent(inout) :: self !! Swiftest central body object

      if (allocated(self%info)) deallocate(self%info)

      self%id       = 0
      self%mass     = 0.0_DP
      self%Gmass    = 0.0_DP
      self%radius   = 0.0_DP
      self%density  = 1.0_DP
      self%j2rp2    = 0.0_DP
      self%j4rp4    = 0.0_DP
      self%aobl     = 0.0_DP
      self%aoblbeg  = 0.0_DP
      self%aoblend  = 0.0_DP
      self%rotkbeg  = 0.0_DP
      self%rotkend  = 0.0_DP
      self%tkbeg    = 0.0_DP
      self%tkend    = 0.0_DP
      self%lkbeg    = .false.
      self%lkend    = .false.
      self%rb       = 0.0_DP
      self%vb       = 0.0_DP
      self%agr      = 0.0_DP
      self%Ip       = 0.0_DP
      self%rot      = 0.0_DP
      self%attitude = 0.0_DP
      self%attitude_t = 0.0_DP
      self%k2       = 0.0_DP
      self%Q        = 0.0_DP
      self%tlag     = 0.0_DP
      self%L0       = 0.0_DP
      self%dL       = 0.0_DP
      self%dLmag    = 0.0_DP
      self%GM0      = 0.0_DP
      self%dGM      = 0.0_DP
      self%R0       = 0.0_DP
      self%dR       = 0.0_DP

      return
   end subroutine swiftest_util_dealloc_cb


   module subroutine swiftest_util_dealloc_kin(self)
      !! author: David A. Minton
      !!
      !! Deallocates all allocatabale arrays
      implicit none
      ! Arguments
      class(swiftest_kinship),  intent(inout) :: self !! Swiftest kinship object

      if (allocated(self%child)) deallocate(self%child)

      return
   end subroutine swiftest_util_dealloc_kin


   module subroutine swiftest_util_dealloc_pl(self)
      !! author: David A. Minton
      !!
      !! Finalize the Swiftest massive body object - deallocates all allocatables
      implicit none
      ! Argument
      class(swiftest_pl),  intent(inout) :: self !! Swiftest massive body object
      ! Internals
      integer(I4B) :: i

      if (allocated(self%mass)) deallocate(self%mass)
      if (allocated(self%Gmass)) deallocate(self%Gmass)
      if (allocated(self%rhill)) deallocate(self%rhill)
      if (allocated(self%renc)) deallocate(self%renc)
      if (allocated(self%radius)) deallocate(self%radius)
      if (allocated(self%density)) deallocate(self%density)
      if (allocated(self%albedo)) deallocate(self%albedo)
      if (allocated(self%emissivity)) deallocate(self%emissivity)
      if (allocated(self%rot_k)) deallocate(self%rot_k)
      if (allocated(self%gamma)) deallocate(self%gamma)
      if (allocated(self%heat_capacity)) deallocate(self%heat_capacity)
      if (allocated(self%luminosity)) deallocate(self%luminosity)
      if (allocated(self%rbeg)) deallocate(self%rbeg)
      if (allocated(self%rend)) deallocate(self%rend)
      if (allocated(self%vbeg)) deallocate(self%vbeg)
      if (allocated(self%Ip)) deallocate(self%Ip)
      if (allocated(self%rot)) deallocate(self%rot)
      if (allocated(self%attitude)) deallocate(self%attitude)
      if (allocated(self%thermal)) deallocate(self%thermal)
      if (allocated(self%k2)) deallocate(self%k2)
      if (allocated(self%Q)) deallocate(self%Q)
      if (allocated(self%tlag)) deallocate(self%tlag)
      if (allocated(self%k_plpl)) deallocate(self%k_plpl)
      if (allocated(self%lmtiny)) deallocate(self%lmtiny)
      if (allocated(self%nplenc)) deallocate(self%nplenc)
      if (allocated(self%ntpenc)) deallocate(self%ntpenc)


      if (allocated(self%kin)) then
         do i = 1, self%nbody
            call self%kin(i)%dealloc()
         end do
         deallocate(self%kin)
      end if

      call swiftest_util_dealloc_body(self)

      return
   end subroutine swiftest_util_dealloc_pl


   module subroutine swiftest_util_dealloc_storage(self)
      !! author: David A. Minton
      !!
      !! Resets a storage object by deallocating all items and resetting the frame counter to 0
      use base, only : base_util_dealloc_storage
      implicit none
      ! Arguments
      class(swiftest_storage), intent(inout) :: self !! Swiftest storage object

      self%arrow_frame_count = 0_I8B
      self%arrow_pl_offset = 0_I8B
      self%arrow_tp_offset = 0_I8B
      self%larrow_restart_prepared = .false.
      self%larrow_frames_energy = .false.
      self%larrow_density = .true.
      self%larrow_cb_dLmag = .true.
      self%larrow_energy_split = .true.
      self%larrow_pe_ext = .true.
      call base_util_dealloc_storage(self)

      return
   end subroutine swiftest_util_dealloc_storage


   module subroutine swiftest_util_dealloc_system(self)
      !! author: David A. Minton
      !!
      !! Deallocates all allocatables and resets all values to defaults. Acts as a base for a finalizer
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: self !! Swiftest nbody system object
      ! Internals
      integer(I4B) :: i

      if (allocated(self%cb)) deallocate(self%cb)
      if (allocated(self%pl)) deallocate(self%pl)
      if (allocated(self%tp)) deallocate(self%tp)
      if (allocated(self%tp_discards)) deallocate(self%tp_discards)
      if (allocated(self%pl_discards)) deallocate(self%pl_discards)
      if (allocated(self%pl_adds)) deallocate(self%pl_adds)
      if (allocated(self%tp_adds)) deallocate(self%tp_adds)
      if (allocated(self%pltp_encounter)) deallocate(self%pltp_encounter)
      if (allocated(self%plpl_encounter)) deallocate(self%plpl_encounter)
      if (allocated(self%plpl_collision)) deallocate(self%plpl_collision)
      if (allocated(self%pltp_collision)) deallocate(self%pltp_collision)
      if (allocated(self%collider)) deallocate(self%collider)
      if (allocated(self%encounter_history)) deallocate(self%encounter_history)
      if (allocated(self%collision_history)) deallocate(self%collision_history)
      if (allocated(self%addons)) then
         do i = 1, size(self%addons)
            if (allocated(self%addons(i)%item)) call self%addons(i)%item%dealloc()
         end do
         deallocate(self%addons)
      end if
      call self%body_registry%dealloc()

      self%t = -1.0_DP
      self%GMtot = 0.0_DP
      self%ke_orbit = 0.0_DP
      self%ke_rot = 0.0_DP
      self%pe = 0.0_DP
      self%pe_ext = 0.0_DP
      self%dE_modeled = 0.0_DP
      self%dE_numerical = 0.0_DP
      self%be = 0.0_DP
      self%te = 0.0_DP
      self%oblpot = 0.0_DP
      self%L_orbit = 0.0_DP
      self%L_rot = 0.0_DP
      self%L_total = 0.0_DP
      self%ke_orbit_orig = 0.0_DP
      self%ke_rot_orig = 0.0_DP
      self%pe_orig = 0.0_DP
      self%be_orig = 0.0_DP
      self%E_orbit_orig = 0.0_DP
      self%GMtot_orig = 0.0_DP
      self%GMbodies = 0.0_DP
      self%GMbodies_orig = 0.0_DP
      self%L_total_orig = 0.0_DP
      self%L_orbit_orig = 0.0_DP
      self%L_rot_orig = 0.0_DP
      self%L_escape = 0.0_DP
      self%GMescape = 0.0_DP
      self%E_collisions = 0.0_DP
      self%E_untracked = 0.0_DP
      if (allocated(self%ledger)) deallocate(self%ledger)
      if (allocated(self%ledger_accel)) deallocate(self%ledger_accel)
      if (allocated(self%ah_saved)) deallocate(self%ah_saved)
      if (allocated(self%yorp_table_of_id)) deallocate(self%yorp_table_of_id)
      self%ledger_id_yarkovsky = 0
      self%ledger_id_user_force = 0
      self%ledger_id_yorp = 0
      self%ledger_id_tides = 0
      self%ledger_id_spin_precession = 0

      self%ke_orbit_error    = 0.0_DP
      self%ke_rot_error     = 0.0_DP
      self%pe_error          = 0.0_DP
      self%be_error          = 0.0_DP
      self%E_orbit_error     = 0.0_DP
      self%Ecoll_error       = 0.0_DP
      self%E_untracked_error = 0.0_DP
      self%te_error          = 0.0_DP
      self%E_model_error     = 0.0_DP
      self%L_orbit_error     = 0.0_DP
      self%L_rot_error      = 0.0_DP
      self%L_escape_error    = 0.0_DP
      self%L_total_error     = 0.0_DP
      self%Mtot_error        = 0.0_DP
      self%Mescape_error     = 0.0_DP

      return
   end subroutine swiftest_util_dealloc_system


   module subroutine swiftest_util_dealloc_tp(self)
      !! author: David A. Minton
      !!
      !! Finalize the Swiftest test particle object - deallocates all allocatables
      implicit none
      ! Argument
      class(swiftest_tp),  intent(inout) :: self !! Swiftest test particle object

      if (allocated(self%k_pltp)) deallocate(self%k_pltp)
      if (allocated(self%nplenc)) deallocate(self%nplenc)
      if (allocated(self%radius)) deallocate(self%radius)
      if (allocated(self%density)) deallocate(self%density)
      if (allocated(self%albedo)) deallocate(self%albedo)
      if (allocated(self%emissivity)) deallocate(self%emissivity)
      if (allocated(self%rot_k)) deallocate(self%rot_k)
      if (allocated(self%gamma)) deallocate(self%gamma)
      if (allocated(self%heat_capacity)) deallocate(self%heat_capacity)
      if (allocated(self%rot)) deallocate(self%rot)
      if (allocated(self%thermal)) deallocate(self%thermal)
      if (allocated(self%tau_a)) deallocate(self%tau_a)

      call swiftest_util_dealloc_body(self)

      return
   end subroutine swiftest_util_dealloc_tp


   module subroutine swiftest_util_fill_arr_info(keeps, inserts, lfill_list)
      !! author: David A. Minton
      !!
      !! Performs a fill operation on a single array of particle origin information types
      !! This is the inverse of a spill operation
      implicit none
      ! Arguments
      type(swiftest_particle_info), dimension(:), allocatable, intent(inout) :: keeps      !! Array of values to keep
      type(swiftest_particle_info), dimension(:), allocatable, intent(in)    :: inserts    !! Array of values to insert into keep
      logical,                      dimension(:),              intent(in)    :: lfill_list !! Logical array of bodies to merge into
                                                                                           !! the keeps
      ! Internals
      integer(I4B), dimension(:), allocatable  :: insert_idx
      integer(I4B) :: i, nkeep, ninsert

      if (.not.allocated(keeps) .or. .not.allocated(inserts)) return

      nkeep = size(keeps)
      ninsert = count(lfill_list)

      allocate(insert_idx(ninsert))

      insert_idx(:) = pack([(i, i = 1, nkeep)], lfill_list)
      call swiftest_util_copy_particle_info_arr(inserts, keeps, insert_idx)

      return
   end subroutine swiftest_util_fill_arr_info


   module subroutine swiftest_util_fill_arr_kin(keeps, inserts, lfill_list)
      !! author: David A. Minton
      !!
      !! Performs a fill operation on a single array of particle kinship types
      !! This is the inverse of a spill operation
      implicit none
      ! Arguments
      type(swiftest_kinship), dimension(:), allocatable, intent(inout) :: keeps      !! Array of values to keep
      type(swiftest_kinship), dimension(:), allocatable, intent(in)    :: inserts    !! Array of values to insert into keep
      logical,             dimension(:),              intent(in)    :: lfill_list !! Logical array of bodies to merge into the keeps

      if (.not.allocated(keeps) .or. .not.allocated(inserts)) return

      keeps(:) = unpack(keeps(:),   .not.lfill_list(:), keeps(:))
      keeps(:) = unpack(inserts(:),      lfill_list(:), keeps(:))

      return
   end subroutine swiftest_util_fill_arr_kin


   module subroutine swiftest_util_fill_body(self, inserts, lfill_list)
      !! author: David A. Minton
      !!
      !! Insert new Swiftest generic particle structure into an old one.
      !! This is the inverse of a spill operation.
      implicit none
      ! Arguments
      class(swiftest_body),  intent(inout) :: self       !! Swiftest generic body object
      class(swiftest_body),  intent(in)    :: inserts    !! Inserted object
      logical, dimension(:), intent(in)    :: lfill_list !! Logical array of bodies to merge into the keeps

      ! For each component, pack the discarded bodies into the discard object and do the inverse with the keeps
      !! Fill all the common components
      associate(keeps => self)
         call util_fill(keeps%id,         inserts%id,         lfill_list)
         call util_fill(keeps%info,       inserts%info,       lfill_list)
         call util_fill(keeps%lmask,      inserts%lmask,      lfill_list)
         call util_fill(keeps%status,     inserts%status,     lfill_list)
         call util_fill(keeps%ldiscard,   inserts%ldiscard,   lfill_list)
         call util_fill(keeps%lcollision, inserts%lcollision, lfill_list)
         call util_fill(keeps%lencounter, inserts%lencounter, lfill_list)
         call util_fill(keeps%mu,         inserts%mu,         lfill_list)
         call util_fill(keeps%rh,         inserts%rh,         lfill_list)
         call util_fill(keeps%vh,         inserts%vh,         lfill_list)
         call util_fill(keeps%rb,         inserts%rb,         lfill_list)
         call util_fill(keeps%vb,         inserts%vb,         lfill_list)
         call util_fill(keeps%ah,         inserts%ah,         lfill_list)
         call util_fill(keeps%aobl,       inserts%aobl,       lfill_list)
         call util_fill(keeps%agr,        inserts%agr,        lfill_list)
         call util_fill(keeps%ir3h,       inserts%ir3h,       lfill_list)
         call util_fill(keeps%isperi,     inserts%isperi,     lfill_list)
         call util_fill(keeps%peri,       inserts%peri,       lfill_list)
         call util_fill(keeps%atp,        inserts%atp,        lfill_list)
         call util_fill(keeps%a,          inserts%a,          lfill_list)
         call util_fill(keeps%e,          inserts%e,          lfill_list)
         call util_fill(keeps%inc,        inserts%inc,        lfill_list)
         call util_fill(keeps%capom,      inserts%capom,      lfill_list)
         call util_fill(keeps%omega,      inserts%omega,      lfill_list)
         call util_fill(keeps%capm,       inserts%capm,       lfill_list)

         ! This is the base class, so will be the last to be called in the cascade.
         keeps%nbody = size(keeps%id(:))
      end associate

      return
   end subroutine swiftest_util_fill_body


   module subroutine swiftest_util_fill_pl(self, inserts, lfill_list)
      !! author: David A. Minton
      !!
      !! Insert new Swiftest massive body structure into an old one.
      !! This is the inverse of a spill operation.
      implicit none
      ! Arguments
      class(swiftest_pl),    intent(inout) :: self       !! Swiftest massive body object
      class(swiftest_body),  intent(in)    :: inserts    !! Swiftest body object to be inserted
      logical, dimension(:), intent(in)    :: lfill_list !! Logical array of bodies to merge into the keeps

      associate(keeps => self)

      select type (inserts) ! The standard requires us to select the type of both arguments in order to access all the components
         class is (swiftest_pl)
            !! Fill components specific to the massive body class
            call util_fill(keeps%mass,    inserts%mass,    lfill_list)
            call util_fill(keeps%Gmass,   inserts%Gmass,   lfill_list)
            call util_fill(keeps%rhill,   inserts%rhill,   lfill_list)
            call util_fill(keeps%renc,    inserts%renc,    lfill_list)
            call util_fill(keeps%radius,  inserts%radius,  lfill_list)
            call util_fill(keeps%density, inserts%density, lfill_list)
            call util_fill(keeps%albedo,     inserts%albedo,     lfill_list)
            call util_fill(keeps%emissivity, inserts%emissivity, lfill_list)
            call util_fill(keeps%rot_k,      inserts%rot_k,      lfill_list)
            call util_fill(keeps%gamma,      inserts%gamma,      lfill_list)
            call util_fill(keeps%heat_capacity,      inserts%heat_capacity,      lfill_list)
            call util_fill(keeps%luminosity, inserts%luminosity, lfill_list)
            call util_fill(keeps%Ip,      inserts%Ip,      lfill_list)
            call util_fill(keeps%rot,     inserts%rot,     lfill_list)
            call util_fill(keeps%attitude,       inserts%attitude,       lfill_list)
            call util_fill(keeps%thermal, inserts%thermal, lfill_list)
            call util_fill(keeps%k2,      inserts%k2,      lfill_list)
            call util_fill(keeps%Q,       inserts%Q,       lfill_list)
            call util_fill(keeps%tlag,    inserts%tlag,    lfill_list)
            call util_fill(keeps%kin,     inserts%kin,     lfill_list)
            call util_fill(keeps%nplenc,  inserts%nplenc,  lfill_list)
            call util_fill(keeps%ntpenc,  inserts%ntpenc,  lfill_list)

            if (allocated(keeps%k_plpl)) deallocate(keeps%k_plpl)

            call swiftest_util_fill_body(keeps, inserts, lfill_list)
         class default
            write(*,*) 'Error! fill method called for incompatible return type on swiftest_pl'
         end select
      end associate

      return
   end subroutine swiftest_util_fill_pl


   module subroutine swiftest_util_fill_tp(self, inserts, lfill_list)
      !! author: David A. Minton
      !!
      !! Insert new Swiftest test particle structure into an old one.
      !! This is the inverse of a fill operation.
      implicit none
      ! Arguments
      class(swiftest_tp),    intent(inout) :: self       !! Swiftest test particle object
      class(swiftest_body),  intent(in)    :: inserts    !! Swiftest body object to be inserted
      logical, dimension(:), intent(in)    :: lfill_list !! Logical array of bodies to merge into the keeps

      associate(keeps => self)
         select type(inserts)
         class is (swiftest_tp)
            !! Spill components specific to the test particle class
            call util_fill(keeps%nplenc,  inserts%nplenc,  lfill_list)
            call util_fill(keeps%radius, inserts%radius, lfill_list)
            call util_fill(keeps%density, inserts%density, lfill_list)
            call util_fill(keeps%albedo, inserts%albedo, lfill_list)
            call util_fill(keeps%emissivity, inserts%emissivity, lfill_list)
            call util_fill(keeps%rot_k, inserts%rot_k, lfill_list)
            call util_fill(keeps%gamma, inserts%gamma, lfill_list)
            call util_fill(keeps%heat_capacity, inserts%heat_capacity, lfill_list)
            call util_fill(keeps%rot, inserts%rot, lfill_list)
            call util_fill(keeps%thermal, inserts%thermal, lfill_list)
            call util_fill(keeps%tau_a, inserts%tau_a, lfill_list)

            call swiftest_util_fill_body(keeps, inserts, lfill_list)
         class default
            write(*,*) 'Error! fill method called for incompatible return type on swiftest_tp'
         end select
      end associate

      return
   end subroutine swiftest_util_fill_tp


   pure module subroutine swiftest_util_flatten_eucl_ij_to_k(n, i, j, k)
      !! author: Jacob R. Elliott and David A. Minton
      !!
      !! Turns i,j indices into k index for use in the Euclidean distance matrix for pl-pl interactions.
      !!
      !! Reference:
      !!
      !!    Mélodie Angeletti, Jean-Marie Bonny, Jonas Koko. Parallel Euclidean distance matrix computation on big datasets *.
      !!       2019. hal-0204751
      implicit none
      ! Arguments
      integer(I4B), value, intent(in)  :: n !! Number of bodies
      integer(I4B), value, intent(in)  :: i !! Index of the ith body
      integer(I4B), value, intent(in)  :: j !! Index of the jth body
      integer(I8B),        intent(out) :: k !! Index of the flattened matrix
      ! Internals
      integer(I8B) :: i8, j8, n8

      i8 = int(i, kind=I8B)
      j8 = int(j, kind=I8B)
      n8 = int(n, kind=I8B)
      k = (i8 - 1_I8B) * n8 - i8 * (i8 - 1_I8B) / 2_I8B + (j8 - i8)

      return
   end subroutine swiftest_util_flatten_eucl_ij_to_k


   pure module subroutine swiftest_util_flatten_eucl_k_to_ij(n, k, i, j)
      !! author: Jacob R. Elliott and David A. Minton
      !!
      !! Turns k index into i,j indices for use in the Euclidean distance matrix for pl-pl interactions.
      !!
      !! Reference:
      !!
      !!    Mélodie Angeletti, Jean-Marie Bonny, Jonas Koko. Parallel Euclidean distance matrix computation on big datasets *.
      !!       2019. hal-0204751
      implicit none
      ! Arguments
      integer(I4B), intent(in)  :: n !! Number of bodies
      integer(I8B), intent(in)  :: k !! Index of the flattened matrix
      integer(I4B), intent(out) :: i !! Index of the ith body
      integer(I4B), intent(out) :: j !! Index of the jth body
      ! Internals
      integer(I8B) :: kp, p, i8, j8, n8

      n8 = int(n, kind=I8B)

      kp = n8 * (n8 - 1_I8B) / 2_I8B - k
      p = floor((sqrt(1._DP + 8_I8B * kp) - 1_I8B) / 2_I8B)
      i8 = n8 - 1_I8B - p
      j8 = k - (n8 - 1_I8B) * (n8 - 2_I8B) / 2_I8B + p * (p + 1_I8B) / 2_I8B + 1_I8B

      i = int(i8, kind=I4B)
      j = int(j8, kind=I4B)

      return
   end subroutine swiftest_util_flatten_eucl_k_to_ij


   module subroutine swiftest_util_flatten_eucl_plpl(self, param)
      !! author: Jacob R. Elliott and David A. Minton
      !!
      !! Turns i,j indices into k index for use in the Euclidean distance matrix for pl-pl interactions for a Swiftest massive body
      !! object
      !!
      !! Reference:
      !!
      !!    Mélodie Angeletti, Jean-Marie Bonny, Jonas Koko. Parallel Euclidean distance matrix computation on big datasets *.
      !!       2019. hal-0204751
      implicit none
      ! Arguments
      class(swiftest_pl),         intent(inout) :: self  !! Swiftest massive body object
      class(swiftest_parameters), intent(inout) :: param !! Current run configuration parameters
      ! Internals
      integer(I4B) :: err, i, j, npl
      integer(I8B) :: k, npl8

      associate(nplpl => self%nplpl)
         npl = self%nbody
         npl8 = int(npl, kind=I8B)
         nplpl = npl8 * (npl8 - 1_I8B) / 2_I8B ! number of entries in a strict lower triangle, npl x npl
         if (param%lflatten_interactions) then
            if (allocated(self%k_plpl)) deallocate(self%k_plpl) ! Reset the index array if it's been set previously
            allocate(self%k_plpl(2, nplpl), stat=err)
            if (err /=0) then ! An error occurred trying to allocate this big array. This probably means it's too big to fit in
                              ! memory, and so we will force the run back into triangular mode
               param%lflatten_interactions = .false.
            else
#ifdef DOCONLOC
               do concurrent (i=1:npl, j=1:npl) shared(self) local(k)
#else
               do concurrent (i=1:npl, j=1:npl)
#endif
                  if (j > i) then
                     call swiftest_util_flatten_eucl_ij_to_k(npl, i, j, k)
                     self%k_plpl(1, k) = i
                     self%k_plpl(2, k) = j
                  end if
               end do
            end if
         end if
      end associate

      return
   end subroutine swiftest_util_flatten_eucl_plpl


   module subroutine swiftest_util_flatten_eucl_pltp(self, pl, param)
      !! author: Jacob R. Elliott and David A. Minton
      !!
      !! Turns i,j indices into k index for use in the Euclidean distance matrix for pl-tp interactions
      !!
      !! Reference:
      !!
      !!    Mélodie Angeletti, Jean-Marie Bonny, Jonas Koko. Parallel Euclidean distance matrix computation on big datasets *.
      !!       2019. hal-0204751
      implicit none
      ! Arguments
      class(swiftest_tp),         intent(inout) :: self  !! Swiftest test particle object
      class(swiftest_pl),         intent(in)    :: pl    !! Swiftest massive body object
      class(swiftest_parameters), intent(inout) :: param !! Current run configuration parameters
      ! Internals
      integer(I4B) :: i, j
      integer(I8B) :: counter, npl8, ntp8

      associate(ntp => self%nbody, npl => pl%nbody, npltp => self%npltp)
         npl8 = int(npl, kind=I8B)
         ntp8 = int(ntp, kind=I8B)
         npltp = npl8 * ntp8
         if (allocated(self%k_pltp)) deallocate(self%k_pltp) ! Reset the index array if it's been set previously
         allocate(self%k_pltp(2, npltp))
         counter = 1_I8B
         do i = 1, npl
            do j = 1,  ntp
               self%k_pltp(1, counter) = i
               self%k_pltp(2, counter) = j
               counter = counter + 1_I8B
            end do
         end do
      end associate

      return
   end subroutine swiftest_util_flatten_eucl_pltp


   module subroutine swiftest_util_get_energy_and_momentum_system(self, param, pe_pairs)
      !! author: David A. Minton
      !!
      !! Compute total nbody_system angular momentum vector and kinetic, potential and total nbody_system energy
      !!
      !! Adapted from David E. Kaufmann Swifter routine symba_energy_eucl.f90
      !!
      !! Adapted from Martin Duncan's Swift routine anal_energy.f
      use, intrinsic :: ieee_exceptions
      implicit none
      class(swiftest_nbody_system), target, intent(inout) :: self     !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param    !! Current run configuration parameters
      real(DP), optional,           intent(in)    :: pe_pairs
         !! The pair potential energy of the massive bodies, when the caller already knows it. The O(N^2) pair sum is then
         !! skipped, and only the central body terms are computed
      ! Internals
      integer(I4B) :: i, j, k, npl
      real(DP) :: core
      real(DP) :: kecb, kerotcb
      real(DP), dimension(self%pl%nbody) :: kepl, kerotpl
      real(DP), dimension(NDIM, self%pl%nbody) :: Lplorbit
      real(DP), dimension(NDIM, self%pl%nbody) :: Lplrot
      real(DP), dimension(NDIM) :: Lcborbit, Lcbrot
      real(DP), dimension(3,3) :: rigid_a
      real(DP), dimension(NDIM) :: rigid_w
      logical, dimension(size(IEEE_ALL))      :: fpe_halting_modes

      ! Guard against underflow errors when rings mass gets too small
      call ieee_get_halting_mode(IEEE_ALL, fpe_halting_modes)
      call ieee_set_halting_mode(ieee_underflow, .false.)

      associate(nbody_system => self, pl => self%pl, cb => self%cb)
         call pl%h2b(cb)
         npl = self%pl%nbody
         nbody_system%L_orbit(:) = 0.0_DP
         nbody_system%L_rot(:) = 0.0_DP
         nbody_system%L_total(:) = 0.0_DP
         nbody_system%ke_orbit = 0.0_DP
         nbody_system%ke_rot = 0.0_DP

         nbody_system%GMtot = cb%Gmass
         nbody_system%GMbodies = cb%dGM
         if (npl > 0) then
            kepl(:) = 0.0_DP
            Lplorbit(:,:) = 0.0_DP
            Lplrot(:,:) = 0.0_DP
            pl%lmask(1:npl) = pl%status(1:npl) /= INACTIVE
            nbody_system%GMtot = nbody_system%GMtot + sum(pl%Gmass(1:npl), pl%lmask(1:npl))
            nbody_system%GMbodies = nbody_system%GMbodies + sum(pl%Gmass(1:npl), pl%lmask(1:npl))
         end if

         kecb = cb%mass * dot_product(cb%vb(:), cb%vb(:))
         ! A point-mass central body (radius 0, as in TU runs) has no binding energy to report
         if (cb%radius > 0.0_DP) then
            nbody_system%be_cb = -3*cb%Gmass * cb%mass / (5 * cb%radius)
         else
            nbody_system%be_cb = 0.0_DP
         end if
         nbody_system%dbe_cb = swiftest_util_binding_energy_change(cb%GM0, cb%R0, cb%dGM, cb%dR, param%GU)
         Lcborbit(:) = cb%mass * (cb%rb(:) .cross. cb%vb(:))
         if (npl > 0) then

#ifdef DOCONLOC
            ! No local arrays: LLVM Flang allocates them on the heap in every iteration
            do concurrent (i = 1:npl) shared(pl, Lplorbit, kepl)
#else
            do concurrent (i = 1:npl)
#endif
               if (pl%lmask(i)) then
                  ! Angular momentum from orbit
                  Lplorbit(1, i) = pl%mass(i) * (pl%rb(2, i) * pl%vb(3, i) - pl%rb(3, i) * pl%vb(2, i))
                  Lplorbit(2, i) = pl%mass(i) * (pl%rb(3, i) * pl%vb(1, i) - pl%rb(1, i) * pl%vb(3, i))
                  Lplorbit(3, i) = pl%mass(i) * (pl%rb(1, i) * pl%vb(2, i) - pl%rb(2, i) * pl%vb(1, i))

                  ! Kinetic energy from orbit
                  kepl(i) = pl%mass(i) * dot_product(pl%vb(:, i), pl%vb(:, i))
               end if
            end do
         end if

         if (param%lrotation) then
            ! The spin energy of the central body is its spin energy at the start, ke_rot_cb0, which is left out, and the change
            ! since then, from the changes in its spin angular momentum and moment of inertia (see ke_rot_cb0)
            if (cb%is_rigid()) then
               ! A central body with an attitude has its full inertia tensor, whose energy depends on how the body is
               ! turned, so its whole spin energy is here and none is left out (see swiftest_nbody_system%ke_rot_cb0)
               nbody_system%ke_rot_cb0 = 0.0_DP
               rigid_a = rigid_body_principal_matrix(cb%attitude, cb%principal)
               if (cb%ldrift) then
                  ! A figure with an instantaneous part spins with the angular velocity whose instantaneous part follows it
                  ! (swiftest_obl_set_cb_rot), but its energy is that of its tensor as it is, whose changes the tides book
                  ! (swiftest_figure_deform_cb): the angular velocity of its angular momentum in that tensor
                  rigid_w = swiftest_obl_cb_mantle_momentum(cb)
                  rigid_w = matmul(rigid_w, rigid_a) / (cb%Ip(:) - cb%core_inertia)
               else
                  rigid_w = matmul(cb%rot(:), rigid_a) * DEG2RAD
               end if
               ! A fluid core turns on its own, as in the massive bodies below
               call rigid_body_momentum_energy(rigid_a, cb%Ip - cb%core_inertia, rigid_w, Lcbrot, kerotcb)
               if (cb%core_inertia > 0.0_DP) then
                  Lcbrot(:) = Lcbrot(:) + cb%core_inertia * cb%core_rot(:) * DEG2RAD
                  kerotcb = kerotcb + cb%core_inertia * dot_product(cb%core_rot, cb%core_rot) * DEG2RAD**2
               end if
               Lcbrot(:) = cb%mass * cb%radius**2 * Lcbrot(:)
               kerotcb = cb%mass * cb%radius**2 * kerotcb
            else
               associate(m0 => cb%GM0 / param%GU, dm => cb%dGM / param%GU)
                  nbody_system%ke_rot_cb0 = 0.0_DP
                  if (m0 * cb%R0 > 0.0_DP) nbody_system%ke_rot_cb0 = dot_product(cb%L0, cb%L0) / (2 * cb%Ip(3) * m0 * cb%R0**2)
                  ! From the length of the spin, which turning it does not change (see swiftest_obl_keep_cb_spin_length)
                  kerotcb = 2 * swiftest_util_spin_energy_change_length(sqrt(dot_product(cb%L0, cb%L0)), cb%dLmag, &
                                                        cb%Ip(3) * m0 * cb%R0**2, &
                                                        cb%Ip(3) * (dm * cb%radius**2 + m0 * cb%dR * (2 * cb%R0 + cb%dR)))
               end associate

               ! For simplicity, we always assume that the rotation pole is the 3rd principal axis
               Lcbrot(:) = cb%Ip(3) * cb%mass * cb%radius**2 * cb%rot(:) * DEG2RAD
            end if

            ! Body radii are kept only when close encounters are checked (param%lclose). Without them the bodies' spins
            ! have no moment of inertia, and they contribute nothing here
            if ((npl > 0) .and. allocated(pl%radius)) then
#ifdef DOCONLOC
               do concurrent (i = 1:npl) shared(pl, Lplrot, kerotpl)
#else
               do concurrent (i = 1:npl)
#endif
                  if (pl%lmask(i)) then
                     ! Currently we assume that the rotation pole is the 3rd principal axis
                     ! Angular momentum from rotation
                     Lplrot(:, i) = pl%mass(i) * pl%Ip(3, i) * pl%radius(i)**2 * pl%rot(:, i) * DEG2RAD

                     ! Kinetic energy from rotation
                     kerotpl(i) = pl%mass(i) * pl%Ip(3, i) * pl%radius(i)**2 * dot_product(pl%rot(:, i), pl%rot(:, i)) * DEG2RAD**2
                  end if
               end do
               ! A body with an attitude has the full inertia tensor A diag(Ip) A^T in the inertial frame, with A the
               ! rotation from its principal frame
               if (allocated(pl%attitude)) then
                  do i = 1, npl
                     if (.not. pl%lmask(i)) cycle
                     if (all(pl%attitude(:, i) == 0.0_DP)) cycle
                     rigid_a = rigid_body_principal_matrix(pl%attitude(:, i), nbody_system%figure_principal(pl%id(i)))
                     rigid_w(:) = pl%rot(:, i)
                     rigid_w(:) = matmul(rigid_w, rigid_a) * DEG2RAD
                     ! A fluid core turns on its own: the mantle has the moments of the body less the core's
                     core = 0.0_DP
                     k = nbody_system%figure_index(pl%id(i))
                     if (k > 0) core = nbody_system%figures(k)%core_inertia
                     call rigid_body_momentum_energy(rigid_a, pl%Ip(:, i) - core, rigid_w, Lplrot(:, i), kerotpl(i))
                     if (core > 0.0_DP) then
                        associate(wc => nbody_system%figures(k)%core_rot(:))
                           Lplrot(:, i) = Lplrot(:, i) + core * wc(:) * DEG2RAD
                           kerotpl(i) = kerotpl(i) + core * dot_product(wc, wc) * DEG2RAD**2
                        end associate
                     end if
                     Lplrot(:, i) = pl%mass(i) * pl%radius(i)**2 * Lplrot(:, i)
                     kerotpl(i) = pl%mass(i) * pl%radius(i)**2 * kerotpl(i)
                  end do
               end if

               nbody_system%ke_rot = 0.5_DP * (kerotcb + sum(kerotpl(1:npl), pl%lmask(1:npl)))
            else
               nbody_system%ke_rot = 0.5_DP * kerotcb
            end if

            if (npl > 0) then
#ifdef DOCONLOC
               do concurrent (j = 1:NDIM) shared(nbody_system, pl, Lplrot, Lcbrot)
#else
               do concurrent (j = 1:NDIM)
#endif
                  nbody_system%L_rot(j) = Lcbrot(j) + sum(Lplrot(j, 1:npl), pl%lmask(1:npl))
               end do
            else
               nbody_system%L_rot(:) = Lcbrot(:)
            end if
         else
            nbody_system%ke_rot = 0.0_DP
            nbody_system%ke_rot_cb0 = 0.0_DP
            nbody_system%L_rot(:) = 0.0_DP
         end if

         if (npl > 0) then
            ! Heliocentric positions: the central body term needs each body's distance from the central body, not from the
            ! barycenter, and the pair terms are the same in either frame
            if (present(pe_pairs)) then
               nbody_system%pe_pairs = pe_pairs
               nbody_system%pe = pe_pairs
               do i = 1, npl
                  if (pl%lmask(i)) nbody_system%pe = nbody_system%pe &
                                                     - cb%Gmass * pl%mass(i) / sqrt(dot_product(pl%rh(:, i), pl%rh(:, i)))
               end do
            else if (param%lflatten_interactions) then
               call swiftest_util_get_potential_energy(npl, pl%nplpl, pl%k_plpl, pl%lmask, cb%Gmass, pl%Gmass, pl%mass, pl%rh, &
                                                      nbody_system%pe, GMtiny=pl%GMtiny, GMfull=pl%GMfull, &
                                                      pe_pairs=nbody_system%pe_pairs)
            else
               call swiftest_util_get_potential_energy(npl, pl%lmask, cb%Gmass, pl%Gmass, pl%mass, pl%rh, nbody_system%pe, &
                                                      GMtiny=pl%GMtiny, GMfull=pl%GMfull, pe_pairs=nbody_system%pe_pairs)
            end if
         else
            nbody_system%pe = 0.0_DP
            nbody_system%pe_pairs = 0.0_DP
         end if

         ! Potential energy from the oblateness term
         if (param%lnon_spherical_cb) then
            call nbody_system%obl_pot()
            nbody_system%pe = nbody_system%pe + nbody_system%oblpot
         end if

         ! Potential energy in the fields of the figures of the bodies with an attitude (#291)
         if (param%lrigid_rotation) nbody_system%pe = nbody_system%pe + swiftest_figure_potential(nbody_system)

         ! Potential energy in the field of the external perturbers, kept apart from the system's own. With it in the total
         ! energy, their forces change the energy only through the perturbers' motion (issue #288)
         nbody_system%pe_ext = 0.0_DP
         if (param%lext_pert) call swiftest_ext_pert_potential(nbody_system, param, nbody_system%t, U=nbody_system%pe_ext)

         if (npl > 0) then
            nbody_system%ke_orbit = 0.5_DP * (kecb + sum(kepl(1:npl), pl%lmask(1:npl)))
#ifdef DOCONLOC
            do concurrent (j = 1:NDIM) shared(nbody_system, pl, Lcborbit, Lplorbit, npl)
#else
            do concurrent (j = 1:NDIM)
#endif
               nbody_system%L_orbit(j) = Lcborbit(j) + sum(Lplorbit(j, 1:npl), pl%lmask(1:npl))
            end do
         else
            nbody_system%ke_orbit = 0.5_DP * kecb
            nbody_system%L_orbit(:) = Lcborbit(:)
         end if

         if ((param%lclose .and. (npl > 0))) then
            nbody_system%be = sum(-3*pl%Gmass(1:npl)*pl%mass(1:npl)/(5*pl%radius(1:npl)), pl%lmask(1:npl))
         else
            nbody_system%be = 0.0_DP
         end if
      end associate

      ! Add the energy, angular momentum and mass that the add-ons hold
      if (allocated(self%addons)) then
         do i = 1, size(self%addons)
            call self%addons(i)%item%add_conservation(self, param)
         end do
      end if

      self%te = self%be + self%pe + self%pe_ext + self%ke_rot + self%ke_orbit
      self%L_total(:) = self%L_rot(:) + self%L_orbit(:)

      call ieee_set_halting_mode(IEEE_ALL, fpe_halting_modes)
      return
   end subroutine swiftest_util_get_energy_and_momentum_system


   function swiftest_util_pe_pairs_semi(npl, lmask, Gmass, mass, rb, GMt, GMf, pe) result(lused)
      !! author: David A. Minton
      !!
      !! Pair potential energy of a system with semi-interacting bodies, summed over the pairs that include a fully interacting
      !! body. Two bodies below GMtiny never attract each other, so every pair that does includes at least one body at or above
      !! GMtiny, and the sum costs O(nfull * N) instead of O(N^2). It is used, and returns true, only when fewer than half of
      !! the active bodies are at or above GMtiny; otherwise the caller's sum over all pairs is no slower
      implicit none
      ! Arguments
      integer(I4B),               intent(in)  :: npl   !! Number of massive bodies
      logical,      dimension(:), intent(in)  :: lmask !! Logical mask indicating which bodies to include
      real(DP),     dimension(:), intent(in)  :: Gmass !! G*mass of the bodies
      real(DP),     dimension(:), intent(in)  :: mass  !! Mass of the bodies
      real(DP),   dimension(:,:), intent(in)  :: rb    !! Position vectors of the bodies
      real(DP),                   intent(in)  :: GMt   !! G*mass below which a body is semi-interacting
      real(DP),                   intent(in)  :: GMf   !! G*mass at or above which a body interacts with semi-interacting ones
      real(DP),                   intent(out) :: pe    !! Pair potential energy (set only when the result is true)
      ! Result
      logical                                 :: lused !! True if the sum was done here
      ! Internals
      integer(I4B) :: i, j, m, nfull, nactive, nt
      integer(I4B), dimension(:), allocatable :: ifull

      lused = .false.
      if (GMt <= 0.0_DP) return
      nactive = count(lmask(1:npl))
      nfull = count(lmask(1:npl) .and. (Gmass(1:npl) >= GMt))
      if (2 * nfull >= nactive) return
      lused = .true.
      ifull = pack([(i, i = 1, npl)], lmask(1:npl) .and. (Gmass(1:npl) >= GMt))

      pe = 0.0_DP
      nt = 1 ! team size for this loop's work (1: serial)
      !$ nt = omp_tuning_nthreads(int(nfull, I8B) * npl)
      !$omp parallel do num_threads(nt) if(nt > 1) default(private) schedule(dynamic) &
      !$omp shared(ifull, lmask, Gmass, mass, rb) &
      !$omp firstprivate(npl, nfull, GMt, GMf) &
      !$omp reduction(+:pe)
      do m = 1, nfull
         i = ifull(m)
         do j = 1, npl
            if ((j == i) .or. (.not. lmask(j))) cycle
            if ((Gmass(j) >= GMt) .and. (j < i)) cycle ! A pair of fully interacting bodies is counted once
            if ((min(Gmass(i), Gmass(j)) < GMt) .and. (max(Gmass(i), Gmass(j)) < GMf)) cycle
            pe = pe - Gmass(min(i, j)) * mass(max(i, j)) &
                    / sqrt((rb(1, i) - rb(1, j))**2 + (rb(2, i) - rb(2, j))**2 + (rb(3, i) - rb(3, j))**2)
         end do
      end do
      !$omp end parallel do

      return
   end function swiftest_util_pe_pairs_semi


   module subroutine swiftest_util_get_potential_energy_flat(npl, nplpl, k_plpl, lmask, GMcb, Gmass, mass, rb, pe, &
                                                             GMtiny, GMfull, pe_pairs)
      !! author: David A. Minton
      !!
      !! Compute total nbody_system potential energy
      !!
      !! Only pairs that attract each other contribute (see swiftest_util_pair_interacts). Without GMtiny and GMfull every
      !! pair contributes.
      !!
      !! The central body term uses the distance |rb(:,i)|, so when GMcb is nonzero the positions must be measured from the
      !! central body (heliocentric). The pair terms depend only on separations, so they are the same in any frame.
      implicit none
      ! Arguments
      integer(I4B),                 intent(in)  :: npl
         !! Number of massive bodies
      integer(I8B),                 intent(in)  :: nplpl
         !! Number of massive body pairs
      integer(I4B), dimension(:,:), intent(in)  :: k_plpl
         !! Index pairs (2, nplpl) of the massive body pairs
      logical,      dimension(:),   intent(in)  :: lmask
         !! Logical mask of the active massive bodies
      real(DP),                     intent(in)  :: GMcb
         !! G*mass of the central body
      real(DP),     dimension(:),   intent(in)  :: Gmass
         !! G*mass of the massive bodies
      real(DP),     dimension(:),   intent(in)  :: mass
         !! Masses of the massive bodies
      real(DP),     dimension(:,:), intent(in)  :: rb
         !! Positions of the massive bodies (heliocentric when GMcb is nonzero)
      real(DP),                     intent(out) :: pe
         !! Total potential energy
      real(DP),     optional,       intent(in)  :: GMtiny
         !! G*mass below which a body is semi-interacting (default 0: no semi-interacting bodies)
      real(DP),     optional,       intent(in)  :: GMfull
         !! G*mass at or above which a body interacts with semi-interacting bodies (default GMtiny)
      real(DP),     optional,       intent(out) :: pe_pairs
         !! The part of pe from pairs of bodies, without the central body term
      ! Internals
      integer(I4B) :: nt
      integer(I4B) :: i, j
      integer(I8B) :: k
      real(DP), dimension(npl) :: pecb
      real(DP), dimension(nplpl) :: pepl
      logical, dimension(nplpl) :: lstatpl
      real(DP) :: GMt, GMf

      ! Do the central body potential energy component first
      where(.not. lmask(1:npl))
         pecb(1:npl) = 0.0_DP
      end where

#ifdef DOCONLOC
      do concurrent(i = 1:npl) shared(lmask, pecb, GMcb, mass, rb)
#else
      do concurrent(i = 1:npl)
#endif
         if (lmask(i)) then
            pecb(i) = -GMcb * mass(i) / sqrt(dot_product(rb(:, i), rb(:, i)))
         end if
      end do

      ! Pair rule of swiftest_util_pair_interacts, written out so that the loop stays inline
      GMt = 0.0_DP
      if (present(GMtiny)) GMt = GMtiny
      GMf = GMt
      if (present(GMfull)) GMf = max(GMfull, GMt)

      if (swiftest_util_pe_pairs_semi(npl, lmask, Gmass, mass, rb, GMt, GMf, pe)) then
         if (present(pe_pairs)) pe_pairs = pe
         pe = pe + sum(pecb(1:npl), lmask(1:npl))
         return
      end if

      nt = 1 ! team size for this loop's work (1: serial)
      !$ nt = omp_tuning_nthreads(nplpl)
      !$omp parallel do num_threads(nt) if(nt > 1) default(private) schedule(static)&
      !$omp shared(k_plpl, rb, mass, Gmass, pepl, lstatpl, lmask) &
      !$omp firstprivate(nplpl, GMt, GMf)
      do k = 1, nplpl
         i = k_plpl(1, k)
         j = k_plpl(2, k)
         lstatpl(k) = (lmask(i) .and. lmask(j)) .and. &
                      .not. ((min(Gmass(i), Gmass(j)) < GMt) .and. (max(Gmass(i), Gmass(j)) < GMf))
         if (lstatpl(k)) then
            pepl(k) = -(Gmass(i) * mass(j)) &
                      / sqrt((rb(1, i) - rb(1, j))**2 + (rb(2, i) - rb(2, j))**2 + (rb(3, i) - rb(3, j))**2)
         else
            pepl(k) = 0.0_DP
         end if
      end do
      !$omp end parallel do

      pe = sum(pepl(:), lstatpl(:))
      if (present(pe_pairs)) pe_pairs = pe
      pe = pe + sum(pecb(1:npl), lmask(1:npl))

      return
   end subroutine swiftest_util_get_potential_energy_flat


   module subroutine swiftest_util_get_potential_energy_triangular(npl, lmask, GMcb, Gmass, mass, rb, pe, GMtiny, GMfull, &
                                                                   pe_pairs)
      !! author: David A. Minton
      !!
      !! Compute total nbody_system potential energy
      !!
      !! Only pairs that attract each other contribute (see swiftest_util_pair_interacts). Without GMtiny and GMfull every
      !! pair contributes.
      !!
      !! The central body term uses the distance |rb(:,i)|, so when GMcb is nonzero the positions must be measured from the
      !! central body (heliocentric). The pair terms depend only on separations, so they are the same in any frame.
      implicit none
      ! Arguments
      integer(I4B),                 intent(in)  :: npl
         !! Number of massive bodies
      logical,      dimension(:),   intent(in)  :: lmask
         !! Logical mask of the active massive bodies
      real(DP),                     intent(in)  :: GMcb
         !! G*mass of the central body
      real(DP),     dimension(:),   intent(in)  :: Gmass
         !! G*mass of the massive bodies
      real(DP),     dimension(:),   intent(in)  :: mass
         !! Masses of the massive bodies
      real(DP),     dimension(:,:), intent(in)  :: rb
         !! Positions of the massive bodies (heliocentric when GMcb is nonzero)
      real(DP),                     intent(out) :: pe
         !! Total potential energy
      real(DP),     optional,       intent(in)  :: GMtiny
         !! G*mass below which a body is semi-interacting (default 0: no semi-interacting bodies)
      real(DP),     optional,       intent(in)  :: GMfull
         !! G*mass at or above which a body interacts with semi-interacting bodies (default GMtiny)
      real(DP),     optional,       intent(out) :: pe_pairs
         !! The part of pe from pairs of bodies, without the central body term
      ! Internals
      integer(I4B) :: nt
      integer(I4B) :: i, j
      real(DP), dimension(npl) :: pecb, pepl
      real(DP) :: GMt, GMf

      ! Do the central body potential energy component first
      where(.not. lmask(1:npl))
         pecb(1:npl) = 0.0_DP
      end where

#ifdef DOCONLOC
      do concurrent(i = 1:npl) shared(lmask, pecb, GMcb, mass, rb)
#else
      do concurrent(i = 1:npl)
#endif
         if (lmask(i)) then
            pecb(i) = -GMcb * mass(i) / sqrt(dot_product(rb(:, i), rb(:, i)))
         end if
      end do

      ! Pair rule of swiftest_util_pair_interacts, written out so that the loop stays inline
      GMt = 0.0_DP
      if (present(GMtiny)) GMt = GMtiny
      GMf = GMt
      if (present(GMfull)) GMf = max(GMfull, GMt)

      if (swiftest_util_pe_pairs_semi(npl, lmask, Gmass, mass, rb, GMt, GMf, pe)) then
         if (present(pe_pairs)) pe_pairs = pe
         pe = pe + sum(pecb(1:npl), lmask(1:npl))
         return
      end if

      pe = 0.0_DP
      nt = 1 ! team size for this loop's work (1: serial)
      !$ nt = omp_tuning_nthreads(int(npl, I8B) * (npl - 1) / 2_I8B)
      !$omp parallel do num_threads(nt) if(nt > 1) default(private) schedule(static)&
      !$omp shared(lmask, Gmass, mass, rb) &
      !$omp firstprivate(npl, GMt, GMf) &
      !$omp reduction(+:pe)
      do i = 1, npl
         if (lmask(i)) then
#ifdef DOCONLOC
            do concurrent(j = i + 1:npl) shared(lmask, pepl, rb, mass, Gmass, GMt, GMf)
#else
            do concurrent(j = i + 1:npl)
#endif
               if (lmask(i) .and. lmask(j)) then
                  if ((min(Gmass(i), Gmass(j)) < GMt) .and. (max(Gmass(i), Gmass(j)) < GMf)) then
                     pepl(j) = 0.0_DP
                  else
                     pepl(j) = - (Gmass(i) * mass(j)) &
                               / sqrt((rb(1, i) - rb(1, j))**2 + (rb(2, i) - rb(2, j))**2 + (rb(3, i) - rb(3, j))**2)
                  end if
               end if
            end do
            pe = pe + sum(pepl(i+1:npl), lmask(i+1:npl))
         end if
      end do
      !$omp end parallel do
      if (present(pe_pairs)) pe_pairs = pe
      pe = pe + sum(pecb(1:npl), lmask(1:npl))

      return
   end subroutine swiftest_util_get_potential_energy_triangular


   module subroutine swiftest_util_get_idvalues_system(self, idvals)
      !! author: David A. Minton
      !!
      !! Returns an array of all id values saved in this snapshot
      implicit none
      ! Arguments
      class(swiftest_nbody_system),            target, intent(in)  :: self   !! Encounter snapshot object
      integer(I4B), dimension(:), allocatable, intent(out) :: idvals !! Array of all id values saved in this snapshot
      ! Internals
      integer(I4B) :: npl, ntp

      if (allocated(self%pl)) then
         npl = self%pl%nbody
      else
         npl = 0
      end if
      if (allocated(self%tp)) then
         ntp = self%tp%nbody
      else
         ntp = 0
      end if

      allocate(idvals(1 + npl+ntp))

      idvals(1) = self%cb%id
      if (npl > 0) idvals(2:npl+1) = self%pl%id(:)
      if (ntp > 0) idvals(npl+2:npl+ntp+1) = self%tp%id(:)

      return

   end subroutine swiftest_util_get_idvalues_system


   module subroutine swiftest_util_get_vals_storage(self, idvals, tvals)
      !! author: David A. Minton
      !!
      !! Gets the id values in a storage object, regardless of whether it is encounter of collision
      ! Argument
      class(swiftest_storage),              intent(in)  :: self   !! Swiftest storage object
      integer(I4B), dimension(:), allocatable, intent(out) :: idvals !! Array of all id values in all snapshots
      real(DP),     dimension(:), allocatable, intent(out) :: tvals  !! Array of all time values in all snapshots
      ! Internals
      integer(I4B) :: i, n, nlo, nhi, ntotal
      integer(I4B), dimension(:), allocatable :: itmp

      associate(storage => self, nsnaps => self%iframe)

         allocate(tvals(nsnaps))
         tvals(:) = 0.0_DP

         ! First pass to get total number of ids
         ntotal = 0
         do i = 1, nsnaps
            if (allocated(storage%frame(i)%item)) then
               select type(snapshot => storage%frame(i)%item)
               class is (swiftest_nbody_system)
                  tvals(i) = snapshot%t
                  call snapshot%get_idvals(itmp)
                  if (allocated(itmp)) then
                     n = size(itmp)
                     ntotal = ntotal + n
                  end if
               end select
            end if
         end do

         allocate(idvals(ntotal))
         nlo = 1
         ! Second pass to store all ids get all of the ids stored
         do i = 1, nsnaps
            if (allocated(storage%frame(i)%item)) then
               select type(snapshot => storage%frame(i)%item)
               class is (swiftest_nbody_system)
                  tvals(i) = snapshot%t
                  call snapshot%get_idvals(itmp)
                  if (allocated(itmp)) then
                     n = size(itmp)
                     nhi = nlo + n - 1
                     idvals(nlo:nhi) = itmp(1:n)
                     nlo = nhi + 1
                  end if
               end select
            end if
         end do

      end associate
      return
   end subroutine swiftest_util_get_vals_storage


   module subroutine swiftest_util_index_array(ind_arr, n)
      !! author: David A. Minton
      !!
      !! Creates or resizes an index array of size n where ind_arr = [1, 2, ... n].
      !! This subroutine swiftest_assumes that if ind_arr is already allocated, it is a pre-existing index array of a different size
      implicit none
      ! Arguments
      integer(I4B), dimension(:), allocatable, intent(inout) :: ind_arr !! Index array. Input is a pre-existing index array where
                                                                        !! n /= size(ind_arr). Output is a new index array
                                                                        !! ind_arr = [1, 2, ... n]
      integer(I4B),                            intent(in)    :: n       !! The new size of the index array
      ! Internals
      integer(I4B) :: nold, i
      integer(I4B), dimension(:), allocatable :: itmp

      if (allocated(ind_arr)) then
         nold = size(ind_arr)
         if (nold == n) return ! Nothing to do, so go home
      else
         nold = 0
      end if

      allocate(itmp(n))
      if (n >= nold) then
         if (nold > 0) itmp(1:nold) = ind_arr(1:nold)
         itmp(nold+1:n) = [(i, i = nold + 1, n)]
         call move_alloc(itmp, ind_arr)
      else
         itmp(1:n) = ind_arr(1:n)
         call move_alloc(itmp, ind_arr)
      end if

      return
   end subroutine swiftest_util_index_array


   module subroutine swiftest_util_index_map_storage(self)
      !! author: David A. Minton
      !!
      !! Maps body id values to storage index values so we don't have to use unlimited dimensions for id
      implicit none
      ! Arguments
      class(swiftest_storage), intent(inout) :: self  !! Swiftest storage object
      ! Internals
      integer(I4B), dimension(:), allocatable :: idvals
      real(DP), dimension(:), allocatable :: tvals

      call swiftest_util_get_vals_storage(self, idvals, tvals)

      call util_unique(idvals, self%idvals, self%idmap)
      self%nid = size(self%idvals)

      call util_unique(tvals, self%tvals, self%tmap)
      self%nt = size(self%tvals)

      return
   end subroutine swiftest_util_index_map_storage


   module subroutine swiftest_util_make_impactors_pl(self, idx)
      !! author: David A. Minton
      !!
      !! This is a simple wrapper function that is used to make a type-bound procedure using a subroutine whose interface is in the
      !! collision module, which must be defined first
      implicit none
      class(swiftest_pl),         intent(inout) :: self  !! Massive body object
      integer(I4B), dimension(:), intent(in)    :: idx !! Array holding the indices of the two bodies involved in the collision)

      call collision_resolve_make_impactors_pl(self, idx)

      return
   end subroutine swiftest_util_make_impactors_pl


   module subroutine swiftest_util_peri(n, m, r, v, atp, q, isperi, tdir)
      !! author: David A. Minton
      !!
      !! Helper function that does the pericenter passage computation for any body
      !!
      !! Adapted from David E. Kaufmann's Swifter routine: symba_peri.f90
      !! Adapted from Hal Levison's Swift routine util_mass_peri.f
      implicit none
      ! Arguments
      integer(I4B),                 intent(in)    :: n      !! Number of bodies
      real(DP),     dimension(:),   intent(in)    :: m      !! Mass term (mu for HELIO coordinates, and Gmtot for BARY)
      real(DP),     dimension(:,:), intent(in)    :: r      !! Position vectors (rh for HELIO coordinates, rb for BARY)
      real(DP),     dimension(:,:), intent(in)    :: v      !! Position vectors (vh for HELIO coordinates, rb for BARY)
      real(DP),     dimension(:),   intent(out)   :: atp    !! Semimajor axis
      real(DP),     dimension(:),   intent(out)   :: q      !! Periapsis
      integer(I4B), dimension(:),   intent(inout) :: isperi !! Periapsis passage flag
      real(DP),                     intent(in)    :: tdir   !! Direction of time: the sign of the step (-1 for a backward run)
      ! Internals
      integer(I4B) :: i

      do i = 1, n
         call peri_one(m(i), r(1, i), r(2, i), r(3, i), v(1, i), v(2, i), v(3, i), tdir, isperi(i), atp(i), q(i))
      end do

      return

   contains

      subroutine peri_one(mu, rx, ry, rz, vx, vy, vz, tdir, isperi, atp, q)
         !! One body's pericenter-passage flag (swiftest_util_peri_one.inc)
         implicit none
         include "swiftest_util_peri_one.inc"
      end subroutine peri_one

   end subroutine swiftest_util_peri


   module subroutine swiftest_util_peri_body(self, nbody_system, param)
      !! author: David A. Minton
      !!
      !! Determine nbody_system pericenter passages for bodies
      !!
      !! Adapted from David E. Kaufmann's Swifter routine: symba_peri.f90
      !! Adapted from Hal Levison's Swift routine util_mass_peri.f
      implicit none
      ! Arguments
      class(swiftest_body),         intent(inout) :: self   !! SyMBA massive body object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param  !! Current run configuration parameters
      ! Internals
      integer(I4B) :: i

      if (self%nbody == 0) return

      select type(self)
      class is (swiftest_pl)
         if (self%lfirst) self%isperi(:) = 0
      end select

      if (.not. param%lqmin_bary) then
         call swiftest_util_peri(self%nbody, self%mu, self%rh, self%vh, self%atp, self%peri, self%isperi, &
                                 sign(1.0_DP, param%dt))
      else
         call swiftest_util_peri(self%nbody, [(nbody_system%Gmtot, i=1, self%nbody)], self%rb, self%vb, self%atp, self%peri, &
                                 self%isperi, sign(1.0_DP, param%dt))
      end if

      return
   end subroutine swiftest_util_peri_body


   module subroutine swiftest_util_rearray_pl(self, nbody_system, param)
      !! author: the Purdue Swiftest Team -  David A. Minton, Carlisle A. Wishard, Jennifer L.L. Pouplin, and Jacob R. Elliott
      !!
      !! Clean up the massive body structures to remove discarded bodies and add new bodies
      use symba
      implicit none
      ! Arguments
      class(swiftest_pl),           intent(inout) :: self   !! Swiftest massive body object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param  !! Current run configuration parameters
      ! Internals
      class(swiftest_pl), allocatable :: tmp !! The discarded body list.
      integer(I4B) :: i, npl, nadd
      integer(I4B), dimension(:), allocatable :: idadd
      logical, dimension(:), allocatable :: lmask
      class(encounter_list), allocatable :: enc_old

      associate(pl => self, tp => nbody_system%tp, cb => nbody_system%cb, pl_adds => nbody_system%pl_adds)

         npl = pl%nbody
         if (npl == 0) return

         if (allocated(nbody_system%pl_adds)) then
            nadd = pl_adds%nbody
         else
            nadd = 0
         end if

         ! Deallocate any temporary variables
         if (allocated(pl%rbeg)) deallocate(pl%rbeg)
         if (allocated(pl%rend)) deallocate(pl%rend)

         ! Remove the discards and destroy the list, as the nbody_system already tracks pl_discards elsewhere
         allocate(lmask(npl))
         lmask(1:npl) = pl%ldiscard(1:npl)
         if (count(lmask(:)) > 0) then
            allocate(tmp, mold=self)
            call pl%spill(tmp, lspill_list=lmask, ldestructive=.true.)
            call nbody_system%record_pl(tmp, param)
            npl = pl%nbody
            call tmp%setup(0, param)
            deallocate(tmp)
            deallocate(lmask)
         end if

         ! Add in any new bodies
         if (nadd > 0) then
            idadd = pl_adds%id(1:nadd)
            call nbody_system%record_pl(pl_adds, param)
            ! Append the adds to the main pl object
            call pl%append(pl_adds, lsource_mask=[(.true., i=1, nadd)])
            npl = pl%nbody
         end if

         if (npl == 0) then
            if (param%lmtiny_pl) pl%nplm = 0
            ! There are no more massive bodies. Reset the encounter lists and move on
            if (allocated(nbody_system%plpl_encounter)) call nbody_system%plpl_encounter%setup(0_I8B)
            if (allocated(nbody_system%pltp_encounter)) call nbody_system%pltp_encounter%setup(0_I8B)
            return
         end if

         ! Massive body membership changed: cached kick accelerations must be recomputed on the next step
         pl%lfirst = .true.
         tp%lfirst = .true.
         param%lfirstkick = .true.

         ! Reset all of the status flags for the remaining bodies
         pl%status(1:npl) = ACTIVE
         do i = 1, npl
            call pl%info(i)%set_value(status="ACTIVE")
         end do
         pl%ldiscard(1:npl) = .false.
         pl%lcollision(1:npl) = .false.
         pl%lmask(1:npl) = .true.

         if (param%lmtiny_pl) then
            pl%lmtiny(1:npl) = pl%Gmass(1:npl) < param%GMTINY
            where(pl%lmtiny(1:npl))
               pl%info(1:npl)%particle_type = PL_TINY_TYPE_NAME
            elsewhere
               pl%info(1:npl)%particle_type = PL_TYPE_NAME
            end where
            pl%nplm = count(.not.pl%lmtiny(1:npl))
            pl%GMtiny = param%GMTINY
         end if

         ! Reindex the bodies into the order every run uses, which a restarted run reproduces (see swiftest_util_sort_pl_canonical)
         call swiftest_util_sort_pl_canonical(pl)
         call pl%flatten(param)

         call pl%set_rhill(cb)

         ! Reset the kinship trackers
         call pl%reset_kinship([(i, i=1, npl)])

         if (allocated(nbody_system%plpl_encounter)) then
            select type(nbody_system)
            class is (symba_nbody_system)
            select type(pl)
            class is (symba_pl)
            select type(tp)
            class is (symba_tp)
               if (nbody_system%irec >= 0) then
                  call add_encounters_midstep(nbody_system, pl, tp)
               else
                  call rebuild_encounters(nbody_system, pl, tp)
               end if
            end select
            end select
            class default
               call reindex_encounters(nbody_system%plpl_encounter)
            end select
         end if
      end associate

      return

   contains

      subroutine rebuild_encounters(nbody_system, pl, tp)
         !! author: David A. Minton
         !!
         !! Outside the SyMBA recursion every body is at the same time, so the encounter lists are built again for all of them.
         !! A pair that was already in encounter keeps the state the old list held for it (matched by id, in either order), and
         !! its level.
         implicit none
         class(symba_nbody_system), intent(inout) :: nbody_system
            !! SyMBA nbody system object
         class(symba_pl),           intent(inout) :: pl
            !! SyMBA massive body object
         class(symba_tp),           intent(inout) :: tp
            !! SyMBA test particle object
         integer(I8B) :: k, kold, nenc_old
         integer(I8B), dimension(:), allocatable :: key_old, ind_old
         class(encounter_list), allocatable :: plplenc_old
         logical :: lencounter

         nenc_old = nbody_system%plpl_encounter%nenc
         if (nenc_old > 0_I8B) then
            allocate(plplenc_old, source=nbody_system%plpl_encounter)
            call plplenc_old%copy(nbody_system%plpl_encounter)
         end if

         lencounter = pl%encounter_check(param, nbody_system, param%dt, nbody_system%irec)
         if (.not. lencounter) nbody_system%plpl_encounter%nenc = 0_I8B
         if (tp%nbody > 0) then
            lencounter = tp%encounter_check(param, nbody_system, param%dt, nbody_system%irec)
            if (.not. lencounter) nbody_system%pltp_encounter%nenc = 0_I8B
         end if

         if (nenc_old == 0_I8B) return
         associate(enc => nbody_system%plpl_encounter, nenc => nbody_system%plpl_encounter%nenc)
            allocate(key_old(nenc_old))
            do k = 1_I8B, nenc_old
               key_old(k) = pair_key(plplenc_old%id1(k), plplenc_old%id2(k))
            end do
            call util_sort(key_old, ind_old)
            key_old(:) = key_old(ind_old(:))
            do k = 1_I8B, nenc
               kold = find_pair(key_old, ind_old, pair_key(enc%id1(k), enc%id2(k)))
               if (kold == 0_I8B) cycle
               enc%lvdotr(k) = plplenc_old%lvdotr(kold)
               enc%lclosest(k) = plplenc_old%lclosest(kold)
               enc%status(k) = plplenc_old%status(kold)
               enc%tcollision(k) = plplenc_old%tcollision(kold)
               enc%level(k) = plplenc_old%level(kold)
               if (enc%id1(k) == plplenc_old%id1(kold)) then
                  enc%r1(:, k) = plplenc_old%r1(:, kold)
                  enc%r2(:, k) = plplenc_old%r2(:, kold)
                  enc%v1(:, k) = plplenc_old%v1(:, kold)
                  enc%v2(:, k) = plplenc_old%v2(:, kold)
               else
                  enc%r1(:, k) = plplenc_old%r2(:, kold)
                  enc%r2(:, k) = plplenc_old%r1(:, kold)
                  enc%v1(:, k) = plplenc_old%v2(:, kold)
                  enc%v2(:, k) = plplenc_old%v1(:, kold)
               end if
            end do
         end associate

         return
      end subroutine rebuild_encounters


      subroutine add_encounters_midstep(nbody_system, pl, tp)
         !! author: David A. Minton
         !!
         !! Inside the SyMBA recursion (a collision partway through a step) the bodies are not all at the same time. Those in
         !! the recursion (level >= 0) are partway through the step, while the others (level -1) were drifted to its end before
         !! the recursion began. So the pairs the encounter lists held go on as they were, and only the new bodies' pairs are
         !! added. They are found as every pair is at the start of a step, with the encounter radii of the top level and the
         !! whole step as the time span, but only with bodies in the recursion, as only those are at the same time as the new
         !! bodies. Each new pair is placed at the shallower of its two bodies' levels. The new bodies stay at the level of the
         !! collision, so that they are drifted through the rest of the step as the recursion unwinds, and every level that
         !! kicks a pair gives it the share of its force that the shell functions of the kicks assign to that level. Before,
         !! the new bodies' pairs were found with the much smaller encounter radii of the level of the collision, so new bodies
         !! outside them, such as debris launched from a collision, felt none of the force of the bodies near them until the
         !! kick at the end of the step.
         implicit none
         class(symba_nbody_system), intent(inout) :: nbody_system
            !! SyMBA nbody system object
         class(symba_pl),           intent(inout) :: pl
            !! SyMBA massive body object
         class(symba_tp),           intent(inout) :: tp
            !! SyMBA test particle object
         integer(I4B) :: i, j, ntp
         integer(I8B) :: k
         integer(I8B), dimension(:), allocatable :: key_old, ind_old
         integer(I4B), dimension(:), allocatable :: ipl_sort, levelg, levelm, nplenc, ntpenc, tlevelg, tlevelm, tnplenc
         logical, dimension(:), allocatable :: lnew, lenc, lkeep, ladd
         logical :: lencounter

         ntp = tp%nbody
         allocate(lnew(npl))
         do i = 1, npl
            lnew(i) = any(idadd(1:nadd) == pl%id(i))
         end do

         ! The encounter checks below set the levels and encounter counts of every body they find in a pair, which must stay
         ! as they are for the bodies that were already there
         levelg = pl%levelg(1:npl)
         levelm = pl%levelm(1:npl)
         nplenc = pl%nplenc(1:npl)
         ntpenc = pl%ntpenc(1:npl)
         lenc = pl%lencounter(1:npl)
         if (ntp > 0) then
            tlevelg = tp%levelg(1:ntp)
            tlevelm = tp%levelm(1:ntp)
            tnplenc = tp%nplenc(1:ntp)
         end if

         call util_sort(pl%id(1:npl), ipl_sort)

         ! pl-pl pairs
         associate(enc => nbody_system%plpl_encounter)
            call keep_old(enc, lkeep, ipl_sort, ltp=.false.)
            call kept_keys(lkeep, key_old, ind_old)
            lencounter = .false.
            if (any(lnew(:))) lencounter = pl%encounter_check(param, nbody_system, param%dt, 0)
            if (.not. lencounter) enc%nenc = 0_I8B
            allocate(ladd(enc%nenc))
            do k = 1_I8B, enc%nenc
               i = enc%index1(k)
               j = enc%index2(k)
               ! A body made in a merger can keep the id of one that was there before, whose pairs are already in the list
               ladd(k) = (lnew(i) .or. lnew(j)) .and. (levelg(i) >= 0) .and. (levelg(j) >= 0)
               if (ladd(k)) ladd(k) = (find_pair(key_old, ind_old, pair_key(enc%id1(k), enc%id2(k))) == 0_I8B)
               if (.not. ladd(k)) cycle
               enc%level(k) = min(levelg(i), levelg(j))
               enc%tcollision(k) = 0.0_DP
               enc%lclosest(k) = .false.
               nplenc(i) = nplenc(i) + 1
               nplenc(j) = nplenc(j) + 1
               lenc(i) = .true.
               lenc(j) = .true.
            end do
            call merge_lists(enc, lkeep, ladd)
         end associate

         ! pl-tp pairs
         if (ntp > 0) then
            associate(enc => nbody_system%pltp_encounter)
               call keep_old(enc, lkeep, ipl_sort, ltp=.true.)
               call kept_keys(lkeep, key_old, ind_old)
               lencounter = .false.
               if (any(lnew(:))) lencounter = tp%encounter_check(param, nbody_system, param%dt, 0)
               if (.not. lencounter) enc%nenc = 0_I8B
               deallocate(ladd)
               allocate(ladd(enc%nenc))
               do k = 1_I8B, enc%nenc
                  i = enc%index1(k)
                  j = enc%index2(k)
                  ladd(k) = lnew(i) .and. (levelg(i) >= 0) .and. (tlevelg(j) >= 0)
                  if (ladd(k)) ladd(k) = (find_pair(key_old, ind_old, pair_key(enc%id1(k), enc%id2(k))) == 0_I8B)
                  if (.not. ladd(k)) cycle
                  enc%level(k) = min(levelg(i), tlevelg(j))
                  enc%tcollision(k) = 0.0_DP
                  enc%lclosest(k) = .false.
                  ntpenc(i) = ntpenc(i) + 1
                  tnplenc(j) = tnplenc(j) + 1
                  lenc(i) = .true.
               end do
               call merge_lists(enc, lkeep, ladd)
            end associate
         end if

         pl%levelg(1:npl) = levelg(:)
         pl%levelm(1:npl) = levelm(:)
         pl%nplenc(1:npl) = nplenc(:)
         pl%ntpenc(1:npl) = ntpenc(:)
         pl%lencounter(1:npl) = lenc(:)
         if (ntp > 0) then
            tp%levelg(1:ntp) = tlevelg(:)
            tp%levelm(1:ntp) = tlevelm(:)
            tp%nplenc(1:ntp) = tnplenc(:)
         end if

         return
      end subroutine add_encounters_midstep


      subroutine reindex_encounters(enc)
         !! author: David A. Minton
         !!
         !! Finds the bodies of the pairs in an encounter list again by their ids, and drops the pairs with a body that is gone
         implicit none
         class(encounter_list), intent(inout) :: enc
            !! pl-pl encounter list
         integer(I4B), dimension(:), allocatable :: ipl_sort
         logical, dimension(:), allocatable :: lkeep

         if (enc%nenc == 0_I8B) return
         call util_sort(self%id(1:npl), ipl_sort)
         call keep_old(enc, lkeep, ipl_sort, ltp=.false.)
         call merge_lists(enc, lkeep, [logical ::])

         return
      end subroutine reindex_encounters


      subroutine keep_old(enc, lkeep, ipl_sort, ltp)
         !! author: David A. Minton
         !!
         !! Saves a copy of the pairs an encounter list holds (in enc_old), with the massive bodies found again by their ids,
         !! as their indices changed. lkeep flags the pairs whose bodies all remain.
         implicit none
         class(encounter_list),              intent(inout) :: enc
            !! Encounter list
         logical, dimension(:), allocatable, intent(out)   :: lkeep
            !! Whether each pair is kept
         integer(I4B), dimension(:),         intent(in)    :: ipl_sort
            !! Sort index of the massive bodies' ids
         logical,                            intent(in)    :: ltp
            !! Whether the list is the pl-tp list, whose test particles have not moved
         integer(I8B) :: k

         if (allocated(enc_old)) deallocate(enc_old)
         allocate(enc_old, mold=enc)
         call enc_old%setup(enc%nenc)
         enc_old%t = enc%t
         enc_old%lcollision = enc%lcollision
         allocate(lkeep(enc%nenc))
         if (enc%nenc == 0_I8B) return
         call enc_old%copy(enc)
         do k = 1_I8B, enc_old%nenc
            enc_old%index1(k) = sorted_find(self%id, ipl_sort, npl, enc_old%id1(k))
            if (.not. ltp) enc_old%index2(k) = sorted_find(self%id, ipl_sort, npl, enc_old%id2(k))
            lkeep(k) = (enc_old%index1(k) > 0) .and. (enc_old%index2(k) > 0)
         end do

         return
      end subroutine keep_old


      subroutine kept_keys(lkeep, keys, ind)
         !! author: David A. Minton
         !!
         !! Sorted keys of the pairs of the old list (saved by keep_old) flagged in lkeep, and their positions in it
         implicit none
         logical,      dimension(:),              intent(in)  :: lkeep
            !! Pairs kept from the old list
         integer(I8B), dimension(:), allocatable, intent(out) :: keys, ind
            !! Sorted keys of the kept pairs, and their positions in the old list
         integer(I8B) :: k, n
         integer(I8B), dimension(:), allocatable :: pos, isort

         n = count(lkeep(:), kind=I8B)
         allocate(keys(n), pos(n))
         n = 0_I8B
         do k = 1_I8B, size(lkeep, kind=I8B)
            if (.not. lkeep(k)) cycle
            n = n + 1_I8B
            keys(n) = pair_key(enc_old%id1(k), enc_old%id2(k))
            pos(n) = k
         end do
         if (n == 0_I8B) then
            allocate(ind(0))
            return
         end if
         call util_sort(keys, isort)
         keys(:) = keys(isort(:))
         ind = pos(isort(:))

         return
      end subroutine kept_keys


      subroutine merge_lists(enc, lkeep, ladd)
         !! author: David A. Minton
         !!
         !! Makes the encounter list the pairs of the old list (saved by keep_old) flagged in lkeep, followed by the pairs it
         !! now holds flagged in ladd
         implicit none
         class(encounter_list), intent(inout) :: enc
            !! Encounter list
         logical, dimension(:), intent(in)    :: lkeep, ladd
            !! Pairs to keep from the old list, and to add from the list as it is
         class(encounter_list), allocatable :: merged
         real(DP) :: t
         logical :: lcollision

         t = enc_old%t
         lcollision = enc_old%lcollision
         allocate(merged, mold=enc)
         call merged%setup(0_I8B)
         if (size(lkeep) > 0) call merged%append(enc_old, lsource_mask=lkeep)
         if (size(ladd) > 0) call merged%append(enc, lsource_mask=ladd)
         call enc%setup(merged%nenc)
         if (merged%nenc > 0_I8B) call enc%copy(merged)
         enc%t = t
         enc%lcollision = lcollision

         return
      end subroutine merge_lists


      pure function pair_key(ida, idb) result(key)
         !! author: David A. Minton
         !!
         !! A key for a pair of body ids that does not depend on their order
         implicit none
         integer(I4B), intent(in) :: ida, idb
            !! Ids of the two bodies
         integer(I8B) :: key
            !! Key of the pair

         key = int(min(ida, idb), I8B) * 4294967296_I8B + int(max(ida, idb), I8B)
      end function pair_key


      pure function find_pair(keys, ind, key) result(kold)
         !! author: David A. Minton
         !!
         !! Position in the old encounter list of the pair with this key, or 0 if it was not in the list
         implicit none
         integer(I8B), dimension(:), intent(in) :: keys, ind
            !! Sorted keys of the old list's pairs, and their positions in it
         integer(I8B),               intent(in) :: key
            !! Key of the pair
         integer(I8B) :: kold
            !! Position of the pair in the old list
         integer(I8B) :: lo, hi, mid

         kold = 0_I8B
         lo = 1_I8B
         hi = size(keys, kind=I8B)
         do while (lo <= hi)
            mid = (lo + hi) / 2
            if (keys(mid) == key) then
               kold = ind(mid)
               return
            else if (keys(mid) < key) then
               lo = mid + 1
            else
               hi = mid - 1
            end if
         end do
      end function find_pair
   end subroutine swiftest_util_rearray_pl


   module subroutine swiftest_util_rearray_tp(self, nbody_system, param)
      !! author: David A. Minton
      !!
      !! Clean up the test particle structures to remove discarded bodies
      use symba
      implicit none
      ! Arguments
      class(swiftest_tp),           intent(inout) :: self   !! Swiftest test particle object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param  !! Current run configuration parameters
      ! Internals
      class(swiftest_tp), allocatable :: tmp !! The discarded body list.
      integer(I4B) :: i, ntp, npl
      integer(I8B) :: k, nenc
      integer(I4B), dimension(:), allocatable :: itp_sort
      logical, dimension(:), allocatable :: lmask

      associate(tp => self, pl => nbody_system%pl, cb => nbody_system%cb, pl_adds => nbody_system%pl_adds)

         ntp = tp%nbody
         if (ntp == 0) return
         npl = pl%nbody

         ! Remove the discards and destroy the list, as the nbody_system already tracks tp_discards elsewhere
         allocate(lmask(ntp))
         lmask(1:ntp) = tp%ldiscard(1:ntp)
         if (count(lmask(:)) > 0) then
            allocate(tmp, mold=self)
            call tp%spill(tmp, lspill_list=lmask, ldestructive=.true.)
            call nbody_system%record_tp(tmp)
            ntp = tp%nbody
            call tmp%setup(0, param)
            deallocate(tmp)
            deallocate(lmask)
         end if
         ntp = tp%nbody
         if (ntp == 0) then
            ! There are no more test particles. Reset the encounter list and move on
            if (allocated(nbody_system%pltp_encounter)) call nbody_system%pltp_encounter%setup(0_I8B)
            return
         end if

         ! Test particle membership changed: cached kick accelerations must be recomputed on the next step
         tp%lfirst = .true.

         ! Reset all of the status flags for the remaining bodies
         tp%status(1:ntp) = ACTIVE
         do i = 1, ntp
            call tp%info(i)%set_value(status="ACTIVE")
         end do
         tp%ldiscard(1:ntp) = .false.
         tp%lcollision(1:ntp) = .false.
         tp%lmask(1:ntp) = .true.

         if (allocated(nbody_system%pltp_encounter)) then
            ! Index values may have changed, so re-index the encounter list and drop any encounters with discarded bodies
            nenc = nbody_system%pltp_encounter%nenc
            if (nenc > 0_I8B) then
               ! The test particles are found in their ids sorted once: a search of all of them for each encounter took
               ! a time in proportion to their number times the encounters'
               call util_sort(tp%id(1:ntp), itp_sort)
               do k = 1_I8B, nenc
                  nbody_system%pltp_encounter%index1(k) = findloc(pl%id(1:npl), nbody_system%pltp_encounter%id1(k), dim=1)
                  nbody_system%pltp_encounter%index2(k) = sorted_find(tp%id, itp_sort, ntp, &
                                                                      nbody_system%pltp_encounter%id2(k))
               end do
               if (any(nbody_system%pltp_encounter%index1(1:nenc) == 0) .or. &
                   any(nbody_system%pltp_encounter%index2(1:nenc) == 0)) then
                  if (allocated(lmask)) deallocate(lmask)
                  allocate(lmask(nenc))
                  lmask(:) = (nbody_system%pltp_encounter%index1(1:nenc) /= 0) .and. &
                             (nbody_system%pltp_encounter%index2(1:nenc) /= 0)
                  associate(enc => nbody_system%pltp_encounter, nkeep => int(count(lmask(:)), kind=I8B))
                     if (nkeep > 0_I8B) then
                        enc%index1(1:nkeep) = pack(enc%index1(1:nenc), lmask(:))
                        enc%index2(1:nkeep) = pack(enc%index2(1:nenc), lmask(:))
                        enc%id1(1:nkeep) = pack(enc%id1(1:nenc), lmask(:))
                        enc%id2(1:nkeep) = pack(enc%id2(1:nenc), lmask(:))
                        enc%lvdotr(1:nkeep) = pack(enc%lvdotr(1:nenc), lmask(:))
                        enc%lclosest(1:nkeep) = pack(enc%lclosest(1:nenc), lmask(:))
                        enc%status(1:nkeep) = pack(enc%status(1:nenc), lmask(:))
                        enc%tcollision(1:nkeep) = pack(enc%tcollision(1:nenc), lmask(:))
                        enc%level(1:nkeep) = pack(enc%level(1:nenc), lmask(:))
                        do i = 1, NDIM
                           enc%r1(i, 1:nkeep) = pack(enc%r1(i, 1:nenc), lmask(:))
                           enc%r2(i, 1:nkeep) = pack(enc%r2(i, 1:nenc), lmask(:))
                           enc%v1(i, 1:nkeep) = pack(enc%v1(i, 1:nenc), lmask(:))
                           enc%v2(i, 1:nkeep) = pack(enc%v2(i, 1:nenc), lmask(:))
                        end do
                     end if
                     enc%nenc = nkeep
                  end associate
                  deallocate(lmask)
               end if
            end if
         end if

      end associate

      return
   end subroutine swiftest_util_rearray_tp


   module subroutine swiftest_util_rescale_system(self, param, mscale, dscale, tscale)
      !! author: David A. Minton
      !!
      !! Rescales an nbody system to a new set of units. Inputs are the multipliers on the mass (mscale), distance (dscale), and
      !! time units (tscale). Rescales all united quantities in the nbody_system, as well as the mass conversion factors,
      !! gravitational constant, and Einstein's constant in the parameter object.
      implicit none
      class(swiftest_nbody_system), target, intent(inout) :: self   !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param  !! Current run configuration parameters. Returns with new values of the
                                                            !! scale factors and GU
      real(DP),                     intent(in)    :: mscale !! Scale factor for mass units
      real(DP),                     intent(in)    :: dscale !! Scale factor for distance units
      real(DP),                     intent(in)    :: tscale !! Scale factor for time units
      ! Internals
      real(DP) :: vscale

      param%MU2KG = param%MU2KG * mscale
      param%DU2M = param%DU2M * dscale
      param%TU2S = param%TU2S * tscale

      ! Calculate the G for the nbody_system units
      param%GU = real(GC / (param%DU2M**3 / (param%MU2KG * param%TU2S**2)), DP)

      if (param%lgr) then
         ! Calculate the inverse speed of light in the nbody_system units
         param%inv_c2 = real(einsteinC * param%TU2S / param%DU2M, DP)
         param%inv_c2 = (param%inv_c2)**(-2)
      end if

      vscale = dscale / tscale

      associate(cb => self%cb, pl => self%pl, npl => self%pl%nbody, tp => self%tp, ntp => self%tp%nbody)

         cb%mass = cb%mass / mscale
         cb%Gmass = param%GU * cb%mass
         cb%radius = cb%radius / dscale
         cb%rb(:) = cb%rb(:) / dscale
         cb%vb(:) = cb%vb(:) / vscale
         cb%rot(:) = cb%rot(:) * tscale
         pl%mass(1:npl) = pl%mass(1:npl) / mscale
         pl%Gmass(1:npl) = param%GU * pl%mass(1:npl)
         pl%radius(1:npl) = pl%radius(1:npl) / dscale
         pl%rh(:, 1:npl) = pl%rh(:, 1:npl) / dscale
         pl%vh(:, 1:npl) = pl%vh(:, 1:npl) / vscale
         pl%rb(:, 1:npl) = pl%rb(:, 1:npl) / dscale
         pl%vb(:, 1:npl) = pl%vb(:, 1:npl) / vscale
         pl%rot(:, 1:npl) = pl%rot(:, 1:npl) * tscale

      end associate


      return
   end subroutine swiftest_util_rescale_system


   module subroutine swiftest_util_reset_kinship_pl(self, idx)
      !! author: David A. Minton
      !!
      !! Resets the kinship status of bodies.
      !!
      implicit none
      class(swiftest_pl),         intent(inout) :: self !! SyMBA massive body object
      integer(I4B), dimension(:), intent(in)    :: idx  !! Index array of bodies to reset
      ! Internals
      integer(I4B) :: i, j

      if (size(idx) == 0) return

      self%kin(idx(:))%parent = idx(:)
      self%kin(idx(:))%nchild = 0
      do j = 1, size(idx(:))
         i = idx(j)
         if (allocated(self%kin(i)%child)) deallocate(self%kin(i)%child)
      end do

      return
   end subroutine swiftest_util_reset_kinship_pl


   module subroutine swiftest_util_resize_arr_info(arr, nnew)
      !! author: David A. Minton
      !!
      !! Resizes an array component of particle info type. If nnew == 0, reallocates an allocated array to size 0 and leaves an
      !! unallocated array unallocated.
      implicit none
      ! Arguments
      type(swiftest_particle_info), dimension(:), allocatable, intent(inout) :: arr  !! Array to resize
      integer(I4B),                                         intent(in)    :: nnew !! New size
      ! Internals
      type(swiftest_particle_info), dimension(:), allocatable :: tmp !! Temporary storage array in case the input array is already
                                                                     !! allocated
      integer(I4B) :: nold !! Old size

      if (nnew < 0) return
      if (nnew == 0 .and. .not. allocated(arr)) return

      if (allocated(arr)) then
         nold = size(arr)
      else
         nold = 0
      end if

      if (nnew == nold) return

      allocate(tmp(nnew))
      if (nold > 0 .and. nnew > 0) then
         if (nnew > nold) then
            call swiftest_util_copy_particle_info_arr(arr(1:nold), tmp(1:nold))
         else
            call swiftest_util_copy_particle_info_arr(arr(1:nnew), tmp(1:nnew))
         end if
      end if

      call move_alloc(tmp, arr)

      return
   end subroutine swiftest_util_resize_arr_info


   module subroutine swiftest_util_resize_arr_kin(arr, nnew)
      !! author: David A. Minton
      !!
      !! Resizes an array component of kinship type. If nnew == 0, reallocates an allocated array to size 0 and leaves an
      !! unallocated array unallocated.
      implicit none
      ! Arguments
      type(swiftest_kinship), dimension(:), allocatable, intent(inout) :: arr  !! Array to resize
      integer(I4B),                                      intent(in)    :: nnew !! New size
      ! Internals
      type(swiftest_kinship), dimension(:), allocatable :: tmp !! Temporary storage array in case the input array is already
                                                               !! allocated
      integer(I4B) :: nold !! Old size

      if (nnew < 0) return
      if (nnew == 0 .and. .not. allocated(arr)) return

      if (allocated(arr)) then
         nold = size(arr)
      else
         nold = 0
      end if

      if (nnew == nold) return

      allocate(tmp(nnew))
      if (nold > 0 .and. nnew > 0) then
         if (nnew > nold) then
            tmp(1:nold) = arr(1:nold)
         else
            tmp(1:nnew) = arr(1:nnew)
         end if
      end if
      call move_alloc(tmp, arr)

      return
   end subroutine swiftest_util_resize_arr_kin


   module subroutine swiftest_util_resize_body(self, nnew)
      !! author: David A. Minton
      !!
      !! Checks the current size of a Swiftest body against the requested size and resizes it if it is too small.
      implicit none
      ! Arguments
      class(swiftest_body), intent(inout) :: self  !! Swiftest body object
      integer(I4B),         intent(in)    :: nnew  !! New size neded

      call util_resize(self%info, nnew)
      call util_resize(self%id, nnew)
      call util_resize(self%status, nnew)
      call util_resize(self%lcollision, nnew)
      call util_resize(self%lencounter, nnew)
      call util_resize(self%ldiscard, nnew)
      call util_resize(self%lmask, nnew)
      call util_resize(self%mu, nnew)
      call util_resize(self%rh, nnew)
      call util_resize(self%vh, nnew)
      call util_resize(self%rb, nnew)
      call util_resize(self%vb, nnew)
      call util_resize(self%ah, nnew)
      call util_resize(self%aobl, nnew)
      call util_resize(self%agr, nnew)
      call util_resize(self%ir3h, nnew)
      call util_resize(self%a, nnew)
      call util_resize(self%e, nnew)
      call util_resize(self%inc, nnew)
      call util_resize(self%capom, nnew)
      call util_resize(self%omega, nnew)
      call util_resize(self%capm, nnew)
      self%nbody = count(self%status(1:nnew) /= INACTIVE)

      return
   end subroutine swiftest_util_resize_body


   module subroutine swiftest_util_resize_pl(self, nnew)
      !! author: David A. Minton
      !!
      !! Checks the current size of a Swiftest massive body against the requested size and resizes it if it is too small.
      implicit none
      ! Arguments
      class(swiftest_pl), intent(inout) :: self  !! Swiftest massive body object
      integer(I4B),       intent(in)    :: nnew  !! New size neded

      call swiftest_util_resize_body(self, nnew)

      call util_resize(self%mass, nnew)
      call util_resize(self%Gmass, nnew)
      call util_resize(self%rhill, nnew)
      call util_resize(self%renc, nnew)
      call util_resize(self%radius, nnew)
      call util_resize(self%rbeg, nnew)
      call util_resize(self%rend, nnew)
      call util_resize(self%vbeg, nnew)
      call util_resize(self%density, nnew)
      call util_resize(self%albedo, nnew)
      call util_resize(self%emissivity, nnew)
      call util_resize(self%rot_k, nnew)
      call util_resize(self%gamma, nnew)
      call util_resize(self%heat_capacity, nnew)
      call util_resize(self%luminosity, nnew)
      call util_resize(self%Ip, nnew)
      call util_resize(self%rot, nnew)
      if (allocated(self%attitude)) call util_resize(self%attitude, nnew)
      if (allocated(self%thermal)) call util_resize(self%thermal, nnew)
      call util_resize(self%k2, nnew)
      call util_resize(self%Q, nnew)
      call util_resize(self%tlag, nnew)
      call util_resize(self%kin, nnew)
      call util_resize(self%lmtiny, nnew)
      call util_resize(self%nplenc, nnew)
      call util_resize(self%ntpenc, nnew)



      if (allocated(self%k_plpl)) deallocate(self%k_plpl)

      return
   end subroutine swiftest_util_resize_pl


   module subroutine swiftest_util_resize_tp(self, nnew)
      !! author: David A. Minton
      !!
      !! Checks the current size of a Swiftest test particle against the requested size and resizes it if it is too small.
      implicit none
      ! Arguments
      class(swiftest_tp), intent(inout) :: self  !! Swiftest test particle object
      integer(I4B),       intent(in)    :: nnew  !! New size neded

      call swiftest_util_resize_body(self, nnew)

      call util_resize(self%nplenc, nnew)
      call util_resize(self%isperi, nnew)
      call util_resize(self%peri, nnew)
      call util_resize(self%atp, nnew)
      ! The physical properties exist only when param%ltp_physical is set; util_resize would allocate them otherwise
      if (allocated(self%radius)) call util_resize(self%radius, nnew)
      if (allocated(self%density)) call util_resize(self%density, nnew)
      if (allocated(self%albedo)) call util_resize(self%albedo, nnew)
      if (allocated(self%emissivity)) call util_resize(self%emissivity, nnew)
      if (allocated(self%rot_k)) call util_resize(self%rot_k, nnew)
      if (allocated(self%gamma)) call util_resize(self%gamma, nnew)
      if (allocated(self%heat_capacity)) call util_resize(self%heat_capacity, nnew)
      if (allocated(self%rot)) call util_resize(self%rot, nnew)
      if (allocated(self%thermal)) call util_resize(self%thermal, nnew)
      if (allocated(self%tau_a)) call util_resize(self%tau_a, nnew)

      return
   end subroutine swiftest_util_resize_tp


   module subroutine swiftest_util_save_discard_body(self, ldiscard_mask, nbody_system, snapshot)
      !! author: David A. Minton
      !!
      !! Saves the discarded bodies from a Swiftest body object to a snapshot object
      implicit none
      ! Arguments
      class(swiftest_body), intent(inout) :: self
         !! Swiftest body object
      logical, dimension(:), intent(in) :: ldiscard_mask
         !! Logical mask indicating which elements to discard
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(base_nbody_system), target, intent(inout) :: snapshot
         !! Swiftest nbody system object to store the snapshot of the discard system. Typically this will be something like
         !! nbody_system%collider%before or nbody_system%collider%after
      ! Internals
      class(swiftest_tp), allocatable :: tp_discards
      class(swiftest_pl), allocatable :: pl_discards

      select type(snapshot)
      class is (swiftest_nbody_system)
         select type(self)
         class is (swiftest_tp)
            allocate(tp_discards, mold=self)
            call self%spill(tp_discards, ldiscard_mask, ldestructive=.false.)
            if (allocated(snapshot%tp)) deallocate(snapshot%tp)
            allocate(snapshot%tp, source=tp_discards)
         class is (swiftest_pl)
            allocate(pl_discards, mold=self)
            call self%spill(pl_discards, ldiscard_mask, ldestructive=.false.)
            if (allocated(snapshot%pl)) deallocate(snapshot%pl)
            allocate(snapshot%pl, source=pl_discards)
         end select

         if (nbody_system%collider%impactors%regime == REGIME_CB_IMPACT) then
            if (allocated(snapshot%cb)) deallocate(snapshot%cb)
            allocate(snapshot%cb, source=nbody_system%cb)
         end if
      end select
      return
   end subroutine swiftest_util_save_discard_body


   module subroutine swiftest_util_set_beg_end_pl(self, rbeg, rend, vbeg, tbeg, tend)
      !! author: David A. Minton
      !!
      !! Sets one or more of the values of rbeg, rend, and vbeg. The positions are kept with their times, by which the
      !! forces on the test particles find them (see swiftest_util_r_at_pl).
      implicit none
      ! Arguments
      class(swiftest_pl),       intent(inout)          :: self !! Swiftest massive body object
      real(DP), dimension(:,:), intent(in),   optional :: rbeg
         !! Positions at the beginning of the step
      real(DP), dimension(:,:), intent(in),   optional :: rend
         !! Positions at the end of the step
      real(DP), dimension(:,:), intent(in),   optional :: vbeg
         !! Velocities at the beginning of the step
      real(DP),                 intent(in),   optional :: tbeg
         !! Time of rbeg
      real(DP),                 intent(in),   optional :: tend
         !! Time of rend

      if ((present(rbeg) .neqv. present(tbeg)) .or. (present(rend) .neqv. present(tend))) then
         write(*,*) "swiftest_util_set_beg_end_pl: rbeg and rend must be given with their times tbeg and tend"
         call base_util_exit(FAILURE)
      end if
      ! The arrays are reused when their shape is unchanged: this is called several times every step.
      if (present(rbeg)) then
         call set_one(self%rbeg, rbeg)
         self%tbeg = tbeg
      end if
      if (present(rend)) then
         call set_one(self%rend, rend)
         self%tend = tend
      end if
      if (present(vbeg)) call set_one(self%vbeg, vbeg)

      return

   contains

      subroutine set_one(dest, src)
         !! author: David A. Minton
         !!
         !! Copies src into dest, reallocating dest only if its shape differs.
         implicit none
         real(DP), dimension(:,:), allocatable, intent(inout) :: dest
            !! Array to set
         real(DP), dimension(:,:),              intent(in)    :: src
            !! Values to copy
         integer(I4B) :: i, j

         if (allocated(dest)) then
            if ((size(dest, 1) /= size(src, 1)) .or. (size(dest, 2) /= size(src, 2))) deallocate(dest)
         end if
         if (.not. allocated(dest)) allocate(dest, mold=src)
         ! Element by element: an array assignment goes through a temporary, as src might alias dest
         do j = 1, size(src, 2)
            do i = 1, size(src, 1)
               dest(i, j) = src(i, j)
            end do
         end do
      end subroutine set_one

   end subroutine swiftest_util_set_beg_end_pl


   pure module function swiftest_util_nsteps(t0, tstop, dt) result(n)
      !! author: David A. Minton
      !!
      !! The number of steps dt on a grid from t0 of which the last reaches tstop, or passes it when tstop is not on the
      !! grid, rounding aside
      implicit none
      ! Arguments
      real(DP), intent(in) :: t0    !! Time of the grid's origin
      real(DP), intent(in) :: tstop !! Time to reach
      real(DP), intent(in) :: dt    !! Step
      ! Result
      integer(I8B)         :: n     !! Number of steps

      n = ceiling((tstop - t0) / dt - 1e-9_DP, kind=I8B)
   end function swiftest_util_nsteps


   module function swiftest_util_r_at_pl(self, t) result(r)
      !! author: David A. Minton
      !!
      !! Heliocentric positions of the massive bodies at time t, for the forces on the test particles: rbeg or rend if t is
      !! the time of either (the ends of the step or substep being taken), otherwise the current positions, which an
      !! integrator that moves all the bodies together has at t. The result points into the massive bodies, so the actual
      !! argument must have the target attribute.
      implicit none
      ! Arguments
      class(swiftest_pl), target, intent(in) :: self
         !! Swiftest massive body object
      real(DP),                   intent(in) :: t
         !! Time
      ! Result
      real(DP), dimension(:,:), pointer      :: r
         !! Heliocentric positions of the massive bodies at time t

      if (allocated(self%rbeg) .and. (t == self%tbeg)) then
         r => self%rbeg
      else if (allocated(self%rend) .and. (t == self%tend)) then
         r => self%rend
      else
         r => self%rh
      end if

      return
   end function swiftest_util_r_at_pl


   module subroutine swiftest_util_set_ir3h(self)
      !! author: David A. Minton
      !!
      !! Sets the inverse heliocentric radius term (1/rh**3) for all bodies in a structure
      implicit none
      ! Arguments
      class(swiftest_body),         intent(inout) :: self !! Swiftest generic body object
      ! Internals
      integer(I4B) :: i
      real(DP) :: r2, irh

      if (self%nbody > 0) then

         do i = 1, self%nbody
            r2 = dot_product(self%rh(:, i), self%rh(:, i))
            irh = 1.0_DP / sqrt(r2)
            self%ir3h(i) = irh / r2
         end do
      end if

      return
   end subroutine swiftest_util_set_ir3h


   module subroutine swiftest_util_set_msys(self)
      !! author: David A. Minton
      !!
      !! Sets the value of msys and the vector mass quantities based on the total mass of the nbody_system
      implicit none
      ! Arguments
      class(swiftest_nbody_system),  target, intent(inout) :: self    !! Swiftest nobdy nbody_system object

      self%Gmtot = self%cb%Gmass
      if (self%pl%nbody > 0) self%Gmtot = self%Gmtot + sum(self%pl%Gmass(1:self%pl%nbody), &
                                                           self%pl%status(1:self%pl%nbody) /= INACTIVE)

      return
   end subroutine swiftest_util_set_msys


   module subroutine swiftest_util_set_mu_pl(self, cb)
      !! author: David A. Minton
      !!
      !! Computes G * (M + m) for each massive body
      implicit none
      ! Arguments
      class(swiftest_pl),           intent(inout) :: self !! Swiftest massive body object
      class(swiftest_cb),           intent(inout) :: cb   !! Swiftest central body object

      if (self%nbody > 0) self%mu(1:self%nbody) = cb%Gmass + self%Gmass(1:self%nbody)

      return
   end subroutine swiftest_util_set_mu_pl


   module subroutine swiftest_util_set_mu_tp(self, cb)
      !! author: David A. Minton
      !!
      !! Converts certain scalar values to arrays so that they can be used in elemental functions
      implicit none
      ! Arguments
      class(swiftest_tp),           intent(inout) :: self !! Swiftest test particle object
      class(swiftest_cb),           intent(inout) :: cb   !! Swiftest central body object

      if (self%nbody == 0) return
      self%mu(1:self%nbody) = cb%Gmass

      return
   end subroutine swiftest_util_set_mu_tp


   module subroutine swiftest_util_set_particle_info(self, name, particle_type, status, origin_type, origin_time, collision_id, &
                                            origin_rh, origin_vh, discard_time, discard_rh, discard_vh, discard_body_id, &
                                            parent_id, discard_collision_id)
      !! author: David A. Minton
      !!
      !! Sets one or more values of the particle information metadata object
      implicit none
      ! Arguments
      class(swiftest_particle_info), intent(inout)           :: self !! Particle information object
      character(len=*),              intent(in),    optional :: name            !! Non-unique name
      character(len=*),              intent(in),    optional :: particle_type   !! String containing a description of the particle
                                                                                !!  type (Central Body, Massive Body, Test Particle)
      character(len=*),              intent(in),    optional :: status          !! Particle status description: ACTIVE, MERGED,
                                                                                !!  FRAGMENTED, etc.
      character(len=*),              intent(in),    optional :: origin_type     !! String containing a description of the origin of
                                                                                !!  the particle (e.g. Initial Conditions,
                                                                                !!  Supercatastrophic, Disruption, etc.)
      real(DP),                      intent(in),    optional :: origin_time     !! The time of the particle's formation
      integer(I4B),                  intent(in),    optional :: collision_id    !! The ID fo the collision that formed the particle
      real(DP), dimension(:),        intent(in),    optional :: origin_rh       !! The heliocentric distance vector at the time of
                                                                                !!  the particle's formation
      real(DP), dimension(:),        intent(in),    optional :: origin_vh       !! The heliocentric velocity vector at the time of
                                                                                !!  the particle's formation
      real(DP),                      intent(in),    optional :: discard_time    !! The time of the particle's discard
      real(DP), dimension(:),        intent(in),    optional :: discard_rh      !! The heliocentric distance vector at the time of
                                                                                !!  the particle's discard
      real(DP), dimension(:),        intent(in),    optional :: discard_vh      !! The heliocentric velocity vector at the time of
                                                                                !! the particle's discard
      integer(I4B),                  intent(in),    optional :: discard_body_id !! The id of the other body involved in the discard
                                                                                !! (-1 if no other body involved)
      integer(I4B),                  intent(in),    optional :: parent_id       !! The id of the parent body (-1 for initial cond)
      integer(I4B),                  intent(in),    optional :: discard_collision_id !! Collision id that discarded this body
      ! Strings are assigned, which keeps their first NAMELEN characters, and then cut at the first NUL character and
      ! left-justified. This stores what a formatted write with an A edit descriptor of width NAMELEN followed by the same
      ! clean-up did, without the cost of formatted I/O, which dominated copying the information of many bodies

      if (present(name)) then
         self%name = name
         call swiftest_io_remove_nul_char(self%name)
      end if
      if (present(particle_type)) then
         self%particle_type = particle_type
         call swiftest_io_remove_nul_char(self%particle_type)
      end if
      if (present(status)) then
         self%status = status
         call swiftest_io_remove_nul_char(self%status)
      end if
      if (present(origin_type)) then
         self%origin_type = origin_type
         call swiftest_io_remove_nul_char(self%origin_type)
      end if
      if (present(origin_time)) then
         self%origin_time = origin_time
      end if
      if (present(collision_id)) then
         self%collision_id = collision_id
      end if
      if (present(origin_rh)) then
         self%origin_rh(:) = origin_rh(:)
      end if
      if (present(origin_vh)) then
         self%origin_vh(:) = origin_vh(:)
      end if
      if (present(discard_time)) then
         self%discard_time = discard_time
      end if
      if (present(discard_rh)) then
         self%discard_rh(:) = discard_rh(:)
      end if
      if (present(discard_vh)) then
         self%discard_vh(:) = discard_vh(:)
      end if
      if (present(discard_body_id)) then
         self%discard_body_id = discard_body_id
      end if
      if (present(parent_id)) then
         self%parent_id = parent_id
      end if
      if (present(discard_collision_id)) then
         self%discard_collision_id = discard_collision_id
      end if

      return
   end subroutine swiftest_util_set_particle_info


   module subroutine swiftest_util_dealloc_body_registry(self)
      !! author: David A. Minton
      !!
      !! Deallocates all allocatables of the body registry and resets its counts to zero.
      implicit none
      class(swiftest_body_registry), intent(inout) :: self !! Body registry

      self%n = 0
      self%cap = 0
      if (allocated(self%id)) deallocate(self%id)
      if (allocated(self%info)) deallocate(self%info)
      if (allocated(self%albedo)) deallocate(self%albedo)
      if (allocated(self%emissivity)) deallocate(self%emissivity)
      if (allocated(self%rot_k)) deallocate(self%rot_k)
      if (allocated(self%gamma)) deallocate(self%gamma)
      if (allocated(self%heat_capacity)) deallocate(self%heat_capacity)
      if (allocated(self%luminosity)) deallocate(self%luminosity)
      if (allocated(self%k2)) deallocate(self%k2)
      if (allocated(self%Q)) deallocate(self%Q)
      if (allocated(self%tlag)) deallocate(self%tlag)
      if (allocated(self%hslot)) deallocate(self%hslot)
   end subroutine swiftest_util_dealloc_body_registry


   pure function sorted_find(ids, ind, n, id) result(idx)
      !! author: David A. Minton
      !!
      !! Position of an id among the first n ids, by bisection in their sort index ind (0 if it is not there)
      implicit none
      integer(I4B), dimension(:), intent(in) :: ids, ind
         !! Ids and their sort index
      integer(I4B), intent(in) :: n, id
         !! Number of ids, and the id to find
      integer(I4B) :: idx
      integer(I4B) :: lo, hi, mid

      idx = 0
      lo = 1
      hi = n
      do while (lo <= hi)
         mid = lo + (hi - lo) / 2
         if (ids(ind(mid)) < id) then
            lo = mid + 1
         else if (ids(ind(mid)) > id) then
            hi = mid - 1
         else
            idx = ind(mid)
            return
         end if
      end do
   end function sorted_find


   pure function registry_hash(id, nslot) result(h)
      !! author: David A. Minton
      !!
      !! Starting slot of an id in a registry hash index of nslot (a power of two) slots: Knuth's multiplicative hash
      implicit none
      integer(I4B), intent(in) :: id, nslot
      integer(I4B) :: h

      h = int(iand(int(id, I8B) * 2654435761_I8B, int(nslot - 1, I8B)), I4B) + 1
   end function registry_hash


   pure module function swiftest_util_find_body_registry(self, id) result(idx)
      !! author: David A. Minton
      !!
      !! Row of a body in the registry, or 0 if it is not there, from the hash index (a search of the ids took a time in
      !! proportion to the registry's size, and so recording a million test particles took hours).
      implicit none
      class(swiftest_body_registry), intent(in) :: self
         !! Body registry
      integer(I4B),                  intent(in) :: id
         !! Id of the body
      integer(I4B) :: idx
         !! Row of the body in the registry, or 0 if it is not there
      integer(I4B) :: h, nslot

      idx = 0
      if (self%n == 0 .or. .not. allocated(self%hslot)) return
      nslot = size(self%hslot)
      h = registry_hash(id, nslot)
      do
         if (self%hslot(h) == 0) return
         if (self%id(self%hslot(h)) == id) then
            idx = self%hslot(h)
            return
         end if
         h = iand(h, nslot - 1) + 1
      end do
   end function swiftest_util_find_body_registry


   subroutine registry_index(self, row)
      !! author: David A. Minton
      !!
      !! Adds a row to the registry's hash index, rebuilding the index with twice the slots when it is half full
      implicit none
      class(swiftest_body_registry), intent(inout) :: self
         !! Body registry
      integer(I4B),                  intent(in)    :: row
         !! Row to add (the rows before it are in the index)
      integer(I4B) :: nslot, h, i

      if (.not. allocated(self%hslot)) then
         nslot = 64
      else if (2 * row > size(self%hslot)) then
         nslot = 2 * size(self%hslot)
      else
         nslot = 0
      end if
      if (nslot > 0) then
         if (allocated(self%hslot)) deallocate(self%hslot)
         allocate(self%hslot(nslot))
         self%hslot(:) = 0
         do i = 1, row - 1
            h = registry_hash(self%id(i), nslot)
            do while (self%hslot(h) /= 0)
               h = iand(h, nslot - 1) + 1
            end do
            self%hslot(h) = i
         end do
      end if
      nslot = size(self%hslot)
      h = registry_hash(self%id(row), nslot)
      do while (self%hslot(h) /= 0)
         h = iand(h, nslot - 1) + 1
      end do
      self%hslot(h) = row
   end subroutine registry_index


   module subroutine swiftest_util_upsert_body_registry(self, id, info, albedo, emissivity, rot_k, gamma, k2, Q, tlag, &
                                                        luminosity, heat_capacity)
      !! author: David A. Minton
      !!
      !! Inserts a body into the registry, or updates it if its id is already there, growing the
      !! registry as needed.
      implicit none
      ! Arguments
      class(swiftest_body_registry), intent(inout) :: self
         !! Body registry
      integer(I4B),                  intent(in)    :: id
         !! Id of the body
      class(swiftest_particle_info), intent(in)    :: info
         !! Particle information of the body
      real(DP), optional,            intent(in)    :: albedo
         !! Bond albedo of the body
      real(DP), optional,            intent(in)    :: emissivity
         !! Emissivity of the body for Yarkovsky calculations
      real(DP), optional,            intent(in)    :: rot_k
         !! Rotation-rate constant of the body for Yarkovsky calculations
      real(DP), optional,            intent(in)    :: gamma
         !! Thermal inertia of the body for Yarkovsky calculations
      real(DP), optional,            intent(in)    :: k2
         !! Tidal Love number of the body
      real(DP), optional,            intent(in)    :: Q
         !! Tidal quality factor of the body
      real(DP), optional,            intent(in)    :: tlag
         !! Tidal time lag of the body in simulation time units
      real(DP), optional,            intent(in)    :: luminosity
         !! Luminosity of the body
      real(DP), optional,            intent(in)    :: heat_capacity
         !! Specific heat capacity of the body for the Yarkovsky thermal model
      ! Internals
      integer(I4B) :: idx, new_cap, i
      integer(I4B),                 dimension(:), allocatable :: id_tmp
      type(swiftest_particle_info), dimension(:), allocatable :: info_tmp
      real(DP),                     dimension(:), allocatable :: r_tmp

      idx = self%find(id)

      if (idx == 0) then
         if (self%n >= self%cap) then
            new_cap = max(64_I4B, 2_I4B * self%cap)
            allocate(id_tmp(new_cap))
            id_tmp = -1_I4B
            if (self%n > 0) id_tmp(1:self%n) = self%id(1:self%n)
            call move_alloc(id_tmp, self%id)

            allocate(info_tmp(new_cap))
            do i = 1, self%n
               call info_tmp(i)%copy(self%info(i))
            end do
            call move_alloc(info_tmp, self%info)

            allocate(r_tmp(new_cap)); r_tmp = 0.0_DP
            if (self%n > 0) r_tmp(1:self%n) = self%albedo(1:self%n)
            call move_alloc(r_tmp, self%albedo)

            allocate(r_tmp(new_cap)); r_tmp = 0.0_DP
            if (self%n > 0) r_tmp(1:self%n) = self%emissivity(1:self%n)
            call move_alloc(r_tmp, self%emissivity)

            allocate(r_tmp(new_cap)); r_tmp = 0.0_DP
            if (self%n > 0) r_tmp(1:self%n) = self%luminosity(1:self%n)
            call move_alloc(r_tmp, self%luminosity)

            allocate(r_tmp(new_cap)); r_tmp = 0.0_DP
            if (self%n > 0) r_tmp(1:self%n) = self%rot_k(1:self%n)
            call move_alloc(r_tmp, self%rot_k)

            allocate(r_tmp(new_cap)); r_tmp = 0.0_DP
            if (self%n > 0) r_tmp(1:self%n) = self%gamma(1:self%n)
            call move_alloc(r_tmp, self%gamma)

            allocate(r_tmp(new_cap)); r_tmp = 0.0_DP
            if (self%n > 0) r_tmp(1:self%n) = self%heat_capacity(1:self%n)
            call move_alloc(r_tmp, self%heat_capacity)

            allocate(r_tmp(new_cap)); r_tmp = 0.0_DP
            if (self%n > 0) r_tmp(1:self%n) = self%k2(1:self%n)
            call move_alloc(r_tmp, self%k2)

            allocate(r_tmp(new_cap)); r_tmp = 0.0_DP
            if (self%n > 0) r_tmp(1:self%n) = self%Q(1:self%n)
            call move_alloc(r_tmp, self%Q)

            allocate(r_tmp(new_cap)); r_tmp = 0.0_DP
            if (self%n > 0) r_tmp(1:self%n) = self%tlag(1:self%n)
            call move_alloc(r_tmp, self%tlag)

            self%cap = new_cap
         end if
         self%n = self%n + 1
         idx = self%n
         self%id(idx) = id
         call registry_index(self, idx)
      end if

      call self%info(idx)%copy(info)
      if (present(albedo))     self%albedo(idx)     = albedo
      if (present(emissivity)) self%emissivity(idx) = emissivity
      if (present(rot_k))      self%rot_k(idx)      = rot_k
      if (present(gamma))      self%gamma(idx)      = gamma
      if (present(heat_capacity)) self%heat_capacity(idx) = heat_capacity
      if (present(luminosity)) self%luminosity(idx) = luminosity
      if (present(k2))         self%k2(idx)         = k2
      if (present(Q))          self%Q(idx)          = Q
      if (present(tlag))       self%tlag(idx)       = tlag
   end subroutine swiftest_util_upsert_body_registry


   module subroutine swiftest_util_record_cb_system(self, param)
      !! author: David A. Minton
      !!
      !! Records the central body, with its tidal properties when tides are on, in the body registry.
      implicit none
      class(swiftest_nbody_system), target, intent(inout) :: self !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param !! Current run configuration parameters

      if (.not. allocated(self%cb)) return
      if (.not. allocated(self%cb%info)) return
      if (param%ltides) then
         call self%body_registry%upsert(self%cb%id, self%cb%info, k2=self%cb%k2, Q=self%cb%Q, tlag=self%cb%tlag, &
                                        luminosity=self%cb%luminosity)
      else
         call self%body_registry%upsert(self%cb%id, self%cb%info, luminosity=self%cb%luminosity)
      end if
   end subroutine swiftest_util_record_cb_system


   module subroutine swiftest_util_record_pl_system(self, pl, param)
      !! author: David A. Minton
      !!
      !! Records the massive bodies, with their Yarkovsky and tidal properties when those forces are on, in the
      !! body registry.
      implicit none
      class(swiftest_nbody_system), target, intent(inout) :: self !! Swiftest nbody system object
      class(swiftest_pl),           intent(in)    :: pl !! Swiftest massive body object to record
      class(swiftest_parameters),   intent(in)    :: param !! Current run configuration parameters
      integer(I4B) :: i
      real(DP) :: alb, emis, rk, gam, cp, k2v, qv, tlagv, lumv

      if (pl%nbody <= 0) return
      do i = 1, pl%nbody
         alb = 0.0_DP; emis = 0.0_DP; rk = 0.0_DP; gam = 0.0_DP; k2v = 0.0_DP; qv = 0.0_DP; tlagv = 0.0_DP
         lumv = 0.0_DP; cp = 0.0_DP
         if (allocated(pl%luminosity)) lumv = pl%luminosity(i)
         if (param%lthermal_pl) then
            if (allocated(pl%albedo))     alb  = pl%albedo(i)
            if (allocated(pl%emissivity)) emis = pl%emissivity(i)
            if (allocated(pl%rot_k))      rk   = pl%rot_k(i)
            if (allocated(pl%gamma))      gam  = pl%gamma(i)
            if (allocated(pl%heat_capacity)) cp = pl%heat_capacity(i)
         end if
         if (param%ltides) then
            if (allocated(pl%k2)) k2v = pl%k2(i)
            if (allocated(pl%Q))  qv  = pl%Q(i)
            if (allocated(pl%tlag)) tlagv = pl%tlag(i)
         end if
         call self%body_registry%upsert(pl%id(i), pl%info(i), &
                                        albedo=alb, emissivity=emis, rot_k=rk, gamma=gam, k2=k2v, Q=qv, tlag=tlagv, &
                                        luminosity=lumv, heat_capacity=cp)
      end do
   end subroutine swiftest_util_record_pl_system


   module subroutine swiftest_util_record_tp_system(self, tp)
      !! author: David A. Minton
      !!
      !! Records the test particles in the body registry.
      implicit none
      class(swiftest_nbody_system), target, intent(inout) :: self !! Swiftest nbody system object
      class(swiftest_tp),           intent(in)    :: tp !! Swiftest test particle object to record
      integer(I4B) :: i

      if (tp%nbody <= 0) return
      do i = 1, tp%nbody
         if (allocated(tp%albedo)) then
            ! Thermal properties of test particles with physical properties (#218)
            call self%body_registry%upsert(tp%id(i), tp%info(i), albedo=tp%albedo(i), emissivity=tp%emissivity(i), &
                                           rot_k=tp%rot_k(i), gamma=tp%gamma(i), &
                                           heat_capacity=tp%heat_capacity(i))
         else
            call self%body_registry%upsert(tp%id(i), tp%info(i))
         end if
      end do
   end subroutine swiftest_util_record_tp_system


   module subroutine swiftest_util_set_renc_I4B(self, scale)
      !! author: David A. Minton
      !!
      !! Sets the critical radius for encounter given an input scale factor
      !!
      implicit none
      ! Arguments
      class(swiftest_pl), intent(inout) :: self !! Swiftest massive body object
      integer(I4B),       intent(in)    :: scale !! Input scale factor (multiplier of Hill's sphere size)

      associate(pl => self, npl => self%nbody)
         pl%renc(1:npl) = pl%rhill(1:npl) * scale
      end associate

      return
   end subroutine swiftest_util_set_renc_I4B


   module subroutine swiftest_util_set_renc_DP(self, scale)
      !! author: David A. Minton
      !!
      !! Sets the critical radius for encounter given an input scale factor
      !!
      implicit none
      ! Arguments
      class(swiftest_pl), intent(inout) :: self !! Swiftest massive body object
      real(DP),           intent(in)    :: scale !! Input scale factor (multiplier of Hill's sphere size)

      associate(pl => self, npl => self%nbody)
         pl%renc(1:npl) = pl%rhill(1:npl) * scale
      end associate

      return
   end subroutine swiftest_util_set_renc_DP


   module subroutine swiftest_util_set_rhill(self, cb)
      !! author: David A. Minton
      !!
      !! Sets the value of the Hill's radius
      implicit none
      ! Arguments
      class(swiftest_pl), intent(inout) :: self !! Swiftest massive body object
      class(swiftest_cb), intent(inout) :: cb   !! Swiftest central body object

      if (self%nbody == 0) return
      if (cb%Gmass <= tiny(1.0_DP)) return

      call self%xv2el(cb)
      where(self%e(1:self%nbody) < 1.0_DP)
         self%rhill(1:self%nbody) = self%a(1:self%nbody) * (self%Gmass(1:self%nbody) / cb%Gmass / 3)**THIRD
      elsewhere
         self%rhill(1:self%nbody) = (.mag.self%rh(:, 1:self%nbody)) * (self%Gmass(1:self%nbody) / cb%Gmass / 3)**THIRD
      end where

      return
   end subroutine swiftest_util_set_rhill


   module subroutine swiftest_util_set_rhill_approximate(self, cb)
      !! author: David A. Minton
      !!
      !! Sets the approximate value of the Hill's radius using the heliocentric radius instead of computing the semimajor axis
      implicit none
      ! Arguments
      class(swiftest_pl), intent(inout) :: self !! Swiftest massive body object
      class(swiftest_cb), intent(inout) :: cb   !! Swiftest central body object
      ! Internals
      real(DP), dimension(:), allocatable :: rh

      if (self%nbody == 0) return

      rh = .mag. self%rh(:, 1:self%nbody)
      self%rhill(1:self%nbody) = rh(1:self%nbody) * (self%Gmass(1:self%nbody) / cb%Gmass / 3)**THIRD

      return
   end subroutine swiftest_util_set_rhill_approximate

   module subroutine swiftest_util_setup_construct_system(nbody_system, param)
      !! author: David A. Minton
      !!
      !! Constructor for a Swiftest nbody system. Creates the nbody system object based on the user-input integrator
      !!
      implicit none
      ! Arguments
      class(swiftest_nbody_system), allocatable, target, intent(inout) :: nbody_system
         !! Swiftest nbody_system object
      class(swiftest_parameters),                intent(inout) :: param
         !! Current run configuration parameters
      ! Internals
      logical :: lhandled
      integer(I4B) :: i
      type(ringmoons_addon) :: rm_mold

      ! An extension may build the system itself (see swiftest_extension.f90)
      call swiftest_extension_construct_system(nbody_system, param, lhandled)
      if (.not. lhandled) call construct_integrator_system()

      ! Ringmoons rides on the system (SyMBA, an extension's system built on it, or IAS15), after any add-on its factory
      ! made
      if (param%lringmoons) call nbody_system%append_addon(rm_mold)

      ! The add-ons get ready before any body is read in
      if (allocated(nbody_system%addons)) then
         do i = 1, size(nbody_system%addons)
            call nbody_system%addons(i)%item%setup(nbody_system, param)
         end do
      end if

      nbody_system%lfirst_io = .true.
      nbody_system%lfirst_peri = .true.

      allocate(swiftest_particle_info :: nbody_system%cb%info)

      nbody_system%t = param%tstart

      return

   contains

      subroutine construct_integrator_system()
         !! Allocates the system and its bodies with the classes of the run's integrator
         select case(param%integrator)
          case (INT_HELIO)
            allocate(helio_nbody_system :: nbody_system)
            select type(nbody_system)
            class is (helio_nbody_system)
               allocate(helio_cb :: nbody_system%cb)
               allocate(helio_pl :: nbody_system%pl)
               allocate(helio_tp :: nbody_system%tp)
               allocate(helio_pl :: nbody_system%pl_discards)
               allocate(helio_tp :: nbody_system%tp_discards)
            end select
            param%collision_model = "MERGE"
         case (INT_IAS15)
            allocate(ias15_nbody_system :: nbody_system)
            select type(nbody_system)
            class is (ias15_nbody_system)
               allocate(ias15_cb :: nbody_system%cb)
               allocate(ias15_pl :: nbody_system%pl)
               allocate(ias15_tp :: nbody_system%tp)
               allocate(ias15_pl :: nbody_system%pl_discards)
               allocate(ias15_tp :: nbody_system%tp_discards)
               ! IAS15 resolves its sub-steps finely enough to find collisions between bodies (see ias15_collision_check)
               allocate(ias15_pl :: nbody_system%pl_adds)
               allocate(collision_list_pltp :: nbody_system%pltp_encounter)
               allocate(collision_list_plpl :: nbody_system%plpl_encounter)
               allocate(collision_list_plpl :: nbody_system%plpl_collision)
               allocate(collision_list_pltp :: nbody_system%pltp_collision)
            end select
         case (INT_TU4)
            allocate(tu4_nbody_system :: nbody_system)
            select type(nbody_system)
            class is (tu4_nbody_system)
               allocate(tu4_cb :: nbody_system%cb)
               allocate(tu4_pl :: nbody_system%pl)
               allocate(tu4_tp :: nbody_system%tp)
               allocate(tu4_pl :: nbody_system%pl_discards)
               allocate(tu4_tp :: nbody_system%tp_discards)
            end select
            param%collision_model = "MERGE"
         case (INT_WHM)
            allocate(whm_nbody_system :: nbody_system)
            select type(nbody_system)
            class is (whm_nbody_system)
               allocate(whm_cb :: nbody_system%cb)
               allocate(whm_pl :: nbody_system%pl)
               allocate(whm_tp :: nbody_system%tp)
               allocate(whm_pl :: nbody_system%pl_discards)
               allocate(whm_tp :: nbody_system%tp_discards)
            end select
            param%collision_model = "MERGE"
         case (INT_RMVS)
            allocate(rmvs_nbody_system :: nbody_system)
            select type(nbody_system)
            class is (rmvs_nbody_system)
               allocate(rmvs_cb :: nbody_system%cb)
               allocate(rmvs_pl :: nbody_system%pl)
               allocate(rmvs_tp :: nbody_system%tp)
               allocate(rmvs_pl :: nbody_system%pl_discards)
               allocate(rmvs_tp :: nbody_system%tp_discards)
            end select
            param%collision_model = "MERGE"
         case (INT_SYMBA)
            allocate(symba_nbody_system :: nbody_system)
            select type(nbody_system)
            class is (symba_nbody_system)
               allocate(symba_cb :: nbody_system%cb)
               allocate(symba_pl :: nbody_system%pl)
               allocate(symba_tp :: nbody_system%tp)

               allocate(symba_tp :: nbody_system%tp_discards)
               allocate(symba_pl :: nbody_system%pl_adds)
               allocate(symba_pl :: nbody_system%pl_discards)

               allocate(symba_list_pltp     :: nbody_system%pltp_encounter)
               allocate(symba_list_plpl     :: nbody_system%plpl_encounter)
               allocate(collision_list_plpl :: nbody_system%plpl_collision)
               allocate(collision_list_pltp :: nbody_system%pltp_collision)
            end select
         case default
            write(*,*) 'Unkown integrator', param%integrator
            call base_util_exit(FAILURE, param%display_unit)
         end select
         return
      end subroutine construct_integrator_system
   end subroutine swiftest_util_setup_construct_system


   module subroutine swiftest_util_setup_initialize_particle_info_system(self, param)
      !! author: David A. Minton
      !!
      !! Setup up particle information metadata from initial conditions
      !
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: self  !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param !! Current run configuration parameters
      ! Internals
      integer(I4B) :: i

      associate(pl => self%pl, npl => self%pl%nbody, tp => self%tp, ntp => self%tp%nbody)

         if (.not. allocated(self%cb%info)) allocate(swiftest_particle_info :: self%cb%info)

         call self%cb%info%set_value(particle_type=CB_TYPE_NAME, status="ACTIVE", origin_type="Initial conditions", &
                                origin_time=param%t0, origin_rh=[0.0_DP, 0.0_DP, 0.0_DP], origin_vh=[0.0_DP, 0.0_DP, 0.0_DP], &
                                collision_id=0)
         do i = 1, self%pl%nbody
            call pl%info(i)%set_value(particle_type=PL_TYPE_NAME, status="ACTIVE", origin_type="Initial conditions", &
                                       origin_time=param%t0, origin_rh=self%pl%rh(:, i), origin_vh=self%pl%vh(:, i), &
                                       collision_id=0)
         end do
         do i = 1, self%tp%nbody
            call tp%info(i)%set_value(particle_type=TP_TYPE_NAME, status="ACTIVE", origin_type="Initial conditions", &
                                      origin_time=param%t0, origin_rh=self%tp%rh(:, i), origin_vh=self%tp%vh(:, i), &
                                      collision_id=0)
         end do

      end associate

      return
   end subroutine swiftest_util_setup_initialize_particle_info_system


   module subroutine swiftest_util_setup_initialize_system(self, system_history, param)
      !! author: David A. Minton
      !!
      !! Wrapper method to initialize a basic Swiftest nbody system from files
      !!
      implicit none
      ! Arguments
      class(swiftest_nbody_system),              target, intent(inout) :: self           !! Swiftest nbody_system object
      class(swiftest_storage),      allocatable, intent(inout) :: system_history !! Stores the system history between output dumps
      class(swiftest_parameters),                intent(inout) :: param          !! Current run configuration parameters
      ! Internals
      type(encounter_storage)  :: encounter_history
      type(collision_storage)  :: collision_history

      call encounter_history%setup(4096)
      call collision_history%setup(4096)

      if (allocated(system_history)) then
         call system_history%dealloc()
         deallocate(system_history)
      end if
      allocate(swiftest_storage :: system_history)
      ! It grows as frames are buffered (see swiftest_driver_dump_due)
      call system_history%setup(max(param%dump_cadence, 64))

      ! Ledger entries must exist before restart values are read and before the output schema is built
      call self%register_ledger_entries(param)

      associate(nbody_system => self, cb => self%cb, pl => self%pl, tp => self%tp)
         call nbody_system%read_in(param)
         ! ASCII input gives each body a radius, not a density, so the density follows from the two (the Arrow reader
         ! does the same where no density was saved). Without this it would keep the placeholder set up with the body,
         ! and an operator that keeps the density fixed while the mass changes (Ringmoons) would give the body a new radius
         if (param%in_type == "ASCII") then
            if (cb%radius > 0.0_DP) cb%density = cb%mass / (4.0_DP / 3.0_DP * PI * cb%radius**3)
            if (param%lclose .and. allocated(pl%radius) .and. (pl%nbody > 0)) then
               where (pl%radius(1:pl%nbody) > 0.0_DP)
                  pl%density(1:pl%nbody) = pl%mass(1:pl%nbody) / (4.0_DP / 3.0_DP * PI * pl%radius(1:pl%nbody)**3)
               end where
            end if
         end if
         call nbody_system%validate_ids(param)
         call nbody_system%set_msys()
         call pl%set_mu(cb)
         call tp%set_mu(cb)
         if (param%in_form == "EL" .and. param%in_type == "ASCII") then
            call pl%el2xv(cb)
            call tp%el2xv(cb)
         end if
         call pl%flatten(param)
         if (.not.param%lrhill_present) call pl%set_rhill(cb)
         pl%lfirst = .true.
         tp%lfirst = .true.

         if (.not.param%lrestart) then
            call nbody_system%init_particle_info(param)
         end if

         call nbody_system%record_cb(param)
         call nbody_system%record_pl(pl, param)
         call nbody_system%record_tp(tp)

         allocate(collision_basic :: nbody_system%collider)
         call nbody_system%collider%setup(nbody_system, param)

         if (param%lenc_save_trajectory .or. param%lenc_save_closest) then
            allocate(nbody_system%encounter_history, source=encounter_history)
         end if
         allocate(nbody_system%collision_history, source=collision_history)
         call swiftest_arrow_initialize_output(nbody_system, system_history, param)

      end associate

      return
   end subroutine swiftest_util_setup_initialize_system


   module subroutine swiftest_util_setup_body(self, n, param)
      !! author: David A. Minton
      !!
      !! Constructor for base Swiftest particle class. Allocates space for all particles and
      !! initializes all components with a value.
      implicit none
      ! Arguments
      class(swiftest_body),       intent(inout) :: self  !! Swiftest generic body object
      integer(I4B),               intent(in)    :: n     !! Number of particles to allocate space for
      class(swiftest_parameters), intent(in)    :: param !! Current run configuration parameter
      ! Internals
      integer(I4B) :: i

      if (n < 0) return

      self%lfirst = .true.

      call self%dealloc()

      self%nbody = n

      allocate(swiftest_particle_info :: self%info(n))
      allocate(self%id(n))
      allocate(self%status(n))
      allocate(self%ldiscard(n))
      allocate(self%lmask(n))
      allocate(self%mu(n))
      allocate(self%rh(NDIM, n))
      allocate(self%vh(NDIM, n))
      allocate(self%rb(NDIM, n))
      allocate(self%vb(NDIM, n))
      allocate(self%ah(NDIM, n))
      allocate(self%ir3h(n))
      allocate(self%isperi(n))
      allocate(self%peri(n))
      allocate(self%atp(n))
      if (param%lclose) then
         allocate(self%lcollision(n))
         allocate(self%lencounter(n))
         self%lcollision(:) = .false.
         self%lencounter(:) = .false.
      end if

      self%id(:) = 0
      do i = 1, n
         call self%info(i)%set_value(&
            name = "UNNAMED", &
            particle_type = "UNKNOWN", &
            status = "INACTIVE", &
            origin_type = "UNKNOWN", &
            collision_id = 0, &
            origin_time = -huge(1.0_DP), &
            origin_rh = [0.0_DP, 0.0_DP, 0.0_DP], &
            origin_vh = [0.0_DP, 0.0_DP, 0.0_DP], &
            discard_time = huge(1.0_DP), &
            discard_rh = [0.0_DP, 0.0_DP, 0.0_DP], &
            discard_vh = [0.0_DP, 0.0_DP, 0.0_DP], &
            discard_body_id = -1  &
         )
      end do

      self%status(:) = INACTIVE
      self%ldiscard(:) = .false.
      self%lmask(:)  = .false.
      self%mu(:)     = 0.0_DP
      self%rh(:,:)   = 0.0_DP
      self%vh(:,:)   = 0.0_DP
      self%rb(:,:)   = 0.0_DP
      self%vb(:,:)   = 0.0_DP
      self%ah(:,:)   = 0.0_DP
      self%ir3h(:)   = 0.0_DP
      self%isperi(:) = 1
      self%peri(:)   = 0.0_DP
      self%atp(:)    = 0.0_DP

      if (param%lnon_spherical_cb) then
         allocate(self%aobl(NDIM, n))
         self%aobl(:,:) = 0.0_DP
      end if
      if (param%lgr) then
         allocate(self%agr(NDIM, n))
         self%agr(:,:) = 0.0_DP
      end if

      return
   end subroutine swiftest_util_setup_body


   pure module function swiftest_util_nextra_state_pl(self) result(n)
      !! author: David A. Minton
      !!
      !! Number of extra per-body state values that a type extending swiftest_pl saves in pl_states.arrows, beyond the
      !! columns every massive body has. Each one is a real value per body, written on every dump and read back from the
      !! initial conditions and on restart. The base type has none.
      implicit none
      ! Arguments
      class(swiftest_pl), intent(in) :: self
         !! Swiftest massive body object
      integer(I4B)                   :: n
         !! Number of extra per-body state values

      n = 0

      return
   end function swiftest_util_nextra_state_pl


   pure module function swiftest_util_extra_state_name_pl(self, k) result(name)
      !! author: David A. Minton
      !!
      !! Column name of extra per-body state value k. The base type has none.
      implicit none
      ! Arguments
      class(swiftest_pl), intent(in) :: self
         !! Swiftest massive body object
      integer(I4B),       intent(in) :: k
         !! Index of the extra state value, 1 to nextra_state()
      character(len=:), allocatable  :: name
         !! Column name in pl_states.arrows

      name = ""

      return
   end function swiftest_util_extra_state_name_pl


   pure module function swiftest_util_get_extra_state_pl(self, k, i) result(val)
      !! author: David A. Minton
      !!
      !! Extra per-body state value k of body i, for output. The base type has none.
      implicit none
      ! Arguments
      class(swiftest_pl), intent(in) :: self
         !! Swiftest massive body object
      integer(I4B),       intent(in) :: k
         !! Index of the extra state value, 1 to nextra_state()
      integer(I4B),       intent(in) :: i
         !! Index of the body
      real(DP)                       :: val
         !! The value

      val = 0.0_DP

      return
   end function swiftest_util_get_extra_state_pl


   module subroutine swiftest_util_set_extra_state_pl(self, k, i1, i2, vals)
      !! author: David A. Minton
      !!
      !! Sets extra per-body state value k of bodies i1 to i2, from input. The base type has none.
      implicit none
      ! Arguments
      class(swiftest_pl),     intent(inout) :: self
         !! Swiftest massive body object
      integer(I4B),           intent(in)    :: k
         !! Index of the extra state value, 1 to nextra_state()
      integer(I4B),           intent(in)    :: i1, i2
         !! First and last index of the bodies to set
      real(DP), dimension(:), intent(in)    :: vals
         !! Values for bodies i1 to i2

      return
   end subroutine swiftest_util_set_extra_state_pl


   module subroutine swiftest_util_setup_pl(self, n, param)
      !! author: David A. Minton
      !!
      !! Constructor for base Swiftest massive body class. Allocates space for all particles and
      !! initializes all components with a value.
      implicit none
      ! Arguments
      class(swiftest_pl),         intent(inout) :: self  !! Swiftest massive body object
      integer(I4B),               intent(in)    :: n     !! Number of particles to allocate space for
      class(swiftest_parameters), intent(in)    :: param !! Current run configuration parameter
      ! Internals
      integer(I4B) :: i

      !! Call allocation method for parent class
      !! The parent class here is the abstract swiftest_body class, so we can't use the type-bound procedure
      call swiftest_util_setup_body(self, n, param)
      if (n < 0) return

      allocate(self%mass(n))
      allocate(self%Gmass(n))
      allocate(self%rhill(n))
      allocate(self%renc(n))

      self%mass(:) = 0.0_DP
      self%Gmass(:) = 0.0_DP
      self%rhill(:) = 0.0_DP
      self%renc(:) = 0.0_DP

      self%nplpl = 0

      if (param%lclose) then
         allocate(self%nplenc(n))
         allocate(self%ntpenc(n))
         allocate(self%radius(n))
         allocate(self%density(n))
         allocate(self%kin(n))

         self%nplenc(:) = 0
         self%ntpenc(:) = 0
         self%radius(:) = 0.0_DP
         self%density(:) = 1.0_DP
         call self%reset_kinship([(i, i=1, n)])
      end if

      if (param%lmtiny_pl) then
         allocate(self%lmtiny(n))
         self%lmtiny(:) = .false.
      end if

      if (param%lrotation) then
         allocate(self%rot(NDIM, n))
         allocate(self%Ip(NDIM, n))
         self%rot(:,:) = 0.0_DP
         self%Ip(:,:) = 0.0_DP
      end if
      ! No body has an attitude until one is read or given (the zero quaternion marks one without)
      if (param%lrigid_rotation) then
         allocate(self%attitude(4, n))
         self%attitude(:,:) = 0.0_DP
      end if

      allocate(self%luminosity(n))
      self%luminosity(:) = 0.0_DP

      if (param%ltides) then
         allocate(self%k2(n))
         allocate(self%Q(n))
         allocate(self%tlag(n))
         self%k2(:) = 0.0_DP
         self%Q(:) = 0.0_DP
         self%tlag(:) = 0.0_DP
      end if

      if (param%lthermal_pl) then
         allocate(self%albedo(n))
         allocate(self%emissivity(n))
         allocate(self%rot_k(n))
         allocate(self%gamma(n))
         allocate(self%heat_capacity(n))
         self%albedo(:) = 0.0_DP
         self%emissivity(:) = 0.0_DP
         self%rot_k(:) = 0.0_DP
         self%gamma(:) = 0.0_DP
         self%heat_capacity(:) = 0.0_DP
      end if
      ! The thermal state starts unset (surface layer of zero thickness) and is set up at its first step
      if (param%lyarkovsky .and. (param%iyarkovsky_model == YARKOVSKY_MODEL_VOKROUHLICKY)) then
         allocate(self%thermal(THERMAL_U - 1 + param%yarkovsky_nlayer, n))
         self%thermal(:,:) = 0.0_DP
      end if

      return
   end subroutine swiftest_util_setup_pl


   module subroutine swiftest_util_setup_tp(self, n, param)
      !! author: David A. Minton
      !!
      !! Constructor for base Swiftest test particle particle class. Allocates space for
      !! all particles and initializes all components with a value.
      implicit none
      ! Arguments
      class(swiftest_tp),         intent(inout) :: self  !! Swiftest test particle object
      integer(I4B),               intent(in)    :: n     !! Number of particles to allocate space for
      class(swiftest_parameters), intent(in)    :: param !! Current run configuration parameter

      !! Call allocation method for parent class
      !! The parent class here is the abstract swiftest_body class, so we can't use the type-bound procedure
      call swiftest_util_setup_body(self, n, param)
      if (n < 0) return

      allocate(self%nplenc(n))

      self%npltp = 0_I8B
      self%nplenc(:) = 0
      if (param%ltp_physical) then
         allocate(self%radius(n))
         allocate(self%density(n))
         allocate(self%albedo(n))
         allocate(self%emissivity(n))
         allocate(self%rot_k(n))
         allocate(self%gamma(n))
         allocate(self%heat_capacity(n))
         allocate(self%rot(NDIM, n))
         self%radius(:) = 0.0_DP
         self%density(:) = 0.0_DP
         self%albedo(:) = 0.0_DP
         self%emissivity(:) = 0.0_DP
         self%rot_k(:) = 0.0_DP
         self%gamma(:) = 0.0_DP
         self%heat_capacity(:) = 0.0_DP
         self%rot(:,:) = 0.0_DP
         if (param%lyarkovsky .and. (param%iyarkovsky_model == YARKOVSKY_MODEL_VOKROUHLICKY)) then
            allocate(self%thermal(THERMAL_U - 1 + param%yarkovsky_nlayer, n))
            self%thermal(:,:) = 0.0_DP
         end if
      end if
      if (param%ltp_migration) then
         allocate(self%tau_a(n))
         self%tau_a(:) = 0.0_DP
      end if

      return
   end subroutine swiftest_util_setup_tp


   module subroutine swiftest_util_snapshot_system(self, param, nbody_system, t, arg)
      !! author: David A. Minton
      !!
      !! Takes a snapshot of the nbody_system for later file storage
      implicit none
      ! Arguments
      class(swiftest_storage),      intent(inout)        :: self         !! Swiftest storage object
      class(swiftest_parameters),   intent(inout)        :: param        !! Current run configuration parameters
      class(swiftest_nbody_system), target, intent(inout)        :: nbody_system !! Swiftest nbody system object to store
      real(DP),                     intent(in), optional :: t            !! Time of snapshot if different from nbody_system time
      character(*),                 intent(in), optional :: arg          !! Optional argument (needed for extended storage type used
                                                                         !!  in collision snapshots)
      ! Internals
      class(swiftest_nbody_system), allocatable :: snapshot
      integer(I4B) :: i, nrng

      ! The state is left as it is: the integrators take their Jacobi coordinates (WHM, RMVS) or barycentric velocities
      ! (Helio, SyMBA) from the heliocentric state at the start of every step, as a restart does, so a frame changes
      ! nothing in the run (issue #276)
      if (.not.param%lrhill_present) call nbody_system%pl%set_rhill(nbody_system%cb)

      ! Take a minimal snapshot wihout all of the extra storage objects
      allocate(snapshot, mold=nbody_system)
      allocate(snapshot%cb, source=nbody_system%cb )
      allocate(snapshot%pl, source=nbody_system%pl )
      allocate(snapshot%tp, source=nbody_system%tp )
      ! The deformation of the figures is part of the state that frames save (#291), but not their fields
      if (allocated(nbody_system%figures)) then
         allocate(snapshot%figures(size(nbody_system%figures)))
         do i = 1, size(nbody_system%figures)
            snapshot%figures(i)%id = nbody_system%figures(i)%id
            snapshot%figures(i)%lresponse = nbody_system%figures(i)%lresponse
            if (allocated(nbody_system%figures(i)%viscous)) snapshot%figures(i)%viscous = nbody_system%figures(i)%viscous
            snapshot%figures(i)%core_inertia = nbody_system%figures(i)%core_inertia
            snapshot%figures(i)%core_rot(:) = nbody_system%figures(i)%core_rot(:)
            snapshot%figures(i)%equilibrium(:,:) = nbody_system%figures(i)%equilibrium(:,:)
            snapshot%figures(i)%spin_eq(:) = nbody_system%figures(i)%spin_eq(:)
            snapshot%figures(i)%lspin_eq = nbody_system%figures(i)%lspin_eq
            snapshot%figures(i)%l_response(:) = nbody_system%figures(i)%l_response(:)
            snapshot%figures(i)%ll_response = nbody_system%figures(i)%ll_response
         end do
      end if
      if (allocated(nbody_system%figure_of_id)) allocate(snapshot%figure_of_id, source=nbody_system%figure_of_id)
      if (allocated(nbody_system%addons)) then
         do i = 1, size(nbody_system%addons)
            call nbody_system%addons(i)%item%prepare_snapshot(nbody_system, param)
         end do
         allocate(snapshot%addons, source=nbody_system%addons)
         snapshot%maxid = nbody_system%maxid
      end if

      snapshot%t                 = nbody_system%t
      ! The run state, so that a run can restart from this frame exactly
      call random_seed(size=nrng)
      allocate(snapshot%rng_state(nrng))
      call random_seed(get=snapshot%rng_state)
      snapshot%lfirstkick_state   = param%lfirstkick
      snapshot%lfirstenergy_state = param%lfirstenergy
      snapshot%GMtot             = nbody_system%GMtot
      snapshot%ke_orbit          = nbody_system%ke_orbit
      ! The output holds the whole spin energy, including the central body's spin energy at the start (see ke_rot_cb0)
      snapshot%ke_rot            = nbody_system%ke_rot + nbody_system%ke_rot_cb0
      snapshot%pe                = nbody_system%pe
      snapshot%pe_ext            = nbody_system%pe_ext
      snapshot%dE_modeled        = nbody_system%dE_modeled
      snapshot%dE_numerical      = nbody_system%dE_numerical
      snapshot%be                = nbody_system%be
      snapshot%te                = nbody_system%te + nbody_system%ke_rot_cb0
      snapshot%oblpot            = nbody_system%oblpot
      snapshot%L_orbit           = nbody_system%L_orbit
      snapshot%L_rot             = nbody_system%L_rot
      snapshot%L_total           = nbody_system%L_total
      snapshot%ke_orbit_orig     = nbody_system%ke_orbit_orig
      snapshot%ke_rot_orig       = nbody_system%ke_rot_orig
      snapshot%pe_orig           = nbody_system%pe_orig
      snapshot%be_orig           = nbody_system%be_orig
      snapshot%E_orbit_orig      = nbody_system%E_orbit_orig
      snapshot%GMtot_orig        = nbody_system%GMtot_orig
      snapshot%GMbodies          = nbody_system%GMbodies
      snapshot%GMbodies_orig     = nbody_system%GMbodies_orig
      snapshot%L_total_orig      = nbody_system%L_total_orig
      snapshot%L_orbit_orig      = nbody_system%L_orbit_orig
      snapshot%L_rot_orig        = nbody_system%L_rot_orig
      snapshot%L_escape          = nbody_system%L_escape
      snapshot%GMescape          = nbody_system%GMescape
      snapshot%E_collisions      = nbody_system%E_collisions
      snapshot%E_untracked       = nbody_system%E_untracked
      if (allocated(nbody_system%ledger)) snapshot%ledger = nbody_system%ledger
      ! The external perturbers' states at the frame's time, kept with the frame for looking at the run
      if (allocated(nbody_system%ext_pert)) call swiftest_ext_pert_snapshot(nbody_system, snapshot)
      snapshot%ke_orbit_error    = nbody_system%ke_orbit_error
      snapshot%ke_rot_error      = nbody_system%ke_rot_error
      snapshot%pe_error          = nbody_system%pe_error
      snapshot%be_error          = nbody_system%be_error
      snapshot%E_orbit_error     = nbody_system%E_orbit_error
      snapshot%Ecoll_error       = nbody_system%Ecoll_error
      snapshot%E_untracked_error = nbody_system%E_untracked_error
      snapshot%te_error          = nbody_system%te_error
      snapshot%E_model_error     = nbody_system%E_model_error
      snapshot%L_orbit_error     = nbody_system%L_orbit_error
      snapshot%L_rot_error       = nbody_system%L_rot_error
      snapshot%L_escape_error    = nbody_system%L_escape_error
      snapshot%L_total_error     = nbody_system%L_total_error
      snapshot%Mtot_error        = nbody_system%Mtot_error
      snapshot%Mescape_error     = nbody_system%Mescape_error


      ! Store a snapshot of the nbody_system for posterity
      call base_util_snapshot_save(self, snapshot)
      self%nt = self%iframe
      self%nid = self%nid + 1 ! Central body
      if (allocated(nbody_system%pl)) self%nid = self%nid + nbody_system%pl%nbody
      if (allocated(nbody_system%tp)) self%nid = self%nid + nbody_system%tp%nbody

      ! The run can restart from this frame, whenever it is written to file
      call nbody_system%frame_taken()

      return
   end subroutine swiftest_util_snapshot_system


   module subroutine swiftest_util_frame_taken_system(self)
      !! author: David A. Minton
      !!
      !! Called as each output frame is taken. The integrators that carry no state between steps beyond what a frame holds
      !! have nothing to do.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(inout) :: self !! Swiftest nbody system object

      return
   end subroutine swiftest_util_frame_taken_system


   module subroutine swiftest_util_sort_body(self, sortby, ascending)
      !! author: David A. Minton
      !!
      !! Sort a Swiftest body structure in-place.
      !! sortby is a string indicating which array component to sort.
      implicit none
      ! Arguments
      class(swiftest_body), intent(inout) :: self      !! Swiftest body object
      character(*),         intent(in)    :: sortby    !! Sorting attribute
      logical,              intent(in)    :: ascending !! Logical flag indicating whether or not the sorting should be in ascending
                                                       !!  or descending order
      ! Internals
      integer(I4B), dimension(:), allocatable :: ind
      integer(I4B)                        :: direction

      if (self%nbody == 0) return

      if (ascending) then
         direction = 1
      else
         direction = -1
      end if

      associate(body => self, n => self%nbody)
         select case(sortby)
         case("id")
            call util_sort(direction * body%id(1:n), ind)
         case("status")
            call util_sort(direction * body%status(1:n), ind)
         case("ir3h")
            call util_sort(direction * body%ir3h(1:n), ind)
         case("a")
            call util_sort(direction * body%a(1:n), ind)
         case("e")
            call util_sort(direction * body%e(1:n), ind)
         case("inc")
            call util_sort(direction * body%inc(1:n), ind)
         case("capom")
            call util_sort(direction * body%capom(1:n), ind)
         case("mu")
            call util_sort(direction * body%mu(1:n), ind)
         case("peri")
            call util_sort(direction * body%peri(1:n), ind)
         case("atp")
            call util_sort(direction * body%atp(1:n), ind)
         case("info", "lfirst", "nbody", "ldiscard", "lcollision", "lencounter", "rh", "vh", "rb", "vb", "ah", "aobl", "agr", &
              "isperi")
            write(*,*) 'Cannot sort by ' // trim(adjustl(sortby)) // '. Component not sortable!'
         case default
            write(*,*) 'Cannot sort by ' // trim(adjustl(sortby)) // '. Component not found!'
            return
         end select

         if (.not. swiftest_util_sort_is_identity(ind)) call body%rearrange(ind)
      end associate

      return
   end subroutine swiftest_util_sort_body


   module subroutine swiftest_util_sort_pl(self, sortby, ascending)
      !! author: David A. Minton
      !!
      !! Sort a Swiftest massive body object in-place.
      !! sortby is a string indicating which array component to sort.
      implicit none
      ! Arguments
      class(swiftest_pl), intent(inout) :: self      !! Swiftest massive body object
      character(*),       intent(in)    :: sortby    !! Sorting attribute
      logical,            intent(in)    :: ascending !! Logical flag indicating whether or not the sorting should be in ascending or
                                                     !!  descending order
      ! Internals
      integer(I4B), dimension(:), allocatable :: ind
      integer(I4B)                        :: direction

      if (self%nbody == 0) return

      if (ascending) then
         direction = 1
      else
         direction = -1
      end if

      associate(pl => self, npl => self%nbody)
         select case(sortby)
         case("Gmass", "mass")
            call util_sort(direction * pl%Gmass(1:npl), ind)
         case("rhill")
            call util_sort(direction * pl%rhill(1:npl), ind)
         case("renc")
            call util_sort(direction * pl%renc(1:npl), ind)
         case("radius")
            call util_sort(direction * pl%radius(1:npl), ind)
         case("density")
            call util_sort(direction * pl%density(1:npl), ind)
         case("k2")
            call util_sort(direction * pl%k2(1:npl), ind)
         case("Q")
            call util_sort(direction * pl%Q(1:npl), ind)
         case("tlag")
            call util_sort(direction * pl%tlag(1:npl), ind)
         case("nplenc")
            call util_sort(direction * pl%nplenc(1:npl), ind)
         case("ntpenc")
            call util_sort(direction * pl%ntpenc(1:npl), ind)
         case("lmtiny", "nplm", "nplplm", "kin", "rbeg", "rend", "vbeg", "Ip", "rot", "k_plpl", "nplpl")
            write(*,*) 'Cannot sort by ' // trim(adjustl(sortby)) // '. Component not sortable!'
         case default ! Look for components in the parent class
            call swiftest_util_sort_body(pl, sortby, ascending)
            return
         end select

         if (.not. swiftest_util_sort_is_identity(ind)) call pl%rearrange(ind)
      end associate

      return
   end subroutine swiftest_util_sort_pl


   module subroutine swiftest_util_sort_tp(self, sortby, ascending)
      !! author: David A. Minton
      !!
      !! Sort a Swiftest test particle object  in-place.
      !! sortby is a string indicating which array component to sort.
      implicit none
      ! Arguments
      class(swiftest_tp), intent(inout) :: self      !! Swiftest test particle object
      character(*),       intent(in)    :: sortby    !! Sorting attribute
      logical,            intent(in)    :: ascending !! Logical flag indicating whether or not the sorting should be in ascending or
                                                     !!  descending order
      ! Internals
      integer(I4B), dimension(:), allocatable :: ind
      integer(I4B)                        :: direction

      if (self%nbody == 0) return

      if (ascending) then
         direction = 1
      else
         direction = -1
      end if

      associate(tp => self, ntp => self%nbody)
         select case(sortby)
         case("nplenc")
            call util_sort(direction * tp%nplenc(1:ntp), ind)
         case default ! Look for components in the parent class
            call swiftest_util_sort_body(tp, sortby, ascending)
            return
         end select

         if (.not. swiftest_util_sort_is_identity(ind)) call tp%rearrange(ind)
      end associate

      return
   end subroutine swiftest_util_sort_tp


   module subroutine swiftest_util_sort_rearrange_body(self, ind)
      !! author: David A. Minton
      !!
      !! Rearrange Swiftest body structure in-place from an index list.
      !! This is a helper utility used to make polymorphic sorting work on Swiftest structures.
      implicit none
      ! Arguments
      class(swiftest_body),               intent(inout) :: self !! Swiftest body object
      integer(I4B),         dimension(:), intent(in)    :: ind  !! Index array used to restructure the body
                                                                !!  (should contain all 1:n index values in the desired order)

      associate(n => self%nbody)
         call util_sort_rearrange(self%id,       ind, n)
         call util_sort_rearrange(self%lmask,    ind, n)
         call util_sort_rearrange(self%info,     ind, n)
         call util_sort_rearrange(self%status,   ind, n)
         call util_sort_rearrange(self%ldiscard, ind, n)
         call util_sort_rearrange(self%lcollision, ind, n)
         call util_sort_rearrange(self%lencounter, ind, n)
         call util_sort_rearrange(self%rh,       ind, n)
         call util_sort_rearrange(self%vh,       ind, n)
         call util_sort_rearrange(self%rb,       ind, n)
         call util_sort_rearrange(self%vb,       ind, n)
         call util_sort_rearrange(self%ah,       ind, n)
         call util_sort_rearrange(self%aobl,     ind, n)
         call util_sort_rearrange(self%agr,      ind, n)
         call util_sort_rearrange(self%ir3h,     ind, n)
         call util_sort_rearrange(self%isperi,   ind, n)
         call util_sort_rearrange(self%peri,     ind, n)
         call util_sort_rearrange(self%atp,      ind, n)
         call util_sort_rearrange(self%mu,       ind, n)
         call util_sort_rearrange(self%a,        ind, n)
         call util_sort_rearrange(self%e,        ind, n)
         call util_sort_rearrange(self%inc,      ind, n)
         call util_sort_rearrange(self%capom,    ind, n)
         call util_sort_rearrange(self%omega,    ind, n)
         call util_sort_rearrange(self%capm,     ind, n)
      end associate

      return
   end subroutine swiftest_util_sort_rearrange_body


   module subroutine swiftest_util_sort_rearrange_arr_info(arr, ind, n)
      !! author: David A. Minton
      !!
      !! Rearrange a single array of particle information type in-place from an index list.
      implicit none
      ! Arguments
      type(swiftest_particle_info),  dimension(:), allocatable, intent(inout) :: arr !! Destination array
      integer(I4B),                  dimension(:),              intent(in)    :: ind !! Index to rearrange against
      integer(I4B),                                             intent(in)    :: n   !! Number of elements in arr & ind to rearrange
      ! Internals
      type(swiftest_particle_info),  dimension(:), allocatable :: tmp !! Temporary copy of array used during rearrange operation

      if (.not. allocated(arr) .or. n <= 0) return
      allocate(tmp, source=arr)

      call swiftest_util_copy_particle_info_arr(arr, tmp, ind)
      call move_alloc(tmp, arr)

      return
   end subroutine swiftest_util_sort_rearrange_arr_info


   pure module subroutine swiftest_util_sort_rearrange_arr_kin(arr, ind, n)
      !! author: David A. Minton
      !!
      !! Rearrange a single array of particle kinship type in-place from an index list.
      implicit none
      ! Arguments
      type(swiftest_kinship),  dimension(:), allocatable, intent(inout) :: arr !! Destination array
      integer(I4B),            dimension(:),              intent(in)    :: ind !! Index to rearrange against
      integer(I4B),                                       intent(in)    :: n   !! Number of elements in arr and ind to rearrange
      ! Internals
      type(swiftest_kinship),  dimension(:), allocatable :: tmp !! Temporary copy of array used during rearrange operation
      integer(I4B) :: i, j

      if (.not. allocated(arr) .or. n <= 0) return
      allocate(tmp, source=arr)
      tmp(1:n) = arr(ind(1:n))

      do i = 1, n
         do j = 1, tmp(i)%nchild
            tmp(i)%child(j) = ind(tmp(i)%child(j))
         end do
      end do

      call move_alloc(tmp, arr)
      return
   end subroutine swiftest_util_sort_rearrange_arr_kin


   module subroutine swiftest_util_sort_rearrange_pl(self, ind)
      !! author: David A. Minton
      !!
      !! Rearrange Swiftest massive body structure in-place from an index list.
      !! This is a helper utility used to make polymorphic sorting work on Swiftest structures.
      implicit none
      class(swiftest_pl),               intent(inout) :: self !! Swiftest massive body object
      integer(I4B),       dimension(:), intent(in)    :: ind  !! Index array used to restructure the body
                                                              !!  (should contain all 1:n index values in the desired order)

      associate(pl => self, npl => self%nbody)
         call util_sort_rearrange(pl%mass,    ind, npl)
         call util_sort_rearrange(pl%Gmass,   ind, npl)
         call util_sort_rearrange(pl%rhill,   ind, npl)
         call util_sort_rearrange(pl%renc,    ind, npl)
         call util_sort_rearrange(pl%radius,  ind, npl)
         call util_sort_rearrange(pl%density, ind, npl)
         call util_sort_rearrange(pl%albedo,     ind, npl)
         call util_sort_rearrange(pl%emissivity, ind, npl)
         call util_sort_rearrange(pl%rot_k,      ind, npl)
         call util_sort_rearrange(pl%gamma,      ind, npl)
         call util_sort_rearrange(pl%heat_capacity,      ind, npl)
         call util_sort_rearrange(pl%luminosity, ind, npl)
         call util_sort_rearrange(pl%rbeg,    ind, npl)
         call util_sort_rearrange(pl%vbeg,    ind, npl)
         call util_sort_rearrange(pl%Ip,      ind, npl)
         call util_sort_rearrange(pl%rot,     ind, npl)
         call util_sort_rearrange(pl%attitude,       ind, npl)
         call util_sort_rearrange(pl%thermal, ind, npl)
         call util_sort_rearrange(pl%k2,      ind, npl)
         call util_sort_rearrange(pl%Q,       ind, npl)
         call util_sort_rearrange(pl%tlag,    ind, npl)
         call util_sort_rearrange(pl%kin,     ind, npl)
         call util_sort_rearrange(pl%lmtiny,  ind, npl)
         call util_sort_rearrange(pl%nplenc,  ind, npl)
         call util_sort_rearrange(pl%ntpenc,  ind, npl)

         if (allocated(pl%k_plpl)) deallocate(pl%k_plpl)

         call swiftest_util_sort_rearrange_body(pl, ind)
      end associate

      return
   end subroutine swiftest_util_sort_rearrange_pl


   module subroutine swiftest_util_sort_rearrange_tp(self, ind)
      !! author: David A. Minton
      !!
      !! Rearrange Swiftest massive body structure in-place from an index list.
      !! This is a helper utility used to make polymorphic sorting work on Swiftest structures.
      implicit none
      ! Arguments
      class(swiftest_tp),                 intent(inout) :: self !! Swiftest test particle object
      integer(I4B),         dimension(:), intent(in)    :: ind  !! Index array used to restructure the body
                                                                !!  (should contain all 1:n index values in the desired order)

      associate(tp => self, ntp => self%nbody)
         call util_sort_rearrange(tp%nplenc,  ind, ntp)
         call util_sort_rearrange(tp%radius, ind, ntp)
         call util_sort_rearrange(tp%density, ind, ntp)
         call util_sort_rearrange(tp%albedo, ind, ntp)
         call util_sort_rearrange(tp%emissivity, ind, ntp)
         call util_sort_rearrange(tp%rot_k, ind, ntp)
         call util_sort_rearrange(tp%gamma, ind, ntp)
         call util_sort_rearrange(tp%heat_capacity, ind, ntp)
         call util_sort_rearrange(tp%rot, ind, ntp)
         call util_sort_rearrange(tp%thermal, ind, ntp)
         call util_sort_rearrange(tp%tau_a, ind, ntp)

         if (allocated(tp%k_pltp)) deallocate(tp%k_pltp)

         call swiftest_util_sort_rearrange_body(tp, ind)
      end associate

      return
   end subroutine swiftest_util_sort_rearrange_tp


   module subroutine swiftest_util_spill_arr_info(keeps, discards, lspill_list, ldestructive)
      !! author: David A. Minton
      !!
      !! Performs a spill operation on a single array of particle origin information types
      !! This is the inverse of a spill operation
      implicit none
      ! Arguments
      type(swiftest_particle_info), dimension(:), allocatable, intent(inout) :: keeps        !! Array of values to keep
      type(swiftest_particle_info), dimension(:), allocatable, intent(inout) :: discards     !! Array of discards
      logical,                       dimension(:),              intent(in)   :: lspill_list  !! Logical array of bodies to spill
                                                                                             !!  into the discardss
      logical,                                                  intent(in)   :: ldestructive !! Logical flag indicating whether or
                                                                                             !!  not this operation should alter the
                                                                                             !!  keeps array or not
      ! Internals
      integer(I4B) :: i, nspill, nkeep, nlist
      integer(I4B), dimension(:), allocatable :: idx
      type(swiftest_particle_info), dimension(:), allocatable :: tmp

      nkeep = count(.not.lspill_list(:))
      nspill = count(lspill_list(:))
      nlist = size(lspill_list(:))

      if (.not.allocated(keeps) .or. nspill == 0) return
      if (size(keeps) < nkeep) return
      if (.not.allocated(discards)) then
         allocate(discards(nspill))
      else if (size(discards) /= nspill) then
         deallocate(discards)
         allocate(discards(nspill))
      end if

      allocate(idx(nspill))
      idx(:) = pack([(i, i = 1, nlist)], lspill_list)
      call swiftest_util_copy_particle_info_arr(keeps, discards, idx)
      if (ldestructive) then
         allocate(tmp(nkeep))
         if (nkeep > 0) then
            deallocate(idx)
            allocate(idx(nkeep))
            idx(:) = pack([(i, i = 1, nlist)], .not. lspill_list)
            call swiftest_util_copy_particle_info_arr(keeps, tmp, idx)
         end if
         call move_alloc(tmp, keeps)
      end if

      return
   end subroutine swiftest_util_spill_arr_info


   module subroutine swiftest_util_spill_arr_kin(keeps, discards, lspill_list, ldestructive)
      !! author: David A. Minton
      !!
      !! Performs a spill operation on a single array of particle kinships
      !! This is the inverse of a spill operation
      implicit none
      ! Arguments
      type(swiftest_kinship), dimension(:), allocatable, intent(inout) :: keeps        !! Array of values to keep
      type(swiftest_kinship), dimension(:), allocatable, intent(inout) :: discards     !! Array of discards
      logical,                dimension(:),              intent(in)    :: lspill_list  !! Logical array of bodies to spill into the
                                                                                       !!  discardss
      logical,                                           intent(in)    :: ldestructive !! Logical flag indicating whether or not
                                                                                       !!  this operation should alter the keeps
                                                                                       !!  array or not
      ! Internals
      integer(I4B) :: nspill, nkeep, nlist
      type(swiftest_kinship), dimension(:), allocatable :: tmp

      nkeep = count(.not.lspill_list(:))
      nspill = count(lspill_list(:))
      nlist = size(lspill_list(:))

      if (.not.allocated(keeps) .or. nspill == 0) return
      if (size(keeps) < nkeep) return
      if (.not.allocated(discards)) then
         allocate(discards(nspill))
      else if (size(discards) /= nspill) then
         deallocate(discards)
         allocate(discards(nspill))
      end if

      discards(:) = pack(keeps(1:nlist), lspill_list(1:nlist))
      if (ldestructive) then
         allocate(tmp(nkeep))
         if (nkeep > 0) tmp(:) = pack(keeps(1:nlist), .not. lspill_list(1:nlist))
         call move_alloc(tmp, keeps)
      end if

      return
   end subroutine swiftest_util_spill_arr_kin


   module subroutine swiftest_util_spill_body(self, discards, lspill_list, ldestructive)
      !! author: David A. Minton
      !!
      !! Move spilled (discarded) Swiftest generic particle structure from active list to discard list
      !! Adapted from David E. Kaufmann's Swifter routine whm_discard_spill.f90
      implicit none
      ! Arguments
      class(swiftest_body),  intent(inout) :: self         !! Swiftest generic body object
      class(swiftest_body),  intent(inout) :: discards     !! Discarded object
      logical, dimension(:), intent(in)    :: lspill_list  !! Logical array of bodies to spill into the discards
      logical,               intent(in)    :: ldestructive !! Logical flag indicating whether or not this operation should alter
                                                           !!  body by removing the discard list
      ! Internals
      integer(I4B) :: nbody_old

      ! For each component, pack the discarded bodies into the discard object and do the inverse with the keeps
      !! Spill all the common components
      associate(keeps => self)

         call util_spill(keeps%id,         discards%id,         lspill_list, ldestructive)
         call util_spill(keeps%info,       discards%info,       lspill_list, ldestructive)
         call util_spill(keeps%lmask,      discards%lmask,      lspill_list, ldestructive)
         call util_spill(keeps%status,     discards%status,     lspill_list, ldestructive)
         call util_spill(keeps%ldiscard,   discards%ldiscard,   lspill_list, ldestructive)
         call util_spill(keeps%lcollision, discards%lcollision, lspill_list, ldestructive)
         call util_spill(keeps%lencounter, discards%lencounter, lspill_list, ldestructive)
         call util_spill(keeps%mu,         discards%mu,         lspill_list, ldestructive)
         call util_spill(keeps%rh,         discards%rh,         lspill_list, ldestructive)
         call util_spill(keeps%vh,         discards%vh,         lspill_list, ldestructive)
         call util_spill(keeps%rb,         discards%rb,         lspill_list, ldestructive)
         call util_spill(keeps%vb,         discards%vb,         lspill_list, ldestructive)
         call util_spill(keeps%ah,         discards%ah,         lspill_list, ldestructive)
         call util_spill(keeps%aobl,       discards%aobl,       lspill_list, ldestructive)
         call util_spill(keeps%agr,        discards%agr,        lspill_list, ldestructive)
         call util_spill(keeps%ir3h,       discards%ir3h,       lspill_list, ldestructive)
         call util_spill(keeps%isperi,     discards%isperi,     lspill_list, ldestructive)
         call util_spill(keeps%peri,       discards%peri,       lspill_list, ldestructive)
         call util_spill(keeps%atp,        discards%atp,        lspill_list, ldestructive)
         call util_spill(keeps%a,          discards%a,          lspill_list, ldestructive)
         call util_spill(keeps%e,          discards%e,          lspill_list, ldestructive)
         call util_spill(keeps%inc,        discards%inc,        lspill_list, ldestructive)
         call util_spill(keeps%capom,      discards%capom,      lspill_list, ldestructive)
         call util_spill(keeps%omega,      discards%omega,      lspill_list, ldestructive)
         call util_spill(keeps%capm,       discards%capm,       lspill_list, ldestructive)

         nbody_old = keeps%nbody

         ! This is the base class, so will be the last to be called in the cascade.
         ! Therefore we need to set the nbody values for both the keeps and discareds
         discards%nbody = count(lspill_list(1:nbody_old))
         if (ldestructive) keeps%nbody = nbody_old - discards%nbody
      end associate

      return
   end subroutine swiftest_util_spill_body


   module subroutine swiftest_util_spill_pl(self, discards, lspill_list, ldestructive)
      !! author: David A. Minton
      !!
      !! Move spilled (discarded) Swiftest massive body structure from active list to discard list
      !! Adapted from David E. Kaufmann's Swifter routine whm_discard_spill.f90
      implicit none
      ! Arguments
      class(swiftest_pl),    intent(inout) :: self        !! Swiftest massive body object
      class(swiftest_body),  intent(inout) :: discards    !! Discarded object
      logical, dimension(:), intent(in)    :: lspill_list !! Logical array of bodies to spill into the discards
      logical,               intent(in)    :: ldestructive !! Logical flag indicating whether or not this operation should alter
                                                           !!  body by removing the discard list

      associate(keeps => self)
         select type (discards) !The standard requires us to select the type of both arguments in order to access all the components
         class is (swiftest_pl)
            !! Spill components specific to the massive body class
            call util_spill(keeps%mass,    discards%mass,    lspill_list, ldestructive)
            call util_spill(keeps%Gmass,   discards%Gmass,   lspill_list, ldestructive)
            call util_spill(keeps%rhill,   discards%rhill,   lspill_list, ldestructive)
            call util_spill(keeps%renc,    discards%renc,    lspill_list, ldestructive)
            call util_spill(keeps%radius,  discards%radius,  lspill_list, ldestructive)
            call util_spill(keeps%density, discards%density, lspill_list, ldestructive)
            call util_spill(keeps%albedo,     discards%albedo,     lspill_list, ldestructive)
            call util_spill(keeps%emissivity, discards%emissivity, lspill_list, ldestructive)
            call util_spill(keeps%rot_k,      discards%rot_k,      lspill_list, ldestructive)
            call util_spill(keeps%gamma,      discards%gamma,      lspill_list, ldestructive)
            call util_spill(keeps%heat_capacity,      discards%heat_capacity,      lspill_list, ldestructive)
            call util_spill(keeps%luminosity, discards%luminosity, lspill_list, ldestructive)
            call util_spill(keeps%rend,    discards%rend,    lspill_list, ldestructive)
            call util_spill(keeps%vbeg,    discards%vbeg,    lspill_list, ldestructive)
            call util_spill(keeps%Ip,      discards%Ip,      lspill_list, ldestructive)
            call util_spill(keeps%rot,     discards%rot,     lspill_list, ldestructive)
            call util_spill(keeps%attitude,       discards%attitude,       lspill_list, ldestructive)
            call util_spill(keeps%thermal, discards%thermal, lspill_list, ldestructive)
            call util_spill(keeps%k2,      discards%k2,      lspill_list, ldestructive)
            call util_spill(keeps%Q,       discards%Q,       lspill_list, ldestructive)
            call util_spill(keeps%tlag,    discards%tlag,    lspill_list, ldestructive)
            call util_spill(keeps%kin,     discards%kin,     lspill_list, ldestructive)
            call util_spill(keeps%lmtiny,  discards%lmtiny,  lspill_list, ldestructive)
            call util_spill(keeps%nplenc,  discards%nplenc,  lspill_list, ldestructive)
            call util_spill(keeps%ntpenc,  discards%ntpenc,  lspill_list, ldestructive)

            if (ldestructive .and. allocated(keeps%k_plpl)) deallocate(keeps%k_plpl)

            call swiftest_util_spill_body(keeps, discards, lspill_list, ldestructive)
         class default
            write(*,*) 'Error! spill method called for incompatible return type on swiftest_pl'
         end select
      end associate

      return
   end subroutine swiftest_util_spill_pl


   module subroutine swiftest_util_spill_tp(self, discards, lspill_list, ldestructive)
      !! author: David A. Minton
      !!
      !! Move spilled (discarded) Swiftest test particle structure from active list to discard list
      !! Adapted from David E. Kaufmann's Swifter routine whm_discard_spill.f90
      implicit none
      ! Arguments
      class(swiftest_tp),    intent(inout) :: self         !! Swiftest test particle object
      class(swiftest_body),  intent(inout) :: discards     !! Discarded object
      logical, dimension(:), intent(in)    :: lspill_list  !! Logical array of bodies to spill into the discardse
      logical,               intent(in)    :: ldestructive !! Logical flag indicating whether or not this operation should alter
                                                           !!  body by removing the discard list

      associate(keeps => self, ntp => self%nbody)
         select type(discards)
         class is (swiftest_tp)
            !! Spill components specific to the test particle class
            call util_spill(keeps%nplenc,  discards%nplenc,  lspill_list, ldestructive)
            call util_spill(keeps%radius, discards%radius, lspill_list, ldestructive)
            call util_spill(keeps%density, discards%density, lspill_list, ldestructive)
            call util_spill(keeps%albedo, discards%albedo, lspill_list, ldestructive)
            call util_spill(keeps%emissivity, discards%emissivity, lspill_list, ldestructive)
            call util_spill(keeps%rot_k, discards%rot_k, lspill_list, ldestructive)
            call util_spill(keeps%gamma, discards%gamma, lspill_list, ldestructive)
            call util_spill(keeps%heat_capacity, discards%heat_capacity, lspill_list, ldestructive)
            call util_spill(keeps%rot, discards%rot, lspill_list, ldestructive)
            call util_spill(keeps%thermal, discards%thermal, lspill_list, ldestructive)
            call util_spill(keeps%tau_a, discards%tau_a, lspill_list, ldestructive)
            call swiftest_util_spill_body(keeps, discards, lspill_list, ldestructive)
         class default
            write(*,*) 'Error! spill method called for incompatible return type on swiftest_tp'
         end select
      end associate

      return
   end subroutine swiftest_util_spill_tp


   module subroutine swiftest_util_valid_id_system(self, param)
      !! author: David A. Minton
      !!
      !! Validate massive body and test particle ids
      !! If non-unique values detected, it will replace them
      !!
      !! Adapted from David E. Kaufmann's Swifter routine: util_valid.f90
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: self   !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param  !! Current run configuration parameters
      ! Internals
      integer(I4B) :: i, nid
      integer(I4B), dimension(:), allocatable :: idarr, unique_idarr, idmap

      associate(cb => self%cb, pl => self%pl, npl => self%pl%nbody, tp => self%tp, ntp => self%tp%nbody, maxid => self%maxid)
         nid = 1 + npl+ ntp
         allocate(idarr(nid))
         ! Central body should always be id=0
         cb%id = 0
         idarr(1) = cb%id
         do i = 1, npl
            idarr(1+i) = pl%id(i)
         end do
         do i = 1, ntp
            idarr(1+npl+i) = tp%id(i)
         end do

         maxid = max(maxid, maxval(idarr))
         if (self%body_registry%n > 0) then
            maxid = max(maxid, maxval(self%body_registry%id(1:self%body_registry%n)))
         end if

         ! Check to see if the ids are unique
         call util_unique(idarr, unique_idarr, idmap)
         if (size(unique_idarr) == nid) return ! All id values are unique

         ! Fix any duplicate id values and update the maxid
         call util_sort(idmap)
         do i = 2, size(idmap)
            if (idmap(i) == idmap(i-1)) then
               maxid = maxid + 1
               if (i < 1 + npl) then
                  pl%id(i - 1) = maxid
               else
                  tp%id(i - 1 - npl) = maxid
               end if
            end if
         end do

      end associate

      return
   end subroutine swiftest_util_valid_id_system


   module subroutine swiftest_util_version()
      !! author: David A. Minton
      !!
      !! Print program version information to terminale
      !!
      !! Adapted from David E. Kaufmann's Swifter routine: util_version.f90
      implicit none
      write(*, 200) VERSION
      200 format(/, "************* Swiftest: Version ", a, " *************", /,    &
            "Based off of Swifter:", /,                                             &
            "Authors:", /,                                                          &
            "    The Purdue University Swiftest Development team ", /,              &
            "    Lead by David A. Minton ", /,                                      &
            "    Carlisle Wishard, Jennifer Pouplin, Jacob Elliott, Dana Singh.", /, &
            "Please address comments and questions to:", /,                         &
            "    David A. Minton", /,                                               &
            "    Department Earth, Atmospheric, & Planetary Sciences ", /,          &
            "    Purdue University", /,                                             &
            "    550 Stadium Mall Drive", /,                                        &
            "    West Lafayette, Indiana 47907", /,                                &
            "    765-494-3292 ", /,                                                 &
            "    daminton@purdue.edu", /,                                           &
            "Special thanks to Hal Levison, Martin Duncan, and David Kaufmann", /,  &
            "for the original SWIFTER and SWIFT codes that made this possible.", /, &
            "************************************************", /)


      return
   end subroutine swiftest_util_version


   module subroutine swiftest_util_sort_pl_canonical(pl)
      !! author: David A. Minton
      !!
      !! Puts the massive bodies in the order every run uses: by mass (or by ir3h for WHM), largest first, and bodies with equal
      !! keys by id. The order depends only on which bodies there are, not on the order they were in, so a restart, which reads
      !! the bodies in id order, reproduces the run bit for bit. After bodies are removed (pack keeps their order) or appended
      !! with larger ids, it nearly always leaves every body where it is, and then the rearrangement, which copies every
      !! component of every body, is skipped.
      use symba
      implicit none
      ! Arguments
      class(swiftest_pl), intent(inout) :: pl
         !! Swiftest massive body object
      ! Internals
      integer(I4B), dimension(:), allocatable :: ind

      if (pl%nbody == 0) return
      associate(npl => pl%nbody)
         select type(pl)
         class is (helio_pl)
            call swiftest_util_sort_key_then_id(-pl%Gmass(1:npl), pl%id(1:npl), ind)
         class is (whm_pl)
            call swiftest_util_sort_key_then_id(-pl%ir3h(1:npl), pl%id(1:npl), ind)
         class default
            call util_sort(pl%id(1:npl), ind)
         end select
      end associate
      if (.not. swiftest_util_sort_is_identity(ind)) call pl%rearrange(ind)

      return
   end subroutine swiftest_util_sort_pl_canonical


   pure module subroutine swiftest_util_sort_key_then_id(key, id, ind)
      !! author: David A. Minton
      !!
      !! Index array that orders bodies by key, ascending, and bodies with equal keys by id, ascending
      implicit none
      ! Arguments
      real(DP),     dimension(:),              intent(in)  :: key
         !! Sort key of each body
      integer(I4B), dimension(:),              intent(in)  :: id
         !! Id of each body
      integer(I4B), dimension(:), allocatable, intent(out) :: ind
         !! Index array: key(ind(:)) is in ascending order, and so is id(ind(:)) where keys are equal
      ! Internals
      integer(I4B) :: n, k0, k1
      integer(I4B), dimension(:), allocatable :: idx

      n = size(key)
      call util_sort(key, ind)
      k0 = 1
      do while (k0 < n)
         k1 = k0
         do while (k1 < n)
            if (key(ind(k1 + 1)) /= key(ind(k0))) exit
            k1 = k1 + 1
         end do
         if (k1 > k0) then
            if (allocated(idx)) deallocate(idx)
            call util_sort(id(ind(k0:k1)), idx)
            ind(k0:k1) = ind(k0 - 1 + idx(:))
         end if
         k0 = k1 + 1
      end do

      return
   end subroutine swiftest_util_sort_key_then_id


   pure module function swiftest_util_sort_is_identity(ind) result(lidentity)
      !! author: David A. Minton
      !!
      !! Tells whether a sorted index array is the identity permutation. A sort called after bodies are removed (which keeps
      !! their order) or appended to the end nearly always leaves them where they are, and rearranging every component of
      !! every body, the particle information strings included, would then only copy them in place
      implicit none
      ! Arguments
      integer(I4B), dimension(:), allocatable, intent(in) :: ind
         !! Sorted index array from util_sort
      ! Result
      logical                                             :: lidentity
         !! True if ind leaves every body where it is (or is not allocated), so rearranging by it would change nothing
      ! Internals
      integer(I4B) :: i

      lidentity = .true.
      if (.not. allocated(ind)) return
      do i = 1, size(ind)
         if (ind(i) /= i) then
            lidentity = .false.
            return
         end if
      end do

      return
   end function swiftest_util_sort_is_identity


   elemental module function swiftest_util_pair_interacts(Gm1, Gm2, GMtiny, GMfull) result(linteract)
      !! author: David A. Minton
      !!
      !! The rule that decides whether two massive bodies attract each other.
      !!
      !! A body with G*mass below GMtiny is semi-interacting. A pair is left out of the gravitational interaction when one of
      !! its bodies is semi-interacting and neither has G*mass of at least GMfull (taken as GMtiny when it is smaller):
      !!
      !! \( \text{excluded} \iff \min(Gm_1, Gm_2) < GM_{tiny} \;\text{and}\; \max(Gm_1, Gm_2) < \max(GM_{tiny}, GM_{full}) \)
      !!
      !! With GMfull <= GMtiny this is the SyMBA rule: only pairs of two semi-interacting bodies are excluded. A larger GMfull
      !! also excludes pairs of a semi-interacting body with a body between GMtiny and GMfull. With GMtiny = 0 every pair
      !! interacts.
      !!
      !! Everything that depends on which pairs interact uses this rule: the potential energy (whose loops write it out
      !! inline), the energy carried off by escaping bodies, the forces between bodies in close encounters, and the energy
      !! budget of collisional fragments. The forces and the energy then describe the same Hamiltonian, so the energy error
      !! measures integration error alone.
      implicit none
      ! Arguments
      real(DP), intent(in) :: Gm1
         !! G*mass of the first body
      real(DP), intent(in) :: Gm2
         !! G*mass of the second body
      real(DP), intent(in) :: GMtiny
         !! G*mass below which a body is semi-interacting
      real(DP), intent(in) :: GMfull
         !! G*mass at or above which a body interacts with semi-interacting bodies
      ! Result
      logical              :: linteract
         !! True if the two bodies attract each other

      linteract = .not. ((min(Gm1, Gm2) < GMtiny) .and. (max(Gm1, Gm2) < max(GMtiny, GMfull)))

      return
   end function swiftest_util_pair_interacts


   pure module function swiftest_util_binding_energy_change(GM, R, dGM, dR, GU) result(dbe)
      !! author: David A. Minton
      !!
      !! Change in the self-gravitational binding energy -3 G M**2 / (5 R) of a uniform sphere when G*M changes by dGM and R by
      !! dR. It is written in the changes themselves: the binding energy of the central body is usually orders of magnitude
      !! larger than the energy of the rest of the system, so a difference of the two totals would lose the change in its
      !! round-off.
      implicit none
      ! Arguments
      real(DP), intent(in) :: GM  !! G*mass of the body before the change
      real(DP), intent(in) :: R   !! Radius of the body before the change
      real(DP), intent(in) :: dGM !! Change in G*mass
      real(DP), intent(in) :: dR  !! Change in radius
      real(DP), intent(in) :: GU  !! Gravitational constant
      ! Result
      real(DP)             :: dbe !! Change in the binding energy

      if ((R <= 0.0_DP) .or. (R + dR <= 0.0_DP)) then
         dbe = 0.0_DP
         return
      end if
      ! M1**2 / R1 - M0**2 / R0 = ((2 M0 dM + dM**2) R0 - M0**2 dR) / (R0 R1)
      dbe = -3 * ((2 * GM * dGM + dGM**2) * R - GM**2 * dR) / (5 * GU * R * (R + dR))

      return
   end function swiftest_util_binding_energy_change


   pure module function swiftest_util_spin_energy_change_length(L, dLmag, I, dI) result(dke)
      !! author: David A. Minton
      !!
      !! Change in the spin energy L**2 / (2 I) of a body when the length of its spin angular momentum changes by dLmag and
      !! its moment of inertia by dI, written in the changes themselves (see swiftest_util_spin_energy_change). The
      !! direction of the spin does not enter, so turning it changes nothing.
      implicit none
      ! Arguments
      real(DP), intent(in) :: L     !! Length of the spin angular momentum before the change
      real(DP), intent(in) :: dLmag !! Change in that length
      real(DP), intent(in) :: I     !! Moment of inertia (about the spin axis) before the change
      real(DP), intent(in) :: dI    !! Change in the moment of inertia
      ! Result
      real(DP)             :: dke   !! Change in the spin energy

      if (I + dI <= 0.0_DP) then
         dke = 0.0_DP
      else if (I <= 0.0_DP) then
         dke = (L + dLmag)**2 / (2 * (I + dI))
      else
         dke = (dLmag * (2 * L + dLmag) - L * L * dI / I) / (2 * (I + dI))
      end if

      return
   end function swiftest_util_spin_energy_change_length


   pure module function swiftest_util_spin_energy_change(L, dL, I, dI) result(dke)
      !! author: David A. Minton
      !!
      !! Change in the spin energy |L|**2 / (2 I) of a body when its spin angular momentum changes by dL and its moment of
      !! inertia by dI, written in the changes themselves so that a small change in a large spin keeps its precision.
      implicit none
      ! Arguments
      real(DP), dimension(NDIM), intent(in) :: L   !! Spin angular momentum before the change
      real(DP), dimension(NDIM), intent(in) :: dL  !! Change in spin angular momentum
      real(DP),                  intent(in) :: I   !! Moment of inertia (about the spin axis) before the change
      real(DP),                  intent(in) :: dI  !! Change in the moment of inertia
      ! Result
      real(DP)                              :: dke !! Change in the spin energy

      if (I + dI <= 0.0_DP) then
         dke = 0.0_DP
      else if (I <= 0.0_DP) then
         dke = dot_product(L + dL, L + dL) / (2 * (I + dI))
      else
         ! |L1|**2 / I1 - |L0|**2 / I0 = dL . (2 L0 + dL) / I1 - |L0|**2 dI / (I0 I1)
         dke = (dot_product(dL, 2 * L + dL) - dot_product(L, L) * dI / I) / (2 * (I + dI))
      end if

      return
   end function swiftest_util_spin_energy_change


   module subroutine swiftest_util_mark_state_changed_system(self, param, lpositions)
      !! author: David A. Minton
      !!
      !! Mark the massive bodies and test particles so that the next step rebuilds whatever it carries over from the
      !! previous one. Called after an operator outside the orbital step, such as tides, changes the heliocentric state.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: self       !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param      !! Current run configuration parameters
      logical,                      intent(in)    :: lpositions !! True if the positions changed as well as the velocities

      self%pl%lfirst = .true.
      self%tp%lfirst = .true.

      return
   end subroutine swiftest_util_mark_state_changed_system


   module subroutine swiftest_util_register_ledger_entries_system(self, param)
      !! author: David A. Minton
      !!
      !! Registers a ledger entry for each process in this run that changes the energy, angular momentum, or mass of the
      !! nbody_system from outside the conservative N-body problem. The run's output then gets E_<name>, L_<name>, and
      !! GM_<name> columns for each one.
      !!
      !! The entries registered here are:
      !!
      !! - the non-gravitational forces (see swiftest_util_register_force_ledger_entries_system)
      !! - "discards": the energy, angular momentum, and mass of massive bodies removed by swiftest_discard_system
      !!
      !! Nothing is registered unless energy is tracked (param%lenergy).
      !!
      !! Extended integrators override this procedure to register their own processes. SyMBA accounts for its discards as
      !! collisions and escapes, so it leaves out "discards".
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: self
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param
         !! Current run configuration parameters
      ! Internals
      integer(I4B) :: id

      ! The ledger is part of the energy diagnostic, so it is kept only when energy is tracked
      if (.not. param%lenergy) return
      call self%register_force_ledger_entries(param)
      id = self%register_ledger("discards")

      return
   end subroutine swiftest_util_register_ledger_entries_system


   module subroutine swiftest_util_register_force_ledger_entries_system(self, param)
      !! author: David A. Minton
      !!
      !! Registers a ledger entry for each non-gravitational force on massive bodies active in this run:
      !!
      !! - "yarkovsky": the Yarkovsky force (param%lyarkovsky)
      !! - "tides": the tides (param%ltides) and the deformation of the figures that respond (param%lfigure_response)
      !! - "user_force": the user-supplied force of swiftest_user.f90 (param%lextra_force)
      !! - "external_perturbers": the tidal field of an external perturber simulation (param%lext_pert)
      !!
      !! Nothing is registered unless energy is tracked (param%lenergy).
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: self
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param
         !! Current run configuration parameters
      ! Internals
      integer(I4B) :: id

      if (.not. param%lenergy) return
      if (param%lyarkovsky) id = self%register_ledger("yarkovsky")
      if (param%lradiation) id = self%register_ledger("radiation")
      if (param%lyorp) id = self%register_ledger("yorp")
      if (param%ltides .or. param%lfigure_response) id = self%register_ledger("tides")
      if (param%lrotation) id = self%register_ledger("spin_precession")
      if (param%lextra_force) id = self%register_ledger("user_force")
      if (param%lext_pert) id = self%register_ledger("external_perturbers")

      return
   end subroutine swiftest_util_register_force_ledger_entries_system


   module function swiftest_util_register_ledger_system(self, name) result(id)
      !! author: David A. Minton
      !!
      !! Returns the index of the ledger entry with the given name, adding a new entry with zero totals if there is none.
      !! Names may contain letters, digits, and underscores, as they become part of output column names.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: self
         !! Swiftest nbody system object
      character(len=*),             intent(in)    :: name
         !! Name of the process
      ! Result
      integer(I4B)                                :: id
         !! Index of the ledger entry
      ! Internals
      type(swiftest_ledger_entry), dimension(:), allocatable :: tmp
      integer(I4B) :: i, n
      character(len=*), parameter :: VALID = "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_"

      id = self%get_ledger_id(name)
      if (id > 0) return

      if ((len_trim(name) == 0) .or. (len_trim(name) > NAMELEN) .or. (verify(trim(name), VALID) /= 0)) then
         write(*,*) "Invalid ledger entry name: '" // trim(name) // "'. Names must be 1 to ", NAMELEN, &
                    " letters, digits, or underscores"
         call base_util_exit(FAILURE)
      end if

      if (allocated(self%ledger)) then
         n = size(self%ledger)
      else
         n = 0
      end if
      allocate(tmp(n + 1))
      do i = 1, n
         tmp(i) = self%ledger(i)
      end do
      tmp(n + 1)%name = trim(name)
      call move_alloc(tmp, self%ledger)
      id = n + 1

      return
   end function swiftest_util_register_ledger_system


   pure module function swiftest_util_get_ledger_id_system(self, name) result(id)
      !! author: David A. Minton
      !!
      !! Returns the index of the ledger entry with the given name, or 0 if there is none.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(in) :: self
         !! Swiftest nbody system object
      character(len=*),             intent(in) :: name
         !! Name of the process
      ! Result
      integer(I4B)                             :: id
         !! Index of the ledger entry, or 0 if there is none
      ! Internals
      integer(I4B) :: i

      id = 0
      if (.not. allocated(self%ledger)) return
      do i = 1, size(self%ledger)
         if (self%ledger(i)%name == name) then
            id = i
            return
         end if
      end do

      return
   end function swiftest_util_get_ledger_id_system


   module subroutine swiftest_util_book_ledger_system(self, id, dE, dL, dGM)
      !! author: David A. Minton
      !!
      !! Adds a change in nbody_system energy, angular momentum, and/or G*mass to one ledger entry. Each change is the value
      !! after the process acted minus the value before.
      implicit none
      ! Arguments
      class(swiftest_nbody_system),        target, intent(inout) :: self
         !! Swiftest nbody system object
      integer(I4B),                        intent(in)    :: id
         !! Index of the ledger entry
      real(DP),                  optional, intent(in)    :: dE
         !! Change in nbody_system energy
      real(DP), dimension(NDIM), optional, intent(in)    :: dL
         !! Change in nbody_system angular momentum
      real(DP),                  optional, intent(in)    :: dGM
         !! Change in nbody_system G*mass

      if (.not. allocated(self%ledger)) return
      if ((id < 1) .or. (id > size(self%ledger))) return
      if (present(dE)) self%ledger(id)%E = self%ledger(id)%E + dE
      if (present(dL)) self%ledger(id)%L(:) = self%ledger(id)%L(:) + dL(:)
      if (present(dGM)) self%ledger(id)%GM = self%ledger(id)%GM + dGM

      return
   end subroutine swiftest_util_book_ledger_system


   module subroutine swiftest_util_generate_collision_system(self, param, t)
      !! author: David A. Minton
      !!
      !! Resolves the collision whose impactors the collider holds, by the collision model of the run (merge, bounce, or
      !! Fraggle). Called by collision_resolve_plpl after the impactors are consolidated. Each add-on is offered the
      !! collision first, in order, and the first that takes it resolves it instead.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: self
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Time of the collision
      ! Internals
      integer(I4B) :: i
      logical      :: lhandled

      if (allocated(self%addons)) then
         do i = 1, size(self%addons)
            call self%addons(i)%item%generate_collision(self, param, t, lhandled)
            if (lhandled) return
         end do
      end if
      call self%collider%generate(self, param, t)

      return
   end subroutine swiftest_util_generate_collision_system


   pure module subroutine swiftest_util_get_ledger_totals_system(self, E, L, GM)
      !! author: David A. Minton
      !!
      !! Sums the energy, angular momentum, and G*mass changes over all ledger entries.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(in)  :: self
         !! Swiftest nbody system object
      real(DP),                     intent(out) :: E
         !! Sum of the energy changes over all ledger entries
      real(DP), dimension(NDIM),    intent(out) :: L
         !! Sum of the angular momentum changes over all ledger entries
      real(DP),                     intent(out) :: GM
         !! Sum of the G*mass changes over all ledger entries
      ! Internals
      integer(I4B) :: i

      E = 0.0_DP
      L(:) = 0.0_DP
      GM = 0.0_DP
      if (.not. allocated(self%ledger)) return
      do i = 1, size(self%ledger)
         E = E + self%ledger(i)%E
         L(:) = L(:) + self%ledger(i)%L(:)
         GM = GM + self%ledger(i)%GM
      end do

      return
   end subroutine swiftest_util_get_ledger_totals_system


   module subroutine swiftest_util_begin_ledger_accel_system(self, pl)
      !! author: David A. Minton
      !!
      !! Sets aside the accelerations accumulated so far in pl%ah and zeroes them, so that the next acceleration routine
      !! writes the acceleration of its process alone. swiftest_util_end_ledger_accel_system then records it and restores
      !! the total. Computing the process's acceleration on its own, rather than as the difference of the totals before and
      !! after, keeps it accurate when it is many orders of magnitude smaller than gravity.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: self
         !! Swiftest nbody system object
      class(swiftest_pl),           intent(inout) :: pl
         !! Massive bodies whose accelerations are set aside
      ! Internals
      integer(I4B) :: i, npl

      npl = pl%nbody
      if (npl == 0) return
      if (allocated(self%ah_saved)) then
         if (size(self%ah_saved, 2) < npl) deallocate(self%ah_saved)
      end if
      if (.not. allocated(self%ah_saved)) allocate(self%ah_saved(NDIM, npl))
      do i = 1, npl
         self%ah_saved(:, i) = pl%ah(:, i)
         pl%ah(:, i) = 0.0_DP
      end do

      return
   end subroutine swiftest_util_begin_ledger_accel_system


   module subroutine swiftest_util_end_ledger_accel_system(self, pl, id)
      !! author: David A. Minton
      !!
      !! Records the acceleration that a ledger process has just written into pl%ah (after
      !! swiftest_util_begin_ledger_accel_system), and restores the total acceleration. The kick operator then books the
      !! work and torque of the recorded acceleration with swiftest_util_book_ledger_kick_system. The restored total is the
      !! same, bit for bit, as if the process had added its acceleration to the total directly.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: self
         !! Swiftest nbody system object
      class(swiftest_pl),           intent(inout) :: pl
         !! Massive bodies whose accelerations are restored
      integer(I4B),                 intent(in)    :: id
         !! Ledger entry of the process whose acceleration was just computed
      ! Internals
      integer(I4B) :: i, npl

      npl = pl%nbody
      if (npl == 0) return

      call self%store_ledger_accel(id, pl%ah(:, 1:npl))
      do i = 1, npl
         pl%ah(:, i) = self%ah_saved(:, i) + pl%ah(:, i)
      end do

      return
   end subroutine swiftest_util_end_ledger_accel_system


   module subroutine swiftest_util_store_ledger_accel_system(self, id, ah)
      !! author: David A. Minton
      !!
      !! Records the acceleration of a ledger process on the bodies, for swiftest_util_book_ledger_kick_system to book the
      !! work and torque of the next kick that uses it. The record of the process is made if it has none yet.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: self
         !! Swiftest nbody system object
      integer(I4B),                 intent(in)    :: id
         !! Ledger entry of the process
      real(DP), dimension(:,:),     intent(in)    :: ah
         !! The acceleration of the process on each body
      ! Internals
      type(swiftest_ledger_accel), dimension(:), allocatable :: tmp
      integer(I4B) :: i, k, n, npl

      npl = size(ah, 2)
      k = 0
      if (allocated(self%ledger_accel)) then
         do i = 1, size(self%ledger_accel)
            if (self%ledger_accel(i)%id == id) then
               k = i
               exit
            end if
         end do
         n = size(self%ledger_accel)
      else
         n = 0
      end if
      if (k == 0) then
         allocate(tmp(n + 1))
         do i = 1, n
            call move_alloc(self%ledger_accel(i)%ah, tmp(i)%ah)
            tmp(i)%id = self%ledger_accel(i)%id
            tmp(i)%nbody = self%ledger_accel(i)%nbody
            tmp(i)%lrate = self%ledger_accel(i)%lrate
            tmp(i)%rate = self%ledger_accel(i)%rate
         end do
         tmp(n + 1)%id = id
         call move_alloc(tmp, self%ledger_accel)
         k = n + 1
      end if

      associate(rec => self%ledger_accel(k))
         if (allocated(rec%ah)) then
            if (size(rec%ah, 2) < npl) deallocate(rec%ah)
         end if
         if (.not. allocated(rec%ah)) allocate(rec%ah(NDIM, max(npl, 1)))
         do i = 1, npl
            rec%ah(:, i) = ah(:, i)
         end do
         rec%nbody = npl
      end associate

      return
   end subroutine swiftest_util_store_ledger_accel_system


   module subroutine swiftest_util_set_ledger_rate_system(self, id, rate)
      !! author: David A. Minton
      !!
      !! Marks the recorded acceleration of a ledger process (swiftest_util_store_ledger_accel_system) to be booked by the
      !! rate at which the process changes the energy, rate * dt over a kick of length dt, in place of the work of the
      !! acceleration. The torque is still booked from the acceleration.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: self
         !! Swiftest nbody system object
      integer(I4B),                 intent(in)    :: id
         !! Ledger entry of the process
      real(DP),                     intent(in)    :: rate
         !! The rate at which the process changes the energy of the system
      ! Internals
      integer(I4B) :: k

      if (.not. allocated(self%ledger_accel)) return
      do k = 1, size(self%ledger_accel)
         if (self%ledger_accel(k)%id /= id) cycle
         self%ledger_accel(k)%lrate = .true.
         self%ledger_accel(k)%rate = rate
         exit
      end do

      return
   end subroutine swiftest_util_set_ledger_rate_system


   module subroutine swiftest_util_book_ledger_kick_system(self, pl, v, dt, lbarycentric)
      !! author: David A. Minton
      !!
      !! Books the work done and torque applied by each recorded ledger acceleration over one velocity kick.
      !!
      !! A kick changes each velocity by \( \Delta v_i = a_i \, dt \), where the total acceleration \( a_i \) is the sum of
      !! gravity and the ledger processes. The kinetic energy of the nbody_system is a quadratic function of the
      !! velocities, so its change over the kick is exactly
      !!
      !! \( \Delta KE = \sum_i m_i (v_{i,mid} - w_{mid}) \cdot \Delta v_i \)
      !!
      !! where \( v_{mid} \) is the velocity halfway through the kick and \( w \) is the velocity offset that comes from
      !! the central body: for barycentric velocities (democratic heliocentric integrators), the central body moves with
      !! \( w = -\sum_j Gm_j v_j / GM_{cb} \), and for heliocentric velocities (WHM), the barycenter moves with
      !! \( w = \sum_j Gm_j v_j / GM_{tot} \) relative to the central body. Splitting \( \Delta v_i \) into the part from
      !! each process gives each process's share of the energy change, and the shares add up to the total. The angular
      !! momentum change of process p is \( \sum_i m_i (r_i - c) \times a_{p,i} dt \), where c is zero for heliocentric
      !! positions under barycentric velocities, and the barycenter for WHM.
      !!
      !! Call this right after the kick, with the velocities after it; pl%ah must still hold the total acceleration used.
      !! A recorded acceleration is booked only if the number of bodies has not changed since it was recorded.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: self
         !! Swiftest nbody system object
      class(swiftest_pl),           intent(in)    :: pl
         !! Massive bodies that were just kicked with their total acceleration pl%ah
      real(DP), dimension(:,:),     intent(in)    :: v
         !! Velocities after the kick: barycentric (pl%vb) or heliocentric (pl%vh), as selected by lbarycentric
      real(DP),                     intent(in)    :: dt
         !! Length of the kick
      logical,                      intent(in)    :: lbarycentric
         !! True if v is barycentric with the central body velocity set by momentum balance (democratic heliocentric
         !! integrators); false if v is heliocentric (WHM)
      ! Internals
      integer(I4B) :: i, k, npl
      real(DP) :: GMsum, dE
      real(DP), dimension(NDIM) :: wsum, csum, w, c, dv, dL
      real(DP), dimension(:,:), allocatable :: vrel

      if (.not. allocated(self%ledger_accel)) return
      npl = pl%nbody
      if (npl == 0) return

      ! Velocities at the middle of the kick, relative to w, and the position offset c
      allocate(vrel(NDIM, npl))
      GMsum = 0.0_DP
      wsum(:) = 0.0_DP
      csum(:) = 0.0_DP
      do i = 1, npl
         if (.not. pl%lmask(i)) cycle
         vrel(:, i) = v(:, i) - 0.5_DP * pl%ah(:, i) * dt
         GMsum = GMsum + pl%Gmass(i)
         wsum(:) = wsum(:) + pl%Gmass(i) * vrel(:, i)
         csum(:) = csum(:) + pl%Gmass(i) * pl%rh(:, i)
      end do
      if (lbarycentric) then
         w(:) = -wsum(:) / self%cb%Gmass
         c(:) = 0.0_DP
      else
         w(:) = wsum(:) / (self%cb%Gmass + GMsum)
         c(:) = csum(:) / (self%cb%Gmass + GMsum)
      end if

      do k = 1, size(self%ledger_accel)
         associate(rec => self%ledger_accel(k))
            if (rec%nbody /= npl) cycle
            dE = 0.0_DP
            dL(:) = 0.0_DP
            do i = 1, npl
               if (.not. pl%lmask(i)) cycle
               dv(:) = rec%ah(:, i) * dt
               dE = dE + pl%mass(i) * dot_product(vrel(:, i) - w(:), dv(:))
               dL(:) = dL(:) + pl%mass(i) * ((pl%rh(:, i) - c(:)) .cross. dv(:))
            end do
            ! A field whose potential is part of the energy books only its explicit change in time
            if (rec%lrate) dE = rec%rate * dt
            call self%book_ledger(rec%id, dE=dE, dL=dL)
         end associate
      end do

      return
   end subroutine swiftest_util_book_ledger_kick_system

end submodule s_swiftest_util