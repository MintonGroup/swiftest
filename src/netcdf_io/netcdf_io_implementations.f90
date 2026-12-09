! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License 
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty 
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest. 
! If not, see: https://www.gnu.org/licenses. 

submodule (netcdf_io) s_netcdf_io_implementations
   use netcdf
contains

   module subroutine netcdf_io_add_new_var(self, name, xtype, dimids, varid, call_identifier)
      !! author: David A. Minton
      !!
      !! Adds a new variable to an existing open dataset by combining inq_varid, redef, def_var, and def_var_fill commands in one
      use, intrinsic :: ieee_arithmetic
      implicit none
      class(netcdf_parameters), intent(inout) :: self
      character(len=*), intent(in) :: name
      integer, intent(in) :: xtype
      integer, dimension(:), intent(in) :: dimids
      integer, intent(out) :: varid
      character(len=*), intent(in) :: call_identifier

      integer(I4B), parameter :: NO_FILL = 0
      integer(I4B) :: status
      character(len=STRMAX) :: errmsg
      real(DP) :: dfill
      real(SP) :: sfill

      associate(nc => self)
         dfill = ieee_value(dfill, IEEE_QUIET_NAN)
         sfill = ieee_value(sfill, IEEE_QUIET_NAN)

         status = nf90_inq_varid(nc%id, name, varid) 
         if (status /= NF90_NOERR) then
               write(errmsg,*) trim(adjustl(call_identifier)), "nf90_redef"
               call netcdf_io_check( nf90_redef(nc%id), errmsg)
               write(errmsg,*) trim(adjustl(call_identifier)), "nf90_def_var"
               call netcdf_io_check( nf90_def_var(nc%id, name, xtype, dimids, varid), errmsg)
               call nc%configure_var_storage(varid, call_identifier)
               write(errmsg,*) trim(adjustl(call_identifier)), "nf90_def_var_fill"
               select case(xtype)
               case(NF90_FLOAT) 
                  call netcdf_io_check( nf90_def_var_fill(nc%id, varid, NO_FILL, sfill), errmsg )
               case(NF90_DOUBLE)
                  call netcdf_io_check( nf90_def_var_fill(nc%id, varid, NO_FILL, dfill), errmsg )
               case(NF90_INT)
                  call netcdf_io_check( nf90_def_var_fill(nc%id, varid, NO_FILL, NF90_FILL_INT), errmsg )
               case(NF90_CHAR)
                  call netcdf_io_check( nf90_def_var_fill(nc%id, varid, NO_FILL, 0), errmsg )
               end select
               write(errmsg,*) trim(adjustl(call_identifier)), "nf90_enddef"
               call netcdf_io_check( nf90_enddef(nc%id), errmsg )

         end if
      end associate
      return
   end subroutine netcdf_io_add_new_var


   module subroutine netcdf_io_configure_var_storage(self, varid, call_identifier)
      !! author: David A. Minton
      !!
      !! Configures bounded HDF5 chunk sizes and lightweight shuffle + deflate_level=1 compression
      !! for a NetCDF-4 variable while the dataset is in define mode. Prevents NetCDF-C's default
      !! multi-unlimited chunking heuristics ([1448, 1448] for 2D and [3, 1, 1] for 3D variables)
      !! from bloating small files or creating millions of 24-byte B-tree chunks.
      implicit none
      class(netcdf_parameters), intent(inout) :: self
      integer(I4B),             intent(in)    :: varid
      character(len=*),         intent(in)    :: call_identifier

      integer(I4B), parameter :: CHUNK_1D_SERIES = 1024
      integer(I4B), parameter :: CHUNK_1D_BODY   = 256
      integer(I4B), parameter :: CHUNK_2D_BODY   = 128
      integer(I4B), parameter :: CHUNK_2D_TIME   = 64
      integer(I4B), parameter :: CHUNK_COLL      = 64
      integer(I4B), parameter :: DEFLATE_LVL     = 1

      integer(I4B) :: vartype, ndims, d, first_unlim_dimid, ishuffle, target_chunk
      integer(I8B) :: total_fixed_elems
      integer(I4B), dimension(:), allocatable :: dimids, dimlens, chunksizes
      character(len=STRMAX), dimension(:), allocatable :: dimnames
      logical, dimension(:), allocatable :: lunlim
      logical :: has_body_like, has_time_like
      character(len=STRMAX) :: errmsg, dname

      write(errmsg,*) trim(adjustl(call_identifier)), " nf90_inquire_variable"
      call netcdf_io_check( nf90_inquire_variable(self%id, varid, xtype=vartype, ndims=ndims), errmsg )
      if (ndims <= 0) return

      allocate(dimids(ndims), dimlens(ndims), chunksizes(ndims), dimnames(ndims), lunlim(ndims))
      call netcdf_io_check( nf90_inquire_variable(self%id, varid, dimids=dimids), errmsg )

      write(errmsg,*) trim(adjustl(call_identifier)), " nf90_inquire unlimitedDimId"
      call netcdf_io_check( nf90_inquire(self%id, unlimitedDimId=first_unlim_dimid), errmsg )

      has_body_like = .false.
      has_time_like = .false.
      total_fixed_elems = 1_I8B

      do d = 1, ndims
         write(errmsg,*) trim(adjustl(call_identifier)), " nf90_inquire_dimension"
         call netcdf_io_check( nf90_inquire_dimension(self%id, dimids(d), name=dimnames(d), len=dimlens(d)), errmsg )
         dname = trim(adjustl(dimnames(d)))

         if (first_unlim_dimid == -1) then
            lunlim(d) = .false.
         else
            lunlim(d) = (dimids(d) == first_unlim_dimid) &
               .or. (dimlens(d) == 0) &
               .or. (dname == "time") &
               .or. (dname == "name") &
               .or. (dname == "id") &
               .or. (dname == "collision_id") &
               .or. (dname == "collision_body")
         end if

         if (dname == "name" .or. dname == "id" .or. dname == "collision_body" .or. dname == "ringbin") then
            has_body_like = .true.
         end if
         if (dname == "time" .or. dname == "collision_id") then
            has_time_like = .true.
         end if

         if (.not. lunlim(d)) then
            total_fixed_elems = total_fixed_elems * max(int(dimlens(d), kind=I8B), 1_I8B)
         end if
      end do

      ! Leave tiny fixed-size coordinate/harmonic arrays (e.g. space(3), stage(32,2), c_lm) contiguous
      if ((.not. any(lunlim(:))) .and. (total_fixed_elems <= int(CHUNK_1D_BODY, kind=I8B))) return

      do d = 1, ndims
         dname = trim(adjustl(dimnames(d)))
         select case (dname)
         case ("time")
            if (has_body_like) then
               target_chunk = CHUNK_2D_TIME
            else
               target_chunk = CHUNK_1D_SERIES
            end if
         case ("collision_id")
            if (has_body_like) then
               target_chunk = CHUNK_COLL
            else if (ndims == 1) then
               target_chunk = CHUNK_1D_SERIES
            else
               target_chunk = CHUNK_1D_BODY
            end if
         case ("name", "id")
            if (has_time_like) then
               target_chunk = CHUNK_2D_BODY
            else
               target_chunk = CHUNK_1D_BODY
            end if
         case ("collision_body")
            if (has_time_like) then
               target_chunk = CHUNK_COLL
            else
               target_chunk = CHUNK_1D_BODY
            end if
         case default
            target_chunk = min(max(dimlens(d), 1), CHUNK_1D_BODY)
         end select

         if ((.not. lunlim(d)) .and. (dimlens(d) > 0)) then
            chunksizes(d) = min(target_chunk, dimlens(d))
         else
            chunksizes(d) = target_chunk
         end if
      end do

      write(errmsg,*) trim(adjustl(call_identifier)), " nf90_def_var_chunking"
      call netcdf_io_check( nf90_def_var_chunking(self%id, varid, NF90_CHUNKED, chunksizes), errmsg )

      ishuffle = merge(1, 0, vartype /= NF90_CHAR)
      write(errmsg,*) trim(adjustl(call_identifier)), " nf90_def_var_deflate"
      call netcdf_io_check( nf90_def_var_deflate(self%id, varid, shuffle=ishuffle, deflate=1, deflate_level=DEFLATE_LVL), errmsg )

      return
   end subroutine netcdf_io_configure_var_storage

   module subroutine netcdf_io_check(status, call_identifier)
      !! author: Carlisle A. Wishard, Dana Singh, and David A. Minton
      !!
      !! Checks the status of all NetCDF operations to catch errors
      implicit none
      ! Arguments
      integer, intent (in) :: status 
         !! The status code returned by a NetCDF function
      character(len=*), intent(in), optional :: call_identifier 
         !! String that indicates which calling function caused the error for diagnostic purposes

      if(status /= NF90_NOERR) then
         if (present(call_identifier)) write(*,*) "NetCDF error in ",trim(call_identifier)
         write(*,*) trim(nf90_strerror(status))
         call base_util_exit(FAILURE)
      end if

      return
   end subroutine netcdf_io_check


   module subroutine netcdf_io_close(self)
      !! author: Carlisle A. Wishard, Dana Singh, and David A. Minton
      !!
      !! Closes a NetCDF file
      implicit none
      ! Arguments
      class(netcdf_parameters),   intent(inout) :: self   !! Parameters used to identify a particular NetCDF dataset
      character(namelen) :: message

      if (self%lfile_is_open) then
#ifdef COARRAY
         write(message,*) this_image()
         message = "netcdf_io_close on image " // trim(adjustl(message))
#else
         message = "netcdf_io_close"
#endif
         call netcdf_io_check( nf90_close(self%id), message)
         self%lfile_is_open = .false.
      end if

      return
   end subroutine netcdf_io_close


   module subroutine netcdf_io_find_tslot(self, t, tslot)
      !! author: David A. Minton
      !! 
      !! Given an open NetCDF file and a value of time t, finds the index of the time value (aka the time slot) to place a new set 
      !! of data.  The returned value of tslot will correspond to the first index value where the value of t is greater than or 
      !! equal to the saved time value.
      use, intrinsic :: ieee_exceptions
      use, intrinsic :: ieee_arithmetic
      implicit none
      ! Arguments
      class(netcdf_parameters), intent(inout) :: self  !! Parameters used to identify a particular NetCDF dataset
      real(DP),                 intent(in)    :: t     !! The value of time to search for
      integer(I4B),             intent(out)   :: tslot !! The index of the time slot where this data belongs
      ! Internals
      real(DP), dimension(:), allocatable :: tvals
      integer(I4B) :: i
      logical, dimension(size(IEEE_ALL))      :: fpe_halting_modes

      call ieee_get_halting_mode(IEEE_ALL,fpe_halting_modes)  ! Save the current halting modes so we can turn them off temporarily
      call ieee_set_halting_mode(IEEE_ALL,.false.)

      if (.not.self%lfile_is_open) return
      tslot = 0

      call netcdf_io_check( nf90_inquire_dimension(self%id, self%time_dimid, self%time_dimname, len=self%max_tslot), &
                             "netcdf_io_find_tslot nf90_inquire_dimension max_tslot"  )
      if (self%max_tslot > 0) then
         allocate(tvals(self%max_tslot))
         call netcdf_io_check( nf90_get_var(self%id, self%time_varid, tvals(:), start=[1]), "netcdf_io_find_tslot get_var"  )
         where(.not.ieee_is_normal(tvals(:))) tvals(:) = huge(1.0_DP)
      else
         allocate(tvals(1))
         tvals(1) = huge(1.0_DP)
         self%max_tslot = 1
      end if

      tslot = 1
      do i = 1, self%max_tslot
         if (t <= tvals(tslot)) exit
         tslot = tslot + 1
      end do
      self%max_tslot = max(self%max_tslot, tslot)
      self%tslot = tslot

      call ieee_set_halting_mode(IEEE_ALL,fpe_halting_modes)

      return
   end subroutine netcdf_io_find_tslot


   module subroutine netcdf_io_find_idslot(self, id, idslot)
      !! author: David A. Minton
      !! 
      !! Given an open NetCDF file and a value of id, finds the index of the id value (aka the id slot) to place a new set of data.
      !! The returned value of idslot will correspond to the first index value where the value of id is greater than or equal to the
      !! saved id value.
      implicit none
      ! Arguments
      class(netcdf_parameters), intent(inout) :: self   !! Parameters used to identify a particular NetCDF dataset
      integer(I4B),             intent(in)    :: id     !! The value of id to search for
      integer(I4B),             intent(out)   :: idslot !! The index of the id slot where this data belongs
      ! Internals
      integer(I4B), dimension(:), allocatable :: idvals

      if (.not.self%lfile_is_open) return

      if (.not.allocated(self%idvals)) call self%get_idvals()
      self%max_idslot = size(self%idvals)
      idslot = id + 1 
      if (idslot > self%max_idslot) then

         ! Update the idvals array
         allocate(idvals(idslot))
         idvals(:) = NF90_FILL_INT 
         idvals(1:self%max_idslot) = self%idvals(1:self%max_idslot)
         idvals(idslot) = id
         call move_alloc(idvals, self%idvals) 
         self%max_idslot = idslot
      end if

      self%idslot = idslot

      return
   end subroutine netcdf_io_find_idslot


   module subroutine netcdf_io_get_idvals(self)
      !! author: David A. Minton
      !! 
      !! Gets a full list of id values 
      implicit none
      ! Arguments
      class(netcdf_parameters), intent(inout) :: self   
         !! Parameters used to identify a particular NetCDF dataset
      ! Internals

      if (.not.self%lfile_is_open) return

      if (allocated(self%idvals)) deallocate(self%idvals)
      call netcdf_io_check( nf90_inquire_dimension(self%id, self%name_dimid, self%name_dimname, len=self%max_idslot), &
                           "netcdf_io_find_tslot nf90_inquire_dimension max_tslot"  )
      if (self%max_idslot > 0) then
         allocate(self%idvals(self%max_idslot))
         call netcdf_io_check( nf90_get_var(self%id, self%id_varid, self%idvals(:), start=[1]), "netcdf_io_find_idslot get_var" )
      else
         allocate(self%idvals(1))
         self%idvals(1) = 0
      end if

      return
   end subroutine netcdf_io_get_idvals


   module subroutine netcdf_io_sync(self)
      !! author: David A. Minton
      !!
      !! Syncrhonize the disk and memory buffer of the NetCDF file (e.g. commit the frame files stored in memory to disk) 
      !!    
      implicit none
      ! Arguments
      class(netcdf_parameters), intent(inout) :: self !! Parameters used to identify a particular NetCDF dataset

      call netcdf_io_check( nf90_sync(self%id), "netcdf_io_sync nf90_sync"  )

      return
   end subroutine netcdf_io_sync



end submodule s_netcdf_io_implementations
