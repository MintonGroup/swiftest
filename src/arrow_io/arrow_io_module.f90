! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

module arrow_io
   !! author: The Purdue Swiftest Team - David A. Minton
   !!
   !! Fortran 2008 interface to Swiftest's vendored C99 Apache Arrow IPC (nanoarrow_ipc) reader and writer.
   !! Consolidated in a single module (rather than a separate submodule) to avoid a gfortran 13/14 internal
   !! compiler error (`gfc_typename(): Undefined type`) when generating `.smod` files for C-interoperable types.
   use, intrinsic :: iso_c_binding, only: c_ptr, c_null_ptr, c_int32_t, c_int64_t, c_char, c_null_char, c_associated, c_loc
   use, intrinsic :: iso_fortran_env, only: ERROR_UNIT
   use globals
   use base
   implicit none
   private

   public :: ARROW_INT32, ARROW_INT64, ARROW_UINT8, ARROW_FLOAT32, ARROW_FLOAT64, &
             ARROW_FIXED_LIST_F32, ARROW_FIXED_LIST_F64, ARROW_UTF8
   public :: ARROW_MODE_REPLACE, ARROW_MODE_APPEND
   public :: arrow_schema, arrow_writer, arrow_reader
   public :: arrow_io_check, arrow_io_last_error, arrow_io_mkdir_p, &
             arrow_io_truncate_batches, arrow_io_truncate_rows

   ! Column type tags (must match enum SwiftestArrowColType in swiftest_arrow_c.h)
   integer(I4B), parameter :: ARROW_INT32          = 1_I4B
   integer(I4B), parameter :: ARROW_INT64          = 2_I4B
   integer(I4B), parameter :: ARROW_UINT8          = 3_I4B
   integer(I4B), parameter :: ARROW_FLOAT32        = 4_I4B
   integer(I4B), parameter :: ARROW_FLOAT64        = 5_I4B
   integer(I4B), parameter :: ARROW_FIXED_LIST_F32 = 6_I4B
   integer(I4B), parameter :: ARROW_FIXED_LIST_F64 = 7_I4B
   integer(I4B), parameter :: ARROW_UTF8           = 8_I4B

   ! Stream open modes (must match enum SwiftestArrowOpenMode in swiftest_arrow_c.h)
   integer(I4B), parameter :: ARROW_MODE_REPLACE   = 0_I4B
   integer(I4B), parameter :: ARROW_MODE_APPEND    = 1_I4B

   type :: arrow_schema
      type(c_ptr)  :: handle = c_null_ptr
      integer(I4B) :: ncols  = 0_I4B
   contains
      procedure :: init    => arrow_io_schema_init
      procedure :: set_col => arrow_io_schema_set_col
      procedure :: destroy => arrow_io_schema_destroy
      final     ::            arrow_io_final_schema
   end type arrow_schema

   type :: arrow_writer
      type(c_ptr)  :: handle        = c_null_ptr
      integer(I8B) :: current_nrows = 0_I8B
      logical      :: is_open       = .false.
   contains
      procedure :: open          => arrow_io_writer_open
      procedure :: begin_batch   => arrow_io_writer_begin_batch
      procedure :: set_col_i4b   => arrow_io_writer_set_col_i4b
      procedure :: set_col_i8b   => arrow_io_writer_set_col_i8b
      procedure :: set_col_dp_1d => arrow_io_writer_set_col_dp_1d
      procedure :: set_col_dp_2d => arrow_io_writer_set_col_dp_2d
      procedure :: set_col_utf8  => arrow_io_writer_set_col_utf8
      generic   :: set_col       => set_col_i4b, set_col_i8b, set_col_dp_1d, set_col_dp_2d, set_col_utf8
      procedure :: write_batch   => arrow_io_writer_write_batch
      procedure :: close         => arrow_io_writer_close
      final     ::                  arrow_io_final_writer
   end type arrow_writer

   type :: arrow_reader
      type(c_ptr)  :: handle        = c_null_ptr
      integer(I8B) :: nbatches      = 0_I8B
      integer(I4B) :: ncols         = 0_I4B
      integer(I8B) :: current_nrows = 0_I8B
      logical      :: is_open       = .false.
   contains
      procedure :: open          => arrow_io_reader_open
      procedure :: has_col       => arrow_io_reader_has_col
      procedure :: read_batch    => arrow_io_reader_read_batch
      procedure :: get_col_i4b   => arrow_io_reader_get_col_i4b
      procedure :: get_col_i8b   => arrow_io_reader_get_col_i8b
      procedure :: get_col_dp_1d => arrow_io_reader_get_col_dp_1d
      procedure :: get_col_dp_2d => arrow_io_reader_get_col_dp_2d
      procedure :: get_col_utf8  => arrow_io_reader_get_col_utf8
      generic   :: get_col       => get_col_i4b, get_col_i8b, get_col_dp_1d, get_col_dp_2d, get_col_utf8
      procedure :: close         => arrow_io_reader_close
      final     ::                  arrow_io_final_reader
   end type arrow_reader

   interface
      function c_arrow_mkdir_p(dirpath) bind(C, name="swiftest_arrow_mkdir_p") result(rc)
         import :: c_char, c_int32_t
         character(kind=c_char), dimension(*), intent(in) :: dirpath
         integer(c_int32_t) :: rc
      end function c_arrow_mkdir_p

      subroutine c_arrow_last_error(out_buf, buf_len) bind(C, name="swiftest_arrow_last_error")
         import :: c_char, c_int32_t
         character(kind=c_char), dimension(*), intent(out) :: out_buf
         integer(c_int32_t), value :: buf_len
      end subroutine c_arrow_last_error

      function c_arrow_schema_new(ncols, out_handle) bind(C, name="swiftest_arrow_schema_new") result(rc)
         import :: c_int32_t, c_ptr
         integer(c_int32_t), value :: ncols
         type(c_ptr), intent(out) :: out_handle
         integer(c_int32_t) :: rc
      end function c_arrow_schema_new

      function c_arrow_schema_set_col(handle, col_idx, name, col_type, list_size) &
            bind(C, name="swiftest_arrow_schema_set_col") result(rc)
         import :: c_ptr, c_int32_t, c_char
         type(c_ptr), value :: handle
         integer(c_int32_t), value :: col_idx
         character(kind=c_char), dimension(*), intent(in) :: name
         integer(c_int32_t), value :: col_type
         integer(c_int32_t), value :: list_size
         integer(c_int32_t) :: rc
      end function c_arrow_schema_set_col

      subroutine c_arrow_schema_free(handle) bind(C, name="swiftest_arrow_schema_free")
         import :: c_ptr
         type(c_ptr), value :: handle
      end subroutine c_arrow_schema_free

      function c_arrow_writer_open(filepath, schema_handle, open_mode, out_writer) &
            bind(C, name="swiftest_arrow_writer_open") result(rc)
         import :: c_char, c_ptr, c_int32_t
         character(kind=c_char), dimension(*), intent(in) :: filepath
         type(c_ptr), value :: schema_handle
         integer(c_int32_t), value :: open_mode
         type(c_ptr), intent(out) :: out_writer
         integer(c_int32_t) :: rc
      end function c_arrow_writer_open

      function c_arrow_batch_begin(writer_handle, nrows) bind(C, name="swiftest_arrow_batch_begin") result(rc)
         import :: c_ptr, c_int64_t, c_int32_t
         type(c_ptr), value :: writer_handle
         integer(c_int64_t), value :: nrows
         integer(c_int32_t) :: rc
      end function c_arrow_batch_begin

      function c_arrow_batch_set_int32(writer_handle, col_idx, data, nrows) &
            bind(C, name="swiftest_arrow_batch_set_int32") result(rc)
         import :: c_ptr, c_int32_t, c_int64_t
         type(c_ptr), value :: writer_handle
         integer(c_int32_t), value :: col_idx
         type(c_ptr), value :: data
         integer(c_int64_t), value :: nrows
         integer(c_int32_t) :: rc
      end function c_arrow_batch_set_int32

      function c_arrow_batch_set_int64(writer_handle, col_idx, data, nrows) &
            bind(C, name="swiftest_arrow_batch_set_int64") result(rc)
         import :: c_ptr, c_int32_t, c_int64_t
         type(c_ptr), value :: writer_handle
         integer(c_int32_t), value :: col_idx
         type(c_ptr), value :: data
         integer(c_int64_t), value :: nrows
         integer(c_int32_t) :: rc
      end function c_arrow_batch_set_int64

      function c_arrow_batch_set_double(writer_handle, col_idx, data, nrows) &
            bind(C, name="swiftest_arrow_batch_set_double") result(rc)
         import :: c_ptr, c_int32_t, c_int64_t
         type(c_ptr), value :: writer_handle
         integer(c_int32_t), value :: col_idx
         type(c_ptr), value :: data
         integer(c_int64_t), value :: nrows
         integer(c_int32_t) :: rc
      end function c_arrow_batch_set_double

      function c_arrow_batch_set_utf8_fixed(writer_handle, col_idx, char_buf, elem_len, nrows) &
            bind(C, name="swiftest_arrow_batch_set_utf8_fixed") result(rc)
         import :: c_ptr, c_int32_t, c_int64_t
         type(c_ptr), value :: writer_handle
         integer(c_int32_t), value :: col_idx
         type(c_ptr), value :: char_buf
         integer(c_int32_t), value :: elem_len
         integer(c_int64_t), value :: nrows
         integer(c_int32_t) :: rc
      end function c_arrow_batch_set_utf8_fixed

      function c_arrow_batch_write(writer_handle) bind(C, name="swiftest_arrow_batch_write") result(rc)
         import :: c_ptr, c_int32_t
         type(c_ptr), value :: writer_handle
         integer(c_int32_t) :: rc
      end function c_arrow_batch_write

      function c_arrow_writer_close(writer_handle) bind(C, name="swiftest_arrow_writer_close") result(rc)
         import :: c_ptr, c_int32_t
         type(c_ptr), value :: writer_handle
         integer(c_int32_t) :: rc
      end function c_arrow_writer_close

      function c_arrow_stream_truncate_batches(filepath, keep_nbatches) &
            bind(C, name="swiftest_arrow_stream_truncate_batches") result(rc)
         import :: c_char, c_int64_t, c_int32_t
         character(kind=c_char), dimension(*), intent(in) :: filepath
         integer(c_int64_t), value :: keep_nbatches
         integer(c_int32_t) :: rc
      end function c_arrow_stream_truncate_batches

      function c_arrow_stream_truncate_rows(filepath, keep_nrows) &
            bind(C, name="swiftest_arrow_stream_truncate_rows") result(rc)
         import :: c_char, c_int64_t, c_int32_t
         character(kind=c_char), dimension(*), intent(in) :: filepath
         integer(c_int64_t), value :: keep_nrows
         integer(c_int32_t) :: rc
      end function c_arrow_stream_truncate_rows

      function c_arrow_reader_open(filepath, out_reader, out_nbatches, out_ncols) &
            bind(C, name="swiftest_arrow_reader_open") result(rc)
         import :: c_char, c_ptr, c_int64_t, c_int32_t
         character(kind=c_char), dimension(*), intent(in) :: filepath
         type(c_ptr), intent(out) :: out_reader
         integer(c_int64_t), intent(out) :: out_nbatches
         integer(c_int32_t), intent(out) :: out_ncols
         integer(c_int32_t) :: rc
      end function c_arrow_reader_open

      function c_arrow_reader_has_col(reader_handle, col_name, out_col_type, out_list_size) &
            bind(C, name="swiftest_arrow_reader_has_col") result(found)
         import :: c_ptr, c_char, c_int32_t
         type(c_ptr), value :: reader_handle
         character(kind=c_char), dimension(*), intent(in) :: col_name
         integer(c_int32_t), intent(out) :: out_col_type
         integer(c_int32_t), intent(out) :: out_list_size
         integer(c_int32_t) :: found
      end function c_arrow_reader_has_col

      function c_arrow_reader_read_batch(reader_handle, batch_idx, out_nrows) &
            bind(C, name="swiftest_arrow_reader_read_batch") result(rc)
         import :: c_ptr, c_int64_t, c_int32_t
         type(c_ptr), value :: reader_handle
         integer(c_int64_t), value :: batch_idx
         integer(c_int64_t), intent(out) :: out_nrows
         integer(c_int32_t) :: rc
      end function c_arrow_reader_read_batch

      function c_arrow_reader_get_int32(reader_handle, col_name, out_buf, max_rows) &
            bind(C, name="swiftest_arrow_reader_get_int32") result(rc)
         import :: c_ptr, c_char, c_int64_t, c_int32_t
         type(c_ptr), value :: reader_handle
         character(kind=c_char), dimension(*), intent(in) :: col_name
         type(c_ptr), value :: out_buf
         integer(c_int64_t), value :: max_rows
         integer(c_int32_t) :: rc
      end function c_arrow_reader_get_int32

      function c_arrow_reader_get_int64(reader_handle, col_name, out_buf, max_rows) &
            bind(C, name="swiftest_arrow_reader_get_int64") result(rc)
         import :: c_ptr, c_char, c_int64_t, c_int32_t
         type(c_ptr), value :: reader_handle
         character(kind=c_char), dimension(*), intent(in) :: col_name
         type(c_ptr), value :: out_buf
         integer(c_int64_t), value :: max_rows
         integer(c_int32_t) :: rc
      end function c_arrow_reader_get_int64

      function c_arrow_reader_get_double(reader_handle, col_name, out_buf, max_elems) &
            bind(C, name="swiftest_arrow_reader_get_double") result(rc)
         import :: c_ptr, c_char, c_int64_t, c_int32_t
         type(c_ptr), value :: reader_handle
         character(kind=c_char), dimension(*), intent(in) :: col_name
         type(c_ptr), value :: out_buf
         integer(c_int64_t), value :: max_elems
         integer(c_int32_t) :: rc
      end function c_arrow_reader_get_double

      function c_arrow_reader_get_utf8_fixed(reader_handle, col_name, out_char_buf, elem_len, max_rows) &
            bind(C, name="swiftest_arrow_reader_get_utf8_fixed") result(rc)
         import :: c_ptr, c_char, c_int32_t, c_int64_t
         type(c_ptr), value :: reader_handle
         character(kind=c_char), dimension(*), intent(in) :: col_name
         type(c_ptr), value :: out_char_buf
         integer(c_int32_t), value :: elem_len
         integer(c_int64_t), value :: max_rows
         integer(c_int32_t) :: rc
      end function c_arrow_reader_get_utf8_fixed

      subroutine c_arrow_reader_close(reader_handle) bind(C, name="swiftest_arrow_reader_close")
         import :: c_ptr
         type(c_ptr), value :: reader_handle
      end subroutine c_arrow_reader_close
   end interface

contains

   pure function to_c_str(f_str) result(c_arr)
      character(len=*), intent(in) :: f_str
      character(kind=c_char, len=1), dimension(:), allocatable :: c_arr
      character(len=:), allocatable :: trimmed
      integer :: i, n

      trimmed = trim(adjustl(f_str))
      n = len(trimmed)
      allocate(c_arr(n + 1))
      do i = 1, n
         c_arr(i) = trimmed(i:i)
      end do
      c_arr(n + 1) = c_null_char
   end function to_c_str


   function arrow_io_last_error() result(f_err)
      implicit none
      character(len=:), allocatable :: f_err
      character(kind=c_char, len=1), dimension(512) :: c_err
      character(len=512) :: buf
      integer :: i

      call c_arrow_last_error(c_err, 512_c_int32_t)
      do i = 1, 512
         buf(i:i) = c_err(i)
      end do
      f_err = trim(buf)
   end function arrow_io_last_error


   subroutine arrow_io_check(status, call_identifier, iostat)
      implicit none
      integer(I4B), intent(in) :: status
      character(len=*), intent(in), optional :: call_identifier
      integer(I4B), intent(out), optional :: iostat
      character(len=:), allocatable :: f_err

      if (present(iostat)) then
         iostat = status
         return
      end if

      if (status /= 0_I4B) then
         f_err = arrow_io_last_error()
         if (present(call_identifier)) then
            write(ERROR_UNIT, *) "Arrow I/O error in ", trim(call_identifier)
         end if
         write(ERROR_UNIT, *) f_err
         flush(ERROR_UNIT)
         flush(OUTPUT_UNIT)
         call base_util_exit(FAILURE)
      end if
   end subroutine arrow_io_check


   subroutine arrow_io_mkdir_p(dirpath, call_identifier, iostat)
      implicit none
      character(len=*), intent(in) :: dirpath
      character(len=*), intent(in), optional :: call_identifier
      integer(I4B), intent(out), optional :: iostat
      integer(I4B) :: rc

      rc = c_arrow_mkdir_p(to_c_str(dirpath))
      call arrow_io_check(rc, call_identifier, iostat)
   end subroutine arrow_io_mkdir_p


   subroutine arrow_io_truncate_batches(filepath, keep_nbatches, call_identifier, iostat)
      implicit none
      character(len=*), intent(in) :: filepath
      integer(I8B), intent(in) :: keep_nbatches
      character(len=*), intent(in), optional :: call_identifier
      integer(I4B), intent(out), optional :: iostat
      integer(I4B) :: rc

      rc = c_arrow_stream_truncate_batches(to_c_str(filepath), int(keep_nbatches, c_int64_t))
      call arrow_io_check(rc, call_identifier, iostat)
   end subroutine arrow_io_truncate_batches


   subroutine arrow_io_truncate_rows(filepath, keep_nrows, call_identifier, iostat)
      implicit none
      character(len=*), intent(in) :: filepath
      integer(I8B), intent(in) :: keep_nrows
      character(len=*), intent(in), optional :: call_identifier
      integer(I4B), intent(out), optional :: iostat
      integer(I4B) :: rc

      rc = c_arrow_stream_truncate_rows(to_c_str(filepath), int(keep_nrows, c_int64_t))
      call arrow_io_check(rc, call_identifier, iostat)
   end subroutine arrow_io_truncate_rows


   subroutine arrow_io_schema_init(self, ncols, call_identifier, iostat)
      implicit none
      class(arrow_schema), intent(inout) :: self
      integer(I4B), intent(in) :: ncols
      character(len=*), intent(in), optional :: call_identifier
      integer(I4B), intent(out), optional :: iostat
      integer(I4B) :: rc

      call self%destroy()
      rc = c_arrow_schema_new(int(ncols, c_int32_t), self%handle)
      call arrow_io_check(rc, call_identifier, iostat)
      if (rc == 0_I4B) self%ncols = ncols
   end subroutine arrow_io_schema_init


   subroutine arrow_io_schema_set_col(self, col_idx, name, col_type, list_size, call_identifier, iostat)
      implicit none
      class(arrow_schema), intent(inout) :: self
      integer(I4B), intent(in) :: col_idx
      character(len=*), intent(in) :: name
      integer(I4B), intent(in) :: col_type
      integer(I4B), intent(in), optional :: list_size
      character(len=*), intent(in), optional :: call_identifier
      integer(I4B), intent(out), optional :: iostat
      integer(I4B) :: lsize, rc

      lsize = 1_I4B
      if (present(list_size)) lsize = list_size
      ! Convert 1-based Fortran column index to 0-based C index
      rc = c_arrow_schema_set_col(self%handle, int(col_idx - 1_I4B, c_int32_t), to_c_str(name), &
                                  int(col_type, c_int32_t), int(lsize, c_int32_t))
      call arrow_io_check(rc, call_identifier, iostat)
   end subroutine arrow_io_schema_set_col


   subroutine arrow_io_schema_destroy(self)
      implicit none
      class(arrow_schema), intent(inout) :: self

      if (c_associated(self%handle)) then
         call c_arrow_schema_free(self%handle)
         self%handle = c_null_ptr
      end if
      self%ncols = 0_I4B
   end subroutine arrow_io_schema_destroy


   subroutine arrow_io_final_schema(self)
      implicit none
      type(arrow_schema), intent(inout) :: self
      call self%destroy()
   end subroutine arrow_io_final_schema


   subroutine arrow_io_writer_open(self, filepath, schema, append, call_identifier, iostat)
      implicit none
      class(arrow_writer), intent(inout) :: self
      character(len=*), intent(in) :: filepath
      type(arrow_schema), intent(in) :: schema
      logical, intent(in), optional :: append
      character(len=*), intent(in), optional :: call_identifier
      integer(I4B), intent(out), optional :: iostat
      integer(I4B) :: mode, rc

      call self%close()
      mode = ARROW_MODE_REPLACE
      if (present(append)) then
         if (append) mode = ARROW_MODE_APPEND
      end if

      rc = c_arrow_writer_open(to_c_str(filepath), schema%handle, int(mode, c_int32_t), self%handle)
      call arrow_io_check(rc, call_identifier, iostat)
      if (rc == 0_I4B) then
         self%is_open = .true.
         self%current_nrows = 0_I8B
      end if
   end subroutine arrow_io_writer_open


   subroutine arrow_io_writer_begin_batch(self, nrows, call_identifier, iostat)
      implicit none
      class(arrow_writer), intent(inout) :: self
      integer(I8B), intent(in) :: nrows
      character(len=*), intent(in), optional :: call_identifier
      integer(I4B), intent(out), optional :: iostat
      integer(I4B) :: rc

      rc = c_arrow_batch_begin(self%handle, int(nrows, c_int64_t))
      call arrow_io_check(rc, call_identifier, iostat)
      if (rc == 0_I4B) self%current_nrows = nrows
   end subroutine arrow_io_writer_begin_batch


   subroutine arrow_io_writer_set_col_i4b(self, col_idx, data, call_identifier, iostat)
      implicit none
      class(arrow_writer), intent(inout) :: self
      integer(I4B), intent(in) :: col_idx
      integer(I4B), dimension(:), contiguous, target, intent(in) :: data
      character(len=*), intent(in), optional :: call_identifier
      integer(I4B), intent(out), optional :: iostat
      type(c_ptr) :: ptr
      integer(I8B) :: n
      integer(I4B) :: rc

      n = size(data, kind=I8B)
      if (n > 0_I8B) then
         ptr = c_loc(data(1))
      else
         ptr = c_null_ptr
      end if
      rc = c_arrow_batch_set_int32(self%handle, int(col_idx - 1_I4B, c_int32_t), ptr, int(n, c_int64_t))
      call arrow_io_check(rc, call_identifier, iostat)
   end subroutine arrow_io_writer_set_col_i4b


   subroutine arrow_io_writer_set_col_i8b(self, col_idx, data, call_identifier, iostat)
      implicit none
      class(arrow_writer), intent(inout) :: self
      integer(I4B), intent(in) :: col_idx
      integer(I8B), dimension(:), contiguous, target, intent(in) :: data
      character(len=*), intent(in), optional :: call_identifier
      integer(I4B), intent(out), optional :: iostat
      type(c_ptr) :: ptr
      integer(I8B) :: n
      integer(I4B) :: rc

      n = size(data, kind=I8B)
      if (n > 0_I8B) then
         ptr = c_loc(data(1))
      else
         ptr = c_null_ptr
      end if
      rc = c_arrow_batch_set_int64(self%handle, int(col_idx - 1_I4B, c_int32_t), ptr, int(n, c_int64_t))
      call arrow_io_check(rc, call_identifier, iostat)
   end subroutine arrow_io_writer_set_col_i8b


   subroutine arrow_io_writer_set_col_dp_1d(self, col_idx, data, call_identifier, iostat)
      implicit none
      class(arrow_writer), intent(inout) :: self
      integer(I4B), intent(in) :: col_idx
      real(DP), dimension(:), contiguous, target, intent(in) :: data
      character(len=*), intent(in), optional :: call_identifier
      integer(I4B), intent(out), optional :: iostat
      type(c_ptr) :: ptr
      integer(I8B) :: n
      integer(I4B) :: rc

      n = size(data, kind=I8B)
      if (n > 0_I8B) then
         ptr = c_loc(data(1))
      else
         ptr = c_null_ptr
      end if
      rc = c_arrow_batch_set_double(self%handle, int(col_idx - 1_I4B, c_int32_t), ptr, int(n, c_int64_t))
      call arrow_io_check(rc, call_identifier, iostat)
   end subroutine arrow_io_writer_set_col_dp_1d


   subroutine arrow_io_writer_set_col_dp_2d(self, col_idx, data, call_identifier, iostat)
      implicit none
      class(arrow_writer), intent(inout) :: self
      integer(I4B), intent(in) :: col_idx
      real(DP), dimension(:,:), contiguous, target, intent(in) :: data
      character(len=*), intent(in), optional :: call_identifier
      integer(I4B), intent(out), optional :: iostat
      type(c_ptr) :: ptr
      integer(I8B) :: nrows
      integer(I4B) :: rc

      nrows = size(data, 2, kind=I8B)
      if (size(data, kind=I8B) > 0_I8B) then
         ptr = c_loc(data(1, 1))
      else
         ptr = c_null_ptr
      end if
      rc = c_arrow_batch_set_double(self%handle, int(col_idx - 1_I4B, c_int32_t), ptr, int(nrows, c_int64_t))
      call arrow_io_check(rc, call_identifier, iostat)
   end subroutine arrow_io_writer_set_col_dp_2d


   subroutine arrow_io_writer_set_col_utf8(self, col_idx, data, call_identifier, iostat)
      implicit none
      class(arrow_writer), intent(inout) :: self
      integer(I4B), intent(in) :: col_idx
      character(len=*), dimension(:), intent(in) :: data
      character(len=*), intent(in), optional :: call_identifier
      integer(I4B), intent(out), optional :: iostat
      character(kind=c_char, len=1), dimension(:), allocatable, target :: cbuf
      type(c_ptr) :: ptr
      integer(I8B) :: nrows, r, base_idx
      integer(I4B) :: elem_len, j, rc

      nrows = size(data, kind=I8B)
      elem_len = int(len(data), I4B)
      if (nrows > 0_I8B .and. elem_len > 0_I4B) then
         allocate(cbuf(nrows * int(elem_len, I8B)))
         do r = 1_I8B, nrows
            base_idx = (r - 1_I8B) * int(elem_len, I8B)
            do j = 1_I4B, elem_len
               cbuf(base_idx + int(j, I8B)) = data(r)(j:j)
            end do
         end do
         ptr = c_loc(cbuf(1))
      else
         ptr = c_null_ptr
      end if
      rc = c_arrow_batch_set_utf8_fixed(self%handle, int(col_idx - 1_I4B, c_int32_t), ptr, &
                                        int(elem_len, c_int32_t), int(nrows, c_int64_t))
      call arrow_io_check(rc, call_identifier, iostat)
   end subroutine arrow_io_writer_set_col_utf8


   subroutine arrow_io_writer_write_batch(self, call_identifier, iostat)
      implicit none
      class(arrow_writer), intent(inout) :: self
      character(len=*), intent(in), optional :: call_identifier
      integer(I4B), intent(out), optional :: iostat
      integer(I4B) :: rc

      rc = c_arrow_batch_write(self%handle)
      call arrow_io_check(rc, call_identifier, iostat)
   end subroutine arrow_io_writer_write_batch


   subroutine arrow_io_writer_close(self, call_identifier, iostat)
      implicit none
      class(arrow_writer), intent(inout) :: self
      character(len=*), intent(in), optional :: call_identifier
      integer(I4B), intent(out), optional :: iostat
      integer(I4B) :: rc

      if (c_associated(self%handle)) then
         rc = c_arrow_writer_close(self%handle)
         self%handle = c_null_ptr
         self%is_open = .false.
         self%current_nrows = 0_I8B
         call arrow_io_check(rc, call_identifier, iostat)
      else if (present(iostat)) then
         iostat = 0_I4B
      end if
   end subroutine arrow_io_writer_close


   subroutine arrow_io_final_writer(self)
      implicit none
      type(arrow_writer), intent(inout) :: self
      integer(I4B) :: rc

      if (c_associated(self%handle)) then
         rc = c_arrow_writer_close(self%handle)
         self%handle = c_null_ptr
         self%is_open = .false.
      end if
   end subroutine arrow_io_final_writer


   subroutine arrow_io_reader_open(self, filepath, nbatches, ncols, call_identifier, iostat)
      implicit none
      class(arrow_reader), intent(inout) :: self
      character(len=*), intent(in) :: filepath
      integer(I8B), intent(out), optional :: nbatches
      integer(I4B), intent(out), optional :: ncols
      character(len=*), intent(in), optional :: call_identifier
      integer(I4B), intent(out), optional :: iostat
      integer(c_int64_t) :: c_nbatches
      integer(c_int32_t) :: c_ncols
      integer(I4B) :: rc

      call self%close()
      rc = c_arrow_reader_open(to_c_str(filepath), self%handle, c_nbatches, c_ncols)
      call arrow_io_check(rc, call_identifier, iostat)
      if (rc == 0_I4B) then
         self%is_open = .true.
         self%nbatches = int(c_nbatches, I8B)
         self%ncols = int(c_ncols, I4B)
         self%current_nrows = 0_I8B
         if (present(nbatches)) nbatches = self%nbatches
         if (present(ncols)) ncols = self%ncols
      else
         if (present(nbatches)) nbatches = 0_I8B
         if (present(ncols)) ncols = 0_I4B
      end if
   end subroutine arrow_io_reader_open


   function arrow_io_reader_has_col(self, name, col_type, list_size) result(lexists)
      implicit none
      class(arrow_reader), intent(in) :: self
      character(len=*), intent(in) :: name
      integer(I4B), intent(out), optional :: col_type
      integer(I4B), intent(out), optional :: list_size
      logical :: lexists
      integer(c_int32_t) :: c_type, c_lsize, found

      found = c_arrow_reader_has_col(self%handle, to_c_str(name), c_type, c_lsize)
      lexists = (found /= 0_c_int32_t)
      if (present(col_type)) col_type = int(c_type, I4B)
      if (present(list_size)) list_size = int(c_lsize, I4B)
   end function arrow_io_reader_has_col


   subroutine arrow_io_reader_read_batch(self, batch_idx, nrows, call_identifier, iostat)
      implicit none
      class(arrow_reader), intent(inout) :: self
      integer(I8B), intent(in) :: batch_idx
      integer(I8B), intent(out), optional :: nrows
      character(len=*), intent(in), optional :: call_identifier
      integer(I4B), intent(out), optional :: iostat
      integer(c_int64_t) :: c_nrows
      integer(I4B) :: rc

      ! Convert 1-based Fortran batch index to 0-based C batch index
      rc = c_arrow_reader_read_batch(self%handle, int(batch_idx - 1_I8B, c_int64_t), c_nrows)
      call arrow_io_check(rc, call_identifier, iostat)
      if (rc == 0_I4B) then
         self%current_nrows = int(c_nrows, I8B)
         if (present(nrows)) nrows = self%current_nrows
      else if (present(nrows)) then
         nrows = 0_I8B
      end if
   end subroutine arrow_io_reader_read_batch


   subroutine arrow_io_reader_get_col_i4b(self, name, data, call_identifier, iostat)
      implicit none
      class(arrow_reader), intent(in) :: self
      character(len=*), intent(in) :: name
      integer(I4B), dimension(:), contiguous, target, intent(out) :: data
      character(len=*), intent(in), optional :: call_identifier
      integer(I4B), intent(out), optional :: iostat
      type(c_ptr) :: ptr
      integer(I8B) :: n
      integer(I4B) :: rc

      n = size(data, kind=I8B)
      if (n <= 0_I8B) then
         if (present(iostat)) iostat = 0_I4B
         return
      end if
      ptr = c_loc(data(1))
      rc = c_arrow_reader_get_int32(self%handle, to_c_str(name), ptr, int(n, c_int64_t))
      call arrow_io_check(rc, call_identifier, iostat)
   end subroutine arrow_io_reader_get_col_i4b


   subroutine arrow_io_reader_get_col_i8b(self, name, data, call_identifier, iostat)
      implicit none
      class(arrow_reader), intent(in) :: self
      character(len=*), intent(in) :: name
      integer(I8B), dimension(:), contiguous, target, intent(out) :: data
      character(len=*), intent(in), optional :: call_identifier
      integer(I4B), intent(out), optional :: iostat
      type(c_ptr) :: ptr
      integer(I8B) :: n
      integer(I4B) :: rc

      n = size(data, kind=I8B)
      if (n <= 0_I8B) then
         if (present(iostat)) iostat = 0_I4B
         return
      end if
      ptr = c_loc(data(1))
      rc = c_arrow_reader_get_int64(self%handle, to_c_str(name), ptr, int(n, c_int64_t))
      call arrow_io_check(rc, call_identifier, iostat)
   end subroutine arrow_io_reader_get_col_i8b


   subroutine arrow_io_reader_get_col_dp_1d(self, name, data, call_identifier, iostat)
      implicit none
      class(arrow_reader), intent(in) :: self
      character(len=*), intent(in) :: name
      real(DP), dimension(:), contiguous, target, intent(out) :: data
      character(len=*), intent(in), optional :: call_identifier
      integer(I4B), intent(out), optional :: iostat
      type(c_ptr) :: ptr
      integer(I8B) :: n
      integer(I4B) :: rc

      n = size(data, kind=I8B)
      if (n <= 0_I8B) then
         if (present(iostat)) iostat = 0_I4B
         return
      end if
      ptr = c_loc(data(1))
      rc = c_arrow_reader_get_double(self%handle, to_c_str(name), ptr, int(n, c_int64_t))
      call arrow_io_check(rc, call_identifier, iostat)
   end subroutine arrow_io_reader_get_col_dp_1d


   subroutine arrow_io_reader_get_col_dp_2d(self, name, data, call_identifier, iostat)
      implicit none
      class(arrow_reader), intent(in) :: self
      character(len=*), intent(in) :: name
      real(DP), dimension(:,:), contiguous, target, intent(out) :: data
      character(len=*), intent(in), optional :: call_identifier
      integer(I4B), intent(out), optional :: iostat
      type(c_ptr) :: ptr
      integer(I8B) :: nelems
      integer(I4B) :: rc

      nelems = size(data, kind=I8B)
      if (nelems <= 0_I8B) then
         if (present(iostat)) iostat = 0_I4B
         return
      end if
      ptr = c_loc(data(1, 1))
      rc = c_arrow_reader_get_double(self%handle, to_c_str(name), ptr, int(nelems, c_int64_t))
      call arrow_io_check(rc, call_identifier, iostat)
   end subroutine arrow_io_reader_get_col_dp_2d


   subroutine arrow_io_reader_get_col_utf8(self, name, data, call_identifier, iostat)
      implicit none
      class(arrow_reader), intent(in) :: self
      character(len=*), intent(in) :: name
      character(len=*), dimension(:), intent(out) :: data
      character(len=*), intent(in), optional :: call_identifier
      integer(I4B), intent(out), optional :: iostat
      character(kind=c_char, len=1), dimension(:), allocatable, target :: cbuf
      integer(I8B) :: nrows, r, base_idx
      integer(I4B) :: elem_len, j, rc

      nrows = size(data, kind=I8B)
      elem_len = int(len(data), I4B)
      data(:) = ""
      if (nrows <= 0_I8B .or. elem_len <= 0_I4B) then
         if (present(iostat)) iostat = 0_I4B
         return
      end if

      allocate(cbuf(nrows * int(elem_len, I8B)))
      rc = c_arrow_reader_get_utf8_fixed(self%handle, to_c_str(name), c_loc(cbuf(1)), &
                                         int(elem_len, c_int32_t), int(nrows, c_int64_t))
      call arrow_io_check(rc, call_identifier, iostat)
      if (rc /= 0_I4B) return
      do r = 1_I8B, nrows
         base_idx = (r - 1_I8B) * int(elem_len, I8B)
         do j = 1_I4B, elem_len
            data(r)(j:j) = cbuf(base_idx + int(j, I8B))
         end do
      end do
   end subroutine arrow_io_reader_get_col_utf8


   subroutine arrow_io_reader_close(self)
      implicit none
      class(arrow_reader), intent(inout) :: self

      if (c_associated(self%handle)) then
         call c_arrow_reader_close(self%handle)
         self%handle = c_null_ptr
      end if
      self%is_open = .false.
      self%nbatches = 0_I8B
      self%ncols = 0_I4B
      self%current_nrows = 0_I8B
   end subroutine arrow_io_reader_close


   subroutine arrow_io_final_reader(self)
      implicit none
      type(arrow_reader), intent(inout) :: self
      call self%close()
   end subroutine arrow_io_final_reader

end module arrow_io
