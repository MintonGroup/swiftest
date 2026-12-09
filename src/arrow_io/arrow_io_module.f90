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
   !! Supports crash-safe incremental RecordBatch appends, O(1) random-access batch seeking for RESTART,
   !! zero-copy views over Fortran 1D scalars and 2D FixedSizeList vectors (e.g. rh(3, n), ring(nbins, n)),
   !! automatic float32/float64 precision conversion, and compact variable-length UTF-8 string columns.
   use, intrinsic :: iso_c_binding, only: c_ptr, c_null_ptr, c_int32_t, c_int64_t, c_int8_t, c_double, c_char, c_null_char, &
                                          c_associated, c_loc
   use globals
   use base
   implicit none
   public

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
      procedure :: open            => arrow_io_writer_open
      procedure :: begin_batch     => arrow_io_writer_begin_batch
      procedure :: set_col_i4b     => arrow_io_writer_set_col_i4b
      procedure :: set_col_i8b     => arrow_io_writer_set_col_i8b
      procedure :: set_col_dp_1d   => arrow_io_writer_set_col_dp_1d
      procedure :: set_col_dp_2d   => arrow_io_writer_set_col_dp_2d
      procedure :: set_col_utf8    => arrow_io_writer_set_col_utf8
      generic   :: set_col         => set_col_i4b, set_col_i8b, set_col_dp_1d, set_col_dp_2d, set_col_utf8
      procedure :: write_batch     => arrow_io_writer_write_batch
      procedure :: close           => arrow_io_writer_close
      final     ::                    arrow_io_final_writer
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
      module subroutine arrow_io_check(status, call_identifier)
         implicit none
         integer(I4B), intent(in) :: status
         character(len=*), intent(in), optional :: call_identifier
      end subroutine arrow_io_check

      module subroutine arrow_io_mkdir_p(dirpath, call_identifier)
         implicit none
         character(len=*), intent(in) :: dirpath
         character(len=*), intent(in), optional :: call_identifier
      end subroutine arrow_io_mkdir_p

      module subroutine arrow_io_truncate_batches(filepath, keep_nbatches, call_identifier)
         implicit none
         character(len=*), intent(in) :: filepath
         integer(I8B), intent(in) :: keep_nbatches
         character(len=*), intent(in), optional :: call_identifier
      end subroutine arrow_io_truncate_batches

      module subroutine arrow_io_schema_init(self, ncols, call_identifier)
         implicit none
         class(arrow_schema), intent(inout) :: self
         integer(I4B), intent(in) :: ncols
         character(len=*), intent(in), optional :: call_identifier
      end subroutine arrow_io_schema_init

      module subroutine arrow_io_schema_set_col(self, col_idx, name, col_type, list_size, call_identifier)
         implicit none
         class(arrow_schema), intent(inout) :: self
         integer(I4B), intent(in) :: col_idx
         character(len=*), intent(in) :: name
         integer(I4B), intent(in) :: col_type
         integer(I4B), intent(in), optional :: list_size
         character(len=*), intent(in), optional :: call_identifier
      end subroutine arrow_io_schema_set_col

      module subroutine arrow_io_schema_destroy(self)
         implicit none
         class(arrow_schema), intent(inout) :: self
      end subroutine arrow_io_schema_destroy

      module subroutine arrow_io_final_schema(self)
         implicit none
         type(arrow_schema), intent(inout) :: self
      end subroutine arrow_io_final_schema

      module subroutine arrow_io_writer_open(self, filepath, schema, append, call_identifier)
         implicit none
         class(arrow_writer), intent(inout) :: self
         character(len=*), intent(in) :: filepath
         type(arrow_schema), intent(in) :: schema
         logical, intent(in), optional :: append
         character(len=*), intent(in), optional :: call_identifier
      end subroutine arrow_io_writer_open

      module subroutine arrow_io_writer_begin_batch(self, nrows, call_identifier)
         implicit none
         class(arrow_writer), intent(inout) :: self
         integer(I8B), intent(in) :: nrows
         character(len=*), intent(in), optional :: call_identifier
      end subroutine arrow_io_writer_begin_batch

      module subroutine arrow_io_writer_set_col_i4b(self, col_idx, data, call_identifier)
         implicit none
         class(arrow_writer), intent(inout) :: self
         integer(I4B), intent(in) :: col_idx
         integer(I4B), dimension(:), contiguous, target, intent(in) :: data
         character(len=*), intent(in), optional :: call_identifier
      end subroutine arrow_io_writer_set_col_i4b

      module subroutine arrow_io_writer_set_col_i8b(self, col_idx, data, call_identifier)
         implicit none
         class(arrow_writer), intent(inout) :: self
         integer(I4B), intent(in) :: col_idx
         integer(I8B), dimension(:), contiguous, target, intent(in) :: data
         character(len=*), intent(in), optional :: call_identifier
      end subroutine arrow_io_writer_set_col_i8b

      module subroutine arrow_io_writer_set_col_dp_1d(self, col_idx, data, call_identifier)
         implicit none
         class(arrow_writer), intent(inout) :: self
         integer(I4B), intent(in) :: col_idx
         real(DP), dimension(:), contiguous, target, intent(in) :: data
         character(len=*), intent(in), optional :: call_identifier
      end subroutine arrow_io_writer_set_col_dp_1d

      module subroutine arrow_io_writer_set_col_dp_2d(self, col_idx, data, call_identifier)
         implicit none
         class(arrow_writer), intent(inout) :: self
         integer(I4B), intent(in) :: col_idx
         real(DP), dimension(:,:), contiguous, target, intent(in) :: data
         character(len=*), intent(in), optional :: call_identifier
      end subroutine arrow_io_writer_set_col_dp_2d

      module subroutine arrow_io_writer_set_col_utf8(self, col_idx, data, call_identifier)
         implicit none
         class(arrow_writer), intent(inout) :: self
         integer(I4B), intent(in) :: col_idx
         character(len=*), dimension(:), intent(in) :: data
         character(len=*), intent(in), optional :: call_identifier
      end subroutine arrow_io_writer_set_col_utf8

      module subroutine arrow_io_writer_write_batch(self, call_identifier)
         implicit none
         class(arrow_writer), intent(inout) :: self
         character(len=*), intent(in), optional :: call_identifier
      end subroutine arrow_io_writer_write_batch

      module subroutine arrow_io_writer_close(self, call_identifier)
         implicit none
         class(arrow_writer), intent(inout) :: self
         character(len=*), intent(in), optional :: call_identifier
      end subroutine arrow_io_writer_close

      module subroutine arrow_io_final_writer(self)
         implicit none
         type(arrow_writer), intent(inout) :: self
      end subroutine arrow_io_final_writer

      module subroutine arrow_io_reader_open(self, filepath, nbatches, ncols, call_identifier)
         implicit none
         class(arrow_reader), intent(inout) :: self
         character(len=*), intent(in) :: filepath
         integer(I8B), intent(out), optional :: nbatches
         integer(I4B), intent(out), optional :: ncols
         character(len=*), intent(in), optional :: call_identifier
      end subroutine arrow_io_reader_open

      module function arrow_io_reader_has_col(self, name, col_type, list_size) result(lexists)
         implicit none
         class(arrow_reader), intent(in) :: self
         character(len=*), intent(in) :: name
         integer(I4B), intent(out), optional :: col_type
         integer(I4B), intent(out), optional :: list_size
         logical :: lexists
      end function arrow_io_reader_has_col

      module subroutine arrow_io_reader_read_batch(self, batch_idx, nrows, call_identifier)
         implicit none
         class(arrow_reader), intent(inout) :: self
         integer(I8B), intent(in) :: batch_idx
         integer(I8B), intent(out), optional :: nrows
         character(len=*), intent(in), optional :: call_identifier
      end subroutine arrow_io_reader_read_batch

      module subroutine arrow_io_reader_get_col_i4b(self, name, data, call_identifier)
         implicit none
         class(arrow_reader), intent(in) :: self
         character(len=*), intent(in) :: name
         integer(I4B), dimension(:), contiguous, target, intent(out) :: data
         character(len=*), intent(in), optional :: call_identifier
      end subroutine arrow_io_reader_get_col_i4b

      module subroutine arrow_io_reader_get_col_i8b(self, name, data, call_identifier)
         implicit none
         class(arrow_reader), intent(in) :: self
         character(len=*), intent(in) :: name
         integer(I8B), dimension(:), contiguous, target, intent(out) :: data
         character(len=*), intent(in), optional :: call_identifier
      end subroutine arrow_io_reader_get_col_i8b

      module subroutine arrow_io_reader_get_col_dp_1d(self, name, data, call_identifier)
         implicit none
         class(arrow_reader), intent(in) :: self
         character(len=*), intent(in) :: name
         real(DP), dimension(:), contiguous, target, intent(out) :: data
         character(len=*), intent(in), optional :: call_identifier
      end subroutine arrow_io_reader_get_col_dp_1d

      module subroutine arrow_io_reader_get_col_dp_2d(self, name, data, call_identifier)
         implicit none
         class(arrow_reader), intent(in) :: self
         character(len=*), intent(in) :: name
         real(DP), dimension(:,:), contiguous, target, intent(out) :: data
         character(len=*), intent(in), optional :: call_identifier
      end subroutine arrow_io_reader_get_col_dp_2d

      module subroutine arrow_io_reader_get_col_utf8(self, name, data, call_identifier)
         implicit none
         class(arrow_reader), intent(in) :: self
         character(len=*), intent(in) :: name
         character(len=*), dimension(:), intent(out) :: data
         character(len=*), intent(in), optional :: call_identifier
      end subroutine arrow_io_reader_get_col_utf8

      module subroutine arrow_io_reader_close(self)
         implicit none
         class(arrow_reader), intent(inout) :: self
      end subroutine arrow_io_reader_close

      module subroutine arrow_io_final_reader(self)
         implicit none
         type(arrow_reader), intent(inout) :: self
      end subroutine arrow_io_final_reader
   end interface

end module arrow_io
