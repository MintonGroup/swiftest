/*
 * Copyright 2026 - The Minton Group at Purdue University
 * This file is part of Swiftest.
 * Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
 * as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
 * Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
 * of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
 * You should have received a copy of the GNU General Public License along with Swiftest.
 * If not, see: https://www.gnu.org/licenses.
 */

#ifndef SWIFTEST_ARROW_C_H_INCLUDED
#define SWIFTEST_ARROW_C_H_INCLUDED

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Column type tags shared with Fortran arrow_io_module */
enum SwiftestArrowColType {
  SWIFTEST_ARROW_INT32 = 1,
  SWIFTEST_ARROW_INT64 = 2,
  SWIFTEST_ARROW_UINT8 = 3,
  SWIFTEST_ARROW_FLOAT32 = 4,
  SWIFTEST_ARROW_FLOAT64 = 5,
  SWIFTEST_ARROW_FIXED_LIST_F32 = 6,
  SWIFTEST_ARROW_FIXED_LIST_F64 = 7,
  SWIFTEST_ARROW_UTF8 = 8
};

/* Open modes for swiftest_arrow_writer_open */
enum SwiftestArrowOpenMode {
  SWIFTEST_ARROW_MODE_REPLACE = 0,
  SWIFTEST_ARROW_MODE_APPEND = 1
};

/* Filesystem helper: recursively create directories (mkdir -p) */
int32_t swiftest_arrow_mkdir_p(const char* dirpath);

/* Retrieve human-readable message for the most recent thread-local error */
void swiftest_arrow_last_error(char* out_buf, int32_t buf_len);

/* Schema builder API */
int32_t swiftest_arrow_schema_new(int32_t ncols, void** out_schema_handle);
int32_t swiftest_arrow_schema_set_col(void* schema_handle, int32_t col_idx,
                                      const char* name, int32_t col_type,
                                      int32_t list_size);
void swiftest_arrow_schema_free(void* schema_handle);

/* Streaming RecordBatch writer API (crash-safe append + EOS framing) */
int32_t swiftest_arrow_writer_open(const char* filepath, void* schema_handle,
                                   int32_t open_mode, void** out_writer_handle);
int32_t swiftest_arrow_batch_begin(void* writer_handle, int64_t nrows);
int32_t swiftest_arrow_batch_set_int32(void* writer_handle, int32_t col_idx,
                                       const int32_t* data, int64_t nrows);
int32_t swiftest_arrow_batch_set_int64(void* writer_handle, int32_t col_idx,
                                       const int64_t* data, int64_t nrows);
int32_t swiftest_arrow_batch_set_uint8(void* writer_handle, int32_t col_idx,
                                       const uint8_t* data, int64_t nrows);
int32_t swiftest_arrow_batch_set_double(void* writer_handle, int32_t col_idx,
                                        const double* data, int64_t nrows);
int32_t swiftest_arrow_batch_set_utf8_fixed(void* writer_handle, int32_t col_idx,
                                            const char* char_buf, int32_t elem_len,
                                            int64_t nrows);
int32_t swiftest_arrow_batch_write(void* writer_handle);
int32_t swiftest_arrow_writer_close(void* writer_handle);

/* Stream truncation helpers (for RESTART from an earlier checkpoint batch or row) */
int32_t swiftest_arrow_stream_truncate_batches(const char* filepath,
                                               int64_t keep_nbatches);
int32_t swiftest_arrow_stream_truncate_rows(const char* filepath,
                                            int64_t keep_nrows);

/* Random-access RecordBatch stream reader API */
int32_t swiftest_arrow_reader_open(const char* filepath, void** out_reader_handle,
                                   int64_t* out_nbatches, int32_t* out_ncols);
int32_t swiftest_arrow_reader_has_col(void* reader_handle, const char* col_name,
                                      int32_t* out_col_type, int32_t* out_list_size);
int32_t swiftest_arrow_reader_read_batch(void* reader_handle, int64_t batch_idx,
                                         int64_t* out_nrows);
int32_t swiftest_arrow_reader_get_int32(void* reader_handle, const char* col_name,
                                        int32_t* out_buf, int64_t max_rows);
int32_t swiftest_arrow_reader_get_int64(void* reader_handle, const char* col_name,
                                        int64_t* out_buf, int64_t max_rows);
int32_t swiftest_arrow_reader_get_uint8(void* reader_handle, const char* col_name,
                                        uint8_t* out_buf, int64_t max_rows);
int32_t swiftest_arrow_reader_get_double(void* reader_handle, const char* col_name,
                                         double* out_buf, int64_t max_elems);
int32_t swiftest_arrow_reader_get_utf8_fixed(void* reader_handle, const char* col_name,
                                             char* out_char_buf, int32_t elem_len,
                                             int64_t max_rows);
void swiftest_arrow_reader_close(void* reader_handle);

#ifdef __cplusplus
}
#endif

#endif /* SWIFTEST_ARROW_C_H_INCLUDED */
