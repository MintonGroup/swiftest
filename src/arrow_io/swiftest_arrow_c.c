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

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 200809L
#endif

#ifndef _FILE_OFFSET_BITS
#define _FILE_OFFSET_BITS 64
#endif

#include "swiftest_arrow_c.h"

#include <errno.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

#if defined(_WIN32)
#include <direct.h>
#include <io.h>
#else
#include <unistd.h>
#endif

#include "vendor/nanoarrow.h"
#include "vendor/nanoarrow_ipc.h"

/* Thread-local error buffer (safe for free-threaded Python and OpenMP) */
#if defined(_MSC_VER)
#define SWIFTEST_THREAD_LOCAL __declspec(thread)
#elif defined(__STDC_VERSION__) && __STDC_VERSION__ >= 201112L
#define SWIFTEST_THREAD_LOCAL _Thread_local
#else
#define SWIFTEST_THREAD_LOCAL __thread
#endif

static SWIFTEST_THREAD_LOCAL char g_last_error[512] = "";

static void set_error(const char* fmt, ...) {
  va_list args;
  va_start(args, fmt);
  vsnprintf(g_last_error, sizeof(g_last_error), fmt, args);
  va_end(args);
}

void swiftest_arrow_last_error(char* out_buf, int32_t buf_len) {
  if (out_buf == NULL || buf_len <= 0) {
    return;
  }
  size_t n = strlen(g_last_error);
  if ((int32_t)n > buf_len) {
    n = (size_t)buf_len;
  }
  memset(out_buf, ' ', (size_t)buf_len);
  if (n > 0) {
    memcpy(out_buf, g_last_error, n);
  }
}

/* Portable 64-bit file positioning and truncation */
static int seek64(FILE* fp, int64_t offset, int whence) {
#if defined(_WIN32)
  return _fseeki64(fp, offset, whence);
#else
  return fseeko(fp, (off_t)offset, whence);
#endif
}

static int64_t tell64(FILE* fp) {
#if defined(_WIN32)
  return _ftelli64(fp);
#else
  return (int64_t)ftello(fp);
#endif
}

static int truncate64(FILE* fp, int64_t new_size) {
  if (fflush(fp) != 0) {
    return -1;
  }
#if defined(_WIN32)
  errno_t err = _chsize_s(_fileno(fp), new_size);
  if (err != 0) {
    errno = (int)err;
    return -1;
  }
  return 0;
#else
  return ftruncate(fileno(fp), (off_t)new_size);
#endif
}

static int make_single_dir(const char* path) {
#if defined(_WIN32)
  int rc = _mkdir(path);
#else
  int rc = mkdir(path, 0777);
#endif
  if (rc == 0 || errno == EEXIST) {
    return 0;
  }
#if defined(_WIN32)
  struct _stat64 st;
  if (_stat64(path, &st) == 0 && (st.st_mode & _S_IFDIR)) {
    return 0;
  }
#else
  struct stat st;
  if (stat(path, &st) == 0 && S_ISDIR(st.st_mode)) {
    return 0;
  }
#endif
  return -1;
}

int32_t swiftest_arrow_mkdir_p(const char* dirpath) {
  if (dirpath == NULL || dirpath[0] == '\0') {
    set_error("swiftest_arrow_mkdir_p: empty path");
    return -1;
  }
  size_t len = strlen(dirpath);
  char* tmp = (char*)malloc(len + 1);
  if (tmp == NULL) {
    set_error("swiftest_arrow_mkdir_p: out of memory");
    return -1;
  }
  memcpy(tmp, dirpath, len + 1);
  while (len > 1 && (tmp[len - 1] == '/' || tmp[len - 1] == '\\')) {
#if defined(_WIN32)
    if (len == 3 && tmp[1] == ':') {
      break;
    }
#endif
    tmp[len - 1] = '\0';
    len--;
  }

  for (size_t i = 1; i < len; i++) {
    if (tmp[i] == '/' || tmp[i] == '\\') {
      if (tmp[i - 1] == '/' || tmp[i - 1] == '\\') {
        continue;
      }
#if defined(_WIN32)
      if (i == 2 && tmp[1] == ':') {
        continue;
      }
#endif
      char saved = tmp[i];
      tmp[i] = '\0';
      if (tmp[0] != '\0' && make_single_dir(tmp) != 0) {
        set_error("swiftest_arrow_mkdir_p: failed creating '%s' (errno=%d)", tmp, errno);
        free(tmp);
        return -1;
      }
      tmp[i] = saved;
    }
  }

  if (make_single_dir(tmp) != 0) {
    set_error("swiftest_arrow_mkdir_p: failed creating '%s' (errno=%d)", tmp, errno);
    free(tmp);
    return -1;
  }
  free(tmp);
  return 0;
}

/* Arrow IPC 8-byte End-Of-Stream marker: [0xFFFFFFFF, 0x00000000] */
static const uint8_t kArrowEosBytes[8] = {0xFF, 0xFF, 0xFF, 0xFF, 0x00, 0x00, 0x00, 0x00};

struct SwiftestColMeta {
  int32_t col_type;
  int32_t list_size;
};

struct SwiftestSchemaHandle {
  int32_t ncols;
  struct ArrowSchema schema;
  struct ArrowArray batch_array;
  struct SwiftestColMeta* cols;
};

int32_t swiftest_arrow_schema_new(int32_t ncols, void** out_schema_handle) {
  if (ncols <= 0 || out_schema_handle == NULL) {
    set_error("swiftest_arrow_schema_new: invalid ncols=%d", ncols);
    return -1;
  }
  struct SwiftestSchemaHandle* h =
      (struct SwiftestSchemaHandle*)calloc(1, sizeof(struct SwiftestSchemaHandle));
  if (h == NULL) {
    set_error("swiftest_arrow_schema_new: out of memory");
    return -1;
  }
  h->ncols = ncols;
  h->cols = (struct SwiftestColMeta*)calloc((size_t)ncols, sizeof(struct SwiftestColMeta));
  if (h->cols == NULL) {
    free(h);
    set_error("swiftest_arrow_schema_new: out of memory");
    return -1;
  }
  ArrowSchemaInit(&h->schema);
  if (ArrowSchemaSetTypeStruct(&h->schema, ncols) != NANOARROW_OK) {
    free(h->cols);
    free(h);
    set_error("swiftest_arrow_schema_new: ArrowSchemaSetTypeStruct failed");
    return -1;
  }
  h->schema.flags = 0;
  *out_schema_handle = h;
  return 0;
}

int32_t swiftest_arrow_schema_set_col(void* schema_handle, int32_t col_idx,
                                      const char* name, int32_t col_type,
                                      int32_t list_size) {
  struct SwiftestSchemaHandle* h = (struct SwiftestSchemaHandle*)schema_handle;
  if (h == NULL || col_idx < 0 || col_idx >= h->ncols || name == NULL) {
    set_error("swiftest_arrow_schema_set_col: invalid column index %d", col_idx);
    return -1;
  }
  struct ArrowSchema* child = h->schema.children[col_idx];
  if (ArrowSchemaSetName(child, name) != NANOARROW_OK) {
    set_error("swiftest_arrow_schema_set_col: failed setting name '%s'", name);
    return -1;
  }
  child->flags = 0; /* Non-nullable column */

  ArrowErrorCode rc = NANOARROW_OK;
  switch (col_type) {
    case SWIFTEST_ARROW_INT32:
      rc = ArrowSchemaSetType(child, NANOARROW_TYPE_INT32);
      list_size = 1;
      break;
    case SWIFTEST_ARROW_INT64:
      rc = ArrowSchemaSetType(child, NANOARROW_TYPE_INT64);
      list_size = 1;
      break;
    case SWIFTEST_ARROW_UINT8:
      rc = ArrowSchemaSetType(child, NANOARROW_TYPE_UINT8);
      list_size = 1;
      break;
    case SWIFTEST_ARROW_FLOAT32:
      rc = ArrowSchemaSetType(child, NANOARROW_TYPE_FLOAT);
      list_size = 1;
      break;
    case SWIFTEST_ARROW_FLOAT64:
      rc = ArrowSchemaSetType(child, NANOARROW_TYPE_DOUBLE);
      list_size = 1;
      break;
    case SWIFTEST_ARROW_FIXED_LIST_F32:
      if (list_size <= 0) {
        set_error("swiftest_arrow_schema_set_col: invalid list_size=%d", list_size);
        return -1;
      }
      rc = ArrowSchemaSetTypeFixedSize(child, NANOARROW_TYPE_FIXED_SIZE_LIST, list_size);
      if (rc == NANOARROW_OK) {
        child->children[0]->flags = 0;
        rc = ArrowSchemaSetType(child->children[0], NANOARROW_TYPE_FLOAT);
      }
      break;
    case SWIFTEST_ARROW_FIXED_LIST_F64:
      if (list_size <= 0) {
        set_error("swiftest_arrow_schema_set_col: invalid list_size=%d", list_size);
        return -1;
      }
      rc = ArrowSchemaSetTypeFixedSize(child, NANOARROW_TYPE_FIXED_SIZE_LIST, list_size);
      if (rc == NANOARROW_OK) {
        child->children[0]->flags = 0;
        rc = ArrowSchemaSetType(child->children[0], NANOARROW_TYPE_DOUBLE);
      }
      break;
    case SWIFTEST_ARROW_UTF8:
      rc = ArrowSchemaSetType(child, NANOARROW_TYPE_STRING);
      list_size = 1;
      break;
    default:
      set_error("swiftest_arrow_schema_set_col: unknown col_type=%d", col_type);
      return -1;
  }

  if (rc != NANOARROW_OK) {
    set_error("swiftest_arrow_schema_set_col: failed configuring column '%s'", name);
    return -1;
  }
  h->cols[col_idx].col_type = col_type;
  h->cols[col_idx].list_size = list_size;
  return 0;
}

void swiftest_arrow_schema_free(void* schema_handle) {
  struct SwiftestSchemaHandle* h = (struct SwiftestSchemaHandle*)schema_handle;
  if (h == NULL) {
    return;
  }
  if (h->schema.release != NULL) {
    ArrowSchemaRelease(&h->schema);
  }
  free(h->cols);
  free(h);
}

/* Helper to scan an existing Arrow IPC stream file, returning valid byte end and batch count */
struct SwiftestBatchBlock {
  int64_t offset;
  int32_t header_size;
  int64_t body_size;
};

static int scan_ipc_stream(FILE* fp, struct ArrowSchema* schema_out,
                           struct SwiftestBatchBlock** blocks_out,
                           int64_t* nbatches_out, int64_t* valid_end_offset_out,
                           int64_t* file_size_out, int* has_clean_eos_out,
                           int64_t max_batches_to_keep) {
  if (seek64(fp, 0, SEEK_END) != 0) {
    set_error("scan_ipc_stream: seek to end failed");
    return -1;
  }
  int64_t file_size = tell64(fp);
  if (seek64(fp, 0, SEEK_SET) != 0) {
    set_error("scan_ipc_stream: seek to start failed");
    return -1;
  }

  struct ArrowIpcDecoder decoder;
  if (ArrowIpcDecoderInit(&decoder) != NANOARROW_OK) {
    set_error("scan_ipc_stream: ArrowIpcDecoderInit failed");
    return -1;
  }

  struct ArrowBuffer hdr_buf;
  ArrowBufferInit(&hdr_buf);
  struct ArrowSchema decoded_schema;
  decoded_schema.release = NULL;
  struct ArrowError err;
  ArrowErrorInit(&err);

  int64_t cap = 16;
  int64_t nbatches = 0;
  struct SwiftestBatchBlock* blocks = NULL;
  if (blocks_out != NULL) {
    blocks = (struct SwiftestBatchBlock*)malloc((size_t)cap * sizeof(struct SwiftestBatchBlock));
    if (blocks == NULL) {
      ArrowBufferReset(&hdr_buf);
      ArrowIpcDecoderReset(&decoder);
      set_error("scan_ipc_stream: out of memory");
      return -1;
    }
  }

  int has_schema = 0;
  int has_clean_eos = 0;
  int64_t valid_end = 0;

  while (valid_end + 8 <= file_size) {
    if (max_batches_to_keep >= 0 && has_schema && nbatches >= max_batches_to_keep) {
      break;
    }
    if (seek64(fp, valid_end, SEEK_SET) != 0) {
      break;
    }
    uint8_t prefix[8];
    if (fread(prefix, 1, 8, fp) != 8) {
      break;
    }
    struct ArrowBufferView prefix_view;
    prefix_view.data.as_uint8 = prefix;
    prefix_view.size_bytes = 8;
    int32_t prefix_size = 0;
    ArrowErrorCode rc = ArrowIpcDecoderPeekHeader(&decoder, prefix_view, &prefix_size, &err);
    if (rc == ENODATA) {
      /* Clean 8-byte EOS marker reached */
      has_clean_eos = 1;
      break;
    }
    if (rc != NANOARROW_OK && rc != ESPIPE) {
      /* Corrupted or unrecognized trailing bytes */
      break;
    }
    int32_t hdr_size = decoder.header_size_bytes;
    if (hdr_size < 8 || valid_end + hdr_size > file_size) {
      /* Truncated message header */
      break;
    }

    hdr_buf.size_bytes = 0;
    if (ArrowBufferReserve(&hdr_buf, hdr_size) != NANOARROW_OK) {
      free(blocks);
      if (decoded_schema.release != NULL) ArrowSchemaRelease(&decoded_schema);
      ArrowBufferReset(&hdr_buf);
      ArrowIpcDecoderReset(&decoder);
      set_error("scan_ipc_stream: out of memory reserving header");
      return -1;
    }
    memcpy(hdr_buf.data, prefix, 8);
    if (hdr_size > 8) {
      if (fread(hdr_buf.data + 8, 1, (size_t)(hdr_size - 8), fp) != (size_t)(hdr_size - 8)) {
        break;
      }
    }
    hdr_buf.size_bytes = hdr_size;

    struct ArrowBufferView hdr_view;
    hdr_view.data.as_uint8 = hdr_buf.data;
    hdr_view.size_bytes = hdr_size;

    if (ArrowIpcDecoderVerifyHeader(&decoder, hdr_view, &err) != NANOARROW_OK) {
      break;
    }
    if (ArrowIpcDecoderDecodeHeader(&decoder, hdr_view, &err) != NANOARROW_OK) {
      break;
    }

    int64_t body_size = decoder.body_size_bytes;
    if (body_size < 0 || valid_end + hdr_size + body_size > file_size) {
      /* Truncated message body from an interrupted run */
      break;
    }

    if (decoder.message_type == NANOARROW_IPC_MESSAGE_TYPE_SCHEMA) {
      if (decoded_schema.release != NULL) {
        ArrowSchemaRelease(&decoded_schema);
      }
      if (ArrowIpcDecoderDecodeSchema(&decoder, &decoded_schema, &err) != NANOARROW_OK ||
          ArrowIpcDecoderSetSchema(&decoder, &decoded_schema, &err) != NANOARROW_OK ||
          ArrowIpcDecoderSetEndianness(&decoder, decoder.endianness) != NANOARROW_OK) {
        free(blocks);
        if (decoded_schema.release != NULL) ArrowSchemaRelease(&decoded_schema);
        ArrowBufferReset(&hdr_buf);
        ArrowIpcDecoderReset(&decoder);
        set_error("scan_ipc_stream: schema decode failed: %s", err.message);
        return -1;
      }
      has_schema = 1;
    } else if (decoder.message_type == NANOARROW_IPC_MESSAGE_TYPE_RECORD_BATCH) {
      if (!has_schema) {
        break;
      }
      if (blocks != NULL) {
        if (nbatches == cap) {
          cap *= 2;
          struct SwiftestBatchBlock* grown = (struct SwiftestBatchBlock*)realloc(
              blocks, (size_t)cap * sizeof(struct SwiftestBatchBlock));
          if (grown == NULL) {
            free(blocks);
            if (decoded_schema.release != NULL) ArrowSchemaRelease(&decoded_schema);
            ArrowBufferReset(&hdr_buf);
            ArrowIpcDecoderReset(&decoder);
            set_error("scan_ipc_stream: out of memory growing block index");
            return -1;
          }
          blocks = grown;
        }
        blocks[nbatches].offset = valid_end;
        blocks[nbatches].header_size = hdr_size;
        blocks[nbatches].body_size = body_size;
      }
      nbatches++;
    }

    valid_end += (int64_t)hdr_size + body_size;
  }

  ArrowBufferReset(&hdr_buf);
  ArrowIpcDecoderReset(&decoder);

  if (!has_schema) {
    free(blocks);
    if (decoded_schema.release != NULL) ArrowSchemaRelease(&decoded_schema);
    set_error("scan_ipc_stream: stream contains no valid Arrow Schema message");
    return -1;
  }

  if (schema_out != NULL) {
    ArrowSchemaMove(&decoded_schema, schema_out);
  } else if (decoded_schema.release != NULL) {
    ArrowSchemaRelease(&decoded_schema);
  }

  if (blocks_out != NULL) {
    *blocks_out = blocks;
  }
  if (nbatches_out != NULL) {
    *nbatches_out = nbatches;
  }
  if (valid_end_offset_out != NULL) {
    *valid_end_offset_out = valid_end;
  }
  if (file_size_out != NULL) {
    *file_size_out = file_size;
  }
  if (has_clean_eos_out != NULL) {
    *has_clean_eos_out = has_clean_eos;
  }
  clearerr(fp);
  return 0;
}

/* Writer state */
struct SwiftestColScratch {
  struct ArrowBuffer aux_buf1; /* e.g., float32 downcast or UTF8 offsets */
  struct ArrowBuffer aux_buf2; /* e.g., UTF8 string data */
};

struct SwiftestWriterHandle {
  FILE* fp;
  char* path; /* absolute path, the append cache's key (see append_cache_lookup); NULL if unknown */
  int32_t ncols;
  int64_t current_nrows;
  struct ArrowSchema schema;
  struct ArrowArray batch_array;
  struct SwiftestColMeta* cols;
  struct SwiftestColScratch* scratch;
  struct ArrowArrayView batch_view;
  struct ArrowIpcEncoder encoder;
  struct ArrowBuffer msg_buf;
  struct ArrowBuffer body_buf;
};

static int write_all_bytes(FILE* fp, const void* data, int64_t nbytes) {
  if (nbytes <= 0) {
    return 0;
  }
  size_t written = fwrite(data, 1, (size_t)nbytes, fp);
  return (written == (size_t)nbytes) ? 0 : -1;
}

/* Append cache: the end of each stream this thread last closed cleanly. Reopening a stream for append otherwise scans
 * every message to find where the valid data ends (to heal a torn tail after a crash), which makes a run that dumps
 * one frame at a time quadratic in its number of frames. A stream is trusted only while its size is still the size
 * this thread left it at and it still ends with the EOS marker; anything else (a restart, another writer, a crash)
 * takes the full scan. The cache is per thread, like the error buffer, so it needs no lock: a stream written from
 * another thread only misses it. Streams are keyed by their absolute path, because a nested simulation writes its
 * own streams under the same relative names from its own directory. */
#define SWIFTEST_APPEND_CACHE_N 32
#define SWIFTEST_APPEND_CACHE_PATH 1024
struct SwiftestAppendCacheEntry {
  char path[SWIFTEST_APPEND_CACHE_PATH];
  int64_t end; /* file size, EOS included; 0 for an empty entry */
};
static SWIFTEST_THREAD_LOCAL struct SwiftestAppendCacheEntry g_append_cache[SWIFTEST_APPEND_CACHE_N];
static SWIFTEST_THREAD_LOCAL int g_append_cache_next = 0;

/* The cache key of a path in out (size SWIFTEST_APPEND_CACHE_PATH): the path made absolute with the working directory,
 * not resolved (realpath walks the directories, which costs more than the scan it saves on some systems). Two
 * spellings of one file only miss the cache. 1 on success, else 0 */
static int append_cache_key(const char* path, char* out) {
#if defined(_WIN32)
  return _fullpath(out, path, SWIFTEST_APPEND_CACHE_PATH) != NULL;
#else
  size_t n = strlen(path);
  if (path[0] == '/') {
    if (n >= SWIFTEST_APPEND_CACHE_PATH) {
      return 0;
    }
    memcpy(out, path, n + 1);
    return 1;
  }
  if (getcwd(out, SWIFTEST_APPEND_CACHE_PATH) == NULL) {
    return 0;
  }
  size_t m = strlen(out);
  if (m + 1 + n >= SWIFTEST_APPEND_CACHE_PATH) {
    return 0;
  }
  out[m] = '/';
  memcpy(out + m + 1, path, n + 1);
  return 1;
#endif
}

static struct SwiftestAppendCacheEntry* append_cache_find(const char* path) {
  for (int i = 0; i < SWIFTEST_APPEND_CACHE_N; i++) {
    if (g_append_cache[i].end > 0 && strcmp(g_append_cache[i].path, path) == 0) {
      return &g_append_cache[i];
    }
  }
  return NULL;
}

static void append_cache_forget_key(const char* key) {
  struct SwiftestAppendCacheEntry* e = append_cache_find(key);
  if (e != NULL) {
    e->end = 0;
    e->path[0] = '\0';
  }
}

static void append_cache_forget(const char* filepath) {
  char key[SWIFTEST_APPEND_CACHE_PATH];
  if (append_cache_key(filepath, key)) {
    append_cache_forget_key(key);
  }
}

static void append_cache_store_key(const char* key, int64_t end) {
  struct SwiftestAppendCacheEntry* e = append_cache_find(key);
  if (e == NULL) {
    e = &g_append_cache[g_append_cache_next];
    g_append_cache_next = (g_append_cache_next + 1) % SWIFTEST_APPEND_CACHE_N;
    strcpy(e->path, key);
  }
  e->end = end;
}

/* The valid end of a stream from the cache, without a scan: 1 and *valid_end (the EOS offset) on a hit, else 0 */
static int append_cache_lookup(FILE* fp, const char* filepath, int64_t* valid_end) {
  char path[SWIFTEST_APPEND_CACHE_PATH];
  if (!append_cache_key(filepath, path)) {
    return 0;
  }
  struct SwiftestAppendCacheEntry* e = append_cache_find(path);
  if (e == NULL) {
    return 0;
  }
  unsigned char tail[8];
  if (seek64(fp, 0, SEEK_END) != 0 || tell64(fp) != e->end || e->end < 16 ||
      seek64(fp, e->end - 8, SEEK_SET) != 0 || fread(tail, 1, 8, fp) != 8 ||
      memcmp(tail, kArrowEosBytes, 8) != 0) {
    e->end = 0;
    e->path[0] = '\0';
    return 0;
  }
  *valid_end = e->end - 8;
  return 1;
}

int32_t swiftest_arrow_writer_open(const char* filepath, void* schema_handle,
                                   int32_t open_mode, void** out_writer_handle) {
  struct SwiftestSchemaHandle* sh = (struct SwiftestSchemaHandle*)schema_handle;
  if (filepath == NULL || sh == NULL || out_writer_handle == NULL) {
    set_error("swiftest_arrow_writer_open: invalid arguments");
    return -1;
  }

  struct SwiftestWriterHandle* w =
      (struct SwiftestWriterHandle*)calloc(1, sizeof(struct SwiftestWriterHandle));
  if (w == NULL) {
    set_error("swiftest_arrow_writer_open: out of memory");
    return -1;
  }
  w->ncols = sh->ncols;
  w->cols = (struct SwiftestColMeta*)calloc((size_t)w->ncols, sizeof(struct SwiftestColMeta));
  w->scratch =
      (struct SwiftestColScratch*)calloc((size_t)w->ncols, sizeof(struct SwiftestColScratch));
  if (w->cols == NULL || w->scratch == NULL) {
    free(w->cols);
    free(w->scratch);
    free(w);
    set_error("swiftest_arrow_writer_open: out of memory");
    return -1;
  }
  memcpy(w->cols, sh->cols, (size_t)w->ncols * sizeof(struct SwiftestColMeta));
  for (int32_t i = 0; i < w->ncols; i++) {
    ArrowBufferInit(&w->scratch[i].aux_buf1);
    ArrowBufferInit(&w->scratch[i].aux_buf2);
  }
  ArrowBufferInit(&w->msg_buf);
  ArrowBufferInit(&w->body_buf);

  if (ArrowSchemaDeepCopy(&sh->schema, &w->schema) != NANOARROW_OK) {
    set_error("swiftest_arrow_writer_open: ArrowSchemaDeepCopy failed");
    goto fail;
  }

  struct ArrowError err;
  ArrowErrorInit(&err);
  if (ArrowArrayInitFromSchema(&w->batch_array, &w->schema, &err) != NANOARROW_OK ||
      ArrowArrayFinishBuildingDefault(&w->batch_array, &err) != NANOARROW_OK ||
      ArrowArrayViewInitFromSchema(&w->batch_view, &w->schema, &err) != NANOARROW_OK ||
      ArrowArrayViewSetArrayMinimal(&w->batch_view, &w->batch_array, &err) != NANOARROW_OK) {
    set_error("swiftest_arrow_writer_open: batch view init failed: %s", err.message);
    goto fail;
  }
  if (ArrowIpcEncoderInit(&w->encoder) != NANOARROW_OK) {
    set_error("swiftest_arrow_writer_open: ArrowIpcEncoderInit failed");
    goto fail;
  }

  int need_new_file = (open_mode == SWIFTEST_ARROW_MODE_REPLACE);
  if (!need_new_file) {
    FILE* probe = fopen(filepath, "r+b");
    if (probe == NULL) {
      need_new_file = 1;
    } else {
      int64_t valid_end = 0;
      int64_t file_size = 0;
      int has_clean_eos = 0;
      if (append_cache_lookup(probe, filepath, &valid_end)) {
        has_clean_eos = 1;
        file_size = valid_end + 8;
      } else if (scan_ipc_stream(probe, NULL, NULL, NULL, &valid_end, &file_size,
                                 &has_clean_eos, -1) != 0) {
        fclose(probe);
        goto fail;
      }
      if (has_clean_eos && file_size == valid_end + 8) {
        /* Stream already ends cleanly with 8-byte EOS: seek to overwrite EOS on next batch
         * without shrinking the file (avoids Windows ERROR_USER_MAPPED_FILE when mmap is open). */
        if (seek64(probe, valid_end, SEEK_SET) != 0) {
          set_error("swiftest_arrow_writer_open: seek failed on '%s' (errno=%d)", filepath,
                    errno);
          fclose(probe);
          goto fail;
        }
      } else {
        /* Heal torn trailing bytes: write clean EOS at valid_end and truncate to valid_end + 8 */
        if (seek64(probe, valid_end, SEEK_SET) != 0 ||
            write_all_bytes(probe, kArrowEosBytes, 8) != 0 || fflush(probe) != 0 ||
            truncate64(probe, valid_end + 8) != 0 ||
            seek64(probe, valid_end, SEEK_SET) != 0) {
          set_error("swiftest_arrow_writer_open: failed healing append stream '%s' (errno=%d)",
                    filepath, errno);
          fclose(probe);
          goto fail;
        }
      }
      w->fp = probe;
    }
  }

  if (need_new_file) {
    w->fp = fopen(filepath, "wb");
    if (w->fp == NULL) {
      set_error("swiftest_arrow_writer_open: cannot open '%s' for writing (errno=%d)",
                filepath, errno);
      goto fail;
    }
    w->msg_buf.size_bytes = 0;
    if (ArrowIpcEncoderEncodeSchema(&w->encoder, &w->schema, &err) != NANOARROW_OK ||
        ArrowIpcEncoderFinalizeBuffer(&w->encoder, 1, &w->msg_buf) != NANOARROW_OK) {
      set_error("swiftest_arrow_writer_open: encode schema failed: %s", err.message);
      goto fail;
    }
    int64_t after_schema = w->msg_buf.size_bytes;
    if (write_all_bytes(w->fp, w->msg_buf.data, w->msg_buf.size_bytes) != 0 ||
        write_all_bytes(w->fp, kArrowEosBytes, 8) != 0 || fflush(w->fp) != 0 ||
        seek64(w->fp, after_schema, SEEK_SET) != 0) {
      set_error("swiftest_arrow_writer_open: failed writing schema to '%s' (errno=%d)",
                filepath, errno);
      goto fail;
    }
  }

  /* The cache key now, while the file exists and before the working directory can change */
  w->path = (char*)malloc(SWIFTEST_APPEND_CACHE_PATH);
  if (w->path != NULL && !append_cache_key(filepath, w->path)) {
    free(w->path);
    w->path = NULL;
  }
  *out_writer_handle = w;
  return 0;

fail:
  if (w->fp != NULL) {
    fclose(w->fp);
    w->fp = NULL;
  }
  swiftest_arrow_writer_close(w);
  return -1;
}

int32_t swiftest_arrow_batch_begin(void* writer_handle, int64_t nrows) {
  struct SwiftestWriterHandle* w = (struct SwiftestWriterHandle*)writer_handle;
  if (w == NULL || nrows < 0) {
    set_error("swiftest_arrow_batch_begin: invalid nrows");
    return -1;
  }
  w->current_nrows = nrows;
  ArrowArrayViewSetLength(&w->batch_view, nrows);
  w->batch_view.length = nrows;
  w->batch_view.null_count = 0;
  w->batch_view.buffer_views[0].data.data = NULL;
  w->batch_view.buffer_views[0].size_bytes = 0;
  for (int32_t c = 0; c < w->ncols; c++) {
    struct ArrowArrayView* cv = w->batch_view.children[c];
    cv->length = nrows;
    cv->null_count = 0;
    cv->buffer_views[0].data.data = NULL;
    cv->buffer_views[0].size_bytes = 0;
    if (cv->n_children > 0) {
      cv->children[0]->length = nrows * cv->layout.child_size_elements;
      cv->children[0]->null_count = 0;
      cv->children[0]->buffer_views[0].data.data = NULL;
      cv->children[0]->buffer_views[0].size_bytes = 0;
    }
  }
  return 0;
}

static int stage_col_bytes(struct ArrowBuffer* buf, const void* src, int64_t nbytes) {
  buf->size_bytes = 0;
  if (nbytes <= 0) {
    return 0;
  }
  if (src == NULL || ArrowBufferReserve(buf, nbytes) != NANOARROW_OK) {
    return -1;
  }
  memcpy(buf->data, src, (size_t)nbytes);
  buf->size_bytes = nbytes;
  return 0;
}

int32_t swiftest_arrow_batch_set_int32(void* writer_handle, int32_t col_idx,
                                       const int32_t* data, int64_t nrows) {
  struct SwiftestWriterHandle* w = (struct SwiftestWriterHandle*)writer_handle;
  if (w == NULL || col_idx < 0 || col_idx >= w->ncols || nrows != w->current_nrows ||
      w->cols[col_idx].col_type != SWIFTEST_ARROW_INT32) {
    set_error("swiftest_arrow_batch_set_int32: invalid column %d or row count", col_idx);
    return -1;
  }
  int64_t nbytes = nrows * (int64_t)sizeof(int32_t);
  struct ArrowBuffer* sbuf = &w->scratch[col_idx].aux_buf1;
  if (stage_col_bytes(sbuf, data, nbytes) != 0) {
    set_error("swiftest_arrow_batch_set_int32: buffer staging failed");
    return -1;
  }
  struct ArrowArrayView* cv = w->batch_view.children[col_idx];
  cv->buffer_views[1].data.as_uint8 = (nbytes > 0) ? sbuf->data : NULL;
  cv->buffer_views[1].size_bytes = nbytes;
  return 0;
}

int32_t swiftest_arrow_batch_set_int64(void* writer_handle, int32_t col_idx,
                                       const int64_t* data, int64_t nrows) {
  struct SwiftestWriterHandle* w = (struct SwiftestWriterHandle*)writer_handle;
  if (w == NULL || col_idx < 0 || col_idx >= w->ncols || nrows != w->current_nrows ||
      w->cols[col_idx].col_type != SWIFTEST_ARROW_INT64) {
    set_error("swiftest_arrow_batch_set_int64: invalid column %d or row count", col_idx);
    return -1;
  }
  int64_t nbytes = nrows * (int64_t)sizeof(int64_t);
  struct ArrowBuffer* sbuf = &w->scratch[col_idx].aux_buf1;
  if (stage_col_bytes(sbuf, data, nbytes) != 0) {
    set_error("swiftest_arrow_batch_set_int64: buffer staging failed");
    return -1;
  }
  struct ArrowArrayView* cv = w->batch_view.children[col_idx];
  cv->buffer_views[1].data.as_uint8 = (nbytes > 0) ? sbuf->data : NULL;
  cv->buffer_views[1].size_bytes = nbytes;
  return 0;
}

int32_t swiftest_arrow_batch_set_uint8(void* writer_handle, int32_t col_idx,
                                       const uint8_t* data, int64_t nrows) {
  struct SwiftestWriterHandle* w = (struct SwiftestWriterHandle*)writer_handle;
  if (w == NULL || col_idx < 0 || col_idx >= w->ncols || nrows != w->current_nrows ||
      w->cols[col_idx].col_type != SWIFTEST_ARROW_UINT8) {
    set_error("swiftest_arrow_batch_set_uint8: invalid column %d or row count", col_idx);
    return -1;
  }
  struct ArrowBuffer* sbuf = &w->scratch[col_idx].aux_buf1;
  if (stage_col_bytes(sbuf, data, nrows) != 0) {
    set_error("swiftest_arrow_batch_set_uint8: buffer staging failed");
    return -1;
  }
  struct ArrowArrayView* cv = w->batch_view.children[col_idx];
  cv->buffer_views[1].data.as_uint8 = (nrows > 0) ? sbuf->data : NULL;
  cv->buffer_views[1].size_bytes = nrows;
  return 0;
}

int32_t swiftest_arrow_batch_set_double(void* writer_handle, int32_t col_idx,
                                        const double* data, int64_t nrows) {
  struct SwiftestWriterHandle* w = (struct SwiftestWriterHandle*)writer_handle;
  if (w == NULL || col_idx < 0 || col_idx >= w->ncols || nrows != w->current_nrows) {
    set_error("swiftest_arrow_batch_set_double: invalid column %d or row count", col_idx);
    return -1;
  }
  int32_t ctype = w->cols[col_idx].col_type;
  int32_t lsize = w->cols[col_idx].list_size;
  int64_t nelems = nrows * (int64_t)lsize;
  struct ArrowArrayView* cv = w->batch_view.children[col_idx];
  struct ArrowBuffer* sbuf = &w->scratch[col_idx].aux_buf1;

  if (ctype == SWIFTEST_ARROW_FLOAT64 || ctype == SWIFTEST_ARROW_FIXED_LIST_F64) {
    int64_t nbytes = nelems * (int64_t)sizeof(double);
    if (stage_col_bytes(sbuf, data, nbytes) != 0) {
      set_error("swiftest_arrow_batch_set_double: buffer staging failed");
      return -1;
    }
    struct ArrowArrayView* target =
        (ctype == SWIFTEST_ARROW_FLOAT64) ? cv : cv->children[0];
    target->buffer_views[1].data.as_uint8 = (nbytes > 0) ? sbuf->data : NULL;
    target->buffer_views[1].size_bytes = nbytes;
    return 0;
  }
  if (ctype == SWIFTEST_ARROW_FLOAT32 || ctype == SWIFTEST_ARROW_FIXED_LIST_F32) {
    /* Downcast double -> float32 into reusable column scratch buffer */
    sbuf->size_bytes = 0;
    int64_t fbytes = nelems * (int64_t)sizeof(float);
    if (fbytes > 0) {
      if (data == NULL || ArrowBufferReserve(sbuf, fbytes) != NANOARROW_OK) {
        set_error("swiftest_arrow_batch_set_double: out of memory for float32 buffer");
        return -1;
      }
      float* dst = (float*)sbuf->data;
      for (int64_t i = 0; i < nelems; i++) {
        dst[i] = (float)data[i];
      }
      sbuf->size_bytes = fbytes;
    }
    struct ArrowArrayView* target =
        (ctype == SWIFTEST_ARROW_FLOAT32) ? cv : cv->children[0];
    target->buffer_views[1].data.as_uint8 = (fbytes > 0) ? sbuf->data : NULL;
    target->buffer_views[1].size_bytes = fbytes;
    return 0;
  }

  set_error("swiftest_arrow_batch_set_double: incompatible column type %d", ctype);
  return -1;
}

int32_t swiftest_arrow_batch_set_utf8_fixed(void* writer_handle, int32_t col_idx,
                                            const char* char_buf, int32_t elem_len,
                                            int64_t nrows) {
  struct SwiftestWriterHandle* w = (struct SwiftestWriterHandle*)writer_handle;
  if (w == NULL || col_idx < 0 || col_idx >= w->ncols || nrows != w->current_nrows ||
      elem_len < 0 || w->cols[col_idx].col_type != SWIFTEST_ARROW_UTF8) {
    set_error("swiftest_arrow_batch_set_utf8_fixed: invalid column %d", col_idx);
    return -1;
  }

  struct ArrowBuffer* off_buf = &w->scratch[col_idx].aux_buf1;
  struct ArrowBuffer* str_buf = &w->scratch[col_idx].aux_buf2;
  off_buf->size_bytes = 0;
  str_buf->size_bytes = 0;

  int64_t off_bytes = (nrows + 1) * (int64_t)sizeof(int32_t);
  if (ArrowBufferReserve(off_buf, off_bytes) != NANOARROW_OK ||
      ArrowBufferReserve(str_buf, nrows * (int64_t)elem_len) != NANOARROW_OK) {
    set_error("swiftest_arrow_batch_set_utf8_fixed: out of memory");
    return -1;
  }

  int32_t* offsets = (int32_t*)off_buf->data;
  int32_t cur_off = 0;
  offsets[0] = 0;

  for (int64_t r = 0; r < nrows; r++) {
    const char* s = char_buf + r * (int64_t)elem_len;
    int32_t slen = elem_len;
    while (slen > 0 && (s[slen - 1] == ' ' || s[slen - 1] == '\0')) {
      slen--;
    }
    if (slen > 0) {
      memcpy(str_buf->data + cur_off, s, (size_t)slen);
      cur_off += slen;
    }
    offsets[r + 1] = cur_off;
  }

  off_buf->size_bytes = off_bytes;
  str_buf->size_bytes = cur_off;

  struct ArrowArrayView* cv = w->batch_view.children[col_idx];
  cv->buffer_views[1].data.as_int32 = offsets;
  cv->buffer_views[1].size_bytes = off_bytes;
  cv->buffer_views[2].data.as_uint8 = str_buf->data;
  cv->buffer_views[2].size_bytes = cur_off;
  return 0;
}

int32_t swiftest_arrow_batch_write(void* writer_handle) {
  struct SwiftestWriterHandle* w = (struct SwiftestWriterHandle*)writer_handle;
  if (w == NULL || w->fp == NULL) {
    set_error("swiftest_arrow_batch_write: writer not open");
    return -1;
  }

  struct ArrowError err;
  ArrowErrorInit(&err);
  w->msg_buf.size_bytes = 0;
  w->body_buf.size_bytes = 0;

  if (ArrowIpcEncoderEncodeSimpleRecordBatch(&w->encoder, &w->batch_view, &w->body_buf,
                                             &err) != NANOARROW_OK ||
      ArrowIpcEncoderFinalizeBuffer(&w->encoder, 1, &w->msg_buf) != NANOARROW_OK) {
    set_error("swiftest_arrow_batch_write: encode failed: %s", err.message);
    return -1;
  }

  if (write_all_bytes(w->fp, w->msg_buf.data, w->msg_buf.size_bytes) != 0 ||
      write_all_bytes(w->fp, w->body_buf.data, w->body_buf.size_bytes) != 0) {
    set_error("swiftest_arrow_batch_write: disk write failed");
    return -1;
  }

  /* Write 8-byte EOS, flush to disk so readers see a valid stream immediately, then seek back -8 */
  int64_t pos_after_batch = tell64(w->fp);
  if (pos_after_batch < 0 || write_all_bytes(w->fp, kArrowEosBytes, 8) != 0 ||
      fflush(w->fp) != 0 || seek64(w->fp, pos_after_batch, SEEK_SET) != 0) {
    set_error("swiftest_arrow_batch_write: EOS flush failed");
    return -1;
  }
  return 0;
}

int32_t swiftest_arrow_writer_close(void* writer_handle) {
  struct SwiftestWriterHandle* w = (struct SwiftestWriterHandle*)writer_handle;
  if (w == NULL) {
    return 0;
  }
  int32_t rc = 0;
  if (w->fp != NULL) {
    int64_t end = -1;
    if (write_all_bytes(w->fp, kArrowEosBytes, 8) != 0 || fflush(w->fp) != 0) {
      set_error("swiftest_arrow_writer_close: failed writing trailing EOS");
      rc = -1;
    } else {
      /* The stream ends at the EOS just written only if nothing follows it */
      int64_t pos = tell64(w->fp);
      if (pos > 0 && seek64(w->fp, 0, SEEK_END) == 0 && tell64(w->fp) == pos) {
        end = pos;
      }
    }
    if (fclose(w->fp) != 0) {
      rc = -1;
    }
    w->fp = NULL;
    if (w->path != NULL) {
      if (rc == 0 && end > 0) {
        append_cache_store_key(w->path, end);
      } else {
        append_cache_forget_key(w->path);
      }
    }
  }
  free(w->path);

  ArrowIpcEncoderReset(&w->encoder);
  ArrowArrayViewReset(&w->batch_view);
  if (w->batch_array.release != NULL) {
    ArrowArrayRelease(&w->batch_array);
  }
  if (w->schema.release != NULL) {
    ArrowSchemaRelease(&w->schema);
  }
  if (w->scratch != NULL) {
    for (int32_t i = 0; i < w->ncols; i++) {
      ArrowBufferReset(&w->scratch[i].aux_buf1);
      ArrowBufferReset(&w->scratch[i].aux_buf2);
    }
    free(w->scratch);
  }
  ArrowBufferReset(&w->msg_buf);
  ArrowBufferReset(&w->body_buf);
  free(w->cols);
  free(w);
  return rc;
}

int32_t swiftest_arrow_stream_truncate_batches(const char* filepath,
                                               int64_t keep_nbatches) {
  if (filepath == NULL || keep_nbatches < 0) {
    set_error("swiftest_arrow_stream_truncate_batches: invalid arguments");
    return -1;
  }
  append_cache_forget(filepath);
  FILE* fp = fopen(filepath, "r+b");
  if (fp == NULL) {
    set_error("swiftest_arrow_stream_truncate_batches: cannot open '%s'", filepath);
    return -1;
  }
  int64_t valid_end = 0;
  int64_t file_size = 0;
  int has_clean_eos = 0;
  if (scan_ipc_stream(fp, NULL, NULL, NULL, &valid_end, &file_size, &has_clean_eos,
                      keep_nbatches) != 0) {
    fclose(fp);
    return -1;
  }
  if (!(has_clean_eos && file_size == valid_end + 8)) {
    if (seek64(fp, valid_end, SEEK_SET) != 0 ||
        write_all_bytes(fp, kArrowEosBytes, 8) != 0 || fflush(fp) != 0 ||
        truncate64(fp, valid_end + 8) != 0) {
      set_error("swiftest_arrow_stream_truncate_batches: truncate failed on '%s' (errno=%d)",
                filepath, errno);
      fclose(fp);
      return -1;
    }
  }
  fclose(fp);
  return 0;
}

/* Reader state */
struct SwiftestReaderHandle {
  FILE* fp;
  struct ArrowSchema schema;
  struct ArrowIpcDecoder decoder;
  struct SwiftestBatchBlock* blocks;
  int64_t nbatches;
  int32_t ncols;
  struct SwiftestColMeta* cols;
  struct ArrowBuffer hdr_buf;
  struct ArrowBuffer body_buf;
  struct ArrowArrayView* current_view;
  int64_t current_nrows;
};

static int classify_schema_col(const struct ArrowSchema* field, int32_t* out_type,
                               int32_t* out_list_size) {
  struct ArrowSchemaView sv;
  struct ArrowError err;
  if (ArrowSchemaViewInit(&sv, field, &err) != NANOARROW_OK) {
    return -1;
  }
  switch (sv.type) {
    case NANOARROW_TYPE_INT32:
      *out_type = SWIFTEST_ARROW_INT32;
      *out_list_size = 1;
      return 0;
    case NANOARROW_TYPE_INT64:
      *out_type = SWIFTEST_ARROW_INT64;
      *out_list_size = 1;
      return 0;
    case NANOARROW_TYPE_UINT8:
      *out_type = SWIFTEST_ARROW_UINT8;
      *out_list_size = 1;
      return 0;
    case NANOARROW_TYPE_FLOAT:
      *out_type = SWIFTEST_ARROW_FLOAT32;
      *out_list_size = 1;
      return 0;
    case NANOARROW_TYPE_DOUBLE:
      *out_type = SWIFTEST_ARROW_FLOAT64;
      *out_list_size = 1;
      return 0;
    case NANOARROW_TYPE_STRING:
    case NANOARROW_TYPE_LARGE_STRING:
      *out_type = SWIFTEST_ARROW_UTF8;
      *out_list_size = 1;
      return 0;
    case NANOARROW_TYPE_FIXED_SIZE_LIST: {
      struct ArrowSchemaView child_sv;
      if (field->n_children != 1 ||
          ArrowSchemaViewInit(&child_sv, field->children[0], &err) != NANOARROW_OK) {
        return -1;
      }
      if (child_sv.type == NANOARROW_TYPE_FLOAT) {
        *out_type = SWIFTEST_ARROW_FIXED_LIST_F32;
        *out_list_size = sv.fixed_size;
        return 0;
      }
      if (child_sv.type == NANOARROW_TYPE_DOUBLE) {
        *out_type = SWIFTEST_ARROW_FIXED_LIST_F64;
        *out_list_size = sv.fixed_size;
        return 0;
      }
      return -1;
    }
    default:
      return -1;
  }
}

int32_t swiftest_arrow_reader_open(const char* filepath, void** out_reader_handle,
                                   int64_t* out_nbatches, int32_t* out_ncols) {
  if (filepath == NULL || out_reader_handle == NULL) {
    set_error("swiftest_arrow_reader_open: invalid arguments");
    return -1;
  }

  struct SwiftestReaderHandle* r =
      (struct SwiftestReaderHandle*)calloc(1, sizeof(struct SwiftestReaderHandle));
  if (r == NULL) {
    set_error("swiftest_arrow_reader_open: out of memory");
    return -1;
  }
  ArrowBufferInit(&r->hdr_buf);
  ArrowBufferInit(&r->body_buf);
  r->fp = fopen(filepath, "rb");
  if (r->fp == NULL) {
    set_error("swiftest_arrow_reader_open: cannot open '%s' (errno=%d)", filepath, errno);
    swiftest_arrow_reader_close(r);
    return -1;
  }

  if (scan_ipc_stream(r->fp, &r->schema, &r->blocks, &r->nbatches, NULL, NULL, NULL, -1) != 0) {
    swiftest_arrow_reader_close(r);
    return -1;
  }

  struct ArrowError err;
  ArrowErrorInit(&err);
  if (ArrowIpcDecoderInit(&r->decoder) != NANOARROW_OK ||
      ArrowIpcDecoderSetSchema(&r->decoder, &r->schema, &err) != NANOARROW_OK ||
      ArrowIpcDecoderSetEndianness(&r->decoder, ArrowIpcSystemEndianness()) !=
          NANOARROW_OK) {
    set_error("swiftest_arrow_reader_open: decoder init failed: %s", err.message);
    swiftest_arrow_reader_close(r);
    return -1;
  }

  r->ncols = (int32_t)r->schema.n_children;
  if (r->ncols > 0) {
    r->cols = (struct SwiftestColMeta*)calloc((size_t)r->ncols, sizeof(struct SwiftestColMeta));
    if (r->cols == NULL) {
      set_error("swiftest_arrow_reader_open: out of memory");
      swiftest_arrow_reader_close(r);
      return -1;
    }
    for (int32_t i = 0; i < r->ncols; i++) {
      classify_schema_col(r->schema.children[i], &r->cols[i].col_type,
                          &r->cols[i].list_size);
    }
  }

  if (out_nbatches != NULL) *out_nbatches = r->nbatches;
  if (out_ncols != NULL) *out_ncols = r->ncols;
  *out_reader_handle = r;
  return 0;
}

static int32_t find_col_index(const struct SwiftestReaderHandle* r, const char* col_name) {
  if (r == NULL || col_name == NULL) {
    return -1;
  }
  for (int32_t i = 0; i < r->ncols; i++) {
    if (r->schema.children[i]->name != NULL &&
        strcmp(r->schema.children[i]->name, col_name) == 0) {
      return i;
    }
  }
  return -1;
}

int32_t swiftest_arrow_reader_has_col(void* reader_handle, const char* col_name,
                                      int32_t* out_col_type, int32_t* out_list_size) {
  struct SwiftestReaderHandle* r = (struct SwiftestReaderHandle*)reader_handle;
  int32_t idx = find_col_index(r, col_name);
  if (idx < 0) {
    if (out_col_type != NULL) *out_col_type = 0;
    if (out_list_size != NULL) *out_list_size = 0;
    return 0;
  }
  if (out_col_type != NULL) *out_col_type = r->cols[idx].col_type;
  if (out_list_size != NULL) *out_list_size = r->cols[idx].list_size;
  return 1;
}

int32_t swiftest_arrow_reader_read_batch(void* reader_handle, int64_t batch_idx,
                                         int64_t* out_nrows) {
  struct SwiftestReaderHandle* r = (struct SwiftestReaderHandle*)reader_handle;
  if (r == NULL || r->fp == NULL || batch_idx < 0 || batch_idx >= r->nbatches) {
    set_error("swiftest_arrow_reader_read_batch: batch_idx=%lld out of range [0, %lld)",
              (long long)batch_idx, (long long)(r ? r->nbatches : 0));
    return -1;
  }

  struct SwiftestBatchBlock blk = r->blocks[batch_idx];
  r->hdr_buf.size_bytes = 0;
  r->body_buf.size_bytes = 0;
  if (ArrowBufferReserve(&r->hdr_buf, blk.header_size) != NANOARROW_OK ||
      (blk.body_size > 0 &&
       ArrowBufferReserve(&r->body_buf, blk.body_size) != NANOARROW_OK)) {
    set_error("swiftest_arrow_reader_read_batch: out of memory");
    return -1;
  }

  if (seek64(r->fp, blk.offset, SEEK_SET) != 0 ||
      fread(r->hdr_buf.data, 1, (size_t)blk.header_size, r->fp) != (size_t)blk.header_size) {
    set_error("swiftest_arrow_reader_read_batch: failed reading batch header");
    return -1;
  }
  r->hdr_buf.size_bytes = blk.header_size;

  if (blk.body_size > 0) {
    if (fread(r->body_buf.data, 1, (size_t)blk.body_size, r->fp) != (size_t)blk.body_size) {
      set_error("swiftest_arrow_reader_read_batch: failed reading batch body");
      return -1;
    }
    r->body_buf.size_bytes = blk.body_size;
  }

  struct ArrowBufferView hdr_view;
  hdr_view.data.as_uint8 = r->hdr_buf.data;
  hdr_view.size_bytes = blk.header_size;

  struct ArrowBufferView body_view;
  body_view.data.as_uint8 = r->body_buf.data;
  body_view.size_bytes = blk.body_size;

  struct ArrowError err;
  ArrowErrorInit(&err);
  if (ArrowIpcDecoderDecodeHeader(&r->decoder, hdr_view, &err) != NANOARROW_OK ||
      ArrowIpcDecoderDecodeArrayView(&r->decoder, body_view, -1, &r->current_view,
                                     &err) != NANOARROW_OK) {
    set_error("swiftest_arrow_reader_read_batch: decode failed: %s", err.message);
    return -1;
  }

  r->current_nrows = r->current_view->length;
  if (out_nrows != NULL) {
    *out_nrows = r->current_nrows;
  }
  return 0;
}

int32_t swiftest_arrow_reader_get_int32(void* reader_handle, const char* col_name,
                                        int32_t* out_buf, int64_t max_rows) {
  struct SwiftestReaderHandle* r = (struct SwiftestReaderHandle*)reader_handle;
  if (r == NULL || r->current_view == NULL || out_buf == NULL) {
    set_error("swiftest_arrow_reader_get_int32: no active batch");
    return -1;
  }
  int32_t idx = find_col_index(r, col_name);
  if (idx < 0 || r->cols[idx].col_type != SWIFTEST_ARROW_INT32) {
    set_error("swiftest_arrow_reader_get_int32: column '%s' not found or not int32",
              col_name ? col_name : "");
    return -1;
  }
  int64_t n = (r->current_nrows < max_rows) ? r->current_nrows : max_rows;
  if (n > 0) {
    const int32_t* src = r->current_view->children[idx]->buffer_views[1].data.as_int32;
    memcpy(out_buf, src, (size_t)n * sizeof(int32_t));
  }
  return 0;
}

int32_t swiftest_arrow_reader_get_int64(void* reader_handle, const char* col_name,
                                        int64_t* out_buf, int64_t max_rows) {
  struct SwiftestReaderHandle* r = (struct SwiftestReaderHandle*)reader_handle;
  if (r == NULL || r->current_view == NULL || out_buf == NULL) {
    set_error("swiftest_arrow_reader_get_int64: no active batch");
    return -1;
  }
  int32_t idx = find_col_index(r, col_name);
  if (idx < 0 || r->cols[idx].col_type != SWIFTEST_ARROW_INT64) {
    set_error("swiftest_arrow_reader_get_int64: column '%s' not found or not int64",
              col_name ? col_name : "");
    return -1;
  }
  int64_t n = (r->current_nrows < max_rows) ? r->current_nrows : max_rows;
  if (n > 0) {
    const int64_t* src = r->current_view->children[idx]->buffer_views[1].data.as_int64;
    memcpy(out_buf, src, (size_t)n * sizeof(int64_t));
  }
  return 0;
}

int32_t swiftest_arrow_reader_get_uint8(void* reader_handle, const char* col_name,
                                        uint8_t* out_buf, int64_t max_rows) {
  struct SwiftestReaderHandle* r = (struct SwiftestReaderHandle*)reader_handle;
  if (r == NULL || r->current_view == NULL || out_buf == NULL) {
    set_error("swiftest_arrow_reader_get_uint8: no active batch");
    return -1;
  }
  int32_t idx = find_col_index(r, col_name);
  if (idx < 0 || r->cols[idx].col_type != SWIFTEST_ARROW_UINT8) {
    set_error("swiftest_arrow_reader_get_uint8: column '%s' not found or not uint8",
              col_name ? col_name : "");
    return -1;
  }
  int64_t n = (r->current_nrows < max_rows) ? r->current_nrows : max_rows;
  if (n > 0) {
    const uint8_t* src = r->current_view->children[idx]->buffer_views[1].data.as_uint8;
    memcpy(out_buf, src, (size_t)n);
  }
  return 0;
}

int32_t swiftest_arrow_reader_get_double(void* reader_handle, const char* col_name,
                                         double* out_buf, int64_t max_elems) {
  struct SwiftestReaderHandle* r = (struct SwiftestReaderHandle*)reader_handle;
  if (r == NULL || r->current_view == NULL || out_buf == NULL) {
    set_error("swiftest_arrow_reader_get_double: no active batch");
    return -1;
  }
  int32_t idx = find_col_index(r, col_name);
  if (idx < 0) {
    set_error("swiftest_arrow_reader_get_double: column '%s' not found",
              col_name ? col_name : "");
    return -1;
  }
  int32_t ctype = r->cols[idx].col_type;
  int32_t lsize = r->cols[idx].list_size;
  int64_t total_elems = r->current_nrows * (int64_t)lsize;
  int64_t n = (total_elems < max_elems) ? total_elems : max_elems;
  if (n <= 0) {
    return 0;
  }

  struct ArrowArrayView* cv = r->current_view->children[idx];
  if (ctype == SWIFTEST_ARROW_FLOAT64) {
    memcpy(out_buf, cv->buffer_views[1].data.as_double, (size_t)n * sizeof(double));
    return 0;
  }
  if (ctype == SWIFTEST_ARROW_FIXED_LIST_F64) {
    memcpy(out_buf, cv->children[0]->buffer_views[1].data.as_double,
           (size_t)n * sizeof(double));
    return 0;
  }
  if (ctype == SWIFTEST_ARROW_FLOAT32 || ctype == SWIFTEST_ARROW_FIXED_LIST_F32) {
    const float* src = (ctype == SWIFTEST_ARROW_FLOAT32)
                           ? cv->buffer_views[1].data.as_float
                           : cv->children[0]->buffer_views[1].data.as_float;
    for (int64_t i = 0; i < n; i++) {
      out_buf[i] = (double)src[i];
    }
    return 0;
  }

  set_error("swiftest_arrow_reader_get_double: column '%s' is not floating-point", col_name);
  return -1;
}

int32_t swiftest_arrow_reader_get_utf8_fixed(void* reader_handle, const char* col_name,
                                             char* out_char_buf, int32_t elem_len,
                                             int64_t max_rows) {
  struct SwiftestReaderHandle* r = (struct SwiftestReaderHandle*)reader_handle;
  if (r == NULL || r->current_view == NULL || out_char_buf == NULL || elem_len <= 0) {
    set_error("swiftest_arrow_reader_get_utf8_fixed: invalid arguments");
    return -1;
  }
  int32_t idx = find_col_index(r, col_name);
  if (idx < 0 || r->cols[idx].col_type != SWIFTEST_ARROW_UTF8) {
    set_error("swiftest_arrow_reader_get_utf8_fixed: column '%s' not found or not utf8",
              col_name ? col_name : "");
    return -1;
  }

  int64_t n = (r->current_nrows < max_rows) ? r->current_nrows : max_rows;
  memset(out_char_buf, ' ', (size_t)(n * (int64_t)elem_len));

  struct ArrowArrayView* cv = r->current_view->children[idx];
  for (int64_t row = 0; row < n; row++) {
    struct ArrowStringView sv = ArrowArrayViewGetStringUnsafe(cv, row);
    int64_t copy_len = (sv.size_bytes < elem_len) ? sv.size_bytes : elem_len;
    if (copy_len > 0 && sv.data != NULL) {
      memcpy(out_char_buf + row * (int64_t)elem_len, sv.data, (size_t)copy_len);
    }
  }
  return 0;
}

void swiftest_arrow_reader_close(void* reader_handle) {
  struct SwiftestReaderHandle* r = (struct SwiftestReaderHandle*)reader_handle;
  if (r == NULL) {
    return;
  }
  if (r->fp != NULL) {
    fclose(r->fp);
    r->fp = NULL;
  }
  ArrowIpcDecoderReset(&r->decoder);
  if (r->schema.release != NULL) {
    ArrowSchemaRelease(&r->schema);
  }
  ArrowBufferReset(&r->hdr_buf);
  ArrowBufferReset(&r->body_buf);
  free(r->blocks);
  free(r->cols);
  free(r);
}

int32_t swiftest_arrow_stream_truncate_rows(const char* filepath,
                                            int64_t keep_nrows) {
  if (filepath == NULL || keep_nrows < 0) {
    set_error("swiftest_arrow_stream_truncate_rows: invalid arguments");
    return -1;
  }
  if (keep_nrows == 0) {
    return swiftest_arrow_stream_truncate_batches(filepath, 0);
  }

  void* rh = NULL;
  int64_t nbatches = 0;
  int32_t ncols = 0;
  if (swiftest_arrow_reader_open(filepath, &rh, &nbatches, &ncols) != 0) {
    return -1;
  }

  int64_t cum_rows = 0;
  for (int64_t b = 0; b < nbatches; b++) {
    int64_t bnrows = 0;
    if (swiftest_arrow_reader_read_batch(rh, b, &bnrows) != 0) {
      swiftest_arrow_reader_close(rh);
      return -1;
    }
    if (cum_rows + bnrows < keep_nrows) {
      cum_rows += bnrows;
      continue;
    }
    if (cum_rows + bnrows == keep_nrows) {
      swiftest_arrow_reader_close(rh);
      return swiftest_arrow_stream_truncate_batches(filepath, b + 1);
    }

    /* Straddling batch: slice batch b to prefix [0, r_keep) using an ArrowArray-backed view */
    int64_t r_keep = keep_nrows - cum_rows;
    struct SwiftestReaderHandle* r = (struct SwiftestReaderHandle*)rh;
    int64_t cut_offset = r->blocks[b].offset;
    struct ArrowArrayView* src_view = r->current_view;

    struct ArrowError err;
    ArrowErrorInit(&err);
    struct ArrowArray enc_arr;
    enc_arr.release = NULL;
    struct ArrowArrayView enc_view;
    ArrowArrayViewInitFromType(&enc_view, NANOARROW_TYPE_UNINITIALIZED);

    if (ArrowArrayInitFromSchema(&enc_arr, &r->schema, &err) != NANOARROW_OK ||
        ArrowArrayViewInitFromSchema(&enc_view, &r->schema, &err) != NANOARROW_OK ||
        ArrowArrayViewSetArray(&enc_view, &enc_arr, &err) != NANOARROW_OK) {
      ArrowArrayViewReset(&enc_view);
      if (enc_arr.release != NULL) ArrowArrayRelease(&enc_arr);
      swiftest_arrow_reader_close(rh);
      set_error("swiftest_arrow_stream_truncate_rows: view init failed: %s", err.message);
      return -1;
    }

    enc_view.length = r_keep;
    enc_view.null_count = 0;

    for (int32_t c = 0; c < r->ncols; c++) {
      struct ArrowArrayView* sv = src_view->children[c];
      struct ArrowArrayView* dv = enc_view.children[c];
      dv->length = r_keep;
      dv->null_count = 0;
      dv->buffer_views[0].data.data = NULL;
      dv->buffer_views[0].size_bytes = 0;

      int32_t ctype = r->cols[c].col_type;
      int32_t lsize = r->cols[c].list_size;
      switch (ctype) {
        case SWIFTEST_ARROW_INT32:
          dv->buffer_views[1].data.data = sv->buffer_views[1].data.data;
          dv->buffer_views[1].size_bytes = r_keep * (int64_t)sizeof(int32_t);
          break;
        case SWIFTEST_ARROW_INT64:
          dv->buffer_views[1].data.data = sv->buffer_views[1].data.data;
          dv->buffer_views[1].size_bytes = r_keep * (int64_t)sizeof(int64_t);
          break;
        case SWIFTEST_ARROW_UINT8:
          dv->buffer_views[1].data.data = sv->buffer_views[1].data.data;
          dv->buffer_views[1].size_bytes = r_keep;
          break;
        case SWIFTEST_ARROW_FLOAT32:
          dv->buffer_views[1].data.data = sv->buffer_views[1].data.data;
          dv->buffer_views[1].size_bytes = r_keep * (int64_t)sizeof(float);
          break;
        case SWIFTEST_ARROW_FLOAT64:
          dv->buffer_views[1].data.data = sv->buffer_views[1].data.data;
          dv->buffer_views[1].size_bytes = r_keep * (int64_t)sizeof(double);
          break;
        case SWIFTEST_ARROW_FIXED_LIST_F32: {
          int64_t ne = r_keep * (int64_t)lsize;
          dv->children[0]->length = ne;
          dv->children[0]->null_count = 0;
          dv->children[0]->buffer_views[0].data.data = NULL;
          dv->children[0]->buffer_views[0].size_bytes = 0;
          dv->children[0]->buffer_views[1].data.data = sv->children[0]->buffer_views[1].data.data;
          dv->children[0]->buffer_views[1].size_bytes = ne * (int64_t)sizeof(float);
          break;
        }
        case SWIFTEST_ARROW_FIXED_LIST_F64: {
          int64_t ne = r_keep * (int64_t)lsize;
          dv->children[0]->length = ne;
          dv->children[0]->null_count = 0;
          dv->children[0]->buffer_views[0].data.data = NULL;
          dv->children[0]->buffer_views[0].size_bytes = 0;
          dv->children[0]->buffer_views[1].data.data = sv->children[0]->buffer_views[1].data.data;
          dv->children[0]->buffer_views[1].size_bytes = ne * (int64_t)sizeof(double);
          break;
        }
        case SWIFTEST_ARROW_UTF8: {
          int32_t end_off = sv->buffer_views[1].data.as_int32[r_keep];
          dv->buffer_views[1].data.data = sv->buffer_views[1].data.data;
          dv->buffer_views[1].size_bytes = (r_keep + 1) * (int64_t)sizeof(int32_t);
          dv->buffer_views[2].data.data = sv->buffer_views[2].data.data;
          dv->buffer_views[2].size_bytes = (int64_t)end_off;
          break;
        }
        default:
          ArrowArrayViewReset(&enc_view);
          if (enc_arr.release != NULL) ArrowArrayRelease(&enc_arr);
          swiftest_arrow_reader_close(rh);
          set_error("swiftest_arrow_stream_truncate_rows: unsupported column type %d", ctype);
          return -1;
      }
    }

    struct ArrowIpcEncoder enc;
    if (ArrowIpcEncoderInit(&enc) != NANOARROW_OK) {
      ArrowArrayViewReset(&enc_view);
      if (enc_arr.release != NULL) ArrowArrayRelease(&enc_arr);
      swiftest_arrow_reader_close(rh);
      set_error("swiftest_arrow_stream_truncate_rows: encoder init failed");
      return -1;
    }
    struct ArrowBuffer msg_buf;
    struct ArrowBuffer body_buf;
    ArrowBufferInit(&msg_buf);
    ArrowBufferInit(&body_buf);

    if (ArrowIpcEncoderEncodeSimpleRecordBatch(&enc, &enc_view, &body_buf, &err) != NANOARROW_OK ||
        ArrowIpcEncoderFinalizeBuffer(&enc, 1, &msg_buf) != NANOARROW_OK) {
      ArrowBufferReset(&msg_buf);
      ArrowBufferReset(&body_buf);
      ArrowIpcEncoderReset(&enc);
      ArrowArrayViewReset(&enc_view);
      if (enc_arr.release != NULL) ArrowArrayRelease(&enc_arr);
      swiftest_arrow_reader_close(rh);
      set_error("swiftest_arrow_stream_truncate_rows: slice encode failed: %s", err.message);
      return -1;
    }

    ArrowArrayViewReset(&enc_view);
    if (enc_arr.release != NULL) ArrowArrayRelease(&enc_arr);
    swiftest_arrow_reader_close(rh);

    FILE* fp = fopen(filepath, "r+b");
    if (fp == NULL) {
      ArrowBufferReset(&msg_buf);
      ArrowBufferReset(&body_buf);
      ArrowIpcEncoderReset(&enc);
      set_error("swiftest_arrow_stream_truncate_rows: cannot reopen '%s'", filepath);
      return -1;
    }
    int64_t new_end = cut_offset + msg_buf.size_bytes + body_buf.size_bytes + 8;
    int write_err = (seek64(fp, cut_offset, SEEK_SET) != 0 ||
                     write_all_bytes(fp, msg_buf.data, msg_buf.size_bytes) != 0 ||
                     write_all_bytes(fp, body_buf.data, body_buf.size_bytes) != 0 ||
                     write_all_bytes(fp, kArrowEosBytes, 8) != 0 ||
                     fflush(fp) != 0 ||
                     truncate64(fp, new_end) != 0);
    fclose(fp);
    ArrowBufferReset(&msg_buf);
    ArrowBufferReset(&body_buf);
    ArrowIpcEncoderReset(&enc);
    if (write_err) {
      set_error("swiftest_arrow_stream_truncate_rows: write/truncate failed on '%s'", filepath);
      return -1;
    }
    return 0;
  }

  /* File already contains <= keep_nrows rows */
  swiftest_arrow_reader_close(rh);
  return swiftest_arrow_stream_truncate_batches(filepath, nbatches);
}
