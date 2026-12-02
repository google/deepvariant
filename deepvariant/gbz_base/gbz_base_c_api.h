/*
 * Copyright 2026 Google LLC.
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions
 * are met:
 *
 * 1. Redistributions of source code must retain the above copyright notice,
 *    this list of conditions and the following disclaimer.
 *
 * 2. Redistributions in binary form must reproduce the above copyright
 *    notice, this list of conditions and the following disclaimer in the
 *    documentation and/or other materials provided with the distribution.
 *
 * 3. Neither the name of the copyright holder nor the names of its
 *    contributors may be used to endorse or promote products derived from this
 *    software without specific prior written permission.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
 * AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 * IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
 * ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
 * LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
 * CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
 * SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
 * INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
 * CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
 * ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
 * POSSIBILITY OF SUCH DAMAGE.
 */

#ifndef LEARNING_GENOMICS_DEEPVARIANT_GBZ_BASE_GBZ_BASE_C_API_H_
#define LEARNING_GENOMICS_DEEPVARIANT_GBZ_BASE_GBZ_BASE_C_API_H_

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

// C ABI over the Rust gbz_base wrapper in lib.rs. All strings are
// null-terminated and owned by the callee unless stated otherwise.
//
// A GbzBaseSession must not be used from more than one thread at a time. It
// wraps a SQLite connection opened with SQLITE_OPEN_NO_MUTEX, and crossing the
// ABI boundary drops the Rust compile-time check that would catch this.

typedef struct GbzBaseSession GbzBaseSession;

// Query status codes.
enum {
  GBZ_BASE_OK = 0,
  GBZ_BASE_NOT_FOUND = 1,
  GBZ_BASE_FAILED = 2,
};

typedef struct {
  uint32_t len;
  uint8_t op;
} CGbzCigarOp;

typedef struct {
  uint32_t haplotype_id;
  size_t start;
  // Pointer to read sequence bases of length `bases_len` in the packed arena.
  // NOT null-terminated (NULL if `bases_len == 0`).
  const char* bases;
  size_t bases_len;
  // Pointer to `num_cigar_ops` CIGAR operations (NULL if `num_cigar_ops == 0`).
  const CGbzCigarOp* cigar_ops;
  size_t num_cigar_ops;
} CGbzHaplotypePacked;

typedef struct {
  // Null-terminated C string of length `contig_len` (always non-NULL; `""` on
  // error).
  const char* contig;
  size_t contig_len;
  // Array of `num_reads` packed haplotypes (NULL if `num_reads == 0`).
  const CGbzHaplotypePacked* reads;
  size_t num_reads;
  int32_t status;
  void* internal_handle;
  // NULL on success, otherwise why the query failed.
  const char* error;
} CGbzQueryResultPacked;

#ifdef __cplusplus
static_assert(sizeof(CGbzCigarOp) == 8, "CGbzCigarOp size mismatch");
static_assert(alignof(CGbzCigarOp) == 4, "CGbzCigarOp align mismatch");
static_assert(offsetof(CGbzCigarOp, len) == 0, "CGbzCigarOp.len offset");
static_assert(offsetof(CGbzCigarOp, op) == 4, "CGbzCigarOp.op offset");

static_assert(sizeof(CGbzHaplotypePacked) == 6 * sizeof(size_t),
              "CGbzHaplotypePacked size mismatch");
static_assert(alignof(CGbzHaplotypePacked) == sizeof(size_t),
              "CGbzHaplotypePacked align mismatch");
static_assert(offsetof(CGbzHaplotypePacked, haplotype_id) == 0,
              "CGbzHaplotypePacked.haplotype_id offset");
static_assert(offsetof(CGbzHaplotypePacked, start) == 1 * sizeof(size_t),
              "CGbzHaplotypePacked.start offset");
static_assert(offsetof(CGbzHaplotypePacked, bases) == 2 * sizeof(size_t),
              "CGbzHaplotypePacked.bases offset");
static_assert(offsetof(CGbzHaplotypePacked, bases_len) == 3 * sizeof(size_t),
              "CGbzHaplotypePacked.bases_len offset");
static_assert(offsetof(CGbzHaplotypePacked, cigar_ops) == 4 * sizeof(size_t),
              "CGbzHaplotypePacked.cigar_ops offset");
static_assert(offsetof(CGbzHaplotypePacked, num_cigar_ops) ==
                  5 * sizeof(size_t),
              "CGbzHaplotypePacked.num_cigar_ops offset");

static_assert(sizeof(CGbzQueryResultPacked) == 7 * sizeof(size_t),
              "CGbzQueryResultPacked size mismatch");
static_assert(alignof(CGbzQueryResultPacked) == sizeof(size_t),
              "CGbzQueryResultPacked align mismatch");
static_assert(offsetof(CGbzQueryResultPacked, contig) == 0,
              "CGbzQueryResultPacked.contig offset");
static_assert(offsetof(CGbzQueryResultPacked, contig_len) == 1 * sizeof(size_t),
              "CGbzQueryResultPacked.contig_len offset");
static_assert(offsetof(CGbzQueryResultPacked, reads) == 2 * sizeof(size_t),
              "CGbzQueryResultPacked.reads offset");
static_assert(offsetof(CGbzQueryResultPacked, num_reads) == 3 * sizeof(size_t),
              "CGbzQueryResultPacked.num_reads offset");
static_assert(offsetof(CGbzQueryResultPacked, status) == 4 * sizeof(size_t),
              "CGbzQueryResultPacked.status offset");
static_assert(offsetof(CGbzQueryResultPacked, internal_handle) ==
                  5 * sizeof(size_t),
              "CGbzQueryResultPacked.internal_handle offset");
static_assert(offsetof(CGbzQueryResultPacked, error) == 6 * sizeof(size_t),
              "CGbzQueryResultPacked.error offset");
#endif

// Builds the indexed SQLite database `db_path` from the GBZ graph `gbz_path`.
// Returns false on failure.
bool gbz_base_construct(const char* gbz_path, const char* db_path);

// Opens `db_path`, or returns NULL on failure. Close with gbz_base_close.
GbzBaseSession* gbz_base_open(const char* db_path);

// Closes session, releasing all associated resources. NULL is safe (no-op).
// Callers must ensure exclusive ownership of session (no concurrent access).
void gbz_base_close(GbzBaseSession* session);

// Queries haplotype paths overlapping [start, end) on `contig` (widened by
// `context` bp) and returns a heap-allocated `CGbzQueryResultPacked` owned by
// the caller, which must be freed exactly once via
// `gbz_base_free_result_packed` (returns NULL only on invalid arguments or
// Rust panic).
//
// Callers must check `result->error == NULL` (`result->status == STATUS_OK`)
// before reading `result->contig` or `result->reads`. All inner pointers
// (`contig`, `reads`, `bases`, `cigar_ops`, `error`) borrow from the payload
// arena and become dangling immediately when `gbz_base_free_result_packed`
// runs. Note that `CGbzHaplotypePacked.bases` is NOT null-terminated and must
// be read using `bases_len`.
CGbzQueryResultPacked* gbz_base_query_packed(GbzBaseSession* session,
                                             const char* sample,
                                             const char* contig, size_t start,
                                             size_t end, size_t context);

// Frees the packed query result allocated by `gbz_base_query_packed`. NULL is
// safe (no-op). The caller must not modify `result->internal_handle` or access
// `result` or any inner pointers (`contig`, `reads`, `bases`, `cigar_ops`,
// `error`) after freeing.
void gbz_base_free_result_packed(CGbzQueryResultPacked* result);

// Returns the number of non-reference haplotypes in `session` (excluding
// reference samples and `sample`), or -1 on error.
int64_t gbz_base_num_haplotypes(GbzBaseSession* session, const char* sample);

// Returns the number of non-reference samples in `session` (excluding
// reference samples and `sample`), or -1 on error.
int64_t gbz_base_num_samples(GbzBaseSession* session, const char* sample);

#ifdef __cplusplus
}
#endif

#endif  // LEARNING_GENOMICS_DEEPVARIANT_GBZ_BASE_GBZ_BASE_C_API_H_
