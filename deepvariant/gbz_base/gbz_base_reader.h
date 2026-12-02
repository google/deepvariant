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

#ifndef LEARNING_GENOMICS_DEEPVARIANT_GBZ_BASE_GBZ_BASE_READER_H_
#define LEARNING_GENOMICS_DEEPVARIANT_GBZ_BASE_GBZ_BASE_READER_H_

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "deepvariant/gbz_base/gbz_base_c_api.h"
#include "absl/status/statusor.h"
#include "absl/strings/string_view.h"
#include "third_party/nucleus/io/range_struct.h"
#include "third_party/nucleus/io/read_struct.h"
#include "third_party/nucleus/io/reader_base.h"
#include "third_party/nucleus/protos/cigar.pb.h"
#include "third_party/nucleus/protos/range.pb.h"
#include "third_party/nucleus/protos/reads.pb.h"

namespace learning {
namespace genomics {
namespace deepvariant {

// Reads haplotype paths from an indexed GBZ-base SQLite database.
//
// Unlike the deleted legacy nucleus::GbzReader, which loaded a whole GBZ graph
// into shared memory, this reader queries an on-disk index, so query memory
// tracks the size of the subgraph being read rather than the size of the
// pangenome.
//
// Not thread-safe. The underlying SQLite connection is opened with
// SQLITE_OPEN_NO_MUTEX, so a single reader must not be queried concurrently
// from multiple threads. Give each thread its own reader.
//
// `db_path` must live on a POSIX filesystem; SQLite cannot read /cns or gs://
// paths directly.
class GbzBaseReader : public nucleus::Reader {
 public:
  // `db_path` is a std::string rather than an absl::string_view because it
  // is handed to the C API as `db_path.c_str()`, which requires NUL
  // termination.
  // `sample_name` is the reference sample in the graph (e.g. "GRCh38").
  // `context` expands every query interval by that many base pairs.
  // `chrom_prefix` (e.g. "chr") is stripped from contig names before querying
  // the graph and restored on the reads that are returned. Supply only when
  // there is a naming discrepancy between caller ranges (e.g. "chr1") and
  // graph contigs (e.g. "1").
  GbzBaseReader(const std::string& db_path, absl::string_view sample_name,
                int context, absl::string_view chrom_prefix = "");

  // Same as the constructor, but returns an error instead of an unusable
  // reader when `db_path` cannot be opened.
  static absl::StatusOr<std::unique_ptr<GbzBaseReader>> Create(
      const std::string& db_path, absl::string_view sample_name, int context,
      absl::string_view chrom_prefix = "");

  ~GbzBaseReader() override;

  // Closes the underlying database session. Safe to call multiple times.
  // Called automatically by the destructor.
  void Close();

  bool IsOpen() const;

  // Returns one Read per haplotype path overlapping `range`.
  absl::StatusOr<std::vector<nucleus::genomics::v1::Read>> Query(
      const nucleus::genomics::v1::Range& range);
  absl::StatusOr<std::vector<nucleus::genomics::v1::Read>> Query(
      const nucleus::RangeStruct& range);

  // Same as Query, but returns ReadStructs, which avoid proto overhead on the
  // DeepVariant candidate generation path. Each call returns newly allocated
  // ReadStruct instances so callers (such as read normalization and phase tag
  // assignment) may safely mutate returned ReadStructs in place.
  absl::StatusOr<std::vector<std::shared_ptr<nucleus::ReadStruct>>>
  QueryReadStruct(const nucleus::genomics::v1::Range& range);
  absl::StatusOr<std::vector<std::shared_ptr<nucleus::ReadStruct>>>
  QueryReadStruct(const nucleus::RangeStruct& range);

  // Returns the number of non-reference haplotypes in the database (excluding
  // reference samples and `sample_name`).
  absl::StatusOr<int64_t> NumHaplotypes();

  // Returns the number of non-reference samples in the database (excluding
  // reference samples and `sample_name`).
  absl::StatusOr<int64_t> NumSamples();

 private:
  GbzBaseReader(GbzBaseSession* session, absl::string_view sample_name,
                int context, absl::string_view chrom_prefix);

  GbzBaseSession* session_;
  std::string sample_name_;
  int context_;
  std::string chrom_prefix_;

  struct PackedQueryResultDeleter {
    void operator()(CGbzQueryResultPacked* p) const {
      if (p != nullptr) {
        gbz_base_free_result_packed(p);
      }
    }
  };

  // Owning handle to a packed query result, freed through the Rust allocator.
  using PackedQueryResult =
      std::unique_ptr<CGbzQueryResultPacked, PackedQueryResultDeleter>;

  // Executes a packed query on `range`, validating session state and mapping
  // FFI status codes to absl::Status.
  absl::StatusOr<PackedQueryResult> ExecutePackedQuery(
      const nucleus::genomics::v1::Range& range);
};

}  // namespace deepvariant
}  // namespace genomics
}  // namespace learning

#endif  // LEARNING_GENOMICS_DEEPVARIANT_GBZ_BASE_GBZ_BASE_READER_H_
