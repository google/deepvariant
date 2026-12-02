/*
 * Copyright 2017 Google LLC.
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

#ifndef LEARNING_GENOMICS_DEEPVARIANT_POSTPROCESS_VARIANTS_H_
#define LEARNING_GENOMICS_DEEPVARIANT_POSTPROCESS_VARIANTS_H_

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "deepvariant/protos/deepvariant.pb.h"
#include "absl/strings/string_view.h"
#include "absl/types/span.h"
#include "third_party/nucleus/io/range_struct.h"
#include "third_party/nucleus/protos/reference.pb.h"

namespace learning {
namespace genomics {
namespace deepvariant {

using std::string;

constexpr char kPhaseSetContigTag[] = "PS_CONTIG";
constexpr char kAltPhaseSetTag[] = "ALT_PS";
constexpr char kFirstVariantInPhaseSetTag[] = "FIRST_VARIANT_IN_BLOCK";
constexpr char kPhaseSetTag[] = "PS";
constexpr int kNullPhaseSetId = -1;

enum class PhaseSetStitchingStatus {
  MATCH = 0,
  SWITCH = 1,
  NOT_ENOUGH_OVERLAP = 2
};

struct VariantPhaseInformation {
  std::string phase_set_shard_id;
  std::string phase_set_region_id;
  PhaseSetStitchingStatus phase_set_stitching_status;
  bool is_first_variant_in_phase_set;
  int64_t first_variant_in_phase_set_start_position;
  bool was_phased_successfully = false;

  bool is_null() const {
    return phase_set_shard_id == std::to_string(kNullPhaseSetId) &&
           phase_set_region_id == std::to_string(kNullPhaseSetId);
  }
};

// Reads TFRecord files of CallVariantsOutput protos (auto-detecting GZIP or
// uncompressed format), filters to `ranges` when non-empty, sorts them based on
// the mapping of chromosome names to FASTA order in `contigs`, and writes the
// sorted uncompressed TFRecord of CallVariantsOutput protos to
// `output_tfrecord_path`.
//
// Variables:
//   contigs: Reference ContigInfo messages defining chromosomal sort order.
//   tfrecord_paths: Input TFRecord shard paths containing CallVariantsOutput.
//   output_tfrecord_path: Destination path for the sorted uncompressed
//     TFRecord.
//   ranges: Optional genomic intervals restricting kept records; empty keeps
//     all.
//
// Returns the total number of sorted CallVariantsOutput records written.
std::uint64_t ProcessSingleSiteCallTfRecords(
    const std::vector<nucleus::genomics::v1::ContigInfo>& contigs,
    absl::Span<const std::string> tfrecord_paths,
    const std::string& output_tfrecord_path,
    absl::Span<const nucleus::RangeStruct> ranges);

// Streams CallVariantsOutput TFRecord files in O(1) memory and appends each
// serialized record to the uncompressed bucket file corresponding to every
// partition in `partitions` that contains `variant.start()` (matching
// `nucleus::RangesContainVariant`). Bucket files for partitions receiving zero
// records are not created.
//
// Buckets are written uncompressed so they can be re-read cheaply; callers
// must provide temporary disk space for the full uncompressed size of the
// routed records (several times the size of GZIP-compressed inputs).
//
// Variables:
//   tfrecord_paths: Input CallVariantsOutput TFRecord file paths to route.
//   partitions: Genomic range lists defining each target partition.
//   output_tfrecord_paths: Destination uncompressed TFRecord paths, one per
//     entry in `partitions` (`output_tfrecord_paths.size() ==
//     partitions.size()`).
//
// Returns a vector of per-partition routed record counts of length
// `partitions.size()`.
std::vector<std::uint64_t> RouteSingleSiteCallTfRecords(
    absl::Span<const std::string> tfrecord_paths,
    absl::Span<const std::vector<nucleus::RangeStruct>> partitions,
    absl::Span<const std::string> output_tfrecord_paths);

// Streams Variant TFRecord files (such as gVCF non-variant site shards) in O(1)
// memory and appends each serialized record to the uncompressed bucket file for
// every partition in `partitions` containing `variant.start()` (matching
// `nucleus::RangesContainVariant`). Bucket files for partitions receiving zero
// records are not created.
//
// Variables:
//   tfrecord_paths: Input Variant TFRecord file paths to route.
//   partitions: Genomic range lists defining each target partition.
//   output_tfrecord_paths: Destination uncompressed TFRecord paths, one per
//     entry in `partitions`.
//
// As with `RouteSingleSiteCallTfRecords`, buckets are uncompressed and need
// temporary disk space for the full uncompressed size of the routed records.
//
// Returns a vector of per-partition routed record counts of length
// `partitions.size()`.
std::vector<std::uint64_t> RouteVariantTfRecords(
    absl::Span<const std::string> tfrecord_paths,
    absl::Span<const std::vector<nucleus::RangeStruct>> partitions,
    absl::Span<const std::string> output_tfrecord_paths);

// Default maximum number of Variant records `SortVariantTfRecords` sorts in
// memory before spilling a sorted chunk to disk.
inline constexpr std::size_t kDefaultMaxSortVariantsInMemory = 100000;
// Default maximum number of sorted chunks `SortVariantTfRecords` merges at
// once. Bounds open file descriptors and read buffers (256 KiB per chunk).
inline constexpr std::size_t kDefaultSortMergeFanIn = 64;

// Reads Variant TFRecord files (auto-detecting GZIP or uncompressed format),
// sorts all Variant records into genomic reference order using `contigs`
// (stable with respect to input order, using `nucleus::CompareVariants`), and
// writes a single sorted uncompressed Variant TFRecord to
// `output_tfrecord_path`.
//
// Memory is bounded with an external merge sort: at most
// `max_variants_in_memory` records are sorted in memory at once and spilled to
// temporary uncompressed chunk files named
// `<basename(output_tfrecord_path)>.sort_chunk_<N>`. Chunks are then merged at
// most `max_merge_fan_in` at a time (multi-pass when needed) and deleted.
// Temporary disk use is up to roughly twice the uncompressed input size.
//
// Variables:
//   contigs: Reference ContigInfo messages defining chromosomal sort order.
//   tfrecord_paths: Input Variant TFRecord paths to merge and sort.
//   output_tfrecord_path: Destination path for the sorted uncompressed
//     TFRecord.
//   scratch_dir: Directory for temporary sort chunks. When empty, chunks are
//     written next to `output_tfrecord_path`. Pass a directory the caller
//     cleans up so chunks do not leak if the process aborts mid-sort.
//   max_variants_in_memory: Maximum records sorted in memory per chunk; must
//     be > 0.
//   max_merge_fan_in: Maximum chunks opened simultaneously per merge pass;
//     must be >= 2.
//
// Returns the total number of sorted Variant records written.
std::uint64_t SortVariantTfRecords(
    const std::vector<nucleus::genomics::v1::ContigInfo>& contigs,
    absl::Span<const std::string> tfrecord_paths,
    const std::string& output_tfrecord_path, absl::string_view scratch_dir = "",
    std::size_t max_variants_in_memory = kDefaultMaxSortVariantsInMemory,
    std::size_t max_merge_fan_in = kDefaultSortMergeFanIn);

// If the variant is phased, and the phase set stitching status is SWITCH,
// and the genotypes are not the same, swap the genotypes.
void MaybeSwapPhase(nucleus::genomics::v1::Variant* variant,
                    const VariantPhaseInformation& variant_phase_info);

// Reads TFRecord of Variant protos, stitch phase sets by maybe swapping the
// genotypes, and setting the PS field, which indicates the contiguous phase
// set. The output Variants are written to the output TFRecord files. The number
// of input files must match the number of output files.
void StitchPhaseSets(absl::Span<const std::string> tfrecord_paths,
                     const std::string& switches_output_path,
                     absl::Span<const std::string> output_tfrecord_paths);

}  // namespace deepvariant
}  // namespace genomics
}  // namespace learning

#endif  // LEARNING_GENOMICS_DEEPVARIANT_POSTPROCESS_VARIANTS_H_
