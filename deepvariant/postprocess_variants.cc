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

#include "deepvariant/postprocess_variants.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "deepvariant/protos/deepvariant.pb.h"
#include "absl/algorithm/container.h"
#include "absl/container/flat_hash_map.h"
#ifndef QCHECK_OK
#define QCHECK_OK(status) TF_QCHECK_OK(status)
#endif
#include "absl/status/status.h"
#include "absl/strings/match.h"
#include "absl/strings/numbers.h"
#include "absl/strings/str_cat.h"
#include "absl/strings/str_split.h"
#include "absl/strings/string_view.h"
#include "absl/types/span.h"
#include "third_party/nucleus/io/range_struct.h"
#include "third_party/nucleus/protos/reference.pb.h"
#include "third_party/nucleus/protos/variants.pb.h"
#include "third_party/nucleus/util/utils.h"
#include "tensorflow/core/lib/hash/crc32c.h"
#include "tensorflow/core/lib/io/compression.h"
#include "tensorflow/core/lib/io/random_inputstream.h"
#include "tensorflow/core/lib/io/record_reader.h"
#include "tensorflow/core/lib/io/record_writer.h"
#include "tensorflow/core/platform/env.h"
#include "tensorflow/core/platform/file_system.h"
#include "tensorflow/core/platform/path.h"
#include "tensorflow/core/platform/tstring.h"

namespace learning {
namespace genomics {
namespace deepvariant {

using nucleus::genomics::v1::Variant;
using nucleus::genomics::v1::VariantCall;

namespace {

constexpr size_t kTfRecordReadBufferBytes = 4 * 1024 * 1024;
constexpr size_t kSortChunkReadBufferBytes = 256 * 1024;
// A TFRecord starts with a little-endian uint64 record length followed by the
// masked CRC32C of those 8 bytes.
constexpr size_t kTfRecordLengthBytes = 8;
constexpr size_t kTfRecordHeaderBytes = 12;

// Decodes a 32-bit unsigned integer from 4 little-endian bytes at `ptr`.
//
// Variables:
//   ptr: Pointer to at least 4 bytes in little-endian order.
uint32_t DecodeLittleEndian32(const char* ptr) {
  const auto* b = reinterpret_cast<const unsigned char*>(ptr);
  return static_cast<uint32_t>(b[0]) | (static_cast<uint32_t>(b[1]) << 8) |
         (static_cast<uint32_t>(b[2]) << 16) |
         (static_cast<uint32_t>(b[3]) << 24);
}

// Detects whether `read_file` at `tfrecord_path` is GZIP-compressed via
// `tensorflow::Env`, supporting POSIX, CNS, and GCS paths uniformly.
//
// The first 12 bytes are probed. If they form a valid uncompressed TFRecord
// header (length + matching masked CRC32C) the file is uncompressed, even when
// the record length happens to start with the 2-byte RFC 1952 GZIP magic
// (`0x1f 0x8b`, e.g. a first record of 35615 bytes). Otherwise the GZIP magic
// decides. Falls back to `.gz` suffix matching only if the probe yields a
// non-EOF error.
//
// Variables:
//   read_file: Open `tensorflow::RandomAccessFile` handle for `tfrecord_path`.
//   tfrecord_path: Path or URI to the input TFRecord file.
const char* DetectRecordCompressionType(tensorflow::RandomAccessFile* read_file,
                                        absl::string_view tfrecord_path) {
  if (read_file != nullptr) {
    tensorflow::io::RandomAccessInputStream probe(read_file,
                                                  /*owns_file=*/false);
    tensorflow::tstring header;
    absl::Status status = probe.ReadNBytes(kTfRecordHeaderBytes, &header);
    if (status.ok() || absl::IsOutOfRange(status)) {
      if (header.size() == kTfRecordHeaderBytes) {
        const uint32_t masked_crc =
            DecodeLittleEndian32(header.data() + kTfRecordLengthBytes);
        if (tensorflow::crc32c::Unmask(masked_crc) ==
            tensorflow::crc32c::Value(header.data(), kTfRecordLengthBytes)) {
          return tensorflow::io::compression::kNone;
        }
      }
      if (header.size() >= 2 && static_cast<unsigned char>(header[0]) == 0x1f &&
          static_cast<unsigned char>(header[1]) == 0x8b) {
        return tensorflow::io::compression::kGzip;
      }
      return tensorflow::io::compression::kNone;
    }
  }
  return absl::EndsWith(tfrecord_path, ".gz")
             ? tensorflow::io::compression::kGzip
             : tensorflow::io::compression::kNone;
}

// Indexed half-open genomic interval `[start, end)` mapped to a partition ID.
struct PartitionInterval {
  int64_t start = 0;
  int64_t end = 0;
  std::size_t partition_index = 0;
  int64_t prefix_max_end = 0;
};

// Fast per-contig interval lookup table matching
// `nucleus::RangesContainVariant`
// (`range.reference_name == variant.reference_name() && range.start <=
// variant.start() && range.end > variant.start()`).
class PartitionIntervalIndex {
 public:
  // Builds per-contig sorted interval lists with running `prefix_max_end`
  // bounds for early backward-scan termination.
  //
  // Variables:
  //   partitions: Sequence of per-partition `RangeStruct` interval lists.
  explicit PartitionIntervalIndex(
      absl::Span<const std::vector<nucleus::RangeStruct>> partitions) {
    for (std::size_t p = 0; p < partitions.size(); ++p) {
      for (const nucleus::RangeStruct& range : partitions[p]) {
        if (range.end <= range.start) {
          continue;
        }
        intervals_by_contig_[range.reference_name].push_back(
            PartitionInterval{range.start, range.end, p, range.end});
      }
    }
    for (auto& entry : intervals_by_contig_) {
      std::vector<PartitionInterval>& intervals = entry.second;
      std::sort(intervals.begin(), intervals.end(),
                [](const PartitionInterval& a, const PartitionInterval& b) {
                  if (a.start != b.start) return a.start < b.start;
                  if (a.end != b.end) return a.end < b.end;
                  return a.partition_index < b.partition_index;
                });
      int64_t running_max_end = intervals[0].end;
      for (PartitionInterval& iv : intervals) {
        running_max_end = std::max(running_max_end, iv.end);
        iv.prefix_max_end = running_max_end;
      }
    }
  }

  // Populates `matched_partitions` with every unique partition index containing
  // `(reference_name, variant_start)`.
  //
  // Variables:
  //   reference_name: Contig name of the candidate variant.
  //   variant_start: 0-based start coordinate of the candidate variant.
  //   matched_partitions: Output vector cleared and populated with matching
  //     partition indices.
  void FindMatchingPartitions(
      absl::string_view reference_name, int64_t variant_start,
      std::vector<std::size_t>* matched_partitions) const {
    matched_partitions->clear();
    const auto contig_it = intervals_by_contig_.find(reference_name);
    if (contig_it == intervals_by_contig_.end()) {
      return;
    }
    const std::vector<PartitionInterval>& intervals = contig_it->second;
    const auto upper =
        std::upper_bound(intervals.begin(), intervals.end(), variant_start,
                         [](int64_t pos, const PartitionInterval& iv) {
                           return pos < iv.start;
                         });
    for (std::ptrdiff_t idx = (upper - intervals.begin()) - 1; idx >= 0;
         --idx) {
      const PartitionInterval& iv = intervals[idx];
      if (iv.prefix_max_end <= variant_start) {
        break;
      }
      if (iv.end > variant_start) {
        if (absl::c_find(*matched_partitions, iv.partition_index) ==
            matched_partitions->end()) {
          matched_partitions->push_back(iv.partition_index);
        }
      }
    }
  }

 private:
  absl::flat_hash_map<std::string, std::vector<PartitionInterval>>
      intervals_by_contig_;
};

void SortSingleSiteCalls(
    const std::vector<nucleus::genomics::v1::ContigInfo>& contigs,
    std::vector<CallVariantsOutput>* calls) {
  if (calls->empty()) {
    return;
  }
  // Create the mapping from contig to pos_in_fasta.
  std::map<std::string, int> contig_name_to_pos_in_fasta =
      nucleus::MapContigNameToPosInFasta(contigs);
  absl::c_stable_sort(
      *calls, [&contig_name_to_pos_in_fasta](const CallVariantsOutput& a,
                                             const CallVariantsOutput& b) {
        return nucleus::CompareVariants(a.variant(), b.variant(),
                                        contig_name_to_pos_in_fasta);
      });
}

// Sorts `variants` in place into chromosomal FASTA order using `contigs` and
// `nucleus::CompareVariants`.
//
// Variables:
//   contigs: Reference ContigInfo messages defining chromosomal sort order.
//   variants: Pointer to vector of `Variant` protos to sort in place.
void SortVariants(const std::vector<nucleus::genomics::v1::ContigInfo>& contigs,
                  std::vector<Variant>* variants) {
  if (variants->empty()) {
    return;
  }
  std::map<std::string, int> contig_name_to_pos_in_fasta =
      nucleus::MapContigNameToPosInFasta(contigs);
  absl::c_stable_sort(*variants, [&contig_name_to_pos_in_fasta](
                                     const Variant& a, const Variant& b) {
    return nucleus::CompareVariants(a, b, contig_name_to_pos_in_fasta);
  });
}

// Writes `variants` to a single uncompressed TFRecord file at `output_path`.
//
// Variables:
//   env: TensorFlow filesystem environment.
//   variants: Ordered sequence of `Variant` protos to serialize.
//   output_path: Destination TFRecord file path.
void WriteVariantsToUncompressedTfRecord(tensorflow::Env* env,
                                         absl::Span<const Variant> variants,
                                         const std::string& output_path) {
  std::unique_ptr<tensorflow::WritableFile> output_file;
  QCHECK_OK(env->NewWritableFile(output_path, &output_file));
  tensorflow::io::RecordWriter output_writer(output_file.get());
  std::string serialized_record;
  for (const Variant& variant : variants) {
    QCHECK(variant.SerializeToString(&serialized_record));
    QCHECK_OK(output_writer.WriteRecord(serialized_record))
        << "Failed to write sorted Variant record";
  }
  QCHECK_OK(output_writer.Flush()) << "Failed to flush sorted Variant writer";
  QCHECK_OK(output_file->Close());
}

// Shared O(1)-memory streaming router implementation for TFRecord files.
//
// Variables:
//   tfrecord_paths: Input TFRecord shard paths to scan once.
//   partitions: Target genomic partitions.
//   output_tfrecord_paths: Destination uncompressed bucket paths per partition.
//   extract_coords: Callable `(const tensorflow::tstring& data,
//     std::string* ref_name, int64_t* start)` extracting genomic coordinates.
template <typename CoordExtractor>
std::vector<std::uint64_t> RouteTfRecordsImpl(
    absl::Span<const std::string> tfrecord_paths,
    absl::Span<const std::vector<nucleus::RangeStruct>> partitions,
    absl::Span<const std::string> output_tfrecord_paths,
    CoordExtractor extract_coords) {
  CHECK_EQ(partitions.size(), output_tfrecord_paths.size());
  const std::size_t num_partitions = partitions.size();
  std::vector<std::uint64_t> counts(num_partitions, 0);
  if (num_partitions == 0 || tfrecord_paths.empty()) {
    return counts;
  }

  const PartitionIntervalIndex partition_index(partitions);
  tensorflow::Env* env = tensorflow::Env::Default();
  std::vector<std::unique_ptr<tensorflow::WritableFile>> output_files(
      num_partitions);
  std::vector<std::unique_ptr<tensorflow::io::RecordWriter>> output_writers(
      num_partitions);
  std::vector<std::size_t> matched_partitions;
  std::string ref_name;
  int64_t variant_start = 0;

  for (const std::string& tfrecord_path : tfrecord_paths) {
    std::unique_ptr<tensorflow::RandomAccessFile> read_file;
    QCHECK_OK(env->NewRandomAccessFile(tfrecord_path, &read_file));
    const char* const option =
        DetectRecordCompressionType(read_file.get(), tfrecord_path);
    tensorflow::io::RecordReaderOptions reader_options =
        tensorflow::io::RecordReaderOptions::CreateRecordReaderOptions(option);
    reader_options.buffer_size = kTfRecordReadBufferBytes;
    tensorflow::io::RecordReader reader(read_file.get(), reader_options);

    std::uint64_t offset = 0;
    tensorflow::tstring data;
    absl::Status read_status;
    while ((read_status = reader.ReadRecord(&offset, &data)).ok()) {
      extract_coords(data, &ref_name, &variant_start);
      partition_index.FindMatchingPartitions(ref_name, variant_start,
                                             &matched_partitions);
      for (const std::size_t p : matched_partitions) {
        if (output_writers[p] == nullptr) {
          QCHECK_OK(
              env->NewWritableFile(output_tfrecord_paths[p], &output_files[p]));
          output_writers[p] = std::make_unique<tensorflow::io::RecordWriter>(
              output_files[p].get());
        }
        QCHECK_OK(output_writers[p]->WriteRecord(data))
            << "Failed to write routed TFRecord";
        ++counts[p];
      }
    }
    QCHECK(absl::IsOutOfRange(read_status))
        << "Failed reading TFRecord " << tfrecord_path << ": " << read_status;
  }

  for (std::size_t p = 0; p < num_partitions; ++p) {
    if (output_writers[p] != nullptr) {
      QCHECK_OK(output_writers[p]->Flush())
          << "Failed to flush routed TFRecord writer for partition " << p;
      output_writers[p].reset();
      QCHECK_OK(output_files[p]->Close());
      output_files[p].reset();
    }
  }
  return counts;
}

// Deletes a temporary sort chunk, logging (not failing) when deletion fails so
// leaked scratch files are visible to the operator.
//
// Variables:
//   env: TensorFlow filesystem environment.
//   chunk_path: Path of the temporary sort chunk to delete.
void DeleteSortChunk(tensorflow::Env* env, const std::string& chunk_path) {
  const absl::Status status = env->DeleteFile(chunk_path);
  if (!status.ok()) {
    LOG(WARNING) << "Failed to delete temporary sort chunk " << chunk_path
                 << ": " << status;
  }
}

// One pending record of a sorted chunk during a k-way merge. `raw` keeps the
// serialized bytes so the record is written through without re-serialization;
// `variant` is only used for ordering.
struct SortMergeItem {
  Variant variant;
  tensorflow::tstring raw;
  std::size_t chunk_index = 0;
  std::uint64_t seq_in_chunk = 0;
};

// Streams a k-way min-heap merge of sorted uncompressed Variant TFRecord
// chunks into a single sorted uncompressed TFRecord. Ties are broken by
// `(chunk_index, seq_in_chunk)` so the merge is stable with respect to the
// order of `chunk_paths`. Holds one open file and one read buffer per chunk,
// so callers must bound `chunk_paths.size()`.
//
// Variables:
//   env: TensorFlow filesystem environment.
//   contig_name_to_pos_in_fasta: Contig name to reference order index.
//   chunk_paths: Sorted uncompressed Variant TFRecord chunks, in input order.
//   output_path: Destination uncompressed TFRecord path.
void MergeSortedVariantChunks(
    tensorflow::Env* env,
    const std::map<std::string, int>& contig_name_to_pos_in_fasta,
    absl::Span<const std::string> chunk_paths, const std::string& output_path) {
  // Comparator yielding a min-heap with `absl::c_push_heap` /
  // `absl::c_pop_heap`.
  auto heap_greater = [&contig_name_to_pos_in_fasta](const SortMergeItem& a,
                                                     const SortMergeItem& b) {
    if (nucleus::CompareVariants(a.variant, b.variant,
                                 contig_name_to_pos_in_fasta)) {
      return false;
    }
    if (nucleus::CompareVariants(b.variant, a.variant,
                                 contig_name_to_pos_in_fasta)) {
      return true;
    }
    if (a.chunk_index != b.chunk_index) {
      return a.chunk_index > b.chunk_index;
    }
    return a.seq_in_chunk > b.seq_in_chunk;
  };

  std::vector<std::unique_ptr<tensorflow::RandomAccessFile>> chunk_files(
      chunk_paths.size());
  std::vector<std::unique_ptr<tensorflow::io::RecordReader>> chunk_readers(
      chunk_paths.size());
  std::vector<std::uint64_t> chunk_offsets(chunk_paths.size(), 0);
  std::vector<std::uint64_t> chunk_seqs(chunk_paths.size(), 0);
  std::vector<SortMergeItem> min_heap;
  min_heap.reserve(chunk_paths.size());

  tensorflow::io::RecordReaderOptions chunk_reader_opts =
      tensorflow::io::RecordReaderOptions::CreateRecordReaderOptions(
          tensorflow::io::compression::kNone);
  chunk_reader_opts.buffer_size = kSortChunkReadBufferBytes;

  auto push_next_from_chunk = [&](std::size_t c) {
    SortMergeItem item;
    absl::Status st =
        chunk_readers[c]->ReadRecord(&chunk_offsets[c], &item.raw);
    if (st.ok()) {
      QCHECK(item.variant.ParseFromArray(item.raw.data(), item.raw.length()))
          << "Failed to parse Variant record in " << chunk_paths[c];
      item.chunk_index = c;
      item.seq_in_chunk = chunk_seqs[c]++;
      min_heap.push_back(std::move(item));
      absl::c_push_heap(min_heap, heap_greater);
      return;
    }
    QCHECK(absl::IsOutOfRange(st)) << "Failed reading temporary sort chunk "
                                   << chunk_paths[c] << ": " << st;
  };

  for (std::size_t c = 0; c < chunk_paths.size(); ++c) {
    QCHECK_OK(env->NewRandomAccessFile(chunk_paths[c], &chunk_files[c]));
    chunk_readers[c] = std::make_unique<tensorflow::io::RecordReader>(
        chunk_files[c].get(), chunk_reader_opts);
    push_next_from_chunk(c);
  }

  std::unique_ptr<tensorflow::WritableFile> output_file;
  QCHECK_OK(env->NewWritableFile(output_path, &output_file));
  {
    tensorflow::io::RecordWriter output_writer(output_file.get());
    while (!min_heap.empty()) {
      absl::c_pop_heap(min_heap, heap_greater);
      const SortMergeItem top = std::move(min_heap.back());
      min_heap.pop_back();
      QCHECK_OK(output_writer.WriteRecord(top.raw))
          << "Failed to write merged sorted Variant";
      push_next_from_chunk(top.chunk_index);
    }
    QCHECK_OK(output_writer.Flush()) << "Failed to flush sorted Variant writer";
  }
  QCHECK_OK(output_file->Close());
}

// Loads phasing info from merge_reads output.
// Returns a map from (phase_set_shard_id, phase_set_region_id) to a
// PhaseSetStitchingStatus integer.
std::map<std::pair<std::string, std::string>, int> LoadPhasingInfo(
    const std::string& switches_output_path) {
  std::map<std::pair<std::string, std::string>, int> phasing_info;
  std::ifstream infile(switches_output_path);
  std::string line;
  while (std::getline(infile, line)) {
    if (line.empty()) continue;
    std::vector<std::string> parts = absl::StrSplit(line, '\t');
    CHECK_EQ(parts.size(), 3) << "Invalid line in switches file: " << line;
    int switch_status;
    CHECK(absl::SimpleAtoi(parts[2], &switch_status))
        << "Invalid switch status: " << parts[2];
    phasing_info[{parts[0], parts[1]}] = switch_status;
  }
  return phasing_info;
}

// Looks up the FIRST_VARIANT_IN_BLOCK info field in the variant.
bool IsFirstVariantInPhaseSet(const Variant& variant) {
  if (variant.info().find(kFirstVariantInPhaseSetTag) == variant.info().end()) {
    return false;
  }
  return variant.info().at(kFirstVariantInPhaseSetTag).values(0).bool_value();
}

// Parses the PS_CONTIG info field in the variant.
bool GetShardAndRegionFromPsContig(
    const Variant& variant, std::pair<std::string, std::string>* phase_set) {
  if (variant.info().find(kPhaseSetContigTag) != variant.info().end() &&
      variant.info().at(kPhaseSetContigTag).values_size() > 0) {
    std::vector<std::string> parts = absl::StrSplit(
        variant.info().at(kPhaseSetContigTag).values(0).string_value(), '-');
    CHECK_EQ(parts.size(), 2)
        << "Invalid PS_CONTIG: "
        << variant.info().at(kPhaseSetContigTag).values(0).string_value();
    *phase_set = {parts[0], parts[1]};
    return true;
  }
  return false;
}

// Returns the phase set information for the given variant.
VariantPhaseInformation GetVariantPhaseInformation(
    const Variant& variant,
    const std::map<std::pair<std::string, std::string>, int>&
        stitching_status_by_phase_set,
    const VariantPhaseInformation& previous_variant_phase_info) {
  std::pair<std::string, std::string> phase_set;
  bool has_ps_contig = GetShardAndRegionFromPsContig(variant, &phase_set);
  if (!has_ps_contig) {
    return previous_variant_phase_info;
  }

  std::string phase_set_shard_id = phase_set.first;
  std::string phase_set_region_id = phase_set.second;
  int stitching_status_integer = 0;
  if (stitching_status_by_phase_set.find(phase_set) !=
      stitching_status_by_phase_set.end()) {
    stitching_status_integer = stitching_status_by_phase_set.at(phase_set);
  }
  PhaseSetStitchingStatus stitching_status =
      static_cast<PhaseSetStitchingStatus>(stitching_status_integer);

  if (previous_variant_phase_info.is_null()) {
    return VariantPhaseInformation{phase_set_shard_id, phase_set_region_id,
                                   stitching_status,   true,
                                   variant.start(),    false};
  }

  if (phase_set_shard_id == previous_variant_phase_info.phase_set_shard_id &&
      phase_set_region_id == previous_variant_phase_info.phase_set_region_id) {
    VariantPhaseInformation new_info = previous_variant_phase_info;
    if (previous_variant_phase_info.was_phased_successfully) {
      new_info.is_first_variant_in_phase_set = false;
    }
    return new_info;
  }

  // Start a new phase set.
  if (IsFirstVariantInPhaseSet(variant) ||
      stitching_status == PhaseSetStitchingStatus::NOT_ENOUGH_OVERLAP) {
    return VariantPhaseInformation{phase_set_shard_id, phase_set_region_id,
                                   stitching_status,   true,
                                   variant.start(),    false};
  }

  return VariantPhaseInformation{
      previous_variant_phase_info.phase_set_shard_id,
      previous_variant_phase_info.phase_set_region_id,
      stitching_status,
      false,
      previous_variant_phase_info.first_variant_in_phase_set_start_position,
      false};
}

}  // namespace

void MaybeSwapPhase(nucleus::genomics::v1::Variant* variant,
                    const VariantPhaseInformation& variant_phase_info) {
  if (!(variant->info().count(kPhaseSetContigTag) &&
        variant->info().count(kAltPhaseSetTag)) ||
      !variant->calls(0).is_phased()) {
    return;
  }

  VariantCall* call = variant->mutable_calls(0);
  if (variant_phase_info.phase_set_stitching_status ==
          PhaseSetStitchingStatus::SWITCH &&
      variant->calls(0).genotype(0) != variant->calls(0).genotype(1)) {
    // Swap the genotypes.
    std::vector<int> ordered_gt = {call->genotype(0), call->genotype(1)};
    std::swap(ordered_gt[0], ordered_gt[1]);
    call->clear_genotype();
    for (int gt : ordered_gt) {
      call->add_genotype(gt);
    }
  }
  call->set_is_phased(true);
  // Set PS info field.
  nucleus::genomics::v1::ListValue ps_info;
  nucleus::genomics::v1::Value* ps_value = ps_info.add_values();
  ps_value->set_int_value(
      variant_phase_info.first_variant_in_phase_set_start_position + 1);
  (*call->mutable_info())[kPhaseSetTag] = ps_info;
}

std::uint64_t ProcessSingleSiteCallTfRecords(
    const std::vector<nucleus::genomics::v1::ContigInfo>& contigs,
    absl::Span<const std::string> tfrecord_paths,
    const std::string& output_tfrecord_path,
    absl::Span<const nucleus::RangeStruct> ranges) {
  std::vector<CallVariantsOutput> single_site_calls;
  tensorflow::Env* env = tensorflow::Env::Default();
  std::vector<std::vector<nucleus::RangeStruct>> single_partition;
  if (!ranges.empty()) {
    single_partition.push_back(
        std::vector<nucleus::RangeStruct>(ranges.begin(), ranges.end()));
  }
  const PartitionIntervalIndex range_index(single_partition);
  std::vector<std::size_t> matched_partitions;

  for (const std::string& tfrecord_path : tfrecord_paths) {
    std::unique_ptr<tensorflow::RandomAccessFile> read_file;
    QCHECK_OK(env->NewRandomAccessFile(tfrecord_path, &read_file));
    const char* const option =
        DetectRecordCompressionType(read_file.get(), tfrecord_path);
    tensorflow::io::RecordReaderOptions reader_options =
        tensorflow::io::RecordReaderOptions::CreateRecordReaderOptions(option);
    reader_options.buffer_size = kTfRecordReadBufferBytes;
    tensorflow::io::RecordReader reader(read_file.get(), reader_options);

    std::uint64_t offset = 0;
    tensorflow::tstring data;
    absl::Status read_status;
    LOG(INFO) << "Read from: " << tfrecord_path;
    while ((read_status = reader.ReadRecord(&offset, &data)).ok()) {
      CallVariantsOutput single_site_call;
      QCHECK(single_site_call.ParseFromArray(data.data(), data.length()))
          << "Failed to parse CallVariantsOutput";
      // Here we assume each variant has only 1 call.
      QCHECK_EQ(single_site_call.variant().calls_size(), 1);
      if (ranges.empty()) {
        single_site_calls.push_back(std::move(single_site_call));
      } else {
        range_index.FindMatchingPartitions(
            single_site_call.variant().reference_name(),
            single_site_call.variant().start(), &matched_partitions);
        if (!matched_partitions.empty()) {
          single_site_calls.push_back(std::move(single_site_call));
        }
      }
    }
    QCHECK(absl::IsOutOfRange(read_status))
        << "Failed reading TFRecord " << tfrecord_path << ": " << read_status;
    if (tfrecord_paths.size() > 1) {
      LOG(INFO) << "Done reading: " << tfrecord_path
                << ". #entries in single_site_calls = "
                << std::to_string(single_site_calls.size());
    }
  }
  LOG(INFO) << "Total #entries in single_site_calls = "
            << std::to_string(single_site_calls.size());
  VLOG(3) << "Start SortSingleSiteCalls";
  SortSingleSiteCalls(contigs, &single_site_calls);
  VLOG(3) << "Done SortSingleSiteCalls";

  // Write sorted calls to output_tfrecord_path.
  std::unique_ptr<tensorflow::WritableFile> output_file;
  QCHECK_OK(tensorflow::Env::Default()->NewWritableFile(output_tfrecord_path,
                                                        &output_file));
  tensorflow::io::RecordWriter output_writer(output_file.get());
  std::string serialized_record;
  for (const auto& single_site_call : single_site_calls) {
    QCHECK(single_site_call.SerializeToString(&serialized_record));
    QCHECK_OK(output_writer.WriteRecord(serialized_record))
        << "Failed to write serialized proto to output_writer";
  }
  QCHECK_OK(output_writer.Flush()) << "Failed to flush the output writer.";
  QCHECK_OK(output_file->Close());
  return single_site_calls.size();
}

std::vector<std::uint64_t> RouteSingleSiteCallTfRecords(
    absl::Span<const std::string> tfrecord_paths,
    absl::Span<const std::vector<nucleus::RangeStruct>> partitions,
    absl::Span<const std::string> output_tfrecord_paths) {
  CallVariantsOutput single_site_call;
  return RouteTfRecordsImpl(
      tfrecord_paths, partitions, output_tfrecord_paths,
      [&single_site_call](const tensorflow::tstring& data,
                          std::string* ref_name, int64_t* start) {
        QCHECK(single_site_call.ParseFromArray(data.data(), data.length()))
            << "Failed to parse CallVariantsOutput";
        QCHECK_EQ(single_site_call.variant().calls_size(), 1);
        *ref_name = single_site_call.variant().reference_name();
        *start = single_site_call.variant().start();
      });
}

std::vector<std::uint64_t> RouteVariantTfRecords(
    absl::Span<const std::string> tfrecord_paths,
    absl::Span<const std::vector<nucleus::RangeStruct>> partitions,
    absl::Span<const std::string> output_tfrecord_paths) {
  Variant variant;
  return RouteTfRecordsImpl(
      tfrecord_paths, partitions, output_tfrecord_paths,
      [&variant](const tensorflow::tstring& data, std::string* ref_name,
                 int64_t* start) {
        QCHECK(variant.ParseFromArray(data.data(), data.length()))
            << "Failed to parse Variant record";
        *ref_name = variant.reference_name();
        *start = variant.start();
      });
}

std::uint64_t SortVariantTfRecords(
    const std::vector<nucleus::genomics::v1::ContigInfo>& contigs,
    absl::Span<const std::string> tfrecord_paths,
    const std::string& output_tfrecord_path, absl::string_view scratch_dir,
    std::size_t max_variants_in_memory, std::size_t max_merge_fan_in) {
  QCHECK_GT(max_variants_in_memory, 0);
  QCHECK_GE(max_merge_fan_in, 2);
  tensorflow::Env* env = tensorflow::Env::Default();
  std::vector<Variant> variants;
  variants.reserve(std::min<std::size_t>(max_variants_in_memory, 8192));
  std::vector<std::string> chunk_paths;
  std::uint64_t total_records = 0;

  // Temporary chunks live in `scratch_dir` when given (so the caller's
  // temporary directory cleans them up on failure), next to the output
  // otherwise.
  const std::string chunk_prefix =
      (scratch_dir.empty()
           ? output_tfrecord_path
           : tensorflow::io::JoinPath(
                 scratch_dir, tensorflow::io::Basename(output_tfrecord_path))) +
      ".sort_chunk_";
  std::size_t next_chunk_id = 0;
  auto new_chunk_path = [&chunk_prefix, &next_chunk_id]() {
    return absl::StrCat(chunk_prefix, next_chunk_id++);
  };

  auto flush_chunk = [&]() {
    SortVariants(contigs, &variants);
    std::string chunk_path = new_chunk_path();
    WriteVariantsToUncompressedTfRecord(env, variants, chunk_path);
    chunk_paths.push_back(std::move(chunk_path));
    variants.clear();
  };

  for (const std::string& tfrecord_path : tfrecord_paths) {
    std::unique_ptr<tensorflow::RandomAccessFile> read_file;
    QCHECK_OK(env->NewRandomAccessFile(tfrecord_path, &read_file));
    const char* const option =
        DetectRecordCompressionType(read_file.get(), tfrecord_path);
    tensorflow::io::RecordReaderOptions reader_options =
        tensorflow::io::RecordReaderOptions::CreateRecordReaderOptions(option);
    reader_options.buffer_size = kTfRecordReadBufferBytes;
    tensorflow::io::RecordReader reader(read_file.get(), reader_options);

    std::uint64_t offset = 0;
    tensorflow::tstring data;
    absl::Status read_status;
    while ((read_status = reader.ReadRecord(&offset, &data)).ok()) {
      Variant variant;
      QCHECK(variant.ParseFromArray(data.data(), data.length()))
          << "Failed to parse Variant record";
      variants.push_back(std::move(variant));
      ++total_records;
      if (variants.size() >= max_variants_in_memory) {
        flush_chunk();
      }
    }
    QCHECK(absl::IsOutOfRange(read_status))
        << "Failed reading TFRecord " << tfrecord_path << ": " << read_status;
  }

  if (chunk_paths.empty()) {
    SortVariants(contigs, &variants);
    WriteVariantsToUncompressedTfRecord(env, variants, output_tfrecord_path);
    return total_records;
  }

  if (!variants.empty()) {
    flush_chunk();
  }

  const std::map<std::string, int> contig_name_to_pos_in_fasta =
      nucleus::MapContigNameToPosInFasta(contigs);

  // Bound open files and read buffers: while there are more chunks than
  // `max_merge_fan_in`, merge consecutive groups into larger intermediate
  // chunks. Grouping consecutive chunks preserves input-order tie-breaking.
  while (chunk_paths.size() > max_merge_fan_in) {
    std::vector<std::string> merged_paths;
    merged_paths.reserve(chunk_paths.size() / max_merge_fan_in + 1);
    for (std::size_t i = 0; i < chunk_paths.size(); i += max_merge_fan_in) {
      const absl::Span<const std::string> group =
          absl::MakeConstSpan(chunk_paths)
              .subspan(i, std::min(max_merge_fan_in, chunk_paths.size() - i));
      if (group.size() == 1) {
        merged_paths.push_back(group[0]);
        continue;
      }
      std::string merged_path = new_chunk_path();
      MergeSortedVariantChunks(env, contig_name_to_pos_in_fasta, group,
                               merged_path);
      for (const std::string& chunk_path : group) {
        DeleteSortChunk(env, chunk_path);
      }
      merged_paths.push_back(std::move(merged_path));
    }
    chunk_paths = std::move(merged_paths);
  }

  MergeSortedVariantChunks(env, contig_name_to_pos_in_fasta, chunk_paths,
                           output_tfrecord_path);
  for (const std::string& chunk_path : chunk_paths) {
    DeleteSortChunk(env, chunk_path);
  }
  return total_records;
}

void StitchPhaseSets(absl::Span<const std::string> tfrecord_paths,
                     const std::string& switches_output_path,
                     absl::Span<const std::string> output_tfrecord_paths) {
  std::map<std::pair<std::string, std::string>, int>
      stitching_status_by_phase_set = LoadPhasingInfo(switches_output_path);
  LOG(INFO) << "Loaded " << stitching_status_by_phase_set.size()
            << " entries from switches file.";
  CHECK_EQ(tfrecord_paths.size(), output_tfrecord_paths.size());

  VariantPhaseInformation previous_variant_phase_info{
      std::to_string(kNullPhaseSetId),
      std::to_string(kNullPhaseSetId),
      PhaseSetStitchingStatus::MATCH,
      false,
      -1,
      false};

  tensorflow::Env* env = tensorflow::Env::Default();

  // The tfrecord_paths must be in sorted order.
  int num_variants = 0;
  for (int i = 0; i < tfrecord_paths.size(); ++i) {
    const string& tfrecord_path = tfrecord_paths[i];
    const string& output_tfrecord_path = output_tfrecord_paths[i];
    std::unique_ptr<tensorflow::RandomAccessFile> read_file;
    QCHECK_OK(env->NewRandomAccessFile(tfrecord_path, &read_file));
    const char* const option = tensorflow::io::compression::kNone;
    tensorflow::io::RecordReader reader(
        read_file.get(),
        tensorflow::io::RecordReaderOptions::CreateRecordReaderOptions(option));

    std::unique_ptr<tensorflow::WritableFile> output_file;
    QCHECK_OK(tensorflow::Env::Default()->NewWritableFile(output_tfrecord_path,
                                                          &output_file));
    tensorflow::io::RecordWriter output_writer(output_file.get());

    std::uint64_t offset = 0;
    tensorflow::tstring data;
    absl::Status read_status;
    while ((read_status = reader.ReadRecord(&offset, &data)).ok()) {
      Variant variant;
      QCHECK(variant.ParseFromArray(data.data(), data.length()));

      VariantPhaseInformation variant_phase_info = GetVariantPhaseInformation(
          variant, stitching_status_by_phase_set, previous_variant_phase_info);
      MaybeSwapPhase(&variant, variant_phase_info);
      previous_variant_phase_info = variant_phase_info;
      if (variant.calls(0).is_phased()) {
        previous_variant_phase_info.was_phased_successfully = true;
      }
      QCHECK_OK(output_writer.WriteRecord(variant.SerializeAsString()))
          << "Failed to write serialized proto to output_writer";
      num_variants++;
    }
    QCHECK(absl::IsOutOfRange(read_status))
        << "Failed reading TFRecord " << tfrecord_path << ": " << read_status;
    QCHECK_OK(output_writer.Flush()) << "Failed to flush the output writer.";
    QCHECK_OK(output_file->Close());
  }
}

}  // namespace deepvariant
}  // namespace genomics
}  // namespace learning
