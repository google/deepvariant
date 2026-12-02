/*
 * Copyright 2023 Google LLC.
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

#include "deepvariant/alt_aligned_pileup_lib.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "deepvariant/protos/deepvariant.pb.h"
#include "deepvariant/protos/realigner.pb.h"
#include "deepvariant/realigner/fast_pass_aligner.h"
#include "absl/log/check.h"
#include "absl/strings/str_cat.h"
#include "absl/strings/string_view.h"
#include "absl/types/span.h"
#include "third_party/nucleus/io/range_struct.h"
#include "third_party/nucleus/io/read_struct.h"
#include "third_party/nucleus/io/reference.h"
#include "third_party/nucleus/io/variant_struct.h"
#include "third_party/nucleus/protos/variants.pb.h"

namespace learning {
namespace genomics {
namespace deepvariant {
namespace {

// Margin added to the reference sequence for the aligner module.
constexpr int64_t kRefAlignMargin = 0;

using ::nucleus::CigarOp;
using ::nucleus::ReadStruct;
using Read = ::nucleus::ReadStruct;
using ::nucleus::genomics::v1::Variant;

bool IsOperationRefAdvancing(const nucleus::CigarOp& unit) {
  switch (unit.operation) {
    case nucleus::CigarOpType::ALIGNMENT_MATCH:
    case nucleus::CigarOpType::SEQUENCE_MATCH:
    case nucleus::CigarOpType::DELETE:
    case nucleus::CigarOpType::SKIP:
    case nucleus::CigarOpType::SEQUENCE_MISMATCH:
      return true;
    default:
      return false;
  }
}
bool IsOperationReadAdvancing(const nucleus::CigarOp& unit) {
  switch (unit.operation) {
    case nucleus::CigarOpType::ALIGNMENT_MATCH:
    case nucleus::CigarOpType::SEQUENCE_MATCH:
    case nucleus::CigarOpType::INSERT:
    case nucleus::CigarOpType::CLIP_SOFT:
    case nucleus::CigarOpType::SEQUENCE_MISMATCH:
      return true;
    default:
      return false;
  }
}

// Splits `cigar` at `CigarOpType::SKIP` (intronic `N`) operations into
// contiguous non-SKIP exonic segments and retains only the segment that covers
// (or is closest in reference coordinates to) `target_ref_pos`.
//
// Parameters:
//   target_ref_pos: Reference coordinate (the center of the pileup region)
//     used to select which exonic segment of a spliced read to keep.
//   cigar: Input/output CIGAR vector produced by `TrimCigar`. If it contains
//     no `CigarOpType::SKIP` operations, this function is a no-op. Otherwise,
//     it is replaced with the CIGAR operations of the selected exonic segment.
//   ref_start: Input/output 0-based reference start position of the trimmed
//     read. Updated to the reference start of the selected exonic segment.
//   read_start: Input/output 0-based offset into the original read sequence.
//     Incremented by the number of read bases preceding the selected segment.
//   read_length: Input/output number of read bases in the trimmed read.
//     Updated to the read base length of the selected exonic segment.
void ClipCigarAtSkip(int64_t target_ref_pos,
                     std::vector<nucleus::CigarOp>* cigar, int64_t& ref_start,
                     int64_t& read_start, int64_t& read_length) {
  bool has_skip = false;
  for (const auto& op : *cigar) {
    if (op.operation == nucleus::CigarOpType::SKIP) {
      has_skip = true;
      break;
    }
  }
  if (!has_skip) {
    return;
  }

  size_t best_begin = 0, best_end = 0;
  int64_t best_ref_start = ref_start, best_ref_len = 0;
  int64_t best_read_offset = 0, best_read_len = 0;
  int64_t best_dist = 0;

  size_t seg_begin = 0;
  int64_t seg_ref_start = ref_start, seg_ref_len = 0;
  int64_t seg_read_offset = 0, seg_read_len = 0;
  int64_t cur_ref = ref_start, cur_read_offset = 0;

  for (size_t i = 0; i <= cigar->size(); ++i) {
    if (i == cigar->size() ||
        (*cigar)[i].operation == nucleus::CigarOpType::SKIP) {
      if (seg_read_len > 0 && seg_ref_len > 0) {
        const int64_t seg_ref_end = seg_ref_start + seg_ref_len;
        int64_t dist = 0;
        if (target_ref_pos < seg_ref_start) {
          dist = seg_ref_start - target_ref_pos;
        } else if (target_ref_pos >= seg_ref_end) {
          dist = target_ref_pos - seg_ref_end + 1;
        }
        if (best_read_len == 0 || dist < best_dist ||
            (dist == best_dist && seg_ref_len > best_ref_len)) {
          best_begin = seg_begin;
          best_end = i;
          best_ref_start = seg_ref_start;
          best_ref_len = seg_ref_len;
          best_read_offset = seg_read_offset;
          best_read_len = seg_read_len;
          best_dist = dist;
        }
      }
      if (i < cigar->size()) {
        cur_ref += (*cigar)[i].operation_length;
        seg_begin = i + 1;
        seg_ref_start = cur_ref;
        seg_ref_len = 0;
        seg_read_offset = cur_read_offset;
        seg_read_len = 0;
      }
      continue;
    }
    const auto& op = (*cigar)[i];
    if (IsOperationRefAdvancing(op)) {
      seg_ref_len += op.operation_length;
      cur_ref += op.operation_length;
    }
    if (IsOperationReadAdvancing(op)) {
      seg_read_len += op.operation_length;
      cur_read_offset += op.operation_length;
    }
  }

  cigar->erase(cigar->begin() + best_end, cigar->end());
  cigar->erase(cigar->begin(), cigar->begin() + best_begin);
  ref_start = best_ref_start;
  read_start += best_read_offset;
  read_length = best_read_len;
}
}  // namespace

void TrimCigar(absl::Span<const nucleus::CigarOp> cigar, int64_t ref_start,
               int64_t ref_length, std::vector<nucleus::CigarOp>* new_cigar,
               int64_t& read_start, int64_t& new_read_length) {
  // First consume the ref until the trim is covered.
  int64_t trim_remaining = ref_start;
  // Then consume the ref until the ref_length is covered.
  int64_t ref_to_cover_remaining = ref_length;
  read_start = 0;
  new_read_length = 0;
  for (const auto& cigar_unit : cigar) {
    int64_t c_operation_length = cigar_unit.operation_length;
    // Each operation moves forward in the ref, the read, or both.
    bool advances_ref = IsOperationRefAdvancing(cigar_unit);
    bool advances_read = IsOperationReadAdvancing(cigar_unit);
    int64_t ref_step = advances_ref ? c_operation_length : 0L;
    // First, use up each operation until the trimmed area is covered.
    if (trim_remaining > 0) {
      if (ref_step <= trim_remaining) {
        // Fully apply to the trim.
        trim_remaining -= ref_step;
        read_start += (advances_read ? c_operation_length : 0L);
        continue;
      } else {
        // Partially apply to finish the trim.
        ref_step -= trim_remaining;
        read_start += (advances_read ? trim_remaining : 0L);
        // If trim finishes here, the rest of the ref_step can apply to the
        // next stage and count towards covering the given ref window.
        c_operation_length = ref_step;
        trim_remaining = 0;
      }
    }
    // Once the trim is done, start applying cigar entries to covering the ref
    // window.
    if (trim_remaining == 0) {
      if (ref_step <= ref_to_cover_remaining) {
        // Fully apply to the window.
        new_cigar->push_back({cigar_unit.operation, c_operation_length});
        ref_to_cover_remaining -= ref_step;
        new_read_length += (advances_read ? c_operation_length : 0L);
      } else {
        // Partially apply to finish the window.
        c_operation_length = ref_to_cover_remaining;
        new_cigar->push_back({cigar_unit.operation, c_operation_length});
        new_read_length += (advances_read ? c_operation_length : 0L);
        ref_to_cover_remaining = 0;
        break;
      }
    }
  }
}

nucleus::ReadStruct TrimRead(const nucleus::ReadStruct& read,
                             const nucleus::RangeStruct& region) {
  int64_t read_start = read.alignment.position.position;
  // Ref position where trimmed read should start.
  int64_t trim_left = std::max<int64_t>(region.start - read_start, 0);
  // Ref length of the trimmed read.
  int64_t ref_length = region.end - std::max(region.start, read_start);
  CHECK_GT(ref_length, 0);

  // Calculated read relative position after trimming.
  int64_t read_trim = 0;
  // Calculated read length after trimming.
  int64_t new_read_length = 0;
  // Manually copy the read proto to avoid copying some large fields that we
  // don't  need.
  Read new_read;
  auto* new_cigar = &new_read.alignment.cigar;
  TrimCigar(read.alignment.cigar, trim_left, ref_length, new_cigar, read_trim,
            new_read_length);
  int64_t trimmed_ref_start = std::max(region.start, read_start);
  const int64_t target_ref_pos = (region.start + region.end) / 2;
  ClipCigarAtSkip(target_ref_pos, new_cigar, trimmed_ref_start, read_trim,
                  new_read_length);

  // Trim 5mC values.
  for (const auto& [modifier_spec, base_mods] : read.base_modifications) {
    CHECK_GE(base_mods.size(), read_trim + new_read_length);
    new_read.base_modifications[modifier_spec] =
        std::string(base_mods.begin() + read_trim,
                    base_mods.begin() + read_trim + new_read_length);
  }

  new_read.fragment_name = read.fragment_name;
  new_read.id = read.id;
  new_read.read_group_id = read.read_group_id;
  new_read.read_group_set_id = read.read_group_set_id;
  new_read.read_number = read.read_number;
  new_read.fragment_length = read.fragment_length;
  new_read.number_reads = read.number_reads;
  for (const auto& [each_info_key, value] : read.info) {
    new_read.info[each_info_key] = value;
  }
  new_read.alignment.position = read.alignment.position;
  new_read.alignment.mapping_quality = read.alignment.mapping_quality;
  // Following fields are not needed but we copy them for consistency:
  new_read.has_next_mate_position = read.has_next_mate_position;
  if (read.has_next_mate_position) {
    new_read.next_mate_position = read.next_mate_position;
  }
  new_read.proper_placement = read.proper_placement;
  new_read.duplicate_fragment = read.duplicate_fragment;
  new_read.failed_vendor_quality_checks = read.failed_vendor_quality_checks;
  new_read.secondary_alignment = read.secondary_alignment;
  new_read.supplementary_alignment = read.supplementary_alignment;

  // Trim per-base info tags (tp, t0) to match the trimmed sequence.
  // These tags have one entry per original read base and were copied in full
  // by the info-map loop above.  Slice them to
  // [read_trim, read_trim + new_read_length) so that downstream channel code
  // can consume them directly without offset arithmetic.
  for (const std::string& tag : {"tp", "t0"}) {
    if (new_read.info.count(tag) == 0) continue;
    auto& values = new_read.info[tag];
    if (values.size() == 1 && values[0].type == nucleus::InfoValue::kString) {
      // String-encoded per-base array: trim the string.
      const std::string& full_str = values[0].string_value;
      const int64_t orig_tp_size = static_cast<int64_t>(full_str.size());
      if (read_trim + new_read_length <= orig_tp_size) {
        values[0].string_value = full_str.substr(read_trim, new_read_length);
      }
    } else if (values.size() > 1 &&
               read_trim + new_read_length <= values.size()) {
      // Array of individual values: keep only the trimmed range.
      std::vector<nucleus::InfoValue> trimmed;
      for (int64_t i = read_trim; i < read_trim + new_read_length; ++i) {
        trimmed.push_back(values[static_cast<int>(i)]);
      }
      values.swap(trimmed);
    }
  }

  // Set new read's alignment position.
  new_read.alignment.position.position = trimmed_ref_start;
  // Set aligned_sequence. Aligned string is trimmed starting from read_trim
  // and ending at read_trim + new_read_length.
  CHECK(read_trim >= 0 &&
        read_trim + new_read_length <= read.aligned_sequence.size());
  new_read.aligned_sequence =
      read.aligned_sequence.substr(read_trim, new_read_length);
  // Set aligned_quality, a repeated integer:
  CHECK(read_trim >= 0 &&
        read_trim + new_read_length <= read.aligned_quality.size());
  new_read.aligned_quality =
      read.aligned_quality.substr(read_trim, new_read_length);
  CHECK(new_read.aligned_quality.size() == new_read_length);
  return new_read;
}

nucleus::RangeStruct CalculateAlignmentRegion(
    const nucleus::VariantStruct& variant, int half_width,
    const nucleus::GenomeReference& ref_reader) {
  // Alignment region has the same width as pileup image.
  nucleus::RangeStruct alignment_region;
  int64_t ref_start = variant.start;
  int64_t n_ref_bases = variant.reference_bases.size();
  int64_t ref_end = ref_start + n_ref_bases;
  alignment_region.reference_name = variant.reference_name;
  alignment_region.start = std::max<int64_t>(variant.start - half_width, 0);
  alignment_region.end = std::min(
      ref_reader.Contig(variant.reference_name).ValueOrDie()->n_bases(),
      ref_end + half_width);
  return alignment_region;
}

nucleus::RangeStruct CalculateAlignmentRegion(
    const Variant& variant, int half_width,
    const nucleus::GenomeReference& ref_reader) {
  return CalculateAlignmentRegion(nucleus::VariantStruct::FromProto(variant),
                                  half_width, ref_reader);
}

int CalculateCigarLength(absl::Span<const nucleus::CigarOp> cigar) {
  int cigar_length = 0;
  for (const auto& cigar_unit : cigar) {
    if (IsOperationRefAdvancing(cigar_unit) &&
        cigar_unit.operation != nucleus::CigarOpType::SKIP) {
      cigar_length += cigar_unit.operation_length;
    }
  }
  return cigar_length;
}

// Helper function to trim a vector of reads. For the general use case we don't
// want to keep reads that are less than 15 bases long after trimming.
// original_alignment_positions is an output vector where read alignment
// starting positions before trimming are stored.
std::vector<Read> TrimReads(const std::vector<const Read*>& reads,
                            const nucleus::RangeStruct& region,
                            std::vector<int64_t>& original_alignment_positions,
                            int min_overlap) {
  std::vector<Read> ret;
  ret.reserve(reads.size());
  for (const Read* read : reads) {
    Read trimmed_read;
    trimmed_read = TrimRead(*read, region);
    if (CalculateCigarLength(trimmed_read.alignment.cigar) >= min_overlap &&
        !trimmed_read.aligned_sequence.empty()) {
      original_alignment_positions.push_back(read->alignment.position.position);
      ret.push_back(std::move(trimmed_read));
    }
  }
  return ret;
}

std::vector<Read> RealignReadsToHaplotype(
    absl::string_view haplotype, absl::Span<const Read> reads,
    absl::string_view contig, int64_t ref_start, int64_t ref_end,
    const nucleus::GenomeReference& ref_reader,
    const MakeExamplesOptions& options) {
  FastPassAligner realigner;
  AlignerOptions aln_config = options.realigner_options().aln_config();
  if (!reads.empty() && reads[0].aligned_sequence.size() > 15) {
    aln_config.set_read_size(reads[0].aligned_sequence.size());
  } else {
    aln_config.set_read_size(200);
  }
  aln_config.set_force_alignment(true);
  realigner.set_options(aln_config);
  // Both reference and haplotype are padded with typically 20 bases from the
  // reference.
  int64_t ref_start_ext = std::max<int64_t>(0, ref_start - kRefAlignMargin);
  int64_t ref_end_ext =
      std::min(ref_reader.Contig(std::string(contig)).ValueOrDie()->n_bases(),
               ref_end + kRefAlignMargin);

  std::string ref_prefix =
      ref_start_ext < ref_start
          ? ref_reader
                .GetBases(nucleus::RangeStruct{std::string(contig),
                                               ref_start_ext, ref_start})
                .ValueOrDie()
          : "";
  std::string ref_suffix =
      ref_end < ref_end_ext
          ? ref_reader
                .GetBases(nucleus::RangeStruct{std::string(contig), ref_end,
                                               ref_end_ext})
                .ValueOrDie()
          : "";
  realigner.set_reference(absl::StrCat(ref_prefix, haplotype, ref_suffix));
  realigner.set_ref_start(contig, ref_start_ext);
  realigner.set_ref_prefix_len(ref_start - ref_start_ext);
  realigner.set_ref_suffix_len(ref_end_ext - ref_end);
  realigner.set_haplotypes({absl::StrCat(ref_prefix, haplotype, ref_suffix)});
  return *realigner.AlignReads(reads);
}

}  // namespace deepvariant
}  // namespace genomics
}  // namespace learning
