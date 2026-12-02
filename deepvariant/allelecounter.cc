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

// Implementation of allelecounter.h.
#include "deepvariant/allelecounter.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "deepvariant/channels/base_methylation_channel.h"
#include "deepvariant/protos/deepvariant.pb.h"
#include "deepvariant/utils.h"
#include "absl/log/check.h"
#include "absl/log/log.h"
#include "absl/strings/str_cat.h"
#include "absl/strings/string_view.h"
#include "absl/types/span.h"
#include "third_party/nucleus/io/read_struct.h"
#include "third_party/nucleus/io/reference.h"
#include "third_party/nucleus/io/sam_reader.h"
#include "third_party/nucleus/protos/position.pb.h"
#include "third_party/nucleus/util/utils.h"

namespace learning {
namespace genomics {
namespace deepvariant {

// Separator string that will appear between the fragment name and read number
// the string key constructed from a Read with ReadKey().
static constexpr char kFragmentNameReadNumberSeparator[] = "/";

using absl::string_view;

using absl::StrCat;
using nucleus::CigarOp;
using nucleus::CigarOpType;
using nucleus::GenomeReference;
using Read = nucleus::ReadStruct;

namespace {

// Returns true when raw `methylation_level` (0..255) exceeds the calling
// probability threshold.
inline bool IsMethylatedLevel(int32_t methylation_level,
                              double methylation_calling_threshold) {
  const float methyl_prob = static_cast<float>(methylation_level) / 255.0f;
  return methyl_prob >= 0.0f && methyl_prob > methylation_calling_threshold;
}

}  // namespace

// TODO Consolidate SumAlleleCounts functions into one since the
// functionality is identical.
std::vector<Allele> SumAlleleCounts(const AlleleCount& allele_count,
                                    bool include_low_quality) {
  std::map<std::pair<string_view, AlleleType>, int> allele_sums;
  for (const auto& [read_id, allele] : allele_count.read_alleles()) {
    if (include_low_quality || !allele.is_low_quality()) {
      ++allele_sums[{allele.bases(), allele.type()}];
    }
  }

  std::vector<Allele> to_return;
  to_return.reserve(allele_sums.size());
  for (const auto& [allele_bases_allele_type, allele_count] : allele_sums) {
    to_return.push_back(MakeAllele(allele_bases_allele_type.first,
                                   allele_bases_allele_type.second,
                                   allele_count));
  }

  // TODO SumAlleleCounts is only used in one place in variant_calling.cc
  // where ref alleles are filtered out. The code below is redundant.
  // Verify that there are no other usages of ref alleles and remove this code.
  //
  // Creates a synthetic reference Allele if we saw any reference containing
  // alleles, whose count is tracked (for performance reasons) as an integer
  // in the AlleleCount.ref_supporting_read_count field of the proto. This
  // synthetic allele allows us to provide the same API from this function: a
  // vector of the Alleles observed in allele_count without having to track the
  // read names for reference containing reads, which is very memory-intensive.
  if (allele_count.ref_supporting_read_count() > 0 &&
      !allele_count.track_ref_reads()) {
    to_return.push_back(MakeAllele(allele_count.ref_base(),
                                   AlleleType::REFERENCE,
                                   allele_count.ref_supporting_read_count()));
  }

  return to_return;
}

std::vector<Allele> SumAlleleCounts(absl::Span<const AlleleCount> allele_counts,
                                    bool include_low_quality) {
  std::map<std::pair<string_view, AlleleType>, int> allele_sums;
  for (const AlleleCount& allele_count : allele_counts) {
    for (const auto& entry : allele_count.read_alleles()) {
      if (include_low_quality || !entry.second.is_low_quality()) {
        ++allele_sums[{entry.second.bases(), entry.second.type()}];
      }
    }
  }

  std::vector<Allele> to_return;
  to_return.reserve(allele_sums.size());
  for (const auto& entry : allele_sums) {
    to_return.push_back(
        MakeAllele(entry.first.first, entry.first.second, entry.second));
  }

  // TODO SumAlleleCounts is only used in one place in variant_calling.cc
  // where ref alleles are filtered out. The code below is redundant.
  // Verify that there are no other usages of ref alleles and remove this code.
  //
  // Creates a synthetic reference Allele if we saw any reference containing
  // alleles, whose count is tracked (for performance reasons) as an integer
  // in the AlleleCount.ref_supporting_read_count field of the proto. This
  // synthetic allele allows us to provide the same API from this function: a
  // vector of the Alleles observed in allele_count without having to track the
  // read names for reference containing reads, which is very memory-intensive.
  int ref_support_for_all_samples = 0;
  for (const AlleleCount& allele_count : allele_counts) {
    ref_support_for_all_samples += allele_count.ref_supporting_read_count();
  }
  if (ref_support_for_all_samples > 0 && !allele_counts.empty() &&
      !allele_counts[0].track_ref_reads()) {
    to_return.push_back(MakeAllele(allele_counts[0].ref_base(),
                                   AlleleType::REFERENCE,
                                   ref_support_for_all_samples));
  }

  return to_return;
}

// TODO Consolidate TotalAlleleCounts functions into one since the
// functionality is identical.
// Allele counter tracks reads supporting alt alleles. Simple counter is used
// for ref supporting reads. If track_ref_reads flag is set then ref supporting
// reads are tracked as well but only for positions marked as potential
// candidates.
int TotalAlleleCounts(const AlleleCount& allele_count,
                      bool include_low_quality) {
  int total_allele_counts = std::count_if(
      allele_count.read_alleles().begin(), allele_count.read_alleles().end(),
      [include_low_quality](const auto& e) {
        return (!e.second.is_low_quality() || include_low_quality) &&
               e.second.type() != AlleleType::REFERENCE;
      });
  total_allele_counts += allele_count.ref_supporting_read_count();
  return total_allele_counts;
}

// Allele counter tracks reads supporting alt alleles. Simple counter is used
// for ref supporting reads. If track_ref_reads flag is set then ref supporting
// reads are tracked as well but only for positions marked as potential
// candidates.
int TotalAlleleCounts(absl::Span<const AlleleCount> allele_counts,
                      bool include_low_quality) {
  int total_allele_count = 0;
  for (const AlleleCount& allele_count : allele_counts) {
    total_allele_count += TotalAlleleCounts(allele_count, include_low_quality);
  }
  return total_allele_count;
}

// Returns false if any of the bases from offset to offset+len are canonical
// bases.
// If `keep_legacy_behavior` is set to true, this function will also return
// false when any of the bases in read from offset to offset + len is below
// the quality threshold.
//
// There is a separate bool output `is_low_quality`, which will be set to
// true if all the bases in read from offset to offset+len is lower than
// the quality threshold to be used for generating alleles for our counts.
bool CanBasesBeUsed(const nucleus::ReadStruct& read, int offset, int len,
                    const AlleleCounterOptions& options, bool& is_low_quality) {
  CHECK_LE(offset + len, read.aligned_quality.size());

  const int min_base_quality = options.read_requirements().min_base_quality();
  int indel_base_quality = 0;
  for (int i = 0; i < len; i++) {
    indel_base_quality += read.aligned_quality[offset + i];
    if (read.aligned_quality[offset + i] < min_base_quality &&
        options.keep_legacy_behavior()) {
      return false;
    }
    if (!nucleus::IsCanonicalBase(read.aligned_sequence[offset + i])) {
      return false;
    }
  }
  is_low_quality = false;
  if (!options.keep_legacy_behavior()) {
    if (indel_base_quality < min_base_quality * len) {
      is_low_quality = true;
    }
  }
  return true;
}

// Returns the average base quality of the bases from offset to offset+len.
int GetAvgBaseQuality(const nucleus::ReadStruct& read,
                      nucleus::CigarOp cigar_op, int offset, int len) {
  int indel_base_quality = 0;
  if (cigar_op.operation == CigarOpType::DELETE) {
    return read.aligned_quality[std::max(0, offset - 1)];
  }
  for (int i = 0; i < len; i++) {
    indel_base_quality += read.aligned_quality[offset + i];
  }
  return indel_base_quality / std::max(1, len);
}

bool allele_pos_cmp(const AlleleCount& allele_count, int64_t pos) {
  return allele_count.position().position() < pos;
}

// Return the allele index by base position in allele_counts vector.
int AlleleIndex(absl::Span<const AlleleCount> allele_counts, int64_t pos) {
  auto idx = std::lower_bound(allele_counts.begin(), allele_counts.end(), pos,
                              allele_pos_cmp);
  if (idx == allele_counts.end() || idx->position().position() != pos) {
    return -1;
  }
  return std::distance(allele_counts.begin(), idx);
}

// Check for presence of base modifications and if it satisfies minimum
// threshold for methylation calling.
bool IsMethylated(const Read& read, int offset, bool enable_methylation_calling,
                  double methylation_calling_threshold) {
  // Check for presence of base modifications. Handle the case where it's
  // missing.
  if (read.base_modifications.empty() || !enable_methylation_calling) {
    return false;
  }

  return IsMethylatedLevel(GetMethylationLevel(read, offset),
                           methylation_calling_threshold);
}

// Returns the methylation level [0, 255] at the given offset for 5mC.
int32_t GetMethylationLevel(const Read& read, int offset) {
  if (read.base_modifications.empty()) {
    return 0;
  }

  // TODO: Handle the case where there are multiple base
  // modifications. Currently, we're only parsing 5mC modifications.
  auto it = read.base_modifications.find(nucleus::k5mC);
  if (it == read.base_modifications.end()) {
    return 0;  // 5mC not found
  }

  // Check if the offset is valid within the base modifications data.
  const auto& modifications = it->second;
  if (offset < 0 || offset >= modifications.size()) {
    return 0;
  }

  return static_cast<int32_t>(
      static_cast<unsigned char>(modifications[offset]));
}

void AlleleCounter::Init(absl::Span<const int> candidate_positions) {
  // Initialize our counts vector of AlleleCounts with proper position and
  // reference base information. Initially the alleles repeated field is empty.
  const int64_t len = IntervalLength();
  CHECK_GE(len, 0);
  counts_.reserve(len);
  is_candidate_position_.assign(len, 0);
  for (int candidate_position : candidate_positions) {
    const int64_t rel_pos = candidate_position - interval_.start;
    if (rel_pos >= 0 && rel_pos < len) {
      is_candidate_position_[rel_pos] = 1;
    }
  }
  // If interval_ starts before reads_interval_ start then we don't need to
  // offset reference bases.
  const int64_t full_interval_offset =
      std::max<int64_t>(interval_.start - reads_interval_.start, 0);
  CHECK_LE(static_cast<size_t>(len + full_interval_offset), ref_bases_.size());
  const bool track_ref_reads = options_.track_ref_reads();
  for (int64_t i = 0; i < len; ++i) {
    AlleleCount& allele_count = counts_.emplace_back();
    const int64_t pos = interval_.start + i;
    nucleus::genomics::v1::Position* position = allele_count.mutable_position();
    position->set_reference_name(interval_.reference_name);
    position->set_position(pos);
    allele_count.set_ref_base(ref_bases_.data() + i + full_interval_offset, 1);
    allele_count.set_track_ref_reads(track_ref_reads);
  }
}

// AlleleCounter objects are passed to Python by pointers. We need to return
// a raw pointer here in order to test a Python specific API.
AlleleCounter* AlleleCounter::InitFromAlleleCounts(
    absl::Span<const AlleleCount> allele_counts) {
  auto allele_counter = new AlleleCounter();
  allele_counter->counts_.assign(allele_counts.begin(), allele_counts.end());
  return allele_counter;
}

// This constructor is only used for unit testing, therefore it is defined as
// private.
AlleleCounter::AlleleCounter() : ref_(nullptr) {}

AlleleCounter::AlleleCounter(const GenomeReference* const ref,
                             const nucleus::RangeStruct& range,
                             const nucleus::RangeStruct& full_range,
                             const std::vector<int>& candidate_positions,
                             const AlleleCounterOptions& options)
    : ref_(ref),
      interval_(range),
      reads_interval_({range.reference_name,
                       std::min(range.start, full_range.start),
                       std::max(range.end, full_range.end)}),
      options_(options),
      ref_bases_(ref_->GetBases(reads_interval_).ValueOrDie()) {
  Init(candidate_positions);
}

AlleleCounter::AlleleCounter(const GenomeReference* const ref,
                             const nucleus::RangeStruct& range,
                             const std::vector<int>& candidate_positions,
                             const AlleleCounterOptions& options)
    : AlleleCounter(ref, range, range, candidate_positions, options) {}

string AlleleCounter::RefBases(const int64_t rel_start, const int64_t len) {
  CHECK_GT(len, 0) << "Length must be >= 1";

  // If our region isn't valid (e.g., it is off the end of the chromosome),
  // return an empty string, otherwise get the actual bases from reference.
  const int64_t abs_start = reads_interval_.start + rel_start;
  const nucleus::RangeStruct region = {reads_interval_.reference_name,
                                       abs_start, abs_start + len};
  if (!ref_->IsValidInterval(region)) {
    return "";
  } else {
    return ref_->GetBases(region).ValueOrDie();
  }
}

string AlleleCounter::GetPrevBase(const Read& read, const int read_offset,
                                  const int interval_offset) {
  CHECK_GE(read_offset, 0) << "read_offset should be 0 or greater";
  if (read_offset == 0) {
    // The read_offset case is here to handle the case where the insertion/
    // deletion/soft_clip is the first cigar element of the read, and there's no
    // previous base in the read, and so we take our previous base from the
    // reference genome instead.
    return RefBases(interval_offset - 1, 1);
  } else {
    // In all other cases we actually take our previous base from the read
    // itself.
    return read.aligned_sequence.substr(read_offset - 1, 1);
  }
}

ReadAllele AlleleCounter::MakeIndelReadAllele(const Read& read,
                                              const int interval_offset,
                                              const int ref_offset,
                                              const int read_offset,
                                              const nucleus::CigarOp& cigar) {
  const int op_len = cigar.operation_length;
  const string prev_base = GetPrevBase(read, read_offset, ref_offset);
  bool is_low_quality_read_allele = false;

  if (prev_base.empty() || !nucleus::AreCanonicalBases(prev_base) ||
      (cigar.operation != CigarOpType::DELETE &&
       !CanBasesBeUsed(read, read_offset, op_len, options_,
                       is_low_quality_read_allele))) {
    // There is no prev_base (we are at the start of the contig), or the bases
    // are unusable, so don't actually add the indel allele.
    return ReadAllele();
  }

  AlleleType type;
  string bases;
  switch (cigar.operation) {
    case CigarOpType::DELETE:
      type = AlleleType::DELETION;
      bases = RefBases(ref_offset, op_len);
      if (bases.empty()) {
        // We couldn't get the ref bases for the deletion (which can happen if
        // the deletion spans off the end of the contig), so abort now without
        // considering this read any longer. It's rare but such things happen in
        // genomes but they do occur in practice, such as when: (1) the reads
        // spans off the chromosome, but because there's more sequence there
        // (the chromosome isn't complete), which means the read can have
        // whatever CIGAR it likes, which may include a deletion; (2) the
        // chromosome is actually circular, and the aligner is clever enough to
        // know that, and the read's cigar reflect true differences of the read
        // to the alignment at the start of the contig.  Nasty, I know.
        LOG(INFO) << "Deletion spans off the chromosome for read: " << read.id
                  << " at cigar (type=" << static_cast<int>(cigar.operation)
                  << " len=" << cigar.operation_length << ") with interval "
                  << nucleus::MakeIntervalStr(Interval())
                  << " with interval_offset " << interval_offset
                  << " and read_offset " << read_offset;
        return ReadAllele();
      }

      if (!nucleus::AreCanonicalBases(bases)) {
        // The reference genome has non-canonical bases that are being deleted.
        // We don't add deletions with non-canonical bases so we return an empty
        // ReadAllele().
        return ReadAllele();
      }

      break;
    case CigarOpType::INSERT:
      type = AlleleType::INSERTION;
      bases = read.aligned_sequence.substr(read_offset, op_len);
      break;
    case CigarOpType::CLIP_SOFT:
      type = AlleleType::SOFT_CLIP;
      bases = read.aligned_sequence.substr(read_offset, op_len);
      break;
    default:
      LOG(FATAL) << "Unexpected cigar operation: "
                 << static_cast<int>(cigar.operation);
  }
  int avg_base_quality = GetAvgBaseQuality(read, cigar, read_offset, op_len);
  return ReadAllele(interval_offset - 1, StrCat(prev_base, bases), type,
                    is_low_quality_read_allele, read.alignment.mapping_quality,
                    avg_base_quality, read.alignment.position.reverse_strand);
}

void AlleleCounter::AddReadAlleles(const Read& read, absl::string_view sample,
                                   absl::Span<const ReadAllele> to_add) {
  std::string key;
  bool key_initialized = false;
  std::string sample_str;
  const bool track_methylation = options_.enable_methylation_aware_phasing() ||
                                 options_.enable_methylation_calling();
  const bool track_ref_reads = options_.track_ref_reads();
  const bool has_candidate_bitmap = !is_candidate_position_.empty();
  for (size_t i = 0; i < to_add.size(); ++i) {
    const ReadAllele& to_add_i = to_add[i];

    // The read can span beyond and after the interval, so don't add counts
    // outside our interval boundaries.
    if (to_add_i.skip() || !IsValidIntervalOffset(to_add_i.position())) {
      continue;
    }

    // If sequential alleles have the same position, skip the first one. This
    // occurs, for example, when we observe a base at position p on the genome
    // which is enqueued as the ith element of our to_add vector. But the next
    // allele is an indel allele which, because of VCF convention, occurs at
    // position p, is enqueued at i+1 and supersedes the previous base
    // substitution. Resolving these conflicts here allows us to keep the
    // Read => ReadAllele algorithm logic simple.
    if (i + 1 < to_add.size() &&
        to_add_i.position() == to_add[i + 1].position()) {
      continue;
    }

    AlleleCount& allele_count = counts_[to_add_i.position()];

    if (to_add_i.type() == AlleleType::REFERENCE) {
      if (!to_add_i.is_low_quality()) {
        const int prev_count = allele_count.ref_supporting_read_count();
        allele_count.set_ref_supporting_read_count(prev_count + 1);
      }
    }

    // Always create non reference alleles.
    // Reference alleles are created only when the track_ref_reads flag is set
    // and we know that this position contains a potential candidate for phasing
    // or if the allele is methylated.
    if (to_add_i.type() != AlleleType::REFERENCE || track_methylation ||
        (track_ref_reads && has_candidate_bitmap &&
         is_candidate_position_[to_add_i.position()])) {
      if (!key_initialized) {
        key = ReadKey(read);
        sample_str = std::string(sample);
        key_initialized = true;
      }
      auto* read_alleles = allele_count.mutable_read_alleles();
      auto* sample_alleles = allele_count.mutable_sample_alleles();
      const Allele allele =
          MakeAllele(to_add_i.bases(), to_add_i.type(), 1,
                     to_add_i.is_low_quality(), to_add_i.mapping_quality(),
                     to_add_i.avg_base_quality(), to_add_i.is_reverse_strand(),
                     to_add_i.is_methylated(), to_add_i.methylation_level());

      // Naively, there should never be multiple counts for the same read key.
      // We detect such a situation here but only write out a warning. It would
      // be better to have a stronger response (FATAL), but unfortunately we see
      // data in the wild that we need to process that has duplicates.
      if (read_alleles->count(key)) {
        // Not thread safe.
        static int counter = 0;
        if (counter++ < 1) {
          LOG(INFO) << "Found duplicate read: " << key << " at "
                    << allele_count.position().ShortDebugString();
        }
      }

      (*read_alleles)[key] = allele;
      // Update sample to allele map. This may allows us to determine set of
      // samples that support each allele.
      Allele* new_allele = (*sample_alleles)[sample_str].add_alleles();
      *new_allele = allele;
    }
  }
}

// Convenience function to check if operations is match. Note, that we treat
// SEQUENCE_MISMATCH as ALIGNMENT_MATCH.
bool IsOperationMatch(const nucleus::CigarOp& op) {
  return (op.operation == CigarOpType::ALIGNMENT_MATCH ||
          op.operation == CigarOpType::SEQUENCE_MATCH ||
          op.operation == CigarOpType::SEQUENCE_MISMATCH);
}

namespace {

// Returns true if the indel at `idx` in `cigar` can be shifted left in place
// after reducing the preceding operation length to `prev_op_len`: both
// neighbors (`idx - 1` and `idx + 1`) are match ops that stay non-empty, and
// the ops beyond them (`idx - 2` and `idx + 2`) are non-empty non-match ops
// (or the CIGAR ends), so nothing needs merging.
bool CanShiftIndelInPlace(absl::Span<const nucleus::CigarOp> cigar, size_t idx,
                          int prev_op_len) {
  if (idx < 1 || idx + 1 >= cigar.size()) return false;
  auto is_non_empty_non_match = [cigar](size_t i) {
    return !IsOperationMatch(cigar[i]) && cigar[i].operation_length > 0;
  };
  return IsOperationMatch(cigar[idx - 1]) && prev_op_len > 0 &&
         (idx < 2 || is_non_empty_non_match(idx - 2)) &&
         IsOperationMatch(cigar[idx + 1]) &&
         (idx + 2 == cigar.size() || is_non_empty_non_match(idx + 2));
}

}  // namespace

// Merge two operations. If operations are the same type then first operation's
// length is increased and second operation length's is set to zero. If
// operations are different types then M operation of length MIN(op1, op2) is
// added instead of op1. Op2 is converted to the type of a larger operation
// and length is set to Max(op) - Min(op).
// Function returns true if operations are merged.
bool MergeOperations(nucleus::CigarOp& op1, nucleus::CigarOp& op2) {
  // Simple merge if operations are of the same type. There are three different
  // types of "match" operation therefore it is not enough to just compare
  // operation types.
  if (op1.operation == op2.operation ||
      (IsOperationMatch(op1) && IsOperationMatch(op2))) {
    op1.operation_length = op1.operation_length + op2.operation_length;
    op2.operation_length = 0;
  } else if ((op1.operation == CigarOpType::DELETE ||
              op1.operation == CigarOpType::INSERT) &&
             (op2.operation == CigarOpType::DELETE ||
              op2.operation == CigarOpType::INSERT)) {
    // Do not merge indels of different types since it is lossy in general.
    return false;
  } else {
    return false;
  }
  return true;
}

// Advance reference and read pointers depending on the cigar operation and
// its length.
void AdvanceReadReferencePointers(int increment, const CigarOpType& operation,
                                  int& read_offset, int& ref_offset) {
  switch (operation) {
    case CigarOpType::ALIGNMENT_MATCH:
    case CigarOpType::SEQUENCE_MATCH:
    case CigarOpType::SEQUENCE_MISMATCH:
      read_offset += increment;
      ref_offset += increment;
      break;
    case CigarOpType::CLIP_SOFT:
    case CigarOpType::INSERT:
      read_offset += increment;
      // No interval offset change, since an insertion doesn't move us on ref.
      break;
    case CigarOpType::DELETE:
    case CigarOpType::PAD:
    case CigarOpType::SKIP:
      // No read offset change, since a del/pad/skip don't consume read bases.
      ref_offset += increment;
      break;
    case CigarOpType::CLIP_HARD:
      break;
    default:
      // Lots of misc. enumerated values from proto that aren't useful such as
      // enumeration values INT_MIN_SENTINEL_DO_NOT_USE_ and
      // OPERATION_UNSPECIFIED.
      break;
  }
}

// Handle the case when INDEL is at the head of a cigar.
// DEL is removed and alignment position is shifted to the right.
// INS is kept at the head of the cigar without shifting alignment position.
// Sets `cigar_changed` to true if `norm_cigar` was modified.
int HandleHeadingIndel(std::vector<nucleus::CigarOp>::iterator it,
                       std::vector<nucleus::CigarOp>& norm_cigar,
                       bool* cigar_changed = nullptr) {
  int read_alignment_shift = 0;
  // it must be a first operation or the first op following soft clip.
  CHECK(it == norm_cigar.begin() ||
        (!norm_cigar.empty() &&
         norm_cigar.begin()->operation == CigarOpType::CLIP_SOFT &&
         it == norm_cigar.begin() + 1));
  if (it->operation == CigarOpType::DELETE) {
    read_alignment_shift = it->operation_length;
    norm_cigar.erase(it);
    if (cigar_changed != nullptr) {
      *cigar_changed = true;
    }
  }
  return read_alignment_shift;
}

// Shift cigar operation according to the shift parameter. Only INDELs are
// shifted and only to the left. It is expected that operation to the left is
// REF or SOFT_CLIP or there is no operation. Operation to the left is decreased
// in length, operation to the right is increased in length. If there is no
// operation to the right REF is created.
// Sets `cigar_changed` to true if `norm_cigar` was modified.
int ShiftOperation(int shift, std::vector<nucleus::CigarOp>::iterator it,
                   std::vector<nucleus::CigarOp>& norm_cigar,
                   bool& cigar_changed) {
  // If previous operation is ref or soft clip then it is reduced in length.
  // If it is the first operation then read alignment is shifted. In this case
  // it is removed if it is del or turned into ref if it is ins.
  int read_alignment_shift = 0;
  cigar_changed = false;
  // If indel is first operation or second after a soft clip then indel is
  // treated specially.
  if (it == norm_cigar.begin() ||
      (!norm_cigar.empty() && it == norm_cigar.begin() + 1 &&
       norm_cigar.begin()->operation == CigarOpType::CLIP_SOFT)) {
    return HandleHeadingIndel(it, norm_cigar, &cigar_changed);
  }
  auto prev_op = it - 1;
  // Previous operation should not be a soft clip. Soft clip in the middle of
  // cigar is an error in alignment. It should not happen.
  CHECK(prev_op->operation != CigarOpType::CLIP_SOFT);
  if (!IsOperationMatch(*prev_op)) {
    // Do nothing if prev operation is not REF.
    return read_alignment_shift;
  }
  CHECK(shift <= prev_op->operation_length);
  cigar_changed = true;

  // Expand existing ref following it or add a new one if it is the last element
  auto post_op = it + 1;
  if (post_op != norm_cigar.end() && IsOperationMatch(*post_op)) {
    prev_op->operation_length -= shift;
    post_op->operation_length += shift;
  } else if (prev_op->operation_length == shift) {
    // The entire preceding match operation is consumed by the shift and the
    // following operation is not a match (or is end-of-CIGAR). Swap the indel
    // and the shifted match in place to avoid inserting into `norm_cigar` and
    // immediately shifting the entire tail back in `SwipeAndMerge`.
    *prev_op = *it;
    it->operation = CigarOpType::ALIGNMENT_MATCH;
    it->operation_length = shift;
  } else {
    prev_op->operation_length -= shift;
    nucleus::CigarOp post_ref;
    post_ref.operation_length = shift;
    post_ref.operation = CigarOpType::ALIGNMENT_MATCH;
    norm_cigar.insert(it + 1, post_ref);
  }
  return read_alignment_shift;
}

// Remove all zero length operations and merge operations that can be merged.
// Operations of the same type are merged by adding their lengths.
// Only ops from `start_idx` on are processed; ops before `start_idx` must
// already be merged. When `max_dirty_idx` is finite (on passes after pass 1,
// where the entire CIGAR has already been merged once), once `read_idx` passes
// `max_dirty_idx` and `write_idx == read_idx` (no compaction needed), the tail
// is guaranteed to contain no zero-length or mergeable ops so we can stop
// early in O(1) time.
// Return true if any change was made to the cigar. When `first_modified_idx` is
// non-null, sets `*first_modified_idx` to the lowest index in `norm_cigar`
// modified by removing a zero-length op or merging two adjacent ops.
bool SwipeAndMerge(std::vector<nucleus::CigarOp>& norm_cigar, size_t start_idx,
                   size_t max_dirty_idx = std::numeric_limits<size_t>::max(),
                   size_t* first_modified_idx = nullptr) {
  if (start_idx >= norm_cigar.size()) {
    return false;
  }
  bool is_modified = false;
  size_t write_idx = start_idx;
  for (size_t read_idx = start_idx; read_idx < norm_cigar.size(); ++read_idx) {
    if (norm_cigar[read_idx].operation_length == 0) {
      if (!is_modified && first_modified_idx != nullptr) {
        *first_modified_idx = write_idx;
      }
      is_modified = true;
      continue;
    }
    if (write_idx > 0 &&
        MergeOperations(norm_cigar[write_idx - 1], norm_cigar[read_idx])) {
      if (!is_modified && first_modified_idx != nullptr) {
        *first_modified_idx = write_idx - 1;
      }
      is_modified = true;
      continue;
    }
    if (write_idx != read_idx) {
      norm_cigar[write_idx] = norm_cigar[read_idx];
    } else if (read_idx > max_dirty_idx) {
      return is_modified;
    }
    ++write_idx;
  }
  norm_cigar.resize(write_idx);
  return is_modified;
}

bool AlleleCounter::CanDelBeShifted(
    const absl::string_view read_seq,
    std::vector<nucleus::CigarOp>::const_iterator cigar_elt, int read_offset,
    int interval_offset, int op_len) const {
  if (cigar_elt->operation != CigarOpType::DELETE) {
    return false;
  }
  if (read_offset <= 0) {
    return false;
  }
  if (interval_offset + op_len - 1 < 0 ||
      interval_offset + op_len - 1 >= ref_bases_.size()) {
    return false;
  }

  return read_seq[read_offset - 1] == ref_bases_[interval_offset + op_len - 1];
}

bool AlleleCounter::CanInsBeShifted(
    const absl::string_view read_seq,
    std::vector<nucleus::CigarOp>::const_iterator cigar_elt, int read_offset,
    int interval_offset, int op_len) const {
  if (cigar_elt->operation != CigarOpType::INSERT) {
    return false;
  }
  if (interval_offset <= 0 || interval_offset - 1 >= ref_bases_.size()) {
    return false;
  }
  if (read_offset - 1 < 0 || read_offset + op_len - 1 >= read_seq.size()) {
    return false;
  }

  return read_seq[read_offset + op_len - 1] == read_seq[read_offset - 1];
}

// Normalize cigar of a given read following
// https://genome.sph.umich.edu/wiki/Variant_Normalization. As a result
// alignment position may need to be adjusted, in this case read_shift parameter
// is set to a non-zero value. As a result of shifting indel operations
// sometimes merging of adjecent indels may be performed.
bool AlleleCounter::NormalizeCigar(const absl::string_view read_seq,
                                   int interval_offset,
                                   std::vector<nucleus::CigarOp>& norm_cigar,
                                   int& read_shift) const {
  bool is_modified = false;
  read_shift = 0;
  if (norm_cigar.empty()) {
    return is_modified;
  }
  // The loop is needed to rerun the process after each shit of the indel. This
  // is needed because shift of an indel may uncover new indels to the left
  // which can be shifted as well.
  // Offsets at the start of each op, used to resume a rerun near the shift.
  struct OffsetBookmark {
    int read_offset = 0;
    int rel_interval_offset = 0;
  };
  std::vector<OffsetBookmark> bookmarks(norm_cigar.size());
  size_t start_idx = 0;
  int iteration = 0;  // while loop will run up to 100,000 times to be safe
  // from possible infinite loop.
  while (iteration++ < 100000) {
    int read_offset = bookmarks[start_idx].read_offset;
    int rel_interval_offset = bookmarks[start_idx].rel_interval_offset;
    int cur_interval_offset =
        interval_offset + read_shift + rel_interval_offset;
    // Iterate cigar operations and shift indels if possible
    // If shift occurred break the loop and recalculate
    int prev_op_len = (start_idx == 0)
                          ? norm_cigar.front().operation_length
                          : norm_cigar[start_idx - 1].operation_length;
    bool cigar_changed = false;
    size_t shifted_at = 0;
    // ShiftOperation may have inserted an op since the last pass.
    if (bookmarks.size() < norm_cigar.size()) {
      bookmarks.resize(norm_cigar.size());
    }
    const int ref_bases_size = static_cast<int>(ref_bases_.size());
    for (size_t idx = start_idx; idx < norm_cigar.size(); ++idx) {
      if (cur_interval_offset > ref_bases_size) {
        break;
      }
      bookmarks[idx] = {read_offset, rel_interval_offset};

      auto cigar_elt = norm_cigar.begin() + idx;
      const int op_len = cigar_elt->operation_length;
      int shift = 0;
      if (cigar_elt->operation == CigarOpType::INSERT ||
          cigar_elt->operation == CigarOpType::DELETE) {
        // Move INS/DEL to the left until last base of INS/DEL is the same
        // as REF base at the start of the operation. Moving left can only
        // be done if cigar has a REF operation preceding the INS/DEL. By
        // moving INS>DEL to the left we consume the length of a preceding
        // REF operation.
        while (prev_op_len > 0 &&
               (CanDelBeShifted(read_seq, cigar_elt, read_offset,
                                cur_interval_offset, op_len) ||
                CanInsBeShifted(read_seq, cigar_elt, read_offset,
                                cur_interval_offset, op_len))) {
          cur_interval_offset--;
          prev_op_len--;
          read_offset--;
          shift++;
        }
        if (shift > 0) {
          if (CanShiftIndelInPlace(norm_cigar, idx, prev_op_len)) {
            norm_cigar[idx - 1].operation_length = prev_op_len;
            norm_cigar[idx + 1].operation_length += shift;
            rel_interval_offset -= shift;
            bookmarks[idx] = {read_offset, rel_interval_offset};
            is_modified = true;
          } else {
            read_shift +=
                ShiftOperation(shift, cigar_elt, norm_cigar, cigar_changed);
            is_modified = true;
            shifted_at = idx;
            break;
          }
        }
      }
      prev_op_len = cigar_elt->operation_length;
      AdvanceReadReferencePointers(op_len, cigar_elt->operation, read_offset,
                                   rel_interval_offset);
      cur_interval_offset = interval_offset + read_shift + rel_interval_offset;
    }  // for

    // Input BAM may contain non-normalized records, therefore we try to
    // SwipeAndMerge on the first iteration even if there was no shift.
    // A shift at op i shortens op i - 1, and the shifted indel can merge into
    // op i - 2. Ops before i - 2 and their offsets are unchanged, so the next
    // pass resumes at i - 2 unless the first-pass full merge modified an
    // earlier op.
    size_t first_merged_idx = std::numeric_limits<size_t>::max();
    bool is_merged = false;
    if (iteration == 1) {
      is_merged = SwipeAndMerge(
          norm_cigar, 0, std::numeric_limits<size_t>::max(), &first_merged_idx);
    } else if (cigar_changed) {
      const size_t merge_start = (shifted_at >= 2) ? shifted_at - 2 : 0;
      is_merged = SwipeAndMerge(norm_cigar, merge_start, shifted_at + 1,
                                &first_merged_idx);
    }
    if (is_merged) {
      is_modified = true;
    }
    if (norm_cigar.empty()) {
      break;
    }
    // Only break the loop if no actual CIGAR shift or merge occurred.
    if (!cigar_changed && !is_merged) {
      break;
    }
    size_t resume_idx = (cigar_changed && shifted_at >= 2) ? shifted_at - 2 : 0;
    if (!cigar_changed) {
      resume_idx =
          (is_merged && first_merged_idx >= 1) ? first_merged_idx - 1 : 0;
    } else if (is_merged && first_merged_idx < resume_idx) {
      resume_idx = (first_merged_idx >= 1) ? first_merged_idx - 1 : 0;
    }
    start_idx = resume_idx;
  }  // while (iteration < 100000)
  // Call shift to deal with an indel at the beginning of cigar.
  if (!norm_cigar.empty()) {
    read_shift += HandleHeadingIndel(norm_cigar.begin(), norm_cigar);
  }
  return is_modified;
}

void AlleleCounter::NormalizeAndAdd(
    const nucleus::ReadStruct& read, absl::string_view sample,
    std::unique_ptr<std::vector<nucleus::CigarOp>>& norm_cigar,
    int& read_shift) {
  // Make sure our incoming read has a mapping quality above our min. threshold.
  if (read.alignment.mapping_quality <
      options_.read_requirements().min_mapping_quality()) {
    return;
  }

  const nucleus::ReadAlignment& aln = read.alignment;
  int interval_offset = aln.position.position - ReadsInterval().start;
  const string_view read_seq(read.aligned_sequence);
  // Copy input cigar into the local variable since it can be modified.
  std::vector<nucleus::CigarOp> input_output_cigar = aln.cigar;
  bool is_modified =
      NormalizeCigar(read_seq, interval_offset, input_output_cigar, read_shift);
  if (is_modified) {
    norm_cigar->assign(input_output_cigar.begin(), input_output_cigar.end());
  }
  Add(read, sample, &input_output_cigar, read_shift);
}

void AlleleCounter::Add(const nucleus::ReadStruct& read,
                        absl::string_view sample,
                        const std::vector<nucleus::CigarOp>* cigar_to_use,
                        int read_shift) {
  // Make sure our incoming read has a mapping quality above our min. threshold.
  if (read.alignment.mapping_quality <
      options_.read_requirements().min_mapping_quality()) {
    return;
  }

  const nucleus::ReadAlignment& aln = read.alignment;
  const int interval_len = IntervalLength();
  const int reads_interval_len = ReadsIntervalLength();
  const std::vector<nucleus::CigarOp>& cigar =
      (cigar_to_use != nullptr) ? *cigar_to_use : aln.cigar;
  const bool track_methylation = options_.enable_methylation_calling() ||
                                 options_.enable_methylation_aware_phasing();
  const bool track_ref_reads = options_.track_ref_reads();
  const bool has_candidate_bitmap = !is_candidate_position_.empty();
  const bool has_base_modifications = !read.base_modifications.empty();
  const int min_base_quality = options_.read_requirements().min_base_quality();
  const bool keep_legacy = options_.keep_legacy_behavior();
  const double methylation_calling_threshold =
      options_.methylation_calling_threshold();
  std::vector<ReadAllele> to_add;
  if (track_methylation) {
    to_add.reserve(
        std::min<size_t>(read.aligned_quality.size(),
                         static_cast<size_t>(interval_len) + cigar.size()));
  } else {
    to_add.reserve(
        std::min<size_t>(read.aligned_quality.size(), cigar.size() * 2 + 16));
  }
  int read_offset = 0;
  int ref_interval_offset =
      aln.position.position + read_shift - ReadsInterval().start;
  int interval_offset = aln.position.position + read_shift - Interval().start;
  const absl::string_view read_seq(read.aligned_sequence);
  const std::string& aligned_quality = read.aligned_quality;

  for (const nucleus::CigarOp& cigar_elt : cigar) {
    const int op_len = cigar_elt.operation_length;
    switch (cigar_elt.operation) {
      case CigarOpType::ALIGNMENT_MATCH:
      case CigarOpType::SEQUENCE_MATCH:
      case CigarOpType::SEQUENCE_MISMATCH: {
        // Skip bases outside the interval or reference bounds; AddReadAlleles
        // would drop them.
        const int loop_start =
            std::max({0, -interval_offset, -ref_interval_offset});
        const int loop_end =
            std::min({op_len, interval_len - interval_offset,
                      reads_interval_len - ref_interval_offset});
        if (loop_start < loop_end) {
          CHECK_LE(read_offset + loop_end, aligned_quality.size());
          CHECK_LE(read_offset + loop_end, read_seq.size());
        }
        for (int i = loop_start; i < loop_end; ++i) {
          const int base_offset = read_offset + i;
          const int base_qual = aligned_quality[base_offset];
          if (base_qual < min_base_quality && keep_legacy) {
            continue;
          }
          const char read_base = read_seq[base_offset];
          if (!nucleus::IsCanonicalBase(read_base)) {
            continue;
          }
          const bool is_low_quality_read_allele =
              !keep_legacy && base_qual < min_base_quality;
          const int pos = interval_offset + i;
          const int ref_offset = ref_interval_offset + i;
          const bool is_ref = (ref_bases_[ref_offset] == read_base);
          // Interior match bases (i < op_len - 1) cannot be superseded by a
          // subsequent indel/soft-clip at interval_offset - 1. When we only
          // need to increment ref_supporting_read_count, bypass to_add and
          // ReadAllele allocation completely.
          if (is_ref && i + 1 < op_len && !track_methylation &&
              !(track_ref_reads && has_candidate_bitmap &&
                is_candidate_position_[pos])) {
            if (!is_low_quality_read_allele) {
              AlleleCount& allele_count = counts_[pos];
              allele_count.set_ref_supporting_read_count(
                  allele_count.ref_supporting_read_count() + 1);
            }
            continue;
          }
          bool is_methylated = false;
          int32_t methylation_level = 0;
          if (has_base_modifications) {
            methylation_level = GetMethylationLevel(read, base_offset);
            if (track_methylation) {
              is_methylated = IsMethylatedLevel(methylation_level,
                                                methylation_calling_threshold);
            }
          }
          to_add.emplace_back(
              pos, read_seq.substr(base_offset, 1),
              is_ref ? AlleleType::REFERENCE : AlleleType::SUBSTITUTION,
              is_low_quality_read_allele, aln.mapping_quality, base_qual,
              aln.position.reverse_strand, is_methylated, methylation_level);
        }
        read_offset += op_len;
        ref_interval_offset += op_len;
        interval_offset += op_len;
        break;
      }
      case CigarOpType::CLIP_SOFT:
      case CigarOpType::INSERT:
        // Note, by convention VCF insertion/deletion are at the preceding base.
        if (IsValidIntervalOffset(interval_offset - 1)) {
          to_add.push_back(MakeIndelReadAllele(read, interval_offset,
                                               ref_interval_offset, read_offset,
                                               cigar_elt));
        }
        read_offset += op_len;
        // No interval offset change, since an insertion doesn't move us on ref.
        break;
      case CigarOpType::DELETE:
        // By convention VCF insertion/deletion are at the preceding base.
        if (IsValidIntervalOffset(interval_offset - 1)) {
          to_add.push_back(MakeIndelReadAllele(read, interval_offset,
                                               ref_interval_offset, read_offset,
                                               cigar_elt));
        }
        // No read offset change, since a deletion doesn't consume read bases.
        ref_interval_offset += op_len;
        interval_offset += op_len;
        break;
      case CigarOpType::PAD:
      case CigarOpType::SKIP:
        // No read offset change, since a pad/skip don't consume read bases.
        ref_interval_offset += op_len;
        interval_offset += op_len;
        break;
      case CigarOpType::CLIP_HARD:
        break;
      default:
        // Lots of misc. enumerated values from proto that aren't useful such as
        // enumeration values INT_MIN_SENTINEL_DO_NOT_USE_ and
        // OPERATION_UNSPECIFIED.
        break;
    }
  }

  if (!to_add.empty()) {
    AddReadAlleles(read, sample, to_add);
  }
  ++n_reads_counted_;
}

string AlleleCounter::ReadKey(const Read& read) {
  return StrCat(read.fragment_name, kFragmentNameReadNumberSeparator,
                read.read_number);
}

std::vector<AlleleCountSummary> AlleleCounter::SummaryCounts(
    int left_padding, int right_padding) const {
  std::vector<AlleleCountSummary> summaries;
  CHECK_GE(left_padding, 0);
  CHECK_GE(right_padding, 0);
  CHECK_LT(left_padding + right_padding, counts_.size());
  summaries.reserve(counts_.size() - left_padding - right_padding);
  for (int i = left_padding; i < counts_.size() - right_padding; i++) {
    const AlleleCount& allele_count = counts_[i];
    AlleleCountSummary summary;
    summary.set_reference_name(allele_count.position().reference_name());
    summary.set_position(allele_count.position().position());
    summary.set_ref_base(allele_count.ref_base());
    summary.set_ref_supporting_read_count(
        allele_count.ref_supporting_read_count());
    summary.set_total_read_count(TotalAlleleCounts(allele_count));
    summary.set_ref_nonconfident_read_count(
        allele_count.ref_nonconfident_read_count());
    summaries.push_back(summary);
  }
  return summaries;
}

}  // namespace deepvariant
}  // namespace genomics
}  // namespace learning
