/*
 * Copyright 2018 Google LLC.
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

#include "deepvariant/realigner/fast_pass_aligner.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <iterator>
#include <limits>
#include <memory>
#include <optional>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "deepvariant/protos/realigner.pb.h"
#include "deepvariant/realigner/global_align_simd.h"
#include "deepvariant/realigner/ssw.h"
#include "absl/container/flat_hash_map.h"
#include "absl/log/check.h"
#include "absl/log/log.h"
#include "absl/numeric/bits.h"
#include "absl/strings/ascii.h"
#include "absl/strings/str_cat.h"
#include "absl/strings/string_view.h"
#include "absl/types/span.h"
#include "third_party/nucleus/io/read_struct.h"
#include "third_party/nucleus/io/sam_writer.h"
#include "third_party/nucleus/protos/reads.pb.h"
#include "third_party/nucleus/protos/reference.pb.h"

namespace {
bool NeedsCleaning(absl::string_view seq) {
  for (char c : seq) {
    if (static_cast<unsigned char>(c) >= 128) return true;
  }
  return false;
}

std::string SanitizeSequence(absl::string_view seq) {
  std::string cleaned(seq);
  for (char& c : cleaned) {
    if (static_cast<unsigned char>(c) >= 128) {
      c = 'N';
    }
  }
  return cleaned;
}
}  // namespace
namespace learning {
namespace genomics {
namespace deepvariant {

constexpr int kEdgeRange = 10;

std::optional<uint64_t> EncodeKmer(absl::string_view kmer) {
  uint64_t val = 0;
  for (char c : kmer) {
    val <<= 2;
    switch (c) {
      case 'A':
      case 'a':
        val |= 0;
        break;
      case 'C':
      case 'c':
        val |= 1;
        break;
      case 'G':
      case 'g':
        val |= 2;
        break;
      case 'T':
      case 't':
        val |= 3;
        break;
      default:
        return std::nullopt;
    }
  }
  return val;
}

void FastPassAligner::set_reference(absl::string_view reference) {
  if (NeedsCleaning(reference)) {
    this->reference_ = SanitizeSequence(reference);
  } else {
    this->reference_ = reference;
  }
  this->read_to_haplotype_alignments_.clear();
}

void FastPassAligner::set_reads(const std::vector<string>& reads) {
  this->reads_ = reads;
  read_to_unique_map_.clear();
  read_to_unique_map_.reserve(reads.size());
  for (size_t i = 0; i < reads.size(); ++i) {
    read_to_unique_map_.push_back(i);
  }
  for (auto& read : this->reads_) {
    if (NeedsCleaning(read)) {
      read = SanitizeSequence(read);
    }
  }
  this->unique_read_counts_.assign(reads.size(), 1);
  this->original_alignments_.assign(reads.size(), OriginalAlignmentInfo());
}

void FastPassAligner::set_reads(absl::Span<const nucleus::ReadStruct> reads) {
  reads_.clear();
  original_alignments_.clear();
  reads_.reserve(reads.size());
  original_alignments_.reserve(reads.size());
  for (const auto& read : reads) {
    reads_.push_back(absl::AsciiStrToUpper(read.aligned_sequence));

    OriginalAlignmentInfo info;
    if (read.has_alignment) {
      info.is_aligned = true;
      const auto& cigar = read.alignment.cigar;
      if (!cigar.empty()) {
        if (cigar[0].operation == nucleus::CigarOpType::CLIP_SOFT) {
          info.left_soft_clips = cigar[0].operation_length;
        }
        if (cigar.size() > 1 && cigar[cigar.size() - 1].operation ==
                                    nucleus::CigarOpType::CLIP_SOFT) {
          info.right_soft_clips = cigar[cigar.size() - 1].operation_length;
        }
      }
    }
    original_alignments_.push_back(info);
  }
  read_to_unique_map_.clear();
  read_to_unique_map_.reserve(reads.size());
  for (size_t i = 0; i < reads.size(); ++i) {
    read_to_unique_map_.push_back(i);
  }
  this->unique_read_counts_.assign(reads.size(), 1);
  for (auto& read : this->reads_) {
    if (NeedsCleaning(read)) {
      read = SanitizeSequence(read);
    }
  }
}

void FastPassAligner::set_ref_start(absl::string_view chromosome,
                                    uint64_t position) {
  this->region_chromosome_ = chromosome;
  this->region_position_in_chr_ = position;
}

void FastPassAligner::set_haplotypes(const std::vector<string>& haplotypes) {
  this->haplotypes_ = haplotypes;
  this->read_to_haplotype_alignments_.clear();
}

void FastPassAligner::set_options(const AlignerOptions& options) {
  // There is no is_set method in proto so we assume that value is set if it is
  // not zero.
  if (options.kmer_size() > 0) {
    this->kmer_size_ = options.kmer_size();
  }
  if (options.read_size() > 0) {
    this->read_size_ = options.read_size();
  }
  if (options.max_num_of_mismatches() > 0) {
    this->max_num_of_mismatches_ = options.max_num_of_mismatches();
  }
  if (options.realignment_similarity_threshold() > 0.0) {
    this->similarity_threshold_ = options.realignment_similarity_threshold();
  }
  if (options.match() > 0) {
    this->match_score_ = options.match();
  }
  if (options.mismatch() > 0) {
    this->mismatch_penalty_ = options.mismatch();
  }
  if (options.gap_open() > 0) {
    this->gap_opening_penalty_ = options.gap_open();
  }
  if (options.gap_extend() > 0) {
    this->gap_extending_penalty_ = options.gap_extend();
  }
  this->force_alignment_ = options.force_alignment();
  this->use_dbg_exp_ = options.use_dbg_exp();
  this->global_haplotype_alignment_ = options.global_haplotype_alignment();
  this->global_read_alignment_ = options.global_read_alignment();

  CHECK(kmer_size_ >= 3 && kmer_size_ <= 32);
  CHECK_GE(similarity_threshold_, 0.0);
  CHECK_LE(similarity_threshold_, 1.0);
  CHECK_GE(max_num_of_mismatches_, 0);
  CHECK(kmer_size_ >= 3 && kmer_size_ <= 32);
}

void FastPassAligner::set_haplotype_options(const AlignerOptions& options) {
  has_hap_options_ = true;
  if (options.match() > 0) {
    this->hap_match_score_ = options.match();
  }
  if (options.mismatch() > 0) {
    this->hap_mismatch_penalty_ = options.mismatch();
  }
  if (options.gap_open() > 0) {
    this->hap_gap_opening_penalty_ = options.gap_open();
  }
  if (options.gap_extend() > 0) {
    this->hap_gap_extending_penalty_ = options.gap_extend();
  }
}

void FastPassAligner::CalculateSswAlignmentScoreThreshold() {
  ssw_alignment_score_threshold_ =
      match_score_ * read_size_ * similarity_threshold_ -
      mismatch_penalty_ * read_size_ * (1 - similarity_threshold_);
  if (ssw_alignment_score_threshold_ < 0) {
    ssw_alignment_score_threshold_ = 1;
  }
}

void FastPassAligner::Reset() {
  reference_.clear();
  region_chromosome_.clear();
  region_position_in_chr_ = 0;
  haplotypes_.clear();
  read_to_haplotype_alignments_.clear();
  kmer_index_.clear();
  reads_.clear();
  read_to_unique_map_.clear();
  unique_read_counts_.clear();
  original_alignments_.clear();
  ssw_aligner_.reset();
}

// Fast align reads to haplotypes using reads index.
// Align reads that could not be aligned in the first step using ssw aligner.
// Keep the best alignment for each read, or preserve an original one if read
// could not be realigned with a high enough score.
std::unique_ptr<std::vector<nucleus::ReadStruct>> FastPassAligner::AlignReads(
    absl::Span<const nucleus::ReadStruct> reads_param) {
  // Deduplicate reads
  absl::flat_hash_map<std::tuple<string, bool, int, int>, size_t>
      unique_reads_map;
  read_to_unique_map_.clear();
  read_to_unique_map_.reserve(reads_param.size());

  reads_.clear();
  unique_read_counts_.clear();
  original_alignments_.clear();
  reads_.reserve(reads_param.size());
  unique_read_counts_.reserve(reads_param.size());
  original_alignments_.reserve(reads_param.size());

  for (const auto& read : reads_param) {
    string seq = absl::AsciiStrToUpper(read.aligned_sequence);
    OriginalAlignmentInfo info;
    if (read.has_alignment) {
      info.is_aligned = true;
      const auto& cigar = read.alignment.cigar;
      if (!cigar.empty()) {
        if (cigar[0].operation == nucleus::CigarOpType::CLIP_SOFT) {
          info.left_soft_clips = cigar[0].operation_length;
        }
        if (cigar.size() > 1 && cigar[cigar.size() - 1].operation ==
                                    nucleus::CigarOpType::CLIP_SOFT) {
          info.right_soft_clips = cigar[cigar.size() - 1].operation_length;
        }
      }
    }
    auto key = std::make_tuple(seq, info.is_aligned, info.left_soft_clips,
                               info.right_soft_clips);
    auto [it, inserted] = unique_reads_map.try_emplace(key, reads_.size());
    if (inserted) {
      reads_.push_back(seq);
      unique_read_counts_.push_back(1);
      original_alignments_.push_back(info);
    } else {
      unique_read_counts_[it->second]++;
    }
    read_to_unique_map_.push_back(it->second);
  }

  for (auto& read : this->reads_) {
    if (NeedsCleaning(read)) {
      read = SanitizeSequence(read);
    }
  }

  // Build index
  BuildIndex();

  // Initialize ssw library. Set reference.
  InitSswLib();

  // Align haplotypes to the reference.
  AlignHaplotypesToReference();

  // Align reads to haplotypes using reads index. This is O(n) operation per
  // read, where n = read size.
  FastAlignReadsToHaplotypes();

  // calculate position shifts.
  CalculatePositionMaps();

  // Calculate SSW alignment score threshold.
  CalculateSswAlignmentScoreThreshold();

  // Align reads that couldn't be aligned in FastAlignReadsToHaplotypes using
  // ssw library.
  SswAlignReadsToHaplotypes(ssw_alignment_score_threshold_);

  // Sort haplotypes by number of supporting reads. First haplotype is the one
  // that has fewer supporting reads.
  std::stable_sort(read_to_haplotype_alignments_.begin(),
                   read_to_haplotype_alignments_.end());

  // Realign reads that we could successfully realign in previous steps back to
  // reference. From all read to haplotype alignments the best one is picked.
  // In the case where read alignments are equally good to ref haplotype and
  // non-ref haplotype, a non-ref haplotype is preferred.
  auto realigned_reads = std::make_unique<std::vector<nucleus::ReadStruct>>();
  RealignReadsToReference(reads_param, &realigned_reads);

  return realigned_reads;
}

void FastPassAligner::InitSswLib() {
  // Initialize ssw library. Set reference.
  Filter filter;
  ssw_aligner_ =
      std::make_unique<Aligner>(match_score_, mismatch_penalty_,
                                gap_opening_penalty_, gap_extending_penalty_);
}

void FastPassAligner::SswSetReference(const string& reference) {
  CHECK(ssw_aligner_);
  if (NeedsCleaning(reference)) {
    ssw_aligner_->SetReferenceSequence(SanitizeSequence(reference));
  } else {
    ssw_aligner_->SetReferenceSequence(reference);
  }
}

Alignment FastPassAligner::SswAlign(const string& target) const {
  CHECK(ssw_aligner_);
  Filter filter;
  Alignment alignment;
  if (ssw_aligner_->Align(target, filter, read_size_, &alignment) == 0) {
    return alignment;
  } else {
    LOG(WARNING) << "SSW alignment failed for query: '" << target << "'";
    return Alignment();
  }
}

// For each haplotype try to find all reads that can be aligned using index.
void FastPassAligner::FastAlignReadsToHaplotypes() {
  CHECK_GE(read_to_haplotype_alignments_.size(), haplotypes_.size());
  for (int i = 0; i < haplotypes_.size(); i++) {
    std::vector<ReadAlignment>& read_alignment_scores =
        read_to_haplotype_alignments_[i].read_alignment_scores;
    read_alignment_scores.resize(reads_.size());
    const auto& haplotype = haplotypes_[i];
    int haplotype_score = 0;
    for (auto& readAlignment : read_alignment_scores) {
      readAlignment.reset();
    }
    FastAlignReadsToHaplotype(haplotype, &haplotype_score,
                              &read_alignment_scores, i);

    read_to_haplotype_alignments_[i].haplotype_score = haplotype_score;
    // haplotype_score == 0 means we found a problem with this haplotype. In
    // this case we need to discard of this haplotype.
    if (haplotype_score == 0) {
      for (auto& readAlignment : read_alignment_scores) {
        readAlignment.reset();
      }
    }
  }
}

int CalculateRefPos(const HaplotypeReadsAlignment& haplotype_alignment,
                    int target_start_pos, int span) {
  int target_pos = target_start_pos + span;
  int hap_pos = 0;
  int ref_pos = haplotype_alignment.ref_pos;

  for (const auto& op : haplotype_alignment.cigar_ops) {
    if (op.operation == nucleus::CigarOpType::ALIGNMENT_MATCH) {
      if (hap_pos >= target_pos) break;
      if (hap_pos + op.length > target_pos) {
        ref_pos += (target_pos - hap_pos);
        hap_pos = target_pos;
      } else {
        hap_pos += op.length;
        ref_pos += op.length;
      }
    } else if (op.operation == nucleus::CigarOpType::DELETE) {
      ref_pos += op.length;
    } else if (op.operation == nucleus::CigarOpType::INSERT) {
      if (hap_pos >= target_pos) break;
      if (hap_pos + op.length > target_pos) {
        hap_pos = target_pos;
      } else {
        hap_pos += op.length;
      }
    }
  }
  return ref_pos;
}

void FastPassAligner::FastAlignReadsToHaplotype(
    absl::string_view haplotype, int* haplotype_score,
    std::vector<ReadAlignment>* haplotype_read_alignment_scores,
    int hap_index) {
  CHECK(haplotype_score != nullptr);
  CHECK(haplotype_read_alignment_scores != nullptr);

  bool is_ref = (haplotype == reference_);
  std::vector<int> coverage(haplotype.size(), 0);

  uint64_t kmer_val = 0;
  int valid_bases = 0;
  uint64_t mask = (kmer_size_ == 32) ? ~0ULL : ((1ULL << (2 * kmer_size_)) - 1);

  for (size_t i = 0; i < haplotype.size(); ++i) {
    char c = haplotype[i];
    int base_val = -1;
    switch (c) {
      case 'A':
      case 'a':
        base_val = 0;
        break;
      case 'C':
      case 'c':
        base_val = 1;
        break;
      case 'G':
      case 'g':
        base_val = 2;
        break;
      case 'T':
      case 't':
        base_val = 3;
        break;
    }

    bool valid_kmer_found = false;
    if (base_val == -1) {
      valid_bases = 0;
      kmer_val = 0;
    } else {
      kmer_val = ((kmer_val << 2) & mask) | base_val;
      valid_bases++;
      if (valid_bases >= kmer_size_) {
        valid_kmer_found = true;
      }
    }

    if (valid_kmer_found) {
      size_t kmer_start_pos = i - kmer_size_ + 1;
      auto index_it = kmer_index_.find(kmer_val);
      if (index_it != kmer_index_.end()) {
        for (const auto& it : index_it->second) {
          uint64_t read_id_index = static_cast<uint64_t>(it.read_id);
          CHECK(read_id_index < reads_.size() && it.read_id.is_set);
          size_t target_start_pos =
              std::max(static_cast<int64_t>(0),
                       static_cast<int64_t>(kmer_start_pos) -
                           static_cast<int64_t>(it.read_pos.pos));
          if (global_haplotype_alignment_) {
            size_t cur_read_size = reads_[read_id_index].size();
            size_t span = cur_read_size;
            if (target_start_pos + cur_read_size > haplotype.length()) {
              continue;
            }
            auto& read_alignment =
                (*haplotype_read_alignment_scores)[read_id_index];

            if (read_alignment.position != ReadAlignment::kNotAligned &&
                read_alignment.position == target_start_pos) {
              continue;
            }
            CHECK(target_start_pos + span <= haplotype.size());
            int num_of_mismatches = 0;
            int new_read_alignment_score = FastAlignStrings(
                haplotype.substr(target_start_pos, span), reads_[read_id_index],
                max_num_of_mismatches_ + 1, &num_of_mismatches);

            if (num_of_mismatches <= max_num_of_mismatches_) {
              CHECK(it.read_id.is_set &&
                    read_id_index < haplotype_read_alignment_scores->size());
              for (size_t pos = target_start_pos;
                   pos < target_start_pos + cur_read_size; ++pos) {
                coverage[pos]++;
              }

              int adjusted_score = new_read_alignment_score;
              if (global_read_alignment_ && gap_opening_penalty_ > 0) {
                if (target_start_pos > 0) {
                  adjusted_score -=
                      gap_opening_penalty_ +
                      (target_start_pos - 1) * gap_extending_penalty_;
                }
                size_t right_gap =
                    haplotype.length() - target_start_pos - cur_read_size;
                if (right_gap > 0) {
                  adjusted_score -= gap_opening_penalty_ +
                                    (right_gap - 1) * gap_extending_penalty_;
                }
              }

              int oldScore = read_alignment.score;
              if (oldScore < adjusted_score) {
                read_alignment.score = adjusted_score;
                *haplotype_score -= oldScore;
                *haplotype_score += read_alignment.score;
                read_alignment.position = target_start_pos;
                read_alignment.cigar = absl::StrCat(cur_read_size, "=");
              }
            }
            continue;
          }
          size_t read_start_pos =
              std::max(static_cast<int64_t>(0),
                       static_cast<int64_t>(it.read_pos.pos) -
                           static_cast<int64_t>(kmer_start_pos));
          size_t cur_read_size = reads_[read_id_index].size();
          size_t span = std::min(cur_read_size - read_start_pos,
                                 haplotype.size() - target_start_pos);
          if (target_start_pos + cur_read_size > haplotype.length()) {
            continue;
          }
          auto& read_alignment =
              (*haplotype_read_alignment_scores)[read_id_index];

          if (read_alignment.position != ReadAlignment::kNotAligned &&
              read_alignment.position == target_start_pos) {
            continue;
          }
          CHECK(target_start_pos + span <= haplotype.size());
          int num_of_mismatches = 0;
          int new_read_alignment_score = FastAlignStrings(
              haplotype.substr(target_start_pos, span),
              reads_[read_id_index].substr(read_start_pos, span),
              max_num_of_mismatches_ + 1, &num_of_mismatches);

          // Read aligns to haplotype partially starting from read_start_pos. In
          // that case we need to align the unaligned part of the read to the
          // reference.
          if (read_start_pos > 0) {
            int num_of_mismatches_pred = 0;
            size_t ref_start_pos = std::max(
                0, static_cast<int>(
                       read_to_haplotype_alignments_[hap_index].ref_pos) -
                       static_cast<int>(read_start_pos));
            size_t ref_span = std::min<size_t>(
                read_to_haplotype_alignments_[hap_index].ref_pos,
                read_start_pos);
            int score = FastAlignStrings(
                reference_.substr(ref_start_pos, ref_span),
                reads_[read_id_index].substr(read_start_pos - ref_span,
                                             ref_span),
                max_num_of_mismatches_ + 1, &num_of_mismatches_pred);
            new_read_alignment_score += score;
            num_of_mismatches += num_of_mismatches_pred;
          }
          // If part of the read is not aligned, we need to check if the
          // unaligned part can be aligned to the reference.
          if (read_start_pos + span < cur_read_size) {
            int num_of_mismatches_2 = 0;
            size_t read_left_over_size =
                cur_read_size - (read_start_pos + span);
            size_t ref_start_pos =
                CalculateRefPos(read_to_haplotype_alignments_[hap_index],
                                target_start_pos, span);
            if (ref_start_pos < reference_.size() &&
                reference_.size() - ref_start_pos >= read_left_over_size) {
              int ref_span = read_left_over_size;
              int score = FastAlignStrings(
                  reference_.substr(ref_start_pos, ref_span),
                  reads_[read_id_index].substr(read_start_pos + span, ref_span),
                  max_num_of_mismatches_ + 1, &num_of_mismatches_2);
              new_read_alignment_score += score;
              num_of_mismatches += num_of_mismatches_2;
            } else {
              num_of_mismatches += read_left_over_size;
              return;
            }
          }

          if (num_of_mismatches <= max_num_of_mismatches_) {
            CHECK(it.read_id.is_set &&
                  read_id_index < haplotype_read_alignment_scores->size());
            int oldScore = read_alignment.score;

            for (auto pos = target_start_pos; pos < target_start_pos + span;
                 pos++) {
              coverage[pos]++;
            }

            if (oldScore < new_read_alignment_score) {
              int count = (read_id_index < unique_read_counts_.size())
                              ? unique_read_counts_[read_id_index]
                              : 1;
              read_alignment.score = new_read_alignment_score;
              *haplotype_score -= oldScore * count;
              *haplotype_score += read_alignment.score * count;
              read_alignment.read_aligned_from_pos = read_start_pos;
              read_alignment.position =
                  std::max(0, static_cast<int>(target_start_pos) -
                                  static_cast<int>(read_start_pos));
              read_alignment.cigar = absl::StrCat(cur_read_size, "=");
            }
          }
        }
        // Check coverage for position `kmer_start_pos` if it is in active
        // region.
        if ((!global_haplotype_alignment_ || check_coverage_) && !is_ref) {
          if (kmer_start_pos >= ref_prefix_len_ &&
              kmer_start_pos < haplotype.size() - ref_suffix_len_) {
            if (coverage[kmer_start_pos] == 0) {
              *haplotype_score = 0;
              return;
            }
          }
        }
      }
    }
  }
}

int FastPassAligner::FastAlignStringsWithSoftClips(
    absl::string_view s1, absl::string_view s2, ClipSide clip_side,
    int* soft_clip_length, int* num_of_mismatches) const {
  CHECK_EQ(s1.size(), s2.size());
  int n = s1.size();
  if (n == 0) {
    *soft_clip_length = 0;
    *num_of_mismatches = 0;
    return 0;
  }

  auto is_match = [](char c1, char c2) {
    return (c1 == c2) || (c1 == 'N' || c2 == 'N');
  };

  int max_score = -1;
  int best_index = -1;
  int current_score = 0;
  int current_num_of_mismatches = 0;
  int best_num_of_mismatches = 0;

  for (int j = 0; j < n; ++j) {
    int i = (clip_side == kClipSideRight) ? j : (n - 1 - j);
    if (is_match(s1[i], s2[i])) {
      current_score += match_score_;
    } else {
      current_score -= mismatch_penalty_;
      current_num_of_mismatches++;
    }
    if (current_score > max_score) {
      max_score = current_score;
      best_index = j;
      best_num_of_mismatches = current_num_of_mismatches;
    }
  }

  if (best_index == -1) {
    *soft_clip_length = n;
    *num_of_mismatches = 0;
  } else {
    *soft_clip_length = n - (best_index + 1);
    *num_of_mismatches = best_num_of_mismatches;
  }

  // Final score = score of aligned portion -
  // (clipped portion length * mismatch_penalty_)
  int aligned_score = (best_index == -1) ? 0 : max_score;
  return aligned_score - (*soft_clip_length * mismatch_penalty_);
}
namespace {

// Returns a bitmask with bit 7 set in each byte of `x` that is non-zero.
constexpr uint64_t NonZeroBytes(uint64_t x) {
  constexpr uint64_t kLowBits = 0x7F7F7F7F7F7F7F7FULL;
  return (((x & kLowBits) + kLowBits) | x) & ~kLowBits;
}

uint64_t LoadWord(const char* p) {
  uint64_t word = 0;
  std::memcpy(&word, p, sizeof(word));
  return word;
}

// Consumes one "(\d+)([XIDS=])" token like RE2::Consume.
bool ConsumeCigarToken(absl::string_view* input, int* op_len, char* op_type) {
  size_t i = 0;
  int64_t value = 0;
  while (i < input->size() &&
         absl::ascii_isdigit(static_cast<unsigned char>((*input)[i]))) {
    value = (value * 10) + ((*input)[i] - '0');
    if (value > std::numeric_limits<int>::max()) {
      return false;
    }
    ++i;
  }
  if (i == 0 || i >= input->size()) {
    return false;
  }
  const char op = (*input)[i];
  if (op != 'X' && op != 'I' && op != 'D' && op != 'S' && op != '=') {
    return false;
  }
  *op_len = static_cast<int>(value);
  *op_type = op;
  input->remove_prefix(i + 1);
  return true;
}

}  // namespace

// Align 2 same length strings by comparing 8 characters at a time using SWAR.
int FastPassAligner::FastAlignStrings(absl::string_view s1,
                                      absl::string_view s2, int max_mismatches,
                                      int* num_of_mismatches) const {
  *num_of_mismatches = 0;
  CHECK(s1.size() == s2.size());
  constexpr uint64_t kAllN = 0x4E4E4E4E4E4E4E4EULL;
  int mismatches = 0;
  size_t i = 0;
  for (; i + 8 <= s1.size(); i += 8) {
    const uint64_t w1 = LoadWord(s1.data() + i);
    const uint64_t w2 = LoadWord(s2.data() + i);
    if (w1 != w2) {
      const uint64_t mismatch_bytes = NonZeroBytes(w1 ^ w2) &
                                      NonZeroBytes(w1 ^ kAllN) &
                                      NonZeroBytes(w2 ^ kAllN);
      mismatches += absl::popcount(mismatch_bytes);
      if (max_mismatches > 0 && mismatches >= max_mismatches) {
        *num_of_mismatches = max_mismatches;
        return 0;
      }
    }
  }
  for (; i < s1.size(); ++i) {
    const char c1 = s1[i];
    const char c2 = s2[i];
    if (c1 != c2 && (c1 != 'N' && c2 != 'N')) {
      ++mismatches;
      if (mismatches == max_mismatches) {
        *num_of_mismatches = max_mismatches;
        return 0;
      }
    }
  }
  *num_of_mismatches = mismatches;
  const int num_of_matches = static_cast<int>(s1.size()) - mismatches;
  return num_of_matches * match_score_ - *num_of_mismatches * mismatch_penalty_;
}

nucleus::CigarOpType CigarOperationFromChar(char op) {
  switch (op) {
    case '=':
    case 'X':
      return nucleus::CigarOpType::ALIGNMENT_MATCH;
    case 'S':
      return nucleus::CigarOpType::CLIP_SOFT;
    case 'D':
      return nucleus::CigarOpType::DELETE;
    case 'I':
      return nucleus::CigarOpType::INSERT;
    default:
      return nucleus::CigarOpType::OPERATION_UNSPECIFIED;
  }
}

std::vector<CigarOp> CigarStringToVector(absl::string_view cigar) {
  std::vector<CigarOp> cigarOps;
  absl::string_view input(cigar);
  int opLen = 0;
  char opType = 0;
  while (ConsumeCigarToken(&input, &opLen, &opType)) {
    nucleus::CigarOpType op = CigarOperationFromChar(opType);
    cigarOps.push_back(CigarOp(op, opLen));
  }
  return cigarOps;
}

inline bool AlignmentIsRef(absl::string_view cigar, size_t target_len) {
  return cigar == absl::StrCat(target_len, "=");
}

// Align haplotypes to reference using ssw library.
void FastPassAligner::AlignHaplotypesToReference() {
  if (has_hap_options_) {
    ssw_aligner_ = std::make_unique<Aligner>(
        hap_match_score_, hap_mismatch_penalty_, hap_gap_opening_penalty_,
        hap_gap_extending_penalty_);
  }

  // Initialize read_to_haplotype_alignments_ if it is not initialized yet.
  if (read_to_haplotype_alignments_.empty()) {
    for (int i = 0; i < haplotypes_.size(); i++) {
      read_to_haplotype_alignments_.push_back(HaplotypeReadsAlignment(
          i, -1, std::vector<ReadAlignment>(reads_.size())));
    }
  }

  for (auto& haplotype_alignment : read_to_haplotype_alignments_) {
    Filter filter;
    CHECK(haplotype_alignment.haplotype_index < haplotypes_.size());
    auto hap_len = haplotypes_[haplotype_alignment.haplotype_index].size();
    // Most of the time, one haplotype will perfectly match the reference.
    if (haplotypes_[haplotype_alignment.haplotype_index] == reference_) {
      haplotype_alignment.is_reference = true;
      haplotype_alignment.cigar = absl::StrCat(hap_len, "=");
      haplotype_alignment.cigar_ops =
          CigarStringToVector(haplotype_alignment.cigar);
      haplotype_alignment.ref_pos = 0;
    } else {
      GlobalAlignment alignment;
      if (global_haplotype_alignment_) {
        alignment =
            GlobalAlign(haplotypes_[haplotype_alignment.haplotype_index],
                        reference_, 0);
      } else if (use_dbg_exp_) {
        alignment =
            GlobalAlign(haplotypes_[haplotype_alignment.haplotype_index],
                        reference_, kEdgeRange);
      } else {
        SswSetReference(reference_);
        Alignment alignment_ssw =
            SswAlign(haplotypes_[haplotype_alignment.haplotype_index]);
        alignment.cigar_string = alignment_ssw.cigar_string;
        alignment.ref_begin = alignment_ssw.ref_begin;
        alignment.sw_score = alignment_ssw.sw_score;
      }
      if (alignment.sw_score > 0) {
        // In rare cases, the ref haplotype will be a substring of the ref, and
        // therefore not caught by the string equality check above.
        haplotype_alignment.is_reference =
            AlignmentIsRef(alignment.cigar_string, hap_len);

        haplotype_alignment.cigar = alignment.cigar_string;
        haplotype_alignment.cigar_ops =
            CigarStringToVector(haplotype_alignment.cigar);
        haplotype_alignment.ref_pos = alignment.ref_begin;
        haplotype_alignment.haplotype_to_ref_score = alignment.sw_score;
      } else {
        haplotype_alignment.haplotype_score = 0;
        haplotype_alignment.is_reference = false;
        haplotype_alignment.cigar = "";
        haplotype_alignment.cigar_ops = {};
        haplotype_alignment.ref_pos = 0;
      }
    }
  }
  if (!diagnostics_dir_.empty()) {
    WriteHaplotypesToBam();
  }
  if (has_hap_options_) {
    ssw_aligner_ =
        std::make_unique<Aligner>(match_score_, mismatch_penalty_,
                                  gap_opening_penalty_, gap_extending_penalty_);
  }
}

void FastPassAligner::WriteHaplotypesToBam() {
  if (diagnostics_dir_.empty()) return;

  nucleus::genomics::v1::SamHeader sam_header;
  sam_header.set_format_version("1.5");
  sam_header.set_sorting_order(nucleus::genomics::v1::SamHeader::COORDINATE);

  // Add contig info
  auto* contig = sam_header.add_contigs();
  contig->set_name(region_chromosome_);
  contig->set_n_bases(contig_length_);

  string bam_path = absl::StrCat(diagnostics_dir_, "/haplotypes.bam");
  auto writer_or = nucleus::SamWriter::ToFile(bam_path, sam_header);
  if (!writer_or.ok()) {
    LOG(ERROR) << "Failed to create SamWriter for " << bam_path << ": "
               << writer_or.status().ToString();
    return;
  }
  auto writer = std::move(writer_or.ValueOrDie());

  nucleus::ReadStruct read;
  for (size_t i = 0; i < haplotypes_.size(); ++i) {
    read = nucleus::ReadStruct();
    const auto& haplotype = haplotypes_[i];
    const HaplotypeReadsAlignment* alignment = nullptr;
    for (const auto& candidate_alignment : read_to_haplotype_alignments_) {
      if (candidate_alignment.haplotype_index == i) {
        alignment = &candidate_alignment;
        break;
      }
    }

    if (alignment == nullptr) {
      continue;
    }

    if (alignment->cigar.empty()) {
      continue;
    }

    read.fragment_name = absl::StrCat("haplotype_", i);
    read.aligned_sequence = haplotype;
    read.aligned_quality = string(haplotype.size(), 30);
    read.has_alignment = true;

    auto* linear_alignment = &read.alignment;
    auto* position = &linear_alignment->position;
    position->reference_name = region_chromosome_;
    position->position = region_position_in_chr_ + alignment->ref_pos;
    linear_alignment->mapping_quality = 60;

    for (const auto& op : alignment->cigar_ops) {
      linear_alignment->cigar.push_back(
          {static_cast<nucleus::CigarOpType>(op.operation),
           static_cast<uint32_t>(op.length)});
    }

    auto status = writer->Write(nucleus::ReadStructToProto(read));
    if (!status.ok()) {
      LOG(ERROR) << "Failed to write haplotype read to BAM: "
                 << status.ToString();
    }
  }
  auto status = writer->Close();
  if (!status.ok()) {
    LOG(ERROR) << "Failed to close BAM writer: " << status.ToString();
  }
}

void GetAlignmentSoftClips(const Alignment& alignment, int* left, int* right) {
  *left = 0;
  *right = 0;
  if (alignment.cigar.empty()) {
    return;
  }
  uint32_t first_op = alignment.cigar.front();
  if ((first_op & 0xF) == 4) {
    *left = first_op >> 4;
  }
  if (alignment.cigar.size() > 1) {
    uint32_t last_op = alignment.cigar.back();
    if ((last_op & 0xF) == 4) {
      *right = last_op >> 4;
    }
  }
}

void FastPassAligner::SswAlignReadsToHaplotypes(uint16_t score_threshold) {
  std::vector<bool> needs_ssw(reads_.size(), true);
  for (int i = 0; i < reads_.size(); i++) {
    for (const auto& hap_alignment : read_to_haplotype_alignments_) {
      if (hap_alignment.read_alignment_scores[i].score > 0) {
        needs_ssw[i] = false;
        break;
      }
    }
  }

  bool any_read_needs_ssw = false;
  for (bool b : needs_ssw) {
    if (b) {
      any_read_needs_ssw = true;
      break;
    }
  }
  if (!any_read_needs_ssw) {
    return;
  }

  for (auto& hap_alignment : read_to_haplotype_alignments_) {
    // Skip haplotypes with no read support (score=0), except if
    // force_alignment, then compute an alignment against the reference no
    // matter what.
    if (hap_alignment.haplotype_score == 0 &&
        !(force_alignment_ &&
          (global_haplotype_alignment_ || hap_alignment.is_reference))) {
      continue;
    }
    CHECK(hap_alignment.haplotype_index < haplotypes_.size());
    SswSetReference(haplotypes_[hap_alignment.haplotype_index]);
    for (int i = 0; i < reads_.size(); i++) {
      if (needs_ssw[i]) {
        Alignment alignment = SswAlign(reads_[i]);
        if (alignment.sw_score > 0 && alignment.ref_begin >= 0) {
          // TODO Remove score_threshold condition. It is effectively
          // not used.
          int adjusted_score = alignment.sw_score;
          int read_len = reads_[i].length();
          int hap_len = haplotypes_[hap_alignment.haplotype_index].length();
          if (global_read_alignment_ && gap_opening_penalty_ > 0) {
            if (alignment.query_begin > 0) {
              adjusted_score -=
                  gap_opening_penalty_ +
                  (alignment.query_begin - 1) * gap_extending_penalty_;
            }
            int query_end_gap = read_len - 1 - alignment.query_end;
            if (query_end_gap > 0) {
              adjusted_score -= gap_opening_penalty_ +
                                (query_end_gap - 1) * gap_extending_penalty_;
            }
            if (alignment.ref_begin > 0) {
              adjusted_score -=
                  gap_opening_penalty_ +
                  (alignment.ref_begin - 1) * gap_extending_penalty_;
            }
            int ref_end_gap = hap_len - 1 - alignment.ref_end;
            if (ref_end_gap > 0) {
              adjusted_score -= gap_opening_penalty_ +
                                (ref_end_gap - 1) * gap_extending_penalty_;
            }
          }

          int new_left = 0;
          int new_right = 0;
          GetAlignmentSoftClips(alignment, &new_left, &new_right);
          const auto& original_info = original_alignments_[i];
          bool soft_clips_ok = global_read_alignment_ ||
                               global_haplotype_alignment_ ||
                               !original_info.is_aligned ||
                               (new_left <= original_info.left_soft_clips &&
                                new_right <= original_info.right_soft_clips);
          if ((adjusted_score >= score_threshold && soft_clips_ok) ||
              (force_alignment_ && hap_alignment.is_reference)) {
            hap_alignment.read_alignment_scores[i].score = adjusted_score;
            hap_alignment.read_alignment_scores[i].cigar =
                alignment.cigar_string;
            hap_alignment.read_alignment_scores[i].position =
                alignment.ref_begin;
          }

        } else if (force_alignment_ && hap_alignment.is_reference) {
        }
      }
    }
  }
}

// Each operation except MATCH is checked in the input cigar.
// If reference base preceding operation is the same as the last base of the
// operation alt bases then alignment is not normalized.
// Example:
// Reference: GATCGAGAGAGAGATC
// Read.    : GATCGA--GAGAGATC
// This alignment is not normalized because last base in deletion 'GA' is the
// same as the base preceding the deletion in the read.
// The reason we sometimes see these non-normalized alignments is because reads
// are aligned to the haplotype first. Continuing the example above, the
// haplotype could be the following:
// Reference: GATCGAGAGAGAGATC
// Haplotype: GATCGT--GAGAGATC
// Read.    : GATCGA--GAGAGATC
// In this case haplotype to the reference alignment is normalized (cannot be
// shifted left), read to haplotype alignment is also normalized, but read to
// reference alignment is not normalized.
// Normalizing the alignment could be done but it is not easy. If we shift
// cigar operation to the left we may need to deal with merging it with other
// operations that may exist.
bool FastPassAligner::IsAlignmentNormalized(
    absl::Span<const CigarOp> cigar, int ref_offset,
    const absl::string_view read_sequence) const {
  if (ref_offset < 0) {
    return true;
  }
  int cur_ref_offset = ref_offset;
  int cur_read_offset = 0;
  for (const auto& op : cigar) {
    if (op.operation == nucleus::CigarOpType::CLIP_SOFT) {
      cur_read_offset += op.length;
      continue;
    }
    if (op.operation != nucleus::CigarOpType::ALIGNMENT_MATCH) {
      std::string op_sequence;
      if (op.operation == nucleus::CigarOpType::DELETE) {
        if (cur_ref_offset + op.length > reference_.size()) {
          return false;
        }
        CHECK(cur_ref_offset + op.length <= reference_.size());
        op_sequence = reference_.substr(cur_ref_offset, op.length);
      } else {
        CHECK(cur_read_offset + op.length <= read_sequence.size());
        op_sequence = read_sequence.substr(cur_read_offset, op.length);
      }
      if ((cur_ref_offset > 0 && cur_read_offset > 0 && !op_sequence.empty() &&
           op.operation == nucleus::CigarOpType::INSERT &&
           op_sequence.back() == read_sequence[cur_read_offset - 1]) ||
          (cur_read_offset > 0 && !op_sequence.empty() &&
           op.operation == nucleus::CigarOpType::DELETE &&
           op_sequence.back() == read_sequence[cur_read_offset - 1])) {
        return false;
      }
    }
    if (op.operation != nucleus::CigarOpType::INSERT) {
      cur_ref_offset += op.length;
    }
    if (op.operation != nucleus::CigarOpType::DELETE) {
      cur_read_offset += op.length;
    }
  }
  return true;
}

void FastPassAligner::RealignReadsToReference(
    absl::Span<const nucleus::ReadStruct> reads,
    std::unique_ptr<std::vector<nucleus::ReadStruct>>* realigned_reads) {
  // Loop through all reads
  for (size_t read_index = 0; read_index < reads.size(); read_index++) {
    CHECK_LT(read_index, reads.size());
    const nucleus::ReadStruct& read = reads[read_index];
    nucleus::ReadStruct realigned_read = read;

    CHECK_LT(read_index, read_to_unique_map_.size());
    size_t unique_read_index = read_to_unique_map_[read_index];

    int best_hap_index = -1;
    bool best_haplotype_found =
        GetBestReadAlignment(unique_read_index, &best_hap_index);
    bool realignment_applied = false;
    bool bad_realignment_ignored = false;

    // See if we have a better alignment
    if (best_haplotype_found) {
      CHECK_GE(best_hap_index, 0);
      CHECK_LT(best_hap_index, read_to_haplotype_alignments_.size());
      const HaplotypeReadsAlignment& bestHaplotypeAlignments =
          read_to_haplotype_alignments_[best_hap_index];
      CHECK_LT(unique_read_index,
               bestHaplotypeAlignments.read_alignment_scores.size());
      nucleus::ReadAlignment new_alignment = read.alignment;
      new_alignment.cigar.clear();
      // Calculate new alignment position.
      auto read_to_hap_pos =
          bestHaplotypeAlignments.read_alignment_scores[unique_read_index]
              .position;
      if (read_to_hap_pos >=
          bestHaplotypeAlignments.hap_to_ref_positions_map.size()) {
        bad_realignment_ignored = true;
      } else {
        int hap_to_ref_position =
            bestHaplotypeAlignments.hap_to_ref_positions_map[read_to_hap_pos];
        // We only change position of original read alignment and don't change
        // chromosome, it shouldn't change anyway!
        new_alignment.position.position =
            (region_position_in_chr_ + bestHaplotypeAlignments.ref_pos +
             read_to_hap_pos + hap_to_ref_position -
             bestHaplotypeAlignments.read_alignment_scores[unique_read_index]
                 .read_aligned_from_pos);
        std::vector<CigarOp> readToRefCigarOps;
        // Calculate new cigar by merging read to haplotype and haplotype to ref
        // alignments.
        if (bestHaplotypeAlignments.read_alignment_scores[unique_read_index]
                .read_aligned_from_pos > 0) {
          readToRefCigarOps.push_back(CigarOp{
              nucleus::CigarOpType::ALIGNMENT_MATCH,
              bestHaplotypeAlignments.read_alignment_scores[unique_read_index]
                  .read_aligned_from_pos});
        }
        if (!CalculateReadToRefAlignment(
                unique_read_index,
                bestHaplotypeAlignments
                    .read_alignment_scores[unique_read_index],
                bestHaplotypeAlignments.cigar_ops, &readToRefCigarOps)) {
          // Keep original alignment.
        } else {
          // The following block is only executed if normalize_reads flag is not
          // set. This is because if --normalize_reads is true, they will be
          // normalize later on.
          if (!normalize_reads_) {
            // If read is not normalized (any cigar operation can be shifted
            // left) we discard the alignment.
            if (!IsAlignmentNormalized(readToRefCigarOps,
                                       bestHaplotypeAlignments.ref_pos +
                                           read_to_hap_pos +
                                           hap_to_ref_position,
                                       reads_[unique_read_index])) {
              readToRefCigarOps.clear();
            }
          }

          for (auto& op : readToRefCigarOps) {
            new_alignment.cigar.push_back(
                nucleus::CigarOp{op.operation, op.length});
          }

          if (!readToRefCigarOps.empty()) {
            realigned_read.alignment = new_alignment;
            realignment_applied = true;
          } else if (force_alignment_) {
          }
        }
      }
    }

    bool force_failed = !best_haplotype_found;
    if (global_haplotype_alignment_) {
      force_failed = force_failed || bad_realignment_ignored ||
                     realigned_read.alignment.cigar.empty();
    }
    if (force_alignment_ && force_failed) {
      (*realigned_reads)->push_back(nucleus::ReadStruct());
    } else {
      (*realigned_reads)->push_back(realigned_read);
    }
  }  // for
}

void FastPassAligner::AddKmerToIndex(uint64_t kmer, ReadId read_id,
                                     KmerOffset pos) {
  kmer_index_[kmer].push_back(KmerOccurrence(read_id, pos));
}

void FastPassAligner::AddReadToIndex(absl::string_view read, ReadId read_id) {
  if (read.length() <= kmer_size_) {
    return;
  }

  uint64_t kmer_val = 0;
  int valid_bases = 0;
  uint64_t mask = (kmer_size_ == 32) ? ~0ULL : ((1ULL << (2 * kmer_size_)) - 1);

  for (size_t i = 0; i < read.length(); ++i) {
    char c = read[i];
    int base_val = -1;
    switch (c) {
      case 'A':
      case 'a':
        base_val = 0;
        break;
      case 'C':
      case 'c':
        base_val = 1;
        break;
      case 'G':
      case 'g':
        base_val = 2;
        break;
      case 'T':
      case 't':
        base_val = 3;
        break;
    }

    if (base_val == -1) {
      valid_bases = 0;
      kmer_val = 0;
      continue;
    }

    kmer_val = ((kmer_val << 2) & mask) | base_val;
    valid_bases++;

    if (valid_bases >= kmer_size_) {
      size_t pos = i - kmer_size_ + 1;
      AddKmerToIndex(kmer_val, read_id, KmerOffset(pos));
    }
  }
}

void FastPassAligner::BuildIndex() {
  size_t read_id = 0;
  for (const auto& read : reads_) {
    AddReadToIndex(read, ReadId(read_id++));
  }
}

void SetPositionsMap(size_t haplotype_size,
                     HaplotypeReadsAlignment* hyplotype_alignment) {
  std::vector<int>& positions_map =
      hyplotype_alignment->hap_to_ref_positions_map;
  positions_map.resize(haplotype_size);
  absl::string_view input(hyplotype_alignment->cigar);
  int cur_shift = 0;
  int haplotype_pos = 0;
  int last_pos = 0;
  int operation_len = 0;
  char op = 0;
  while (ConsumeCigarToken(&input, &operation_len, &op)) {
    switch (op) {
      case '=':
      case 'X':
        last_pos = haplotype_pos + operation_len;
        while (haplotype_pos != last_pos) {
          positions_map[haplotype_pos] = cur_shift;
          haplotype_pos++;
        }
        break;
      case 'S':
        last_pos = haplotype_pos + operation_len;
        cur_shift -= operation_len;
        while (haplotype_pos != last_pos) {
          positions_map[haplotype_pos] = cur_shift;
          haplotype_pos++;
        }
        break;
      case 'D':
        cur_shift += operation_len;
        break;
      case 'I':
        last_pos = haplotype_pos + operation_len;
        while (haplotype_pos != last_pos) {
          positions_map[haplotype_pos] = cur_shift;
          cur_shift--;
          haplotype_pos++;
        }
        break;
    }
  }
}

void FastPassAligner::CalculatePositionMaps() {
  for (auto& hyplotype_alignment : read_to_haplotype_alignments_) {
    CHECK_LT(hyplotype_alignment.haplotype_index, haplotypes_.size());
    SetPositionsMap(haplotypes_[hyplotype_alignment.haplotype_index].size(),
                    &hyplotype_alignment);
  }
}

bool FastPassAligner::GetBestReadAlignment(size_t readId,
                                           int* best_hap_index) const {
  CHECK_EQ(read_to_haplotype_alignments_.size(), haplotypes_.size());
  int best_score = 0;
  bool best_haplotype_found = false;
  for (int hap_index = 0; hap_index < read_to_haplotype_alignments_.size();
       hap_index++) {
    if (read_to_haplotype_alignments_[hap_index].cigar_ops.empty()) {
      continue;
    }
    CHECK_LT(
        readId,
        read_to_haplotype_alignments_[hap_index].read_alignment_scores.size());
    int hap_score = read_to_haplotype_alignments_[hap_index]
                        .read_alignment_scores[readId]
                        .score;
    // If compared scores are equal, preference is given to a read alignment
    // against a non-reference haplotype.
    if (hap_score > best_score ||
        (best_score > 0 && hap_score == best_score &&
         !read_to_haplotype_alignments_[hap_index].is_reference)) {
      best_score = read_to_haplotype_alignments_[hap_index]
                       .read_alignment_scores[readId]
                       .score;
      *best_hap_index = hap_index;
      best_haplotype_found = true;
    } else if (!global_haplotype_alignment_ && best_score > 0 &&
               hap_score == best_score) {
      CHECK_GE(*best_hap_index, 0);
      CHECK_LT(*best_hap_index, read_to_haplotype_alignments_.size());
      // If compared scores are equal, preference is given to a haplotype with
      // a better haplotype to reference alignment.
      if (!read_to_haplotype_alignments_[hap_index].is_reference &&
          read_to_haplotype_alignments_[hap_index].haplotype_to_ref_score >
              read_to_haplotype_alignments_[*best_hap_index]
                  .haplotype_to_ref_score) {
        best_score = read_to_haplotype_alignments_[hap_index]
                         .read_alignment_scores[readId]
                         .score;
        *best_hap_index = hap_index;
        best_haplotype_found = true;
      } else if (read_to_haplotype_alignments_[hap_index]
                     .haplotype_to_ref_score ==
                 read_to_haplotype_alignments_[*best_hap_index]
                     .haplotype_to_ref_score) {
        if (read_to_haplotype_alignments_[hap_index].haplotype_score >
            read_to_haplotype_alignments_[*best_hap_index].haplotype_score) {
          best_score = read_to_haplotype_alignments_[hap_index]
                           .read_alignment_scores[readId]
                           .score;
          *best_hap_index = hap_index;
          best_haplotype_found = true;
        }
      }
    }
  }
  return best_haplotype_found;
}

// Calculate aligned length from cigar.
int AlignedLength(absl::Span<const CigarOp> cigar) {
  int len = 0;
  for (const auto& op : cigar) {
    if (op.operation != nucleus::CigarOpType::DELETE) {
      len += op.length;
    }
  }
  return len;
}

namespace {

// Merge cigar op to the end of the output cigar.
// <op> input parameter is a cigar operation to be merged. If <op> cancels a
// trailing INS/DEL, only one base is cancelled and the rest of <op> is dropped.
// <cigar> input/output parameter is our merged output cigar.
// <aligned_length> input/output parameter tracks AlignedLength(*cigar).
// - If op.operation is the same as the last one in the cigar then the length
//   of the last operation is increased by op.length.
// - If op.operation is not the same then new operation is added to the cigar.
// For all operations except DELETE we need to make sure that aligned length
// does not go over the read length. This can happen for example when we merge
// a large INS (larger than a read itself)
void MergeCigarOp(const CigarOp& op, int read_len, std::vector<CigarOp>* cigar,
                  int* aligned_length) {
  const auto& last_cigar_op = cigar->empty()
                                  ? nucleus::CigarOpType::OPERATION_UNSPECIFIED
                                  : cigar->back().operation;
  int aligned_length_before_merge = *aligned_length;
  int new_op_length = 0;
  if (op.operation != nucleus::CigarOpType::DELETE) {
    new_op_length = std::min(op.length, read_len - aligned_length_before_merge);
  } else {
    new_op_length = op.length;
  }

  // Nothing is merged if we already aligned all positions of the read.
  if (new_op_length <= 0 || aligned_length_before_merge == read_len) {
    return;
  }

  // Special processing is used when merging INS and DEL. Going one base at a
  // time INS and DEL cancel each other. In addition we need to add new
  // match operations in place of removed INS and DEL. New Match operation is
  // added right before the trailing INDEL operation.
  if ((op.operation == nucleus::CigarOpType::INSERT &&
       last_cigar_op == nucleus::CigarOpType::DELETE) ||
      (op.operation == nucleus::CigarOpType::DELETE &&
       last_cigar_op == nucleus::CigarOpType::INSERT)) {
    if (cigar->size() > 1 && (*cigar)[cigar->size() - 2].operation ==
                                 nucleus::CigarOpType::ALIGNMENT_MATCH) {
      (*cigar)[cigar->size() - 2].length += 1;
    } else {
      cigar->insert(std::prev(cigar->end()),
                    CigarOp(nucleus::CigarOpType::ALIGNMENT_MATCH, 1));
    }

    // Reduce the size of the last operation. If last operation's length was 1
    // then it is removed.
    if (cigar->back().length == 1) {
      cigar->pop_back();
    } else {
      cigar->back().length -= 1;
    }
    if (last_cigar_op == nucleus::CigarOpType::DELETE) {
      *aligned_length += 1;
    }
  } else if (op.operation == last_cigar_op) {
    cigar->back().length += new_op_length;
    if (op.operation != nucleus::CigarOpType::DELETE) {
      *aligned_length += new_op_length;
    }

    // If the op we are adding is not the same as the last, set the proper
    // length and add it to the list.
  } else {
    cigar->push_back(CigarOp(op.operation, new_op_length));
    if (op.operation != nucleus::CigarOpType::DELETE) {
      *aligned_length += new_op_length;
    }
  }
}

}  // namespace

void MergeCigarOp(const CigarOp& op, int read_len,
                  std::vector<CigarOp>* cigar) {
  int aligned_length = AlignedLength(*cigar);
  MergeCigarOp(op, read_len, cigar, &aligned_length);
}

// Following functions are for internal use only.
namespace {

// Returns the left-trimmed haplotype-to-ref CIGAR stored in reverse order (as a
// stack where .back() is the front of the CIGAR) for O(1) pop_back/push_back.
std::vector<CigarOp> LeftTrimHaplotypeToRefAlignment(
    absl::Span<const CigarOp> haplotype_to_ref_cigar_ops_input,
    int read_to_haplotype_pos) {
  int cur_pos = 0;
  if (haplotype_to_ref_cigar_ops_input.empty()) {
    return {};
  }
  std::vector<CigarOp> haplotype_to_ref_cigar_ops(
      haplotype_to_ref_cigar_ops_input.rbegin(),
      haplotype_to_ref_cigar_ops_input.rend());
  while (cur_pos != read_to_haplotype_pos) {
    if (haplotype_to_ref_cigar_ops.empty()) {
      LOG(WARNING) << "Haplotype to reference alignment is empty.";
      return {};
    }

    CigarOp cur_hap_op = haplotype_to_ref_cigar_ops.back();
    haplotype_to_ref_cigar_ops.pop_back();
    if (cur_hap_op.operation == nucleus::CigarOpType::ALIGNMENT_MATCH ||
        cur_hap_op.operation == nucleus::CigarOpType::CLIP_HARD ||
        cur_hap_op.operation == nucleus::CigarOpType::CLIP_SOFT ||
        cur_hap_op.operation == nucleus::CigarOpType::INSERT) {
      if (cur_hap_op.length + cur_pos > read_to_haplotype_pos) {
        haplotype_to_ref_cigar_ops.push_back(
            CigarOp(cur_hap_op.operation,
                    cur_hap_op.length - (read_to_haplotype_pos - cur_pos)));
      }
      cur_pos = std::min(cur_hap_op.length + cur_pos, read_to_haplotype_pos);
    }
  }

  // If after trimming the first operation is DEL we need to remove it,
  // because read alignment cannot start with DEL.
  if (!haplotype_to_ref_cigar_ops.empty() &&
      haplotype_to_ref_cigar_ops.back().operation ==
          nucleus::CigarOpType::DELETE) {
    haplotype_to_ref_cigar_ops.pop_back();
  }

  return haplotype_to_ref_cigar_ops;
}

// Resolves the merged operation for two overlapping CIGAR operations.
// Handles all combinations except INS+DEL and DEL+INS:
// DEL + MATCH = DEL
// INS + MATCH = INS
// DEL + DEL = DEL
// INS + INS = INS
// CLIP_SOFT + MATCH = CLIP_SOFT
// CLIP_SOFT + CLIP_SOFT = CLIP_SOFT
// MATCH + MATCH = MATCH
inline nucleus::CigarOpType ResolveMergeOperation(
    const CigarOp& cur_read_to_hap_op, const CigarOp& cur_hap_to_ref_op) {
  // Assert that operations are not INS and DEL
  CHECK(!((cur_read_to_hap_op.operation == nucleus::CigarOpType::DELETE &&
           cur_hap_to_ref_op.operation == nucleus::CigarOpType::INSERT) ||
          (cur_read_to_hap_op.operation == nucleus::CigarOpType::INSERT &&
           cur_hap_to_ref_op.operation == nucleus::CigarOpType::DELETE)));

  static constexpr nucleus::CigarOpType kOperations[] = {
      nucleus::CigarOpType::CLIP_SOFT, nucleus::CigarOpType::DELETE,
      nucleus::CigarOpType::INSERT, nucleus::CigarOpType::ALIGNMENT_MATCH};
  for (auto op : kOperations) {
    if (cur_read_to_hap_op.operation == op ||
        cur_hap_to_ref_op.operation == op) {
      return op;
    }
  }
  return nucleus::CigarOpType::OPERATION_UNSPECIFIED;
}

// Merges up to `count` bases of `cur_read_to_hap_op` and `cur_hap_to_ref_op` in
// a single block when they do not cancel a trailing INDEL, or 1 base when
// cancelling an INSERT with a DELETE (or vice versa). Returns the number of
// bases merged (`count` or `1`).
inline int MergeBaseOperations(const CigarOp& cur_read_to_hap_op,
                               const CigarOp& cur_hap_to_ref_op, int count,
                               int read_len,
                               std::vector<CigarOp>* read_to_ref_cigar_ops,
                               int* aligned_length) {
  const nucleus::CigarOpType op =
      ResolveMergeOperation(cur_read_to_hap_op, cur_hap_to_ref_op);
  if (op == nucleus::CigarOpType::OPERATION_UNSPECIFIED) {
    return count;
  }
  const nucleus::CigarOpType last_cigar_op =
      read_to_ref_cigar_ops->empty()
          ? nucleus::CigarOpType::OPERATION_UNSPECIFIED
          : read_to_ref_cigar_ops->back().operation;
  // Fast path: merge all `count` bases at once unless `op` cancels with
  // `last_cigar_op` (which requires 1-base-at-a-time cancellation).
  const bool cancels = (op == nucleus::CigarOpType::INSERT &&  // NOMUTANTS
                        last_cigar_op == nucleus::CigarOpType::DELETE) ||
                       (op == nucleus::CigarOpType::DELETE &&
                        last_cigar_op == nucleus::CigarOpType::INSERT);
  const int merged = cancels ? 1 : count;
  MergeCigarOp(CigarOp(op, merged), read_len, read_to_ref_cigar_ops,
               aligned_length);
  return merged;
}

}  // namespace

bool FastPassAligner::CalculateReadToRefAlignment(
    size_t read_index, const ReadAlignment& read_to_haplotype_alignment,
    absl::Span<const CigarOp> haplotype_to_ref_cigar_ops_input,
    std::vector<CigarOp>* read_to_ref_cigar_ops) const {
  CHECK(read_index < reads_.size());
  int read_len = reads_[read_index].length();
  int read_to_haplotype_pos = read_to_haplotype_alignment.position;
  std::vector<CigarOp> read_to_haplotype_cigar_ops =
      CigarStringToVector(read_to_haplotype_alignment.cigar);
  std::reverse(read_to_haplotype_cigar_ops.begin(),
               read_to_haplotype_cigar_ops.end());

  // Left trim haplotype to reference cigar to match read to haplotype
  // alignment position. Both vectors are stored in reverse order (as stacks
  // where .back() is the front of the CIGAR).
  std::vector<CigarOp> haplotype_to_ref_cigar_ops =
      LeftTrimHaplotypeToRefAlignment(haplotype_to_ref_cigar_ops_input,
                                      read_to_haplotype_pos);

  // Sanity check. By design haplotype is built from reads. Therefore it should
  // be impossible that read does not overlap with haplotype.
  // But, if haplotype to reference alignment score is negative then alignment
  // is empty. If read aligns to this haplotype we cannot realign it. In that
  // case the original alignment is kept.
  if (haplotype_to_ref_cigar_ops.empty()) {
    return false;
  }

  int aligned_length = AlignedLength(*read_to_ref_cigar_ops);

  // Skip heading soft clips.
  if (!read_to_haplotype_cigar_ops.empty() &&
      read_to_haplotype_cigar_ops.back().operation ==
          nucleus::CigarOpType::CLIP_SOFT) {
    MergeCigarOp(CigarOp(nucleus::CigarOpType::CLIP_SOFT,
                         read_to_haplotype_cigar_ops.back().length),
                 read_len, read_to_ref_cigar_ops, &aligned_length);
    read_to_haplotype_cigar_ops.pop_back();
  }

  CigarOp cur_read_to_hap_op(nucleus::CigarOpType::OPERATION_UNSPECIFIED, 0);
  CigarOp cur_hap_to_ref_op(nucleus::CigarOpType::OPERATION_UNSPECIFIED, 0);

  // Build read to reference cigar by iterating CigarOp overlaps.
  while ((!read_to_haplotype_cigar_ops.empty() ||
          !haplotype_to_ref_cigar_ops.empty()) &&
         aligned_length < read_len) {
    // This can happen if read was aligned to haplotype partially. In this case
    // The tail (or head) of read to haplotype alignment would be soft-clipped.
    if (!read_to_haplotype_cigar_ops.empty() &&
        haplotype_to_ref_cigar_ops.empty() && cur_hap_to_ref_op.length == 0) {
      MergeCigarOp(read_to_haplotype_cigar_ops.back(), read_len,
                   read_to_ref_cigar_ops, &aligned_length);
      read_to_haplotype_cigar_ops.pop_back();
      continue;
    }

    // Read is aligned completely, we are done.
    if (read_to_haplotype_cigar_ops.empty() && cur_read_to_hap_op.length == 0 &&
        !haplotype_to_ref_cigar_ops.empty()) {
      break;
    }

    // Assign current Cigar Ops for each alignment.
    if (cur_read_to_hap_op.length == 0) {
      cur_read_to_hap_op = read_to_haplotype_cigar_ops.back();
      read_to_haplotype_cigar_ops.pop_back();
    }
    if (cur_hap_to_ref_op.length == 0) {
      cur_hap_to_ref_op = haplotype_to_ref_cigar_ops.back();
      haplotype_to_ref_cigar_ops.pop_back();
    }

    while (cur_read_to_hap_op.length > 0 && cur_hap_to_ref_op.length > 0) {
      if ((cur_read_to_hap_op.operation == nucleus::CigarOpType::DELETE &&
           cur_hap_to_ref_op.operation == nucleus::CigarOpType::INSERT) ||
          (cur_read_to_hap_op.operation == nucleus::CigarOpType::INSERT &&
           cur_hap_to_ref_op.operation == nucleus::CigarOpType::DELETE)) {
        cur_hap_to_ref_op.length--;
        cur_read_to_hap_op.length--;
        // When hap_to_ref deletion is consumed by read_to_hap insertion we
        // need to convert the deletion to match.
        if (cur_hap_to_ref_op.operation == nucleus::CigarOpType::DELETE) {
          haplotype_to_ref_cigar_ops.push_back(
              CigarOp(nucleus::CigarOpType::ALIGNMENT_MATCH, 1));
          read_to_haplotype_cigar_ops.push_back(
              CigarOp(nucleus::CigarOpType::ALIGNMENT_MATCH, 1));
        }
        continue;
      }

      int count = 0;
      if (cur_read_to_hap_op.operation == nucleus::CigarOpType::INSERT) {
        count = cur_read_to_hap_op.length;
      } else if (cur_hap_to_ref_op.operation == nucleus::CigarOpType::DELETE) {
        count = cur_hap_to_ref_op.length;
      } else {
        count = std::min(cur_read_to_hap_op.length, cur_hap_to_ref_op.length);
      }

      const int merged =
          MergeBaseOperations(cur_read_to_hap_op, cur_hap_to_ref_op, count,
                              read_len, read_to_ref_cigar_ops, &aligned_length);

      // If read_to_hap is INS or DEL then we consume these operations first.
      if (cur_read_to_hap_op.operation == nucleus::CigarOpType::INSERT) {
        cur_read_to_hap_op.length -= merged;
      } else if (cur_hap_to_ref_op.operation == nucleus::CigarOpType::DELETE) {
        cur_hap_to_ref_op.length -= merged;
      } else {
        cur_hap_to_ref_op.length -= merged;
        cur_read_to_hap_op.length -= merged;
      }
    }  // while
  }  // while

  // If cur_read_to_hap_op is still not exhausted then we can record the left
  // over only ig it is a soft clip. In all other case we cannot realign the
  // read.
  if (cur_read_to_hap_op.length > 0 &&
      cur_read_to_hap_op.operation == nucleus::CigarOpType::CLIP_SOFT) {
    while (cur_read_to_hap_op.length > 0) {
      cur_read_to_hap_op.length -= MergeBaseOperations(
          cur_read_to_hap_op, cur_hap_to_ref_op, cur_read_to_hap_op.length,
          read_len, read_to_ref_cigar_ops, &aligned_length);
    }
  }

  // Read cannot be fully aligned to the haplotype. The tail of the read goes
  // beyond the end of the haplotype. In this we cannot realign the read.
  if (!read_to_haplotype_cigar_ops.empty() || cur_read_to_hap_op.length > 0) {
    while (cur_read_to_hap_op.length > 0) {
      cur_read_to_hap_op.length -= MergeBaseOperations(
          cur_read_to_hap_op, cur_hap_to_ref_op, cur_read_to_hap_op.length,
          read_len, read_to_ref_cigar_ops, &aligned_length);
    }
  }
  return true;
}

FastPassAligner::GlobalAlignment FastPassAligner::GlobalAlign(
    absl::string_view query, absl::string_view target, int edge_range) const {
  const int n = query.size();
  const int m = target.size();
  if (n == 0 || m == 0) return FastPassAligner::GlobalAlignment();

  uint8_t match = has_hap_options_ ? hap_match_score_ : match_score_;
  uint8_t mismatch =
      has_hap_options_ ? hap_mismatch_penalty_ : mismatch_penalty_;
  uint8_t gap_open =
      has_hap_options_ ? hap_gap_opening_penalty_ : gap_opening_penalty_;
  uint8_t gap_extend =
      has_hap_options_ ? hap_gap_extending_penalty_ : gap_extending_penalty_;

  SimdGlobalAlignment simd_result =
      GlobalAlignSimd(query, target, edge_range, match, mismatch, gap_open,
                      gap_extend, &simd_scratch_);

  // Check for overflow sentinel — fall back to scalar for very long sequences.
  if (simd_result.sw_score != kSimdOverflowSentinel) {
    // Convert SimdGlobalAlignment to GlobalAlignment.
    GlobalAlignment result;
    result.sw_score = simd_result.sw_score;
    result.ref_begin = simd_result.ref_begin;
    result.ref_end = simd_result.ref_end;
    result.query_begin = simd_result.query_begin;
    result.query_end = simd_result.query_end;
    result.cigar_string = std::move(simd_result.cigar_string);
    return result;
  }

  // Scalar fallback for sequences too long for int16 SIMD.
  const int kInf = 1e9;
  const size_t total_scalar_cells = static_cast<size_t>(n + 1) * (m + 1);
  scalar_m_.assign(total_scalar_cells, -kInf);
  scalar_e_.assign(total_scalar_cells, -kInf);
  scalar_f_.assign(total_scalar_cells, -kInf);

  PopulateDpMatrix(query, target, edge_range, scalar_m_, scalar_e_, scalar_f_);
  return BackTrackBestAlignment(query, target, scalar_m_, scalar_e_, scalar_f_);
}

void FastPassAligner::PopulateDpMatrix(absl::string_view query,
                                       absl::string_view target, int edge_range,
                                       std::vector<int>& M, std::vector<int>& E,
                                       std::vector<int>& F) const {
  const int n = query.size();
  const int m = target.size();
  CHECK_EQ(M.size(), (n + 1) * (m + 1));
  CHECK_EQ(E.size(), (n + 1) * (m + 1));
  CHECK_EQ(F.size(), (n + 1) * (m + 1));
  const int match = has_hap_options_ ? hap_match_score_ : match_score_;
  const int mismatch = -static_cast<int>(
      has_hap_options_ ? hap_mismatch_penalty_ : mismatch_penalty_);
  const int gap_open = -static_cast<int>(
      has_hap_options_ ? hap_gap_opening_penalty_ : gap_opening_penalty_);
  const int gap_extend = -static_cast<int>(
      has_hap_options_ ? hap_gap_extending_penalty_ : gap_extending_penalty_);
  const int edge_indel_penalty = gap_open;

  auto is_edge = [&](int i) {
    return i > 0 && (i <= edge_range || i > n - edge_range);
  };

  auto idx = [&](int i, int j) { return i * (m + 1) + j; };

  if (global_haplotype_alignment_) {
    M[idx(0, 0)] = 0;
    for (int j = 0; j <= m; ++j) {
      if (j > 0) {
        M[idx(0, j)] = gap_open + j * gap_extend;
      }
      E[idx(0, j)] = gap_open + j * gap_extend;
      F[idx(0, j)] = gap_open + j * gap_extend;
    }
  } else {
    for (int j = 0; j <= m; ++j) {
      M[idx(0, j)] = 0;
      E[idx(0, j)] = gap_open + j * gap_extend;
      F[idx(0, j)] = gap_open + j * gap_extend;
    }
  }

  for (int i = 1; i <= n; ++i) {
    for (int j = 1; j <= m; ++j) {
      int edge_penalty_open = is_edge(i) ? edge_indel_penalty : 0;
      // We only want to penalize INDEL within the edge regions once. Since
      // INDEL can start outside the edge regions and continue into the edge we
      // need the extra check to see if previous position was not an edge.
      // The penalty would be applied either through edge_pentalty_open OR
      // edge_penalty_extend.
      int edge_penalty_extend =
          (is_edge(i) && !is_edge(i - 1)) ? edge_indel_penalty : 0;

      E[idx(i, j)] =
          std::max(M[idx(i, j - 1)] + gap_open + gap_extend + edge_penalty_open,
                   E[idx(i, j - 1)] + gap_extend + edge_penalty_extend);

      F[idx(i, j)] =
          std::max(M[idx(i - 1, j)] + gap_open + gap_extend + edge_penalty_open,
                   F[idx(i - 1, j)] + gap_extend + edge_penalty_extend);

      int score = (query[i - 1] == target[j - 1]) ? match : mismatch;
      M[idx(i, j)] =
          std::max({M[idx(i - 1, j - 1)] + score, E[idx(i, j)], F[idx(i, j)]});
    }
  }
}

FastPassAligner::GlobalAlignment FastPassAligner::BackTrackBestAlignment(
    absl::string_view query, absl::string_view target, absl::Span<const int> M,
    absl::Span<const int> E, absl::Span<const int> F) const {
  const int n = query.size();
  const int m = target.size();
  const int match = has_hap_options_ ? hap_match_score_ : match_score_;
  const int mismatch = -static_cast<int>(
      has_hap_options_ ? hap_mismatch_penalty_ : mismatch_penalty_);
  const int gap_extend = -static_cast<int>(
      has_hap_options_ ? hap_gap_extending_penalty_ : gap_extending_penalty_);
  const int kInf = 1e9;

  auto idx = [&](int i, int j) { return i * (m + 1) + j; };

  int best_score = -kInf;
  int best_i = -1;
  int best_j = -1;

  if (global_haplotype_alignment_) {
    best_score = M[idx(n, m)];
    best_i = n;
    best_j = m;
  } else {
    for (int j = 0; j <= m; ++j) {
      if (M[idx(n, j)] >= best_score) {
        best_score = M[idx(n, j)];
        best_i = n;
        best_j = j;
      }
    }
  }

  FastPassAligner::GlobalAlignment alignment;
  alignment.sw_score = best_score;
  alignment.ref_end = best_j - 1;
  alignment.query_end = best_i - 1;

  int i = best_i;
  int j = best_j;
  std::string cigar_str = "";

  std::vector<char> ops;
  enum Matrix { M_MATRIX, E_MATRIX, F_MATRIX };
  Matrix state = M_MATRIX;

  while (i > 0 || j > 0) {
    if (state == M_MATRIX) {
      if (M[idx(i, j)] == 0 && (i == 0 || j == 0)) break;
      int score = -2e9;
      if (i > 0 && j > 0) {
        score = (query[i - 1] == target[j - 1]) ? match : mismatch;
      }
      // Highest priority: alignment match/mismatch
      if (i > 0 && j > 0 && M[idx(i, j)] == M[idx(i - 1, j - 1)] + score) {
        ops.push_back((query[i - 1] == target[j - 1]) ? '=' : 'X');
        i--;
        j--;
        state = M_MATRIX;
      } else if (i > 0 && M[idx(i, j)] == F[idx(i, j)]) {
        state = F_MATRIX;
      } else if (j > 0 && M[idx(i, j)] == E[idx(i, j)]) {
        state = E_MATRIX;
      } else {
        break;
      }
    } else if (state == F_MATRIX) {
      ops.push_back('I');
      i--;
      if (i > 0 && F[idx(i + 1, j)] == F[idx(i, j)] + gap_extend) {
        state = F_MATRIX;
      } else {
        state = M_MATRIX;
      }
    } else {  // E_MATRIX
      ops.push_back('D');
      j--;
      if (j > 0 && E[idx(i, j + 1)] == E[idx(i, j)] + gap_extend) {
        state = E_MATRIX;
      } else {
        state = M_MATRIX;
      }
    }
  }
  std::reverse(ops.begin(), ops.end());
  if (!ops.empty()) {
    char last_op = ops[0];
    int count = 1;
    for (int k = 1; k < ops.size(); ++k) {
      if (ops[k] == last_op) {
        count++;
      } else {
        cigar_str += std::to_string(count) + last_op;
        last_op = ops[k];
        count = 1;
      }
    }
    cigar_str += std::to_string(count) + last_op;
  }

  alignment.ref_begin = j;
  alignment.query_begin = i;
  if (i > 0) {
    cigar_str = absl::StrCat(i, "S", cigar_str);
  }

  alignment.cigar_string = cigar_str;
  return alignment;
}

}  // namespace deepvariant
}  // namespace genomics
}  // namespace learning
