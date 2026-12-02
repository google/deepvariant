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

#ifndef LEARNING_GENOMICS_DEEPVARIANT_REALIGNER_FAST_PASS_ALIGNER_H_
#define LEARNING_GENOMICS_DEEPVARIANT_REALIGNER_FAST_PASS_ALIGNER_H_

#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "deepvariant/protos/realigner.pb.h"
#include "deepvariant/realigner/global_align_simd.h"
#include "deepvariant/realigner/ssw.h"
#include "absl/container/flat_hash_map.h"
#include "absl/strings/string_view.h"
#include "absl/types/span.h"
#include "third_party/nucleus/io/read_struct.h"
#include "third_party/nucleus/protos/cigar.pb.h"
#include "third_party/nucleus/protos/reads.pb.h"

namespace learning {
namespace genomics {
namespace deepvariant {

using nucleus::ReadStruct;

using nucleus::genomics::v1::LinearAlignment;

struct ReadId {
  ReadId() : is_set(false), id(0) {}
  explicit ReadId(size_t id) : is_set(true), id(id) {}

  explicit operator uint64_t() const { return id; }

  bool operator==(const ReadId& that) const { return id == that.id; }

  bool is_set;
  size_t id;
};

struct KmerOffset {
  KmerOffset() : is_set(false), pos(0) {}
  explicit KmerOffset(size_t pos) : is_set(true), pos(pos) {}

  bool operator==(const KmerOffset& that) const {
    return pos == that.pos && is_set == that.is_set;
  }

  bool is_set;
  size_t pos;
};

// Used in Reads kmer index
struct KmerOccurrence {
  KmerOccurrence() = default;
  KmerOccurrence(ReadId read_id, KmerOffset pos)
      : read_id(read_id), read_pos(pos) {}

  bool operator==(const KmerOccurrence& that) const {
    return read_id == that.read_id && read_pos == that.read_pos;
  }

  ReadId read_id;       // ID if the read this Kmer appears in.
  KmerOffset read_pos;  // Position in the read.
};

// Store read alignment to haplotype
// TODO position could be of type KmerOffset, but then it needs to be
// renamed. That would be better because default position = 0 is a valid
// position.
struct ReadAlignment {
  static constexpr uint16_t kNotAligned = std::numeric_limits<uint16_t>::max();
  ReadAlignment()
      : position(kNotAligned), read_aligned_from_pos(0), cigar(""), score(0) {}

  ReadAlignment(uint16_t position_param, absl::string_view cigar_param,
                int score_param)
      : position(position_param), cigar(cigar_param), score(score_param) {}

  bool operator==(const ReadAlignment& that) const {
    return score == that.score && position == that.position &&
           cigar == that.cigar &&
           read_aligned_from_pos == that.read_aligned_from_pos;
  }

  void reset() {
    score = 0;
    position = kNotAligned;
    cigar = "";
    read_aligned_from_pos = 0;
  }

  uint16_t position;
  // If read is partially aligned to haplotype, this field is set to the
  // position in the haplotype where the read is aligned from.
  uint16_t read_aligned_from_pos = 0;
  string cigar;
  int score;
};

// Cigar operation is defined by operation type and its length.
struct CigarOp {
  CigarOp()
      : operation(nucleus::CigarOpType::OPERATION_UNSPECIFIED), length(0) {}
  CigarOp(nucleus::CigarOpType op, int len) : operation(op), length(len) {}

  bool operator==(const CigarOp& that) const {
    return operation == that.operation && length == that.length;
  }

  nucleus::CigarOpType operation;
  int length;
};

// TODO HaplotypeReadsAlignment is not a good name for this structure.
// It contains not only read alignments to haplotype but also haplotype to
// reference alignment.
// Stores alignment scores for all reads to one haplotype.
// haplotype_score = sum of all aligned read scores, where read score
// is a number of matched bases. This way we can order haplotypes by number of
// supporting reads.
struct HaplotypeReadsAlignment {
  HaplotypeReadsAlignment()
      : haplotype_index(0), haplotype_score(0), haplotype_to_ref_score(0) {}
  HaplotypeReadsAlignment(size_t haplotype_index, int score,
                          absl::Span<const ReadAlignment> read_alignment_scores)
      : haplotype_index(haplotype_index),
        haplotype_score(score),
        haplotype_to_ref_score(0) {
    this->read_alignment_scores.assign(read_alignment_scores.begin(),
                                       read_alignment_scores.end());
  }

  bool operator==(const HaplotypeReadsAlignment& that) const {
    return haplotype_index == that.haplotype_index &&
           haplotype_score == that.haplotype_score &&
           read_alignment_scores == that.read_alignment_scores &&
           cigar == that.cigar && cigar_ops == that.cigar_ops &&
           is_reference == that.is_reference &&
           hap_to_ref_positions_map == that.hap_to_ref_positions_map;
  }

  bool operator<(const HaplotypeReadsAlignment& that) const {
    return haplotype_score < that.haplotype_score;
  }

  // halpotype index in haplotypes member of FastPassAligner class
  size_t haplotype_index;

  // sum of all aligned read scores. Each read's
  // haplotype_score = number of matched bases.
  int haplotype_score;

  // Simple alignment haplotype_score for each read.
  std::vector<ReadAlignment> read_alignment_scores;

  // Cigar string for haplotype against reference alignment.
  string cigar;

  // Cigar as a vector of CigarOp
  std::vector<CigarOp> cigar_ops;

  // Hypolotype to reference position.
  uint64_t ref_pos;

  // Map of shifts that allow to easily calculate read to reference position
  // from read to haplotype position. read pos = read_to_haplotype_pos
  //    + haplotype_to_ref_position
  //    + hap_to_ref_positions_map[read_to_haplotype_pos]
  std::vector<int> hap_to_ref_positions_map;

  // If true the haplotype is a reference.
  bool is_reference;

  // Alignment score for haplotype against reference.
  int haplotype_to_ref_score = 0;
};

struct OriginalAlignmentInfo {
  bool is_aligned = false;
  int left_soft_clips = 0;
  int right_soft_clips = 0;
};

// Calculate a shift for each position of a haplotype from a haplotype to
// reference alignment.
void SetPositionsMap(size_t haplotype_size,
                     HaplotypeReadsAlignment* hyplotype_alignment);

// Merges `op` onto the end of `cigar` without exceeding `read_len` aligned
// bases. If `op` cancels a trailing INS/DEL, only one base is cancelled and
// the rest of `op` is dropped.
void MergeCigarOp(const CigarOp& op, int read_len, std::vector<CigarOp>* cigar);

std::optional<uint64_t> EncodeKmer(absl::string_view kmer);

using KmerIndexType =
    absl::flat_hash_map<uint64_t, std::vector<KmerOccurrence>>;

// Align a set of reads to a target sequence.
// This class is intended for realigning reads to haplotypes (graph paths)
// generated by DeBrujn graph. Since graph's paths are constructed from the same
// reads all "correct" paths should have almost perfect alignment with exception
// of reads with sequencing errors. Alignment is done by using reads kmer index.
// Using the index we can quickly (in O(n)) find all reads overlapping all kmers
// in a given haplotype. Haplotype is quickly discarded If we cannot get a 100%
// coverage using read kmer index. Details of 1st step: For each kmer in
// haplotype:
//  1. Find all reads overlapping given kmer
//  2. Compare each read with target sequence. Keep the read if we can have (x)M
//  alignment, allowing up to 3 mismatches, where
//      x is the length of the read. This operation can be very fast if we
//      encode each base with 2 bits. We may use special instructions that count
//      set bits in one cycle.
//  3. Keep only reads that have perfect alignment.
//  4. Due to sequencing errors some reads may be left unaligned. For those read
//  we can use a SW
//      alignment. Number of such reads should be very low (less than error rate
//      because only structural errors may contribute)
// Next step we need to align haplotype to reference.
// Next step using haplotype to reference alignment we can correct all reads
// alignment for the final result.
class FastPassAligner {
 public:
  void Reset();
  void set_reference(absl::string_view reference);
  void set_reads(const std::vector<string>& reads);
  void set_reads(absl::Span<const nucleus::ReadStruct> reads);
  std::vector<string> get_reads() const { return reads_; }
  void set_ref_start(absl::string_view chromosome, uint64_t position);
  void set_haplotypes(const std::vector<string>& haplotypes);
  void set_normalize_reads(bool normalize_reads) {
    normalize_reads_ = normalize_reads;
  }
  void set_diagnostics_dir(absl::string_view diagnostics_dir) {
    diagnostics_dir_ = string(diagnostics_dir);
  }
  void set_contig_length(int64_t contig_length) {
    contig_length_ = contig_length;
  }
  void set_use_dbg_exp(bool use_dbg_exp) { use_dbg_exp_ = use_dbg_exp; }
  void set_global_haplotype_alignment(bool global_haplotype_alignment) {
    global_haplotype_alignment_ = global_haplotype_alignment;
  }
  void set_global_read_alignment(bool global_read_alignment) {
    global_read_alignment_ = global_read_alignment;
  }
  uint8_t get_match_score() const { return match_score_; }
  uint8_t get_mismatch_penalty() const { return mismatch_penalty_; }
  void set_options(const AlignerOptions& options);
  void set_haplotype_options(const AlignerOptions& options);
  void set_is_debug(bool is_debug) { debug_out_ = is_debug; }
  void set_debug_read_id(int read_id) { debug_read_id_ = read_id; }
  void set_ref_prefix_len(int ref_prefix_len) {
    ref_prefix_len_ = ref_prefix_len;
    check_coverage_ = (ref_prefix_len_ > 0 || ref_suffix_len_ > 0);
  }
  void set_ref_suffix_len(int ref_suffix_len) {
    ref_suffix_len_ = ref_suffix_len;
    check_coverage_ = (ref_prefix_len_ > 0 || ref_suffix_len_ > 0);
  }
  int16_t get_ssw_alignment_score_threshold() const {
    return ssw_alignment_score_threshold_;
  }

  // Align reads to the reference by first aligning reads to haplotypes and
  // then by merging haplotype to reference cigars and reads to haplotype
  // cigars.
  // This function is an entry point for FastPassAligner.
  std::unique_ptr<std::vector<nucleus::ReadStruct>> AlignReads(
      absl::Span<const nucleus::ReadStruct> reads_param);

  // Alternative way to align reads instead of SSW. This is needed to allow
  // alignment of shorter haplotypes without introducing artificial indels.
  // Global alignment is performed using DP algorithm with the scoring schema
  // defined by match_score_, mismatch_penalty_, gap_opening_penalty_,
  // gap_extending_penalty_. To make it global alignment, the first row and
  // first column of the DP matrix are initialized to 0. In addition the
  // best score in the DP matrix is searched along the last row rather than
  // using the bottom right corner of the matrix.
  struct GlobalAlignment {
    GlobalAlignment()
        : sw_score(0),
          ref_begin(0),
          ref_end(0),
          query_begin(0),
          query_end(0),
          cigar_string("") {}
    int sw_score;
    int ref_begin;
    int ref_end;
    int query_begin;
    int query_end;
    std::string cigar_string;
  };

  GlobalAlignment GlobalAlign(absl::string_view query, absl::string_view target,
                              int edge_range = 0) const;

  // Build K-mer index for all reads.
  void BuildIndex();

  KmerIndexType GetKmerIndex() const { return kmer_index_; }

  // Alingn reads to haplotypes by simply comparing strings. This way we will
  // be able align all the reads that are aligned to haplotypes w/o indels.
  void FastAlignReadsToHaplotypes();

  // Update position map for each haplotype. Position map stores shifts for
  // each position of a haplotype in respect to haplotype to reference
  // alignment. This map helps to quickly calculate reference position for
  // a read from a read to haplotype alignment.
  void CalculatePositionMaps();

  // Align all reads to a haplotype using fast pass alignment.
  void FastAlignReadsToHaplotype(
      absl::string_view haplotype, int* haplotype_score,
      std::vector<ReadAlignment>* haplotype_read_alignment_scores,
      int hap_index = 0);

  // Align reads to haplotypes using SSW library. Only reads that could not
  // be aligned with FastAlignReadsToHaplotype are aligned here.
  // Only alignment with better than score_threshold score are kept.
  void SswAlignReadsToHaplotypes(uint16_t score_threshold);

  // Initialize SSW library.
  void InitSswLib();

  void SswSetReference(const string& reference);

  // Align target sequence to the reference using SSW library. InitSswLib must
  // be called prior to calling SswAlign.
  Alignment SswAlign(const string& target) const;

  // Align all haplotypes to the reference using SSW library.
  void AlignHaplotypesToReference();

  const std::vector<HaplotypeReadsAlignment>& GetReadToHaplotypeAlignments()
      const {
    return read_to_haplotype_alignments_;
  }

  // Finds the best alignment by iterating all haplotype alignments.
  // TODO Can be optimized if we store the best alignment with the read.
  bool GetBestReadAlignment(size_t readId, int* best_hap_index) const;

  // Calculate a read alignment by merging read to haplotype and haplotype to
  // reference alignments.
  // 1. Extracts a portion of haplotype to reference cigar that overlaps
  //    positions of read to haplotype alignment.
  // 2. Iterates through each cigar operation for both alignments, merging 2
  //    operations of length 1 at a time.
  // 3. Different logic is implemented for each type of merges: =:=, DEL:=,
  //    =:DEL, INS:=, =:INS, DEL:DEL, INS:INS, DEL:INS
  bool CalculateReadToRefAlignment(
      size_t read_index, const ReadAlignment& read_to_haplotype_alignment,
      absl::Span<const CigarOp> haplotype_to_ref_cigar_ops_input,
      std::vector<CigarOp>* read_to_ref_cigar_ops) const;

  bool IsAlignmentNormalized(absl::Span<const CigarOp> cigar, int ref_offset,
                             absl::string_view read_sequence) const;

  // Replace each read alignment with the better one (if available), otherwise
  // an original alignment is preserved.
  // realigned_reads param is eventually passed to Python wrapped in unique_ptr.
  void RealignReadsToReference(
      absl::Span<const nucleus::ReadStruct> reads,
      std::unique_ptr<std::vector<nucleus::ReadStruct>>* realigned_reads);

  bool HasSoftClips(const Alignment& alignment) const;

  void CalculateSswAlignmentScoreThreshold();

  int FastAlignStrings(absl::string_view s1, absl::string_view s2,
                       int max_mismatches, int* num_of_mismatches) const;

  enum ClipSide { kClipSideLeft, kClipSideRight };
  int FastAlignStringsWithSoftClips(absl::string_view s1, absl::string_view s2,
                                    ClipSide clip_side, int* soft_clip_length,
                                    int* num_of_mismatches) const;

  const std::vector<string>& get_haplotypes() const { return haplotypes_; }

 private:
  // Reference sequence for the window
  string reference_;

  // Chromosome name for the window start position
  string region_chromosome_;

  // Position in chromosome for the window start position
  uint64_t region_position_in_chr_;

  // Vector of haploptypes sequences
  std::vector<string> haplotypes_;

  std::vector<HaplotypeReadsAlignment> read_to_haplotype_alignments_;

  // index of reads. Allows to find all reads that contain a given k-mer
  // and their align position.
  KmerIndexType kmer_index_;

  std::vector<OriginalAlignmentInfo> original_alignments_;

  // Vector of reads that need to be realigned
  std::vector<string> reads_;

  // Mapping from original read index to unique read index in reads_
  std::vector<size_t> read_to_unique_map_;
  std::vector<int> unique_read_counts_;

  // K-mer size that is used for indexing input reads
  int kmer_size_ = 32;

  // Expected read length. It is needed for sanity checking. Actual reads may
  // be different sizes. Although, actual read sizes should be close to
  // read_size.
  int read_size_ = 100;

  int max_num_of_mismatches_ = 2;

  // Only read alignments with the score greater than
  // ssw_alignment_score_threshold_ are kept. ssw_alignment_score_threshold_
  // is calculated from similarity_threshold_ and read_size.
  // Most of the reads should almost perfectly align to haplotypes. Read may
  // not align to haplotype perfectly if:
  //  - there is a sequencing error;
  //  - read does not really come from this region;
  //  - haplotype does not represent a real target genome sequence.
  int16_t ssw_alignment_score_threshold_;

  // Four parameters below specify alignment scoring schema.
  uint8_t match_score_ = 4;
  uint8_t mismatch_penalty_ = 6;
  uint8_t gap_opening_penalty_ = 8;
  uint8_t gap_extending_penalty_ = 1;
  bool force_alignment_ = false;
  bool use_dbg_exp_ = false;

  // Threshold is calculated from this flag using the following formula.
  // score_threshold = match_score_ * read_size_ * <similarity_threshold_>
  //    - mismatch_penalty_ * read_size_ * (1 - <similarity_threshold_ >);
  // This threshold is used for alignments performed with SSW.
  double similarity_threshold_ = 0.85;

  // SSW aligner instance
  std::unique_ptr<Aligner> ssw_aligner_;

  // These attributes allow debug output.
  bool debug_out_ = false;
  int debug_read_id_ = 0;

  int ref_prefix_len_ = 0;
  int ref_suffix_len_ = 0;
  bool check_coverage_ = false;

  // Set to the same value of --normalize_reads flag from make_examples.
  bool normalize_reads_ = false;

  bool global_haplotype_alignment_ = false;
  bool global_read_alignment_ = false;

  uint8_t hap_match_score_ = 4;
  uint8_t hap_mismatch_penalty_ = 6;
  uint8_t hap_gap_opening_penalty_ = 8;
  uint8_t hap_gap_extending_penalty_ = 1;
  bool has_hap_options_ = false;

  string diagnostics_dir_;
  int64_t contig_length_ = 0;

  // Used for debug output.
  void WriteHaplotypesToBam();

  void AddReadToIndex(absl::string_view read, ReadId read_id);

  void AddKmerToIndex(uint64_t kmer, ReadId read_id, KmerOffset pos);

  void PopulateDpMatrix(absl::string_view query, absl::string_view target,
                        int edge_range, std::vector<int>& M,
                        std::vector<int>& E, std::vector<int>& F) const;

  GlobalAlignment BackTrackBestAlignment(absl::string_view query,
                                         absl::string_view target,
                                         absl::Span<const int> M,
                                         absl::Span<const int> E,
                                         absl::Span<const int> F) const;
  // Reusable scratch buffers for global alignment to avoid heap churn.
  mutable SimdDpScratch simd_scratch_;
  mutable std::vector<int> scalar_m_;
  mutable std::vector<int> scalar_e_;
  mutable std::vector<int> scalar_f_;
};

}  // namespace deepvariant
}  // namespace genomics
}  // namespace learning

#endif  // LEARNING_GENOMICS_DEEPVARIANT_REALIGNER_FAST_PASS_ALIGNER_H_
