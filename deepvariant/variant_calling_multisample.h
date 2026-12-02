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

// A very simple but highly sensitive variant caller.
//
#ifndef LEARNING_GENOMICS_DEEPVARIANT_VARIANT_CALLING_MULTISAMPLE_H_
#define LEARNING_GENOMICS_DEEPVARIANT_VARIANT_CALLING_MULTISAMPLE_H_

#include <array>
#include <cstdint>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

#include "deepvariant/allelecounter.h"
#include "deepvariant/deep_variant_call_struct.h"
#include "deepvariant/protos/deepvariant.pb.h"
#include "deepvariant/variant_calling_utils.h"
#include "absl/container/flat_hash_map.h"
#include "absl/container/flat_hash_set.h"
#include "absl/container/node_hash_map.h"
#include "absl/log/check.h"
#include "absl/log/log.h"
#include "absl/status/status.h"
#include "absl/status/statusor.h"
#include "absl/strings/string_view.h"
#include "absl/types/span.h"
#include "third_party/nucleus/io/range_struct.h"
#include "third_party/nucleus/protos/variants.pb.h"
#include "third_party/nucleus/util/samplers.h"

namespace nucleus {
class VcfReader;
}
namespace learning {
namespace genomics {
namespace deepvariant {
namespace multi_sample {

using learning::genomics::deepvariant::Allele;
using learning::genomics::deepvariant::AlleleCount;
using learning::genomics::deepvariant::AlleleCounter;
using learning::genomics::deepvariant::AlleleType;
using learning::genomics::deepvariant::DeepVariantCall;
using learning::genomics::deepvariant::DeepVariantCallStruct;
using learning::genomics::deepvariant::VariantCallerOptions;
using nucleus::genomics::v1::Variant;

// Re-exported from variant_calling_utils for backwards compatibility.
using variant_calling_utils::kGVCFAltAllele;
using variant_calling_utils::kSupportingUncalledAllele;
using variant_calling_utils::kDPFormatField;
using variant_calling_utils::kADFormatField;
using variant_calling_utils::kVAFFormatField;
using variant_calling_utils::kMFFormatField;
using variant_calling_utils::kMDFormatField;
using variant_calling_utils::kNoAltAllele;
using variant_calling_utils::OrderAllele;
using variant_calling_utils::AlleleMap;

// Constants for:
// NDP (depth in normal),
// NAD (depth by allele in normal),
// NAF (variant allele fraction in normal) format fields.
extern const char* const kDPNormalFormatField;
extern const char* const kADNormalFormatField;
extern const char* const kVAFNormalFormatField;

// Helper struct to store allele and position.
struct AlleleAtPosition {
  std::string alt_bases;
  AlleleType type;
  int position;
};

// Input options for SelectAltAlleles() function.
struct SelectAltAllelesInputOptions {
  const absl::node_hash_map<std::string, AlleleCount>&
      allele_counts_by_sample;
  bool create_complex_alleles;
  int prev_deletion_end;  // This is the end position of the previous deletion.
  // It is used to skip complex variant creation for alleles that are
  // overlapped by the previous deletion.
  bool use_rejected_alleles = false;
};

// Output options for SelectAltAlleles() function.
struct SelectAltAllelesResult {
  std::vector<Allele> alt_alleles;  // Alt alleles for the target sample.
  absl::node_hash_map<std::string, AlleleCount> allele_counts_mod;
  bool complex_variant_created;
  std::string ref_bases;
  std::vector<Allele> non_target_sample_alleles;
  std::vector<AlleleCount> non_target_allele_counts;
  std::vector<Allele> rejected_alleles;
};

// Input options for SelectAltAllelesWithComplexVariant() function.
struct SelectAltAllelesWithComplexVariantInputOptions {
  const absl::node_hash_map<std::string,
                            AlleleCount>& allele_counts_by_sample;
  const std::vector<Allele>& alt_alleles;
  const std::vector<Allele>& rejected_alleles;
};


// Helper function to generate a map of complex alleles to supporting reads.
// This function is used by SelectAltAllelesWithComplexVariant and it is
// defined in the header so that it can be tested.
absl::flat_hash_map<std::string, std::vector<std::string>>
CreateComplexAllelesSupport(
    const absl::flat_hash_map<std::string, std::vector<AlleleAtPosition>>&
        read_to_alt_alleles,
    int del_start, int del_len, absl::string_view del_allele_ref_bases);

// Options controlling gVCF block generation in VariantCaller::MakeGvcfs().
struct MakeGvcfsOptions {
  // If true, populate the MED_DP (truncated median depth) FORMAT field.
  bool include_med_dp = false;
  // Number of leading AlleleCount entries to exclude from the region.
  int left_padding = 0;
  // Number of trailing AlleleCount entries to exclude from the region.
  int right_padding = 0;
  // If true, memoize reference confidence values up to `max_cache_coverage` and
  // rescale higher-coverage counts into that range.
  bool use_cache_table = true;
  // Maximum total read depth stored in the reference confidence lookup table
  // when `use_cache_table` is true. Must be >= 0.
  int max_cache_coverage = 100;
};

// A very simple but highly sensitive variant caller.
//
// This class implements a very simple variant caller using the data
// in an AlleleCount proto.  It considers the distribution of Alleles
// observed at a position, and fills in the variant field with the Variant
// proto if there's reasonable evidence for a variant being at that site.
//
// The evidence standard is pretty loose: any allele that has at least
// min_count occurrences and that count is at least min_fraction
// of the total allele count at the site will be called.
//
// The heavy-lifting part of this code is just getting the alleles correct,
// in the case where there are multiple candidate alleles and the observed
// alleles need to be converted to their minimal VCF representation. For more
// information, see:
//
//   https://samtools.github.io/hts-specs/VCFv4.2.pdf
//
// Note that when multiple alleles satisfy our requirements, a multi-allelic
// Variant proto will be emitted.
//
// If a variant is emitted, the Variant proto created has only the minimal
// information needed to describe the call:
//
//  reference_name
//  start
//  end
//  reference_bases and alternate_bases
//
// No genotyping is attempted, so the variant.calls field is empty
// in the emitted Variant protos.
class VariantCaller {
 public:
  explicit VariantCaller(const VariantCallerOptions& options)
      : options_(options),
        sampler_(options.fraction_reference_sites_to_emit(),
                 options.random_seed()),
        haploid_contigs_(options_.haploid_contigs().begin(),
                         options_.haploid_contigs().end()) {
    CHECK_GE(options_.min_count_snps(), 0) << "min_count_snps must be >= 0";
    CHECK_GE(options_.min_count_indels(), 0) << "min_count_indels must be >= 0";
    CHECK_GE(options_.min_fraction_snps(), 0.0)
        << "min_fraction_snps must be >= 0.0";
    CHECK_GE(options_.min_fraction_indels(), 0.0)
        << "min_fraction_indels must be >= 0.0";
    CHECK_GE(options_.fraction_reference_sites_to_emit(), 0.0)
        << "fraction_reference_sites_to_emit must be >= 0.0";
    CHECK_GE(options_.p_error(), 0.0) << "p_error must be >= 0.0";
    CHECK_GE(options_.max_gq(), 0) << "max_gq must be >= 0";
    CHECK_GE(options_.gq_resolution(), 0) << "gq_resolution must be >= 0";
    CHECK_GE(options_.ploidy(), 1) << "ploidy must be >= 1";
  }

  // MyClass is neither copyable nor movable.
  VariantCaller(const VariantCaller&) = delete;
  VariantCaller& operator=(const VariantCaller&) = delete;

  // Implements the filtering logic for a single allele. Multiple thresholds are
  // applied to determine if an allele is good enough to call. If the allele
  // passes all the thresholds, the function returns true. Otherwise, it is
  // rejected and the function returns false.
  bool AlleleFilter(const Allele& allele,
                    absl::Span<const Allele> non_target_sample_alleles,
                    int target_samples_total_count,
                    int all_samples_total_count,
                    absl::Span<const Allele> all_sample_alleles
                   ) const;
  // High-level API for calling variants in a region.
  //
  // Generate DeepVariantCallStruct candidates for each position of the window.
  // AlleleCount objects from all samples are processed together per position.
  // Candidates are generated for those positions where there is enough support
  // for a candidate. There are two steps:
  // * Candidate generation attempt is made for the target sample.
  // * If candidate could not be generated in the first step due to not enough
  //   read support then another attempt is made to generate candidate from all
  //   the reads of all the samples.
  // Logic is implemented in AlleleFilter() function.
  std::vector<DeepVariantCallStruct> CallsFromAlleleCounts(
      const std::unordered_map<std::string, AlleleCounter*>& allele_counters,
      std::string target_sample, std::string target_role = "");

  // High-level API for calculating potential variant position in a region.
  // This function is almost identical to CallsFromAlleleCounts except it
  // only calculates candidate positions.
  std::vector<int> CallPositionsFromAlleleCounts(
      const std::unordered_map<std::string, AlleleCounter*>& allele_counters,
      std::string target_sample, std::string target_role = "");

  // Configures half-open [start, end) pseudoautosomal (PAR) intervals used to
  // treat positions on configured haploid contigs as diploid in MakeGvcfs().
  // Empty intervals (start >= end) are ignored; overlapping intervals are
  // merged.
  void SetParRegions(absl::Span<const nucleus::RangeStruct> par_regions);

  // Computes contiguous gVCF Variant blocks from `allele_counter` according to
  // `gvcf_options`. Ambiguous IUPAC reference bases split active blocks without
  // emitting a record; sites where the homozygous-reference likelihood is not
  // maximal emit single-base uncalled ("./.") records. Returns InvalidArgument
  // on invalid padding, cache size, caller configuration, reference bases, or
  // allele counts.
  absl::StatusOr<std::vector<Variant>> MakeGvcfs(
      const AlleleCounter& allele_counter,
      const MakeGvcfsOptions& gvcf_options = {});

  // Iterates allele_counts for all samples and calls specified function F for
  // each candidate. Currently there are 2 use case: generate candidates,
  // generate candidate positions.
  template <class T>
  std::vector<T> AlleleCountsGenerator(
      std::optional<T> (VariantCaller::*F)(
          const absl::node_hash_map<std::string, AlleleCount>&,
          std::vector<AlleleCount>::const_iterator*,
          int& skip_next_count,
          int& prev_deletion_end) const) const;
  // Primary interface function for calling variants.
  //
  // Looks at the alleles in the provided AlleleCount proto and returns
  // either properly-formatted Variant proto specifying the non-reference call
  // or nullopt, indicating that the AlleleCount didn't meet the criteria for a
  // non-reference call. If a Variant is returned, it will have reference_name,
  // start, end set according to AlleleCount's position, reference_bases and
  // alternate_bases set based on the alleles in allele_count, along with an
  // appropriate end. The genotypes of the VariantCall will be set to -1 and -1
  // (diploid no-call).
  std::optional<DeepVariantCallStruct> CallVariant(
      const absl::node_hash_map<std::string, AlleleCount>&
          allele_counts_per_sample,
      std::vector<AlleleCount>::const_iterator*
          target_sample_allele_count_iterator,
      int& skip_next_count, int& prev_deletion_end) const;

  // Adds supporting reads to the DeepVariantCallStruct.
  void AddSupportingReads(
      const absl::node_hash_map<std::string, AlleleCount>& allele_counts,
      const AlleleMap& allele_map, absl::string_view target_sample,
      DeepVariantCallStruct* call) const;

  // Adds supporting reads to the DeepVariantCallStruct for rejected alleles.
  void AddSupportingReadsForRejectedAlleles(
      const absl::node_hash_map<std::string, AlleleCount>& allele_counts,
      const AlleleMap& allele_map, absl::string_view target_sample,
      DeepVariantCallStruct* call) const;

  // Adds allele counts in window around the position of the
  // DeepVariantCallStruct.
  void AddAdjacentAlleleFractionsAtPosition(
      int window_size,
      std::vector<AlleleCount>::const_iterator
          target_sample_allele_count_iterator,
      DeepVariantCallStruct* call) const;

  // Helper function to combine the methylated reference sites and keep only the
  // positive strands.
  // For 5mC methylation, Pacbio marks only forward positions,
  // and the reverse is assumed.
  void MergeMethylatedAlleleCounts(
      const std::unordered_map<std::string, AlleleCounter*>& allele_counters)
      const;

  // Helper function to check if the allele is a reference site.
  // for methylation-aware phasing.
  bool IsReferenceSite(const AlleleCount& allele_count) const;

  // Helper function to check if the chromosome should be excluded from
  // methylation-aware phasing.
  bool IsExcludedMethylationContig(absl::string_view chrom) const;

  // Computes and adds methylation fraction (MF) and methylation depth (MD)
  // to the INFO field of the variant
  void ComputeMethylationStats(const AlleleCount& target_sample_allele_count,
                               const AlleleMap& allele_map,
                               nucleus::VariantStruct* variant) const;

  void Clear() {
    for (auto& [sample, allele_counter] : allele_counters_per_sample_) {
      if (allele_counter != nullptr) {
        delete allele_counter;
      }
    }
  }

  // Helper function to create a VariantCaller for testing.
  static std::unique_ptr<VariantCaller> MakeTestVariantCallerFromAlleleCounts(
      VariantCallerOptions options, absl::Span<const AlleleCount> allele_counts,
      const std::string& sample_name,
      const std::string& sample_role = "") {
    auto caller = std::make_unique<VariantCaller>(options);
    caller->target_sample_ = sample_name;
    caller->target_role_ = sample_role;
    AlleleCounter* allele_counter =
        AlleleCounter::InitFromAlleleCounts(allele_counts);
    caller->allele_counters_per_sample_[sample_name] = allele_counter;
    return caller;
  }

 private:
  enum AlleleRejectionAcceptance {
    ACCEPTED,
    REJECTED_REF,
    REJECTED_LOW_SUPPORT,
    REJECTED_LOW_RATIO,
    REJECTED_OTHER
  };

  // Precomputed reference confidence entry for MakeGvcfs().
  struct GvcfRefConf {
    int raw_gq = 0;
    int quantized_gq = 0;
    std::array<double, 3> likelihoods = {0.0, 0.0, 0.0};
    bool has_valid_gl = true;
  };

  // Half-open [start, end) pseudoautosomal interval on a single contig.
  struct ParInterval {
    int64_t start = 0;
    int64_t end = 0;
  };

  int min_count(const Allele& allele) const {
    return allele.type() == AlleleType::SUBSTITUTION
               ? options_.min_count_snps()
               : options_.min_count_indels();
  }
  double min_fraction(const Allele& allele) const {
    if (allele.type() == AlleleType::SUBSTITUTION) {
      return options_.min_fraction_snps();
    }
    // Try split insertion/deletion thresholds first.
    if (allele.type() == AlleleType::INSERTION &&
        options_.vsc_small_insertion_threshold() > 0 &&
        options_.vsc_min_fraction_for_small_insertions() > 0.0 &&
        options_.vsc_min_fraction_for_large_insertions() > 0.0) {
      if (allele.bases().size() <=
          options_.vsc_small_insertion_threshold() + 1) {
        return options_.vsc_min_fraction_for_small_insertions();
      } else {
        return options_.vsc_min_fraction_for_large_insertions();
      }
    }
    if (allele.type() == AlleleType::DELETION &&
        options_.vsc_small_deletion_threshold() > 0 &&
        options_.vsc_min_fraction_for_small_deletions() > 0.0 &&
        options_.vsc_min_fraction_for_large_deletions() > 0.0) {
      if (allele.bases().size() <=
          options_.vsc_small_deletion_threshold() + 1) {
        return options_.vsc_min_fraction_for_small_deletions();
      } else {
        return options_.vsc_min_fraction_for_large_deletions();
      }
    }
    // Fall back to unified indel thresholds.
    if (options_.vsc_small_indel_threshold() > 0 &&
        options_.vsc_min_indel_fraction_for_small_indels() > 0.0 &&
        options_.vsc_min_indel_fraction_for_large_indels() > 0.0) {
      if (allele.bases().size() <= options_.vsc_small_indel_threshold() + 1) {
        return options_.vsc_min_indel_fraction_for_small_indels();
      } else {
        return options_.vsc_min_indel_fraction_for_large_indels();
      }
    } else {
      return options_.min_fraction_indels();
    }
  }

  SelectAltAllelesResult SelectAltAlleles(
      const SelectAltAllelesInputOptions& options
  ) const;

  // Generate complex variants if there are multiple alleles and one of them is
  // a deletion and other alleles are not deletions. In all other cases return
  // SelectAltAlleles(). If complex alleles are generated then allele counts are
  // modified to reflect the new alleles.
  // It is expected that allele_counters_per_sample_ map contains the
  // target_sample_ key. The function will fail if it is not the case.
  SelectAltAllelesResult SelectAltAllelesWithComplexVariant(
      const SelectAltAllelesWithComplexVariantInputOptions& options
  ) const;

  AlleleRejectionAcceptance IsGoodAltAlleleWithReason(
      const Allele& allele, int total_count, bool apply_trio_coefficient) const;
  bool KeepReferenceSite() const;

  // This function duplicates functionality of CallVariant() to determine if
  // a position contains a candidate. If candidate conditions are met then
  // function returns a position of the candidate.
  std::optional<int> CallVariantPosition(
      const absl::node_hash_map<std::string, AlleleCount>& allele_counts,
      std::vector<AlleleCount>::const_iterator*
          target_sample_allele_count_iterator,
      int& skip_next_count,
      int& prev_deletion_end) const;

  absl::StatusOr<GvcfRefConf> CalcReferenceConfidence(int n_ref, int n_total,
                                                      bool is_haploid) const;
  absl::Status EnsureGvcfCacheTable(int max_cache_coverage);

  // Helper functions for methylation-aware phasing methylation merging
  // (PacBio only).
  // Returns true if the previous site is immediately before the current site.
  bool IsAdjacent(const AlleleCount& prev, const AlleleCount& curr) const;

  // Returns true if the site has a C reference or any C alternate allele.
  bool HasCRefOrAlt(const AlleleCount& allele_count) const;

  // Extracts and clears methylation from G alleles. Returns (read_key, level)
  // pairs.
  std::vector<std::tuple<std::string, int32_t, bool>>
  ExtractAndClearGSiteMethylation(AlleleCount& g_site) const;

  // Transfers methylation to the corresponding read’s C allele at the
  // previous site.
  void TransferMethylationToPrevC(
      AlleleCount& prev_allele_count,
      absl::Span<const std::tuple<std::string, int32_t, bool>> methylated_reads)
      const;

  const VariantCallerOptions options_;

  // Fraction of non-variant sites to emit as DeepVariantCalls.
  mutable nucleus::FractionalSampler sampler_;

  // Contigs configured for haploid genotyping outside PAR intervals.
  const absl::flat_hash_set<std::string> haploid_contigs_;

  // AllelCounters hold a large internal vector, so we want to avoid copying
  // them.
  std::unordered_map<std::string, AlleleCounter*> allele_counters_per_sample_;
  // Name of the target sample for multi-allelic variant calling.
  std::string target_sample_;
  // Role of the target sample for multi-allelic variant calling.
  std::string target_role_;

  // Lazy lookup table indexed by
  // [is_haploid][n_total * (n_total + 1) / 2 + n_ref].
  int gvcf_cache_max_coverage_ = -1;
  std::array<std::vector<GvcfRefConf>, 2> gvcf_cache_table_;

  // Merged, sorted, half-open [start, end) PAR intervals grouped by contig.
  absl::flat_hash_map<std::string, std::vector<ParInterval>> par_regions_;

  FRIEND_TEST(VariantCallingTest, TestMultiAlleleWithDeletion);
  FRIEND_TEST(ComplexVariantTest, ComplexVariantTestCases);
  FRIEND_TEST(VariantCallingTest,
     TestCallVariantAddAdjacentAlleleFractionsAtPositionSize5);
  FRIEND_TEST(VariantCallingTest,
     TestCallVariantAddAdjacentAlleleFractionsAtPositionSize3);
  FRIEND_TEST(VariantCallingTest,
              TestCallVariantAddAdjacentAlleleFractionsAtPositionSize0);
  FRIEND_TEST(VariantCallingTest, TestRefSitesFraction);
  FRIEND_TEST(VariantCallingTest, TestCallVariantNew);
  FRIEND_TEST(IndelAlleleFractionTest, IndelAlleleFractionTestCases);
  FRIEND_TEST(SplitIndelAlleleFractionTest, SplitIndelAlleleFractionTestCases);
  friend class VariantCallingTest;
};

}  // namespace multi_sample
}  // namespace deepvariant
}  // namespace genomics
}  // namespace learning

#endif  // LEARNING_GENOMICS_DEEPVARIANT_VARIANT_CALLING_MULTISAMPLE_H_
