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

#include "deepvariant/variant_calling_multisample.h"

#include <stdlib.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <optional>
#include <string>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

#include "deepvariant/allelecounter.h"
#include "deepvariant/deep_variant_call_struct.h"
#include "deepvariant/protos/deepvariant.pb.h"
#include "deepvariant/utils.h"
#include "deepvariant/variant_calling_utils.h"
#include "absl/algorithm/container.h"
#include "absl/container/btree_map.h"
#include "absl/container/flat_hash_map.h"
#include "absl/container/flat_hash_set.h"
#include "absl/container/node_hash_map.h"
#include "absl/log/check.h"
#include "absl/log/log.h"
#include "absl/status/status.h"
#include "absl/status/statusor.h"
#include "absl/strings/str_cat.h"
#include "absl/strings/string_view.h"
#include "absl/types/span.h"
#include "third_party/nucleus/io/range_struct.h"
#include "third_party/nucleus/io/variant_struct.h"
#include "third_party/nucleus/protos/variants.pb.h"
#include "third_party/nucleus/util/math.h"
#include "third_party/nucleus/util/utils.h"

namespace learning {
namespace genomics {
namespace deepvariant {
namespace multi_sample {

// Constants imported via using declarations in the header from
// variant_calling_utils. Only normal-sample-specific constants are defined
// here.

// Paired Normal Sample fields
const char* const kDPNormalFormatField = "NDP";
const char* const kADNormalFormatField = "NAD";
const char* const kVAFNormalFormatField = "NAF";

////////////////////////////////////////////////////////////////////////////////
//
// Code for creating non-reference Variant calls.
//
////////////////////////////////////////////////////////////////////////////////

// DeletionSize is now in variant_calling_utils.
using variant_calling_utils::DeletionSize;

// CalcRefBases is now in variant_calling_utils.
using variant_calling_utils::CalcRefBases;

bool CanKeepRejectedDeletion(absl::string_view ref_bases,
                             absl::Span<const Allele> alt_alleles,
                             absl::Span<const Allele> rejected_alleles) {
  if (alt_alleles.empty()) {
  // We don't have any alternate alleles, so used the provided ref_bases.
    return false;
  }

  const auto max_elt_main =
    std::max_element(alt_alleles.cbegin(), alt_alleles.cend(),
      [](const Allele& allele1, const Allele& allele2) {
        return DeletionSize(allele1) < DeletionSize(allele2);
      });

  const auto max_elt_rejected =
    std::max_element(rejected_alleles.cbegin(), rejected_alleles.cend(),
      [](const Allele& allele1, const Allele& allele2) {
      return DeletionSize(allele1) < DeletionSize(allele2);
      });

  // We should allow rejected deletions only if the main alleles have deletion
  // and the length of rejected deletion is within 3 bp of the main deletion.
  // This is because in some extreme cases the rejected deletion may be very
  // large and cause the haplotype labeler to run very slow.
  if (max_elt_rejected != rejected_alleles.cend()
      && max_elt_main->type() == AlleleType::DELETION
      && max_elt_rejected->type() == AlleleType::DELETION) {
    if (DeletionSize(*max_elt_rejected) - DeletionSize(*max_elt_main) > 3) {
      return false;
    }
  } else if (max_elt_rejected != rejected_alleles.cend()
             && max_elt_main->type() != AlleleType::DELETION
             && max_elt_rejected->type() == AlleleType::DELETION) {
    return false;
  }

  return true;
}


// Is allele a good alternative allele for a Variant proto?
//
// A good alt allele is one that is a substitution, insertion, or deletion,
// and satisfies our min count and min fraction requirements.
VariantCaller::AlleleRejectionAcceptance
VariantCaller::IsGoodAltAlleleWithReason(
    const Allele& allele, const int total_count,
    const bool apply_trio_coefficient) const {
  if (allele.type() == AlleleType::REFERENCE) {
    return AlleleRejectionAcceptance::REJECTED_REF;
  }

  if (allele.count() < min_count(allele)) {
    return AlleleRejectionAcceptance::REJECTED_LOW_SUPPORT;
  }

  if (allele.type() == AlleleType::SOFT_CLIP) {
    return AlleleRejectionAcceptance::REJECTED_OTHER;
  }

  if ((1.0 * allele.count()) / total_count <
      min_fraction(allele) *
          (apply_trio_coefficient ? options_.min_fraction_multiplier() : 1.0)) {
    return AlleleRejectionAcceptance::REJECTED_LOW_RATIO;
  }

  return VariantCaller::AlleleRejectionAcceptance::ACCEPTED;
}

bool IsAllelesTheSame(const Allele& allele1, const Allele& allele2) {
  return (allele1.bases() == allele2.bases() &&
          allele1.type() == allele2.type());
}

bool VariantCaller::AlleleFilter(
    const Allele& allele,
    absl::Span<const Allele> non_target_sample_alleles,
    const int target_samples_total_count,
    const int all_samples_total_count,
    absl::Span<const Allele> all_sample_alleles
    ) const {
  bool skip_high_af_allele_for_non_target = false;
  bool has_non_target_support = false;
  // Having a double for-loop seems inefficient. Can be room for improvement.
  for (const auto& non_target_sample_allele : non_target_sample_alleles) {
    if (!IsAllelesTheSame(allele, non_target_sample_allele)) continue;
    if (non_target_sample_allele.count() > 0) {
      has_non_target_support = true;
    }
    int non_target_total_count =
        all_samples_total_count - target_samples_total_count;
    float max_fraction_for_non_target_sample =
        non_target_sample_allele.type() == AlleleType::SUBSTITUTION
        ? options_.max_fraction_snps_for_non_target_sample()
        : options_.max_fraction_indels_for_non_target_sample();
    if (max_fraction_for_non_target_sample > 0 && non_target_total_count > 0 &&
        (1.0 * non_target_sample_allele.count() / non_target_total_count) >
            max_fraction_for_non_target_sample) {
      skip_high_af_allele_for_non_target = true;
      break;
    }
  }
  if (skip_high_af_allele_for_non_target) return false;

  AlleleRejectionAcceptance allele_acceptance =
      IsGoodAltAlleleWithReason(allele, target_samples_total_count, false);
  if (allele_acceptance == AlleleRejectionAcceptance::ACCEPTED) {
    return true;
  }
  if (allele_acceptance == AlleleRejectionAcceptance::REJECTED_LOW_RATIO ||
      allele_acceptance == AlleleRejectionAcceptance::REJECTED_LOW_SUPPORT) {
    if (options_.require_non_target_allele_for_multiplier() &&
        !has_non_target_support) {
      return false;
    }
    for (const auto& all_samples_allele : all_sample_alleles) {
      if (IsAllelesTheSame(allele, all_samples_allele) &&
          AlleleRejectionAcceptance::ACCEPTED ==
              IsGoodAltAlleleWithReason(all_samples_allele,
                                        all_samples_total_count,
                              true)) {
        return true;
      }  // if (Found good allele in other samples)
    }    // for (all alleles in all samples)
  }      // if (allele rejected)
  return false;
}

namespace {
  // Helper function to generate a map from read id to a vector of alt alleles
  // that are supported by each read.
absl::flat_hash_map<std::string, std::vector<AlleleAtPosition>>
CreateCombinedAllelesSupport(
    absl::Span<const AlleleCount> allele_counts_context,
    absl::string_view del_allele_ref_bases, int del_start, int del_len) {
  absl::flat_hash_map<std::string, std::vector<AlleleAtPosition>>
      read_to_alt_alleles;
  int found_alt_allele_overlapped_by_deletion = 0;
  bool overlapping_del_found = false;
  // Iterating over all positions starting at the del_start.
  for (const auto& allele_count : allele_counts_context) {
    int allele_pos = allele_count.position().position();
    if (allele_pos < del_start) {
      continue;
    }
    if (allele_pos >= del_start + del_len) {
      break;
    }
    // Iterate proto-map in deterministic sorted-by-read-id order.
    // Proto map iteration order is unspecified; the internal hashing may
    // differ across platforms and produces the SAME entries but in
    // different ORDER. Most downstream code is order-invariant, but the
    // `overlapping_del_found` early break is order-sensitive: if a
    // deletion read appears FIRST in iteration, the function returns no
    // support map; if it appears LATER (after some pushes), partial
    // pushes have already happened. Sorting by read_id removes this
    // platform-dependent variability.
    // Based on https://github.com/google/deepvariant/pull/1085
    // Credit: GitHub user @BenjaminDEMAILLE
    std::vector<std::pair<absl::string_view, const Allele*>> sorted_reads;
    sorted_reads.reserve(allele_count.read_alleles_size());
    for (const auto& [read_id, read_allele] : allele_count.read_alleles()) {
      sorted_reads.emplace_back(read_id, &read_allele);
    }
    std::sort(sorted_reads.begin(), sorted_reads.end(),
              [](const auto& a, const auto& b) { return a.first < b.first; });
    for (const auto& [read_id, read_allele_ptr] : sorted_reads) {
      const Allele& read_allele = *read_allele_ptr;
      // Skip alleles for the deletion itself.
      if (allele_pos == del_start &&
          read_allele.type() == AlleleType::DELETION &&
          read_allele.bases().size() == del_len) {
        continue;
      }
      // We cannot create complex variant if there are other deletions
      // overlapping our deletion.
      if (read_allele.type() == AlleleType::DELETION) {
        found_alt_allele_overlapped_by_deletion = 0;
        overlapping_del_found = true;
        break;
      }
      // We are only interested in cases where there is alt allele that
      // starts after the deletion start and ends before the deletion
      // end.
      if (allele_pos >= del_start &&
          read_allele.type() != AlleleType::REFERENCE) {
        found_alt_allele_overlapped_by_deletion++;
      }
      read_to_alt_alleles[read_id].push_back({.alt_bases = read_allele.bases(),
                                              .type = read_allele.type(),
                                              .position = allele_pos});
    }  // for sorted (read_id, read_allele)
  }  // for (allele_counts_context)
  if (found_alt_allele_overlapped_by_deletion < 1 || overlapping_del_found) {
    read_to_alt_alleles.clear();
  }
  return read_to_alt_alleles;
}
}  // namespace


// Helper function to generate a map of complex alleles to supporting reads.
// This function creates complex alleles by concatenating alt alleles that are
// supported by the same read. Results are returned as a map from complex
// allele to a vector of supporting reads. It is expected that all alt alleles
// are not deletions.
// Args:
//   read_to_alt_alleles: map from read id to a vector of alt alleles that are
//     supported by the read.
//   del_start: start position of the deletion.
//   del_len: length of the deletion.
//   del_allele_ref_bases: reference bases of the deletion.
absl::flat_hash_map<std::string, std::vector<std::string>>
CreateComplexAllelesSupport(
    const absl::flat_hash_map<std::string, std::vector<AlleleAtPosition>>&
        read_to_alt_alleles,
    int del_start, int del_len, absl::string_view del_allele_ref_bases) {
  absl::flat_hash_map<std::string, std::vector<std::string>>
      complex_allele_to_reads;
  // Iterating over all potential complex alleles supported by a read.
  for (const auto& [read_id, alt_alleles] : read_to_alt_alleles) {
    int start_pos = 0;
    // The set is used to check the uniqueness of complex alleles.
    absl::flat_hash_set<
        std::tuple<AlleleType, std::string>> complex_alleles_strings;
    std::string complex_allele;
    // Iterate over alt alleles for this read.
    for (const auto& allele : alt_alleles) {
      if (allele.type == AlleleType::UNSPECIFIED) {
        continue;
      }
      // Deletion alleles should not be passed to this function.
      CHECK_NE(allele.type, AlleleType::DELETION);
      const int relative_alt_allele_pos = allele.position - del_start;
      // Add leading ref bases.
      if (relative_alt_allele_pos > start_pos &&
          relative_alt_allele_pos <= del_len) {
        absl::StrAppend(&complex_allele,
                        del_allele_ref_bases.substr(
                            start_pos, relative_alt_allele_pos - start_pos));
        start_pos += relative_alt_allele_pos - start_pos;
      }
      // Add allele bases.
      absl::StrAppend(&complex_allele, allele.alt_bases);
      // Update the start_pos.
      if (allele.type != AlleleType::INSERTION) {
        start_pos = relative_alt_allele_pos + allele.alt_bases.size();
      } else {
        start_pos += 1;
      }
    }
    // Record the complex allele if it is not empty and it is not a duplicate.
    auto complex_allele_and_type = std::make_tuple(
        AlleleTypeFromAlt(del_allele_ref_bases, complex_allele),
        complex_allele);
    if (!complex_allele.empty() && start_pos <= del_len
        && !complex_alleles_strings.contains(complex_allele_and_type)) {
      // Add trailing ref bases.
      absl::StrAppend(&complex_allele,
                      del_allele_ref_bases.substr(start_pos));
      complex_allele_to_reads[complex_allele].push_back(read_id);
      complex_alleles_strings.insert(complex_allele_and_type);
    } else {
      // For now we drop sites where at least one of the complex alleles
      // couldn't be generated. In this case normal alleles will be used.
      return {};
    }
  }
  return complex_allele_to_reads;
}


void ReassignReadSupportForComplexAlleles(
    const absl::node_hash_map<std::string, AlleleCount>& original_allele_counts,
    absl::string_view target_sample,
    const absl::flat_hash_map<std::string, std::vector<std::string>>&
      complex_allele_to_reads,
    absl::string_view del_allele_ref_bases,
    absl::node_hash_map<std::string, AlleleCount>& allele_counts_mod) {
  bool alt_allels_were_modified = false;
  AlleleCount target_sample_allele_count_mod;
  auto it  = original_allele_counts.find(target_sample);
  CHECK(it != original_allele_counts.end());
  const AlleleCount& target_sample_allele_count = it->second;
  target_sample_allele_count_mod = target_sample_allele_count;
  int total_ref_count = 0;
  for (const auto& [complex_allele, reads] : complex_allele_to_reads) {
    alt_allels_were_modified = true;
    for (const auto& read_id : reads) {
      // TODO: With this check we loose supporting reads that start
      // after the deletion's starting position. This implementation doesn't
      // handle such cases. In the future we may want to add the functionality
      // that would allow to have two reads to support a complex allele.
      // Complex allele: ACGTCTATG
      //                 |||||||||
      // Read1:      ACTGACGT|||||
      // Read2:              CTATGATC
      // It is not a problem for long reads since it would be a rare case when
      // reads break in the middle of the complex allele. But, for short reads
      // it is a problem.
      if (!target_sample_allele_count_mod.read_alleles().contains(read_id))  {
        continue;
      }
      auto& read_allele =
          target_sample_allele_count_mod.mutable_read_alleles()->at(read_id);
      if (complex_allele == del_allele_ref_bases) {
        read_allele.set_type(AlleleType::REFERENCE);
        total_ref_count++;
      } else {
        read_allele.set_type(AlleleType::SUBSTITUTION);
      }
      read_allele.set_bases(complex_allele);
    }
  }
  target_sample_allele_count_mod.set_ref_supporting_read_count(total_ref_count);
  // Update allele counts for all samples. Currently we only update the target
  // sample.
  allele_counts_mod.clear();
  for (const auto& [sample, allele_count] : original_allele_counts) {
    if (sample == target_sample) {
      allele_counts_mod.insert({sample, target_sample_allele_count_mod});
    } else {
      allele_counts_mod.insert({sample, allele_count});
    }
  }
}

// Implementation of complex variant representation.
//
// This function is called when we have a deletion allele in the target sample.
// We need to check if there are other alleles that overlap with this deletion.
// If there are, we need to create a complex variant allele that is a
// concatenation of all the overlapping alleles. In this case complex allele is
// an allele that is created by concatenating all simple alleles that are
// overlapped by the deletion. Complex allele is a combination of SNP, REF,
// and INS.
// For example, if we have a deletion at position 10 and SNP 1 at position 10,
// and SNP 2 at position 12. And SNP 1 and SNP 2 are supported by the same set
// of reads.
//   Position 10 Allele 1: ATCG -> A (Deletion)
//   Position 10 Allele 2: A -> T    (SNP 1)
//   Position 12 Allele 3: C -> A    (SNP 2)
//
// This function will create a complex variant:
//   Position 10 Allele 1: ATCG -> A       (Deletion)
//   Position 10 Allele 2: ATCG -> TTAG    (SNP 1, 2)
SelectAltAllelesResult
  VariantCaller::SelectAltAllelesWithComplexVariant(
        const SelectAltAllelesWithComplexVariantInputOptions& options) const {
  SelectAltAllelesResult output_options;
  output_options.rejected_alleles = std::move(options.rejected_alleles);
  // Scan alt_alleles for deletion and create complex variant candidate if there
  // are other alleles overlapped with this deletion.
  std::vector<Allele>::const_iterator allele_with_del = std::find_if(
      options.alt_alleles.cbegin(), options.alt_alleles.cend(),
      [](const Allele& allele) {
        return allele.type() == AlleleType::DELETION; });
  if (allele_with_del == options.alt_alleles.cend()) {
    return {
      .alt_alleles = options.alt_alleles,
      .complex_variant_created = false,
      .ref_bases = "",
    };
  }

  auto it = allele_counters_per_sample_.find(target_sample_);
  CHECK(it != allele_counters_per_sample_.end());
  const std::vector<AlleleCount>& allele_counts_context = it->second->Counts();

  auto it_allele_count = options.allele_counts_by_sample.find(target_sample_);
  CHECK(it_allele_count != options.allele_counts_by_sample.end());
  const AlleleCount& target_sample_allele_count = it_allele_count->second;
  // Since there may be multiple deletions of different lengths we need to
  // set del_len to the largest one. This is done in CalcRefBases().
  output_options.ref_bases =
      CalcRefBases(target_sample_allele_count.ref_base(),
                   options.alt_alleles,
                   options.rejected_alleles);
  // If there are multiple deletions we take the largest one.
  int del_len = output_options.ref_bases.size();
  int del_start = target_sample_allele_count.position().position();

  absl::flat_hash_map<std::string, std::vector<AlleleAtPosition>>
      read_to_alt_alleles = CreateCombinedAllelesSupport(
          allele_counts_context, output_options.ref_bases,
          del_start,  // Starting position of the deletion allele.
          del_len);  // Length of the deletion allele. This will determine the
                     // length of the complex allele.
  if (read_to_alt_alleles.empty()) {
    output_options.complex_variant_created = false;
    output_options.ref_bases = "";
  } else {
    output_options.complex_variant_created = true;
  }

  absl::flat_hash_map<std::string, std::vector<std::string>>
      complex_allele_to_reads = CreateComplexAllelesSupport(
          read_to_alt_alleles, del_start, del_len, output_options.ref_bases);

  ReassignReadSupportForComplexAlleles(
      options.allele_counts_by_sample,
      target_sample_,
      complex_allele_to_reads,
      output_options.ref_bases,
      output_options.allele_counts_mod);

  // Call SelectAltAlleles one more time with the modified allele counts to run
  // newly created complex alleles through the filtering.
  SelectAltAllelesResult output_options_temp = SelectAltAlleles(
    {
      .allele_counts_by_sample = output_options.allele_counts_mod,
      .create_complex_alleles = false,
      .prev_deletion_end = 0,
    }
  );
  output_options.alt_alleles = std::move(output_options_temp).alt_alleles;
  return output_options;
}

// Select the subset of GoodAltAlleles from the alleles of allele_count at a
// single position.
//
// Returns the vector of allele objects from allele_count that satisfy
// IsGoodAltAllele().
SelectAltAllelesResult VariantCaller::SelectAltAlleles(
    const SelectAltAllelesInputOptions& options) const {
  // allele_counts.at will throw an exception if key is not found.
  // Absent target_sample is a critical error.
  auto it = options.allele_counts_by_sample.find(target_sample_);
  CHECK(it != options.allele_counts_by_sample.end());
  const AlleleCount& target_sample_allele_count = it->second;

  const std::vector<Allele> target_sample_alleles =
      SumAlleleCounts(target_sample_allele_count);
  const int target_samples_total_count =
      TotalAlleleCounts(target_sample_allele_count);

  // "Non-target" samples are referring to all the samples that are providing
  // supportive information. For example, in DeepTrio, they correspond to the
  // parent samples. In DeepSomatic tumor-normal calling, it would refer to the
  // normal sample.
  std::vector<AlleleCount> non_target_allele_counts;
  std::vector<Allele> all_sample_alleles_storage;
  std::vector<Allele> non_target_sample_alleles;
  int all_samples_total_count = target_samples_total_count;
  if (options.allele_counts_by_sample.size() > 1) {
    std::vector<AlleleCount> all_samples_allele_counts;
    all_samples_allele_counts.reserve(options.allele_counts_by_sample.size());
    non_target_allele_counts.reserve(options.allele_counts_by_sample.size() -
                                     1);
    for (const auto& allele_counts_entry : options.allele_counts_by_sample) {
      all_samples_allele_counts.push_back(allele_counts_entry.second);
      if (allele_counts_entry.first != target_sample_) {
        non_target_allele_counts.push_back(allele_counts_entry.second);
      }
    }
    all_sample_alleles_storage = SumAlleleCounts(all_samples_allele_counts);
    non_target_sample_alleles = SumAlleleCounts(non_target_allele_counts);
    all_samples_total_count = TotalAlleleCounts(all_samples_allele_counts);
  }
  absl::Span<const Allele> all_sample_alleles =
      options.allele_counts_by_sample.size() > 1 ? all_sample_alleles_storage
                                                 : target_sample_alleles;

  std::vector<Allele> target_sample_alt_alleles;
  std::vector<Allele> rejected_alleles;
  for (const auto& allele : target_sample_alleles) {
    if (AlleleFilter(
            allele,
            non_target_sample_alleles,
            target_samples_total_count,
            all_samples_total_count,
            all_sample_alleles)) {
      target_sample_alt_alleles.push_back(allele);
    } else {
      // Allele did not pass the filter. Store it as a rejected allele.
      if (options.use_rejected_alleles) {
        rejected_alleles.push_back(allele);
      }
    }
  }  // for (alleles in target samples)

  if (options.create_complex_alleles &&
      options.prev_deletion_end <=
      target_sample_allele_count.position().position()) {
    return SelectAltAllelesWithComplexVariant(
        {
          .allele_counts_by_sample = options.allele_counts_by_sample,
          .alt_alleles = std::move(target_sample_alt_alleles),
          .rejected_alleles = std::move(rejected_alleles),
        });
  } else {
    return {
        .alt_alleles = std::move(target_sample_alt_alleles),
        .complex_variant_created = false,
        .ref_bases = "",
        .non_target_sample_alleles = std::move(non_target_sample_alleles),
        .non_target_allele_counts = std::move(non_target_allele_counts),
        .rejected_alleles = std::move(rejected_alleles),
    };
  }
}

// AddGenotypes is now in variant_calling_utils.
using variant_calling_utils::AddGenotypes;

// BuildAlleleMap is now in variant_calling_utils.
using variant_calling_utils::BuildAlleleMap;

// AddReadDepths is now in variant_calling_utils.
using variant_calling_utils::AddReadDepths;
using variant_calling_utils::SetStructInfoField;

// Constructs an allele map with alleles that are ordered using a matched
// tumor allele map. Only alleles found in the matched tumor will be output.
AlleleMap BuildMatchedNormalAlleleMap(
    absl::Span<const Allele> normal_allele_count, absl::string_view ref_bases,
    const AlleleMap& allele_map) {
  const AlleleMap normal_allele_map =
      BuildAlleleMap(normal_allele_count, ref_bases, /*skip_ref_allele=*/true,
                     /*use_raw_multibase_subs=*/true);

  AlleleMap normal_allele_map_ordered;
  bool found_normal_match;

  // TODO: remove double-loop in favor of a map lookup.
  for (const auto& [tumor_alt_allele, tumor_allele_bases] : allele_map) {
    found_normal_match = false;
    for (const auto& [normal_alt_allele, normal_allele_bases] :
          normal_allele_map) {
      if (IsAllelesTheSame(tumor_alt_allele, normal_alt_allele)) {
        found_normal_match = true;
        normal_allele_map_ordered[normal_alt_allele] = normal_allele_bases;
        break;
      }
    }
    if (!found_normal_match) {
      Allele empty_normal_allele;
      // Set the allele type and bases, but not count.
      empty_normal_allele.set_type(tumor_alt_allele.type());
      empty_normal_allele.set_bases(tumor_alt_allele.bases());
      normal_allele_map_ordered[empty_normal_allele] = tumor_allele_bases;
    }
  }
  return normal_allele_map_ordered;
}

// Adds the NDP, NAD, and NAF fields to the tumor sample VariantCall.
// NDP: the total number of observed reads at this site (in normal)
// NAD: the number of reads supporting each of our ref and alt alleles.
// NAF: the allele fraction of the variants (only including alt alleles).
// These are calculated from the provided allele_count information. The
// allele_map is needed to map between the Variant reference and alternate_bases
// and the Alleles used in allele_count.
void AddNormalReadDepths(const AlleleCount& allele_count,
                         const AlleleMap& allele_map,
                         nucleus::VariantStruct* variant) {
  // Set the NDP to the total good reads seen at this position.
  nucleus::VariantCallStruct* call = &variant->calls[0];

  int dp = TotalAlleleCounts(allele_count);
  SetStructInfoField(kDPNormalFormatField, dp, call);

  // Build up AD and VAF.
  std::vector<int> ad;
  std::vector<double> vaf;
  ad.push_back(allele_count.ref_supporting_read_count());

  absl::btree_map<absl::string_view, const Allele*> alt_to_alleles;
  for (const auto& [allele, alt_bases] : allele_map) {
    alt_to_alleles[alt_bases] = &allele;
  }

  for (const std::string& alt : variant->alternate_bases) {
    const auto it = alt_to_alleles.find(alt);
    CHECK(it != alt_to_alleles.end())
        << "Internal error: could not find alt " << alt
        << " in normal allele map.";
    const Allele& allele = *it->second;
    ad.push_back(allele.count());
    if (dp > 0) {
      vaf.push_back(1.0 * allele.count() / dp);
    } else {
      vaf.push_back(0.0);
    }
  }
  SetStructInfoField(kADNormalFormatField, ad, call);
  SetStructInfoField(kVAFNormalFormatField, vaf, call);
}

// Returns true if the current site should be emitted, even if it's a reference
// site. This function is used to return reference site samples if the
// member variable fraction_reference_sites_to_emit >= 0.0 by pulling draws
// from a random number and returning true if the number <= the threshold.
bool VariantCaller::KeepReferenceSite() const {
  return options_.fraction_reference_sites_to_emit() > 0.0 && sampler_.Keep();
}

template <class T>
std::vector<T> VariantCaller::AlleleCountsGenerator(
    std::optional<T> (VariantCaller::*F)(
        const absl::node_hash_map<std::string,
        AlleleCount>&,
        std::vector<AlleleCount>::const_iterator*,
        int& skip_next_count_param,
        int& prev_deletion_end_param) const) const {
  // Initialize a vector of iterators - one iterator per sample.
  absl::node_hash_map<std::string, std::vector<AlleleCount>::const_iterator>
      allele_counter_iterators;
  absl::node_hash_map<std::string, AlleleCount> allele_counts_per_sample;
  struct SampleCursor {
    const std::string* sample_name;
    std::vector<AlleleCount>::const_iterator* it_ptr;
    std::vector<AlleleCount>::const_iterator end_it;
    AlleleCount* count_ptr;
  };
  std::vector<SampleCursor> cursors;
  cursors.reserve(allele_counters_per_sample_.size());
  for (const auto& [sample, allele_counter] : allele_counters_per_sample_) {
    auto& it = allele_counter_iterators[sample];
    it = allele_counter->Counts().begin();
    cursors.push_back({.sample_name = &sample,
                       .it_ptr = &it,
                       .end_it = allele_counter->Counts().end(),
                       .count_ptr = &allele_counts_per_sample[sample]});
  }
  const std::vector<AlleleCount>& target_sample_allele_counts =
      allele_counters_per_sample_.at(target_sample_)->Counts();
  auto& target_it = allele_counter_iterators[target_sample_];
  const auto target_end = target_sample_allele_counts.end();

  std::vector<T> items;

  // Iterate through AlleleCount objects for each position, moving iterators
  // for each sample simultaneously.
  int skip_next_count = 0;
  int prev_deletion_end = 0;
  while (target_it != target_end) {
    // Calling CallVariant for one position. allele_counts_per_sample contains
    // AlleleCount object for this position for each sample.
    if (skip_next_count > 0) {
      skip_next_count--;
    } else {
      const AlleleCount& target_ac = *target_it;
      if (nucleus::AreCanonicalBases(target_ac.ref_base()) &&
          (!target_ac.read_alleles().empty() ||
           options_.fraction_reference_sites_to_emit() > 0.0)) {
        for (SampleCursor& cursor : cursors) {
          if (*cursor.it_ptr != cursor.end_it) {
            *cursor.count_ptr = **cursor.it_ptr;
          } else if (cursor.count_ptr != nullptr) {
            allele_counts_per_sample.erase(*cursor.sample_name);
            cursor.count_ptr = nullptr;
          }
        }
        std::optional<T> item = (this->*F)(allele_counts_per_sample, &target_it,
                                           skip_next_count, prev_deletion_end);
        if (item) {
          items.push_back(std::move(*item));
        }
      }
    }

    // Increment all iterators.
    for (const SampleCursor& cursor : cursors) {
      if (*cursor.it_ptr != cursor.end_it) {
        ++(*cursor.it_ptr);
      }
    }
  }
  return items;
}

std::vector<DeepVariantCallStruct> VariantCaller::CallsFromAlleleCounts(
    const std::unordered_map<std::string, AlleleCounter*>& allele_counters,
    std::string target_sample, std::string target_role) {
  this->allele_counters_per_sample_ = allele_counters;
  this->target_sample_ = std::move(target_sample);
  this->target_role_ = std::move(target_role);

  // Get Allele counts for the target sample
  auto it = allele_counters.find(this->target_sample_);
  if (it == allele_counters.end()) {
    LOG(FATAL)
        << "allele_counters collection does not contain target sample!";
  }
  // Merge methylated supporting reads in the negative strand
  // (Pacbio 5mC specific)
  if (options_.enable_methylation_calling() ||
      options_.enable_methylation_aware_phasing()) {
    MergeMethylatedAlleleCounts(allele_counters_per_sample_);
  }
  return AlleleCountsGenerator<DeepVariantCallStruct>(
      &VariantCaller::CallVariant);
}

std::vector<int> VariantCaller::CallPositionsFromAlleleCounts(
    const std::unordered_map<std::string, AlleleCounter*>& allele_counters,
    std::string target_sample, std::string target_role) {
  this->allele_counters_per_sample_ = allele_counters;
  this->target_sample_ = std::move(target_sample);
  this->target_role_ = std::move(target_role);
  // Get Allele counts for the target sample
  auto it = allele_counters.find(this->target_sample_);
  if (it == allele_counters.end()) {
    LOG(FATAL)
        << "allele_counters collection does not contain target sample!";
  }
  return AlleleCountsGenerator<int>(&VariantCaller::CallVariantPosition);
}

std::optional<int> VariantCaller::CallVariantPosition(
    const absl::node_hash_map<std::string, AlleleCount>&
        allele_counts_by_sample,
    std::vector<AlleleCount>::const_iterator*
        target_sample_allele_count_iterator,
    int& skip_next_count,
    int& prev_deletion_end) const {
  // allele_counts.at will throw an exception if key is not found.
  // Absent target_sample is a critical error.
  const AlleleCount& target_sample_allele_count =
      allele_counts_by_sample.at(target_sample_);
  if (!nucleus::AreCanonicalBases(target_sample_allele_count.ref_base())) {
    // We don't emit calls at any site in the genome that isn't one of the
    // canonical DNA bases (one of A, C, G, or T).
    return std::nullopt;
  }
  SelectAltAllelesResult output_options = SelectAltAlleles(
      {
      .allele_counts_by_sample = allele_counts_by_sample,
      .create_complex_alleles = false,
      .prev_deletion_end = prev_deletion_end,
    });

  // Include reference site as candidate for methylation-aware phasing if it is
  // methylated.
  // However, if the methylated reference site is in X or Y chromosome,
  // we do not include it as a candidate.
  bool has_methylation = false;
  std::string chrom(target_sample_allele_count.position().reference_name());
  if (options_.enable_methylation_aware_phasing() &&
      IsReferenceSite(target_sample_allele_count) &&
      !IsExcludedMethylationContig(chrom)) {
    // Count methylated reads in reference sites
    for (const auto& read_entry : target_sample_allele_count.read_alleles()) {
      const Allele& allele = read_entry.second;
      if (allele.is_methylated()) {
        has_methylation = true;
        break;
      }
    }
  }

  if (!KeepReferenceSite() && output_options.alt_alleles.empty() &&
      !has_methylation) {
    return std::nullopt;
  }

  return target_sample_allele_count.position().position();
}

std::optional<DeepVariantCallStruct> VariantCaller::CallVariant(
    const absl::node_hash_map<std::string, AlleleCount>&
        allele_counts_per_sample,
    std::vector<AlleleCount>::const_iterator*
        target_sample_allele_count_iterator,
    int& skip_next_count, int& prev_deletion_end) const {
  // allele_counts.at will throw an exception if key is not found.
  // Absent target_sample is a critical error.
  const AlleleCount& target_sample_allele_count =
      allele_counts_per_sample.at(target_sample_);
  if (!nucleus::AreCanonicalBases(target_sample_allele_count.ref_base())) {
    // We don't emit calls at any site in the genome that isn't one of the
    // canonical DNA bases (one of A, C, G, or T).
    return std::nullopt;
  }

  SelectAltAllelesResult output_options = SelectAltAlleles(
      {
      .allele_counts_by_sample = allele_counts_per_sample,
      .create_complex_alleles = options_.create_complex_alleles(),
      .prev_deletion_end = prev_deletion_end,
      .use_rejected_alleles = options_.use_rejected_alleles(),
    });
  std::string ref_bases = output_options.ref_bases;
  bool complex_variant_created = output_options.complex_variant_created;

  // Determine if site is a methylated reference site based on read support
  // Exclude methylated reference sites in X or Y chromosomes from being
  // candidates for methylation-aware phasing.
  bool has_methylation = false;
  bool ref_only_site = false;
  int total_reads = target_sample_allele_count.ref_supporting_read_count();
  std::string chrom(target_sample_allele_count.position().reference_name());
  if (output_options.alt_alleles.empty() &&
      !IsExcludedMethylationContig(chrom)) {
    ref_only_site = true;
    int methyl_reads = 0;
    for (const auto& read_entry : target_sample_allele_count.read_alleles()) {
      const Allele& allele = read_entry.second;
      // Check if the allele is a reference base
      if (allele.is_methylated()) {
        methyl_reads++;
      }
    }

    // Total reads is 0 for ref sites that are unmethylated
    // Check for total_reads > 0 to avoid division by 0
    if (total_reads > 0 &&
        static_cast<double>(methyl_reads) / total_reads > 0) {
      has_methylation = true;
    }
  }
  if (output_options.alt_alleles.empty() && !KeepReferenceSite()
      && !has_methylation) {
    return std::nullopt;
  }

  // Creates a non-reference VariantStruct based on the information in
  // allele_count and alt_alleles. This variant starts at the position of
  // allele_count with the same reference_name. The reference_bases are
  // calculated based on the alt_alleles, which are also set appropriately for
  // the variant. For convenience, the alt_alleles are sorted. Also adds a
  // single VariantCallStruct to the VariantStruct, with sample_name and
  // uncalled diploid genotypes.
  DeepVariantCallStruct call;
  nucleus::VariantStruct& variant = call.variant;
  variant.quality = 0.0;
  variant.reference_name =
      target_sample_allele_count.position().reference_name();
  variant.start = target_sample_allele_count.position().position();
  if (!CanKeepRejectedDeletion(target_sample_allele_count.ref_base(),
                              output_options.alt_alleles,
                              output_options.rejected_alleles)) {
    output_options.rejected_alleles.clear();
  }
  // ref_bases are calculated by SelectAltAlleles only for complex variants.
  // Otherwise it is calculated here.
  if (ref_bases.empty()) {
    ref_bases =
        CalcRefBases(target_sample_allele_count.ref_base(),
                     output_options.alt_alleles,
                     output_options.rejected_alleles);
  }
  variant.reference_bases = ref_bases;
  variant.end = variant.start + ref_bases.size();
  // Change the end position of the variant if there is a deletion allele.
  for (const auto& allele : output_options.alt_alleles) {
    if (allele.type() == AlleleType::DELETION) {
      prev_deletion_end = variant.start + ref_bases.size();
      break;
    }
  }
  AddGenotypes(options_.sample_name(), {-1, -1}, &variant);

  // Compute the map from read alleles to the alleles we'll use in our Variant.
  // Add the alternate alleles from our allele_map to the variant.
  const AlleleMap allele_map =
      BuildAlleleMap(output_options.alt_alleles, ref_bases,
                     /*skip_ref_allele=*/false,
                     /*use_raw_multibase_subs=*/true);
  const AlleleMap allele_map_rejected =
      BuildAlleleMap(output_options.rejected_alleles, ref_bases,
                     /*skip_ref_allele=*/true,
                     /*use_raw_multibase_subs=*/true);

  // Skip next skip_next_count allele counts if comexple variant was processed.
  if (ref_bases.size() > 1 && allele_map.size() > 1 &&
        complex_variant_created) {
    skip_next_count = ref_bases.size() - 1;
  }

  for (const auto& elt : allele_map) {
    variant.alternate_bases.push_back(elt.second);
  }
  for (const auto& elt : allele_map_rejected) {
    variant.alternate_bases_rejected.push_back(elt.second);
  }

  // If we don't have any alt_alleles, we are generating a reference site so
  // add in the kNoAltAllele.
  if (output_options.alt_alleles.empty()) {
    variant.alternate_bases.push_back(kNoAltAllele);
  }
  std::sort(variant.alternate_bases.begin(), variant.alternate_bases.end());

  AddReadDepths(target_sample_allele_count, allele_map, ref_bases, &variant);
  if (target_role_ == "tumor" &&
      !output_options.non_target_allele_counts.empty()) {
    // This logic handles adding NDP, NAD, and NAF to the tumor variant.
    // An allele map for the normal sample is constructed, based on the
    // tumor alleles.
    AlleleMap matched_normal_allele_map = BuildMatchedNormalAlleleMap(
        output_options.non_target_sample_alleles, ref_bases, allele_map);

    if (!matched_normal_allele_map.empty()) {
    // Filter and reorder the normal allele map to only contain the same
    // alleles as the tumor allele map.
    AddNormalReadDepths(output_options.non_target_allele_counts.at(0),
                        matched_normal_allele_map, &variant);
    }
  }

  // Add methylation information ( methylation fraction (MF) and methylation
  // depth (MD) ) to the INFO field of each call.
  ComputeMethylationStats(target_sample_allele_count, allele_map, &variant);

  if (output_options.complex_variant_created) {
    // TODO: Add logic to add supporting reads for rejected alleles
    // for complex variants.
    AddSupportingReads(output_options.allele_counts_mod, allele_map,
                      target_sample_, &call);
  } else {
    AddSupportingReads(allele_counts_per_sample, allele_map,
                      target_sample_, &call);
    if (options_.use_rejected_alleles()) {
      AddSupportingReadsForRejectedAlleles(allele_counts_per_sample,
                        allele_map_rejected, target_sample_, &call);
    }
  }
  if (options_.small_model_vaf_context_window_size() > 0) {
    AddAdjacentAlleleFractionsAtPosition(
        options_.small_model_vaf_context_window_size(),
        *target_sample_allele_count_iterator,
        &call);
  }

  return std::make_optional(std::move(call));
}

AlleleMap::const_iterator FindAllele(const Allele& allele,
                                     const AlleleMap& allele_map) {
  for (auto it = allele_map.begin(); it != allele_map.end(); it++) {
    if (IsAllelesTheSame(it->first, allele)) {
      return it;
    }
  }
  return allele_map.end();
}

void VariantCaller::AddSupportingReads(
    const absl::node_hash_map<std::string, AlleleCount>& allele_counts,
    const AlleleMap& allele_map, absl::string_view target_sample,
    DeepVariantCallStruct* call) const {
  // Iterate over each read in the allele_count, and add its name to the
  // supporting reads of for the Variant allele it supports.
  const std::string unknown_allele = kSupportingUncalledAllele;
  absl::flat_hash_map<std::string, absl::flat_hash_set<absl::string_view>>
      alt_allele_support;
  absl::flat_hash_set<absl::string_view> ref_support;
  for (const auto& allele_counts_entry : allele_counts) {
    const std::string& sample_name = allele_counts_entry.first;
    const AlleleCount& allele_count = allele_counts_entry.second;
    for (const auto& read_name_allele : allele_count.read_alleles()) {
      const std::string& read_name = read_name_allele.first;
      const Allele& allele = read_name_allele.second;

      // Skip reference supporting reads, as they aren't included in the
      // supporting reads for alternate alleles.
      if (allele.type() != AlleleType::REFERENCE) {
        auto it = FindAllele(allele, allele_map);
        const std::string& supported_allele =
            it == allele_map.end() ? unknown_allele : it->second;
        // allele_support stays deduplicated by read_name across samples, so
        // phasing and read-name-only consumers never see a read ID twice.
        // allele_support_ext gets one entry per (sample_name, read_name), which
        // is unique by construction, so per-sample consumers (such as the small
        // model) keep full support when samples share QNAMEs.
        if (alt_allele_support[supported_allele].insert(read_name).second) {
          call->allele_support[supported_allele].push_back(read_name);
        }

        ReadSupportStruct read_info;
        read_info.read_name = read_name;
        read_info.is_low_quality = allele.is_low_quality();
        read_info.mapping_quality = allele.mapping_quality();
        read_info.average_base_quality = allele.avg_base_quality();
        read_info.is_reverse_strand = allele.is_reverse_strand();
        read_info.sample_name = sample_name;
        read_info.is_methylated = allele.is_methylated();
        read_info.methylation_level = allele.methylation_level();
        call->allele_support_ext[supported_allele].push_back(
            std::move(read_info));
      } else {
        if (ref_support.insert(read_name).second) {
          call->ref_support.push_back(read_name);
        }

        ReadSupportStruct read_info;
        read_info.read_name = read_name;
        read_info.is_low_quality = allele.is_low_quality();
        read_info.mapping_quality = allele.mapping_quality();
        read_info.average_base_quality = allele.avg_base_quality();
        read_info.is_reverse_strand = allele.is_reverse_strand();
        read_info.sample_name = sample_name;
        read_info.is_methylated = allele.is_methylated();
        read_info.methylation_level = allele.methylation_level();
        call->ref_support_ext.push_back(std::move(read_info));
      }
    }
  }
}

// This function is almost exact copy of AddSupportingReads, but it adds
// rejected alleles to a different field in DeepVariantCallStruct.
void VariantCaller::AddSupportingReadsForRejectedAlleles(
    const absl::node_hash_map<std::string, AlleleCount>& allele_counts,
    const AlleleMap& allele_map, absl::string_view target_sample,
    DeepVariantCallStruct* call) const {
  // Iterate over each read in the allele_count, and add its name to the
  // supporting reads of for the Variant allele it supports.
  const std::string unknown_allele = kSupportingUncalledAllele;
  absl::flat_hash_map<std::string, absl::flat_hash_set<std::string>>
      alt_allele_support;
  for (const auto& [sample_name, allele_count] : allele_counts) {
    for (const auto& [read_name, allele] : allele_count.read_alleles()) {
      // Skip reference supporting reads, as they aren't included in the
      // supporting reads for alternate alleles.
      if (allele.type() != AlleleType::REFERENCE) {
        auto it = FindAllele(allele, allele_map);
        const std::string& supported_allele =
            it == allele_map.end() ? unknown_allele : it->second;
        // Check that this read does not exist in supports already. It may
        // happen if candidate is created from multiple samples and read with
        // the same id exists in multiple samples. Multiple problems may arise
        // from this: number of supporting reads is calculated incorrectly,
        // phasing may not work due to loops in the graph caused by multiple
        // reads with the same id supporting the same allele.
        auto [new_item, is_inserted] =
            alt_allele_support[supported_allele].insert(read_name);
        if (!is_inserted) continue;
        call->rejected_allele_support[supported_allele].push_back(read_name);
      }
    }
  }
}

void VariantCaller::AddAdjacentAlleleFractionsAtPosition(
    const int window_size,
    std::vector<AlleleCount>::const_iterator
        target_sample_allele_count_iterator,
    DeepVariantCallStruct* call) const {
  const std::vector<AlleleCount>& target_sample_allele_counts =
      allele_counters_per_sample_.at(target_sample_)->Counts();
  int index = std::distance(target_sample_allele_counts.begin(),
                            target_sample_allele_count_iterator);
  int half_window_size = window_size / 2;
  int start = std::min(index, half_window_size);
  int end = std::min((int)target_sample_allele_counts.size() - index,
                     half_window_size + 1);
  for (auto it = target_sample_allele_count_iterator - start;
       it != target_sample_allele_count_iterator + end; ++it) {
    const AlleleCount& context_allele_count = *it;
    int depth = context_allele_count.ref_supporting_read_count() +
                context_allele_count.read_alleles_size();
    int vaf = 0;
    if (depth > 0) {
      vaf = (100 * context_allele_count.read_alleles_size()) / depth;
    }
    call->allele_frequency_at_position[context_allele_count.position()
                                           .position()] = vaf;
  }
}

// Merges methylation information from G reference sites to preceding C sites.
//
// In PacBio sequencing, 5mC methylation is typically observed on the forward
// strand as methylated G positions. Biologically, however, methylation is
// interpreted as occurring on the preceding C base (i.e., CpG sites). This
// function scans allele counts across samples to find G reference sites with
// methylated reads, and transfers the methylation signal to the adjacent
// preceding C site (either reference or alt).
//
// For each G site with methylated reads:
// - It checks if the immediately preceding site is a C (ref or alt).
// - If found, and if the same read is present at the C site, the methylation
//   (level and flag) is transferred from the G to the C.
// - The G site has its methylation info cleared.
//
// Args:
//   allele_counters: A map from sample name to the corresponding AlleleCounter.
//                    These contain allele-level support information for reads.
void VariantCaller::MergeMethylatedAlleleCounts(
    const std::unordered_map<std::string, AlleleCounter*>& allele_counters)
    const {
  for (const auto& sample_entry : allele_counters) {
    AlleleCounter* allele_counter = sample_entry.second;
    auto& allele_counts = allele_counter->MutableCounts();

    for (size_t i = 1; i < allele_counts.size(); ++i) {
      auto& allele_count = allele_counts[i];
      if (allele_count.ref_base()[0] != 'G') continue;

      auto& prev_allele_count = allele_counts[i - 1];

      if (!IsAdjacent(prev_allele_count, allele_count)) continue;
      if (!HasCRefOrAlt(prev_allele_count)) continue;

      auto methylated_reads = ExtractAndClearGSiteMethylation(allele_count);

      TransferMethylationToPrevC(prev_allele_count, methylated_reads);
    }
  }
}

// Returns true if the previous site is immediately before the current site in
// the genome.
//
// Args:
//   prev: The AlleleCount object for the previous site.
//   curr: The AlleleCount object for the current site.
//
// Returns:
//   True if the previous site is immediately before the current site,
//   otherwise returns false.
bool VariantCaller::IsAdjacent(const AlleleCount& prev,
                               const AlleleCount& curr) const {
  return prev.position().position() == curr.position().position() - 1;
}

// Checks if the given site has a C reference base or a C alternative allele.
//
// Args:
//   allele_count: The AlleleCount object for the site being evaluated.
//
// Returns:
//   True if the site has a C reference base or any alternate allele with
//   base 'C', otherwise returns false.
bool VariantCaller::HasCRefOrAlt(const AlleleCount& allele_count) const {
  if (allele_count.ref_base()[0] == 'C') return true;
  for (const auto& sample_alleles : allele_count.sample_alleles()) {
    for (const auto& alt : sample_alleles.second.alleles()) {
      if (alt.bases().length() == 1 && alt.bases()[0] == 'C') {
        return true;
      }
    }
  }
  return false;
}

// Extracts and clears methylation information from a G reference site.
//
// This function scans the alleles in the given `g_site` (typically a G
// reference site)
// and identifies reads that are both methylated and support a G allele.
// For each such read, it collects the read name, the methylation level, and the
// original `is_methylated` boolean flag into a tuple.
//
// It then clears the methylation flags and levels on those alleles in-place
// (i.e., sets `is_methylated = false` and `methylation_level = 0`), so that
// methylation can be transferred downstream to the correct C site.
//
// Args:
//   g_site: The AlleleCount object corresponding to the G reference base.
//
// Returns:
//   A vector of (read_key, methylation_level, is_methylated) tuples for each
//   read
//   with G base methylation.
std::vector<std::tuple<std::string, int32_t, bool>>
VariantCaller::ExtractAndClearGSiteMethylation(AlleleCount& g_site) const {
  std::vector<std::tuple<std::string, int32_t, bool>> methylated_reads;

  for (auto& [read_key, allele] : *g_site.mutable_read_alleles()) {
    const bool has_methylation = allele.methylation_level() > 0;

    if (has_methylation && allele.bases() == "G") {
      methylated_reads.emplace_back(
          read_key,
          allele.methylation_level(),
          allele.is_methylated()
      );

      // Clear both fields on the G site
      allele.set_is_methylated(false);
      allele.set_methylation_level(0);
    }
  }

  return methylated_reads;
}

// Transfers methylation marks from a G reference site to a preceding C site
// (either reference or alt) within the same sample's AlleleCount data.
//
// The function expects:
// - A G reference site (`g_site`) where some alleles are marked as methylated.
// - A preceding site (`prev_site`) one base before the G site, with a
//   reference or alt allele of 'C'.
// - A list of (read_key, methylation_level) pairs for reads supporting the
//   methylated G.
//
// For each read in the list, if the read also supports a 'C' allele (ref or
// alt) at `prev_site`, the function sets `is_methylated = true` and copies
// the methylation level.
//
// Args:
//   prev_site: The AlleleCount for the base immediately before the G site.
//   methylated_reads: A list of (read_key, methylation_level) pairs extracted
//   from the G site.  The third element of the tuple is a boolean indicating
//   whether the read was marked as methylated.
void VariantCaller::TransferMethylationToPrevC(
    AlleleCount& prev_allele_count,
    absl::Span<const std::tuple<std::string, int32_t, bool>> methylated_reads)
    const {
  for (const auto& [read_key, methylation_level, was_methylated] :
       methylated_reads) {
    auto it = prev_allele_count.mutable_read_alleles()->find(read_key);
    if (it != prev_allele_count.mutable_read_alleles()->end()) {
      auto& prev_allele = it->second;

      if (prev_allele.bases() == "C") {
        prev_allele.set_is_methylated(was_methylated);
        prev_allele.set_methylation_level(methylation_level);
      }
    }
  }
}

bool VariantCaller::IsReferenceSite(const AlleleCount& allele_count) const {
  const absl::string_view ref_base = allele_count.ref_base();

  for (const auto& sample_entry : allele_count.sample_alleles()) {
    for (const auto& allele : sample_entry.second.alleles()) {
      if (allele.bases() != ref_base) {
        return false;
      }
    }
  }
  return true;
}

// Helper function to check if the chromosome is X or Y to exclude from
// methylation-aware phasing. Remove chr prefix if present.
bool VariantCaller::IsExcludedMethylationContig(absl::string_view chrom) const {
  // Check if this chromosome is in the excluded list
  return std::find(options_.exclude_contigs_for_methylation_phasing().begin(),
                   options_.exclude_contigs_for_methylation_phasing().end(),
                   chrom) !=
         options_.exclude_contigs_for_methylation_phasing().end();
}

// Helper function to compute both methylation fraction and methylation depth
// Computes the methylation statistics for reference and alternate alleles.
//
// This function calculates:
// - Methylation Fraction (MF): The fraction of methylated reads for each
//   allele.
// - Methylation Depth (MD): The count of methylated reads for each allele.
//
// Low-quality reads (as determined by `allele.is_low_quality()`) are
// excluded from both calculations.
//
// @param allele_count The AlleleCount object containing read-level information.
// @param allele_map   A mapping from observed alleles to their corresponding
//                     alternate bases.
//
// @return A pair of vectors:
// - The first MF vector contains the methylation fractions for each allele.
// - The second MD vector contains the methylation depths for each allele.
//
// The vectors are guaranteed to be the same size, with each element
// corresponding to a unique allele.
// Computes and adds methylation fraction (MF) and methylation depth (MD)
// to the INFO field of the variant for a single target sample.
void VariantCaller::ComputeMethylationStats(
    const AlleleCount& target_sample_allele_count, const AlleleMap& allele_map,
    nucleus::VariantStruct* variant) const {
  // Ensure variant is not null
  CHECK(variant != nullptr);

  // Compute statistics for REF allele and check if any read is methylated.
  bool any_methylated = false;
  int ref_methylated_count = 0, ref_total_count = 0;
  for (const auto& [read_name, allele] :
       target_sample_allele_count.read_alleles()) {
    if (!allele.is_low_quality()) {
      if (allele.is_methylated()) {
        any_methylated = true;
      }
      if (allele.type() == AlleleType::REFERENCE) {
        ++ref_total_count;
        if (allele.is_methylated()) {
          ++ref_methylated_count;
        }
      }
    }
  }
  if (!any_methylated) {
    return;
  }

  std::vector<double> mf_values;
  std::vector<int> md_values;

  mf_values.push_back(
      ref_total_count > 0
          ? static_cast<double>(ref_methylated_count) / ref_total_count
          : 0.0);
  md_values.push_back(ref_methylated_count);

  // Compute statistics for ALT alleles
  for (const auto& [alt_allele, alt_bases] : allele_map) {
    int alt_methylated_count = 0, alt_total_count = 0;

    for (const auto& [read_name, read_allele] :
         target_sample_allele_count.read_alleles()) {
      auto it = FindAllele(read_allele, allele_map);
      if (it != allele_map.end() && it->second == alt_bases &&
          !read_allele.is_low_quality()) {
        ++alt_total_count;
        if (read_allele.is_methylated()) {
          ++alt_methylated_count;
        }
      }
    }

    mf_values.push_back(
        alt_total_count > 0
            ? static_cast<double>(alt_methylated_count) / alt_total_count
            : 0.0);
    md_values.push_back(alt_methylated_count);
  }

  // Only add MF and MD field if at least one value is > 0
  bool has_nonzero_mf = std::any_of(
      mf_values.begin(), mf_values.end(), [](double mf) { return mf > 0.0; });

  if (has_nonzero_mf) {
    SetStructInfoField(kMFFormatField, mf_values, &variant->calls[0]);
    SetStructInfoField(kMDFormatField, md_values, &variant->calls[0]);
  }
}

////////////////////////////////////////////////////////////////////////////////
//
// Code for creating gVCF reference blocks directly from AlleleCounter.
//
////////////////////////////////////////////////////////////////////////////////

namespace {

// Heuristic parameters for pre-sizing the output gVCF block vector.
constexpr size_t kMinInitialGvcfCapacity = 16;
constexpr size_t kEstimatedBasesPerGvcfBlock = 32;

// Classification of single-byte reference bases during gVCF computation.
enum class RefBaseClass : uint8_t {
  kInvalid = 0,
  kCanonical = 1,
  kAmbiguousIupac = 2,
};

constexpr std::array<RefBaseClass, 256> MakeRefBaseLookup() {
  std::array<RefBaseClass, 256> table{};
  for (unsigned char c : {'A', 'C', 'G', 'T'}) {
    table[c] = RefBaseClass::kCanonical;
  }
  for (unsigned char c :
       {'R', 'Y', 'S', 'W', 'K', 'M', 'B', 'D', 'H', 'V', 'N'}) {
    table[c] = RefBaseClass::kAmbiguousIupac;
  }
  return table;
}

// Computes the truncated integer median of non-empty non-negative `depths`,
// reordering elements in place in O(n) average time.
int ComputeMedianDepth(std::vector<int>& depths) {
  DCHECK(!depths.empty());
  const size_t n = depths.size();
  if (n == 1) {
    return depths[0];
  }
  const auto mid = depths.begin() + n / 2;
  std::nth_element(depths.begin(), mid, depths.end());
  if (n % 2 == 1) {
    return *mid;
  }
  const int hi = *mid;
  const int lo = *std::max_element(depths.begin(), mid);
  return lo + (hi - lo) / 2;
}

struct GvcfRecordSpec {
  absl::string_view reference_name;
  absl::string_view reference_bases;
  int64_t start = 0;
  int64_t end = 0;
  absl::string_view sample_name;
  int genotype_allele = 0;
  std::array<double, 3> likelihoods = {0.0, 0.0, 0.0};
  int gq = 0;
  int min_dp = 0;
  std::optional<int> med_dp;
};

void AppendGvcfVariant(const GvcfRecordSpec& spec,
                       std::vector<Variant>& gvcfs) {
  Variant& variant = gvcfs.emplace_back();
  variant.set_reference_name(spec.reference_name.data(),
                             spec.reference_name.size());
  variant.set_reference_bases(spec.reference_bases.data(),
                              spec.reference_bases.size());
  variant.add_alternate_bases(kGVCFAltAllele);
  variant.set_start(spec.start);
  variant.set_end(spec.end);
  nucleus::genomics::v1::VariantCall* call = variant.add_calls();
  call->set_call_set_name(spec.sample_name.data(), spec.sample_name.size());
  call->add_genotype(spec.genotype_allele);
  call->add_genotype(spec.genotype_allele);
  for (double gl : spec.likelihoods) {
    call->add_genotype_likelihood(gl);
  }
  (*call->mutable_info())["GQ"].add_values()->set_int_value(spec.gq);
  (*call->mutable_info())["MIN_DP"].add_values()->set_int_value(spec.min_dp);
  if (spec.med_dp.has_value()) {
    (*call->mutable_info())["MED_DP"].add_values()->set_int_value(*spec.med_dp);
  }
}

}  // namespace

void VariantCaller::SetParRegions(
    absl::Span<const nucleus::RangeStruct> par_regions) {
  par_regions_.clear();
  for (const nucleus::RangeStruct& region : par_regions) {
    if (region.is_empty()) {
      continue;
    }
    par_regions_[region.reference_name].push_back(
        ParInterval{.start = region.start, .end = region.end});
  }
  for (auto& [chrom, intervals] : par_regions_) {
    absl::c_sort(intervals, [](const ParInterval& a, const ParInterval& b) {
      return std::tie(a.start, a.end) < std::tie(b.start, b.end);
    });
    std::vector<ParInterval> merged;
    merged.reserve(intervals.size());
    for (const ParInterval& interval : intervals) {
      if (!merged.empty() && interval.start <= merged.back().end) {
        merged.back().end = std::max(merged.back().end, interval.end);
      } else {
        merged.push_back(interval);
      }
    }
    intervals = std::move(merged);
  }
}

absl::StatusOr<VariantCaller::GvcfRefConf>
VariantCaller::CalcReferenceConfidence(int n_ref, int n_total,
                                       bool is_haploid) const {
  if (n_ref < 0) {
    return absl::InvalidArgumentError(
        absl::StrCat("n_ref=", n_ref, " must be >= 0"));
  }
  if (n_total < n_ref) {
    return absl::InvalidArgumentError(
        absl::StrCat("n_total=", n_total, " must be >= n_ref=", n_ref));
  }
  if (options_.ploidy() != 2) {
    return absl::InvalidArgumentError(absl::StrCat(
        "ploidy=", options_.ploidy(), " but we only support ploidy=2"));
  }
  if (options_.gq_resolution() < 1) {
    return absl::InvalidArgumentError(absl::StrCat(
        "gq_resolution=", options_.gq_resolution(), " must be >= 1"));
  }

  static constexpr double kImpossibleProbabilityLog10 = 999.0;
  // Scale natural logs by std::log(10.0) to preserve exact parity with the
  // reference confidence model's floating-point rounding.
  static const double kLog10 = std::log(10.0);

  std::array<double, 3> log10_probs;
  if (n_total == 0) {
    if (is_haploid) {
      log10_probs = {-1.0, -kImpossibleProbabilityLog10, -1.0};
    } else {
      log10_probs = {-1.0, -1.0, -1.0};
    }
  } else {
    const double p_error = static_cast<double>(options_.p_error());
    if (p_error <= 0.0 || p_error >= 1.0) {
      return absl::InvalidArgumentError(
          absl::StrCat("p_error=", p_error, " must be strictly in (0, 1)"));
    }
    const int n_alts = n_total - n_ref;
    const double logp = std::log(p_error) / kLog10;
    const double log1p = std::log1p(-p_error) / kLog10;
    const double log10_p_ref = n_ref * log1p + n_alts * logp;
    const double log10_p_het =
        is_haploid
            ? -kImpossibleProbabilityLog10
            : -n_total * std::log(static_cast<double>(options_.ploidy())) /
                  kLog10;
    const double log10_p_hom_alt = n_ref * logp + n_alts * log1p;
    log10_probs = {log10_p_ref, log10_p_het, log10_p_hom_alt};
  }

  const double max_p =
      std::max({log10_probs[0], log10_probs[1], log10_probs[2]});
  if (max_p > 0.0) {
    return absl::InvalidArgumentError("log10_probs all must be <= 0");
  }
  const double lse = max_p + std::log10(std::pow(10.0, log10_probs[0] - max_p) +
                                        std::pow(10.0, log10_probs[1] - max_p) +
                                        std::pow(10.0, log10_probs[2] - max_p));
  for (double& p : log10_probs) {
    p = std::min(p - lse, 0.0);
  }

  const double gq_val =
      nucleus::Log10PTrueToPhred(log10_probs[0], options_.max_gq());
  const int raw_gq = static_cast<int>(
      std::min(std::floor(gq_val), static_cast<double>(options_.max_gq())));
  const int binsize = options_.gq_resolution();
  const int quantized_gq =
      raw_gq < 1 ? 0 : ((raw_gq - 1) / binsize) * binsize + 1;
  const bool has_valid_gl = std::max({log10_probs[0], log10_probs[1],
                                      log10_probs[2]}) == log10_probs[0];

  return GvcfRefConf{
      .raw_gq = raw_gq,
      .quantized_gq = quantized_gq,
      .likelihoods = log10_probs,
      .has_valid_gl = has_valid_gl,
  };
}

absl::Status VariantCaller::EnsureGvcfCacheTable(int max_cache_coverage) {
  if (max_cache_coverage < 0) {
    return absl::InvalidArgumentError(absl::StrCat(
        "max_cache_coverage=", max_cache_coverage, " must be >= 0"));
  }
  if (gvcf_cache_max_coverage_ == max_cache_coverage) {
    return absl::OkStatus();
  }
  const size_t num_levels = static_cast<size_t>(max_cache_coverage) + 1;
  const size_t table_size = num_levels * (num_levels + 1) / 2;
  std::array<std::vector<GvcfRefConf>, 2> new_table;
  for (int h = 0; h < 2; ++h) {
    new_table[h].resize(table_size);
    const bool is_haploid = (h == 1);
    size_t idx = 0;
    for (int n_total = 0; n_total <= max_cache_coverage; ++n_total) {
      for (int n_ref = 0; n_ref <= n_total; ++n_ref) {
        absl::StatusOr<GvcfRefConf> ref_conf =
            CalcReferenceConfidence(n_ref, n_total, is_haploid);
        if (!ref_conf.ok()) {
          return ref_conf.status();
        }
        new_table[h][idx++] = *ref_conf;
      }
    }
  }
  gvcf_cache_table_ = std::move(new_table);
  gvcf_cache_max_coverage_ = max_cache_coverage;
  return absl::OkStatus();
}

absl::StatusOr<std::vector<Variant>> VariantCaller::MakeGvcfs(
    const AlleleCounter& allele_counter, const MakeGvcfsOptions& gvcf_options) {
  if (gvcf_options.left_padding < 0 || gvcf_options.right_padding < 0) {
    return absl::InvalidArgumentError(absl::StrCat(
        "left_padding=", gvcf_options.left_padding,
        " and right_padding=", gvcf_options.right_padding, " must be >= 0"));
  }
  const std::vector<AlleleCount>& counts = allele_counter.Counts();
  const size_t total_padding = static_cast<size_t>(gvcf_options.left_padding) +
                               static_cast<size_t>(gvcf_options.right_padding);
  if (total_padding > counts.size()) {
    return absl::InvalidArgumentError(
        absl::StrCat("left_padding + right_padding (", total_padding,
                     ") exceeds allele count size (", counts.size(), ")"));
  }
  if (total_padding == counts.size()) {
    return std::vector<Variant>();
  }

  if (gvcf_options.use_cache_table) {
    absl::Status status = EnsureGvcfCacheTable(gvcf_options.max_cache_coverage);
    if (!status.ok()) {
      return status;
    }
  }

  static constexpr std::array<RefBaseClass, 256> kRefBaseClass =
      MakeRefBaseLookup();

  const size_t begin_idx = static_cast<size_t>(gvcf_options.left_padding);
  const size_t end_idx =
      counts.size() - static_cast<size_t>(gvcf_options.right_padding);

  std::vector<Variant> gvcfs;
  gvcfs.reserve(std::max(kMinInitialGvcfCapacity,
                         (end_idx - begin_idx) / kEstimatedBasesPerGvcfBlock));

  // State for the active combinable hom-ref gVCF block. String views borrow
  // from elements of the immutable `counts` vector for the duration of the
  // loop.
  bool in_block = false;
  int block_quantized_gq = -1;
  int block_min_gq = 0;
  int block_min_dp = 0;
  std::array<double, 3> block_min_gq_gl = {0.0, 0.0, 0.0};
  absl::string_view block_chrom;
  absl::string_view block_ref_base;
  int64_t block_start = 0;
  int64_t block_end = 0;
  std::vector<int> block_depths;

  auto flush_block = [&]() {
    if (!in_block) {
      return;
    }
    std::optional<int> med_dp;
    if (gvcf_options.include_med_dp) {
      med_dp = ComputeMedianDepth(block_depths);
      block_depths.clear();
    }
    AppendGvcfVariant(
        GvcfRecordSpec{
            .reference_name = block_chrom,
            .reference_bases = block_ref_base,
            .start = block_start,
            .end = block_end,
            .sample_name = options_.sample_name(),
            .genotype_allele = 0,
            .likelihoods = block_min_gq_gl,
            .gq = block_min_gq,
            .min_dp = block_min_dp,
            .med_dp = med_dp,
        },
        gvcfs);
    in_block = false;
  };

  absl::string_view last_chrom;
  bool last_chrom_set = false;
  bool chrom_is_haploid = false;
  const std::vector<ParInterval>* chrom_par_intervals = nullptr;

  for (size_t i = begin_idx; i < end_idx; ++i) {
    const AlleleCount& ac = counts[i];
    const std::string& ref_base = ac.ref_base();
    const RefBaseClass base_cls =
        ref_base.size() == 1
            ? kRefBaseClass[static_cast<unsigned char>(ref_base[0])]
            : RefBaseClass::kInvalid;
    if (base_cls == RefBaseClass::kInvalid) {
      return absl::InvalidArgumentError(
          absl::StrCat("Invalid reference base=", ref_base,
                       " found during gvcf calculation"));
    }
    if (base_cls == RefBaseClass::kAmbiguousIupac) {
      // Non-canonical IUPAC base (e.g. 'N'): close any active block and skip.
      flush_block();
      continue;
    }

    const int n_ref = ac.ref_supporting_read_count();
    const int n_total =
        ac.read_alleles().empty() ? n_ref : TotalAlleleCounts(ac);
    if (n_ref < 0 || n_total < n_ref) {
      return absl::InvalidArgumentError(absl::StrCat(
          "Invalid allele counts: n_ref=", n_ref, ", n_total=", n_total));
    }
    const absl::string_view chrom = ac.position().reference_name();
    const int64_t pos = ac.position().position();

    if (!last_chrom_set || chrom != last_chrom) {
      last_chrom = chrom;
      last_chrom_set = true;
      chrom_is_haploid = haploid_contigs_.contains(chrom);
      chrom_par_intervals = nullptr;
      if (chrom_is_haploid && !par_regions_.empty()) {
        const auto par_it = par_regions_.find(chrom);
        if (par_it != par_regions_.end()) {
          chrom_par_intervals = &par_it->second;
        }
      }
    }

    bool is_haploid = chrom_is_haploid;
    if (is_haploid && chrom_par_intervals != nullptr) {
      // Binary search sorted disjoint [start, end) intervals for `pos`.
      auto par_it = std::upper_bound(
          chrom_par_intervals->begin(), chrom_par_intervals->end(), pos,
          [](int64_t p, const ParInterval& interval) {
            return p < interval.start;
          });
      if (par_it != chrom_par_intervals->begin()) {
        --par_it;
        if (par_it->start <= pos && pos < par_it->end) {
          is_haploid = false;
        }
      }
    }

    GvcfRefConf computed_conf;
    const GvcfRefConf* conf_ptr = nullptr;
    if (gvcf_options.use_cache_table) {
      int ref_idx = n_ref;
      int total_idx = n_total;
      if (n_total > gvcf_options.max_cache_coverage) {
        const double ratio =
            static_cast<double>(n_ref) / static_cast<double>(n_total);
        total_idx = gvcf_options.max_cache_coverage;
        ref_idx = std::clamp(static_cast<int>(std::ceil(ratio * total_idx)), 0,
                             total_idx);
      }
      const size_t flat_idx =
          static_cast<size_t>(total_idx) * (total_idx + 1) / 2 +
          static_cast<size_t>(ref_idx);
      conf_ptr = &gvcf_cache_table_[is_haploid ? 1 : 0][flat_idx];
    } else {
      absl::StatusOr<GvcfRefConf> ref_conf =
          CalcReferenceConfidence(n_ref, n_total, is_haploid);
      if (!ref_conf.ok()) {
        return ref_conf.status();
      }
      computed_conf = *ref_conf;
      conf_ptr = &computed_conf;
    }
    const GvcfRefConf& conf = *conf_ptr;

    if (conf.has_valid_gl) {
      if (in_block && chrom == block_chrom && pos == block_end &&
          conf.quantized_gq == block_quantized_gq) {
        if (conf.raw_gq < block_min_gq) {
          block_min_gq = conf.raw_gq;
          block_min_gq_gl = conf.likelihoods;
        }
        block_min_dp = std::min(block_min_dp, n_total);
        block_end = pos + 1;
        if (gvcf_options.include_med_dp) {
          block_depths.push_back(n_total);
        }
      } else {
        flush_block();
        in_block = true;
        block_quantized_gq = conf.quantized_gq;
        block_min_gq = conf.raw_gq;
        block_min_dp = n_total;
        block_min_gq_gl = conf.likelihoods;
        block_chrom = chrom;
        block_ref_base = ref_base;
        block_start = pos;
        block_end = pos + 1;
        if (gvcf_options.include_med_dp) {
          block_depths.clear();
          block_depths.push_back(n_total);
        }
      }
    } else {
      // Contradictory GL (hom_ref is not maximal): flush active block and emit
      // a 1-bp uncalled "./." record (see internal).
      flush_block();
      AppendGvcfVariant(
          GvcfRecordSpec{
              .reference_name = chrom,
              .reference_bases = ref_base,
              .start = pos,
              .end = pos + 1,
              .sample_name = options_.sample_name(),
              .genotype_allele = -1,
              .likelihoods = conf.likelihoods,
              .gq = conf.raw_gq,
              .min_dp = n_total,
              .med_dp = gvcf_options.include_med_dp
                            ? std::optional<int>(n_total)
                            : std::nullopt,
          },
          gvcfs);
    }
  }
  flush_block();
  return gvcfs;
}

}  // namespace multi_sample
}  // namespace deepvariant
}  // namespace genomics
}  // namespace learning
