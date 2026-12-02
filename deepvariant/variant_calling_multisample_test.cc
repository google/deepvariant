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

#include "deepvariant/variant_calling_multisample.h"

#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "deepvariant/allelecounter.h"
#include "deepvariant/deep_variant_call_struct.h"
#include "deepvariant/protos/deepvariant.pb.h"
#include "deepvariant/testing_utils.h"
#include "deepvariant/utils.h"
#include <gmock/gmock.h>
#include <gmock/gmock-matchers.h>
#include <gmock/gmock-more-matchers.h>

#include "tensorflow/core/platform/test.h"
#include "absl/container/flat_hash_map.h"
#include "absl/container/node_hash_map.h"
#include "absl/log/check.h"
#include "absl/log/log.h"
#include "absl/status/status.h"
#include "absl/status/statusor.h"
#include "absl/strings/str_cat.h"
#include "absl/strings/string_view.h"
#include "third_party/nucleus/io/range_struct.h"
#include "third_party/nucleus/io/reference.h"
#include "third_party/nucleus/protos/reference.pb.h"
#include "third_party/nucleus/protos/variants.pb.h"
#include "third_party/nucleus/testing/protocol-buffer-matchers.h"
#include "third_party/nucleus/util/utils.h"

namespace learning {
namespace genomics {
namespace deepvariant {
namespace multi_sample {

using absl::StrCat;
using ContigInfo = nucleus::genomics::v1::ContigInfo;
using ReferenceSequence = nucleus::genomics::v1::ReferenceSequence;
using ::learning::genomics::deepvariant::DeepVariantCallStruct;
using nucleus::RangeStruct;

constexpr char kSampleName[] = "MySampleName";

AlleleCount MakeTestAlleleCount(int total_n, int alt_n,
                                const std::string& sample_id,
                                const std::string& ref = "A",
                                const std::string& alt = "C", int start = 100,
                                int methylated_ref_n = 0,
                                int methylated_alt_n = 0,
                                bool track_ref_reads = false) {
  CHECK_GE(total_n, alt_n) << "Total number of reads must be ≥ n alt reads";
  CHECK_GE(total_n - alt_n, methylated_ref_n)
      << "Methylated ref reads must be ≤ total ref reads";
  CHECK_GE(alt_n, methylated_alt_n)
      << "Methylated alt reads must be ≤ alt reads";

  AlleleCount allele_count;
  *(allele_count.mutable_position()) = nucleus::MakePosition("chr1", start);
  allele_count.set_ref_base(ref);
  allele_count.set_ref_supporting_read_count(total_n - alt_n);

  // Create reference alleles if we're tracking ref reads,
  // marking some as methylated
  if (track_ref_reads) {
    for (int i = 0; i < total_n - alt_n; ++i) {
      bool is_methylated = (i < methylated_ref_n);
      Allele ref_allele = MakeAllele(ref, AlleleType::REFERENCE, 1, false, 30,
                                     30, false, is_methylated);
      (*allele_count
            .mutable_read_alleles())[StrCat(sample_id, "_ref_read_", i)] =
          ref_allele;

      Allele* new_allele =
          (*allele_count.mutable_sample_alleles())[sample_id].add_alleles();
      *new_allele = ref_allele;
    }
  }

  // Create alternate alleles, marking some as methylated
  for (int i = 0; i < alt_n; ++i) {
    bool is_methylated = (i < methylated_alt_n);
    Allele alt_allele = MakeAllele(alt, AlleleType::SUBSTITUTION, 1, false, 30,
                                   30, false, is_methylated);
    (*allele_count.mutable_read_alleles())[StrCat(sample_id, "_alt_read_", i)] =
        alt_allele;

    Allele* new_allele =
        (*allele_count.mutable_sample_alleles())[sample_id].add_alleles();
    *new_allele = alt_allele;
  }

  return allele_count;
}

AlleleCount MakeTestMultiAlleleCount(
    int total_n,                   // total number of reads
    const std::string& sample_id,  // sample id
    const std::string& ref,        // reference allele
    const absl::flat_hash_map<std::string,
                              std::vector<std::string>>&
        alts_and_reads,  // map of alt
                         // allele to supporting reads
    int start            // start position
) {
  AlleleCount allele_count;
  *(allele_count.mutable_position()) = nucleus::MakePosition("chr1", start);
  allele_count.set_ref_base(ref.substr(0, 1));
  int total_alt_n = 0;
  for (const auto& [alt, reads] : alts_and_reads) {
    total_alt_n += reads.size();
    AlleleType allele_type = AlleleTypeFromAlt(ref, alt);
    std::string alt_bases = alt;
    if (allele_type == AlleleType::DELETION) {
      alt_bases = ref.substr(0, ref.size() - alt.size() + 1);
    }
    if (allele_type == AlleleType::SUBSTITUTION ||
        allele_type == AlleleType::REFERENCE) {
      alt_bases = alt.substr(0, 1);
    }
    const Allele read_allele =
        MakeAllele(alt_bases, AlleleTypeFromAlt(ref, alt), 1);
    for (const auto& read : reads) {
      (*allele_count.mutable_read_alleles())[StrCat(sample_id, read)] =
          read_allele;

      Allele* new_allele =
          (*allele_count.mutable_sample_alleles())[sample_id].add_alleles();
      *new_allele = read_allele;
    }
  }
  CHECK_GE(total_n, total_alt_n)
      << "Total number of reads must be >= n alt reads";
  allele_count.set_ref_supporting_read_count(total_n - total_alt_n);
  return allele_count;
}

VariantCallerOptions BasicOptions() {
  // Set basic options to avoid premature test failures.
  VariantCallerOptions options;
  options.set_sample_name(kSampleName);
  options.set_ploidy(2);

  return options;
}

// Creates a new AlleleCount with custom Reference and on specified chr from
// start to end.
std::unique_ptr<AlleleCounter> MakeCounter(const nucleus::GenomeReference* ref,
                                           absl::string_view chr,
                                           const int64_t start,
                                           const int64_t end) {
  AlleleCounterOptions options;
  RangeStruct range{std::string(chr), start, end};
  return std::make_unique<AlleleCounter>(ref, range, std::vector<int>(),
                                         options);
}

// Test small_model_vaf_context_window_size = 5.
TEST(VariantCallingTest,
     TestCallVariantAddAdjacentAlleleFractionsAtPositionSize5) {
  AlleleCount allele_count =
      MakeTestAlleleCount(20, 19, "sample", "A", "T", 10);
  const std::vector<AlleleCount>& target_sample_allele_counts = {
      MakeTestAlleleCount(20, 5, "sample", "A", "T", 7),
      MakeTestAlleleCount(20, 19, "sample", "A", "T", 8),
      MakeTestAlleleCount(20, 17, "sample", "A", "T", 9),
      allele_count,
      MakeTestAlleleCount(20, 20, "sample", "A", "T", 11),
      MakeTestAlleleCount(20, 0, "sample", "A", "T", 12),
      MakeTestAlleleCount(20, 10, "sample", "A", "T", 13),
  };
  absl::node_hash_map<std::string, std::vector<AlleleCount>::const_iterator>
      allele_counter_iterators;

  absl::node_hash_map<std::string, AlleleCount> allele_counts = {};
  allele_counts["sample"] = allele_count;

  VariantCallerOptions options = BasicOptions();
  int window_size = 5;
  int skip_next_count = 0;
  int prev_deletion_end = 0;
  options.set_small_model_vaf_context_window_size(window_size);
  std::unique_ptr<VariantCaller> caller =
      VariantCaller::MakeTestVariantCallerFromAlleleCounts(
          options, target_sample_allele_counts, "sample");

  // start in the middle of the iterator (3rd position);
  allele_counter_iterators["sample"] =
      caller->allele_counters_per_sample_["sample"]->Counts().begin() + 3;
  const std::optional<DeepVariantCallStruct> optional_variant =
      caller->CallVariant(allele_counts, &allele_counter_iterators["sample"],
                          skip_next_count, prev_deletion_end);
  EXPECT_TRUE(static_cast<bool>(optional_variant));

  DeepVariantCallStruct call = optional_variant.value();
  EXPECT_THAT(call.allele_frequency_at_position.size(), window_size);
  EXPECT_THAT(call.allele_frequency_at_position.at(8), 95);
  EXPECT_THAT(call.allele_frequency_at_position.at(9), 85);
  EXPECT_THAT(call.allele_frequency_at_position.at(10), 95);
  EXPECT_THAT(call.allele_frequency_at_position.at(11), 100);
  EXPECT_THAT(call.allele_frequency_at_position.at(12), 0);
  caller->Clear();
}

// Test small_model_vaf_context_window_size = 3.
TEST(VariantCallingTest,
     TestCallVariantAddAdjacentAlleleFractionsAtPositionSize3) {
  AlleleCount allele_count =
      MakeTestAlleleCount(20, 19, "sample", "A", "T", 10);
  const std::vector<AlleleCount>& target_sample_allele_counts = {
      MakeTestAlleleCount(20, 5, "sample", "A", "T", 7),
      MakeTestAlleleCount(20, 19, "sample", "A", "T", 8),
      MakeTestAlleleCount(20, 17, "sample", "A", "T", 9),
      allele_count,
      MakeTestAlleleCount(20, 20, "sample", "A", "T", 11),
      MakeTestAlleleCount(20, 0, "sample", "A", "T", 12),
      MakeTestAlleleCount(20, 10, "sample", "A", "T", 13),
  };
  absl::node_hash_map<std::string, std::vector<AlleleCount>::const_iterator>
      allele_counter_iterators;

  absl::node_hash_map<std::string, AlleleCount> allele_counts = {};
  allele_counts["sample"] = allele_count;

  int window_size = 3;
  VariantCallerOptions options = BasicOptions();
  options.set_small_model_vaf_context_window_size(window_size);

  std::unique_ptr<VariantCaller> caller =
      VariantCaller::MakeTestVariantCallerFromAlleleCounts(
          options, target_sample_allele_counts, "sample");
  // start in the middle of the iterator (3rd position);
  allele_counter_iterators["sample"] =
      caller->allele_counters_per_sample_["sample"]->Counts().begin() + 3;

  int skip_next_count = 0;
  int prev_deletion_end = 0;
  const std::optional<DeepVariantCallStruct> optional_variant =
      caller->CallVariant(allele_counts, &allele_counter_iterators["sample"],
                          skip_next_count, prev_deletion_end);
  EXPECT_TRUE(static_cast<bool>(optional_variant));

  DeepVariantCallStruct call = optional_variant.value();
  EXPECT_THAT(call.allele_frequency_at_position.size(), window_size);
  EXPECT_THAT(call.allele_frequency_at_position.at(9), 85);
  EXPECT_THAT(call.allele_frequency_at_position.at(10), 95);
  EXPECT_THAT(call.allele_frequency_at_position.at(11), 100);
  caller->Clear();
}

// Test small_model_vaf_context_window_size = 0.
TEST(VariantCallingTest,
     TestCallVariantAddAdjacentAlleleFractionsAtPositionSize0) {
  AlleleCount allele_count =
      MakeTestAlleleCount(20, 19, "sample", "A", "T", 10);
  const std::vector<AlleleCount>& target_sample_allele_counts = {
      MakeTestAlleleCount(20, 5, "sample", "A", "T", 7),
      MakeTestAlleleCount(20, 19, "sample", "A", "T", 8),
      MakeTestAlleleCount(20, 17, "sample", "A", "T", 9),
      allele_count,
      MakeTestAlleleCount(20, 20, "sample", "A", "T", 11),
      MakeTestAlleleCount(20, 0, "sample", "A", "T", 12),
      MakeTestAlleleCount(20, 10, "sample", "A", "T", 13),
  };
  absl::node_hash_map<std::string, std::vector<AlleleCount>::const_iterator>
      allele_counter_iterators;

  absl::node_hash_map<std::string, AlleleCount> allele_counts = {};
  allele_counts["sample"] = allele_count;

  int window_size = 0;
  VariantCallerOptions options = BasicOptions();
  options.set_small_model_vaf_context_window_size(window_size);

  std::unique_ptr<VariantCaller> caller =
      VariantCaller::MakeTestVariantCallerFromAlleleCounts(
          options, target_sample_allele_counts, "sample");
  // start in the middle of the iterator (3rd position);
  allele_counter_iterators["sample"] =
      caller->allele_counters_per_sample_["sample"]->Counts().begin() + 3;
  int skip_next_count = 0;
  int prev_deletion_end = 0;
  const std::optional<DeepVariantCallStruct> optional_variant =
      caller->CallVariant(allele_counts, &allele_counter_iterators["sample"],
                          skip_next_count, prev_deletion_end);
  EXPECT_TRUE(static_cast<bool>(optional_variant));

  DeepVariantCallStruct call = optional_variant.value();
  EXPECT_THAT(call.allele_frequency_at_position.size(), window_size);
  caller->Clear();
}

// Test AddSupportingReads with multiple samples.
TEST(VariantCallingTest, TestAddSupportingReadsWithMultipleSamples) {
  AlleleCount allele_count_1 =
      MakeTestAlleleCount(20, 19, "sample_1", "A", "T", 0);
  AlleleCount allele_count_2 =
      MakeTestAlleleCount(20, 5, "sample_2", "A", "C", 0);
  const std::vector<AlleleCount>& target_sample_allele_counts = {
      allele_count_1,
      allele_count_2,
  };
  absl::node_hash_map<std::string, std::vector<AlleleCount>::const_iterator>
      allele_counter_iterators;

  absl::node_hash_map<std::string, AlleleCount> allele_counts = {
      {"sample_1", allele_count_1},
      {"sample_2", allele_count_2},
  };

  std::unique_ptr<VariantCaller> caller =
      VariantCaller::MakeTestVariantCallerFromAlleleCounts(
          BasicOptions(), target_sample_allele_counts, "sample_1");
  int skip_next_count = 0;
  int prev_deletion_end = 0;
  const std::optional<DeepVariantCallStruct> optional_variant_1 =
      caller->CallVariant(allele_counts, &allele_counter_iterators["sample_1"],
                          skip_next_count, prev_deletion_end);
  EXPECT_TRUE(static_cast<bool>(optional_variant_1));

  DeepVariantCallStruct call = optional_variant_1.value();
  const auto& support_ext_1 = call.allele_support_ext.at("T");
  EXPECT_THAT(call.allele_support_ext.contains("C"), false);
  EXPECT_THAT(support_ext_1.size(), 19);
  EXPECT_THAT(support_ext_1.at(0).sample_name, "sample_1");
  EXPECT_THAT(support_ext_1.at(0).mapping_quality, 30);
  EXPECT_THAT(support_ext_1.at(0).average_base_quality, 30);
  caller->Clear();
}

// Verify that shared QNAMEs across samples (e.g., synthetic tumor-normal
// dilutions) are deduplicated by read_name in allele_support/ref_support,
// while allele_support_ext/ref_support_ext retain per-sample entries.
TEST(VariantCallingTest,
     TestAddSupportingReadsPreservesPerSampleExtForSharedReadNames) {
  // Use the same read_name prefix ("shared") in both samples so both tumor
  // and normal contain identical REF and ALT read names.
  AlleleCount tumor_ac = MakeTestAlleleCount(
      /*total_n=*/20, /*alt_n=*/10, /*sample_id=*/"shared", /*ref=*/"A",
      /*alt=*/"T", /*start=*/100, /*methylated_ref_n=*/0,
      /*methylated_alt_n=*/0, /*track_ref_reads=*/true);
  AlleleCount normal_ac = MakeTestAlleleCount(
      /*total_n=*/20, /*alt_n=*/10, /*sample_id=*/"shared", /*ref=*/"A",
      /*alt=*/"T", /*start=*/100, /*methylated_ref_n=*/0,
      /*methylated_alt_n=*/0, /*track_ref_reads=*/true);

  const std::vector<AlleleCount> target_sample_allele_counts = {tumor_ac};
  absl::node_hash_map<std::string, std::vector<AlleleCount>::const_iterator>
      allele_counter_iterators;
  absl::node_hash_map<std::string, AlleleCount> allele_counts = {
      {"tumor", tumor_ac},
      {"normal", normal_ac},
  };

  std::unique_ptr<VariantCaller> caller =
      VariantCaller::MakeTestVariantCallerFromAlleleCounts(
          BasicOptions(), target_sample_allele_counts, "tumor");
  int skip_next_count = 0;
  int prev_deletion_end = 0;
  const std::optional<DeepVariantCallStruct> optional_call =
      caller->CallVariant(allele_counts, &allele_counter_iterators["tumor"],
                          skip_next_count, prev_deletion_end);
  ASSERT_TRUE(optional_call.has_value());
  const DeepVariantCallStruct& call = optional_call.value();

  // Read-name-only lists stay deduplicated across samples.
  EXPECT_EQ(call.allele_support.at("T").size(), 10);
  EXPECT_EQ(call.ref_support.size(), 10);

  // Extended per-sample lists retain both tumor and normal entries.
  const auto& alt_ext = call.allele_support_ext.at("T");
  EXPECT_EQ(alt_ext.size(), 20);
  EXPECT_EQ(call.ref_support_ext.size(), 20);

  int tumor_alt = 0;
  int normal_alt = 0;
  for (const auto& r : alt_ext) {
    if (r.sample_name == "tumor") ++tumor_alt;
    if (r.sample_name == "normal") ++normal_alt;
  }
  EXPECT_EQ(tumor_alt, 10);
  EXPECT_EQ(normal_alt, 10);

  int tumor_ref = 0;
  int normal_ref = 0;
  for (const auto& r : call.ref_support_ext) {
    if (r.sample_name == "tumor") ++tumor_ref;
    if (r.sample_name == "normal") ++normal_ref;
  }
  EXPECT_EQ(tumor_ref, 10);
  EXPECT_EQ(normal_ref, 10);

  caller->Clear();
}

// Compute methylation statistics when only reference alleles are present.
TEST(VariantCallingTest, TestCallVariantComputeMethylationStatsOnlyReference) {
  VariantCallerOptions options = BasicOptions();
  // Currently, methylation calculations need ref
  // reads be tracked otherwise only alt reads are considered in
  // allele_counts.read_alleles.
  bool track_ref_reads = true;

  // Create an AlleleCount with 20 total reads, 0 alternate,
  // 2 methylated reference reads, and 0 methylated alternate read.
  AlleleCount allele_count = MakeTestAlleleCount(20, 10, "sample", "G", "C",
                                                 500, 2, 0, track_ref_reads);

  // Create target sample allele counts for context
  const std::vector<AlleleCount> target_sample_allele_counts = {
      MakeTestAlleleCount(20, 5, "sample", "G", "C", 497),
      MakeTestAlleleCount(20, 7, "sample", "G", "C", 498),
      MakeTestAlleleCount(20, 9, "sample", "G", "C", 499),
      allele_count,  // Position of interest
      MakeTestAlleleCount(20, 11, "sample", "G", "C", 501),
      MakeTestAlleleCount(20, 13, "sample", "G", "C", 502),
      MakeTestAlleleCount(20, 15, "sample", "G", "C", 503),
  };

  // Create VariantCaller
  std::unique_ptr<VariantCaller> caller =
      VariantCaller::MakeTestVariantCallerFromAlleleCounts(
          options, target_sample_allele_counts, "sample");

  absl::node_hash_map<std::string, AlleleCount> allele_counts;
  allele_counts["sample"] = allele_count;

  absl::node_hash_map<std::string, std::vector<AlleleCount>::const_iterator>
      allele_counter_iterators;

  int skip_next_count = 0;
  int prev_deletion_end = 0;

  // Compute Methylation Stats via CallVariant
  const std::optional<DeepVariantCallStruct> optional_variant =
      caller->CallVariant(allele_counts, &allele_counter_iterators["sample"],
                          skip_next_count, prev_deletion_end);

  DeepVariantCallStruct call = optional_variant.value();

  // // Ensure variant has expected reference and alternate bases
  EXPECT_EQ(call.variant.reference_bases, "G");

  auto call_proto = call.variant.calls[0].ToProto();
  // Ensure INFO field contains MF and MD
  EXPECT_TRUE(call_proto.info().contains("MF"));
  EXPECT_TRUE(call_proto.info().contains("MD"));

  // Check MF (Methylation Fraction)
  // MF = (# methylated ref) / (total ref = total - alt)
  // MF (REF) = (2) / (20-10) = 0.2
  EXPECT_EQ(call_proto.info().at("MF").values(0).number_value(), 0.2);
  // MF (ALT) = (0) / (10) = 0.0
  EXPECT_EQ(call_proto.info().at("MF").values(1).number_value(), 0);

  // Check MD (Methylation Depth)
  // MD = number of methylated reads
  // MD = 2 (methylated ref)
  EXPECT_EQ(call_proto.info().at("MD").values(0).int_value(), 2);
  // MD = 0 (methylated alt)
  EXPECT_EQ(call_proto.info().at("MD").values(1).int_value(), 0);

  caller->Clear();
}

// Calculate the methylation statistics when some alleles are methylated.
TEST(VariantCallingTest, TestCallVariantComputeMethylationStatsSomeMethylated) {
  VariantCallerOptions options = BasicOptions();
  // Currently, methylation calculations need ref
  // reads be tracked otherwise only alt reads are considered in
  // allele_counts.read_alleles.
  bool track_ref_reads = true;

  // Create an AlleleCount with 20 total reads, 10 alternate,
  // 2 methylated reference reads, and 3 methylated alternate reads.
  AlleleCount allele_count = MakeTestAlleleCount(20, 10, "sample", "G", "C",
                                                 500, 2, 3, track_ref_reads);

  // Create target sample allele counts for context
  const std::vector<AlleleCount> target_sample_allele_counts = {
      MakeTestAlleleCount(20, 5, "sample", "G", "C", 497),
      MakeTestAlleleCount(20, 7, "sample", "G", "C", 498),
      MakeTestAlleleCount(20, 9, "sample", "G", "C", 499),
      allele_count,  // Position of interest
      MakeTestAlleleCount(20, 11, "sample", "G", "C", 501),
      MakeTestAlleleCount(20, 13, "sample", "G", "C", 502),
      MakeTestAlleleCount(20, 15, "sample", "G", "C", 503),
  };

  // Create VariantCaller
  std::unique_ptr<VariantCaller> caller =
      VariantCaller::MakeTestVariantCallerFromAlleleCounts(
          options, target_sample_allele_counts, "sample");

  absl::node_hash_map<std::string, AlleleCount> allele_counts;
  allele_counts["sample"] = allele_count;

  absl::node_hash_map<std::string, std::vector<AlleleCount>::const_iterator>
      allele_counter_iterators;

  int skip_next_count = 0;
  int prev_deletion_end = 0;

  // Compute Methylation Stats via CallVariant
  const std::optional<DeepVariantCallStruct> optional_variant =
      caller->CallVariant(allele_counts, &allele_counter_iterators["sample"],
                          skip_next_count, prev_deletion_end);

  DeepVariantCallStruct call = optional_variant.value();

  // Ensure variant has expected reference and alternate bases
  EXPECT_EQ(call.variant.reference_bases, "G");

  auto call_proto = call.variant.calls[0].ToProto();
  // Ensure INFO field contains MF and MD
  EXPECT_TRUE(call_proto.info().contains("MF"));
  EXPECT_TRUE(call_proto.info().contains("MD"));

  // Check MF (Methylation Fraction)
  // MF (REF) = (# methylated ref) / (total ref)
  // MF (REF) = (2) / (10) = 0.2
  EXPECT_EQ(call_proto.info().at("MF").values(0).number_value(), 0.2);

  // MF (ALT) = (# methylated alt) / (total alt)
  // MF (ALT) = (3) / (10) = 0.3
  EXPECT_EQ(call_proto.info().at("MF").values(1).number_value(), 0.3);

  // Check MD (Methylation Depth)
  // MD (REF) = 2 methylated ref reads
  EXPECT_EQ(call_proto.info().at("MD").values(0).int_value(), 2);

  // MD (ALT) = 3 methylated alt reads
  EXPECT_EQ(call_proto.info().at("MD").values(1).int_value(), 3);

  caller->Clear();
}

// Calculate the methylation statistics when all alleles are not methylated.
TEST(VariantCallingTest, TestCallVariantComputeMethylationStatsNoMethylation) {
  VariantCallerOptions options = BasicOptions();
  // Currently, methylation calculations need ref
  // reads be tracked otherwise only alt reads are considered in
  // allele_counts.read_alleles.
  bool track_ref_reads = true;

  // Create an AlleleCount with 20 total reads, 10 alternate,
  // 0 methylated reference reads, and 0 methylated alternate reads.
  AlleleCount allele_count = MakeTestAlleleCount(20, 10, "sample", "G", "C",
                                                 500, 0, 0, track_ref_reads);

  // Create target sample allele counts for context
  const std::vector<AlleleCount> target_sample_allele_counts = {
      MakeTestAlleleCount(20, 5, "sample", "G", "C", 497),
      MakeTestAlleleCount(20, 7, "sample", "G", "C", 498),
      MakeTestAlleleCount(20, 9, "sample", "G", "C", 499),
      allele_count,  // Position of interest
      MakeTestAlleleCount(20, 11, "sample", "G", "C", 501),
      MakeTestAlleleCount(20, 13, "sample", "G", "C", 502),
      MakeTestAlleleCount(20, 15, "sample", "G", "C", 503),
  };

  // Create VariantCaller
  std::unique_ptr<VariantCaller> caller =
      VariantCaller::MakeTestVariantCallerFromAlleleCounts(
          options, target_sample_allele_counts, "sample");

  absl::node_hash_map<std::string, AlleleCount> allele_counts;
  allele_counts["sample"] = allele_count;

  absl::node_hash_map<std::string, std::vector<AlleleCount>::const_iterator>
      allele_counter_iterators;

  int skip_next_count = 0;
  int prev_deletion_end = 0;

  // Compute Methylation Stats via CallVariant
  const std::optional<DeepVariantCallStruct> optional_variant =
      caller->CallVariant(allele_counts, &allele_counter_iterators["sample"],
                          skip_next_count, prev_deletion_end);

  DeepVariantCallStruct call = optional_variant.value();

  // Ensure variant has expected reference and alternate bases
  EXPECT_EQ(call.variant.reference_bases, "G");

  auto call_proto = call.variant.calls[0].ToProto();
  // Ensure INFO field contains MF and MD
  EXPECT_FALSE(call_proto.info().contains("MF"));
  EXPECT_FALSE(call_proto.info().contains("MD"));

  caller->Clear();
}

// Ensure low-quality methylated ALT reads are excluded from methylation counts.
TEST(VariantCallingTest,
     TestCallVariantComputeMethylationStatsIgnoreLowQualityMethylation) {
  VariantCallerOptions options = BasicOptions();
  bool track_ref_reads = true;

  // Create an AlleleCount with 20 total reads, 10 alternate,
  // 3 methylated alternate reads, and 2 of them are low-quality.
  AlleleCount allele_count = MakeTestAlleleCount(20, 10, "sample", "G", "C",
                                                 500, 0, 3, track_ref_reads);
  allele_count.mutable_read_alleles()
      ->at("sample_alt_read_1")
      .set_is_low_quality(true);
  allele_count.mutable_read_alleles()
      ->at("sample_alt_read_2")
      .set_is_low_quality(true);

  // Create target sample allele counts for context
  const std::vector<AlleleCount> target_sample_allele_counts = {
      MakeTestAlleleCount(20, 5, "sample", "G", "C", 497),
      MakeTestAlleleCount(20, 7, "sample", "G", "C", 498),
      MakeTestAlleleCount(20, 9, "sample", "G", "C", 499),
      allele_count,  // Position of interest
      MakeTestAlleleCount(20, 11, "sample", "G", "C", 501),
      MakeTestAlleleCount(20, 13, "sample", "G", "C", 502),
      MakeTestAlleleCount(20, 15, "sample", "G", "C", 503),
  };

  // Create VariantCaller
  std::unique_ptr<VariantCaller> caller =
      VariantCaller::MakeTestVariantCallerFromAlleleCounts(
          options, target_sample_allele_counts, "sample");

  absl::node_hash_map<std::string, AlleleCount> allele_counts;
  allele_counts["sample"] = allele_count;

  absl::node_hash_map<std::string, std::vector<AlleleCount>::const_iterator>
      allele_counter_iterators;

  int skip_next_count = 0;
  int prev_deletion_end = 0;

  // Compute Methylation Stats via CallVariant
  const std::optional<DeepVariantCallStruct> optional_variant =
      caller->CallVariant(allele_counts, &allele_counter_iterators["sample"],
                          skip_next_count, prev_deletion_end);

  DeepVariantCallStruct call = optional_variant.value();

  // Ensure variant has expected reference and alternate bases
  EXPECT_EQ(call.variant.reference_bases, "G");

  auto call_proto = call.variant.calls[0].ToProto();
  // Ensure INFO field contains MF and MD with correct values
  EXPECT_TRUE(call_proto.info().contains("MF"));
  EXPECT_TRUE(call_proto.info().contains("MD"));

  nucleus::genomics::v1::ListValue expected_list_value;

  // Extract MF values and check correctness
  const auto& mf_list = call_proto.info().at("MF");
  ASSERT_EQ(mf_list.values_size(), 2);
  EXPECT_FLOAT_EQ(mf_list.values(0).number_value(), 0.0);
  EXPECT_FLOAT_EQ(mf_list.values(1).number_value(), 0.125);

  // Extract MD values and check correctness
  const auto& md_list = call_proto.info().at("MD");
  ASSERT_EQ(md_list.values_size(), 2);
  EXPECT_EQ(md_list.values(0).int_value(), 0);
  EXPECT_EQ(md_list.values(1).int_value(), 1);

  caller->Clear();
}

TEST(VariantCallingTest, TestExcludedMethylationContigs) {
  VariantCallerOptions options = BasicOptions();
  options.add_exclude_contigs_for_methylation_phasing("chrX");
  options.add_exclude_contigs_for_methylation_phasing("chrY");
  auto caller = std::make_unique<VariantCaller>(options);

  // Expect TRUE for chromosomes X and Y
  EXPECT_TRUE(caller->IsExcludedMethylationContig("chrX"));
  EXPECT_TRUE(caller->IsExcludedMethylationContig("chrY"));

  // Expect FALSE for autosomes
  EXPECT_FALSE(caller->IsExcludedMethylationContig("1"));
  EXPECT_FALSE(caller->IsExcludedMethylationContig("chr1"));
  EXPECT_FALSE(caller->IsExcludedMethylationContig("22"));
  EXPECT_FALSE(caller->IsExcludedMethylationContig("chr22"));

  // Expect FALSE for mitochondrial DNA
  EXPECT_FALSE(caller->IsExcludedMethylationContig("MT"));
  EXPECT_FALSE(caller->IsExcludedMethylationContig("chrMT"));

  // Edge cases
  EXPECT_FALSE(caller->IsExcludedMethylationContig(""));
  EXPECT_FALSE(caller->IsExcludedMethylationContig("chr"));
  EXPECT_FALSE(caller->IsExcludedMethylationContig("chrXY"));
}

struct CreateComplexAllelesSupportTestData {
  absl::flat_hash_map<std::string, std::vector<AlleleAtPosition>>
      read_to_alt_alleles;
  int del_start;
  int del_len;
  std::string del_allele_ref_bases;
  absl::flat_hash_map<std::string, std::vector<std::string>>
      expected_complex_alleles_support;
};

class CreateComplexAllelesSupportTest
    : public testing::TestWithParam<CreateComplexAllelesSupportTestData> {};

TEST_P(CreateComplexAllelesSupportTest, CreateComplexAllelesSupportTestCases) {
  VariantCallerOptions options = BasicOptions();
  const VariantCaller caller(options);
  const CreateComplexAllelesSupportTestData& param = GetParam();
  auto complex_alleles_support =
      CreateComplexAllelesSupport(param.read_to_alt_alleles, param.del_start,
                                  param.del_len, param.del_allele_ref_bases);
  for (const auto& [complex_allele, reads] : complex_alleles_support) {
    auto it = param.expected_complex_alleles_support.find(complex_allele);
    ASSERT_NE(it, param.expected_complex_alleles_support.end());
    EXPECT_THAT(reads, testing::UnorderedElementsAreArray(it->second));
  }
  EXPECT_EQ(complex_alleles_support.size(),
            param.expected_complex_alleles_support.size());
}

INSTANTIATE_TEST_SUITE_P(
    CreateComplexAllelesSupportTests, CreateComplexAllelesSupportTest,
    testing::ValuesIn(std::vector<CreateComplexAllelesSupportTestData>(
        {{.read_to_alt_alleles = {{"read1",
                                   {{"A", AlleleType::SUBSTITUTION, 10},
                                    {"C", AlleleType::SUBSTITUTION, 13}}},
                                  {"read2",
                                   {{"A", AlleleType::SUBSTITUTION, 10},
                                    {"C", AlleleType::SUBSTITUTION, 13}}},
                                  {"read3",
                                   {{"A", AlleleType::SUBSTITUTION, 10},
                                    {"T", AlleleType::REFERENCE, 13}}}},
          .del_start = 8,
          .del_len = 6,
          .del_allele_ref_bases = "CCGAATG",
          .expected_complex_alleles_support = {{"CCAAACG", {"read1", "read2"}},
                                               {"CCAAATG", {"read3"}}}},
         {.read_to_alt_alleles = {{"read1",
                                   {{"GATT", AlleleType::INSERTION, 10},
                                    {"C", AlleleType::SUBSTITUTION, 13}}},
                                  {"read2",
                                   {{"GATT", AlleleType::INSERTION, 10},
                                    {"C", AlleleType::SUBSTITUTION, 13}}},
                                  {"read3",
                                   {{"A", AlleleType::SUBSTITUTION, 10},
                                    {"T", AlleleType::REFERENCE, 13}}}},
          .del_start = 8,
          .del_len = 6,
          .del_allele_ref_bases = "CCGAATG",
          .expected_complex_alleles_support =
              {{"CCGATTAACG", {"read1", "read2"}}, {"CCAAATG", {"read3"}}}},
         {// allele each.
          .read_to_alt_alleles = {{"read1",
                                   {{"A", AlleleType::SUBSTITUTION, 10},
                                    {"C", AlleleType::SUBSTITUTION, 13}}},
                                  {"read2",
                                   {{"A", AlleleType::SUBSTITUTION, 10},
                                    {"A", AlleleType::SUBSTITUTION, 13}}},
                                  {"read3",
                                   {{"A", AlleleType::SUBSTITUTION, 10},
                                    {"T", AlleleType::REFERENCE, 13}}}},
          .del_start = 8,
          .del_len = 6,
          .del_allele_ref_bases = "CCGAATG",
          .expected_complex_alleles_support = {{"CCAAACG", {"read1"}},
                                               {"CCAAAAG", {"read2"}},
                                               {"CCAAATG", {"read3"}}}},
         {.read_to_alt_alleles = {{"read1",
                                   {{"A", AlleleType::SUBSTITUTION, 10},
                                    {"C", AlleleType::SUBSTITUTION, 15}}},
                                  {"read2",
                                   {{"A", AlleleType::SUBSTITUTION, 10},
                                    {"A", AlleleType::SUBSTITUTION, 13}}},
                                  {"read3",
                                   {{"A", AlleleType::SUBSTITUTION, 10},
                                    {"T", AlleleType::REFERENCE, 13}}}},
          .del_start = 8,
          .del_len = 6,
          .del_allele_ref_bases = "CCGAATG",
          .expected_complex_alleles_support = {}},
         {.read_to_alt_alleles = {{"read1",
                                   {{"A", AlleleType::SUBSTITUTION, 8},
                                    {"C", AlleleType::SUBSTITUTION, 13}}},
                                  {"read2",
                                   {{"A", AlleleType::SUBSTITUTION, 8},
                                    {"C", AlleleType::SUBSTITUTION, 13}}},
                                  {"read3",
                                   {{"A", AlleleType::SUBSTITUTION, 10},
                                    {"T", AlleleType::REFERENCE, 13}}}},
          .del_start = 8,
          .del_len = 6,
          .del_allele_ref_bases = "CCGAATG",
          .expected_complex_alleles_support = {{"ACGAACG", {"read1", "read2"}},
                                               {"CCAAATG", {"read3"}}}}})));

struct ComplexVariantTestData {
  std::vector<AlleleCount> allele_count_context;
  int allele_counts_index = 0;
  int prev_deletion_end = 0;
  std::vector<Allele> expected_alleles;
};

class ComplexVariantTest
    : public testing::TestWithParam<ComplexVariantTestData> {};

TEST_P(ComplexVariantTest, ComplexVariantTestCases) {
  VariantCallerOptions options = BasicOptions();
  const ComplexVariantTestData& param = GetParam();
  std::unique_ptr<VariantCaller> caller =
      VariantCaller::MakeTestVariantCallerFromAlleleCounts(
          options, param.allele_count_context, "sample");
  SelectAltAllelesResult ret = caller->SelectAltAlleles({
      .allele_counts_by_sample =
          {{"sample", param.allele_count_context[param.allele_counts_index]}},
      .create_complex_alleles = true,
      .prev_deletion_end = param.prev_deletion_end,
  });
  EXPECT_THAT(ret.alt_alleles,
              testing::UnorderedPointwise(nucleus::EqualsProto(),
                                          param.expected_alleles));

  // TODO: Also check modified allele_counts from retutrn value.
  caller->Clear();
}

INSTANTIATE_TEST_SUITE_P(
    ComplexVariantTests, ComplexVariantTest,
    testing::ValuesIn(std::vector<ComplexVariantTestData>({
        // Test case 1: Deletion allele overlaps one SNP.
        {.allele_count_context =
             {MakeTestMultiAlleleCount(20, "sample", "ACTGGATCA",  // Del allele
                                       {{"A", {"read_1", "read_2", "read_3"}},
                                        {"ACTGGATCA",
                                         {"read_4", "read_5", "read_6"}}},
                                       7),
              MakeTestMultiAlleleCount(20, "sample", "ACTGGATCA",  // Ref allele
                                       {{}}, 8),
              MakeTestMultiAlleleCount(20, "sample", "T",  // SNP
                                       {{"G", {"read_4", "read_5", "read_6"}}},
                                       9)},
         .expected_alleles = {MakeAllele("ACTGGATCA", AlleleType::DELETION, 3),
                              MakeAllele("ACGGGATCA", AlleleType::SUBSTITUTION,
                                         3)}},
        {// Test case 2: Deletion allele overlaps two SNP.
         .allele_count_context =
             {MakeTestMultiAlleleCount(20, "sample", "ACTGGATCA",  // Del allele
                                       {{"A", {"read_1", "read_2", "read_3"}},
                                        {"ACTGGATCA",
                                         {"read_4", "read_5", "read_6"}}},
                                       7),
              MakeTestMultiAlleleCount(20, "sample", "T",  // SNP
                                       {{"G", {"read_4", "read_5", "read_6"}}},
                                       9),
              MakeTestMultiAlleleCount(20, "sample", "A",  // SNP
                                       {{"T", {"read_4", "read_5", "read_6"}}},
                                       12)},
         .expected_alleles = {MakeAllele("ACTGGATCA", AlleleType::DELETION, 3),
                              MakeAllele("ACGGGTTCA", AlleleType::SUBSTITUTION,
                                         3)}}
        // Test case 3: Deletion allele overlaps two SNPs supported by different
        // set of reads.
        // Ref:NNNNNNNAC T GG A TCANNNNNNN
        // read_1: NNNA- - -- - ---NNNNNNN
        // read_2: NNNA- - -- - ---NNNNNNN
        // read_3: NNNA- - -- - ---NNNNNNN
        // read_4: NNNAC[G]GG A TCANNNNNNN
        // read_5: NNNAC[G]GG A TCANNNNNNN
        // read_6: NNNAC[G]GG A TCANNNNNNN
        // read_7: NNNAC T GG[T]TCANNNNNNN
        // read_8: NNNAC T GG[T]TCANNNNNNN
        // read_9: NNNAC T GG[T]TCANNNNNNN
        ,
        {.allele_count_context =
             {MakeTestMultiAlleleCount(20, "sample", "ACTGGATCA",  // Del allele
                                       {{"A", {"read_1", "read_2", "read_3"}},
                                        {"ACTGGATCA",
                                         {"read_4", "read_5", "read_6",
                                          "read_7", "read_8", "read_9"}}},
                                       7),
              MakeTestMultiAlleleCount(20, "sample", "T",  // SNP
                                       {{"G", {"read_4", "read_5", "read_6"}}},
                                       9),
              MakeTestMultiAlleleCount(20, "sample", "A",  // SNP
                                       {{"T", {"read_7", "read_8", "read_9"}}},
                                       12)},
         .expected_alleles =
             {MakeAllele("ACTGGATCA", AlleleType::DELETION, 3),
              MakeAllele("ACGGGATCA", AlleleType::SUBSTITUTION, 3),
              MakeAllele("ACTGGTTCA", AlleleType::SUBSTITUTION, 3)}},
        {// Test case 4: Deletion allele overlaps SNP and insertion.
         // Ref:NNNNNNNAC T GG A --TCANNNNNNN
         // read_1: NNNA- - -- -   ---NNNNNNN
         // read_2: NNNA- - -- -   ---NNNNNNN
         // read_3: NNNA- - -- -   ---NNNNNNN
         // read_4: NNNAC[G]GG A   TCANNNNNNN
         // read_5: NNNAC[G]GG A   TCANNNNNNN
         // read_6: NNNAC[G]GG A   TCANNNNNNN
         // read_7: NNNAC T GG[ATT]TCANNNNNNN
         // read_8: NNNAC T GG[ATT]TCANNNNNNN
         // read_9: NNNAC T GG[ATT]TCANNNNNNN
         .allele_count_context =
             {MakeTestMultiAlleleCount(20, "sample", "ACTGGATCA",  // Del allele
                                       {{"A", {"read_1", "read_2", "read_3"}},
                                        {"ACTGGATCA",
                                         {"read_4", "read_5", "read_6",
                                          "read_7", "read_8", "read_9"}}},
                                       7),
              MakeTestMultiAlleleCount(20, "sample", "T",  // SNP
                                       {{"G", {"read_4", "read_5", "read_6"}}},
                                       9),
              MakeTestMultiAlleleCount(
                  20, "sample", "A",  // INS
                  {{"ATT", {"read_7", "read_8", "read_9"}}}, 12)},
         .expected_alleles =
             {MakeAllele("ACTGGATCA", AlleleType::DELETION, 3),
              MakeAllele("ACGGGATCA", AlleleType::SUBSTITUTION, 3),
              MakeAllele("ACTGGATTTCA", AlleleType::SUBSTITUTION, 3)}},
        {// Test case 5: One base deletion allele and SNP right before the
         // deletion. This is not a complex variant, it is handled as a normal
         // multi-allele candidate.
         // Ref:NNNNNNN A CTGGATCANNNNNNN
         // read_1: NNN A C-GGATCANNNNNNN
         // read_2: NNN A C-GGATCANNNNNNN
         // read_3: NNN A C-GGATCANNNNNNN
         // read_4: NNN[T]CTGGATCANNNNNNN
         // read_5: NNN[T]CTGGATCANNNNNNN
         // read_6: NNN[T]CTGGATCANNNNNNN
         .allele_count_context =
             {MakeTestMultiAlleleCount(20, "sample", "A",  // SNP
                                       {{"T", {"read_4", "read_5", "read_6"}}},
                                       7),
              MakeTestMultiAlleleCount(20, "sample", "CT",  // Del allele
                                       {
                                           {"A",
                                            {"read_1", "read_2", "read_3"}},
                                       },
                                       8)},
         .allele_counts_index = 1,
         .expected_alleles =
             {
                 MakeAllele("CT", AlleleType::DELETION, 3),
             }},
        {// Test case 6: One base deletion allele overlaps with SNP.
         // Ref:NNNNNNNA C TGGATCANNNNNNN
         // read_1: NNNA - TGGATCANNNNNNN
         // read_2: NNNA - TGGATCANNNNNNN
         // read_3: NNNA - TGGATCANNNNNNN
         // read_4: NNNA[A]TGGATCANNNNNNN
         // read_5: NNNA[A]TGGATCANNNNNNN
         // read_6: NNNA[A]TGGATCANNNNNNN
         .allele_count_context =
             {MakeTestMultiAlleleCount(20, "sample", "AC",  // Del allele
                                       {{"A", {"read_1", "read_2", "read_3"}},
                                        {"AC", {"read_4", "read_5", "read_6"}}},
                                       7),
              MakeTestMultiAlleleCount(20, "sample", "C",  // SNP
                                       {{"A", {"read_4", "read_5", "read_6"}}},
                                       8)},
         .expected_alleles =
             {
                 MakeAllele("AC", AlleleType::DELETION, 3),
                 MakeAllele("AA", AlleleType::SUBSTITUTION, 3),
             }},
        {// Test case 7: Multiple deletions of different lengths starting at
         // the same position.
         // Ref:NNNNNNNACTGGATCANNNNNNN
         // read_1: NNNA---GATCANNNNNNN
         // read_2: NNNA---GATCANNNNNNN
         // read_3: NNNA---GATCANNNNNNN
         // read_4: NNNA--GGATCANNNNNNN
         // read_5: NNNA--GGATCANNNNNNN
         // read_6: NNNA--GGATCANNNNNNN
         .allele_count_context = {MakeTestMultiAlleleCount(
             20, "sample", "ACTG",  // 3 base deletion
             {
                 {"A", {"read_1", "read_2", "read_3"}},
                 {"AG", {"read_4", "read_5", "read_6"}},
             },
             7)},
         .expected_alleles =
             {
                 MakeAllele("ACTG", AlleleType::DELETION, 3),
                 MakeAllele("ACT", AlleleType::DELETION, 3),
             }},
        {// Test case 8: Multiple deletions of different lengths starting at
         // the same position + SNP. In that case complex variant is not
         // created.
         // Alleles created for position 7 will only contain two deletions and
         // no
         // SNP.
         // Ref:NNNNNNNACTGGATCANNNNNNN
         // read_1: NNNA---GATCANNNNNNN
         // read_2: NNNA---GATCANNNNNNN
         // read_3: NNNA---GATCANNNNNNN
         // read_4: NNNA--GGATCANNNNNNN
         // read_5: NNNA--GGATCANNNNNNN
         // read_6: NNNA--GGATCANNNNNNN
         .allele_count_context =
             {MakeTestMultiAlleleCount(
                  20, "sample", "ACTG",  // 3 base deletion
                  {
                      {"A", {"read_1", "read_2", "read_3"}},
                      {"AG", {"read_4", "read_5", "read_6"}},
                  },
                  7),
              MakeTestMultiAlleleCount(20, "sample", "C", {}, 8  // Ref
                                       ),
              MakeTestMultiAlleleCount(20, "sample", "T", {}, 9  // Ref
                                       ),
              MakeTestMultiAlleleCount(20, "sample", "G",  // SNP
                                       {{"A", {"read_4", "read_5", "read_6"}}},
                                       10)},
         .expected_alleles =
             {
                 MakeAllele("ACTG", AlleleType::DELETION, 3),
                 MakeAllele("ACT", AlleleType::DELETION, 3),
             }},
        {// Test case 9: Complex variant is not created if previous deletion
         // overlaps current position. This test case has the same input as test
         // case 1 with the exception that prev_deletion_end is set to 8.
         .allele_count_context =
             {MakeTestMultiAlleleCount(20, "sample", "ACTGGATCA",
                                       {{"A",  // Del allele
                                         {"read_1", "read_2", "read_3"}},
                                        {"ACTGGATCA",  // Ref allele
                                         {"read_4", "read_5", "read_6"}}},
                                       7),
              MakeTestMultiAlleleCount(20, "sample", "ACTGGATCA",  // Ref allele
                                       {{}}, 8),
              MakeTestMultiAlleleCount(20, "sample", "T",  // SNP
                                       {{"G", {"read_4", "read_5", "read_6"}}},
                                       9)},
         .prev_deletion_end = 8,
         .expected_alleles = {MakeAllele("ACTGGATCA", AlleleType::DELETION,
                                         3)}},
    })));

namespace {
std::vector<std::string> SupportingReadNames(int n, int start_index = 0) {
  std::vector<std::string> read_names;
  for (int i = 0; i < n; ++i) {
    read_names.push_back(std::to_string(start_index + i));
  }
  return read_names;
}
}  // namespace

struct IndelAlleleFractionTestData {
  AlleleCount allele_count;
  float vsc_min_indel_fraction_for_small_indels = 0.0;
  float vsc_min_indel_fraction_for_large_indels = 0.0;
  int vsc_small_indel_threshold = 0;
  float min_fraction_indels = 0.0;
  std::vector<Allele> expected_alleles;
};

class IndelAlleleFractionTest
    : public testing::TestWithParam<IndelAlleleFractionTestData> {};

TEST_P(IndelAlleleFractionTest, IndelAlleleFractionTestCases) {
  const IndelAlleleFractionTestData& param = GetParam();
  VariantCallerOptions options = BasicOptions();
  options.set_vsc_min_indel_fraction_for_small_indels(
      param.vsc_min_indel_fraction_for_small_indels);
  options.set_vsc_min_indel_fraction_for_large_indels(
      param.vsc_min_indel_fraction_for_large_indels);
  options.set_vsc_small_indel_threshold(param.vsc_small_indel_threshold);

  // The following options are set to avoid filtering alleles based on
  // min_count options.
  options.set_min_count_snps(1);
  options.set_min_count_indels(1);
  options.set_min_fraction_snps(0);
  options.set_min_fraction_indels(param.min_fraction_indels);
  options.set_min_fraction_multiplier(1.0);

  std::unique_ptr<VariantCaller> caller =
      VariantCaller::MakeTestVariantCallerFromAlleleCounts(
          options, {param.allele_count}, "sample");
  SelectAltAllelesResult ret = caller->SelectAltAlleles({
      .allele_counts_by_sample = {{"sample", param.allele_count}},
      .create_complex_alleles = false,
  });
  EXPECT_THAT(ret.alt_alleles,
              testing::UnorderedPointwise(nucleus::EqualsProto(),
                                          param.expected_alleles));
  caller->Clear();
}

INSTANTIATE_TEST_SUITE_P(
    IndelAlleleFractionTests, IndelAlleleFractionTest,
    testing::ValuesIn(std::vector<IndelAlleleFractionTestData>({
        {
            // 100 reads total.
            // Small indel, threshold is 0.12, so this allele should be
            // filtered.
            // Allele "AT": 1bp insertion, 8 reads support, AF=0.08
            //
            // Large indel, threshold is 0.05, so this allele should be kept.
            // Allele "ATT": 2bp insertion, 12 reads support, AF=0.12
            //
            // Large indel, threshold is 0.05, so this allele should be kept.
            // Allele "ATTT": 3bp insertion, 6 reads support, AF=0.06
            // vsc_small_indel_threshold = 2
            // vsc_min_indel_fraction_for_small_indels = 0.10
            // vsc_min_indel_fraction_for_large_indels = 0.05
            // Expected alleles:
            // "ATT" with count 12, because 0.12 >= 0.10
            // "ATTT" with count 6, because 0.06 >= 0.05
            .allele_count = MakeTestMultiAlleleCount(
                100, "sample", "A",
                {
                    {"AT", SupportingReadNames(8, 0)},
                    {"ATT", SupportingReadNames(12, 8)},
                    {"ATTT", SupportingReadNames(6, 20)},
                },
                10),
            .vsc_min_indel_fraction_for_small_indels = 0.10,
            .vsc_min_indel_fraction_for_large_indels = 0.05,
            .vsc_small_indel_threshold = 2,
            .min_fraction_indels = 0.0,
            .expected_alleles = {MakeAllele("ATT", AlleleType::INSERTION, 12),
                                 MakeAllele("ATTT", AlleleType::INSERTION, 6)},
        },
        {
            // If vsc_small_indel_threshold == 0, min_fraction_indels is used.
            .allele_count = MakeTestMultiAlleleCount(
                100, "sample", "A",
                {
                    {"AT", SupportingReadNames(8, 0)},
                    {"ATT", SupportingReadNames(12, 8)},
                    {"ATTT", SupportingReadNames(8, 20)},
                },
                10),
            .vsc_min_indel_fraction_for_small_indels = 0.10,
            .vsc_min_indel_fraction_for_large_indels = 0.05,
            .vsc_small_indel_threshold = 0,
            .min_fraction_indels = 0.11,
            .expected_alleles = {MakeAllele("ATT", AlleleType::INSERTION, 12)},
        },
    })));

struct SplitIndelAlleleFractionTestData {
  AlleleCount allele_count;
  // Unified indel threshold flags (backward compat fallback).
  float vsc_min_indel_fraction_for_small_indels = 0.0;
  float vsc_min_indel_fraction_for_large_indels = 0.0;
  int vsc_small_indel_threshold = 0;
  // Split insertion flags.
  float vsc_min_fraction_for_small_insertions = 0.0;
  float vsc_min_fraction_for_large_insertions = 0.0;
  int vsc_small_insertion_threshold = 0;
  // Split deletion flags.
  float vsc_min_fraction_for_small_deletions = 0.0;
  float vsc_min_fraction_for_large_deletions = 0.0;
  int vsc_small_deletion_threshold = 0;
  float min_fraction_indels = 0.0;
  std::vector<Allele> expected_alleles;
};

class SplitIndelAlleleFractionTest
    : public testing::TestWithParam<SplitIndelAlleleFractionTestData> {};

TEST_P(SplitIndelAlleleFractionTest, SplitIndelAlleleFractionTestCases) {
  const SplitIndelAlleleFractionTestData& param = GetParam();
  VariantCallerOptions options = BasicOptions();
  // Unified indel thresholds.
  options.set_vsc_min_indel_fraction_for_small_indels(
      param.vsc_min_indel_fraction_for_small_indels);
  options.set_vsc_min_indel_fraction_for_large_indels(
      param.vsc_min_indel_fraction_for_large_indels);
  options.set_vsc_small_indel_threshold(param.vsc_small_indel_threshold);
  // Split insertion thresholds.
  options.set_vsc_min_fraction_for_small_insertions(
      param.vsc_min_fraction_for_small_insertions);
  options.set_vsc_min_fraction_for_large_insertions(
      param.vsc_min_fraction_for_large_insertions);
  options.set_vsc_small_insertion_threshold(
      param.vsc_small_insertion_threshold);
  // Split deletion thresholds.
  options.set_vsc_min_fraction_for_small_deletions(
      param.vsc_min_fraction_for_small_deletions);
  options.set_vsc_min_fraction_for_large_deletions(
      param.vsc_min_fraction_for_large_deletions);
  options.set_vsc_small_deletion_threshold(param.vsc_small_deletion_threshold);

  options.set_min_count_snps(1);
  options.set_min_count_indels(1);
  options.set_min_fraction_snps(0);
  options.set_min_fraction_indels(param.min_fraction_indels);
  options.set_min_fraction_multiplier(1.0);

  std::unique_ptr<VariantCaller> caller =
      VariantCaller::MakeTestVariantCallerFromAlleleCounts(
          options, {param.allele_count}, "sample");
  SelectAltAllelesResult ret = caller->SelectAltAlleles({
      .allele_counts_by_sample = {{"sample", param.allele_count}},
      .create_complex_alleles = false,
  });
  EXPECT_THAT(ret.alt_alleles,
              testing::UnorderedPointwise(nucleus::EqualsProto(),
                                          param.expected_alleles));
  caller->Clear();
}

INSTANTIATE_TEST_SUITE_P(
    SplitIndelAlleleFractionTests, SplitIndelAlleleFractionTest,
    testing::ValuesIn(std::vector<SplitIndelAlleleFractionTestData>({
        {
            // Split insertion thresholds only.
            // 100 reads total.
            // Insertion "AT": 1bp insertion, 8 reads, AF=0.08
            //   -> small insertion (size <= 1), threshold Y=0.10 -> filtered
            // Insertion "ATTT": 3bp insertion, 6 reads, AF=0.06
            //   -> large insertion (size > 1), threshold Z=0.05 -> kept
            // Deletion uses unified indel fallback: threshold=0.05 -> kept
            .allele_count = MakeTestMultiAlleleCount(
                100, "sample", "A",
                {
                    {"AT", SupportingReadNames(8, 0)},
                    {"ATTT", SupportingReadNames(6, 8)},
                },
                10),
            .vsc_min_indel_fraction_for_small_indels = 0.0,
            .vsc_min_indel_fraction_for_large_indels = 0.0,
            .vsc_small_indel_threshold = 0,
            .vsc_min_fraction_for_small_insertions = 0.10,
            .vsc_min_fraction_for_large_insertions = 0.05,
            .vsc_small_insertion_threshold = 1,
            .min_fraction_indels = 0.0,
            .expected_alleles = {MakeAllele("ATTT", AlleleType::INSERTION, 6)},
        },
        {
            // Split deletion thresholds only.
            // 100 reads total, ref = "ACTG" (4bp).
            // Deletion "AC" (alt shorter than ref by 2bp) -> 2bp deletion,
            //   8 reads, AF=0.08
            //   -> small deletion (size <= 2), threshold B=0.10 -> filtered
            // Deletion "A" (alt shorter than ref by 3bp) -> 3bp deletion,
            //   12 reads, AF=0.12
            //   -> large deletion (size > 2), threshold C=0.06 -> kept
            .allele_count =
                MakeTestMultiAlleleCount(100, "sample", "ACTG",
                                         {
                                             {"AC", SupportingReadNames(8, 0)},
                                             {"A", SupportingReadNames(12, 8)},
                                         },
                                         10),
            .vsc_min_indel_fraction_for_small_indels = 0.0,
            .vsc_min_indel_fraction_for_large_indels = 0.0,
            .vsc_small_indel_threshold = 0,
            .vsc_min_fraction_for_small_deletions = 0.10,
            .vsc_min_fraction_for_large_deletions = 0.06,
            .vsc_small_deletion_threshold = 2,
            .min_fraction_indels = 0.0,
            .expected_alleles = {MakeAllele("ACTG", AlleleType::DELETION, 12)},
        },
        {
            // Both split insertion and deletion thresholds set.
            // 100 reads total.
            // Insertion "AT": 1bp insertion, 9 reads, AF=0.09
            //   -> small insertion (size <= 1), threshold Y=0.10 -> filtered
            // Insertion "ATTT": 3bp insertion, 7 reads, AF=0.07
            //   -> large insertion (size > 1), threshold Z=0.06 -> kept
            //
            // The unified indel thresholds are also set but should be
            // overridden by the split flags for insertions.
            .allele_count = MakeTestMultiAlleleCount(
                100, "sample", "A",
                {
                    {"AT", SupportingReadNames(9, 0)},
                    {"ATTT", SupportingReadNames(7, 9)},
                },
                10),
            // Unified flags set but overridden by split insertion flags.
            .vsc_min_indel_fraction_for_small_indels = 0.05,
            .vsc_min_indel_fraction_for_large_indels = 0.03,
            .vsc_small_indel_threshold = 2,
            .vsc_min_fraction_for_small_insertions = 0.10,
            .vsc_min_fraction_for_large_insertions = 0.06,
            .vsc_small_insertion_threshold = 1,
            .min_fraction_indels = 0.0,
            .expected_alleles = {MakeAllele("ATTT", AlleleType::INSERTION, 7)},
        },
    })));

TEST(VariantCallingTest, TumorOnlySomaticCalling) {
  // Test the Tumor-only: where target_role is "tumor" but there are no
  // non-target (i.e., normal) samples.

  // Set up the reference genome. We will create a SNP at position 10.
  // The reference base at position 10 is 'G'.
  //                           0123456789
  const std::string ref_seq = "AGTGGGGGGGGTGGGGGGGG";  // 20 bases long

  // Create the AlleleCounter and add reads to it to create a variant.
  std::vector<ContigInfo> contigs(1);
  std::vector<ReferenceSequence> seqs(1);
  CreateTestSeq("chr1", 0, 0, 20, ref_seq, &contigs, &seqs);
  std::unique_ptr<nucleus::InMemoryFastaReader> ref = std::move(
      nucleus::InMemoryFastaReader::Create(contigs, seqs).ValueOrDie());

  // Create AlleleCounter object with our test reference.
  std::unique_ptr<AlleleCounter> allele_counter =
      MakeCounter(ref.get(), "chr1", 0, 20);

  // Add 7 reads supporting the alternate 'A' at position 10.
  for (int i = 0; i < 7; ++i) {
    allele_counter->Add(
        learning::genomics::deepvariant::MakeRead(
            "chr1", 0, "AGTGGGGGGGATGGGGGGGG", {"20M"}, "test_read"),
        "tumor");
  }
  // Add 3 reads supporting the reference 'G' at position 10.
  for (int i = 0; i < 3; ++i) {
    allele_counter->Add(learning::genomics::deepvariant::MakeRead(
                            "chr1", 0, ref_seq, {"20M"}, "test_read"),
                        "tumor");
  }

  // Set up the map of AlleleCounters as the input.
  std::unordered_map<std::string, AlleleCounter*> allele_counters_for_api;
  allele_counters_for_api["tumor"] = allele_counter.get();

  // Set up the VariantCaller.
  VariantCallerOptions vc_options = BasicOptions();
  vc_options.set_sample_name("tumor");
  // Ensure our 7 ALT reads are enough to pass the filter.
  vc_options.set_min_count_snps(1);
  // 7 ALT / 10 total = 0.7, so this passes.
  vc_options.set_min_fraction_snps(0.1);
  VariantCaller caller(vc_options);

  // We pass "tumor" as the target_role. This, combined with the fact
  // that there is no "normal" sample in our map, is how we test the Tumor-only
  // behavior.
  std::vector<DeepVariantCallStruct> calls =
      caller.CallsFromAlleleCounts(allele_counters_for_api, "tumor", "tumor");

  ASSERT_EQ(calls.size(), 1);
  const auto& call = calls[0];
  const auto& variant = call.variant;
  EXPECT_EQ(variant.reference_name, "chr1");
  EXPECT_EQ(variant.start, 10);
  EXPECT_EQ(variant.reference_bases, "G");
  ASSERT_EQ(variant.alternate_bases.size(), 1);
  EXPECT_EQ(variant.alternate_bases[0], "A");
}

TEST(VariantCallingTest,
     RequireNonTargetAlleleForMultiplierDisabledKeepsUnsupportedLowVafAllele) {
  const std::string ref_seq = "ACGTACGTACGTACGTACGTACGTACGTAC";  // 30 bp
  std::vector<ContigInfo> contigs(1);
  std::vector<ReferenceSequence> seqs(1);
  CreateTestSeq("chr1", 0, 0, ref_seq.size(), ref_seq, &contigs, &seqs);
  std::unique_ptr<nucleus::InMemoryFastaReader> ref = std::move(
      nucleus::InMemoryFastaReader::Create(contigs, seqs).ValueOrDie());

  std::unique_ptr<AlleleCounter> reads_counter =
      MakeCounter(ref.get(), "chr1", 0, ref_seq.size());
  std::unique_ptr<AlleleCounter> pg_counter =
      MakeCounter(ref.get(), "chr1", 0, ref_seq.size());

  // At position 10 (ref 'G'):
  // - 88 reference reads
  // - 6 reads with 1-bp insertion "GT" (AF = 6/100 = 0.06 < 0.08; 0 pangenome)
  // - 6 reads with 3-bp insertion "GTTT" (AF = 6/100 = 0.06 < 0.08; 4
  // pangenome)
  const std::string ins1_seq = ref_seq.substr(0, 11) + "T" + ref_seq.substr(11);
  const std::string ins3_seq =
      ref_seq.substr(0, 11) + "TTT" + ref_seq.substr(11);
  for (int i = 0; i < 88; ++i) {
    reads_counter->Add(learning::genomics::deepvariant::MakeRead(
                           "chr1", 0, ref_seq, {"30M"}, StrCat("ref_", i)),
                       "reads");
  }
  for (int i = 0; i < 6; ++i) {
    reads_counter->Add(
        learning::genomics::deepvariant::MakeRead(
            "chr1", 0, ins1_seq, {"11M", "1I", "19M"}, StrCat("ins1_", i)),
        "reads");
    reads_counter->Add(
        learning::genomics::deepvariant::MakeRead(
            "chr1", 0, ins3_seq, {"11M", "3I", "19M"}, StrCat("ins3_", i)),
        "reads");
  }
  for (int i = 0; i < 28; ++i) {
    pg_counter->Add(learning::genomics::deepvariant::MakeRead(
                        "chr1", 0, ref_seq, {"30M"}, StrCat("pg_ref_", i)),
                    "pangenome");
  }
  for (int i = 0; i < 4; ++i) {
    pg_counter->Add(
        learning::genomics::deepvariant::MakeRead(
            "chr1", 0, ins3_seq, {"11M", "3I", "19M"}, StrCat("pg_ins3_", i)),
        "pangenome");
  }

  std::unordered_map<std::string, AlleleCounter*> counters = {
      {"reads", reads_counter.get()},
      {"pangenome", pg_counter.get()},
  };

  VariantCallerOptions legacy_opts = BasicOptions();
  legacy_opts.set_sample_name("reads");
  legacy_opts.set_min_count_snps(2);
  legacy_opts.set_min_count_indels(2);
  legacy_opts.set_min_fraction_snps(0.13);
  legacy_opts.set_min_fraction_indels(0.08);
  legacy_opts.set_min_fraction_multiplier(0.5);
  legacy_opts.set_require_non_target_allele_for_multiplier(false);

  VariantCaller legacy_caller(legacy_opts);
  std::vector<DeepVariantCallStruct> legacy_calls =
      legacy_caller.CallsFromAlleleCounts(counters, "reads", "reads");
  ASSERT_EQ(legacy_calls.size(), 1);
  // Without non-target support gating, both "GT" (zero pangenome support) and
  // "GTTT" (4 pangenome haplotypes) pass 0.08 * 0.5 = 0.04.
  EXPECT_THAT(legacy_calls[0].variant.alternate_bases,
              testing::UnorderedElementsAre("GT", "GTTT"));
}

TEST(VariantCallingTest,
     RequireNonTargetAlleleForMultiplierRescuesOnlySupportedLowVafAllele) {
  const std::string ref_seq = "ACGTACGTACGTACGTACGTACGTACGTAC";
  std::vector<ContigInfo> contigs(1);
  std::vector<ReferenceSequence> seqs(1);
  CreateTestSeq("chr1", 0, 0, ref_seq.size(), ref_seq, &contigs, &seqs);
  std::unique_ptr<nucleus::InMemoryFastaReader> ref = std::move(
      nucleus::InMemoryFastaReader::Create(contigs, seqs).ValueOrDie());
  std::unique_ptr<AlleleCounter> reads_counter =
      MakeCounter(ref.get(), "chr1", 0, ref_seq.size());
  std::unique_ptr<AlleleCounter> pg_counter =
      MakeCounter(ref.get(), "chr1", 0, ref_seq.size());

  const std::string ins1_seq = ref_seq.substr(0, 11) + "T" + ref_seq.substr(11);
  const std::string ins2_seq =
      ref_seq.substr(0, 11) + "AA" + ref_seq.substr(11);
  const std::string ins3_seq =
      ref_seq.substr(0, 11) + "TTT" + ref_seq.substr(11);
  for (int i = 0; i < 87; ++i) {
    reads_counter->Add(learning::genomics::deepvariant::MakeRead(
                           "chr1", 0, ref_seq, {"30M"}, StrCat("ref_", i)),
                       "reads");
  }
  for (int i = 0; i < 6; ++i) {
    reads_counter->Add(
        learning::genomics::deepvariant::MakeRead(
            "chr1", 0, ins1_seq, {"11M", "1I", "19M"}, StrCat("ins1_", i)),
        "reads");
    reads_counter->Add(
        learning::genomics::deepvariant::MakeRead(
            "chr1", 0, ins3_seq, {"11M", "3I", "19M"}, StrCat("ins3_", i)),
        "reads");
  }
  // 1-read insertion "GAA". It is also present on one pangenome haplotype
  // (below), so it does enter the multiplier rescue with a combined count of
  // 2 >= min_count_indels, but is rejected on the combined ratio.
  reads_counter->Add(learning::genomics::deepvariant::MakeRead(
                         "chr1", 0, ins2_seq, {"11M", "2I", "19M"}, "ins2_0"),
                     "reads");
  for (int i = 0; i < 24; ++i) {
    pg_counter->Add(learning::genomics::deepvariant::MakeRead(
                        "chr1", 0, ref_seq, {"30M"}, StrCat("pg_ref_", i)),
                    "pangenome");
  }
  pg_counter->Add(learning::genomics::deepvariant::MakeRead(
                      "chr1", 0, ins2_seq, {"11M", "2I", "19M"}, "pg_ins2_0"),
                  "pangenome");
  for (int i = 0; i < 4; ++i) {
    pg_counter->Add(
        learning::genomics::deepvariant::MakeRead(
            "chr1", 0, ins3_seq, {"11M", "3I", "19M"}, StrCat("pg_ins3_", i)),
        "pangenome");
  }

  std::unordered_map<std::string, AlleleCounter*> counters = {
      {"reads", reads_counter.get()},
      {"pangenome", pg_counter.get()},
  };
  VariantCallerOptions strict_opts = BasicOptions();
  strict_opts.set_sample_name("reads");
  strict_opts.set_min_count_snps(2);
  strict_opts.set_min_count_indels(2);
  strict_opts.set_min_fraction_snps(0.13);
  strict_opts.set_min_fraction_indels(0.08);
  strict_opts.set_min_fraction_multiplier(0.5);
  strict_opts.set_require_non_target_allele_for_multiplier(true);

  VariantCaller strict_caller(strict_opts);
  std::vector<DeepVariantCallStruct> strict_calls =
      strict_caller.CallsFromAlleleCounts(counters, "reads", "reads");
  ASSERT_EQ(strict_calls.size(), 1);
  // Combined depth is 100 target + 29 pangenome = 129 reads; the rescue
  // threshold is 0.08 * 0.5 = 0.04.
  // - "GT" (6 target, 0 pangenome) has no non-target support, so it is not
  //   eligible for the multiplier and stays REJECTED_LOW_RATIO (6 / 100).
  // - "GAA" (1 target, 1 pangenome) is eligible but 2 / 129 = 0.016 < 0.04.
  // - "GTTT" (6 target, 4 pangenome) is rescued: 10 / 129 = 0.078 >= 0.04.
  EXPECT_THAT(strict_calls[0].variant.alternate_bases,
              testing::ElementsAre("GTTT"));
}

TEST(VariantCallingTest,
     RequireNonTargetAlleleForMultiplierHandlesEmptyNonTargetAndSingleSample) {
  const std::string ref_seq = "ACGTACGTACGTACGTACGTACGTACGTAC";
  std::vector<ContigInfo> contigs(1);
  std::vector<ReferenceSequence> seqs(1);
  CreateTestSeq("chr1", 0, 0, ref_seq.size(), ref_seq, &contigs, &seqs);
  std::unique_ptr<nucleus::InMemoryFastaReader> ref = std::move(
      nucleus::InMemoryFastaReader::Create(contigs, seqs).ValueOrDie());
  std::unique_ptr<AlleleCounter> reads_counter =
      MakeCounter(ref.get(), "chr1", 0, ref_seq.size());
  std::unique_ptr<AlleleCounter> empty_pg_counter =
      MakeCounter(ref.get(), "chr1", 0, ref_seq.size());

  const std::string ins1_seq = ref_seq.substr(0, 11) + "T" + ref_seq.substr(11);
  for (int i = 0; i < 94; ++i) {
    reads_counter->Add(learning::genomics::deepvariant::MakeRead(
                           "chr1", 0, ref_seq, {"30M"}, StrCat("ref_", i)),
                       "reads");
  }
  for (int i = 0; i < 6; ++i) {
    reads_counter->Add(
        learning::genomics::deepvariant::MakeRead(
            "chr1", 0, ins1_seq, {"11M", "1I", "19M"}, StrCat("ins1_", i)),
        "reads");
  }

  VariantCallerOptions strict_opts = BasicOptions();
  strict_opts.set_sample_name("reads");
  strict_opts.set_min_count_indels(2);
  strict_opts.set_min_fraction_indels(0.08);
  strict_opts.set_min_fraction_multiplier(0.5);
  strict_opts.set_require_non_target_allele_for_multiplier(true);
  VariantCaller caller(strict_opts);

  // With a zero-depth non-target counter no non-target allele matches the
  // insertion, so it is not eligible for the multiplier and is rejected.
  std::unordered_map<std::string, AlleleCounter*> empty_pg_counters = {
      {"reads", reads_counter.get()},
      {"pangenome", empty_pg_counter.get()},
  };
  EXPECT_TRUE(caller.CallsFromAlleleCounts(empty_pg_counters, "reads", "reads")
                  .empty());

  // Single-sample mode (no non-target sample) also rejects low-VAF allele.
  std::unordered_map<std::string, AlleleCounter*> single_counters = {
      {"reads", reads_counter.get()},
  };
  EXPECT_TRUE(
      caller.CallsFromAlleleCounts(single_counters, "reads", "reads").empty());
}

TEST(VariantCallingMakeGvcfsTest, MergesBlocksContradictoryGlAndMedDp) {
  using ::testing::ElementsAre;
  VariantCallerOptions options = BasicOptions();
  options.set_sample_name("SAMPLE");
  options.set_p_error(0.01);
  options.set_max_gq(100);
  options.set_gq_resolution(1);
  options.set_ploidy(2);
  VariantCaller caller(options);

  // Position 10: 0 coverage -> GQ=1
  // Position 11: 10 ref, 10 alt -> contradictory GL (het > hom_ref) -> "./."
  // Positions 12, 13: 0 coverage -> merged 2-bp block [12, 14) with GQ=1
  std::vector<AlleleCount> counts = {
      MakeTestMultiAlleleCount(0, "SAMPLE", "A", {}, 10),
      MakeTestMultiAlleleCount(20, "SAMPLE", "G",
                               {{"C", SupportingReadNames(10, 0)}}, 11),
      MakeTestMultiAlleleCount(0, "SAMPLE", "G", {}, 12),
      MakeTestMultiAlleleCount(0, "SAMPLE", "T", {}, 13),
  };
  counts[1].set_ref_supporting_read_count(10);
  std::unique_ptr<AlleleCounter> counter(
      AlleleCounter::InitFromAlleleCounts(counts));

  absl::StatusOr<std::vector<Variant>> gvcfs =
      caller.MakeGvcfs(*counter, MakeGvcfsOptions{.include_med_dp = true});
  ASSERT_TRUE(gvcfs.ok()) << gvcfs.status();
  ASSERT_EQ(gvcfs->size(), 3);

  EXPECT_EQ((*gvcfs)[0].start(), 10);
  EXPECT_EQ((*gvcfs)[0].end(), 11);
  EXPECT_THAT((*gvcfs)[0].calls(0).genotype(), ElementsAre(0, 0));
  EXPECT_EQ((*gvcfs)[0].calls(0).info().at("GQ").values(0).int_value(), 1);
  EXPECT_EQ((*gvcfs)[0].calls(0).info().at("MIN_DP").values(0).int_value(), 0);
  EXPECT_EQ((*gvcfs)[0].calls(0).info().at("MED_DP").values(0).int_value(), 0);

  EXPECT_EQ((*gvcfs)[1].start(), 11);
  EXPECT_EQ((*gvcfs)[1].end(), 12);
  EXPECT_THAT((*gvcfs)[1].calls(0).genotype(), ElementsAre(-1, -1));
  EXPECT_EQ((*gvcfs)[1].calls(0).info().at("GQ").values(0).int_value(), 0);
  EXPECT_EQ((*gvcfs)[1].calls(0).info().at("MIN_DP").values(0).int_value(), 20);
  EXPECT_EQ((*gvcfs)[1].calls(0).info().at("MED_DP").values(0).int_value(), 20);

  EXPECT_EQ((*gvcfs)[2].reference_name(), "chr1");
  EXPECT_EQ((*gvcfs)[2].start(), 12);
  EXPECT_EQ((*gvcfs)[2].end(), 14);
  EXPECT_EQ((*gvcfs)[2].reference_bases(), "G");
  EXPECT_THAT((*gvcfs)[2].calls(0).genotype(), ElementsAre(0, 0));
  EXPECT_EQ((*gvcfs)[2].calls(0).info().at("GQ").values(0).int_value(), 1);
  EXPECT_EQ((*gvcfs)[2].calls(0).info().at("MIN_DP").values(0).int_value(), 0);
  EXPECT_EQ((*gvcfs)[2].calls(0).info().at("MED_DP").values(0).int_value(), 0);
}

TEST(VariantCallingMakeGvcfsTest, AppliesParRegionsOnHaploidContigs) {
  using ::testing::ElementsAre;
  VariantCallerOptions options = BasicOptions();
  options.set_sample_name("SAMPLE");
  options.set_p_error(0.01);
  options.set_max_gq(100);
  options.set_gq_resolution(1);
  options.set_ploidy(2);
  options.add_haploid_contigs("chrY");
  VariantCaller caller(options);
  // Include unsorted, overlapping, and empty intervals to verify normalization.
  caller.SetParRegions({{"chrY", 150, 201},
                        {"chrY", 100, 160},
                        {"chrY", 290, 290},
                        {"chrY", 310, 295}});

  AlleleCount before_par = MakeTestMultiAlleleCount(20, "SAMPLE", "A", {}, 50);
  before_par.mutable_position()->set_reference_name("chrY");
  before_par.set_ref_supporting_read_count(20);

  AlleleCount in_par = MakeTestMultiAlleleCount(20, "SAMPLE", "A", {}, 155);
  in_par.mutable_position()->set_reference_name("chrY");
  in_par.set_ref_supporting_read_count(20);

  AlleleCount at_empty_par =
      MakeTestMultiAlleleCount(20, "SAMPLE", "A", {}, 300);
  at_empty_par.mutable_position()->set_reference_name("chrY");
  at_empty_par.set_ref_supporting_read_count(20);

  std::unique_ptr<AlleleCounter> counter(
      AlleleCounter::InitFromAlleleCounts({before_par, in_par, at_empty_par}));
  absl::StatusOr<std::vector<Variant>> gvcfs = caller.MakeGvcfs(*counter);
  ASSERT_TRUE(gvcfs.ok()) << gvcfs.status();
  ASSERT_EQ(gvcfs->size(), 3);

  // Position 50 (strictly before first PAR) and 300 (covered only by inverted
  // [310, 295)) are haploid (GQ=100); position 155 inside merged [100, 201) is
  // diploid (GQ=59).
  EXPECT_EQ((*gvcfs)[0].calls(0).info().at("GQ").values(0).int_value(), 100);
  EXPECT_THAT((*gvcfs)[1].calls(0).genotype(), ElementsAre(0, 0));
  EXPECT_EQ((*gvcfs)[1].calls(0).info().at("GQ").values(0).int_value(), 59);
  EXPECT_THAT((*gvcfs)[2].calls(0).genotype(), ElementsAre(0, 0));
  EXPECT_EQ((*gvcfs)[2].calls(0).info().at("GQ").values(0).int_value(), 100);
  EXPECT_LT((*gvcfs)[2].calls(0).genotype_likelihood(1),
            (*gvcfs)[1].calls(0).genotype_likelihood(1));

  // Clearing PAR intervals turns position 155 back into a haploid site.
  caller.SetParRegions({});
  absl::StatusOr<std::vector<Variant>> cleared = caller.MakeGvcfs(*counter);
  ASSERT_TRUE(cleared.ok()) << cleared.status();
  ASSERT_EQ(cleared->size(), 3);
  EXPECT_EQ((*cleared)[1].calls(0).info().at("GQ").values(0).int_value(), 100);
}

TEST(VariantCallingMakeGvcfsTest, QuantizesGqAndComputesEvenAndOddMedDp) {
  VariantCallerOptions options = BasicOptions();
  options.set_sample_name("SAMPLE");
  options.set_p_error(0.01);
  options.set_max_gq(100);
  options.set_gq_resolution(45);
  options.set_ploidy(2);
  VariantCaller caller(options);

  auto make_site = [](int pos, absl::string_view ref, int n_ref, int n_alt) {
    absl::flat_hash_map<std::string, std::vector<std::string>> alts;
    if (n_alt > 0) {
      alts.emplace("G", SupportingReadNames(n_alt, 0));
    }
    AlleleCount ac = MakeTestMultiAlleleCount(n_ref + n_alt, "SAMPLE",
                                              std::string(ref), alts, pos);
    ac.set_ref_supporting_read_count(n_ref);
    return ac;
  };

  // Block 1 [1, 4): 3 odd-length sites (depths 18, 25, 19) -> med_dp=19,
  //   min_dp=18, min_gq=53 (from depth 18).
  // Site 4: ambiguous IUPAC 'N' splits blocks without emitting a record.
  // Block 2 [5, 9): 4 even-length sites (depths 31, 35, 20, 19) ->
  //   med_dp=int(median([31, 35, 20, 19]))=25, min_dp=19, min_gq=56 (depth 19).
  std::vector<AlleleCount> counts = {
      make_site(1, "A", 18, 0), make_site(2, "C", 25, 0),
      make_site(3, "T", 19, 0), make_site(4, "N", 0, 0),
      make_site(5, "A", 30, 1), make_site(6, "C", 34, 1),
      make_site(7, "T", 20, 0), make_site(8, "A", 19, 0),
  };
  std::unique_ptr<AlleleCounter> counter(
      AlleleCounter::InitFromAlleleCounts(counts));

  absl::StatusOr<std::vector<Variant>> cached = caller.MakeGvcfs(
      *counter,
      MakeGvcfsOptions{.include_med_dp = true, .use_cache_table = true});
  ASSERT_TRUE(cached.ok()) << cached.status();
  absl::StatusOr<std::vector<Variant>> uncached = caller.MakeGvcfs(
      *counter,
      MakeGvcfsOptions{.include_med_dp = true, .use_cache_table = false});
  ASSERT_TRUE(uncached.ok()) << uncached.status();
  ASSERT_EQ(cached->size(), 2);
  ASSERT_EQ(uncached->size(), 2);

  EXPECT_EQ((*cached)[0].start(), 1);
  EXPECT_EQ((*cached)[0].end(), 4);
  EXPECT_EQ((*cached)[0].calls(0).info().at("GQ").values(0).int_value(), 53);
  EXPECT_EQ((*cached)[0].calls(0).info().at("MIN_DP").values(0).int_value(),
            18);
  EXPECT_EQ((*cached)[0].calls(0).info().at("MED_DP").values(0).int_value(),
            19);

  EXPECT_EQ((*cached)[1].start(), 5);
  EXPECT_EQ((*cached)[1].end(), 9);
  EXPECT_EQ((*cached)[1].calls(0).info().at("GQ").values(0).int_value(), 56);
  EXPECT_EQ((*cached)[1].calls(0).info().at("MIN_DP").values(0).int_value(),
            19);
  EXPECT_EQ((*cached)[1].calls(0).info().at("MED_DP").values(0).int_value(),
            25);
  // Min-GQ record in block 2 is site 8 (19 ref, 0 alt), not site 5.
  EXPECT_DOUBLE_EQ((*cached)[1].calls(0).genotype_likelihood(1),
                   (*uncached)[1].calls(0).genotype_likelihood(1));
  using ::testing::Pointwise;
  EXPECT_THAT(*cached, Pointwise(nucleus::EqualsProto(), *uncached));
}

TEST(VariantCallingMakeGvcfsTest, HandlesPaddingRescalingAndContiguityBreaks) {
  VariantCallerOptions options = BasicOptions();
  options.set_sample_name("SAMPLE");
  options.set_p_error(0.01);
  options.set_max_gq(100);
  options.set_gq_resolution(1);
  options.set_ploidy(2);
  VariantCaller caller(options);

  AlleleCount left_pad = MakeTestMultiAlleleCount(0, "SAMPLE", "A", {}, 9);
  AlleleCount high_cov = MakeTestMultiAlleleCount(
      40, "SAMPLE", "C", {{"G", SupportingReadNames(4, 0)}}, 10);
  high_cov.set_ref_supporting_read_count(36);
  AlleleCount gap_a = MakeTestMultiAlleleCount(0, "SAMPLE", "A", {}, 11);
  AlleleCount gap_b = MakeTestMultiAlleleCount(0, "SAMPLE", "T", {}, 15);
  AlleleCount next_contig = MakeTestMultiAlleleCount(0, "SAMPLE", "G", {}, 16);
  next_contig.mutable_position()->set_reference_name("chr2");
  AlleleCount right_pad = MakeTestMultiAlleleCount(0, "SAMPLE", "A", {}, 17);

  std::unique_ptr<AlleleCounter> counter(AlleleCounter::InitFromAlleleCounts(
      {left_pad, high_cov, gap_a, gap_b, next_contig, right_pad}));

  // With max_cache_coverage=20, (36 ref, 40 total) rescales to (18 ref, 20
  // total) -> GQ=19. Non-contiguous gap (11 -> 15) and contig change
  // (chr1:15 -> chr2:16) each start a new block instead of merging.
  absl::StatusOr<std::vector<Variant>> gvcfs =
      caller.MakeGvcfs(*counter, MakeGvcfsOptions{.left_padding = 1,
                                                  .right_padding = 1,
                                                  .use_cache_table = true,
                                                  .max_cache_coverage = 20});
  ASSERT_TRUE(gvcfs.ok()) << gvcfs.status();
  ASSERT_EQ(gvcfs->size(), 4);
  EXPECT_EQ((*gvcfs)[0].start(), 10);
  EXPECT_EQ((*gvcfs)[0].calls(0).info().at("GQ").values(0).int_value(), 19);
  EXPECT_EQ((*gvcfs)[0].calls(0).info().at("MIN_DP").values(0).int_value(), 40);
  EXPECT_EQ((*gvcfs)[1].start(), 11);
  EXPECT_EQ((*gvcfs)[1].end(), 12);
  EXPECT_EQ((*gvcfs)[2].start(), 15);
  EXPECT_EQ((*gvcfs)[2].end(), 16);
  EXPECT_EQ((*gvcfs)[3].reference_name(), "chr2");
  EXPECT_EQ((*gvcfs)[3].start(), 16);
  EXPECT_EQ((*gvcfs)[3].end(), 17);

  // Padding away all positions returns an empty vector without error.
  absl::StatusOr<std::vector<Variant>> fully_trimmed = caller.MakeGvcfs(
      *counter, MakeGvcfsOptions{.left_padding = 2, .right_padding = 4});
  ASSERT_TRUE(fully_trimmed.ok()) << fully_trimmed.status();
  using ::testing::IsEmpty;
  EXPECT_THAT(*fully_trimmed, IsEmpty());
}

TEST(VariantCallingMakeGvcfsTest, RejectsInvalidOptionsAndInputs) {
  VariantCallerOptions options = BasicOptions();
  options.set_sample_name("SAMPLE");
  options.set_p_error(0.01);
  options.set_max_gq(100);
  options.set_gq_resolution(1);
  options.set_ploidy(2);
  VariantCaller caller(options);

  std::unique_ptr<AlleleCounter> valid_counter(
      AlleleCounter::InitFromAlleleCounts(
          {MakeTestMultiAlleleCount(0, "SAMPLE", "A", {}, 10)}));

  // Negative max_cache_coverage (including the -1 sentinel) returns error.
  EXPECT_EQ(
      caller
          .MakeGvcfs(*valid_counter, MakeGvcfsOptions{.max_cache_coverage = -1})
          .status()
          .code(),
      absl::StatusCode::kInvalidArgument);
  EXPECT_EQ(
      caller
          .MakeGvcfs(*valid_counter, MakeGvcfsOptions{.max_cache_coverage = -5})
          .status()
          .code(),
      absl::StatusCode::kInvalidArgument);
  // Invalid padding returns error.
  EXPECT_EQ(
      caller.MakeGvcfs(*valid_counter, MakeGvcfsOptions{.left_padding = -1})
          .status()
          .code(),
      absl::StatusCode::kInvalidArgument);
  EXPECT_EQ(caller
                .MakeGvcfs(*valid_counter, MakeGvcfsOptions{.left_padding = 1,
                                                            .right_padding = 1})
                .status()
                .code(),
            absl::StatusCode::kInvalidArgument);

  // Invalid reference base ('X' or multi-char) returns error.
  std::unique_ptr<AlleleCounter> bad_ref_counter(
      AlleleCounter::InitFromAlleleCounts(
          {MakeTestMultiAlleleCount(0, "SAMPLE", "X", {}, 10)}));
  EXPECT_EQ(caller.MakeGvcfs(*bad_ref_counter).status().code(),
            absl::StatusCode::kInvalidArgument);

  // Negative n_ref returns error even on cached path.
  AlleleCount neg_ref = MakeTestMultiAlleleCount(0, "SAMPLE", "A", {}, 10);
  neg_ref.set_ref_supporting_read_count(-1);
  std::unique_ptr<AlleleCounter> neg_ref_counter(
      AlleleCounter::InitFromAlleleCounts({neg_ref}));
  EXPECT_EQ(caller.MakeGvcfs(*neg_ref_counter).status().code(),
            absl::StatusCode::kInvalidArgument);

  // gq_resolution == 0 returns error instead of dividing by zero.
  VariantCallerOptions zero_res_opts = options;
  zero_res_opts.set_gq_resolution(0);
  VariantCaller zero_res_caller(zero_res_opts);
  EXPECT_EQ(zero_res_caller.MakeGvcfs(*valid_counter).status().code(),
            absl::StatusCode::kInvalidArgument);

  // Unsupported ploidy != 2 returns error.
  VariantCallerOptions haploid_opts = options;
  haploid_opts.set_ploidy(1);
  VariantCaller haploid_caller(haploid_opts);
  EXPECT_EQ(haploid_caller.MakeGvcfs(*valid_counter).status().code(),
            absl::StatusCode::kInvalidArgument);

  // Out-of-bounds p_error (0.0 and 1.0) returns error when n_total > 0.
  for (double bad_p_error : {0.0, 1.0}) {
    VariantCallerOptions bad_p_opts = options;
    bad_p_opts.set_p_error(bad_p_error);
    VariantCaller bad_p_caller(bad_p_opts);
    EXPECT_EQ(bad_p_caller.MakeGvcfs(*valid_counter).status().code(),
              absl::StatusCode::kInvalidArgument);
  }
}

}  // namespace multi_sample
}  // namespace deepvariant
}  // namespace genomics
}  // namespace learning
