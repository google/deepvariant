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

#include "deepvariant/make_examples_native.h"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "deepvariant/pileup_image_native.h"
#include "deepvariant/protos/deepvariant.pb.h"
#include "deepvariant/protos/realigner.pb.h"
#include "deepvariant/testing_utils.h"
#include <gmock/gmock.h>
#include <gmock/gmock-matchers.h>
#include <gmock/gmock-more-matchers.h>

#include "tensorflow/core/platform/test.h"
#include "absl/container/flat_hash_set.h"
#include "absl/strings/string_view.h"
#include "third_party/nucleus/io/range_struct.h"
#include "third_party/nucleus/io/read_struct.h"
#include "third_party/nucleus/io/reference.h"
#include "third_party/nucleus/protos/reference.pb.h"
#include "third_party/nucleus/protos/struct.pb.h"
#include "third_party/nucleus/protos/variants.pb.h"

namespace learning {
namespace genomics {
namespace deepvariant {

using Variant = nucleus::genomics::v1::Variant;
using Read = nucleus::ReadStruct;
using Range = nucleus::RangeStruct;
using VariantCall = nucleus::genomics::v1::VariantCall;
using ::testing::UnorderedElementsAreArray;
using ::testing::ValuesIn;
using ContigInfo = nucleus::genomics::v1::ContigInfo;
using ReferenceSequence = nucleus::genomics::v1::ReferenceSequence;

struct CustomizedClassesLabelTestData {
  Variant variant;
  Variant truth_variant;
  std::unordered_map<std::string, int> classes_dict;
  std::string info_field_name;
  absl::flat_hash_set<int> alt_indices_set;
  int expected_label;
};

class CustomizedClassesLabelTest
    : public testing::TestWithParam<CustomizedClassesLabelTestData> {};

TEST_P(CustomizedClassesLabelTest, CustomizedClassesLabelTestCases) {
  const CustomizedClassesLabelTestData& param = GetParam();
  CustomizedClassesLabel customized_classes_label(
      true, param.variant, param.truth_variant, param.classes_dict,
      std::string(param.info_field_name));

  EXPECT_EQ(customized_classes_label.LabelForAltAlleles(param.alt_indices_set),
            param.expected_label);
}

Variant AddClassToVariant(const Variant& variant,
                          absl::string_view class_status) {
  Variant variant_copy = variant;
  auto type_field = (*variant_copy.mutable_info())["type"].add_values();
  type_field->set_string_value(class_status.data());
  return variant_copy;
}

INSTANTIATE_TEST_SUITE_P(
    CustomizedClassesLabelTests, CustomizedClassesLabelTest,
    ValuesIn(std::vector<CustomizedClassesLabelTestData>(
        {{
             .variant = MakeVariant("A", {"C"}, 10),
             .truth_variant = AddClassToVariant(MakeVariant("A", {"C"}, 10),
                                                "class1"),
             .classes_dict = {{"class1", 1}, {"class2", 2}},
             .info_field_name = "type",
             .alt_indices_set = {0},
             .expected_label = 1,
         },
         {
             .variant = MakeVariant("ACG", {"A"}, 20),
             .truth_variant = AddClassToVariant(MakeVariant("ACG", {"A"}, 20),
                                                "class2"),
             .classes_dict = {{"class1", 1}, {"class2", 2}},
             .info_field_name = "type",
             .alt_indices_set = {0},
             .expected_label = 2,
         },
         {
             .variant = MakeVariant("ACT", {"ACTGT", "A"}, 30),
             .truth_variant = AddClassToVariant(
                 MakeVariant("ACT", {"ACTGT", "A"}, 30), "class2"),
             .classes_dict = {{"class1", 1}, {"class2", 2}},
             .info_field_name = "type",
             .alt_indices_set = {0},
             .expected_label = 2,
         }  // These variant start at our SNP but has a different allele. We are
            // confident and we get back the true snp variant.
            // However, because the proposed allele is different, so its status
            // is unknown.
         ,
         {
             .variant = MakeVariant("A", {"G"}, 10),
             .truth_variant = AddClassToVariant(MakeVariant("A", {"C"}, 10),
                                                "class1"),
             .classes_dict = {{"class1", 1}, {"class2", 2}},
             .info_field_name = "type",
             .alt_indices_set = {0},
             .expected_label = 0,
         }  // Ref alleles don't match.
         ,
         {
             .variant = MakeVariant("AC", {"C"}, 10),
             .truth_variant = AddClassToVariant(MakeVariant("A", {"C"}, 10),
                                                "class1"),
             .classes_dict = {{"class1", 1}, {"class2", 2}},
             .info_field_name = "type",
             .alt_indices_set = {0},
             .expected_label = 0,
         }  // Ref matches but alt doesn't.
         ,
         {
             .variant = MakeVariant("A", {"CA"}, 10),
             .truth_variant = AddClassToVariant(MakeVariant("A", {"C"}, 10),
                                                "class1"),
             .classes_dict = {{"class1", 1}, {"class2", 2}},
             .info_field_name = "type",
             .alt_indices_set = {0},
             .expected_label = 0,
         }  // These variant start at our SNP but has a different first alt
            // allele 'G'. The second alt ('C') matches snp_class1, so we still
            // got back the expected_label.
         ,
         {
             .variant = MakeVariant("A", {"G", "C"}, 10),
             .truth_variant = AddClassToVariant(MakeVariant("A", {"C"}, 10),
                                                "class1"),
             .classes_dict = {{"class1", 1}, {"class2", 2}},
             .info_field_name = "type",
             .alt_indices_set = {1},
             .expected_label = 1,
         }  // And, even if the variant_alt_alleles_indices is a composite one
            // ([0,1]), We still label it as long as one of them matches the
            // truth_alt.
         ,
         {
             .variant = MakeVariant("A", {"G", "C"}, 10),
             .truth_variant = AddClassToVariant(MakeVariant("A", {"C"}, 10),
                                                "class1"),
             .classes_dict = {{"class1", 1}, {"class2", 2}},
             .info_field_name = "type",
             .alt_indices_set = {0, 1},
             .expected_label = 1,
         }  // ... But we won't label it if the alt_allele_indices does not
            // cover the truth alt.
         ,
         {
             .variant = MakeVariant("A", {"G", "C"}, 10),
             .truth_variant = AddClassToVariant(MakeVariant("A", {"C"}, 10),
                                                "class1"),
             .classes_dict = {{"class1", 1}, {"class2", 2}},
             .info_field_name = "type",
             .alt_indices_set = {0},
             .expected_label = 0,
         }})));

struct VariantLabelTestData {
  bool is_confident;
  Variant variant;
  std::vector<int> genotype;
  bool is_denovo;
  absl::flat_hash_set<int> alt_indices_set;
  int expected_label;
};

class VariantLabelTest : public testing::TestWithParam<VariantLabelTestData> {};

TEST_P(VariantLabelTest, VariantLabelTestCases) {
  const VariantLabelTestData& param = GetParam();
  VariantLabel variant_label(param.is_confident, param.variant, param.genotype,
                             param.is_denovo);

  EXPECT_EQ(variant_label.LabelForAltAlleles(param.alt_indices_set),
            param.expected_label);
}

TEST(ReadNonSkipOverlapLenTest, CountsOnlyNonSkipBasesInRegion) {
  const nucleus::RangeStruct region("chr1", 100, 200);
  // Fully inside the region.
  EXPECT_EQ(ReadNonSkipOverlapLen(
                MakeRead("chr1", 100, std::string(100, 'A'), {"100M"}, "r"),
                region),
            100);
  // Deletions count; insertions and soft clips do not.
  EXPECT_EQ(ReadNonSkipOverlapLen(
                MakeRead("chr1", 90, std::string(30, 'A'),
                         {"5S", "10M", "5D", "5I", "10M"}, "r"),
                region),
            15);
  // Exons at [50, 100) and [150, 200): only the second exon is in the region.
  EXPECT_EQ(ReadNonSkipOverlapLen(
                MakeRead("chr1", 50, std::string(100, 'A'),
                         {"50M", "50N", "50M"}, "r"),
                region),
            50);
  // Exons at [50, 60) and [260, 270): the region is inside the intron.
  EXPECT_EQ(ReadNonSkipOverlapLen(
                MakeRead("chr1", 50, std::string(20, 'A'),
                         {"10M", "200N", "10M"}, "r"),
                region),
            0);
  // Different contig.
  EXPECT_EQ(ReadNonSkipOverlapLen(
                MakeRead("chr2", 100, std::string(100, 'A'), {"100M"}, "r"),
                region),
            0);
}

TEST(IsFallbackLabeledTest, ReadsBoolInfoField) {
  Variant variant = MakeVariant("A", {"C"});
  EXPECT_FALSE(IsFallbackLabeled(variant));
  auto& field = (*variant.mutable_info())["FALLBACK_LABELED"];
  field.add_values()->set_bool_value(false);
  EXPECT_FALSE(IsFallbackLabeled(variant));
  field.mutable_values(0)->set_bool_value(true);
  EXPECT_TRUE(IsFallbackLabeled(variant));
}

// These unit tests were moved from variant_labeler_test.py. Not all of them
// were moved because we only need to test LabelForAltAlleles method.
INSTANTIATE_TEST_SUITE_P(
    VariantLabelTests, VariantLabelTest,
    ValuesIn(std::vector<VariantLabelTestData>({
        // Make sure we get the right alt counts for all diploid genotypes.
        {.is_confident = true,
         .variant = MakeVariant("A", {"C"}),
         .genotype = {0, 0},
         .is_denovo = false,
         .alt_indices_set = {0},
         .expected_label = 0},
        {.is_confident = true,
         .variant = MakeVariant("A", {"C"}),
         .genotype = {0, 1},
         .is_denovo = false,
         .alt_indices_set = {0},
         .expected_label = 1},
        {.is_confident = true,
         .variant = MakeVariant("A", {"C"}),
         .genotype = {1, 0},
         .is_denovo = false,
         .alt_indices_set = {0},
         .expected_label = 1},
        {.is_confident = true,
         .variant = MakeVariant("A", {"C"}),
         .genotype = {1, 1},
         .is_denovo = false,
         .alt_indices_set = {0},
         .expected_label = 2},
        // Make sure get back a zero alt count for a reference variant.
        {.is_confident = true,
         .variant = MakeVariant("A", {}),
         .genotype = {0, 0},
         .is_denovo = false,
         .alt_indices_set = {0},
         .expected_label = 0},
        // Basic multi-allelic tests, without having to deal with simplifying
        // alleles as all of the alleles are SNPs. Our candidates have an extra
        // allele, but the true GT is A/C.
        {.is_confident = true,
         .variant = MakeVariant("A", {"C", "G"}),
         .genotype = {0, 1},
         .is_denovo = false,
         .alt_indices_set = {0},
         .expected_label = 1},
        {.is_confident = true,
         .variant = MakeVariant("A", {"C", "G"}),
         .genotype = {1, 1},
         .is_denovo = false,
         .alt_indices_set = {0},
         .expected_label = 2},
        // When considering A/G our answer should be 0 as we have no copies
        // of the G allele.
        {.is_confident = true,
         .variant = MakeVariant("A", {"C", "G"}),
         .genotype = {0, 1},
         .is_denovo = false,
         .alt_indices_set = {1},
         .expected_label = 0},
        {.is_confident = true,
         .variant = MakeVariant("A", {"C", "G"}),
         .genotype = {1, 1},
         .is_denovo = false,
         .alt_indices_set = {1},
         .expected_label = 0},
        // We are considering the het-alt configuration here of A vs. C+G. We've
        // got one copy of the C allele so our true genotype is het. If truth is
        // hom-var for the C, though, we again label the composite as hom_var as
        // we have two copies of the C/G alt.
        {.is_confident = true,
         .variant = MakeVariant("A", {"C", "G"}),
         .genotype = {0, 1},
         .is_denovo = false,
         .alt_indices_set = {0, 1},
         .expected_label = 1},
        {.is_confident = true,
         .variant = MakeVariant("A", {"C", "G"}),
         .genotype = {1, 1},
         .is_denovo = false,
         .alt_indices_set = {0, 1},
         .expected_label = 2},
        // Here we have an extra allele in truth, while candidate is bi-allelic.
        // This example 'G' is unused in truth, so we are simply the normal
        // bi-allelic result.
        {.is_confident = true,
         .variant = MakeVariant("A", {"C"}),
         .genotype = {0, 0},
         .is_denovo = false,
         .alt_indices_set = {0},
         .expected_label = 0},
        {.is_confident = true,
         .variant = MakeVariant("A", {"C"}),
         .genotype = {0, 1},
         .is_denovo = false,
         .alt_indices_set = {0},
         .expected_label = 1},
        {.is_confident = true,
         .variant = MakeVariant("A", {"C"}),
         .genotype = {1, 1},
         .is_denovo = false,
         .alt_indices_set = {0},
         .expected_label = 2},
        // Now for a real het-alt. We've got three alleles in both, and the true
        // genotype is 1/2.
        {.is_confident = true,
         .variant = MakeVariant("A", {"C", "G"}),
         .genotype = {1, 2},
         .is_denovo = false,
         .alt_indices_set = {0},
         .expected_label = 1},
        {.is_confident = true,
         .variant = MakeVariant("A", {"C", "G"}),
         .genotype = {1, 2},
         .is_denovo = false,
         .alt_indices_set = {1},
         .expected_label = 1},
        {.is_confident = true,
         .variant = MakeVariant("A", {"C", "G"}),
         .genotype = {1, 2},
         .is_denovo = false,
         .alt_indices_set = {0, 1},
         .expected_label = 2},
        // Test all possible values in candidate against het-alt:
        {.is_confident = true,
         .variant = MakeVariant("A", {"C", "G", "T"}),
         .genotype = {1, 2},
         .is_denovo = false,
         .alt_indices_set = {0},
         .expected_label = 1},
        {.is_confident = true,
         .variant = MakeVariant("A", {"C", "G", "T"}),
         .genotype = {1, 2},
         .is_denovo = false,
         .alt_indices_set = {1},
         .expected_label = 1},
        {.is_confident = true,
         .variant = MakeVariant("A", {"C", "G", "T"}),
         .genotype = {1, 2},
         .is_denovo = false,
         .alt_indices_set = {2},
         .expected_label = 0},
        {.is_confident = true,
         .variant = MakeVariant("A", {"C", "G", "T"}),
         .genotype = {1, 2},
         .is_denovo = false,
         .alt_indices_set = {0, 1},
         .expected_label = 2},
        {.is_confident = true,
         .variant = MakeVariant("A", {"C", "G", "T"}),
         .genotype = {1, 2},
         .is_denovo = false,
         .alt_indices_set = {0, 2},
         .expected_label = 1},
        {.is_confident = true,
         .variant = MakeVariant("A", {"C", "G", "T"}),
         .genotype = {1, 2},
         .is_denovo = false,
         .alt_indices_set = {1, 2},
         .expected_label = 1},
        // Simple start for indel alleles => exact matching works here.
        {.is_confident = true,
         .variant = MakeVariant("A", {"AC"}),
         .genotype = {0, 0},
         .is_denovo = false,
         .alt_indices_set = {0},
         .expected_label = 0},
        {.is_confident = true,
         .variant = MakeVariant("A", {"AC"}),
         .genotype = {0, 1},
         .is_denovo = false,
         .alt_indices_set = {0},
         .expected_label = 1},
        {.is_confident = true,
         .variant = MakeVariant("A", {"AC"}),
         .genotype = {1, 1},
         .is_denovo = false,
         .alt_indices_set = {0},
         .expected_label = 2},
        // We have a multi-allelic candidate but a simple bi-allelic truth. Make
        // sure we match correctly. This is a key case, as we should expect
        // that
        // our candidates frequently have extra alleles changing the
        // representation
        // relative to our truth candidates.
        {.is_confident = true,
         .variant = MakeVariant("ACT", {"A", "AACT"}),
         .genotype = {0, 2},
         .is_denovo = false,
         .alt_indices_set = {0},
         .expected_label = 0},
        {.is_confident = true,
         .variant = MakeVariant("ACT", {"A", "AACT"}),
         .genotype = {2, 2},
         .is_denovo = false,
         .alt_indices_set = {0},
         .expected_label = 0},
        {.is_confident = true,
         .variant = MakeVariant("ACT", {"A", "AACT"}),
         .genotype = {0, 2},
         .is_denovo = false,
         .alt_indices_set = {1},
         .expected_label = 1},
        {.is_confident = true,
         .variant = MakeVariant("ACT", {"A", "AACT"}),
         .genotype = {0, 2},
         .is_denovo = false,
         .alt_indices_set = {0, 1},
         .expected_label = 1},
        {.is_confident = true,
         .variant = MakeVariant("ACT", {"A", "AACT"}),
         .genotype = {2, 2},
         .is_denovo = false,
         .alt_indices_set = {0, 1},
         .expected_label = 2},
        // The whole complexity: multi-allelic candidate and truth, all with
        // different allele representations.
        // True genotype here is A/AGTGT where ref is AGT [common
        // dinucleotide expansion]. Both candidate and truth have this but each
        // as a different ref so none of the alleles exactly match.
        //
        // Truth     : AGT   => A [1] + AGTGT [2]
        // Candidate : AGTGT => AGT [2] + AGTGTGT [3]
        {.is_confident = true,
         .variant = MakeVariant("AGTGT", {"A", "AGT", "AGTGTGT"}),
         .genotype = {2, 3},
         .is_denovo = false,
         .alt_indices_set = {0},
         .expected_label = 0},
        {.is_confident = true,
         .variant = MakeVariant("AGTGT", {"A", "AGT", "AGTGTGT"}),
         .genotype = {2, 3},
         .is_denovo = false,
         .alt_indices_set = {1},
         .expected_label = 1},
        {.is_confident = true,
         .variant = MakeVariant("AGTGT", {"A", "AGT", "AGTGTGT"}),
         .genotype = {2, 3},
         .is_denovo = false,
         .alt_indices_set = {2},
         .expected_label = 1},
        {.is_confident = true,
         .variant = MakeVariant("AGTGT", {"A", "AGT", "AGTGTGT"}),
         .genotype = {2, 3},
         .is_denovo = false,
         .alt_indices_set = {0, 1},
         .expected_label = 1},
        {.is_confident = true,
         .variant = MakeVariant("AGTGT", {"A", "AGT", "AGTGTGT"}),
         .genotype = {2, 3},
         .is_denovo = false,
         .alt_indices_set = {0, 2},
         .expected_label = 1},
        {.is_confident = true,
         .variant = MakeVariant("AGTGT", {"A", "AGT", "AGTGTGT"}),
         .genotype = {2, 3},
         .is_denovo = false,
         .alt_indices_set = {1, 2},
         .expected_label = 2},
    })));

struct AltAlleleCombinationsTestData {
  PileupImageOptions_MultiAllelicMode mode;
  DeepVariantCall call;
  std::vector<std::vector<std::string>> expected_allele_combinations;
};

class AltAlleleCombinationsTest
    : public testing::TestWithParam<AltAlleleCombinationsTestData> {};

TEST_P(AltAlleleCombinationsTest, AltAlleleCombinationsTestCases) {
  const AltAlleleCombinationsTestData& param = GetParam();
  MakeExamplesOptions options;
  options.mutable_pic_options()->set_multi_allelic_mode(param.mode);
  options.mutable_pic_options()->set_width(21);
  options.mutable_pic_options()->set_num_channels(6);
  options.mutable_pic_options()->set_alt_aligned_pileup("none");
  ExamplesGenerator generator(options, {{"main_sample", "name.tfrecord.gz"}},
                              /*test_mode=*/true);

  EXPECT_THAT(
      ExamplesGeneratorPeer::CallAltAlleleCombinations(generator, param.call),
      UnorderedElementsAreArray(param.expected_allele_combinations));
}

INSTANTIATE_TEST_SUITE_P(
    AltAlleleCombinationsTests, AltAlleleCombinationsTest,
    ValuesIn(std::vector<AltAlleleCombinationsTestData>({
        {.mode = deepvariant::PileupImageOptions::ADD_HET_ALT_IMAGES,
         .call = MakeDeepVariantCall(MakeVariant("A", {"T"})),
         .expected_allele_combinations = {{"T"}}},
        {.mode = deepvariant::PileupImageOptions::ADD_HET_ALT_IMAGES,
         .call = MakeDeepVariantCall(MakeVariant("AT", {"A"})),
         .expected_allele_combinations = {{"A"}}},
        {.mode = deepvariant::PileupImageOptions::ADD_HET_ALT_IMAGES,
         .call = MakeDeepVariantCall(MakeVariant("A", {"ATT"})),
         .expected_allele_combinations = {{"ATT"}}},
        {.mode = deepvariant::PileupImageOptions::ADD_HET_ALT_IMAGES,
         .call = MakeDeepVariantCall(MakeVariant("AT", {"A", "ATT"})),
         .expected_allele_combinations = {{"A"}, {"ATT"}, {"A", "ATT"}}},
        {.mode = deepvariant::PileupImageOptions::NO_HET_ALT_IMAGES,
         .call = MakeDeepVariantCall(MakeVariant("AT", {"A", "ATT"})),
         .expected_allele_combinations = {{"A"}, {"ATT"}}},
        {.mode = deepvariant::PileupImageOptions::ADD_HET_ALT_IMAGES,
         .call = MakeDeepVariantCall(MakeVariant("AT", {"A", "ATT", "ATTG"}),
                                     {
                                         {0},
                                         {0, 1},
                                     }),
         .expected_allele_combinations = {{"A"}, {"A", "ATT"}}},
        {.mode = deepvariant::PileupImageOptions::NO_HET_ALT_IMAGES,
         .call = MakeDeepVariantCall(MakeVariant("AT", {"A", "ATT", "ATTG"}),
                                     {
                                         {0},
                                         {1},
                                         {0, 1},
                                     }),
         .expected_allele_combinations = {{"A"}, {"ATT"}}},
        {.mode = deepvariant::PileupImageOptions::ADD_HET_ALT_IMAGES,
         .call = MakeDeepVariantCall(MakeVariant("AT", {"A", "ATT", "ATTG"}),
                                     {
                                         {0, 2},
                                         {1, 2},
                                     }),
         .expected_allele_combinations = {{"A", "ATTG"}, {"ATT", "ATTG"}}},
    })));

struct CreateHaplotypeTestData {
  Variant variant;
  std::string alt;
  int64_t expected_ref_start;
  int64_t expected_ref_end;
  std::string expected_haplotype;
};

class CreateHaplotypeTest
    : public testing::TestWithParam<CreateHaplotypeTestData> {};

TEST_P(CreateHaplotypeTest, CreateHaplotypeTestCases) {
  const CreateHaplotypeTestData& param = GetParam();
  MakeExamplesOptions options;
  options.mutable_pic_options()->set_width(21);
  options.mutable_pic_options()->set_num_channels(6);
  options.mutable_pic_options()->set_alt_aligned_pileup("none");
  ExamplesGenerator generator(options, {{"main_sample", "name.tfrecord.gz"}},
                              /*test_mode=*/true);
  // Create InMemory reference.
  int kNum = 1;
  std::vector<ContigInfo> contigs(kNum);
  std::vector<ReferenceSequence> seqs(kNum);
  CreateTestSeq("chr1", 0, 0, 21, "AGTGGGGGGGGGATGGGGGTG", &contigs, &seqs);
  ExamplesGeneratorPeer::SetRefReader(
      generator,
      std::move(
          nucleus::InMemoryFastaReader::Create(contigs, seqs).ValueOrDie()));

  int64_t ref_start_out = 0;
  int64_t ref_end_out = 0;
  std::string haplotype = ExamplesGeneratorPeer::CallCreateHaplotype(
      generator, param.variant, param.alt, &ref_start_out, &ref_end_out);
  EXPECT_EQ(haplotype, param.expected_haplotype);
  EXPECT_EQ(ref_start_out, param.expected_ref_start);
  EXPECT_EQ(ref_end_out, param.expected_ref_end);
};

INSTANTIATE_TEST_SUITE_P(
    CreateHaplotypeTests, CreateHaplotypeTest,
    ValuesIn(std::vector<CreateHaplotypeTestData>({
        {// Variant is in the middle of reference.
         .variant = MakeVariant("G", {"T"}, 10),
         .alt = "T",
         .expected_ref_start = 0,
         .expected_ref_end = 21,
         .expected_haplotype = "AGTGGGGGGGTGATGGGGGTG"},
        {// Variant is at the start of the reference.
         .variant = MakeVariant("A", {"T"}, 0),
         .alt = "T",
         .expected_ref_start = 0,
         .expected_ref_end = 11,
         .expected_haplotype = "TGTGGGGGGGG"},
        {// Variant is at the end of the reference.
         .variant = MakeVariant("T", {"A"}, 19),
         .alt = "A",
         .expected_ref_start = 9,
         .expected_ref_end = 21,
         .expected_haplotype = "GGGATGGGGGAG"},
        {// Variant exceeds half of the window.
         .variant = MakeVariant("A", {"ATATATATATAT"}, 10),
         .alt = "ATATATATATAT",
         .expected_ref_start = 0,
         .expected_ref_end = 21,
         .expected_haplotype = "AGTGGGGGGGATATATATATATGATGGGGGTG"},
        {// Variant is DEL.
         .variant = MakeVariant("GAT", {"G"}, 10),
         .alt = "G",
         .expected_ref_start = 0,
         .expected_ref_end = 21,
         .expected_haplotype = "AGTGGGGGGGGTGGGGGTG"},
    })));

TEST(GetExamplesFilename, MultiSample) {
  MakeExamplesOptions options;
  options.set_examples_filename("/some/path/to/examples.tfrecord.gz");
  auto make_examples_sample_options = options.mutable_sample_options();
  auto child_sample_options = make_examples_sample_options->Add();
  child_sample_options->set_role("child");
  auto sample_options_parent = make_examples_sample_options->Add();
  sample_options_parent->set_role("parent");
  Sample sample;
  SampleOptions sample_options;
  sample_options.set_role("child");
  sample.sample_options = sample_options;
  // Training mode.
  options.set_mode(MakeExamplesOptions::TRAINING);
  EXPECT_EQ(GetExamplesFilename(options, sample),
            "/some/path/to/examples.tfrecord.gz");
  // Calling mode.
  options.set_mode(MakeExamplesOptions::CALLING);
  EXPECT_EQ(GetExamplesFilename(options, sample, true),
            "/some/path/to/examples_child.tfrecord.gz");
}

// Test that suffix is not added if only one sample requires an output writer.
TEST(GetExamplesFilename, MultiSampleOneOutputWriter) {
  MakeExamplesOptions options;
  options.set_examples_filename("/some/path/to/examples.tfrecord.gz");
  auto make_examples_sample_options = options.mutable_sample_options();
  auto child_sample_options = make_examples_sample_options->Add();
  child_sample_options->set_role("child");
  auto sample_options_parent = make_examples_sample_options->Add();
  sample_options_parent->set_role("parent");
  Sample sample;
  SampleOptions sample_options;
  sample_options.set_role("child");
  sample.sample_options = sample_options;
  // Training mode.
  options.set_mode(MakeExamplesOptions::TRAINING);
  EXPECT_EQ(GetExamplesFilename(options, sample),
            "/some/path/to/examples.tfrecord.gz");
  // Calling mode.
  options.set_mode(MakeExamplesOptions::CALLING);
  EXPECT_EQ(GetExamplesFilename(options, sample, false),
            "/some/path/to/examples.tfrecord.gz");
}

TEST(GetExamplesFilename, SingleSample) {
  MakeExamplesOptions options;
  options.set_examples_filename("/some/path/to/examples.tfrecord.gz");
  auto make_examples_sample_options = options.mutable_sample_options();
  auto main_sample_options = make_examples_sample_options->Add();
  main_sample_options->set_role("main_sample");
  Sample sample;
  SampleOptions sample_options;
  sample_options.set_role("main_sample");
  sample.sample_options = sample_options;
  // Training mode.
  options.set_mode(MakeExamplesOptions::TRAINING);
  EXPECT_EQ(GetExamplesFilename(options, sample),
            "/some/path/to/examples.tfrecord.gz");
  // Calling mode.
  options.set_mode(MakeExamplesOptions::CALLING);
  EXPECT_EQ(GetExamplesFilename(options, sample),
            "/some/path/to/examples.tfrecord.gz");
}

TEST(InMemoryReader, Sanity) {
  Read read1 = MakeRead("chr1", 100, "AACCTTGGAACCTTGG", {"16M"}, "read_1");
  Read read2 = MakeRead("chr1", 110, "AACCTTGGAACCTTGG", {"16M"}, "read_2");
  Read read3 = MakeRead("chr1", 120, "AACCTTGGAACCTTGG", {"16M"}, "read_3");
  std::vector<const Read*> input_read_ptrs = {&read1, &read2, &read3};

  InMemoryReader reader(input_read_ptrs);
  Range range{"chr1", 110, 115};
  std::vector<const Read*> output_reads = reader.Query(range);
  EXPECT_THAT(output_reads, UnorderedElementsAreArray(
                                {input_read_ptrs[0], input_read_ptrs[1]}));

  range.start = 99;
  range.end = 100;
  output_reads = reader.Query(range);
  EXPECT_THAT(output_reads,
              UnorderedElementsAreArray(std::vector<const Read*>()));
}

TEST(ExamplesGenerator, NeedAlignmentAltAlignedIndels) {
  MakeExamplesOptions options;
  options.mutable_pic_options()->set_width(21);
  options.mutable_pic_options()->set_num_channels(6);
  options.mutable_pic_options()->set_alt_aligned_pileup("diff_channels");
  options.mutable_pic_options()->set_types_to_alt_align("indels");
  ExamplesGenerator generator(options, {{"main_sample", "name.tfrecord.gz"}},
                              /*test_mode=*/true);

  // SNP - not alt alignment.
  EXPECT_FALSE(ExamplesGeneratorPeer::NeedAltAlignment(
      generator, MakeVariant("A", {"T"}, 10)));
  // INS - need alt alignement.
  EXPECT_TRUE(ExamplesGeneratorPeer::NeedAltAlignment(
      generator, MakeVariant("A", {"AT"}, 10)));
  // DEL - need alt alignment.
  EXPECT_TRUE(ExamplesGeneratorPeer::NeedAltAlignment(
      generator, MakeVariant("AC", {"A"}, 10)));
  // SNP and INS - need alt alignment.
  EXPECT_TRUE(ExamplesGeneratorPeer::NeedAltAlignment(
      generator, MakeVariant("A", {"C", "AT"}, 10)));
}

TEST(ExamplesGenerator, NeedAlignmentAltAlignedAll) {
  MakeExamplesOptions options;
  options.mutable_pic_options()->set_width(21);
  options.mutable_pic_options()->set_num_channels(6);
  options.mutable_pic_options()->set_alt_aligned_pileup("diff_channels");
  options.mutable_pic_options()->set_types_to_alt_align("all");
  ExamplesGenerator generator(options, {{"main_sample", "name.tfrecord.gz"}},
                              /*test_mode=*/true);

  // SNP - need alt alignment.
  EXPECT_TRUE(ExamplesGeneratorPeer::NeedAltAlignment(
      generator, MakeVariant("A", {"T"}, 10)));
  // INS - need alt alignment.
  EXPECT_TRUE(ExamplesGeneratorPeer::NeedAltAlignment(
      generator, MakeVariant("A", {"AT"}, 10)));
  // DEL - need alt alignment.
  EXPECT_TRUE(ExamplesGeneratorPeer::NeedAltAlignment(
      generator, MakeVariant("AC", {"A"}, 10)));
  // SNP and INS - need alt alignment.
  EXPECT_TRUE(ExamplesGeneratorPeer::NeedAltAlignment(
      generator, MakeVariant("A", {"C", "AT"}, 10)));
}

TEST(ExamplesGenerator, NeedAlignmentAltAlignedNone) {
  MakeExamplesOptions options;
  options.mutable_pic_options()->set_width(21);
  options.mutable_pic_options()->set_num_channels(6);
  options.mutable_pic_options()->set_alt_aligned_pileup("none");
  ExamplesGenerator generator(options, {{"main_sample", "name.tfrecord.gz"}},
                              /*test_mode=*/true);

  // SNP - need alt alignment.
  EXPECT_FALSE(ExamplesGeneratorPeer::NeedAltAlignment(
      generator, MakeVariant("A", {"T"}, 10)));
  // INS - need alt alignment.
  EXPECT_FALSE(ExamplesGeneratorPeer::NeedAltAlignment(
      generator, MakeVariant("A", {"AT"}, 10)));
  // DEL - need alt alignment.
  EXPECT_FALSE(ExamplesGeneratorPeer::NeedAltAlignment(
      generator, MakeVariant("AC", {"A"}, 10)));
  // SNP and INS - need alt alignment.
  EXPECT_FALSE(ExamplesGeneratorPeer::NeedAltAlignment(
      generator, MakeVariant("A", {"C", "AT"}, 10)));
}

// Alt-aligned images of a 2-alt candidate are the same whether the realigned
// reads come from the per-candidate cache or are realigned for every alt
// combination, and the cache holds one entry per alt allele.
TEST(ExamplesGenerator, AltAlignedImagesAreIdenticalWithAndWithoutCache) {
  MakeExamplesOptions options;
  *options.mutable_pic_options() = MakeDefaultPileupImageOptions(
      /*width=*/21, /*height=*/4, /*ref_band_height=*/1);
  auto* channels = options.mutable_pic_options()->mutable_channels();
  channels->Add("read_base");
  channels->Add("base_quality");
  channels->Add("mapping_quality");
  options.mutable_pic_options()->set_num_channels(channels->size());
  options.mutable_pic_options()->set_alt_aligned_pileup("diff_channels");
  options.mutable_pic_options()->set_types_to_alt_align("all");
  options.mutable_pic_options()->set_multi_allelic_mode(
      deepvariant::PileupImageOptions::ADD_HET_ALT_IMAGES);
  options.add_sample_options()->set_role("main_sample");
  AlignerOptions* aln_config =
      options.mutable_realigner_options()->mutable_aln_config();
  aln_config->set_match(4);
  aln_config->set_mismatch(6);
  aln_config->set_gap_open(8);
  aln_config->set_gap_extend(1);
  aln_config->set_kmer_size(12);
  aln_config->set_max_num_of_mismatches(2);
  aln_config->set_realignment_similarity_threshold(0.5);
  ExamplesGenerator generator(options, {{"main_sample", "name.tfrecord.gz"}},
                              /*test_mode=*/true);

  int kNum = 1;
  std::vector<ContigInfo> contigs(kNum);
  std::vector<ReferenceSequence> seqs(kNum);
  CreateTestSeq("chr1", 0, 0, 43, "TTTTTTTTTTACGTACGTAAAAAAGTGTGATCCCCCCCCCCCC",
                &contigs, &seqs);
  ExamplesGeneratorPeer::SetRefReader(
      generator,
      std::move(
          nucleus::InMemoryFastaReader::Create(contigs, seqs).ValueOrDie()));

  // SNP A>T and insertion A>AGG at position 20, giving the alt combinations
  // {T}, {AGG} and {T, AGG}.
  DeepVariantCall candidate =
      MakeDeepVariantCall(MakeVariant("A", {"T", "AGG"}, 20));
  // Reads cover chr1:8-35: two support the SNP, two the insertion, one is ref.
  std::vector<Read> reads = {
      MakeRead("chr1", 8, "TTACGTACGTAATAAAGTGTGATCCCC", {"27M"}, "snp_1"),
      MakeRead("chr1", 8, "TTACGTACGTAATAAAGTGTGATCCCC", {"27M"}, "snp_2"),
      MakeRead("chr1", 8, "TTACGTACGTAAAGGAAAGTGTGATCCCC", {"13M", "2I", "14M"},
               "ins_1"),
      MakeRead("chr1", 8, "TTACGTACGTAAAGGAAAGTGTGATCCCC", {"13M", "2I", "14M"},
               "ins_2"),
      MakeRead("chr1", 8, "TTACGTACGTAAAAAAGTGTGATCCCC", {"27M"}, "ref_1"),
  };
  std::vector<int64_t> original_start_positions(reads.size(), 8);
  Range region{"chr1", 8, 35};
  const std::vector<std::vector<std::string>> alt_combinations = {
      {"T"}, {"AGG"}, {"T", "AGG"}};

  // Builds the alt images of every alt combination with the given cache.
  auto build_images = [&](ExamplesGenerator::RealignedReadsByAlt* cache) {
    std::vector<std::vector<std::vector<std::unique_ptr<ImageRow>>>> images;
    for (const auto& alt_combination : alt_combinations) {
      ExamplesGenerator::RealignedReadsByAlt fresh_cache;
      ExamplesGenerator::RealignedReadsByAlt& use_cache =
          cache != nullptr ? *cache : fresh_cache;
      std::vector<std::vector<std::unique_ptr<ImageRow>>> alt_images(2);
      std::vector<int64_t> start_positions = original_start_positions;
      ExamplesGeneratorPeer::CallCreateAltAlignedImages(
          generator, candidate, alt_combination, reads, /*sample_order=*/0,
          region, alt_images, /*mean_coverage=*/0.0, use_cache,
          &start_positions);
      if (cache == nullptr) {
        // Without a shared cache, every alt of the combination is realigned.
        EXPECT_EQ(fresh_cache.size(), alt_combination.size());
      }
      images.push_back(std::move(alt_images));
    }
    return images;
  };

  // Uncached: a fresh cache for every alt combination.
  auto uncached = build_images(nullptr);
  // Cached: one cache shared by all alt combinations of the candidate.
  ExamplesGenerator::RealignedReadsByAlt shared_cache;
  auto cached = build_images(&shared_cache);
  EXPECT_EQ(shared_cache.size(), 2);
  EXPECT_TRUE(shared_cache.contains("T"));
  EXPECT_TRUE(shared_cache.contains("AGG"));

  ASSERT_EQ(cached.size(), uncached.size());
  for (size_t c = 0; c < alt_combinations.size(); ++c) {
    ASSERT_EQ(cached[c].size(), 2);
    for (size_t alt_image_num = 0; alt_image_num < 2; ++alt_image_num) {
      const auto& cached_rows = cached[c][alt_image_num];
      const auto& uncached_rows = uncached[c][alt_image_num];
      // Every alt in the combination produces an image with read rows.
      EXPECT_EQ(cached_rows.empty(),
                alt_image_num >= alt_combinations[c].size());
      ASSERT_EQ(cached_rows.size(), uncached_rows.size());
      for (size_t r = 0; r < cached_rows.size(); ++r) {
        if (cached_rows[r] == nullptr || uncached_rows[r] == nullptr) {
          EXPECT_EQ(cached_rows[r], uncached_rows[r]);
        } else {
          EXPECT_TRUE(*cached_rows[r] == *uncached_rows[r]);
        }
      }
    }
  }
}

struct GetReferenceBasesForPileupTestData {
  int variant_start;
  std::string expected_reference_bases;
};

class GetReferenceBasesForPileupTest
    : public testing::TestWithParam<GetReferenceBasesForPileupTestData> {};

TEST_P(GetReferenceBasesForPileupTest, GetReferenceBasesForPileupTestCases) {
  const GetReferenceBasesForPileupTestData& param = GetParam();
  MakeExamplesOptions options;
  options.mutable_pic_options()->set_width(21);
  options.mutable_pic_options()->set_alt_aligned_pileup("none");
  ExamplesGenerator generator(options, {{"main_sample", "name.tfrecord.gz"}},
                              /*test_mode=*/true);
  // Create InMemory reference of 21 bases.
  int kNum = 1;
  std::vector<ContigInfo> contigs(kNum);
  std::vector<ReferenceSequence> seqs(kNum);
  CreateTestSeq("chr1", 0, 0, 21, "AGTGGGGGGGGGATGGGGGTG", &contigs, &seqs);
  ExamplesGeneratorPeer::SetRefReader(
      generator,
      std::move(
          nucleus::InMemoryFastaReader::Create(contigs, seqs).ValueOrDie()));

  Variant variant = MakeVariant("A", {"T"}, param.variant_start);

  std::string reference_bases =
      ExamplesGeneratorPeer::CallGetReferenceBasesForPileup(generator, variant);
  EXPECT_EQ(reference_bases, param.expected_reference_bases);
};

INSTANTIATE_TEST_SUITE_P(
    GetReferenceBasesForPileupTests, GetReferenceBasesForPileupTest,
    ValuesIn(std::vector<GetReferenceBasesForPileupTestData>({
        {
            // Variant is in the center of the contig, no padding needed.
            .variant_start = 10,
            .expected_reference_bases = "AGTGGGGGGGGGATGGGGGTG",
        },
        {
            // Variant is close to the start of the contig, left padding needed.
            .variant_start = 5,
            .expected_reference_bases = "NNNNNAGTGGGGGGGGGATGG",
        },
        {
            // Variant is close to the end of the contig, right padding needed.
            .variant_start = 16,
            .expected_reference_bases = "GGGGGGATGGGGGTGNNNNNN",
        },
    })));

TEST(InMemoryReaderTest, ExcludesReadsOverlappingOnlyViaSkip) {
  Read unspliced =
      MakeRead("chr1", 10, std::string(30, 'A'), {"30M"}, "unspliced");
  Read spliced = MakeRead("chr1", 10, std::string(20, 'A'),
                          {"10M", "100N", "10M"}, "spliced");
  std::vector<const Read*> input_read_ptrs = {&unspliced, &spliced};
  InMemoryReader reader(input_read_ptrs);

  // Both reads overlap Exon 1 [12, 18).
  EXPECT_THAT(reader.Query(Range{"chr1", 12, 18}),
              testing::ElementsAre(&unspliced, &spliced));

  // Query [50, 60) falls inside the 100N intron [20, 120) of `spliced`.
  EXPECT_TRUE(reader.Query(Range{"chr1", 50, 60}).empty());

  // Query [122, 128) overlaps Exon 2 [120, 130) of `spliced`.
  EXPECT_THAT(reader.Query(Range{"chr1", 122, 128}),
              testing::ElementsAre(&spliced));
}

}  // namespace deepvariant
}  // namespace genomics
}  // namespace learning
