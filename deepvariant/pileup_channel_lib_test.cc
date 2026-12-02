/*
 * Copyright 2021 Google LLC.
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

#include "deepvariant/pileup_channel_lib.h"

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "deepvariant/channels/allele_frequency_channel.h"
#include "deepvariant/channels/allele_sample_probability_channel.h"
#include "deepvariant/channels/avg_base_quality_channel.h"
#include "deepvariant/channels/blank_channel.h"
#include "deepvariant/channels/channel.h"
#include "deepvariant/channels/gap_compressed_identity_channel.h"
#include "deepvariant/channels/gc_content_channel.h"
#include "deepvariant/channels/haplotype_tag_channel.h"
#include "deepvariant/channels/homopolymer_weighted_channel.h"
#include "deepvariant/channels/identity_channel.h"
#include "deepvariant/channels/insert_size_channel.h"
#include "deepvariant/channels/is_homopolymer_channel.h"
#include "deepvariant/channels/mapping_quality_channel.h"
#include "deepvariant/channels/read_mapping_percent_channel.h"
#include "deepvariant/channels/read_supports_variant_channel.h"
#include "deepvariant/channels/read_supports_variant_fuzzy_channel.h"
#include "deepvariant/channels/strand_channel.h"
#include "deepvariant/channels/supplementary_alignment_channel.h"
#include "deepvariant/deep_variant_call_struct.h"
#include "deepvariant/protos/deepvariant.pb.h"
#include "deepvariant/testing_utils.h"
#include "tensorflow/core/platform/test.h"
#include "absl/container/flat_hash_set.h"
#include "third_party/nucleus/io/read_struct.h"
#include "third_party/nucleus/protos/cigar.pb.h"
#include "third_party/nucleus/protos/struct.pb.h"

using Read = nucleus::ReadStruct;

namespace learning {
namespace genomics {
namespace deepvariant {

using ::testing::ValuesIn;

TEST(BaseColor, A) {
  PileupImageOptions options{};
  options.set_base_color_offset_a_and_g(1);
  options.set_base_color_stride(1);
  Channels channel_set{options};
  std::uint8_t color = channel_set.BaseColor('A', options);
  EXPECT_EQ(color, 4);
}

TEST(BaseColor, T) {
  PileupImageOptions options{};
  options.set_base_color_offset_t_and_c(1);
  options.set_base_color_stride(1);
  Channels channel_set{options};
  std::uint8_t color = channel_set.BaseColor('T', options);
  EXPECT_EQ(color, 2);
}

TEST(BaseColor, G) {
  PileupImageOptions options{};
  options.set_base_color_offset_a_and_g(1);
  options.set_base_color_stride(1);
  Channels channel_set{options};
  std::uint8_t color = channel_set.BaseColor('G', options);
  EXPECT_EQ(color, 3);
}

TEST(BaseColor, C) {
  PileupImageOptions options{};
  options.set_base_color_offset_t_and_c(1);
  options.set_base_color_stride(1);
  Channels channel_set{options};
  std::uint8_t color = channel_set.BaseColor('C', options);
  EXPECT_EQ(color, 1);
}

TEST(BaseColorVector, ATGC) {
  PileupImageOptions options{};
  options.set_base_color_offset_a_and_g(1);
  options.set_base_color_offset_t_and_c(1);
  options.set_base_color_stride(1);
  Channels channel_set{options};

  std::vector<std::uint8_t> expect_vector{4, 2, 3, 1};
  std::vector<std::uint8_t> colors_vector =
      channel_set.BaseColorVector("ATGC", options);
  EXPECT_EQ(colors_vector, expect_vector);
}

TEST(StrandColor, PositiveStrand) {
  PileupImageOptions options{};
  options.set_positive_strand_color(10);
  options.set_negative_strand_color(20);
  StrandChannel channel(/*width=*/100, options);
  std::uint8_t sc = channel.StrandColor(true);
  EXPECT_EQ(sc, 10);
}

TEST(StrandColor, NegativeStrand) {
  PileupImageOptions options{};

  options.set_positive_strand_color(10);
  options.set_negative_strand_color(20);
  StrandChannel channel(/*width=*/100, options);
  std::uint8_t sc = channel.StrandColor(false);
  EXPECT_EQ(sc, 20);
}

TEST(ReadSupportsAlt, AlleleUnsupporting) {
  PileupImageOptions options{};
  ReadSupportsVariantChannel channel(/*width=*/100, options);
  Read read = MakeRead("chr1", 1, "GGGCGCTTTT", {"8M"}, "test_read");
  DeepVariantCall dv_call = DeepVariantCall::default_instance();
  std::vector<std::string> alt_alleles = {};

  std::uint8_t rsa = channel.ReadSupportsAlt(dv_call, read, alt_alleles);
  EXPECT_EQ(rsa, 0);
}

TEST(ReadSupportsAlt, AlleleSupporting) {
  PileupImageOptions options{};
  ReadSupportsVariantChannel channel(/*width=*/100, options);
  Read read = MakeRead("chr1", 1, "GGGCGCTTTT", {"8M"}, "FRAG1");
  read.read_number = 1;

  DeepVariantCall_SupportingReads dv_supporting_reads =
      DeepVariantCall_SupportingReads::default_instance();
  dv_supporting_reads.add_read_names("FRAG1/1");

  DeepVariantCall dv_call = DeepVariantCall::default_instance();

  dv_call.mutable_variant()->mutable_alternate_bases()->Add("GGGCGCATT");

  dv_call.mutable_allele_support()->insert(
      google::protobuf::MapPair<std::string, DeepVariantCall_SupportingReads>(
          "GGGCGCATT", dv_supporting_reads));

  std::vector<std::string> alt_alleles = {"GGGCGCATT"};

  std::uint8_t rsa = channel.ReadSupportsAlt(dv_call, read, alt_alleles);
  EXPECT_EQ(rsa, 1);
}

TEST(ReadSupportsAlt, OtherAlleleSupporting) {
  PileupImageOptions options{};
  ReadSupportsVariantChannel channel(/*width=*/100, options);
  Read read = MakeRead("chr1", 1, "GGGCGCTTTT", {"8M"}, "FRAG2");
  read.read_number = 2;

  DeepVariantCall_SupportingReads dv_supporting_reads =
      DeepVariantCall_SupportingReads::default_instance();
  dv_supporting_reads.add_read_names("FRAG2/2");

  DeepVariantCall dv_call = DeepVariantCall::default_instance();

  dv_call.mutable_variant()->mutable_alternate_bases()->Add("GGGCGCATT");

  dv_call.mutable_allele_support()->insert(
      google::protobuf::MapPair<std::string, DeepVariantCall_SupportingReads>(
          "GGGCGCATT", dv_supporting_reads));

  std::vector<std::string> alt_alleles = {};

  std::uint8_t rsa = channel.ReadSupportsAlt(dv_call, read, alt_alleles);
  EXPECT_EQ(rsa, 2);
}

TEST(ReadSupportsAltFuzzy, AlleleUnsupporting) {
  PileupImageOptions options{};
  ReadSupportsVariantFuzzyChannel channel(/*width=*/100, options);
  Read read = MakeRead("chr1", 1, "GGGCGCTTTT", {"8M"}, "test_read");
  DeepVariantCall dv_call = DeepVariantCall::default_instance();
  std::vector<std::string> alt_alleles = {};

  std::uint8_t rsa = channel.ReadSupportsAlt(dv_call, read, alt_alleles);
  EXPECT_EQ(rsa, 0);
}

TEST(ReadSupportsAltFuzzy, AlleleSupporting) {
  PileupImageOptions options{};
  ReadSupportsVariantFuzzyChannel channel(/*width=*/100, options);
  Read read = MakeRead("chr1", 1, "GGGCGCTTTT", {"8M"}, "FRAG1");
  read.read_number = 1;

  DeepVariantCall_SupportingReads dv_supporting_reads =
      DeepVariantCall_SupportingReads::default_instance();
  dv_supporting_reads.add_read_names("FRAG1/1");

  DeepVariantCall dv_call = DeepVariantCall::default_instance();

  dv_call.mutable_variant()->mutable_alternate_bases()->Add("GGGCGCATT");

  dv_call.mutable_allele_support()->insert(
      google::protobuf::MapPair<std::string, DeepVariantCall_SupportingReads>(
          "GGGCGCATT", dv_supporting_reads));

  std::vector<std::string> alt_alleles = {"GGGCGCATT"};

  std::uint8_t rsa = channel.ReadSupportsAlt(dv_call, read, alt_alleles);
  EXPECT_EQ(rsa, 1);
}

TEST(ReadSupportsAltFuzzy, OtherAlleleSupporting) {
  PileupImageOptions options{};
  ReadSupportsVariantFuzzyChannel channel(/*width=*/100, options);
  Read read = MakeRead("chr1", 1, "GGGCGCTTTT", {"8M"}, "FRAG2");
  read.read_number = 2;

  DeepVariantCall_SupportingReads dv_supporting_reads =
      DeepVariantCall_SupportingReads::default_instance();
  dv_supporting_reads.add_read_names("FRAG2/2");

  DeepVariantCall dv_call = DeepVariantCall::default_instance();

  dv_call.mutable_variant()->mutable_alternate_bases()->Add("GGGCGCATT");

  dv_call.mutable_allele_support()->insert(
      google::protobuf::MapPair<std::string, DeepVariantCall_SupportingReads>(
          "GGGCGCATT", dv_supporting_reads));

  std::vector<std::string> alt_alleles = {};

  std::uint8_t rsa = channel.ReadSupportsAlt(dv_call, read, alt_alleles);
  EXPECT_EQ(rsa, 0);
}

TEST(ReadSupportsAltFuzzy, OtherAlleleFuzzySupporting) {
  PileupImageOptions options{};
  ReadSupportsVariantFuzzyChannel channel(/*width=*/100, options);
  // Creating 3 reads that support different alt alleles.
  Read read_1 = MakeRead("chr1", 1, "GGGCGCTT", {"8M"}, "Read1", /*hp_tag=*/1);
  read_1.read_number = 1;
  Read read_2 = MakeRead("chr1", 1, "GGGCGCT", {"8M"}, "Read2", /*hp_tag=*/1);
  read_2.read_number = 1;
  Read read_3 = MakeRead("chr1", 1, "GGGCGCTTT", {"8M"}, "Read3", /*hp_tag=*/1);
  read_3.read_number = 1;
  // Read4 supports allele on a different phase.
  Read read_4 = MakeRead("chr1", 1, "GGGCGC", {"8M"}, "Read4", /*hp_tag=*/2);
  read_4.read_number = 1;

  DeepVariantCall_SupportingReads dv_supporting_reads_1 =
      DeepVariantCall_SupportingReads::default_instance();
  dv_supporting_reads_1.add_read_names("Read1/1");
  DeepVariantCall_SupportingReads dv_supporting_reads_2 =
      DeepVariantCall_SupportingReads::default_instance();
  dv_supporting_reads_2.add_read_names("Read2/1");
  DeepVariantCall_SupportingReads dv_supporting_reads_3 =
      DeepVariantCall_SupportingReads::default_instance();
  dv_supporting_reads_3.add_read_names("Read3/1");
  DeepVariantCall_SupportingReads dv_supporting_reads_4 =
      DeepVariantCall_SupportingReads::default_instance();
  dv_supporting_reads_4.add_read_names("Read4/1");

  DeepVariantCall dv_call = DeepVariantCall::default_instance();

  dv_call.mutable_variant()->mutable_alternate_bases()->Add("GGGCGCATT");
  // 1-base shorter alt
  dv_call.mutable_variant()->mutable_alternate_bases()->Add("GGGCGCAT");
  // 1-base longer alt
  dv_call.mutable_variant()->mutable_alternate_bases()->Add("GGGCGCATTT");
  // 2-base shorter alt. This alt allele has different HP tag.
  dv_call.mutable_variant()->mutable_alternate_bases()->Add("GGGCGCA");

  // Add HP tags to the variant, hp tags are set per alt allele.
  auto alt_ps_field =
      (*dv_call.mutable_variant()->mutable_info())["ALT_PS"].add_values();
  alt_ps_field->set_int_value(1);
  alt_ps_field =
      (*dv_call.mutable_variant()->mutable_info())["ALT_PS"].add_values();
  alt_ps_field->set_int_value(1);
  alt_ps_field =
      (*dv_call.mutable_variant()->mutable_info())["ALT_PS"].add_values();
  alt_ps_field->set_int_value(1);
  // HP tag is set to 2 for the last allele.
  alt_ps_field =
      (*dv_call.mutable_variant()->mutable_info())["ALT_PS"].add_values();
  alt_ps_field->set_int_value(2);

  dv_call.mutable_allele_support()->insert(
      google::protobuf::MapPair<std::string, DeepVariantCall_SupportingReads>(
          "GGGCGCATT", dv_supporting_reads_1));
  dv_call.mutable_allele_support()->insert(
      google::protobuf::MapPair<std::string, DeepVariantCall_SupportingReads>(
          "GGGCGCAT", dv_supporting_reads_2));
  dv_call.mutable_allele_support()->insert(
      google::protobuf::MapPair<std::string, DeepVariantCall_SupportingReads>(
          "GGGCGCATTT", dv_supporting_reads_3));
  dv_call.mutable_allele_support()->insert(
      google::protobuf::MapPair<std::string, DeepVariantCall_SupportingReads>(
          "GGGCGCA", dv_supporting_reads_4));

  // Creating pileup with 1 alt allele.
  std::vector<std::string> alt_alleles = {"GGGCGCATT"};

  // Read1 supports the alt allele in the pileup.
  std::uint8_t rsa = channel.ReadSupportsAlt(dv_call, read_1, alt_alleles);
  EXPECT_EQ(rsa, 1);
  // Read2 fuzzy supports the alt allele in the pileup.
  rsa = channel.ReadSupportsAlt(dv_call, read_2, alt_alleles);
  EXPECT_EQ(rsa, 10);
  // Read3 fuzzy supports the alt allele in the pileup.
  rsa = channel.ReadSupportsAlt(dv_call, read_3, alt_alleles);
  EXPECT_EQ(rsa, 10);
  // Read4 fuzzy supports the alt allele in the pileup but has different HP tag.
  rsa = channel.ReadSupportsAlt(dv_call, read_4, alt_alleles);
  EXPECT_EQ(rsa, 0);
}

TEST(MatchesRefColor, BaseMatch) {
  PileupImageOptions options{};
  Channels channel_set{options};
  options.set_reference_matching_read_alpha(1);
  options.set_reference_mismatching_read_alpha(0);
  int match = channel_set.MatchesRefColor(true, options);
  EXPECT_EQ(match, kMaxPixelValueAsFloat);
}

TEST(MatchesRefColor, BaseMistmatch) {
  PileupImageOptions options{};
  Channels channel_set{options};
  options.set_reference_matching_read_alpha(0);
  options.set_reference_mismatching_read_alpha(1);
  int match = channel_set.MatchesRefColor(false, options);
  EXPECT_EQ(match, kMaxPixelValueAsFloat);
}

TEST(MatchesRefColor, BaseMaxInsertionLengthMatch) {
  PileupImageOptions options{};
  Channels channel_set{options};
  options.set_reference_matching_read_alpha(1);
  options.set_reference_mismatching_read_alpha(0);
  int match = channel_set.MatchesRefColor(true, options);
  EXPECT_EQ(match, kMaxPixelValueAsFloat);
}

TEST(MatchesRefColor, BaseMaxInsertionLengthMismatch) {
  PileupImageOptions options{};
  Channels channel_set{options};
  options.set_reference_matching_read_alpha(0);
  options.set_reference_mismatching_read_alpha(1);
  int match = channel_set.MatchesRefColor(false, options);
  EXPECT_EQ(match, kMaxPixelValueAsFloat);
}

TEST(SupportsAltColor, AlleleSupporting) {
  PileupImageOptions options{};
  options.set_allele_unsupporting_read_alpha(1.0);
  options.set_allele_supporting_read_alpha(0.0);
  options.set_other_allele_supporting_read_alpha(0.0);
  ReadSupportsVariantChannel channel(/*width=*/100, options);
  std::uint8_t sac = channel.SupportsAltColor(0);
  EXPECT_EQ(sac, kMaxPixelValueAsFloat);
}

TEST(SupportsAltColor, AlleleUnsupporting) {
  PileupImageOptions options{};
  options.set_allele_unsupporting_read_alpha(0.0);
  options.set_allele_supporting_read_alpha(1.0);
  options.set_other_allele_supporting_read_alpha(0.0);
  ReadSupportsVariantChannel channel(/*width=*/100, options);
  std::uint8_t sac = channel.SupportsAltColor(1);
  EXPECT_EQ(sac, kMaxPixelValueAsFloat);
}

TEST(SupportsAltColor, OtherAlleleSupporting) {
  PileupImageOptions options{};
  options.set_allele_unsupporting_read_alpha(0.0);
  options.set_allele_supporting_read_alpha(0.0);
  options.set_other_allele_supporting_read_alpha(1.0);
  ReadSupportsVariantChannel channel(/*width=*/100, options);
  std::uint8_t sac = channel.SupportsAltColor(2);
  EXPECT_EQ(sac, kMaxPixelValueAsFloat);
}

TEST(ReadMappingPercentTest, BasicCase) {
  PileupImageOptions options{};
  ReadMappingPercentChannel channel(/*width=*/100, options);
  Read read = MakeRead("chr1", 1, "AAAAATTTTT", {"5M", "5D"}, "test_read");
  std::uint8_t rmp = channel.ReadMappingPercent(read);
  EXPECT_EQ(rmp, 50);
}

TEST(AvgBaseQualityTest, BasicCase) {
  PileupImageOptions options{};
  AvgBaseQualityChannel channel(/*width=*/100, options);
  Read read = MakeRead("chr1", 1, "AAAAATTTTT", {"10M"}, "test_read");
  for (size_t i = 0; i < read.aligned_sequence.size(); ++i) {
    read.aligned_quality[i] = i + 1;
  }
  std::uint8_t rmp = channel.AvgBaseQuality(read);
  EXPECT_EQ(rmp, 5);
}

TEST(AvgBaseQualityTest, BaseQualityTooHigh) {
  PileupImageOptions options{};
  AvgBaseQualityChannel channel(/*width=*/100, options);
  Read read = MakeRead("chr1", 1, "AAAAATTTTT", {"10M"}, "test_read");
  for (size_t i = 0; i < read.aligned_sequence.size(); ++i) {
    read.aligned_quality[i] = 100;
  }
  EXPECT_DEATH(channel.AvgBaseQuality(read),
               "Encountered base quality outside of bounds");
}

TEST(IdentityTest, BasicCase) {
  PileupImageOptions options{};
  IdentityChannel channel(/*width=*/100, options);
  Read read =
      MakeRead("chr1", 1, "AAAAATTTTT", {"5M", "1I", "4M"}, "test_read");
  std::uint8_t id = channel.Identity(read);
  EXPECT_EQ(id, 90);
}

TEST(IdentityTest, PacBioStyleCigar) {
  PileupImageOptions options{};
  IdentityChannel channel(/*width=*/100, options);
  Read read =
      MakeRead("chr1", 1, "AAAAATTTTT", {"5=", "1X", "4="}, "test_read");
  std::uint8_t id = channel.Identity(read);
  EXPECT_EQ(id, 90);
}

TEST(GapCompressedIdentityTest, InsertionCase) {
  PileupImageOptions options{};
  GapCompressedIdentityChannel channel(/*width=*/100, options);
  Read read =
      MakeRead("chr1", 1, "AAAAATTTTT", {"3M", "4I", "3M"}, "test_read");
  std::uint8_t id = channel.GapCompressedIdentity(read);
  EXPECT_EQ(id, 85);
}

TEST(GapCompressedIdentityTest, DeletionCase) {
  PileupImageOptions options{};
  GapCompressedIdentityChannel channel(/*width=*/100, options);
  Read read =
      MakeRead("chr1", 1, "AAAAATTTTT", {"3M", "4D", "3M"}, "test_read");
  std::uint8_t id = channel.GapCompressedIdentity(read);
  EXPECT_EQ(id, 85);
}

TEST(GapCompressedIdentityTest, PacBioStyleCigar) {
  PileupImageOptions options{};
  GapCompressedIdentityChannel channel(/*width=*/100, options);
  Read read =
      MakeRead("chr1", 1, "AAAAATTTTT", {"3=", "2X", "2I", "3="}, "test_read");
  std::uint8_t id = channel.GapCompressedIdentity(read);
  EXPECT_EQ(id, 66);
}

TEST(GcContestTest, AllGc) {
  PileupImageOptions options{};
  GcContentChannel channel(/*width=*/100, options);
  Read read = MakeRead("chr1", 1, "GGGGGCCCCC", {"10M"}, "test_read");
  std::uint8_t gc = channel.GcContent(read);
  EXPECT_EQ(gc, 100);
}

TEST(GcContestTest, HalfGc) {
  PileupImageOptions options{};
  GcContentChannel channel(/*width=*/100, options);
  Read read = MakeRead("chr1", 1, "GGGGGTTTTT", {"10M"}, "test_read");
  std::uint8_t gc = channel.GcContent(read);
  EXPECT_EQ(gc, 50);
}

TEST(IsHomoPolymerTest, IsHomopolymerBeginning) {
  PileupImageOptions options{};
  IsHomopolymerChannel channel(/*width=*/100, options);
  Read read = MakeRead("chr1", 1, "GGGATAATA", {"9M"}, "test_read");
  std::vector<std::uint8_t> is_homopolymer = channel.IsHomopolymer(read);
  std::vector<std::uint8_t> expected{1, 1, 1, 0, 0, 0, 0, 0, 0};
  EXPECT_EQ(is_homopolymer, expected);
}

TEST(IsHomoPolymerTest, IsHomopolymerMiddle) {
  PileupImageOptions options{};
  IsHomopolymerChannel channel(/*width=*/100, options);
  Read read = MakeRead("chr1", 1, "ATTGGGTTA", {"9M"}, "test_read");
  std::vector<std::uint8_t> is_homopolymer = channel.IsHomopolymer(read);
  std::vector<std::uint8_t> expected{0, 0, 0, 1, 1, 1, 0, 0, 0};
  EXPECT_EQ(is_homopolymer, expected);
}

TEST(IsHomoPolymerTest, IsHomopolymerEnd) {
  PileupImageOptions options{};
  IsHomopolymerChannel channel(/*width=*/100, options);
  Read read = MakeRead("chr1", 1, "ATAATAGGG", {"9M"}, "test_read");
  std::vector<std::uint8_t> is_homopolymer = channel.IsHomopolymer(read);
  std::vector<std::uint8_t> expected{0, 0, 0, 0, 0, 0, 1, 1, 1};
  EXPECT_EQ(is_homopolymer, expected);
}

TEST(IsHomoPolymerTest, IsHomopolymerAll) {
  PileupImageOptions options{};
  IsHomopolymerChannel channel(/*width=*/100, options);
  Read read = MakeRead("chr1", 1, "AAAAAAAAA", {"9M"}, "test_read");
  std::vector<std::uint8_t> is_homopolymer = channel.IsHomopolymer(read);
  std::vector<std::uint8_t> expected{1, 1, 1, 1, 1, 1, 1, 1, 1};
  EXPECT_EQ(is_homopolymer, expected);
}

TEST(HomoPolymerWeightedTest, BasicCase) {
  PileupImageOptions options{};
  HomopolymerWeightedChannel channel(/*width=*/100, options);
  Read read = MakeRead("chr1", 1, "GATTGGGCCCCAAAAA", {"15M"}, "test_read");
  std::vector<std::uint8_t> w_homopolymer = channel.HomopolymerWeighted(read);
  std::vector<std::uint8_t> expected{1, 1, 2, 2, 3, 3, 3, 4,
                                     4, 4, 4, 5, 5, 5, 5, 5};
  EXPECT_EQ(w_homopolymer, expected);
}

TEST(HomoPolymerWeightedTest, WeightedHomoPolymerMax) {
  PileupImageOptions options{};
  HomopolymerWeightedChannel channel(/*width=*/100, options);
  std::string bases;
  bases.insert(0, 20, 'A');
  bases.insert(0, 10, 'G');
  Read read = MakeRead("chr1", 1, bases, {"60M"}, "test_read");
  std::vector<std::uint8_t> w_homopolymer = channel.HomopolymerWeighted(read);
  std::vector<std::uint8_t> expected;
  expected.insert(expected.begin(), 20, 20);
  expected.insert(expected.begin(), 10, 10);
  EXPECT_EQ(w_homopolymer, expected);
}

TEST(ReadInsertSizeTest, BasicCase) {
  PileupImageOptions options{};
  InsertSizeChannel channel(/*width=*/100, options);
  Read read = MakeRead("chr1", 1, "GATTGGGCCCCAAAAA", {"15M"}, "test_read");
  read.fragment_length = 22;
  std::vector<std::uint8_t> w_insert_size = channel.ReadInsertSize(read);
  std::vector<std::uint8_t> expected{5, 5, 5, 5, 5, 5, 5, 5,
                                     5, 5, 5, 5, 5, 5, 5, 5};
  EXPECT_EQ(w_insert_size, expected);
}

TEST(ReadInsertSizeTest, NegativeValueCase) {
  PileupImageOptions options{};
  InsertSizeChannel channel(/*width=*/100, options);
  Read read = MakeRead("chr1", 1, "GATTGGGCCCCAAAAA", {"15M"}, "test_read");
  read.fragment_length = -22;
  std::vector<std::uint8_t> w_insert_size = channel.ReadInsertSize(read);
  std::vector<std::uint8_t> expected{5, 5, 5, 5, 5, 5, 5, 5,
                                     5, 5, 5, 5, 5, 5, 5, 5};
  EXPECT_EQ(w_insert_size, expected);
}

TEST(ReadInsertSizeTest, ExceedsLimit) {
  PileupImageOptions options{};
  InsertSizeChannel channel(/*width=*/100, options);
  Read read = MakeRead("chr1", 1, "GATTGGGCCCCAAAAA", {"15M"}, "test_read");
  read.fragment_length = 1001;
  std::vector<std::uint8_t> w_insert_size = channel.ReadInsertSize(read);
  std::vector<std::uint8_t> expected{254, 254, 254, 254, 254, 254, 254, 254,
                                     254, 254, 254, 254, 254, 254, 254, 254};
  EXPECT_EQ(w_insert_size, expected);
}

TEST(ReadInsertSizeTest, NoValue) {
  PileupImageOptions options{};
  InsertSizeChannel channel(/*width=*/100, options);
  Read read = MakeRead("chr1", 1, "GATTGGGCCCCAAAAA", {"15M"}, "test_read");
  std::vector<std::uint8_t> w_insert_size = channel.ReadInsertSize(read);
  std::vector<std::uint8_t> expected{0, 0, 0, 0, 0, 0, 0, 0,
                                     0, 0, 0, 0, 0, 0, 0, 0};
  EXPECT_EQ(w_insert_size, expected);
}

TEST(SupplementaryAlignmentChannelTest, ReadIsSupplementary) {
  PileupImageOptions options;
  options.set_allele_unsupporting_read_alpha(0.0);
  options.set_allele_supporting_read_alpha(1.0);
  SupplementaryAlignmentChannel channel(/*width=*/1, options);
  std::vector<unsigned char> data(1);
  Read read = MakeRead("chr1", 1, "A", {"1M"}, "test_read");
  read.supplementary_alignment = true;
  channel.FillReadBase(data, 0, 'A', 'A', 0, read, 0, DeepVariantCallStruct(),
                       {});
  EXPECT_EQ(data[0], 254);
}

TEST(SupplementaryAlignmentChannelTest, ReadIsNotSupplementary) {
  PileupImageOptions options;
  options.set_allele_unsupporting_read_alpha(0.0);
  options.set_allele_supporting_read_alpha(1.0);
  SupplementaryAlignmentChannel channel(/*width=*/1, options);
  std::vector<unsigned char> data(1);
  Read read = MakeRead("chr1", 1, "A", {"1M"}, "test_read");
  read.supplementary_alignment = false;
  channel.FillReadBase(data, 0, 'A', 'A', 0, read, 0, DeepVariantCallStruct(),
                       {});
  EXPECT_EQ(data[0], 0);
}

TEST(AlleleSampleProbabilityChannelTest, ReadSupportsAlt) {
  PileupImageOptions options;
  AlleleSampleProbabilityChannel channel(/*width=*/1, options);
  std::vector<unsigned char> data(1);
  Read read = MakeRead("chr1", 1, "A", {"1M"}, "read1");

  DeepVariantCall dv_call;
  (*dv_call.mutable_allele_support())["A"].add_read_names("read1/0");
  (*dv_call.mutable_allele_support())["A"].add_read_names("read2/0");
  dv_call.add_ref_support("read3/0");

  channel.FillReadBase(data, 0, 'A', 'A', 0, read, 0,
                       DeepVariantCallStruct::FromProto(dv_call), {});
  // 2 reads support alt "A", 1 read supports ref. Total reads = 3.
  // The read "read1" supports alt "A", which has 2 supporting reads.
  // So, the value should be sqrt(2/3) * 254 = 207.
  EXPECT_EQ(data[0], 207);
}

TEST(AlleleSampleProbabilityChannelTest, ReadSupportsRef) {
  PileupImageOptions options;
  AlleleSampleProbabilityChannel channel(/*width=*/1, options);
  std::vector<unsigned char> data(1);
  Read read = MakeRead("chr1", 1, "A", {"1M"}, "read3");

  DeepVariantCall dv_call;
  (*dv_call.mutable_allele_support())["A"].add_read_names("read1/0");
  (*dv_call.mutable_allele_support())["A"].add_read_names("read2/0");
  dv_call.add_ref_support("read3/0");

  channel.FillReadBase(data, 0, 'A', 'A', 0, read, 0,
                       DeepVariantCallStruct::FromProto(dv_call), {});
  // 2 reads support alt "A", 1 read supports ref. Total reads = 3.
  // The read "read3" supports the ref, which has 1 supporting read.
  // So, the value should be sqrt(1/3) * 254 = 146.
  EXPECT_EQ(data[0], 146);
}

TEST(AlleleSampleProbabilityChannelTest, NoSupportingReads) {
  PileupImageOptions options;
  AlleleSampleProbabilityChannel channel(/*width=*/1, options);
  std::vector<unsigned char> data(1);
  Read read = MakeRead("chr1", 1, "A", {"1M"}, "read4");

  DeepVariantCall dv_call;
  (*dv_call.mutable_allele_support())["A"].add_read_names("read1/0");
  (*dv_call.mutable_allele_support())["A"].add_read_names("read2/0");
  dv_call.add_ref_support("read3/0");

  channel.FillReadBase(data, 0, 'A', 'A', 0, read, 0,
                       DeepVariantCallStruct::FromProto(dv_call), {});
  // The read "read4" is not in the list of supporting reads.
  // The current implementation defaults to ref support, which is 1.
  // So, the value should be sqrt(1/3) * 254 = 146.
  EXPECT_EQ(data[0], 146);
}

TEST(AlleleSampleProbabilityChannelTest, TotalCountsAllAlleleGroups) {
  PileupImageOptions options;
  AlleleSampleProbabilityChannel channel(/*width=*/1, options);

  DeepVariantCall dv_call;
  (*dv_call.mutable_allele_support())["C"].add_read_names("read1/0");
  (*dv_call.mutable_allele_support())["G"].add_read_names("read2/0");
  (*dv_call.mutable_allele_support())["G"].add_read_names("read3/0");
  dv_call.add_ref_support("read4/0");

  // Total is 4 for every read, whatever order allele_support is visited in.
  std::vector<unsigned char> data(1);
  channel.FillReadBase(data, 0, 'C', 'A', 0,
                       MakeRead("chr1", 1, "C", {"1M"}, "read1"), 0,
                       DeepVariantCallStruct::FromProto(dv_call), {});
  // sqrt(1/4) * 254 = 127.
  EXPECT_EQ(data[0], 127);

  channel.FillReadBase(data, 0, 'G', 'A', 0,
                       MakeRead("chr1", 1, "G", {"1M"}, "read2"), 0,
                       DeepVariantCallStruct::FromProto(dv_call), {});
  // sqrt(2/4) * 254 = 179.6, truncated to 179.
  EXPECT_EQ(data[0], 179);
}

struct GetChannelDataTestData {
  absl::flat_hash_set<DeepVariantChannelEnum> channels_enum_to_blank;
};

class GetChannelDataTest
    : public testing::TestWithParam<GetChannelDataTestData> {};

TEST_P(GetChannelDataTest, ReadData) {
  const GetChannelDataTestData& param = GetParam();
  PileupImageOptions options{};
  options.set_mapping_quality_cap(1);
  options.set_positive_strand_color(20);
  options.set_allele_unsupporting_read_alpha(1.0);
  options.set_base_color_offset_a_and_g(1);
  options.set_base_color_offset_t_and_c(1);
  options.set_base_color_stride(1);
  options.set_base_quality_cap(20);
  options.set_reference_matching_read_alpha(1);
  options.set_reference_mismatching_read_alpha(0);

  Channels channel_set{options};
  std::vector<DeepVariantChannelEnum> channel_enums{
      DeepVariantChannelEnum::CH_READ_BASE,
      DeepVariantChannelEnum::CH_BASE_QUALITY,
      DeepVariantChannelEnum::CH_MAPPING_QUALITY,
      DeepVariantChannelEnum::CH_STRAND,
      DeepVariantChannelEnum::CH_READ_SUPPORTS_VARIANT,
      DeepVariantChannelEnum::CH_BASE_DIFFERS_FROM_REF,
      DeepVariantChannelEnum::CH_READ_MAPPING_PERCENT,
      DeepVariantChannelEnum::CH_AVG_BASE_QUALITY,
      DeepVariantChannelEnum::CH_IDENTITY,
      DeepVariantChannelEnum::CH_GAP_COMPRESSED_IDENTITY,
      DeepVariantChannelEnum::CH_GC_CONTENT,
      DeepVariantChannelEnum::CH_IS_HOMOPOLYMER,
      DeepVariantChannelEnum::CH_HOMOPOLYMER_WEIGHTED,
      DeepVariantChannelEnum::CH_BLANK,
      DeepVariantChannelEnum::CH_INSERT_SIZE,
      DeepVariantChannelEnum::CH_SUPPLEMENTARY_ALIGNMENT,
  };

  std::string ref_aligned_sequence = "GGGCGCTTTTAT";
  Read read = MakeRead("chr1", 1, "GGGCGCTTTTAT", {"11M"}, "test_read");
  read.fragment_length = MaxFragmentLength;
  read.aligned_quality = std::string(12, 33);

  DeepVariantCall dv_call = DeepVariantCall::default_instance();
  std::vector<std::string> alt_alleles = {};

  std::vector<std::vector<unsigned char>> data =
      std::vector<std::vector<unsigned char>>(channel_enums.size());
  for (int i = 0; i < channel_enums.size(); ++i) {
    data[i] = std::vector<unsigned char>(ref_aligned_sequence.size());
  }
  channel_set.CalculateChannels(data, channel_enums, read, ref_aligned_sequence,
                                dv_call, alt_alleles, 0,
                                param.channels_enum_to_blank);
  if (!param.channels_enum_to_blank.contains(
          DeepVariantChannelEnum::CH_READ_BASE)) {
    EXPECT_EQ(data[channel_set.GetChannelIndex(
                  DeepVariantChannelEnum::CH_READ_BASE)][11],
              4);
    EXPECT_EQ(data[channel_set.GetChannelIndex(
                  DeepVariantChannelEnum::CH_READ_BASE)][9],
              2);
    EXPECT_EQ(data[channel_set.GetChannelIndex(
                  DeepVariantChannelEnum::CH_READ_BASE)][1],
              3);
    EXPECT_EQ(data[channel_set.GetChannelIndex(
                  DeepVariantChannelEnum::CH_READ_BASE)][4],
              1);
  } else {
    EXPECT_EQ(data[channel_set.GetChannelIndex(
                  DeepVariantChannelEnum::CH_READ_BASE)][11],
              0);
    EXPECT_EQ(data[channel_set.GetChannelIndex(
                  DeepVariantChannelEnum::CH_READ_BASE)][9],
              0);
    EXPECT_EQ(data[channel_set.GetChannelIndex(
                  DeepVariantChannelEnum::CH_READ_BASE)][1],
              0);
    EXPECT_EQ(data[channel_set.GetChannelIndex(
                  DeepVariantChannelEnum::CH_READ_BASE)][4],
              0);
  }
  EXPECT_EQ(data[channel_set.GetChannelIndex(
                DeepVariantChannelEnum::CH_BASE_QUALITY)][1],
            kMaxPixelValueAsFloat);
  if (!param.channels_enum_to_blank.contains(
          DeepVariantChannelEnum::CH_MAPPING_QUALITY)) {
    EXPECT_EQ(data[channel_set.GetChannelIndex(
                  DeepVariantChannelEnum::CH_MAPPING_QUALITY)][1],
              static_cast<std::uint8_t>(kMaxPixelValueAsFloat));
  } else {
    EXPECT_EQ(data[channel_set.GetChannelIndex(
                  DeepVariantChannelEnum::CH_MAPPING_QUALITY)][1],
              0);
  }
  EXPECT_EQ(
      data[channel_set.GetChannelIndex(DeepVariantChannelEnum::CH_STRAND)][1],
      20);
  EXPECT_EQ(data[channel_set.GetChannelIndex(
                DeepVariantChannelEnum::CH_READ_SUPPORTS_VARIANT)][1],
            static_cast<std::uint8_t>(kMaxPixelValueAsFloat));
  EXPECT_EQ(data[channel_set.GetChannelIndex(
                DeepVariantChannelEnum::CH_BASE_DIFFERS_FROM_REF)][1],
            kMaxPixelValueAsFloat);
  EXPECT_EQ(data[channel_set.GetChannelIndex(
                DeepVariantChannelEnum::CH_READ_MAPPING_PERCENT)][3],
            231);
  EXPECT_EQ(data[channel_set.GetChannelIndex(
                DeepVariantChannelEnum::CH_AVG_BASE_QUALITY)][3],
            90);
  EXPECT_EQ(
      data[channel_set.GetChannelIndex(DeepVariantChannelEnum::CH_IDENTITY)][9],
      231);
  EXPECT_EQ(data[channel_set.GetChannelIndex(
                DeepVariantChannelEnum::CH_GAP_COMPRESSED_IDENTITY)][9],
            static_cast<std::uint8_t>(kMaxPixelValueAsFloat));
  EXPECT_EQ(data[channel_set.GetChannelIndex(
                DeepVariantChannelEnum::CH_GC_CONTENT)][3],
            127);
  EXPECT_EQ(data[channel_set.GetChannelIndex(
                DeepVariantChannelEnum::CH_IS_HOMOPOLYMER)][1],
            static_cast<std::uint8_t>(kMaxPixelValueAsFloat));
  EXPECT_EQ(data[channel_set.GetChannelIndex(
                DeepVariantChannelEnum::CH_IS_HOMOPOLYMER)][4],
            0);
  EXPECT_EQ(data[channel_set.GetChannelIndex(
                DeepVariantChannelEnum::CH_HOMOPOLYMER_WEIGHTED)][1],
            25);
  EXPECT_EQ(data[channel_set.GetChannelIndex(
                DeepVariantChannelEnum::CH_HOMOPOLYMER_WEIGHTED)][9],
            33);
  EXPECT_EQ(
      data[channel_set.GetChannelIndex(DeepVariantChannelEnum::CH_BLANK)][1],
      0);
  EXPECT_EQ(data[channel_set.GetChannelIndex(
                DeepVariantChannelEnum::CH_INSERT_SIZE)][1],
            254);
}

INSTANTIATE_TEST_SUITE_P(
    GetChannelDataTests, GetChannelDataTest,
    ValuesIn(std::vector<GetChannelDataTestData>({
        {
            .channels_enum_to_blank = {},
        },
        // Include a base-level test case.
        {
            .channels_enum_to_blank = {DeepVariantChannelEnum::CH_READ_BASE},
        },
        // Include a base-level and a read-level test case.
        {
            .channels_enum_to_blank =
                {DeepVariantChannelEnum::CH_READ_BASE,
                 DeepVariantChannelEnum::CH_MAPPING_QUALITY},
        },
    })));

TEST(GetRefChannelDataTest, ReadData) {
  PileupImageOptions options{};
  options.set_reference_base_quality(20);
  options.set_base_quality_cap(20);
  options.set_allele_unsupporting_read_alpha(1.0);
  options.set_positive_strand_color(20);
  options.set_base_color_offset_a_and_g(1);
  options.set_base_color_offset_t_and_c(1);
  options.set_base_color_stride(1);
  options.set_reference_matching_read_alpha(1.0);

  Channels channel_set{options};
  std::vector<DeepVariantChannelEnum> channel_enums{
      DeepVariantChannelEnum::CH_READ_BASE,
      DeepVariantChannelEnum::CH_BASE_QUALITY,
      DeepVariantChannelEnum::CH_MAPPING_QUALITY,
      DeepVariantChannelEnum::CH_STRAND,
      DeepVariantChannelEnum::CH_READ_SUPPORTS_VARIANT,
      DeepVariantChannelEnum::CH_BASE_DIFFERS_FROM_REF,
      DeepVariantChannelEnum::CH_READ_MAPPING_PERCENT,
      DeepVariantChannelEnum::CH_AVG_BASE_QUALITY,
      DeepVariantChannelEnum::CH_IDENTITY,
      DeepVariantChannelEnum::CH_GAP_COMPRESSED_IDENTITY,
      DeepVariantChannelEnum::CH_GC_CONTENT,
      DeepVariantChannelEnum::CH_IS_HOMOPOLYMER,
      DeepVariantChannelEnum::CH_HOMOPOLYMER_WEIGHTED,
      DeepVariantChannelEnum::CH_BLANK,
      DeepVariantChannelEnum::CH_INSERT_SIZE};

  std::string ref_aligned_sequence = "GGGCGCTTTTAT";
  std::vector<std::vector<unsigned char>> ref_data =
      std::vector<std::vector<unsigned char>>(channel_enums.size());
  for (int i = 0; i < channel_enums.size(); ++i) {
    ref_data[i] = std::vector<unsigned char>(ref_aligned_sequence.size());
  }
  channel_set.CalculateRefRows(ref_data, channel_enums, ref_aligned_sequence);

  EXPECT_EQ(ref_data[channel_set.GetChannelIndex(
                DeepVariantChannelEnum::CH_READ_BASE)][10],
            4);
  EXPECT_EQ(ref_data[channel_set.GetChannelIndex(
                DeepVariantChannelEnum::CH_READ_BASE)][8],
            2);
  EXPECT_EQ(ref_data[channel_set.GetChannelIndex(
                DeepVariantChannelEnum::CH_READ_BASE)][0],
            3);
  EXPECT_EQ(ref_data[channel_set.GetChannelIndex(
                DeepVariantChannelEnum::CH_READ_BASE)][3],
            1);
  EXPECT_EQ(ref_data[channel_set.GetChannelIndex(
                DeepVariantChannelEnum::CH_BASE_QUALITY)][0],
            kMaxPixelValueAsFloat);
  EXPECT_EQ(ref_data[channel_set.GetChannelIndex(
                DeepVariantChannelEnum::CH_MAPPING_QUALITY)][1],
            static_cast<std::uint8_t>(kMaxPixelValueAsFloat));
  EXPECT_EQ(ref_data[channel_set.GetChannelIndex(
                DeepVariantChannelEnum::CH_STRAND)][1],
            20);
  EXPECT_EQ(ref_data[channel_set.GetChannelIndex(
                DeepVariantChannelEnum::CH_READ_SUPPORTS_VARIANT)][1],
            static_cast<std::uint8_t>(kMaxPixelValueAsFloat));
  EXPECT_EQ(ref_data[channel_set.GetChannelIndex(
                DeepVariantChannelEnum::CH_BASE_DIFFERS_FROM_REF)][0],
            kMaxPixelValueAsFloat);
  EXPECT_EQ(ref_data[channel_set.GetChannelIndex(
                DeepVariantChannelEnum::CH_READ_MAPPING_PERCENT)][3],
            static_cast<std::uint8_t>(kMaxPixelValueAsFloat));
  EXPECT_EQ(ref_data[channel_set.GetChannelIndex(
                DeepVariantChannelEnum::CH_AVG_BASE_QUALITY)][3],
            static_cast<std::uint8_t>(kMaxPixelValueAsFloat));
  EXPECT_EQ(ref_data[channel_set.GetChannelIndex(
                DeepVariantChannelEnum::CH_IDENTITY)][9],
            254);
  EXPECT_EQ(ref_data[channel_set.GetChannelIndex(
                DeepVariantChannelEnum::CH_GAP_COMPRESSED_IDENTITY)][9],
            static_cast<std::uint8_t>(kMaxPixelValueAsFloat));
  EXPECT_EQ(ref_data[channel_set.GetChannelIndex(
                DeepVariantChannelEnum::CH_GC_CONTENT)][3],
            127);
  EXPECT_EQ(ref_data[channel_set.GetChannelIndex(
                DeepVariantChannelEnum::CH_IS_HOMOPOLYMER)][1],
            static_cast<std::uint8_t>(kMaxPixelValueAsFloat));
  EXPECT_EQ(ref_data[channel_set.GetChannelIndex(
                DeepVariantChannelEnum::CH_IS_HOMOPOLYMER)][4],
            0);
  EXPECT_EQ(ref_data[channel_set.GetChannelIndex(
                DeepVariantChannelEnum::CH_HOMOPOLYMER_WEIGHTED)][1],
            25);
  EXPECT_EQ(ref_data[channel_set.GetChannelIndex(
                DeepVariantChannelEnum::CH_HOMOPOLYMER_WEIGHTED)][9],
            33);
  EXPECT_EQ(ref_data[channel_set.GetChannelIndex(
                DeepVariantChannelEnum::CH_BLANK)][0],
            0);
}

}  // namespace deepvariant
}  // namespace genomics
}  // namespace learning
