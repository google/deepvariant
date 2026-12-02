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

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <ios>
#include <string>
#include <vector>

// #include "google/protobuf/struct.pb.h"
#include "deepvariant/protos/deepvariant.pb.h"
#include <gmock/gmock.h>
#include <gmock/gmock-matchers.h>
#include <gmock/gmock-more-matchers.h>

#include "tensorflow/core/platform/test.h"
#include "absl/algorithm/container.h"
#include "absl/status/status.h"
#include "absl/strings/string_view.h"
#include "absl/types/span.h"
#include "third_party/nucleus/io/range_struct.h"
#include "third_party/nucleus/protos/reference.pb.h"
#include "third_party/nucleus/protos/struct.pb.h"
#include "third_party/nucleus/protos/variants.pb.h"
#include "third_party/nucleus/testing/test_utils.h"
#include "tensorflow/core/lib/io/compression.h"
#include "tensorflow/core/platform/env.h"
#include "tensorflow/core/platform/path.h"

namespace learning {
namespace genomics {
namespace deepvariant {

using nucleus::genomics::v1::Variant;
using ::testing::ElementsAreArray;

namespace {

CallVariantsOutput CreateSingleSiteCalls(absl::string_view reference_name,
                                         int start, int end) {
  CallVariantsOutput single_site_call;
  // Add one call to fulfill the assumption of variant having one call.
  single_site_call.mutable_variant()->add_calls();
  // The explicit std::string conversion is required: the open-source protobuf
  // version has no string_view setter overload.
  single_site_call.mutable_variant()->set_reference_name(
      std::string(reference_name));  // NOLINT
  single_site_call.mutable_variant()->set_start(start);
  single_site_call.mutable_variant()->set_end(end);
  return single_site_call;
}

CallVariantsOutput CreateSingleSiteCalls(absl::string_view reference_name,
                                         int start, int end, double quality) {
  CallVariantsOutput single_site_call =
      CreateSingleSiteCalls(reference_name, start, end);
  single_site_call.mutable_variant()->set_quality(quality);
  return single_site_call;
}

// region Phasing tests helpers
void WriteSwitchesFile(const std::string& path,
                       absl::Span<const std::string> lines) {
  std::ofstream outfile(path);
  for (const auto& line : lines) {
    outfile << line << "\n";
  }
  outfile.close();
}

Variant CreatePhasedVariant(std::string chrom, int start, int end,
                            std::string ps_contig,
                            bool is_first_variant_in_phase_set, bool is_phased,
                            absl::Span<const int> gt, bool add_alt_ps = true) {
  Variant variant;
  variant.set_reference_name(chrom);
  variant.set_start(start);
  variant.set_end(end);
  variant.add_alternate_bases("T");
  variant.set_reference_bases("C");
  auto* call = variant.add_calls();
  call->set_is_phased(is_phased);
  for (int g : gt) {
    call->add_genotype(g);
  }

  if (!ps_contig.empty()) {
    (*variant.mutable_info())[kPhaseSetContigTag]
        .add_values()
        ->set_string_value(ps_contig);
  }
  if (is_first_variant_in_phase_set) {
    (*variant.mutable_info())[kFirstVariantInPhaseSetTag]
        .add_values()
        ->set_bool_value(true);
  }
  if (add_alt_ps) {
    auto& list_value = (*variant.mutable_info())[kAltPhaseSetTag];
    list_value.add_values()->set_number_value(1);  // dummy ALT_PS
    list_value.add_values()->set_number_value(2);
  }
  return variant;
}

// endregion

}  // namespace

TEST(ProcessSingleSiteCallTfRecords, BasicCase) {
  std::vector<nucleus::genomics::v1::ContigInfo> contigs =
      nucleus::CreateContigInfos({"chr1", "chr10"}, {0, 1000});
  std::vector<CallVariantsOutput> single_site_calls;
  single_site_calls.push_back(CreateSingleSiteCalls("chr10", 2000, 2001));
  single_site_calls.push_back(CreateSingleSiteCalls("chr10", 1000, 1001));
  single_site_calls.push_back(CreateSingleSiteCalls("chr1", 1, 2));
  single_site_calls.push_back(CreateSingleSiteCalls("chr10", 2000, 2002, 0.9));
  single_site_calls.push_back(CreateSingleSiteCalls("chr10", 2000, 2002, 0.7));
  const string& input_tfrecord_path = nucleus::MakeTempFile(
      "ProessSingleSiteCallTfRecordsBasicCase.in.tfrecord");
  const string& output_tfrecord_path = nucleus::MakeTempFile(
      "ProessSingleSiteCallTfRecordsBasicCase.out.tfrecord");
  nucleus::WriteProtosToTFRecord(single_site_calls, input_tfrecord_path);

  ProcessSingleSiteCallTfRecords(contigs, {input_tfrecord_path},
                                 output_tfrecord_path,
                                 std::vector<nucleus::RangeStruct>());
  std::vector<CallVariantsOutput> output =
      nucleus::ReadProtosFromTFRecord<CallVariantsOutput>(output_tfrecord_path);

  EXPECT_EQ(output.size(), 5);
  EXPECT_EQ(output[0].variant().reference_name(), "chr1");
  EXPECT_EQ(output[1].variant().reference_name(), "chr10");
  EXPECT_EQ(output[2].variant().reference_name(), "chr10");
  EXPECT_EQ(output[3].variant().reference_name(), "chr10");
  EXPECT_EQ(output[4].variant().reference_name(), "chr10");
  EXPECT_EQ(output[0].variant().start(), 1);
  EXPECT_EQ(output[1].variant().start(), 1000);
  EXPECT_EQ(output[2].variant().start(), 2000);
  EXPECT_EQ(output[3].variant().start(), 2000);
  EXPECT_EQ(output[4].variant().start(), 2000);
  EXPECT_EQ(output[0].variant().end(), 2);
  EXPECT_EQ(output[1].variant().end(), 1001);
  EXPECT_EQ(output[2].variant().end(), 2001);
  EXPECT_EQ(output[3].variant().end(), 2002);
  EXPECT_EQ(output[4].variant().end(), 2002);
  // Order of calls with the same reference, start, end should be preserved.
  EXPECT_EQ(output[3].variant().quality(), 0.9);
  EXPECT_EQ(output[4].variant().quality(), 0.7);
}

TEST(ProcessSingleSiteCallTfRecords, SplitByRange) {
  std::vector<nucleus::genomics::v1::ContigInfo> contigs =
      nucleus::CreateContigInfos({"chr1", "chr10"}, {0, 1000});
  std::vector<CallVariantsOutput> single_site_calls;
  std::vector<nucleus::RangeStruct> ranges = {
      nucleus::RangeStruct("chr1", 0, 100)};
  single_site_calls.push_back(CreateSingleSiteCalls("chr10", 2000, 2001));
  single_site_calls.push_back(CreateSingleSiteCalls("chr10", 1000, 1001));
  single_site_calls.push_back(CreateSingleSiteCalls("chr1", 1, 2));
  single_site_calls.push_back(CreateSingleSiteCalls("chr10", 2000, 2002, 0.9));
  single_site_calls.push_back(CreateSingleSiteCalls("chr10", 2000, 2002, 0.7));
  const string& input_tfrecord_path = nucleus::MakeTempFile(
      "ProessSingleSiteCallTfRecordsBasicCase.in.tfrecord");
  const string& output_tfrecord_path = nucleus::MakeTempFile(
      "ProessSingleSiteCallTfRecordsBasicCase.out.tfrecord");
  nucleus::WriteProtosToTFRecord(single_site_calls, input_tfrecord_path);

  ProcessSingleSiteCallTfRecords(contigs, {input_tfrecord_path},
                                 output_tfrecord_path, ranges);
  std::vector<CallVariantsOutput> output =
      nucleus::ReadProtosFromTFRecord<CallVariantsOutput>(output_tfrecord_path);

  EXPECT_EQ(output.size(), 1);
  EXPECT_EQ(output[0].variant().reference_name(), "chr1");
  EXPECT_EQ(output[0].variant().start(), 1);
  EXPECT_EQ(output[0].variant().end(), 2);
}

TEST(ProcessSingleSiteCallTfRecords, SplitByRangesHandleNeighbors) {
  std::vector<nucleus::genomics::v1::ContigInfo> contigs =
      nucleus::CreateContigInfos({"chr1", "chr10"}, {0, 1000});
  std::vector<CallVariantsOutput> single_site_calls;
  std::vector<nucleus::RangeStruct> ranges = {
      nucleus::RangeStruct("chr10", 0, 100),
      nucleus::RangeStruct("chr10", 100, 200),
  };
  single_site_calls.push_back(CreateSingleSiteCalls("chr1", 1, 2));
  single_site_calls.push_back(CreateSingleSiteCalls("chr10", 50, 51));
  single_site_calls.push_back(CreateSingleSiteCalls("chr10", 100, 110));
  single_site_calls.push_back(CreateSingleSiteCalls("chr10", 199, 200));
  single_site_calls.push_back(CreateSingleSiteCalls("chr10", 199, 210));
  single_site_calls.push_back(CreateSingleSiteCalls("chr10", 200, 210));
  const string& input_tfrecord_path = nucleus::MakeTempFile(
      "ProessSingleSiteCallTfRecordsBasicCase.in.tfrecord");
  const string& output_tfrecord_path = nucleus::MakeTempFile(
      "ProessSingleSiteCallTfRecordsBasicCase.out.tfrecord");
  nucleus::WriteProtosToTFRecord(single_site_calls, input_tfrecord_path);

  ProcessSingleSiteCallTfRecords(contigs, {input_tfrecord_path},
                                 output_tfrecord_path, ranges);
  std::vector<CallVariantsOutput> output =
      nucleus::ReadProtosFromTFRecord<CallVariantsOutput>(output_tfrecord_path);

  EXPECT_EQ(output.size(), 4);
  EXPECT_EQ(output[0].variant().reference_name(), "chr10");
  EXPECT_EQ(output[0].variant().start(), 50);
  EXPECT_EQ(output[0].variant().end(), 51);
  EXPECT_EQ(output[1].variant().reference_name(), "chr10");
  EXPECT_EQ(output[1].variant().start(), 100);
  EXPECT_EQ(output[1].variant().end(), 110);
  EXPECT_EQ(output[2].variant().reference_name(), "chr10");
  EXPECT_EQ(output[2].variant().start(), 199);
  EXPECT_EQ(output[2].variant().end(), 200);
  EXPECT_EQ(output[3].variant().reference_name(), "chr10");
  EXPECT_EQ(output[3].variant().start(), 199);
  EXPECT_EQ(output[3].variant().end(), 210);
}

// region Phasing tests

struct MaybeSwapPhaseTestData {
  std::string name;
  VariantPhaseInformation phase_info;
  bool is_phased;
  std::vector<int> initial_gt;
  std::vector<int> expected_gt;
  bool expect_ps_tag;
};

class MaybeSwapPhaseTest
    : public ::testing::TestWithParam<MaybeSwapPhaseTestData> {};

TEST_P(MaybeSwapPhaseTest, MaybeSwapPhaseTestCases) {
  const MaybeSwapPhaseTestData& param = GetParam();
  Variant variant = CreatePhasedVariant("chr1", 110, 111, "1_1", false,
                                        param.is_phased, param.initial_gt);

  MaybeSwapPhase(&variant, param.phase_info);

  EXPECT_THAT(variant.calls(0).genotype(), ElementsAreArray(param.expected_gt));
  if (param.expect_ps_tag) {
    ASSERT_TRUE(variant.calls(0).info().contains(kPhaseSetTag));
    EXPECT_EQ(variant.calls(0).info().at(kPhaseSetTag).values(0).int_value(),
              param.phase_info.first_variant_in_phase_set_start_position + 1);
  } else {
    EXPECT_FALSE(variant.calls(0).info().contains(kPhaseSetTag));
  }
}

INSTANTIATE_TEST_SUITE_P(
    MaybeSwapPhaseTests, MaybeSwapPhaseTest,
    ::testing::ValuesIn(std::vector<MaybeSwapPhaseTestData>({
        {"NoSwapOnMatch",
         {"1", "1", PhaseSetStitchingStatus::MATCH, false, 100, false},
         true,
         {0, 1},
         {0, 1},
         true},
        {"SwapOnSwitch",
         {"1", "1", PhaseSetStitchingStatus::SWITCH, false, 100, false},
         true,
         {0, 1},
         {1, 0},
         true},
        {"NoSwapOnNotEnoughOverlap",
         {"1", "1", PhaseSetStitchingStatus::NOT_ENOUGH_OVERLAP, false, 100,
          false},
         true,
         {0, 1},
         {0, 1},
         true},
        {"NoSwapIfHom",
         {"1", "1", PhaseSetStitchingStatus::SWITCH, false, 100, false},
         true,
         {1, 1},
         {1, 1},
         true},
        {"NoActionIfNotPhased",
         {"1", "1", PhaseSetStitchingStatus::SWITCH, false, 100, false},
         false,
         {0, 1},
         {0, 1},
         false},
    })),
    [](const ::testing::TestParamInfo<MaybeSwapPhaseTest::ParamType>& info) {
      return info.param.name;
    });

struct StitchPhaseSetsTestData {
  std::string name;
  std::vector<Variant> input_variants;
  std::vector<std::vector<int>> expected_gts;
  std::vector<int> expected_ps_tags;
};

class StitchPhaseSetsTest
    : public ::testing::TestWithParam<StitchPhaseSetsTestData> {};

TEST_P(StitchPhaseSetsTest, StitchPhaseSetsTestCases) {
  const StitchPhaseSetsTestData& param = GetParam();
  const std::string switches_path = nucleus::MakeTempFile("switches.tsv");
  /* shard 0: MATCH, shard 1: SWITCH, shard 2: NOT_ENOUGH_OVERLAP */
  WriteSwitchesFile(switches_path,
                    {"0\t0\t0", "0\t1\t1", "0\t2\t2", "1\t0\t0"});
  const std::string input_tfrecord_path =
      nucleus::MakeTempFile("stitch.in.tfrecord");
  const std::string output_tfrecord_path =
      nucleus::MakeTempFile("stitch.out.tfrecord");
  nucleus::WriteProtosToTFRecord(param.input_variants, input_tfrecord_path,
                                 tensorflow::io::compression::kNone);

  StitchPhaseSets({input_tfrecord_path}, switches_path, {output_tfrecord_path});

  std::vector<Variant> output =
      nucleus::ReadProtosFromTFRecord<Variant>(output_tfrecord_path);
  ASSERT_EQ(output.size(), param.input_variants.size());
  for (int i = 0; i < output.size(); ++i) {
    EXPECT_THAT(output[i].calls(0).genotype(),
                ElementsAreArray(param.expected_gts[i]));
    EXPECT_EQ(output[i].calls(0).info().at(kPhaseSetTag).values(0).int_value(),
              param.expected_ps_tags[i]);
  }
}

INSTANTIATE_TEST_SUITE_P(
    StitchPhaseSetsTests, StitchPhaseSetsTest,
    ::testing::ValuesIn(std::vector<StitchPhaseSetsTestData>({
        {
            "StichAllVariantsIntoOnePhaseSet",
            {
                CreatePhasedVariant("chr1", 100, 101, "0-0", true, true,
                                    {0, 1}),
                CreatePhasedVariant("chr1", 110, 111, "0-0", false, true,
                                    {0, 1}),
                CreatePhasedVariant("chr1", 200, 201, "0-1", false, true,
                                    {0, 1}),
                CreatePhasedVariant("chr1", 210, 211, "0-1", false, true,
                                    {0, 1}),
            },
            {{0, 1}, {0, 1}, {1, 0}, {1, 0}},
            {101, 101, 101, 101, 101, 101},
        },
        {"NotEnoughOverlapStartsNewPhaseSet",
         {
             CreatePhasedVariant("chr1", 100, 101, "0-0", true, true, {0, 1}),
             CreatePhasedVariant("chr1", 110, 111, "0-0", false, true, {0, 1}),
             CreatePhasedVariant("chr1", 200, 201, "0-2", false, true, {0, 1}),
             CreatePhasedVariant("chr1", 210, 211, "0-2", false, true, {0, 1}),
         },
         {{0, 1}, {0, 1}, {0, 1}, {0, 1}},
         {101, 101, 201, 201}},
        {"FirstVariantInPhaseSetStartsNewPhaseSet",
         {
             CreatePhasedVariant("chr1", 100, 101, "0-0", true, true, {0, 1}),
             CreatePhasedVariant("chr1", 110, 111, "0-0", false, true, {0, 1}),
             CreatePhasedVariant("chr1", 200, 201, "0-1", true, true, {0, 1}),
             CreatePhasedVariant("chr1", 210, 211, "0-1", false, true, {0, 1}),
         },
         {{0, 1}, {0, 1}, {1, 0}, {1, 0}},
         {101, 101, 201, 201}},
        {"NewRegionWithFirstVariantInPhaseSetStartsNewPhaseSet",
         {
             CreatePhasedVariant("chr1", 100, 101, "0-0", true, true, {0, 1}),
             CreatePhasedVariant("chr1", 110, 111, "0-0", false, true, {0, 1}),
             CreatePhasedVariant("chr1", 200, 201, "1-0", true, true, {0, 1}),
             CreatePhasedVariant("chr1", 210, 211, "1-0", false, true, {0, 1}),
         },
         {{0, 1}, {0, 1}, {0, 1}, {0, 1}},
         {101, 101, 201, 201}},
    })),
    [](const ::testing::TestParamInfo<StitchPhaseSetsTest::ParamType>& info) {
      return info.param.name;
    });

// endregion

TEST(RouteSingleSiteCallTfRecordsTest,
     RoutesCompressedAndUncompressedShardsWithFullProtoFidelity) {
  std::vector<nucleus::genomics::v1::ContigInfo> contigs =
      nucleus::CreateContigInfos({"chr1", "chr10", "chr20"}, {0, 1, 2});
  CallVariantsOutput cvo_chr10_2000_hi =
      CreateSingleSiteCalls("chr10", 2000, 2002, 0.9);
  cvo_chr10_2000_hi.add_genotype_probabilities(0.05);
  cvo_chr10_2000_hi.add_genotype_probabilities(0.95);
  cvo_chr10_2000_hi.mutable_alt_allele_indices()->add_indices(0);

  CallVariantsOutput cvo_chr1_10 = CreateSingleSiteCalls("chr1", 10, 11, 0.8);
  cvo_chr1_10.add_genotype_probabilities(0.1);
  cvo_chr1_10.add_genotype_probabilities(0.9);

  CallVariantsOutput cvo_chr10_999 =
      CreateSingleSiteCalls("chr10", 999, 1010, 0.7);
  CallVariantsOutput cvo_chr10_2000_lo =
      CreateSingleSiteCalls("chr10", 2000, 2002, 0.5);
  CallVariantsOutput cvo_chr10_1000 =
      CreateSingleSiteCalls("chr10", 1000, 1001, 0.6);

  std::vector<CallVariantsOutput> shard0 = {cvo_chr10_2000_hi, cvo_chr1_10,
                                            cvo_chr10_999};
  std::vector<CallVariantsOutput> shard1 = {cvo_chr10_2000_lo, cvo_chr10_1000};
  // Shard 0 uses GZIP without a .gz suffix to exercise magic-byte detection;
  // shard 1 uses an uncompressed sharded filename (-00001-of-00002, no
  // .tfrecord suffix) to exercise uncompressed detection on sharded specs.
  const std::string shard0_path =
      nucleus::MakeTempFile("route_cvo_shard0.tfrecord");
  const std::string shard1_path =
      nucleus::MakeTempFile("route_cvo_shard.tfrecord-00001-of-00002");
  nucleus::WriteProtosToTFRecord(shard0, shard0_path,
                                 tensorflow::io::compression::kGzip);
  nucleus::WriteProtosToTFRecord(shard1, shard1_path,
                                 tensorflow::io::compression::kNone);

  std::vector<std::vector<nucleus::RangeStruct>> partitions = {
      {nucleus::RangeStruct("chr1", 0, 100),
       nucleus::RangeStruct("chr10", 0, 1000)},
      {nucleus::RangeStruct("chr10", 1000, 3000)},
      {nucleus::RangeStruct("chr20", 0, 500)},
  };
  std::vector<std::string> bucket_paths = {
      nucleus::MakeTempFile("route_cvo_bucket0.tfrecord"),
      nucleus::MakeTempFile("route_cvo_bucket1.tfrecord"),
      nucleus::MakeTempFile("route_cvo_bucket2_unused.tfrecord"),
  };
  // MakeTempFile creates an empty placeholder file; remove bucket 2 first so we
  // can verify empty partitions do not create a bucket file on disk.
  std::remove(bucket_paths[2].c_str());

  std::vector<std::uint64_t> counts = RouteSingleSiteCallTfRecords(
      {shard0_path, shard1_path}, partitions, bucket_paths);
  ASSERT_EQ(counts.size(), 3);
  EXPECT_EQ(counts[0], 2);
  EXPECT_EQ(counts[1], 3);
  EXPECT_EQ(counts[2], 0);
  EXPECT_FALSE(std::ifstream(bucket_paths[2]).good());

  const std::string sorted_bucket0 =
      nucleus::MakeTempFile("routed_sorted_bucket0.tfrecord");
  EXPECT_EQ(ProcessSingleSiteCallTfRecords(contigs, {bucket_paths[0]},
                                           sorted_bucket0, {}),
            2);
  std::vector<CallVariantsOutput> actual_b0 =
      nucleus::ReadProtosFromTFRecord<CallVariantsOutput>(sorted_bucket0);
  ASSERT_EQ(actual_b0.size(), 2);
  EXPECT_EQ(actual_b0[0].SerializeAsString(), cvo_chr1_10.SerializeAsString());
  EXPECT_EQ(actual_b0[1].SerializeAsString(),
            cvo_chr10_999.SerializeAsString());

  const std::string sorted_bucket1 =
      nucleus::MakeTempFile("routed_sorted_bucket1.tfrecord");
  EXPECT_EQ(ProcessSingleSiteCallTfRecords(contigs, {bucket_paths[1]},
                                           sorted_bucket1, {}),
            3);
  std::vector<CallVariantsOutput> actual_b1 =
      nucleus::ReadProtosFromTFRecord<CallVariantsOutput>(sorted_bucket1);
  ASSERT_EQ(actual_b1.size(), 3);
  EXPECT_EQ(actual_b1[0].SerializeAsString(),
            cvo_chr10_1000.SerializeAsString());
  EXPECT_EQ(actual_b1[1].SerializeAsString(),
            cvo_chr10_2000_hi.SerializeAsString());
  EXPECT_EQ(actual_b1[2].SerializeAsString(),
            cvo_chr10_2000_lo.SerializeAsString());
}

TEST(RouteSingleSiteCallTfRecordsTest,
     RoutesNestedOverlappingAndDegenerateIntervals) {
  std::vector<CallVariantsOutput> records = {
      // Matches nested outer [0, 500) past shorter inner [100, 200) (p0), and
      // overlapping partition 1 [300, 600) (p1).
      CreateSingleSiteCalls("chr1", 350, 351, 0.9),
      // Matches overlapping [100, 200) and [0, 500) within partition 0 ->
      // deduplicated to 1 copy in p0.
      CreateSingleSiteCalls("chr1", 150, 151, 0.8),
      // Falls on degenerate [700, 700) -> ignored.
      CreateSingleSiteCalls("chr1", 700, 701, 0.7),
      // Unmatched contig -> ignored.
      CreateSingleSiteCalls("chrUn", 10, 11, 0.6),
  };
  const std::string shard_path =
      nucleus::MakeTempFile("route_nested_shard.tfrecord");
  nucleus::WriteProtosToTFRecord(records, shard_path,
                                 tensorflow::io::compression::kNone);

  std::vector<std::vector<nucleus::RangeStruct>> partitions = {
      {nucleus::RangeStruct("chr1", 0, 500),
       nucleus::RangeStruct("chr1", 100, 200),
       nucleus::RangeStruct("chr1", 700, 700)},
      {nucleus::RangeStruct("chr1", 300, 600)},
  };
  std::vector<std::string> bucket_paths = {
      nucleus::MakeTempFile("route_nested_b0.tfrecord"),
      nucleus::MakeTempFile("route_nested_b1.tfrecord"),
  };
  std::vector<std::uint64_t> counts =
      RouteSingleSiteCallTfRecords({shard_path}, partitions, bucket_paths);
  ASSERT_EQ(counts.size(), 2);
  EXPECT_EQ(counts[0], 2);
  EXPECT_EQ(counts[1], 1);

  auto b0 =
      nucleus::ReadProtosFromTFRecord<CallVariantsOutput>(bucket_paths[0]);
  ASSERT_EQ(b0.size(), 2);
  EXPECT_EQ(b0[0].variant().start(), 350);
  EXPECT_EQ(b0[1].variant().start(), 150);

  auto b1 =
      nucleus::ReadProtosFromTFRecord<CallVariantsOutput>(bucket_paths[1]);
  ASSERT_EQ(b1.size(), 1);
  EXPECT_EQ(b1[0].variant().start(), 350);
}

TEST(RouteAndSortVariantTfRecordsTest, RoutesAndStableSortsVariants) {
  std::vector<nucleus::genomics::v1::ContigInfo> contigs =
      nucleus::CreateContigInfos({"chr1", "chr10", "chr20"}, {0, 1, 2});
  Variant v1 = CreatePhasedVariant("chr10", 500, 501, "", false, false, {0, 0});
  v1.set_quality(10.0);
  Variant v2 = CreatePhasedVariant("chr1", 50, 100, "", false, false, {0, 0});
  v2.set_quality(20.0);
  Variant v3 = CreatePhasedVariant("chr10", 200, 201, "", false, false, {0, 0});
  v3.set_quality(30.0);
  Variant v4 = CreatePhasedVariant("chr10", 500, 501, "", false, false, {0, 0});
  v4.set_quality(40.0);

  const std::string shard0_path =
      nucleus::MakeTempFile("route_var_shard0.tfrecord");
  const std::string shard1_path =
      nucleus::MakeTempFile("route_var_shard1.tfrecord");
  nucleus::WriteProtosToTFRecord(std::vector<Variant>{v1, v2}, shard0_path,
                                 tensorflow::io::compression::kGzip);
  nucleus::WriteProtosToTFRecord(std::vector<Variant>{v3, v4}, shard1_path,
                                 tensorflow::io::compression::kNone);

  std::vector<std::vector<nucleus::RangeStruct>> partitions = {
      {nucleus::RangeStruct("chr1", 0, 100)},
      {nucleus::RangeStruct("chr10", 0, 1000)},
      {nucleus::RangeStruct("chr20", 0, 1000)},
  };
  std::vector<std::string> bucket_paths = {
      nucleus::MakeTempFile("route_var_bucket0.tfrecord"),
      nucleus::MakeTempFile("route_var_bucket1.tfrecord"),
      nucleus::MakeTempFile("route_var_bucket2_unused.tfrecord"),
  };
  std::remove(bucket_paths[2].c_str());

  std::vector<std::uint64_t> counts = RouteVariantTfRecords(
      {shard0_path, shard1_path}, partitions, bucket_paths);
  ASSERT_EQ(counts.size(), 3);
  EXPECT_EQ(counts[0], 1);
  EXPECT_EQ(counts[1], 3);
  EXPECT_EQ(counts[2], 0);
  EXPECT_FALSE(std::ifstream(bucket_paths[2]).good());

  const std::string sorted_bucket1 =
      nucleus::MakeTempFile("sorted_var_bucket1.tfrecord");
  EXPECT_EQ(SortVariantTfRecords(contigs, {bucket_paths[1]}, sorted_bucket1),
            3);
  std::vector<Variant> out =
      nucleus::ReadProtosFromTFRecord<Variant>(sorted_bucket1);
  ASSERT_EQ(out.size(), 3);
  EXPECT_EQ(out[0].start(), 200);
  EXPECT_EQ(out[1].start(), 500);
  EXPECT_EQ(out[1].quality(), 10.0);
  EXPECT_EQ(out[2].start(), 500);
  EXPECT_EQ(out[2].quality(), 40.0);
}

// Returns a fresh empty scratch directory under the test temp dir.
//
// Variables:
//   name: Directory name, unique within the test binary.
std::string MakeScratchDir(absl::string_view name) {
  const std::string dir = tensorflow::io::JoinPath(::testing::TempDir(), name);
  EXPECT_TRUE(tensorflow::Env::Default()->RecursivelyCreateDir(dir).ok());
  return dir;
}

// Returns the names of all files directly inside `dir`.
std::vector<std::string> ListDir(const std::string& dir) {
  std::vector<std::string> children;
  EXPECT_TRUE(tensorflow::Env::Default()->GetChildren(dir, &children).ok());
  return children;
}

// Creates a chr10 Variant at `start` whose quality records its input order.
Variant CreateOrderedVariant(int start, double quality) {
  Variant variant =
      CreatePhasedVariant("chr10", start, start + 1, "", false, false, {0, 0});
  variant.set_quality(quality);
  return variant;
}

struct ExternalSortParams {
  std::string name;
  std::size_t max_variants_in_memory;
  std::size_t max_merge_fan_in;
};

class SortVariantTfRecordsExternalMergeTest
    : public testing::TestWithParam<ExternalSortParams> {};

// Sorts 11 records from two files (one GZIP, one uncompressed) with duplicate
// positions inside chunks, across chunks and across files, and checks the
// result is identical to a stable in-memory sort regardless of chunk size and
// merge fan-in (single chunk, partial final chunk, multi-pass merge).
TEST_P(SortVariantTfRecordsExternalMergeTest, MatchesInMemoryStableSort) {
  const ExternalSortParams& params = GetParam();
  std::vector<nucleus::genomics::v1::ContigInfo> contigs =
      nucleus::CreateContigInfos({"chr1", "chr10", "chr20"}, {0, 1, 2});
  const std::vector<int> starts0 = {500, 100, 500, 300, 100, 900};
  const std::vector<int> starts1 = {500, 100, 700, 300, 500};
  std::vector<Variant> file0;
  std::vector<Variant> file1;
  double order = 0.0;
  for (int start : starts0)
    file0.push_back(CreateOrderedVariant(start, order++));
  for (int start : starts1)
    file1.push_back(CreateOrderedVariant(start, order++));

  const std::string file0_path =
      nucleus::MakeTempFile("ext_sort_" + params.name + "_0.tfrecord.gz");
  const std::string file1_path =
      nucleus::MakeTempFile("ext_sort_" + params.name + "_1.tfrecord");
  nucleus::WriteProtosToTFRecord(file0, file0_path,
                                 tensorflow::io::compression::kGzip);
  nucleus::WriteProtosToTFRecord(file1, file1_path,
                                 tensorflow::io::compression::kNone);

  const std::string scratch_dir = MakeScratchDir("ext_sort_" + params.name);
  const std::string output_path =
      nucleus::MakeTempFile("ext_sort_" + params.name + "_out.tfrecord");
  EXPECT_EQ(SortVariantTfRecords(contigs, {file0_path, file1_path}, output_path,
                                 scratch_dir, params.max_variants_in_memory,
                                 params.max_merge_fan_in),
            11);

  // Expected: position order, ties in input order (quality == input index).
  std::vector<Variant> expected = file0;
  expected.insert(expected.end(), file1.begin(), file1.end());
  absl::c_stable_sort(expected, [](const Variant& a, const Variant& b) {
    return a.start() < b.start();
  });
  std::vector<Variant> actual =
      nucleus::ReadProtosFromTFRecord<Variant>(output_path);
  ASSERT_EQ(actual.size(), expected.size());
  for (std::size_t i = 0; i < expected.size(); ++i) {
    EXPECT_EQ(actual[i].start(), expected[i].start()) << "index " << i;
    EXPECT_EQ(actual[i].quality(), expected[i].quality()) << "index " << i;
  }
  // All temporary chunks are written to the scratch dir and cleaned up.
  EXPECT_THAT(ListDir(scratch_dir), ::testing::IsEmpty());
}

INSTANTIATE_TEST_SUITE_P(
    ExternalSort, SortVariantTfRecordsExternalMergeTest,
    testing::Values(ExternalSortParams{"in_memory", 100, 2},
                    ExternalSortParams{"exact_single_chunk", 11, 2},
                    ExternalSortParams{"partial_final_chunk", 4, 8},
                    ExternalSortParams{"multi_pass_fan_in_2", 2, 2},
                    ExternalSortParams{"multi_pass_fan_in_3", 1, 3},
                    ExternalSortParams{"one_record_chunks_single_pass", 1, 64}),
    [](const testing::TestParamInfo<ExternalSortParams>& info) {
      return info.param.name;
    });

TEST(SortVariantTfRecordsTest, WritesChunksNextToOutputWithoutScratchDir) {
  std::vector<nucleus::genomics::v1::ContigInfo> contigs =
      nucleus::CreateContigInfos({"chr10"}, {0});
  const std::string dir = MakeScratchDir("ext_sort_no_scratch");
  const std::string input_path = tensorflow::io::JoinPath(dir, "in.tfrecord");
  const std::string output_path = tensorflow::io::JoinPath(dir, "out.tfrecord");
  nucleus::WriteProtosToTFRecord(
      std::vector<Variant>{CreateOrderedVariant(3, 0),
                           CreateOrderedVariant(1, 1),
                           CreateOrderedVariant(2, 2)},
      input_path, tensorflow::io::compression::kNone);

  EXPECT_EQ(SortVariantTfRecords(contigs, {input_path}, output_path,
                                 /*scratch_dir=*/"",
                                 /*max_variants_in_memory=*/1,
                                 /*max_merge_fan_in=*/2),
            3);
  std::vector<Variant> out =
      nucleus::ReadProtosFromTFRecord<Variant>(output_path);
  ASSERT_EQ(out.size(), 3);
  EXPECT_EQ(out[0].start(), 1);
  EXPECT_EQ(out[1].start(), 2);
  EXPECT_EQ(out[2].start(), 3);
  EXPECT_THAT(ListDir(dir),
              ::testing::UnorderedElementsAre("in.tfrecord", "out.tfrecord"));
}

// An uncompressed TFRecord whose first record is 35615 (0x8b1f) bytes long
// starts with the GZIP magic bytes `1f 8b`; it must still be read as
// uncompressed.
TEST(SortVariantTfRecordsTest, UncompressedInputStartingWithGzipMagic) {
  constexpr std::size_t kCollidingRecordBytes = 0x8b1f;
  std::vector<nucleus::genomics::v1::ContigInfo> contigs =
      nucleus::CreateContigInfos({"chr10"}, {0});
  Variant big = CreateOrderedVariant(7, 0);
  // Pad `reference_bases` until the serialized size is exactly 0x8b1f bytes.
  big.set_reference_bases(std::string(kCollidingRecordBytes, 'A'));
  const std::size_t overshoot = big.ByteSizeLong() - kCollidingRecordBytes;
  big.set_reference_bases(std::string(kCollidingRecordBytes - overshoot, 'A'));
  ASSERT_EQ(big.ByteSizeLong(), kCollidingRecordBytes);

  const std::string input_path =
      nucleus::MakeTempFile("gzip_magic_collision.tfrecord");
  nucleus::WriteProtosToTFRecord(
      std::vector<Variant>{big, CreateOrderedVariant(3, 1)}, input_path,
      tensorflow::io::compression::kNone);
  std::ifstream input(input_path, std::ios::binary);
  char magic[2] = {0, 0};
  input.read(magic, 2);
  ASSERT_EQ(static_cast<unsigned char>(magic[0]), 0x1f);
  ASSERT_EQ(static_cast<unsigned char>(magic[1]), 0x8b);

  const std::string output_path =
      nucleus::MakeTempFile("gzip_magic_collision_out.tfrecord");
  EXPECT_EQ(SortVariantTfRecords(contigs, {input_path}, output_path), 2);
  std::vector<Variant> out =
      nucleus::ReadProtosFromTFRecord<Variant>(output_path);
  ASSERT_EQ(out.size(), 2);
  EXPECT_EQ(out[0].start(), 3);
  EXPECT_EQ(out[1].start(), 7);
}

}  // namespace deepvariant
}  // namespace genomics
}  // namespace learning
