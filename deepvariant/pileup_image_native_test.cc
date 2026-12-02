/*
 * Copyright 2024 Google LLC.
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

#include "deepvariant/pileup_image_native.h"

#include <algorithm>
#include <cstddef>
#include <iterator>
#include <memory>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "deepvariant/protos/deepvariant.pb.h"
#include "deepvariant/testing_utils.h"
#include <gmock/gmock.h>
#include <gmock/gmock-matchers.h>
#include <gmock/gmock-more-matchers.h>

#include "tensorflow/core/platform/test.h"
#include "absl/container/btree_set.h"
#include "absl/log/check.h"
#include "absl/log/log.h"
#include "absl/types/span.h"
#include "third_party/nucleus/io/read_struct.h"
#include "third_party/nucleus/protos/position.pb.h"

namespace learning {
namespace genomics {
namespace deepvariant {

using Read = nucleus::ReadStruct;

struct GetSampleAltAlignedPileupTestData {
  std::string test_name;
  AltAlignedPileup global_alt_aligned_pileup;
  std::string sample_alt_aligned_pileup_name;
  AltAlignedPileup expected_sample_alt_aligned_pileup;
};

class GetSampleAltAlignedPileupTest
    : public testing::TestWithParam<GetSampleAltAlignedPileupTestData> {};

TEST_P(GetSampleAltAlignedPileupTest, GetSampleAltAlignedPileupTestCases) {
  const GetSampleAltAlignedPileupTestData& param = GetParam();
  CHECK_EQ(GetSampleAltAlignedPileup(param.global_alt_aligned_pileup,
                                     param.sample_alt_aligned_pileup_name),
           param.expected_sample_alt_aligned_pileup);
}

INSTANTIATE_TEST_SUITE_P(
    GetSampleAltAlignedPileupTests, GetSampleAltAlignedPileupTest,
    testing::ValuesIn(std::vector<GetSampleAltAlignedPileupTestData>({
        {
            .test_name =
                "chooses_global_alt_aligned_pileup_when_sample_is_empty",
            .global_alt_aligned_pileup = AltAlignedPileup::kRows,
            .sample_alt_aligned_pileup_name = "",
            .expected_sample_alt_aligned_pileup = AltAlignedPileup::kRows,
        },
        {
            .test_name = "chooses_none_when_sample_specifies_none",
            .global_alt_aligned_pileup = AltAlignedPileup::kRows,
            .sample_alt_aligned_pileup_name = "none",
            .expected_sample_alt_aligned_pileup = AltAlignedPileup::kNone,
        },
        {
            .test_name = "chooses_single_row_when_sample_specifies_single_row",
            .global_alt_aligned_pileup = AltAlignedPileup::kRows,
            .sample_alt_aligned_pileup_name = "single_row",
            .expected_sample_alt_aligned_pileup = AltAlignedPileup::kSingleRow,
        },
        {
            .test_name = "global_is_equal_to_sample",
            .global_alt_aligned_pileup = AltAlignedPileup::kDiffChannels,
            .sample_alt_aligned_pileup_name = "diff_channels",
            .expected_sample_alt_aligned_pileup =
                AltAlignedPileup::kDiffChannels,
        },
        {
            .test_name = "global_is_none_and_sample_is_rows",
            .global_alt_aligned_pileup = AltAlignedPileup::kNone,
            .sample_alt_aligned_pileup_name = "rows",
            .expected_sample_alt_aligned_pileup = AltAlignedPileup::kRows,
        },
    })));

struct CalculatePileupImageHeightTestData {
  std::string test_name;
  std::string pic_options_alt_aligned_pileup;
  int sample_1_pileup_height;
  std::string sample_1_alt_aligned_pileup;
  int sample_2_pileup_height;
  std::string sample_2_alt_aligned_pileup;
  int expected_pileup_image_height;
};

class CalculatePileupImageHeightTest
    : public testing::TestWithParam<CalculatePileupImageHeightTestData> {};

TEST_P(CalculatePileupImageHeightTest, CalculatePileupImageHeightTestCases) {
  const CalculatePileupImageHeightTestData& param = GetParam();
  MakeExamplesOptions options;
  options.mutable_pic_options()->set_alt_aligned_pileup(
      param.pic_options_alt_aligned_pileup);

  // Add first sample
  SampleOptions* sample_options = options.add_sample_options();
  sample_options->set_name("sample_1");
  sample_options->set_pileup_height(param.sample_1_pileup_height);
  sample_options->set_alt_aligned_pileup(param.sample_1_alt_aligned_pileup);

  // Add second sample
  SampleOptions* sample_options_2 = options.add_sample_options();
  sample_options_2->set_name("sample_2");
  sample_options_2->set_pileup_height(param.sample_2_pileup_height);
  sample_options_2->set_alt_aligned_pileup(param.sample_2_alt_aligned_pileup);

  CHECK_EQ(CalculatePileupImageHeight(options),
           param.expected_pileup_image_height);
}

INSTANTIATE_TEST_SUITE_P(
    CalculatePileupImageHeightTests, CalculatePileupImageHeightTest,
    testing::ValuesIn(std::vector<CalculatePileupImageHeightTestData>({
        {
            .test_name = "no_alt_aligned_pileup_set",
            .pic_options_alt_aligned_pileup = "none",
            .sample_1_pileup_height = 10,
            .sample_1_alt_aligned_pileup = "none",
            .sample_2_pileup_height = 10,
            .sample_2_alt_aligned_pileup = "none",
            .expected_pileup_image_height = 20,
        },
        {
            .test_name = "sample_1_single_row",
            .pic_options_alt_aligned_pileup = "none",
            .sample_1_pileup_height = 10,
            .sample_1_alt_aligned_pileup = "none",
            .sample_2_pileup_height = 10,
            .sample_2_alt_aligned_pileup = "single_row",
            .expected_pileup_image_height = 30,
        },
        {
            .test_name = "global_rows_no_sample_alt_aligned_pileup_set",
            .pic_options_alt_aligned_pileup = "rows",
            .sample_1_pileup_height = 10,
            .sample_1_alt_aligned_pileup = "",
            .sample_2_pileup_height = 10,
            .sample_2_alt_aligned_pileup = "",
            .expected_pileup_image_height = 60,
        },
        {
            .test_name = "global_rows_one_sample_alt_aligned_pileup_sets_none",
            .pic_options_alt_aligned_pileup = "rows",
            .sample_1_pileup_height = 10,
            .sample_1_alt_aligned_pileup = "none",
            .sample_2_pileup_height = 10,
            .sample_2_alt_aligned_pileup = "",
            .expected_pileup_image_height = 40,
        },
        {
            .test_name = "global_none_one_sample_alt_aligned_pileup_sets_rows",
            .pic_options_alt_aligned_pileup = "none",
            .sample_1_pileup_height = 10,
            .sample_1_alt_aligned_pileup = "none",
            .sample_2_pileup_height = 10,
            .sample_2_alt_aligned_pileup = "rows",
            .expected_pileup_image_height = 40,
        },
        {
            .test_name =
                "global_single_row_one_sample_alt_aligned_pileup_sets_none",
            .pic_options_alt_aligned_pileup = "single_row",
            .sample_1_pileup_height = 10,
            .sample_1_alt_aligned_pileup = "none",
            .sample_2_pileup_height = 10,
            .sample_2_alt_aligned_pileup = "",
            .expected_pileup_image_height = 30,
        },
    })));

struct BuildPileupForOneSampleTestData {
  std::string test_name;
  DeepVariantCall dv_call;
  std::string ref_bases;
  std::vector<Read> reads;
  int image_start_pos;
  std::vector<std::string> alt_alleles;
  std::vector<ImageRow> expected_image_rows;
};

class BuildPileupForOneSampleTest
    : public testing::TestWithParam<BuildPileupForOneSampleTestData> {};

TEST_P(BuildPileupForOneSampleTest, BuildPileupForOneSampleTestCases) {
  const BuildPileupForOneSampleTestData& param = GetParam();
  PileupImageOptions pileup_image_options = MakeDefaultPileupImageOptions(
      /*width=*/ 11, /*height=*/ 4, /*ref_band_height=*/ 1);
  auto channels = pileup_image_options.mutable_channels();
  channels->Add("read_base");
  channels->Add("base_quality");
  channels->Add("mapping_quality");
  pileup_image_options.set_num_channels(channels->size());

  std::vector<const Read*> read_ptrs;
  for (const Read& read : param.reads) {
    read_ptrs.push_back(&read);
  }

  std::vector<std::unique_ptr<ImageRow>> image_rows =
      PileupImageEncoderNative(pileup_image_options).BuildPileupForOneSample(
          param.dv_call,
          param.ref_bases,
          read_ptrs,
          param.image_start_pos,
          param.alt_alleles,
          SampleOptions(),
          0.0, nullptr, {});
  // Convert to a vector of ImageRow to make it easier to compare with the
  // expected image rows. Empty rows are represented as nullptr in image_rows.
  std::vector<ImageRow> image_rows_vec;
  for (const std::unique_ptr<ImageRow>& image_row : image_rows) {
    if (image_row != nullptr) {
      image_rows_vec.push_back(*image_row);
    } else {
      image_rows_vec.emplace_back(pileup_image_options.width(),
                                  pileup_image_options.num_channels());
    }
  }

  // Output image rows in human readable format. This is useful for debugging
  // failed tests.
  for (const ImageRow& image_row : image_rows_vec) {
    for (int channel = 0; channel < image_row.num_channels; ++channel) {
      std::string channel_row;
      for (int pos = 0; pos < image_row.width; ++pos) {
        channel_row += ", " +
            std::to_string(image_row.channel_data[channel][pos]);
      }
      LOG(INFO) << channel_row;
    }
  }

  EXPECT_THAT(image_rows_vec,
              testing::UnorderedElementsAreArray(param.expected_image_rows));
};

// For all test cases the pileup image options are the same. Width is 11, height
// is 4, ref_band_height is 1.
// Tests compare the image rows in the same order as in the expected_image_rows.
// expected image rows are created using MakeImageRow, the first row is the
// reference band, the rest are the main part of the image.
INSTANTIATE_TEST_SUITE_P(
    BuildPileupForOneSampleTests, BuildPileupForOneSampleTest,
    testing::ValuesIn(std::vector<BuildPileupForOneSampleTestData>({
      {
        .test_name = "simple_case",
        .dv_call = MakeDeepVariantCall(MakeVariant("A", {"G"}, 5)),
        .ref_bases = "ACGTACTCCCA",
        .reads = {
          MakeRead("chr1", 0, "ACGTGCTCCCA", {"11M"}, "read_2"),
          MakeRead("chr1", 0, "ACGTGCTCCCA", {"11M"}, "read_3"),
        },
        .image_start_pos = 0,
        .alt_alleles = {"G"},
        .expected_image_rows = {
                *MakeImageRow({
                    {250, 30, 180, 100, 250, 30, 100, 30, 30, 30, 250},
                    {254, 254, 254, 254, 254, 254, 254, 254, 254, 254, 254},
                    {254, 254, 254, 254, 254, 254, 254, 254, 254, 254, 254}},
                              11, 3).get(),
                *MakeImageRow({
                    {250, 30, 180, 100, 180, 30, 100, 30, 30, 30, 250},
                    {190, 190, 190, 190, 190, 190, 190, 190, 190, 190, 190},
                    {254, 254, 254, 254, 254, 254, 254, 254, 254, 254, 254}},
                              11, 3).get(),
                *MakeImageRow({
                    {250, 30, 180, 100, 180, 30, 100, 30, 30, 30, 250},
                    {190, 190, 190, 190, 190, 190, 190, 190, 190, 190, 190},
                    {254, 254, 254, 254, 254, 254, 254, 254, 254, 254, 254}},
                              11, 3).get(),
                *MakeImageRow({
                    {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}},
                              11, 3).get(),
        }
      }
      , {
        .test_name = "no_reads",
        .dv_call = MakeDeepVariantCall(MakeVariant("A", {"G"}, 5)),
        .ref_bases = "ACGTACTCCCA",
        .reads = {},
        .image_start_pos = 0,
        .alt_alleles = {"G"},
        .expected_image_rows = {
                *MakeImageRow({
                    {250, 30, 180, 100, 250, 30, 100, 30, 30, 30, 250},
                    {254, 254, 254, 254, 254, 254, 254, 254, 254, 254, 254},
                    {254, 254, 254, 254, 254, 254, 254, 254, 254, 254, 254}},
                              11, 3).get(),
                *MakeImageRow({
                    {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}},
                              11, 3).get(),
                *MakeImageRow({
                    {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}},
                              11, 3).get(),
                *MakeImageRow({
                    {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}},
                              11, 3).get(),
        }
      }
      , {
        .test_name = "numer_of_reads_greater_than_max_reads",
        .dv_call = MakeDeepVariantCall(MakeVariant("A", {"AGG"}, 5)),
        .ref_bases = "ACGTACTCCCA",
        .reads = {
          MakeRead("chr1", 0, "ACGTAGGCTCCCA", {"5M", "2I", "5M"}, "read_2"),
          MakeRead("chr1", 0, "ACGTAGGCTCCCA", {"5M", "2I", "5M"}, "read_3"),
          MakeRead("chr1", 0, "ACGTAGGGCTCCCA", {"5M", "3I", "5M"}, "read_4"),
          MakeRead("chr1", 0, "ACGTAGGGCTCCCA", {"5M", "3I", "5M"}, "read_5"),
        },
        .image_start_pos = 0,
        .alt_alleles = {"G"},
        .expected_image_rows = {
                *MakeImageRow({
                    {250, 30, 180, 100, 250, 30, 100, 30, 30, 30, 250},
                    {254, 254, 254, 254, 254, 254, 254, 254, 254, 254, 254},
                    {254, 254, 254, 254, 254, 254, 254, 254, 254, 254, 254}},
                              11, 3).get(),
                *MakeImageRow({
                    {250, 30, 180, 100, 0, 30, 100, 30, 30, 30, 0},
                    {190, 190, 190, 190, 190, 190, 190, 190, 190, 190, 0},
                    {254, 254, 254, 254, 254, 254, 254, 254, 254, 254, 0}},
                              11, 3).get(),
                *MakeImageRow({
                    {250, 30, 180, 100, 0, 30, 100, 30, 30, 30, 0},
                    {190, 190, 190, 190, 190, 190, 190, 190, 190, 190, 0},
                    {254, 254, 254, 254, 254, 254, 254, 254, 254, 254, 0}},
                              11, 3).get(),
                *MakeImageRow({
                    {250, 30, 180, 100, 0, 30, 100, 30, 30, 30, 0},
                    {190, 190, 190, 190, 190, 190, 190, 190, 190, 190, 0},
                    {254, 254, 254, 254, 254, 254, 254, 254, 254, 254, 0}},
                              11, 3).get(),
        }
      }
      , {
        .test_name = "image_creation_with_haplotype_sorting",
        .dv_call = MakeDeepVariantCall(MakeVariant("A", {"AGG", "AGGG"}, 5)),
        .ref_bases = "ACGTACTCCCA",
        .reads = {
          MakeRead("chr1", 0, "ACGTAGGCTCCCA", {"5M", "2I", "5M"}, "read_2", 2),
          MakeRead("chr1", 0, "TCGTAGGCTCCCA", {"5M", "2I", "5M"}, "read_3", 0),
          MakeRead("chr1", 0, "CCGTAGGGCTCCCA", {"5M", "3I", "5M"}, "read_4",
                   1),
        },
        .image_start_pos = 0,
        .alt_alleles = {"G"},
        .expected_image_rows = {
                *MakeImageRow({
                    {250, 30, 180, 100, 250, 30, 100, 30, 30, 30, 250},
                    {254, 254, 254, 254, 254, 254, 254, 254, 254, 254, 254},
                    {254, 254, 254, 254, 254, 254, 254, 254, 254, 254, 254}},
                              11, 3).get(),
                *MakeImageRow({
                    {250, 30, 180, 100, 0, 30, 100, 30, 30, 30, 0},
                    {190, 190, 190, 190, 190, 190, 190, 190, 190, 190, 0},
                    {254, 254, 254, 254, 254, 254, 254, 254, 254, 254, 0}},
                              11, 3).get(),
                *MakeImageRow({
                    {100, 30, 180, 100, 0, 30, 100, 30, 30, 30, 0},
                    {190, 190, 190, 190, 190, 190, 190, 190, 190, 190, 0},
                    {254, 254, 254, 254, 254, 254, 254, 254, 254, 254, 0}},
                              11, 3).get(),
                *MakeImageRow({
                    {30, 30, 180, 100, 0, 30, 100, 30, 30, 30, 0},
                    {190, 190, 190, 190, 190, 190, 190, 190, 190, 190, 0},
                    {254, 254, 254, 254, 254, 254, 254, 254, 254, 254, 0}},
                              11, 3).get(),
        }
      }
})));

std::vector<unsigned char> ConcatExpectedPileupImages(
    std::vector<std::string> expected_pileups,
    std::unordered_map<std::string, std::vector<unsigned char>>
        expected_pileups_by_name) {
  std::vector<unsigned char> concatenated_vector;
  for (std::string name : expected_pileups) {
    std::vector<unsigned char> row = expected_pileups_by_name[name];
    std::copy(row.begin(), row.end(), std::back_inserter(concatenated_vector));
  }
  return concatenated_vector;
}

// Alt channel index for the FillPileupArrayTest images, where channel 5 plays
// base_differs_from_ref and channel 0 plays read_base.
int DefaultAltChannelIndex(AltAlignedPileup alt_aligned_pileup) {
  return alt_aligned_pileup == AltAlignedPileup::kDiffChannels ? 5 : 0;
}

struct FillPileupArrayTestData {
  std::string test_name;
  int expected_num_rows;
  int expected_num_channels;
  AltAlignedPileup alt_aligned_pileup;
  std::vector<int> alt_image_row_indices;
  std::vector<std::string> expected_pileup_images;
};

class FillPileupArrayTest
    : public testing::TestWithParam<FillPileupArrayTestData> {};

TEST_P(FillPileupArrayTest, FillPileupArrayTestCases) {
  int num_channels = 7;
  int width = 5;
  std::vector<std::unique_ptr<ImageRow>> input;
  input.emplace_back(MakeImageRow({{11, 11, 11, 11, 11},
                                   {21, 21, 21, 21, 21},
                                   {31, 31, 31, 31, 31},
                                   {41, 41, 41, 41, 41},
                                   {51, 51, 51, 51, 51},
                                   {61, 61, 61, 61, 61},
                                   {71, 71, 71, 71, 71}},
                                  width, num_channels));
  input.emplace_back(MakeImageRow({{12, 12, 12, 12, 12},
                                   {22, 22, 22, 22, 22},
                                   {32, 32, 32, 32, 32},
                                   {42, 42, 42, 42, 42},
                                   {52, 52, 52, 52, 52},
                                   {62, 62, 62, 62, 62},
                                   {72, 72, 72, 72, 72}},
                                  width, num_channels));
  input.emplace_back(MakeImageRow({{13, 13, 13, 13, 13},
                                   {23, 23, 23, 23, 23},
                                   {33, 33, 33, 33, 33},
                                   {43, 43, 43, 43, 43},
                                   {53, 53, 53, 53, 53},
                                   {63, 63, 63, 63, 63},
                                   {73, 73, 73, 73, 73}},
                                  width, num_channels));
  // In order to distinguish channel 8 and 9 "-5" is added to channel 8 and
  // "+5" is added to channel 9.
  std::vector<std::vector<std::unique_ptr<ImageRow>>> alt_rows(2);
  alt_rows[0].emplace_back(
      MakeImageRow({{11 - 5, 11 - 5, 11 - 5, 11 - 5, 11 - 5},
                    {1, 1, 1, 1, 1},
                    {1, 1, 1, 1, 1},
                    {1, 1, 1, 1, 1},
                    {1, 1, 1, 1, 1},
                    {61 - 5, 61 - 5, 61 - 5, 61 - 5, 61 - 5},
                    {1, 1, 1, 1, 1}},
                   width, num_channels));
  alt_rows[0].emplace_back(
      MakeImageRow({{12 - 5, 12 - 5, 12 - 5, 12 - 5, 12 - 5},
                    {1, 1, 1, 1, 1},
                    {1, 1, 1, 1, 1},
                    {1, 1, 1, 1, 1},
                    {1, 1, 1, 1, 1},
                    {62 - 5, 62 - 5, 62 - 5, 62 - 5, 62 - 5},
                    {1, 1, 1, 1, 1}},
                   width, num_channels));
  alt_rows[0].emplace_back(
      MakeImageRow({{13 - 5, 13 - 5, 13 - 5, 13 - 5, 13 - 5},
                    {1, 1, 1, 1, 1},
                    {1, 1, 1, 1, 1},
                    {1, 1, 1, 1, 1},
                    {1, 1, 1, 1, 1},
                    {63 - 5, 63 - 5, 63 - 5, 63 - 5, 63 - 5},
                    {1, 1, 1, 1, 1}},
                   width, num_channels));
  std::vector<std::unique_ptr<ImageRow>> alt_rows_2;
  alt_rows[1].emplace_back(
      MakeImageRow({{11 + 5, 11 + 5, 11 + 5, 11 + 5, 11 + 5},
                    {1, 1, 1, 1, 1},
                    {1, 1, 1, 1, 1},
                    {1, 1, 1, 1, 1},
                    {1, 1, 1, 1, 1},
                    {61 + 5, 61 + 5, 61 + 5, 61 + 5, 61 + 5},
                    {1, 1, 1, 1, 1}},
                   width, num_channels));
  alt_rows[1].emplace_back(
      MakeImageRow({{12 + 5, 12 + 5, 12 + 5, 12 + 5, 12 + 5},
                    {1, 1, 1, 1, 1},
                    {1, 1, 1, 1, 1},
                    {1, 1, 1, 1, 1},
                    {1, 1, 1, 1, 1},
                    {62 + 5, 62 + 5, 62 + 5, 62 + 5, 62 + 5},
                    {1, 1, 1, 1, 1}},
                   width, num_channels));
  alt_rows[1].emplace_back(
      MakeImageRow({{13 + 5, 13 + 5, 13 + 5, 13 + 5, 13 + 5},
                    {1, 1, 1, 1, 1},
                    {1, 1, 1, 1, 1},
                    {1, 1, 1, 1, 1},
                    {1, 1, 1, 1, 1},
                    {63 + 5, 63 + 5, 63 + 5, 63 + 5, 63 + 5},
                    {1, 1, 1, 1, 1}},
                   width, num_channels));

  std::unordered_map<std::string, std::vector<unsigned char>>
      expected_pileup_image_by_name = {
          {"ref_row",
           {
               11, 21, 31, 41, 51, 61, 71, 11, 21, 31, 41, 51,
               61, 71, 11, 21, 31, 41, 51, 61, 71, 11, 21, 31,
               41, 51, 61, 71, 11, 21, 31, 41, 51, 61, 71,

               12, 22, 32, 42, 52, 62, 72, 12, 22, 32, 42, 52,
               62, 72, 12, 22, 32, 42, 52, 62, 72, 12, 22, 32,
               42, 52, 62, 72, 12, 22, 32, 42, 52, 62, 72,

               13, 23, 33, 43, 53, 63, 73, 13, 23, 33, 43, 53,
               63, 73, 13, 23, 33, 43, 53, 63, 73, 13, 23, 33,
               43, 53, 63, 73, 13, 23, 33, 43, 53, 63, 73,
           }},
          {"alt_row_1",
           {
               11 - 5, 1, 1,      1, 1,      61 - 5, 1, 11 - 5, 1, 1,      1, 1,
               61 - 5, 1, 11 - 5, 1, 1,      1,      1, 61 - 5, 1, 11 - 5, 1, 1,
               1,      1, 61 - 5, 1, 11 - 5, 1,      1, 1,      1, 61 - 5, 1,

               12 - 5, 1, 1,      1, 1,      62 - 5, 1, 12 - 5, 1, 1,      1, 1,
               62 - 5, 1, 12 - 5, 1, 1,      1,      1, 62 - 5, 1, 12 - 5, 1, 1,
               1,      1, 62 - 5, 1, 12 - 5, 1,      1, 1,      1, 62 - 5, 1,

               13 - 5, 1, 1,      1, 1,      63 - 5, 1, 13 - 5, 1, 1,      1, 1,
               63 - 5, 1, 13 - 5, 1, 1,      1,      1, 63 - 5, 1, 13 - 5, 1, 1,
               1,      1, 63 - 5, 1, 13 - 5, 1,      1, 1,      1, 63 - 5, 1,
           }},
          {"alt_row_2",
           {
               11 + 5, 1, 1,      1, 1,      61 + 5, 1, 11 + 5, 1, 1,      1, 1,
               61 + 5, 1, 11 + 5, 1, 1,      1,      1, 61 + 5, 1, 11 + 5, 1, 1,
               1,      1, 61 + 5, 1, 11 + 5, 1,      1, 1,      1, 61 + 5, 1,

               12 + 5, 1, 1,      1, 1,      62 + 5, 1, 12 + 5, 1, 1,      1, 1,
               62 + 5, 1, 12 + 5, 1, 1,      1,      1, 62 + 5, 1, 12 + 5, 1, 1,
               1,      1, 62 + 5, 1, 12 + 5, 1,      1, 1,      1, 62 + 5, 1,

               13 + 5, 1, 1,      1, 1,      63 + 5, 1, 13 + 5, 1, 1,      1, 1,
               63 + 5, 1, 13 + 5, 1, 1,      1,      1, 63 + 5, 1, 13 + 5, 1, 1,
               1,      1, 63 + 5, 1, 13 + 5, 1,      1, 1,      1, 63 + 5, 1,
           }},
          {"base_channels",
           {
               11, 21, 31, 41, 51, 61, 71, 11 - 5, 11 + 5,
               11, 21, 31, 41, 51, 61, 71, 11 - 5, 11 + 5,
               11, 21, 31, 41, 51, 61, 71, 11 - 5, 11 + 5,
               11, 21, 31, 41, 51, 61, 71, 11 - 5, 11 + 5,
               11, 21, 31, 41, 51, 61, 71, 11 - 5, 11 + 5,

               12, 22, 32, 42, 52, 62, 72, 12 - 5, 12 + 5,
               12, 22, 32, 42, 52, 62, 72, 12 - 5, 12 + 5,
               12, 22, 32, 42, 52, 62, 72, 12 - 5, 12 + 5,
               12, 22, 32, 42, 52, 62, 72, 12 - 5, 12 + 5,
               12, 22, 32, 42, 52, 62, 72, 12 - 5, 12 + 5,

               13, 23, 33, 43, 53, 63, 73, 13 - 5, 13 + 5,
               13, 23, 33, 43, 53, 63, 73, 13 - 5, 13 + 5,
               13, 23, 33, 43, 53, 63, 73, 13 - 5, 13 + 5,
               13, 23, 33, 43, 53, 63, 73, 13 - 5, 13 + 5,
               13, 23, 33, 43, 53, 63, 73, 13 - 5, 13 + 5,
           }},
          {"diff_channels",
           {
               11, 21, 31, 41, 51, 61, 71, 61 - 5, 61 + 5,
               11, 21, 31, 41, 51, 61, 71, 61 - 5, 61 + 5,
               11, 21, 31, 41, 51, 61, 71, 61 - 5, 61 + 5,
               11, 21, 31, 41, 51, 61, 71, 61 - 5, 61 + 5,
               11, 21, 31, 41, 51, 61, 71, 61 - 5, 61 + 5,

               12, 22, 32, 42, 52, 62, 72, 62 - 5, 62 + 5,
               12, 22, 32, 42, 52, 62, 72, 62 - 5, 62 + 5,
               12, 22, 32, 42, 52, 62, 72, 62 - 5, 62 + 5,
               12, 22, 32, 42, 52, 62, 72, 62 - 5, 62 + 5,
               12, 22, 32, 42, 52, 62, 72, 62 - 5, 62 + 5,

               13, 23, 33, 43, 53, 63, 73, 63 - 5, 63 + 5,
               13, 23, 33, 43, 53, 63, 73, 63 - 5, 63 + 5,
               13, 23, 33, 43, 53, 63, 73, 63 - 5, 63 + 5,
               13, 23, 33, 43, 53, 63, 73, 63 - 5, 63 + 5,
               13, 23, 33, 43, 53, 63, 73, 63 - 5, 63 + 5,
           }}};

  const FillPileupArrayTestData& param = GetParam();
  int size = input.size() * param.expected_num_rows * width *
             param.expected_num_channels;
  std::vector<unsigned char> pileup_image(size, 0);
  FillPileupArray(input, alt_rows, param.alt_aligned_pileup,
                  DefaultAltChannelIndex(param.alt_aligned_pileup),
                  &pileup_image, size, 0, param.alt_image_row_indices);
  std::vector<unsigned char> expected_pilup_image = ConcatExpectedPileupImages(
      param.expected_pileup_images, expected_pileup_image_by_name);
  EXPECT_THAT(pileup_image, testing::ElementsAreArray(expected_pilup_image));
}

TEST_P(FillPileupArrayTest, NullptrRowsMatchZeroAllocatedRows) {
  int num_channels = 7;
  int width = 5;
  auto make_populated_row = [&](unsigned char base_val) {
    return MakeImageRow({std::vector<unsigned char>(width, base_val),
                         std::vector<unsigned char>(width, base_val + 10),
                         std::vector<unsigned char>(width, base_val + 20),
                         std::vector<unsigned char>(width, base_val + 30),
                         std::vector<unsigned char>(width, base_val + 40),
                         std::vector<unsigned char>(width, base_val + 50),
                         std::vector<unsigned char>(width, base_val + 60)},
                        width, num_channels);
  };

  // Construct inputs where some rows are empty in ref, some in alt0, some in
  // alt1, and the final row is empty in all three.
  std::vector<std::unique_ptr<ImageRow>> input_with_nulls;
  input_with_nulls.push_back(make_populated_row(11));
  input_with_nulls.push_back(nullptr);
  input_with_nulls.push_back(nullptr);

  std::vector<std::vector<std::unique_ptr<ImageRow>>> alt_with_nulls(2);
  alt_with_nulls[0].push_back(make_populated_row(6));
  alt_with_nulls[0].push_back(make_populated_row(7));
  alt_with_nulls[0].push_back(nullptr);
  alt_with_nulls[1].push_back(make_populated_row(16));
  alt_with_nulls[1].push_back(nullptr);
  alt_with_nulls[1].push_back(nullptr);

  std::vector<std::unique_ptr<ImageRow>> input_with_zeros;
  input_with_zeros.push_back(make_populated_row(11));
  input_with_zeros.push_back(std::make_unique<ImageRow>(width, num_channels));
  input_with_zeros.push_back(std::make_unique<ImageRow>(width, num_channels));

  std::vector<std::vector<std::unique_ptr<ImageRow>>> alt_with_zeros(2);
  alt_with_zeros[0].push_back(make_populated_row(6));
  alt_with_zeros[0].push_back(make_populated_row(7));
  alt_with_zeros[0].push_back(std::make_unique<ImageRow>(width, num_channels));
  alt_with_zeros[1].push_back(make_populated_row(16));
  alt_with_zeros[1].push_back(std::make_unique<ImageRow>(width, num_channels));
  alt_with_zeros[1].push_back(std::make_unique<ImageRow>(width, num_channels));

  const FillPileupArrayTestData& param = GetParam();
  int size = input_with_nulls.size() * param.expected_num_rows * width *
             param.expected_num_channels;
  // Pre-fill with non-zero bytes to verify nullptr rows are explicitly zeroed.
  std::vector<unsigned char> actual_image(size, 255);
  std::vector<unsigned char> expected_image(size, 255);
  const int alt_channel_index =
      DefaultAltChannelIndex(param.alt_aligned_pileup);
  FillPileupArray(input_with_nulls, alt_with_nulls, param.alt_aligned_pileup,
                  alt_channel_index, &actual_image, size, 0,
                  param.alt_image_row_indices);
  FillPileupArray(input_with_zeros, alt_with_zeros, param.alt_aligned_pileup,
                  alt_channel_index, &expected_image, size, 0,
                  param.alt_image_row_indices);
  EXPECT_THAT(actual_image, testing::ElementsAreArray(expected_image));
}

INSTANTIATE_TEST_SUITE_P(
    FillPileupArrayTests, FillPileupArrayTest,
    testing::ValuesIn(std::vector<FillPileupArrayTestData>({
        {
            .test_name = "test_alt_aligned_pileup_none",
            .expected_num_rows = 1,
            .expected_num_channels = 7,
            .alt_aligned_pileup = AltAlignedPileup::kNone,
            .alt_image_row_indices = {},
            .expected_pileup_images = {"ref_row"},
        },
        {.test_name = "test_alt_aligned_pileup_base_channels",
         .expected_num_rows = 1,
         .expected_num_channels = 9,
         .alt_aligned_pileup = AltAlignedPileup::kBaseChannels,
         .alt_image_row_indices = {},
         .expected_pileup_images = {"base_channels"}},
        {
            .test_name = "test_alt_aligned_pileup_diff_channels",
            .expected_num_rows = 1,
            .expected_num_channels = 9,
            .alt_aligned_pileup = AltAlignedPileup::kDiffChannels,
            .alt_image_row_indices = {},
            .expected_pileup_images = {"diff_channels"},
        },
        {.test_name = "test_alt_aligned_pileup_rows",
         .expected_num_rows = 3,
         .expected_num_channels = 7,
         .alt_aligned_pileup = AltAlignedPileup::kRows,
         .alt_image_row_indices = {0, 1},
         .expected_pileup_images = {"ref_row", "alt_row_1", "alt_row_2"}},
        {
            .test_name = "test_alt_aligned_pileup_single_row_first",
            .expected_num_rows = 2,
            .expected_num_channels = 7,
            .alt_aligned_pileup = AltAlignedPileup::kSingleRow,
            .alt_image_row_indices = {0},
            .expected_pileup_images = {"ref_row", "alt_row_1"},
        },
        {
            .test_name = "test_alt_aligned_pileup_single_row_second",
            .expected_num_rows = 2,
            .expected_num_channels = 7,
            .alt_aligned_pileup = AltAlignedPileup::kSingleRow,
            .alt_image_row_indices = {1},
            .expected_pileup_images = {"ref_row", "alt_row_2"},
        },
    })));

struct FillPileupArrayBySampleTestData {
  std::string test_name;
  std::string alt_aligned_pileup;
  std::string sample_1_alt_aligned_pileup;
  std::string sample_2_alt_aligned_pileup;
  std::vector<std::string> alt_combination;
  std::vector<std::string> expected_pileup_images;
};

class FillPileupArrayBySampleTest
    : public testing::TestWithParam<FillPileupArrayBySampleTestData> {};

INSTANTIATE_TEST_SUITE_P(
    FillPileupArrayBySampleTests, FillPileupArrayBySampleTest,
    testing::ValuesIn(std::vector<FillPileupArrayBySampleTestData>(
        {{.test_name = "test_alt_aligned_pileup_global_none",
          .alt_aligned_pileup = "none",
          .sample_1_alt_aligned_pileup = "",
          .sample_2_alt_aligned_pileup = "",
          .alt_combination = {"A"},
          .expected_pileup_images = {"sample_1_ref_row", "sample_2_ref_row"}},
         {.test_name = "test_alt_aligned_pileup_global_rows",
          .alt_aligned_pileup = "rows",
          .sample_1_alt_aligned_pileup = "",
          .sample_2_alt_aligned_pileup = "",
          .alt_combination = {"A"},
          .expected_pileup_images = {"sample_1_ref_row", "sample_1_alt_row_1",
                                     "sample_1_alt_row_2", "sample_2_ref_row",
                                     "sample_2_alt_row_1",
                                     "sample_2_alt_row_2"}},
         {.test_name = "test_alt_aligned_pileup_global_single_row",
          .alt_aligned_pileup = "single_row",
          .sample_1_alt_aligned_pileup = "",
          .sample_2_alt_aligned_pileup = "",
          .alt_combination = {"A"},
          .expected_pileup_images = {"sample_1_ref_row", "sample_1_alt_row_1",
                                     "sample_2_ref_row", "sample_2_alt_row_1"}},
         {.test_name =
              "test_alt_aligned_pileup_global_single_row_second_is_longer",
          .alt_aligned_pileup = "single_row",
          .sample_1_alt_aligned_pileup = "",
          .sample_2_alt_aligned_pileup = "",
          .alt_combination = {"A", "AA"},
          .expected_pileup_images = {"sample_1_ref_row", "sample_1_alt_row_2",
                                     "sample_2_ref_row", "sample_2_alt_row_2"}},
         {.test_name = "test_alt_aligned_pileup_global_rows_sample_1_none",
          .alt_aligned_pileup = "rows",
          .sample_1_alt_aligned_pileup = "none",
          .sample_2_alt_aligned_pileup = "",
          .alt_combination = {"A"},
          .expected_pileup_images = {"sample_1_ref_row", "sample_2_ref_row",
                                     "sample_2_alt_row_1",
                                     "sample_2_alt_row_2"}},
         {.test_name = "test_alt_aligned_pileup_global_rows_sample_2_none",
          .alt_aligned_pileup = "rows",
          .sample_1_alt_aligned_pileup = "",
          .sample_2_alt_aligned_pileup = "none",
          .alt_combination = {"A"},
          .expected_pileup_images = {"sample_1_ref_row", "sample_1_alt_row_1",
                                     "sample_1_alt_row_2", "sample_2_ref_row"}},
         {.test_name =
              "test_alt_aligned_pileup_global_single_row_sample_1_none",
          .alt_aligned_pileup = "single_row",
          .sample_1_alt_aligned_pileup = "none",
          .sample_2_alt_aligned_pileup = "",
          .alt_combination = {"A"},
          .expected_pileup_images = {"sample_1_ref_row", "sample_2_ref_row",
                                     "sample_2_alt_row_1"}},
         {.test_name =
              "test_alt_aligned_pileup_global_single_row_sample_2_none",
          .alt_aligned_pileup = "single_row",
          .sample_1_alt_aligned_pileup = "",
          .sample_2_alt_aligned_pileup = "none",
          .alt_combination = {"A"},
          .expected_pileup_images = {"sample_1_ref_row", "sample_1_alt_row_1",
                                     "sample_2_ref_row"}}})));

TEST_P(FillPileupArrayBySampleTest, FillPileupArrayBySampleTestCases) {
  int height = 2;
  int width = 5;
  int num_channels = 2;

  std::vector<std::unique_ptr<ImageRow>> sample_1_input;
  sample_1_input.emplace_back(MakeImageRow(
      {{11, 11, 11, 11, 11}, {21, 21, 21, 21, 21}}, width, num_channels));
  sample_1_input.emplace_back(MakeImageRow(
      {{12, 12, 12, 12, 12}, {22, 22, 22, 22, 22}}, width, num_channels));
  // In order to distinguish channel 8 and 9 "-5" is added to channel 8 and
  // "+5" is added to channel 9.
  std::vector<std::vector<std::unique_ptr<ImageRow>>> sample_1_alt_rows(2);
  sample_1_alt_rows[0].emplace_back(
      MakeImageRow({{11 - 5, 11 - 5, 11 - 5, 11 - 5, 11 - 5}, {1, 1, 1, 1, 1}},
                   width, num_channels));
  sample_1_alt_rows[0].emplace_back(
      MakeImageRow({{12 - 5, 12 - 5, 12 - 5, 12 - 5, 12 - 5}, {1, 1, 1, 1, 1}},
                   width, num_channels));
  sample_1_alt_rows[1].emplace_back(
      MakeImageRow({{11 + 5, 11 + 5, 11 + 5, 11 + 5, 11 + 5}, {1, 1, 1, 1, 1}},
                   width, num_channels));
  sample_1_alt_rows[1].emplace_back(
      MakeImageRow({{12 + 5, 12 + 5, 12 + 5, 12 + 5, 12 + 5}, {1, 1, 1, 1, 1}},
                   width, num_channels));

  std::vector<std::unique_ptr<ImageRow>> sample_2_input;
  sample_2_input.emplace_back(MakeImageRow(
      {{51, 51, 51, 51, 51}, {61, 61, 61, 61, 61}}, width, num_channels));
  sample_2_input.emplace_back(MakeImageRow(
      {{52, 52, 52, 52, 52}, {62, 62, 62, 62, 62}}, width, num_channels));
  // In order to distinguish channel 8 and 9 "-5" is added to channel 8 and
  // "+5" is added to channel 9.
  std::vector<std::vector<std::unique_ptr<ImageRow>>> sample_2_alt_rows(2);
  sample_2_alt_rows[0].emplace_back(
      MakeImageRow({{51 - 5, 51 - 5, 51 - 5, 51 - 5, 51 - 5}, {1, 1, 1, 1, 1}},
                   width, num_channels));
  sample_2_alt_rows[0].emplace_back(
      MakeImageRow({{52 - 5, 52 - 5, 52 - 5, 52 - 5, 52 - 5}, {1, 1, 1, 1, 1}},
                   width, num_channels));
  sample_2_alt_rows[1].emplace_back(
      MakeImageRow({{51 + 5, 51 + 5, 51 + 5, 51 + 5, 51 + 5}, {1, 1, 1, 1, 1}},
                   width, num_channels));
  sample_2_alt_rows[1].emplace_back(
      MakeImageRow({{52 + 5, 52 + 5, 52 + 5, 52 + 5, 52 + 5}, {1, 1, 1, 1, 1}},
                   width, num_channels));

  std::vector<std::vector<std::unique_ptr<ImageRow>>> image_per_sample;
  image_per_sample.push_back(std::move(sample_1_input));
  image_per_sample.push_back(std::move(sample_2_input));

  std::vector<std::vector<std::vector<std::unique_ptr<ImageRow>>>>
      alt_image_per_sample;
  alt_image_per_sample.push_back(std::move(sample_1_alt_rows));
  alt_image_per_sample.push_back(std::move(sample_2_alt_rows));

  std::unordered_map<std::string, std::vector<unsigned char>>
      expected_pileup_image_by_name = {
          {"sample_1_ref_row",
           {
               11, 21, 11, 21, 11, 21, 11, 21, 11, 21,
               12, 22, 12, 22, 12, 22, 12, 22, 12, 22,
           }},
          {"sample_1_alt_row_1",
           {
               11 - 5, 1, 11 - 5, 1, 11 - 5, 1, 11 - 5, 1, 11 - 5, 1,
               12 - 5, 1, 12 - 5, 1, 12 - 5, 1, 12 - 5, 1, 12 - 5, 1,
           }},
          {"sample_1_alt_row_2",
           {
               11 + 5, 1, 11 + 5, 1, 11 + 5, 1, 11 + 5, 1, 11 + 5, 1,
               12 + 5, 1, 12 + 5, 1, 12 + 5, 1, 12 + 5, 1, 12 + 5, 1,
           }},
          {"sample_2_ref_row",
           {
               51, 61, 51, 61, 51, 61, 51, 61, 51, 61,
               52, 62, 52, 62, 52, 62, 52, 62, 52, 62,
           }},
          {"sample_2_alt_row_1",
           {
               51 - 5, 1, 51 - 5, 1, 51 - 5, 1, 51 - 5, 1, 51 - 5, 1,

               52 - 5, 1, 52 - 5, 1, 52 - 5, 1, 52 - 5, 1, 52 - 5, 1,
           }},
          {"sample_2_alt_row_2",
           {
               51 + 5, 1, 51 + 5, 1, 51 + 5, 1, 51 + 5, 1, 51 + 5, 1,

               52 + 5, 1, 52 + 5, 1, 52 + 5, 1, 52 + 5, 1, 52 + 5, 1,
           }}};

  const FillPileupArrayBySampleTestData& param = GetParam();
  MakeExamplesOptions options;
  options.mutable_pic_options()->set_height(height);
  options.mutable_pic_options()->set_width(width);
  options.mutable_pic_options()->set_num_channels(num_channels);
  options.mutable_pic_options()->set_alt_aligned_pileup(
      param.alt_aligned_pileup);
  options.mutable_pic_options()->set_types_to_alt_align("all");

  // Add first sample
  SampleOptions* sample_options = options.add_sample_options();
  sample_options->set_name("sample_1");
  sample_options->set_pileup_height(height);
  sample_options->set_alt_aligned_pileup(param.sample_1_alt_aligned_pileup);

  // Add second sample
  SampleOptions* sample_options_2 = options.add_sample_options();
  sample_options_2->set_name("sample_2");
  sample_options_2->set_pileup_height(height);
  sample_options_2->set_alt_aligned_pileup(param.sample_2_alt_aligned_pileup);

  int pileup_image_height = CalculatePileupImageHeight(options);
  int size = pileup_image_height * width * num_channels;
  std::vector<unsigned char> pileup_image(size, 0);
  FillPileupArrayBySample(image_per_sample, alt_image_per_sample, options,
                          param.alt_combination, &pileup_image, size);
  std::vector<unsigned char> expected_pilup_image = ConcatExpectedPileupImages(
      param.expected_pileup_images, expected_pileup_image_by_name);
  EXPECT_EQ(pileup_image.size(), size);
  EXPECT_THAT(pileup_image, testing::ElementsAreArray(expected_pilup_image));
}

MakeExamplesOptions MakeAltAlignedOptions(
    const std::string& alt_aligned_pileup,
    absl::Span<const std::string> channels) {
  MakeExamplesOptions options;
  options.mutable_pic_options()->set_alt_aligned_pileup(alt_aligned_pileup);
  for (const std::string& channel : channels) {
    options.mutable_pic_options()->add_channels(channel);
  }
  return options;
}

TEST(GetAltAlignedChannelIndexTest, FindsChannelInChannelList) {
  const std::vector<std::string> default_channels = {
      "read_base", "base_quality",          "mapping_quality",
      "strand",    "read_supports_variant", "base_differs_from_ref"};
  const std::vector<std::string> no_base_quality = {
      "read_base", "mapping_quality", "strand", "read_supports_variant",
      "base_differs_from_ref"};
  EXPECT_EQ(GetAltAlignedChannelIndex(
                MakeAltAlignedOptions("diff_channels", default_channels)),
            5);
  EXPECT_EQ(GetAltAlignedChannelIndex(
                MakeAltAlignedOptions("diff_channels", no_base_quality)),
            4);
  EXPECT_EQ(GetAltAlignedChannelIndex(
                MakeAltAlignedOptions("base_channels", no_base_quality)),
            0);
  EXPECT_EQ(
      GetAltAlignedChannelIndex(MakeAltAlignedOptions("rows", no_base_quality)),
      -1);
  // *_alternate_allele_* names have no ImageRow channel and are skipped.
  EXPECT_EQ(GetAltAlignedChannelIndex(MakeAltAlignedOptions(
                "diff_channels", {"diff_channels_alternate_allele_1",
                                  "diff_channels_alternate_allele_2",
                                  "read_base", "base_differs_from_ref"})),
            1);
  EXPECT_DEATH(GetAltAlignedChannelIndex(
                   MakeAltAlignedOptions("diff_channels", {"read_base"})),
               "needs the base_differs_from_ref channel");
}

// With base_quality left out, base_differs_from_ref is channel 1 of 2. The
// alt-aligned channels must be read from it (40 and 60), not from channel 5.
TEST(FillPileupArrayBySampleTest, DiffChannelsWithoutBaseQuality) {
  const int width = 2;
  const int num_channels = 2;
  MakeExamplesOptions options = MakeAltAlignedOptions(
      "diff_channels",
      {"read_base", "base_differs_from_ref", "diff_channels_alternate_allele_1",
       "diff_channels_alternate_allele_2"});
  options.mutable_pic_options()->set_width(width);
  options.add_sample_options()->set_pileup_height(1);

  std::vector<std::vector<std::unique_ptr<ImageRow>>> image_per_sample(1);
  image_per_sample[0].push_back(
      MakeImageRow({{10, 10}, {20, 20}}, width, num_channels));
  std::vector<std::vector<std::vector<std::unique_ptr<ImageRow>>>>
      alt_image_per_sample(1);
  alt_image_per_sample[0].resize(2);
  alt_image_per_sample[0][0].push_back(
      MakeImageRow({{30, 30}, {40, 40}}, width, num_channels));
  alt_image_per_sample[0][1].push_back(
      MakeImageRow({{50, 50}, {60, 60}}, width, num_channels));

  std::vector<unsigned char> pileup_image(width * (num_channels + 2), 0);
  FillPileupArrayBySample(image_per_sample, alt_image_per_sample, options,
                          {"A"}, &pileup_image, pileup_image.size());
  EXPECT_THAT(pileup_image,
              testing::ElementsAre(10, 20, 40, 60, 10, 20, 40, 60));
}

// Test fixture for testing pileup image sorting logic.
class PileupImageSortingTest : public ::testing::Test {
 protected:
  PileupImageOptions options_;
  SampleOptions sample_options_;

  void SetUp() override {
    // Use minimal options for a focused test on sorting logic.
    options_ = MakeDefaultPileupImageOptions(/*width=*/9, /*height=*/8,
                                             /*ref_band_height=*/1);
    options_.set_sort_by_haplotypes(true);
    options_.set_sort_by_alt_allele_support(true);
    options_.set_random_seed(12345);
    auto* channels = options_.mutable_channels();
    channels->Add("read_base");  // A simple channel to differentiate reads.
    options_.set_num_channels(channels->size());

    sample_options_.set_pileup_height(options_.height());
  }
};

// Test to verify that reads are sorted correctly based on haplotype,
// allele support, position, and read name.
TEST_F(PileupImageSortingTest, SortsByHaplotypeThenAlleleSupport) {
  PileupImageEncoderNative encoder(options_);

  // Setup a variant call with two alternate alleles ("G", "T").
  DeepVariantCall call = MakeDeepVariantCall(MakeVariant("A", {"G", "T"}, 4));
  (*call.mutable_allele_support())["G"].add_read_names("read_z_supports_g/0");
  (*call.mutable_allele_support())["T"].add_read_names("read_a_supports_t/0");
  (*call.mutable_allele_support())["G"].add_read_names("read_g2/0");

  // Create a set of reads with varying properties. Ensure that the alphabetical
  // sort order of read names is DIFFERENT from the allele support sort order.
  // This makes the test robust.
  //
  // Allele Support Order: G (alt 0) < T (alt 1)
  // Read Name Order: "read_a_supports_t" < "read_z_supports_g"
  Read read_z_supports_g =
      MakeRead("chr1", 0, "CCCCGCCCC", {"9M"}, "read_z_supports_g", 1);
  Read read_a_supports_t =
      MakeRead("chr1", 0, "CCCCTCCCC", {"9M"}, "read_a_supports_t", 1);
  Read read_ref1 = MakeRead("chr1", 1, "CCCCACCCC", {"9M"}, "read_ref1", 1);
  Read read_g2 = MakeRead("chr1", 0, "GGGGGCCCC", {"9M"}, "read_g2", 2);
  Read read_ref2 = MakeRead("chr1", 0, "AAAAACCCC", {"9M"}, "read_ref2", 2);
  Read read_ref3 = MakeRead("chr1", 0, "TTTTTCCCC", {"9M"}, "read_ref3", 2);

  // The expected order of reads in the pileup image after sorting.
  // The sorting keys (hap_idx, allele_group, pos) for each read are:
  // read_z_supports_g: (1, 0, 0) -- HP=1, supports "G" (alt 0)
  // read_a_supports_t: (1, 1, 0) -- HP=1, supports "T" (alt 1)
  // read_ref1:         (1, 2, 1) -- HP=1, supports ref (group 2), pos 1
  // read_g2:           (2, 0, 0) -- HP=2, supports "G" (alt 0)
  // read_ref2:         (2, 2, 0) -- HP=2, supports ref,
  //                                       tie-break with read_ref3 by name
  // read_ref3:         (2, 2, 0) -- HP=2, supports ref
  std::vector<const Read*> expected_read_order = {
      &read_z_supports_g, &read_a_supports_t, &read_ref1,
      &read_g2,           &read_ref2,         &read_ref3};

  // Provide the reads in a different, unsorted order to ensure sorting is
  // tested.
  std::vector<const Read*> reads_to_sort = {
      &read_ref3, &read_ref2,         &read_g2,
      &read_ref1, &read_a_supports_t, &read_z_supports_g};

  std::string ref_bases = "CCCCACCCC";  // width 9, variant at pos 4
  int image_start_pos = 0;

  std::vector<std::unique_ptr<ImageRow>> image_rows =
      encoder.BuildPileupForOneSample(call, ref_bases, reads_to_sort,
                                      image_start_pos, {"G", "T"},
                                      sample_options_, 0.0, nullptr, {});

  // Generate the expected image rows based on the correct sort order.
  std::vector<std::unique_ptr<ImageRow>> expected_image_rows;
  expected_image_rows.push_back(encoder.EncodeReference(ref_bases));
  for (const Read* read : expected_read_order) {
    expected_image_rows.push_back(encoder.EncodeRead(
      call, ref_bases, *read, image_start_pos, {"G", "T"}, {}));
  }

  // Remaining empty rows up to pileup_height are nullptr.
  expected_image_rows.resize(sample_options_.pileup_height());

  // Verify that the generated image rows match the expected rows in order.
  ASSERT_EQ(image_rows.size(), expected_image_rows.size());
  for (size_t i = 0; i < image_rows.size(); ++i) {
    if (expected_image_rows[i] == nullptr) {
      EXPECT_EQ(image_rows[i], nullptr)
          << "Expected nullptr at image row " << i;
    } else {
      ASSERT_NE(image_rows[i], nullptr);
      EXPECT_EQ(*image_rows[i], *expected_image_rows[i])
          << "Mismatch at image row " << i;
    }
  }
}

TEST(PileupImageEmptyAndCoverageRowsTest,
     AllocatesMeanCoverageRowsAndNonNullFirstRow) {
  PileupImageOptions options = MakeDefaultPileupImageOptions(
      /*width=*/5, /*height=*/6, /*ref_band_height=*/0);
  options.mutable_channels()->Add("read_base");
  options.mutable_channels()->Add("mean_coverage");
  options.set_num_channels(options.channels_size());

  SampleOptions sample_options;
  sample_options.set_pileup_height(6);

  PileupImageEncoderNative encoder(options);
  DeepVariantCall call = MakeDeepVariantCall(MakeVariant("A", {"G"}, 2));

  // With mean_coverage=0 and reference_band_height=0, rows[0] is still
  // allocated while rows[1..5] remain nullptr.
  std::vector<std::unique_ptr<ImageRow>> zero_cov_rows =
      encoder.BuildPileupForOneSample(call, "ACGTA", {}, 0, {"G"},
                                      sample_options, 0.0, nullptr, {});
  ASSERT_EQ(zero_cov_rows.size(), 6);
  EXPECT_NE(zero_cov_rows[0], nullptr);
  for (size_t i = 1; i < zero_cov_rows.size(); ++i) {
    EXPECT_EQ(zero_cov_rows[i], nullptr);
  }

  // With mean_coverage=3, rows[0..2] are allocated for the mean_coverage
  // channel while rows[3..5] remain nullptr.
  std::vector<std::unique_ptr<ImageRow>> cov_rows =
      encoder.BuildPileupForOneSample(call, "ACGTA", {}, 0, {"G"},
                                      sample_options, 3.0, nullptr, {});
  ASSERT_EQ(cov_rows.size(), 6);
  for (size_t i = 0; i < 3; ++i) {
    ASSERT_NE(cov_rows[i], nullptr);
    EXPECT_THAT(cov_rows[i]->channel_data[1], testing::Each(200));
  }
  for (size_t i = 3; i < cov_rows.size(); ++i) {
    EXPECT_EQ(cov_rows[i], nullptr);
  }

  // Empty image vector returns buffer_pos unchanged.
  std::vector<std::unique_ptr<ImageRow>> empty_image;
  std::vector<std::vector<std::unique_ptr<ImageRow>>> empty_alt;
  std::vector<unsigned char> buf(10, 0);
  EXPECT_EQ(FillPileupArray(empty_image, empty_alt, AltAlignedPileup::kNone,
                            /*alt_channel_index=*/-1, &buf, buf.size(),
                            /*buffer_pos=*/4),
            4);
}

// Helper function to create a DeepVariantCall object with specific allele
// support This is useful for controlling the input to
// GetReadIndicesAllelePartition.
DeepVariantCall MakeDvCallWithAlleleSupport(
    absl::Span<const std::pair<std::string, std::vector<std::string>>>
        allele_supports_info) {
  DeepVariantCall dv_call;
  for (const auto& allele_info : allele_supports_info) {
    const std::string& allele = allele_info.first;
    const std::vector<std::string>& read_names_for_allele = allele_info.second;
    for (const std::string& read_name : read_names_for_allele) {
      (*dv_call.mutable_allele_support())[allele].add_read_names(read_name);
    }
  }
  return dv_call;
}

// Helper function to create a vector of Read pointers with specified names
// This is needed as input to GetReadIndicesAllelePartition.
std::vector<const Read*> CreateReadPtrs(
    absl::Span<const std::string> read_fragment_names_with_numbers,
    std::vector<Read>* read_storage) {  // read_storage owns the Read objects
  read_storage->clear();
  read_storage->reserve(read_fragment_names_with_numbers.size());
  std::vector<const Read*> read_ptrs;
  for (const std::string& full_name : read_fragment_names_with_numbers) {
    // GetReadIndicesAllelePartition only need fragment_name and read_number
    // for the key generation.
    size_t slash_pos = full_name.find('/');
    std::string fragment_name = full_name.substr(0, slash_pos);
    int read_number = 0;
    if (slash_pos != std::string::npos) {
      read_number = std::stoi(full_name.substr(slash_pos + 1));
    }

    read_storage->emplace_back();  // Add a new Read to storage
    Read& current_read = read_storage->back();
    current_read.fragment_name = fragment_name;
    current_read.read_number = read_number;
    // Add other minimal fields if MakeRead or the function relies on them.
    // Position is not necessary for the test; set to 0.
    current_read.alignment.position.position = 0;
    read_ptrs.push_back(&current_read);
  }
  return read_ptrs;
}

TEST(GetReadIndicesAllelePartitionTest,
     ReadSupportingTwoAllelesIsDeterministic) {
  // "shared/0" is in both alleles (e.g. the same read name in two samples).
  // Proto map iteration order depends on the map's address, so copies of
  // dv_call can iterate allele_support in different orders.
  const DeepVariantCall dv_call = MakeDvCallWithAlleleSupport({
      {"G", {"shared/0", "readG/0"}},
      {"C", {"shared/0", "readC/0"}},
  });
  std::vector<Read> read_objects_storage;
  std::vector<const Read*> reads = CreateReadPtrs(
      {"shared/0", "readG/0", "readC/0", "readRef/0"}, &read_objects_storage);

  // Alleles are visited in sorted key order, so "C" claims "shared/0".
  const absl::btree_set<absl::btree_set<int>> expected = {{0, 2}, {1}, {3}};
  std::vector<std::unique_ptr<DeepVariantCall>> copies;
  for (int i = 0; i < 100; ++i) {
    copies.push_back(std::make_unique<DeepVariantCall>(dv_call));
    EXPECT_EQ(GetReadIndicesAllelePartition(*copies.back(), reads), expected)
        << "copy " << i;
  }
}

}  // namespace deepvariant
}  // namespace genomics
}  // namespace learning
