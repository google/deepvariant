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

#include "deepvariant/alt_aligned_pileup_lib.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "deepvariant/protos/deepvariant.pb.h"
#include "deepvariant/testing_utils.h"
#include <gmock/gmock.h>
#include <gmock/gmock-matchers.h>
#include <gmock/gmock-more-matchers.h>

#include "tensorflow/core/platform/test.h"
#include "absl/types/span.h"
#include "third_party/nucleus/io/range_struct.h"
#include "third_party/nucleus/io/read_struct.h"
#include "third_party/nucleus/io/reference.h"
#include "third_party/nucleus/protos/cigar.pb.h"
#include "third_party/nucleus/protos/reference.pb.h"
#include "third_party/nucleus/protos/variants.pb.h"
#include "third_party/nucleus/testing/protocol-buffer-matchers.h"
#include "third_party/nucleus/testing/test_utils.h"
#include "third_party/nucleus/util/utils.h"
#include "google/protobuf/repeated_ptr_field.h"

namespace learning {
namespace genomics {
namespace deepvariant {
namespace {

using ::nucleus::CigarOp;
using ::nucleus::RangeStruct;
using ::nucleus::ReadStruct;
using ::nucleus::genomics::v1::ContigInfo;
using ::nucleus::genomics::v1::ReferenceSequence;
using ::nucleus::genomics::v1::Variant;

std::vector<nucleus::CigarOp> CreateCigar(
    const std::vector<std::string>& cigar_elements) {
  auto cigar_vector = nucleus::MakeCigar(cigar_elements);
  std::vector<nucleus::CigarOp> cigar;
  for (const auto& element : cigar_vector) {
    nucleus::CigarOp new_el;
    new_el.operation = static_cast<nucleus::CigarOpType>(element.operation());
    new_el.operation_length = element.operation_length();
    cigar.push_back(new_el);
  }
  return cigar;
}

ReadStruct MakeRead(int64_t ref_start, const std::string& bases,
                    const std::vector<std::string>& cigar,
                    absl::Span<const int> aligned_quality,
                    const std::string& read_name = "test_read") {
  ReadStruct read;
  read.fragment_name = read_name;
  read.has_alignment = true;
  read.alignment.position.reference_name = "chr1";
  read.alignment.position.position = ref_start;
  read.alignment.cigar = CreateCigar(cigar);
  read.aligned_sequence = bases;
  read.aligned_quality.resize(aligned_quality.size());
  for (int i = 0; i < aligned_quality.size(); ++i) {
    read.aligned_quality[i] = aligned_quality[i];
  }
  return read;
}

ReadStruct MakeRead(int64_t ref_start, const std::string& bases,
                    const std::vector<std::string>& cigar,
                    const std::string& read_name = "test_read") {
  ReadStruct read;
  read.fragment_name = read_name;
  read.has_alignment = true;
  read.alignment.position.reference_name = "chr1";
  read.alignment.position.position = ref_start;
  read.alignment.cigar = CreateCigar(cigar);
  read.aligned_sequence = bases;
  read.aligned_quality.assign(bases.size(), 60);
  return read;
}

// TrimCigar testing.
struct TrimCigarTestData {
  int64_t ref_start = 0;
  int64_t ref_length = 0;
  // Cannot use absl::string_view here due to dependencies to a legacy code.
  std::vector<std::string> input_cigar;
  std::vector<std::string> expected_cigar;
  int64_t trimmed_read_start = 0;
  int64_t trimmed_read_length = 0;
};

class TrimCigarTest : public testing::TestWithParam<TrimCigarTestData> {};

TEST_P(TrimCigarTest, TrimCigarTestCases) {
  const TrimCigarTestData& param = GetParam();
  // Create input cigar.
  std::vector<nucleus::CigarOp> cigar = CreateCigar(param.input_cigar);
  // Create expected cigar.
  std::vector<nucleus::CigarOp> expected_cigar =
      CreateCigar(param.expected_cigar);
  // read_start and read_length.
  int64_t read_start = param.trimmed_read_start;
  int64_t read_length = param.trimmed_read_length;
  // Output cigar.
  std::vector<nucleus::CigarOp> new_cigar;
  TrimCigar(cigar, param.ref_start, param.ref_length, &new_cigar, read_start,
            read_length);
  EXPECT_EQ(read_start, param.trimmed_read_start);
  EXPECT_EQ(read_length, param.trimmed_read_length);
  EXPECT_EQ(new_cigar.size(), expected_cigar.size());
  for (size_t i = 0; i < std::min(new_cigar.size(), expected_cigar.size());
       ++i) {
    EXPECT_EQ(new_cigar[i].operation, expected_cigar[i].operation);
    EXPECT_EQ(new_cigar[i].operation_length,
              expected_cigar[i].operation_length);
  }
}

INSTANTIATE_TEST_SUITE_P(
    TrimCigarTests, TrimCigarTest,
    testing::ValuesIn(std::vector<TrimCigarTestData>(
        {// Trim cigar with INS.
         {10, 20, {"20M", "5I", "10M"}, {"10M", "5I", "10M"}, 10, 25},
         // Trim cigar with DEL.
         {10, 20, {"20M", "5D", "10M"}, {"10M", "5D", "5M"}, 10, 15},
         // Trim cigar with INS where res_start falls into INS.
         {22, 10, {"20M", "5I", "20M"}, {"10M"}, 27, 10},
         // Trim cigar with DEL where res_start falls into DEL.
         {22, 10, {"20M", "5D", "20M"}, {"3D", "7M"}, 20, 7},
         // Trim cigar where ref_start starts beyond the end of the read.
         {50, 20, {"20M", "5I", "10M"}, {}, 35, 0},
         // Trim cigar where ref_length goes beyond the reads end.
         {10, 40, {"20M", "5I", "10M"}, {"10M", "5I", "10M"}, 10, 25}})));

// TrimRead testing.
struct TrimReadTestData {
  int64_t read_ref_start = 0;
  int64_t trim_ref_start = 0;
  int64_t trim_ref_length = 0;
  // Cannot use absl::string_view here due to dependencies to a legacy code.
  std::string bases;
  std::vector<std::string> cigar;
  std::vector<int> aligned_quality;
  int64_t expected_read_ref_start = 0;
  std::string expected_bases;
  std::vector<std::string> expected_cigar;
  std::vector<int> expected_aligned_quality;
};

class TrimReadTest : public testing::TestWithParam<TrimReadTestData> {};

TEST_P(TrimReadTest, TrimReadTestCases) {
  const TrimReadTestData& param = GetParam();
  ReadStruct read = MakeRead(param.read_ref_start, param.bases, param.cigar,
                             param.aligned_quality);
  ReadStruct expected_read =
      MakeRead(param.expected_read_ref_start, param.expected_bases,
               param.expected_cigar, param.expected_aligned_quality);
  RangeStruct region{"chr1", param.trim_ref_start,
                     param.trim_ref_start + param.trim_ref_length};
  ReadStruct trimmed_read = TrimRead(read, region);
  EXPECT_EQ(trimmed_read.alignment.position.position,
            expected_read.alignment.position.position);
  EXPECT_EQ(trimmed_read.aligned_sequence, expected_read.aligned_sequence);
  EXPECT_EQ(trimmed_read.aligned_quality, expected_read.aligned_quality);
  EXPECT_EQ(trimmed_read.alignment.cigar.size(),
            expected_read.alignment.cigar.size());
  for (size_t i = 0; i < std::min(trimmed_read.alignment.cigar.size(),
                                  expected_read.alignment.cigar.size());
       ++i) {
    EXPECT_EQ(trimmed_read.alignment.cigar[i].operation,
              expected_read.alignment.cigar[i].operation);
    EXPECT_EQ(trimmed_read.alignment.cigar[i].operation_length,
              expected_read.alignment.cigar[i].operation_length);
  }
}

INSTANTIATE_TEST_SUITE_P(TrimReadTests, TrimReadTest,
                         testing::ValuesIn(std::vector<TrimReadTestData>({
                             {10,
                              15,
                              5,
                              "ACGTACGTAAAAAAGTGTGATC",
                              {"22M"},
                              {1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11,
                               12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22},
                              15,
                              "CGTAA",
                              {"5M"},
                              {6, 7, 8, 9, 10}},
                             {10,
                              15,
                              5,
                              "ACGTACGTAAAAAAGTGTGATC",
                              {"2M", "3I", "17M"},
                              {1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11,
                               12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22},
                              15,
                              "AAAAA",
                              {"5M"},
                              {9, 10, 11, 12, 13}},
                             {10,
                              15,
                              5,
                              "ACGTACGTAAAAAAGTGTGATC",
                              {"2M", "3D", "20M"},
                              {1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11,
                               12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22},
                              15,
                              "GTACG",
                              {"5M"},
                              {3, 4, 5, 6, 7}},
                             {10,
                              8,
                              5,
                              "ACGTACGTAAAAAAGTGTGATC",
                              {"22M"},
                              {1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11,
                               12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22},
                              10,
                              "ACG",
                              {"3M"},
                              {1, 2, 3}},
                             {10,
                              10,
                              22,
                              "ACGTACGTAAAAAAGTGTGATC",
                              {"22M"},
                              {1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11,
                               12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22},
                              10,
                              "ACGTACGTAAAAAAGTGTGATC",
                              {"22M"},
                              {1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11,
                               12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22}},
                             // Spliced read: keep exon 2 covering the window
                             // center (target_ref_pos = 21, exon 2 = [25, 32)).
                             {10,
                              10,
                              22,
                              "ACGTAGGGGGGG",
                              {"5M", "10N", "7M"},
                              {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12},
                              25,
                              "GGGGGGG",
                              {"7M"},
                              {6, 7, 8, 9, 10, 11, 12}},
                             // Spliced read: keep exon 1 covering the window
                             // center (target_ref_pos = 14, exon 1 = [10, 15)).
                             {10,
                              10,
                              9,
                              "ACGTAGGGGGGG",
                              {"5M", "10N", "7M"},
                              {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12},
                              10,
                              "ACGTA",
                              {"5M"},
                              {1, 2, 3, 4, 5}},
                         })));

TEST(TrimReadSplicedTest, ClipsAtSkipAndSlicesTagsAndBaseMods) {
  const std::vector<int> qualities = {10, 11, 12, 13, 14, 20, 21, 22, 23, 24,
                                      25, 26, 27, 28, 29, 30, 31, 32, 33, 34};
  ReadStruct read =
      MakeRead(100, "AAAAACCCCCGGGGGGGGGG", {"5M", "80N", "15M"}, qualities);
  read.base_modifications["5mC"] = "00000111112222233333";
  nucleus::InfoValue tp_val;
  tp_val.type = nucleus::InfoValue::kString;
  tp_val.string_value = "xxxxxyyyyyzzzzzwwwww";
  read.info["tp"] = {tp_val};

  // Window [90, 210) has center 150; exon 2 is at [185, 200) (dist 35 vs 46 for
  // exon 1 at [100, 105)), so exon 2 is selected.
  ReadStruct trimmed = TrimRead(read, RangeStruct{"chr1", 90, 210});
  EXPECT_EQ(trimmed.alignment.position.position, 185);
  EXPECT_EQ(trimmed.aligned_sequence, "CCCCCGGGGGGGGGG");
  ASSERT_EQ(trimmed.alignment.cigar.size(), 1);
  EXPECT_EQ(trimmed.alignment.cigar[0].operation,
            nucleus::CigarOpType::ALIGNMENT_MATCH);
  EXPECT_EQ(trimmed.alignment.cigar[0].operation_length, 15);
  EXPECT_EQ(trimmed.base_modifications["5mC"], "111112222233333");
  EXPECT_EQ(trimmed.info["tp"][0].string_value, "yyyyyzzzzzwwwww");

  // Window [120, 160) lies entirely inside the 80N intron -> empty read.
  ReadStruct intronic = TrimRead(read, RangeStruct{"chr1", 120, 160});
  EXPECT_TRUE(intronic.alignment.cigar.empty());
  EXPECT_TRUE(intronic.aligned_sequence.empty());
}

// RealignReadsToHalotype testing.
struct RealignReadsTestData {
  std::string haplotype;
  std::vector<nucleus::ReadStruct> reads;
  std::string contig;
  int64_t ref_start;
  int64_t ref_end;
  std::vector<nucleus::ReadStruct> expected_reads;
};

class RealignReadsToHaplotypeTest
    : public testing::TestWithParam<RealignReadsTestData> {};

TEST_P(RealignReadsToHaplotypeTest, RealignReadsToHaplotypeTestCases) {
  const RealignReadsTestData& param = GetParam();
  MakeExamplesOptions options;
  // Create InMemory reference.
  int kNum = 1;
  std::vector<ContigInfo> contigs(kNum);
  std::vector<ReferenceSequence> seqs(kNum);
  CreateTestSeq("chr1", 0, 0, 43, "TTTTTTTTTTACGTACGTAAAAAAGTGTGATCCCCCCCCCCCC",
                &contigs, &seqs);

  std::vector<nucleus::ReadStruct> realigned_reads = RealignReadsToHaplotype(
      param.haplotype, param.reads, param.contig, param.ref_start,
      param.ref_end,
      *(nucleus::InMemoryFastaReader::Create(contigs, seqs).ValueOrDie()),
      options);
  EXPECT_EQ(realigned_reads.size(), param.expected_reads.size());
  for (size_t i = 0;
       i < std::min(realigned_reads.size(), param.expected_reads.size()); ++i) {
    EXPECT_EQ(realigned_reads[i].alignment.position.position,
              param.expected_reads[i].alignment.position.position);
    EXPECT_EQ(realigned_reads[i].aligned_sequence,
              param.expected_reads[i].aligned_sequence);
    EXPECT_EQ(realigned_reads[i].aligned_quality,
              param.expected_reads[i].aligned_quality);
    EXPECT_EQ(realigned_reads[i].alignment.cigar.size(),
              param.expected_reads[i].alignment.cigar.size());
    for (size_t j = 0;
         j < std::min(realigned_reads[i].alignment.cigar.size(),
                      param.expected_reads[i].alignment.cigar.size());
         ++j) {
      EXPECT_EQ(realigned_reads[i].alignment.cigar[j].operation,
                param.expected_reads[i].alignment.cigar[j].operation);
      EXPECT_EQ(realigned_reads[i].alignment.cigar[j].operation_length,
                param.expected_reads[i].alignment.cigar[j].operation_length);
    }
  }
}

INSTANTIATE_TEST_SUITE_P(
    RealignReadsToHaplotypeTests, RealignReadsToHaplotypeTest,
    testing::ValuesIn(std::vector<RealignReadsTestData>(
        {{
             // Haplotype has INS, read_1 matches haplotype
             /*haplotype=*/"ACGTACGTGGGAAAAAAGTGTGATC",
             {
                 MakeRead(20, "ACGTACGTGGGAAAAAAGTGTGATC", {"8M", "3I", "14M"},
                          "read_1"),
                 MakeRead(20, "ACGTACGTAAAAAAGTGTGATC", {"22M"}, "read_2"),
             },
             "chr1",
             20,
             42,
             {
                 MakeRead(20, "ACGTACGTGGGAAAAAAGTGTGATC", {"25M"}, "read_1"),
                 MakeRead(20, "ACGTACGTAAAAAAGTGTGATC", {"8M", "3D", "14M"},
                          "read_2"),
             },
         },
         {
             // Read starts inside haplotype
             /*haplotype=*/"ACGTACGTGGGAAAAAAGTGTGATC",
             {
                 MakeRead(26, "GTGGGAAAAAAGTGTGA", {"2M", "3I", "12M"},
                          "read_1"),
                 MakeRead(20, "ACGTACGTAAAAAAGTGTGATC", {"22M"}, "read_2"),
             },
             "chr1",
             20,
             42,
             {
                 MakeRead(26, "GTGGGAAAAAAGTGTGA", {"17M"}, "read_1"),
                 MakeRead(20, "ACGTACGTAAAAAAGTGTGATC", {"8M", "3D", "14M"},
                          "read_2"),
             },
         },
         {
             // Read ends inside haplotype
             /*haplotype=*/"ACGTACGTGGGAAAAAAGTGTGATC",
             {
                 MakeRead(1, "TTTTTTTTTACGTACGTAAAAAA", {"23M"}, "read_1"),
                 MakeRead(20, "ACGTACGTAAAAAAGTGTGATC", {"22M"}, "read_2"),
             },
             "chr1",
             20,
             42,
             {
                 // Local alignment cannot resolve GGG deletion, instead it is 3
                 // bases soft clip at the end.
                 MakeRead(20, "TTTTTTTTTACGTACGTAAAAAA",
                          {"9S", "8M", "3D", "6M"},
                          "read_1"),
                 MakeRead(20, "ACGTACGTAAAAAAGTGTGATC", {"8M", "3D", "14M"},
                          "read_2"),
             },
         },
         {
             // Haplotype goes to the end of the contig.
             /*haplotype=*/"ACGTACGTGGGAAAAAAGTGTGATCCCCCCCCCCCC",
             {
                 MakeRead(10, "ACGTACGTGGGAAAAAAGTGTGATC", {"8M", "3I", "14M"},
                          "read_1"),
                 MakeRead(10, "ACGTACGTAAAAAAGTGTGATC", {"22M"}, "read_2"),
             },
             "chr1",
             10,
             43,
             {
                 MakeRead(10, "ACGTACGTGGGAAAAAAGTGTGATC", {"25M"}, "read_1"),
                 MakeRead(10, "ACGTACGTAAAAAAGTGTGATC", {"8M", "3D", "14M"},
                          "read_2"),
             },
         },
         })));

// CalculateAlignmentRegion testing.
struct CalculateAlignmentRegionTestData {
  Variant variant;
  int half_width;
  RangeStruct expected_region;
};

class CalculateAlignmentRegionTest
    : public testing::TestWithParam<CalculateAlignmentRegionTestData> {};

TEST_P(CalculateAlignmentRegionTest, CalculateAlignmentRegionTestCases) {
  const CalculateAlignmentRegionTestData& param = GetParam();
  // Create InMemory reference.
  int kNum = 1;
  std::vector<ContigInfo> contigs(kNum);
  std::vector<ReferenceSequence> seqs(kNum);
  CreateTestSeq("chr1", 0, 0, 43, "TTTTTTTTTTACGTACGTAAAAAAGTGTGATCCCCCCCCCCCC",
                &contigs, &seqs);
  std::unique_ptr<nucleus::InMemoryFastaReader> reference = std::move(
      nucleus::InMemoryFastaReader::Create(contigs, seqs).ValueOrDie());

  EXPECT_EQ(
      CalculateAlignmentRegion(param.variant, param.half_width, *reference),
      param.expected_region);
}

INSTANTIATE_TEST_SUITE_P(
    CalculateAlignmentRegionTests, CalculateAlignmentRegionTest,
    testing::ValuesIn(std::vector<CalculateAlignmentRegionTestData>(
        {{MakeVariant("A", {"C"}, 11), 10, RangeStruct{"chr1", 1, 22}},
         {MakeVariant("A", {"C"}, 5), 10, RangeStruct{"chr1", 0, 16}},
         {MakeVariant("A", {"C"}, 40), 10, RangeStruct{"chr1", 30, 43}},
         {MakeVariant("A", {"C"}, 20), 100, RangeStruct{"chr1", 0, 43}},
         {MakeVariant("A", {"C"}, 40), 20, RangeStruct{"chr1", 20, 43}}})));

// TrimReads testing.
struct TrimReadsTestData {
  std::vector<nucleus::ReadStruct> input_reads;
  std::vector<nucleus::ReadStruct> expected_reads;
  std::vector<int64_t> expected_alignment_positions;
  int min_overlap;
  nucleus::RangeStruct region;
};

class TrimReadsTest : public testing::TestWithParam<TrimReadsTestData> {};

TEST_P(TrimReadsTest, TrimReadsTestCases) {
  const TrimReadsTestData& param = GetParam();

  std::vector<const nucleus::ReadStruct*> input_reads;
  for (const auto& read : param.input_reads) {
    input_reads.push_back(&read);
  }
  std::vector<int64_t> alignment_positions;
  auto actual_reads = TrimReads(input_reads, param.region, alignment_positions,
                                param.min_overlap);
  EXPECT_EQ(actual_reads.size(), param.expected_reads.size());
  for (size_t i = 0;
       i < std::min(actual_reads.size(), param.expected_reads.size()); ++i) {
    EXPECT_EQ(actual_reads[i].alignment.position.position,
              param.expected_reads[i].alignment.position.position);
    EXPECT_EQ(actual_reads[i].aligned_sequence,
              param.expected_reads[i].aligned_sequence);
    EXPECT_EQ(actual_reads[i].aligned_quality,
              param.expected_reads[i].aligned_quality);
    EXPECT_EQ(actual_reads[i].alignment.cigar.size(),
              param.expected_reads[i].alignment.cigar.size());
    for (size_t j = 0;
         j < std::min(actual_reads[i].alignment.cigar.size(),
                      param.expected_reads[i].alignment.cigar.size());
         ++j) {
      EXPECT_EQ(actual_reads[i].alignment.cigar[j].operation,
                param.expected_reads[i].alignment.cigar[j].operation);
      EXPECT_EQ(actual_reads[i].alignment.cigar[j].operation_length,
                param.expected_reads[i].alignment.cigar[j].operation_length);
    }
  }
  EXPECT_THAT(alignment_positions,
              testing::ElementsAreArray(param.expected_alignment_positions));
};

INSTANTIATE_TEST_SUITE_P(
    TrimReadsTestSuite, TrimReadsTest,
    testing::ValuesIn(std::vector<TrimReadsTestData>(
        {// Reads fit into the region.
         {/*input_reads=*/{MakeRead(1, "TTTTTTTTTACGTACGTAAA", {"20M"}),
                           MakeRead(1, "CCCCCAAAAAAGTGTGATCC", {"20M"})},
          /*output_reads=*/
          {MakeRead(1, "TTTTTTTTTACGTACGTAAA", {"20M"}),
           MakeRead(1, "CCCCCAAAAAAGTGTGATCC", {"20M"})},
          {1, 1},
          15,
          RangeStruct{"chr1", 1, 22}}

         // One read fits one read is trimmed.
         ,
         {/*input_reads=*/{MakeRead(1, "TTTTTTTTTACGTACGTAAA", {"20M"}),
                           MakeRead(1, "CCCCCAAAAAAGTGTGATCCCCCGTA", {"26M"})},
          /*output_reads=*/
          {MakeRead(1, "TTTTTTTTTACGTACGTAAA", {"20M"}),
           MakeRead(1, "CCCCCAAAAAAGTGTGATCCC", {"21M"})},
          {1, 1},
          15,
          RangeStruct{"chr1", 1, 22}}

         // If reads is less than min_overlap it is dropped.
         ,
         {/*input_reads=*/{MakeRead(1, "TTTTTTTTTACGTACGTAAA", {"20M"}),
                           MakeRead(10, "CCCCCAAAAAAGTGTGATCCCCCGTA", {"26M"})},
          /*output_reads=*/
          {
              MakeRead(1, "TTTTTTTTTACGTACGTAAA", {"20M"}),
          },
          {1},
          15,
          RangeStruct{"chr1", 1, 22}}

         // alignment_positions are correct after trimming.
         ,
         {/*input_reads=*/{MakeRead(1, "TTTTTTTTTACGTACGTAAA", {"20M"}),
                           MakeRead(2, "CCCCCAAAAAAGTGTGATCCCCCGTA", {"26M"})},
          /*output_reads=*/
          {MakeRead(5, "TTTTTACGTACGTAAA", {"16M"}),
           MakeRead(5, "CCAAAAAAGTGTGATCC", {"17M"})},
          {1, 2},
          15,
          RangeStruct{"chr1", 5, 22}}

         // Read is dropped if trim region overlaps a large deletion.
         ,
         {/*input_reads=*/{
              MakeRead(1, "TTTTTTTTTACGTACGTAAA", {"20M"}),
              MakeRead(1, "CCCCCAAAAAAGTGTGATCCCCCGTA", {"3M", "20D", "23M"})},
          /*output_reads=*/
          {
              MakeRead(5, "TTTTTACGTACGTAAA", {"16M"}),
          },
          {1},
          15,
          RangeStruct{"chr1", 5, 22}}

         // Spliced read overlapping mostly via SKIP (N) is dropped; spliced
         // read whose exon >= min_overlap covers the window is clipped to that
         // exon.
         ,
         {/*input_reads=*/{
              MakeRead(1, "CCCCCAAAAAAGTGTGATCCCCCGTA", {"3M", "20N", "23M"}),
              MakeRead(1, "AAAAATTTTTACGTACGTAAA", {"5M", "2N", "16M"})},
          /*output_reads=*/
          {
              MakeRead(8, "TTTTTACGTACGTA", {"14M"}),
          },
          {1},
          14,
          RangeStruct{"chr1", 5, 22}}})));

}  // namespace
}  // namespace deepvariant
}  // namespace genomics
}  // namespace learning
