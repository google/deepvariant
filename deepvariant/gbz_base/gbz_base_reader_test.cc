/*
 * Copyright 2026 Google LLC.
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

#include "deepvariant/gbz_base/gbz_base_reader.h"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <utility>

#include "deepvariant/gbz_base/gbz_base_c_api.h"
#include "tensorflow/core/platform/test.h"
#include "absl/status/status.h"
#include "absl/strings/string_view.h"
#include "third_party/nucleus/io/range_struct.h"
#include "third_party/nucleus/protos/range.pb.h"
#include "third_party/nucleus/testing/test_utils.h"
#include "third_party/nucleus/util/utils.h"

#ifndef ASSERT_OK
#define ASSERT_OK(expr) \
  do { \
    ASSERT_TRUE((expr).ok()); \
    if (!(expr).ok()) return; \
  } while (0)
#endif

namespace learning {
namespace genomics {
namespace deepvariant {
namespace {

// Reference interval covered by the micb-kir3dl1 test graph, and the number of
// haplotype paths it holds there.
constexpr absl::string_view kContig = "chr6";
constexpr absl::string_view kSample = "GRCh38";
constexpr int kStart = 31498200;
constexpr int kEnd = 31498400;
constexpr int kExpectedReads = 90;

// The packed query path trims walks to the extracted subgraph, so only require
// that each read comfortably covers the query interval.
constexpr int kContext = 50;
constexpr size_t kMinReadLength = 150;

// Walks start at a node boundary, so the padded interval can reach further left
// than kStart - kContext. For this graph it lands 60 bp before kStart.
constexpr int kExpectedStart = kStart - 60;

class GbzBaseReaderTest : public ::testing::Test {
 protected:
  static void SetUpTestSuite() {
    const std::string gbz_path = nucleus::GetTestData(
        "micb-kir3dl1.gbz", "deepvariant/testdata");
    db_path_ = new std::string(
        nucleus::MakeTempFile("micb-kir3dl1.gbz.db"));
    ASSERT_TRUE(gbz_base_construct(gbz_path.c_str(), db_path_->c_str()))
        << "Failed to construct GBZ-base DB from " << gbz_path;
  }

  static void TearDownTestSuite() {
    delete db_path_;
    db_path_ = nullptr;
  }

  static std::string* db_path_;
};

std::string* GbzBaseReaderTest::db_path_ = nullptr;

TEST_F(GbzBaseReaderTest, EndToEndQuery) {
  auto reader_or = GbzBaseReader::Create(*db_path_, kSample, kContext);
  ASSERT_OK(reader_or);
  auto reader = std::move(reader_or).value();

  auto num_haplotypes_or = reader->NumHaplotypes();
  ASSERT_OK(num_haplotypes_or);
  EXPECT_EQ(num_haplotypes_or.value(), 88);

  auto num_samples_or = reader->NumSamples();
  ASSERT_OK(num_samples_or);
  EXPECT_EQ(num_samples_or.value(), 44);

  nucleus::genomics::v1::Range range =
      nucleus::MakeRange(kContig, kStart, kEnd);

  auto reads_or = reader->Query(range);
  ASSERT_OK(reads_or);
  const auto& reads = reads_or.value();
  ASSERT_EQ(reads.size(), kExpectedReads);
  for (const auto& read : reads) {
    EXPECT_EQ(read.alignment().position().reference_name(), kContig);
    EXPECT_EQ(read.alignment().position().position(), kExpectedStart);
    EXPECT_EQ(read.alignment().mapping_quality(), 90);
    EXPECT_EQ(read.number_reads(), 2);
    EXPECT_TRUE(read.proper_placement());
    EXPECT_GT(read.alignment().cigar_size(), 0);
    EXPECT_GT(read.aligned_sequence().size(), kMinReadLength);
  }

  // QueryReadStruct is the proto-free fast path used by DeepVariant, and must
  // report the same reads.
  auto structs_or = reader->QueryReadStruct(range);
  ASSERT_OK(structs_or);
  const auto& structs = structs_or.value();
  ASSERT_EQ(structs.size(), kExpectedReads);
  for (const auto& read : structs) {
    EXPECT_TRUE(read->has_alignment);
    EXPECT_EQ(read->alignment.position.reference_name, kContig);
    EXPECT_EQ(read->alignment.position.position, kExpectedStart);
    EXPECT_EQ(read->alignment.mapping_quality, 90);
    EXPECT_EQ(read->number_reads, 2);
    EXPECT_TRUE(read->proper_placement);
    EXPECT_GT(read->alignment.cigar.size(), 0);
    EXPECT_GT(read->aligned_sequence.size(), kMinReadLength);
  }

  // Query and QueryReadStruct using nucleus::RangeStruct.
  nucleus::RangeStruct range_struct(std::string(kContig), kStart, kEnd);
  auto struct_range_reads_or = reader->Query(range_struct);
  ASSERT_OK(struct_range_reads_or);
  EXPECT_EQ(struct_range_reads_or.value().size(), kExpectedReads);

  auto struct_range_structs_or = reader->QueryReadStruct(range_struct);
  ASSERT_OK(struct_range_structs_or);
  EXPECT_EQ(struct_range_structs_or.value().size(), kExpectedReads);

  // An unknown contig is not an error, it just has no haplotype paths.
  nucleus::genomics::v1::Range bad_range =
      nucleus::MakeRange("chrUnknown", 100, 200);
  auto empty_reads_or = reader->Query(bad_range);
  ASSERT_OK(empty_reads_or);
  EXPECT_TRUE(empty_reads_or.value().empty());

  auto empty_structs_or = reader->QueryReadStruct(bad_range);
  ASSERT_OK(empty_structs_or);
  EXPECT_TRUE(empty_structs_or.value().empty());
}

// A sample name that is not in the graph is an error, not an empty result.
// Reporting it as empty would silently disable pangenome support everywhere.
TEST_F(GbzBaseReaderTest, UnknownSampleIsAnError) {
  EXPECT_FALSE(
      GbzBaseReader::Create("/nonexistent/gbz_base.db", kSample, kContext)
          .ok());
  GbzBaseReader bad_reader("/nonexistent/gbz_base.db", kSample, kContext);
  EXPECT_FALSE(bad_reader.IsOpen());

  auto reader_or = GbzBaseReader::Create(*db_path_, "NoSuchSample", kContext);
  ASSERT_OK(reader_or);
  auto reader = std::move(reader_or).value();
  auto num_haplotypes_or = reader->NumHaplotypes();
  ASSERT_OK(num_haplotypes_or);
  EXPECT_EQ(num_haplotypes_or.value(), 88);
  auto num_samples_or = reader->NumSamples();
  ASSERT_OK(num_samples_or);
  EXPECT_EQ(num_samples_or.value(), 44);

  auto empty_sample_reader_or = GbzBaseReader::Create(*db_path_, "", kContext);
  ASSERT_OK(empty_sample_reader_or);
  auto empty_sample_reader = std::move(empty_sample_reader_or).value();
  auto empty_num_haplotypes_or = empty_sample_reader->NumHaplotypes();
  ASSERT_OK(empty_num_haplotypes_or);
  EXPECT_EQ(empty_num_haplotypes_or.value(), 88);
  auto empty_num_samples_or = empty_sample_reader->NumSamples();
  ASSERT_OK(empty_num_samples_or);
  EXPECT_EQ(empty_num_samples_or.value(), 44);

  nucleus::genomics::v1::Range range =
      nucleus::MakeRange(kContig, kStart, kEnd);
  EXPECT_FALSE(reader->Query(range).ok());
  EXPECT_FALSE(reader->QueryReadStruct(range).ok());

  nucleus::genomics::v1::Range invalid_range =
      nucleus::MakeRange(kContig, kEnd, kStart);
  EXPECT_FALSE(reader->Query(invalid_range).ok());
}

TEST_F(GbzBaseReaderTest, CloseMakesReaderInactive) {
  auto reader_or = GbzBaseReader::Create(*db_path_, kSample, 1000);
  ASSERT_OK(reader_or);
  auto reader = std::move(reader_or).value();

  nucleus::genomics::v1::Range range =
      nucleus::MakeRange(kContig, kStart + 350, kStart + 450);
  ASSERT_OK(reader->Query(range));
  ASSERT_OK(reader->QueryReadStruct(range));

  EXPECT_TRUE(reader->IsOpen());
  reader->Close();
  EXPECT_FALSE(reader->IsOpen());
  EXPECT_TRUE(absl::IsFailedPrecondition(reader->NumHaplotypes().status()));
  EXPECT_TRUE(absl::IsFailedPrecondition(reader->NumSamples().status()));

  nucleus::genomics::v1::Range nearby_range =
      nucleus::MakeRange(kContig, kStart + 370, kStart + 400);
  EXPECT_FALSE(reader->Query(range).ok());
  EXPECT_FALSE(reader->Query(nearby_range).ok());
  EXPECT_FALSE(reader->QueryReadStruct(range).ok());
  EXPECT_FALSE(reader->QueryReadStruct(nearby_range).ok());
}

TEST_F(GbzBaseReaderTest, RepeatedQueriesIgnoreCallerMutations) {
  auto reader_or = GbzBaseReader::Create(*db_path_, "GRCh38", 1000);
  ASSERT_OK(reader_or);
  auto reader = std::move(reader_or).value();

  nucleus::genomics::v1::Range range =
      nucleus::MakeRange(kContig, kStart + 1500, kStart + 1550);
  auto first_reads_or = reader->QueryReadStruct(range);
  ASSERT_OK(first_reads_or);
  auto first_reads = *std::move(first_reads_or);
  ASSERT_FALSE(first_reads.empty());
  const int64_t original_start = first_reads[0]->alignment.position.position;
  const std::string original_seq = first_reads[0]->aligned_sequence;

  // Simulate in-place mutations performed by DeepVariant's normalize_reads and
  // pangenome haplotype phasing (`info["HP"]`).
  first_reads[0]->alignment.position.position = 999999999;
  first_reads[0]->aligned_sequence = "MUTATED";
  first_reads[0]->info["HP"].emplace_back(1);

  auto second_reads_or = reader->QueryReadStruct(range);
  ASSERT_OK(second_reads_or);
  const auto& second_reads = second_reads_or.value();
  ASSERT_EQ(second_reads.size(), first_reads.size());
  EXPECT_NE(second_reads[0].get(), first_reads[0].get());
  EXPECT_EQ(second_reads[0]->alignment.position.position, original_start);
  EXPECT_EQ(second_reads[0]->aligned_sequence, original_seq);
  EXPECT_TRUE(second_reads[0]->info.empty());
}

}  // namespace
}  // namespace deepvariant
}  // namespace genomics
}  // namespace learning
