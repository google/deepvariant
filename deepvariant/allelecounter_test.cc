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

// UnitTests for allelecounter.{h,cc}.
#include "deepvariant/allelecounter.h"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

#include "deepvariant/protos/deepvariant.pb.h"
#include "deepvariant/testing_utils.h"
#include "deepvariant/utils.h"
#include <gmock/gmock.h>
#include <gmock/gmock-matchers.h>
#include <gmock/gmock-more-matchers.h>

#include "tensorflow/core/platform/test.h"
#include "absl/container/node_hash_map.h"
#include "absl/strings/str_cat.h"
#include "absl/strings/string_view.h"
#include "absl/types/span.h"
#include "third_party/nucleus/core/statusor.h"
#include "third_party/nucleus/io/range_struct.h"
#include "third_party/nucleus/io/read_struct.h"
#include "third_party/nucleus/io/reference.h"
#include "third_party/nucleus/io/sam_reader.h"
#include "third_party/nucleus/protos/position.pb.h"
#include "third_party/nucleus/protos/reference.pb.h"
#include "third_party/nucleus/testing/protocol-buffer-matchers.h"
#include "third_party/nucleus/testing/test_utils.h"
#include "third_party/nucleus/util/utils.h"

using nucleus::CigarOpType;

namespace learning {
namespace genomics {
namespace deepvariant {

MATCHER(EqualsCigar, "") {
  return std::get<0>(arg).operation == std::get<1>(arg).operation &&
         std::get<0>(arg).operation_length == std::get<1>(arg).operation_length;
}

std::vector<nucleus::CigarOp> deepvariant_MakeCigar(
    const std::vector<std::string>& cigar_elements) {
  std::vector<nucleus::CigarOp> ops;
  for (const std::string& p : cigar_elements) {
    char op_char = p.back();
    std::string length_str = p.substr(0, p.size() - 1);
    int length = std::stoi(length_str);
    CigarOpType op_type = CigarOpType::ALIGNMENT_MATCH;
    switch (op_char) {
      case 'M':
        op_type = CigarOpType::ALIGNMENT_MATCH;
        break;
      case 'I':
        op_type = CigarOpType::INSERT;
        break;
      case 'D':
        op_type = CigarOpType::DELETE;
        break;
      case 'S':
        op_type = CigarOpType::CLIP_SOFT;
        break;
      case '=':
        op_type = CigarOpType::SEQUENCE_MATCH;
        break;
      case 'X':
        op_type = CigarOpType::SEQUENCE_MISMATCH;
        break;
    }
    nucleus::CigarOp op;
    op.operation = op_type;
    op.operation_length = length;
    ops.push_back(op);
  }
  return ops;
}

using nucleus::CigarOp;
using nucleus::EqualsProto;
using nucleus::GenomeReference;
using nucleus::MakePosition;
using nucleus::genomics::v1::ContigInfo;
using Read = nucleus::ReadStruct;
using nucleus::genomics::v1::ReferenceSequence;
using ::testing::Contains;
using ::testing::Eq;
using ::testing::IsEmpty;
using ::testing::SizeIs;
using ::testing::UnorderedPointwise;

class AlleleCounterTest : public ::testing::Test {
 protected:
  typedef std::vector<Allele> CountLiteral;

  static const int start_;
  static const int end_;
  static const char seq_[];
  static const char chr_[];
  std::unique_ptr<const GenomeReference> ref_;

  AlleleCounterTest() {
    const string& test_fasta_path = nucleus::GetTestData("test.fasta");
    ref_ = std::move(nucleus::IndexedFastaReader::FromFile(
                         test_fasta_path, absl::StrCat(test_fasta_path, ".fai"))
                         .ValueOrDie());
    read_ = MakeRead("chr1", 1, "TCCGTxx", {"5M"});
    options_.mutable_read_requirements()->set_min_base_quality(21);
  }

  // Creates a new AlleleCount on kChr from kStart to kEnd.
  std::unique_ptr<AlleleCounter> MakeCounter() {
    return MakeCounter(chr_, start_, end_);
  }

  int min_base_quality() {
    return options_.read_requirements().min_base_quality();
  }

  // Creates a new AlleleCount on specified chr from start to end.
  std::unique_ptr<AlleleCounter> MakeCounter(absl::string_view chr,
                                             const int64_t start,
                                             const int64_t end) {
    nucleus::RangeStruct range{std::string(chr), start, end};
    return std::make_unique<AlleleCounter>(ref_.get(), range,
                                           std::vector<int>(), options_);
  }

  // Creates a new AlleleCount with custom Reference and on specified chr from
  // start to end.
  std::unique_ptr<AlleleCounter> MakeCounter(
      const nucleus::GenomeReference* ref, absl::string_view chr,
      const int64_t start, const int64_t end) {
    nucleus::RangeStruct range{std::string(chr), start, end};
    return std::make_unique<AlleleCounter>(ref, range, std::vector<int>(),
                                           options_);
  }

  std::unique_ptr<AlleleCounter> MakeCounterWithCandidates(
    const std::vector<int>& candidate_positions,
    const AlleleCounterOptions& options) {
    return std::make_unique<AlleleCounter>(
        ref_.get(), nucleus::RangeStruct{std::string(chr_), start_, end_},
        candidate_positions, options);
  }

  // Add reads to allele_count and check that the resulting AlleleCounts are
  // those expected. The expected values are vectors of Alleles, which are
  // compared to those observed in the corresponding position in each
  // AlleleCount in allele_counter. The comparison of the alleles at position i
  // and the expected alleles is done in an order-independent way.
  void AddAndCheckReads(absl::Span<const Read> reads,
                        absl::Span<const CountLiteral> expected,
                        AlleleCounter* allele_counter) {
    ASSERT_THAT(expected.size(), Eq(allele_counter->IntervalLength()));

    // Add our reads to allele_counter and get a vector of our read names for
    // further testing.
    std::vector<std::string> read_names;
    for (const auto& read : reads) {
      allele_counter->Add(read, "sample_id");
      read_names.push_back(allele_counter->ReadKey(read));
    }

    // The number of reads we added is NCountedReads().
    EXPECT_THAT(reads.size(), Eq(allele_counter->NCountedReads()));

    // test that all AlleleCount objects are initialized properly.
    for (int i = 0; i < allele_counter->IntervalLength(); ++i) {
      const AlleleCount& allele_count = allele_counter->Counts()[i];
      const std::vector<Allele> alleles_sum = SumAlleleCounts(allele_count);

      // All read alleles should have count of 1 in the allele_count.
      std::vector<std::string> read_allele_read_names;
      for (const auto& read_name_allele : allele_count.read_alleles()) {
        EXPECT_THAT(read_names, Contains(read_name_allele.first));
        const Allele& allele = read_name_allele.second;
        EXPECT_THAT(allele.bases(), Not(IsEmpty()));
        EXPECT_THAT(allele.count(), Eq(1));
      }

      // Check that the sum per allele from SumAlleleCounts is correct.
      EXPECT_THAT(alleles_sum, UnorderedPointwise(EqualsProto(), expected[i]));

      // Check that the sum of alleles-specific counts in alleles_sum is equal
      // to the total number of reads in our read_alleles field.
      const int act_total =
          std::accumulate(expected[i].cbegin(), expected[i].cend(), 0,
                          [](const int total, const Allele& allele) {
                            if (!allele.is_low_quality())
                              return total + allele.count();
                            else
                              return total;
                          });
      EXPECT_THAT(act_total, Eq(TotalAlleleCounts(allele_count)));
    }
  }

  void AddNReads(const int pos, const int n, const string& base,
                 AlleleCounter* counter) {
    for (int i = 0; i < n; ++i) {
      counter->Add(MakeRead("chr1", pos, base, {"1M"}), "sample_id");
    }
  }

  // Same as full AddAndCheckReads() but uses standard AlleleCounter produced by
  // MakeCounter().
  void AddAndCheckReads(absl::Span<const Read> reads,
                        absl::Span<const CountLiteral> expected) {
    AddAndCheckReads(reads, expected, MakeCounter().get());
  }

  // Same as full AddAndCheckReads() but uses standard AlleleCounter produced by
  // MakeCounter() and accepts a single read.
  void AddAndCheckReads(const Read& read,
                        absl::Span<const CountLiteral> expected) {
    AddAndCheckReads(std::vector<Read>{read}, expected);
  }

  // Same as full AddAndCheckReads() but accepts a single read.
  void AddAndCheckReads(const Read& read,
                        absl::Span<const CountLiteral> expected,
                        AlleleCounter* allele_counter) {
    AddAndCheckReads(std::vector<Read>{read}, expected, allele_counter);
  }

  // Creates a test Read with a unique read name.
  Read MakeRead(const string& chr, const int start, const string& bases,
                const std::vector<std::string>& cigar_elements) {
    Read read = learning::genomics::deepvariant::MakeRead(
        chr, start, bases, cigar_elements, "test_read");
    // Each read gets a unique name.
    read.fragment_name = absl::StrCat("read_", ++read_name_counter_);
    return read;
  }

  AlleleCount MakeAlleleCount(
      const nucleus::genomics::v1::Position& position, const string& ref_base,
      int32_t ref_supporting_read_count,
      const absl::node_hash_map<std::string, Allele>& read_alleles) {
    AlleleCount allele_count;
    allele_count.mutable_position()->MergeFrom(position);
    allele_count.set_ref_base(ref_base);
    allele_count.set_ref_supporting_read_count(ref_supporting_read_count);
    for (const auto& read_allele_entry : read_alleles) {
      (*allele_count.mutable_read_alleles())[read_allele_entry.first] =
          read_allele_entry.second;
    }
    return allele_count;
  }

  int read_name_counter_ = 0;
  AlleleCounterOptions options_;
  Read read_;
};

const char AlleleCounterTest::seq_[] = "TCCGT";
const char AlleleCounterTest::chr_[] = "chr1";
const int AlleleCounterTest::start_ = 10;
const int AlleleCounterTest::end_ = 15;

TEST_F(AlleleCounterTest, TestCreate) {
  // All of these tests are designed to work with 5 bp wide interval.
  auto allele_counter = MakeCounter();
  ASSERT_THAT(allele_counter->IntervalLength(), 5);

  // Test simple properties of the counter itself. EXPECT_THAT chr_
  // (const char[]) vs. reference_name (string) doesn't compile.
  EXPECT_EQ(chr_, allele_counter->Interval().reference_name);
  EXPECT_THAT(start_, allele_counter->Interval().start);
  EXPECT_THAT(end_, allele_counter->Interval().end);
  EXPECT_THAT(end_ - start_, allele_counter->IntervalLength());
  EXPECT_THAT(0, allele_counter->NCountedReads());

  // Test that all AlleleCount objects are initialized properly.
  EXPECT_THAT(allele_counter->IntervalLength(),
              allele_counter->Counts().size());
  for (int i = 0; i < allele_counter->IntervalLength(); ++i) {
    const auto& count = allele_counter->Counts()[i];
    // EXPECT_THAT chr_ (const char[]) vs. reference_name (string) doesn't
    // compile.
    EXPECT_EQ(chr_, count.position().reference_name());
    EXPECT_THAT(false, count.position().reverse_strand());
    EXPECT_THAT(allele_counter->Interval().start + i,
                count.position().position());
    EXPECT_THAT(string{seq_}.substr(i, 1), count.ref_base());
    EXPECT_THAT(true, Eq(count.read_alleles().empty()));
  }
}

// Here we test a common case when we have 3 sample, there are 3 reads in each
// of the samples. As a result we should have one alt allele with 2 supporting
// reads and one ref allele with 7 supporting reads.
TEST_F(AlleleCounterTest, TestSumAlleleCountsMultipleSamples) {
  std::vector<Allele> expected_alleles(
      {MakeAllele("T", AlleleType::SUBSTITUTION, 2),
       MakeAllele("A", AlleleType::REFERENCE, 7)});

  std::vector<AlleleCount> allele_counts = {
      MakeAlleleCount(MakePosition("chr1", 1001), "A", 2,
                      absl::node_hash_map<std::string, Allele>(
                          {{"parent1_read_1",
                            MakeAllele("T", AlleleType::SUBSTITUTION, 1)}})),
      MakeAlleleCount(MakePosition("chr1", 1001), "A", 2,
                      absl::node_hash_map<std::string, Allele>(
                          {{"child_read_2",
                            MakeAllele("T", AlleleType::SUBSTITUTION, 1)}})),
      MakeAlleleCount(MakePosition("chr1", 1001), "A", 3,
                      absl::node_hash_map<std::string, Allele>())};

  std::vector<Allele> allele_sum = SumAlleleCounts(allele_counts);
  EXPECT_THAT(allele_sum, UnorderedPointwise(EqualsProto(), expected_alleles));
}

// Here we test the same case as previous (TestSumAlleleCountsMultipleSamples)
// Total count should be 9 since we have 3 reads in each of 3 samples.
TEST_F(AlleleCounterTest, TestTotalAlleleCounts) {
  std::vector<AlleleCount> allele_counts = {
      MakeAlleleCount(MakePosition("chr1", 1001), "A", 2,
                      absl::node_hash_map<std::string, Allele>(
                          {{"parent1_read_1",
                            MakeAllele("T", AlleleType::SUBSTITUTION, 1)}})),
      MakeAlleleCount(MakePosition("chr1", 1001), "A", 2,
                      absl::node_hash_map<std::string, Allele>(
                          {{"child_read_2",
                            MakeAllele("T", AlleleType::SUBSTITUTION, 1)}})),
      MakeAlleleCount(MakePosition("chr1", 1001), "A", 3,
                      absl::node_hash_map<std::string, Allele>())};

  EXPECT_EQ(TotalAlleleCounts(allele_counts), 9);
}

TEST_F(AlleleCounterTest, TestAddSimpleRead) {
  for (const auto& op : {"M", "X", "="}) {
    AddAndCheckReads(MakeRead(chr_, start_, "TCCGT", {absl::StrCat(5, op)}),
                     {
                         {MakeAllele("T", AlleleType::REFERENCE, 1)},
                         {MakeAllele("C", AlleleType::REFERENCE, 1)},
                         {MakeAllele("C", AlleleType::REFERENCE, 1)},
                         {MakeAllele("G", AlleleType::REFERENCE, 1)},
                         {MakeAllele("T", AlleleType::REFERENCE, 1)},
                     });
  }
}

TEST_F(AlleleCounterTest, TestReadSpanningBeyondInterval) {
  AddAndCheckReads(MakeRead(chr_, start_ - 2, "AATCCGTAA", {"9M"}),
                   {
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("G", AlleleType::REFERENCE, 1)},
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                   });
}

// Reads spanning beyond the interval keep the indels anchored on the first
// and the last interval base, and drop the bases and indels outside the
// interval. chr1 reads CCTCCGTGA from position 8; the interval is [10, 15).
TEST_F(AlleleCounterTest, TestIndelsAnchoredOnIntervalEdges) {
  // Insertion anchored on the first interval base (10) and deletion of base 15
  // anchored on the last interval base (14).
  AddAndCheckReads(
      MakeRead(chr_, start_ - 2, "CCTAACCGTAA", {"3M", "2I", "4M", "1D", "2M"}),
      {
          {MakeAllele("TAA", AlleleType::INSERTION, 1)},
          {MakeAllele("C", AlleleType::REFERENCE, 1)},
          {MakeAllele("C", AlleleType::REFERENCE, 1)},
          {MakeAllele("G", AlleleType::REFERENCE, 1)},
          {MakeAllele("TG", AlleleType::DELETION, 1)},
      });

  // Insertion anchored on base 9 and deletion anchored on base 15 are both
  // just outside the interval and are dropped with the flanking bases.
  AddAndCheckReads(
      MakeRead(chr_, start_ - 2, "CCGTCCGTGA", {"2M", "1I", "6M", "1D", "1M"}),
      {
          {MakeAllele("T", AlleleType::REFERENCE, 1)},
          {MakeAllele("C", AlleleType::REFERENCE, 1)},
          {MakeAllele("C", AlleleType::REFERENCE, 1)},
          {MakeAllele("G", AlleleType::REFERENCE, 1)},
          {MakeAllele("T", AlleleType::REFERENCE, 1)},
      });
}

TEST_F(AlleleCounterTest, TestAddRead) {
  auto allele_counter = MakeCounter();
  const string seq = seq_;
  for (int start = 0; start < static_cast<int>(seq.length()); ++start) {
    for (int end = seq.length(); end > start; --end) {
      std::vector<CountLiteral> expected;
      for (int i = 0; i < allele_counter->IntervalLength(); ++i) {
        expected.push_back(CountLiteral());
        if (i >= start && i < end) {
          expected[i].push_back(
              MakeAllele(seq.substr(i, 1), AlleleType::REFERENCE, 1));
        }
      }

      const int n_bp = end - start;
      const string read_seq = seq.substr(start, n_bp);
      const string read_cigar = absl::StrCat(n_bp, "M");

      AddAndCheckReads(MakeRead(chr_, start_ + start, read_seq, {read_cigar}),
                       expected);
    }
  }
}

TEST_F(AlleleCounterTest, IsMethylatedReturnsTrueAboveThreshold) {
  Read read;
  std::vector<uint8_t> mod_values = {0, 255};  // Index 1 is fully methylated
  read.base_modifications[nucleus::k5mC].assign(mod_values.begin(),
                                                mod_values.end());

  // Should return true since methylation prob = 255/255 = 1.0 > 0.5
  EXPECT_TRUE(IsMethylated(read, 1, /*enable_methylation_calling=*/true,
                           /*methylation_calling_threshold=*/0.5));
}

TEST_F(AlleleCounterTest, IsMethylatedReturnsFalseBelowThreshold) {
  Read read;
  std::vector<uint8_t> mod_values = {0, 100};  // prob = 100/255 ≈ 0.392
  read.base_modifications[nucleus::k5mC].assign(mod_values.begin(),
                                                mod_values.end());

  // Should return false since 100/255 < 0.5
  EXPECT_FALSE(IsMethylated(read, 1, /*enable_methylation_calling=*/true,
                            /*methylation_calling_threshold=*/0.5));
}

TEST_F(AlleleCounterTest, IsMethylatedReturnsFalseWhenDisabled) {
  Read read;
  std::vector<uint8_t> mod_values = {0, 255};
  read.base_modifications[nucleus::k5mC].assign(mod_values.begin(),
                                                mod_values.end());

  // Feature disabled
  EXPECT_FALSE(IsMethylated(read, 1, /*enable_methylation_calling=*/false,
                            /*methylation_calling_threshold=*/0.5));
}

TEST_F(AlleleCounterTest, IsMethylatedReturnsFalseIf5mCMissing) {
  Read read;
  // Has base modifications but not 5mC
  std::vector<uint8_t> mod_values = {255};
  read.base_modifications["non_5mC_mod"].assign(mod_values.begin(),
                                                mod_values.end());

  EXPECT_FALSE(IsMethylated(read, 0, /*enable_methylation_calling=*/true,
                            /*methylation_calling_threshold=*/0.5));
}

TEST_F(AlleleCounterTest, IsMethylatedReturnsFalseIfOffsetInvalid) {
  Read read;
  std::vector<uint8_t> mod_values = {255};  // Only index 0 valid
  read.base_modifications[nucleus::k5mC].assign(mod_values.begin(),
                                                mod_values.end());

  EXPECT_FALSE(IsMethylated(read, -1, /*enable_methylation_calling=*/true,
                            /*methylation_calling_threshold=*/0.5));
  EXPECT_FALSE(IsMethylated(read, 1, /*enable_methylation_calling=*/true,
                            /*methylation_calling_threshold=*/0.5));
}

TEST_F(AlleleCounterTest, GetMethylationLevelReturnsCorrectValues) {
  Read read;
  std::vector<uint8_t> mod_values = {static_cast<uint8_t>(42),
                                     static_cast<uint8_t>(128),
                                     static_cast<uint8_t>(255)};
  read.base_modifications[nucleus::k5mC].assign(mod_values.begin(),
                                                mod_values.end());
  EXPECT_EQ(GetMethylationLevel(read, 0), 42);
  EXPECT_EQ(GetMethylationLevel(read, 1), 128);
  EXPECT_EQ(GetMethylationLevel(read, 2), 255);
}

TEST_F(AlleleCounterTest,
       GetMethylationLevelReturnsZeroIfModificationsMissing) {
  Read read;  // No base_modifications at all
  EXPECT_EQ(GetMethylationLevel(read, 0), 0);
}

TEST_F(AlleleCounterTest, GetMethylationLevelReturnsZeroOneIf5mCMissing) {
  Read read;
  std::vector<uint8_t> mod_values = {static_cast<uint8_t>(255)};
  read.base_modifications["other_mod"].assign(mod_values.begin(),
                                              mod_values.end());
  EXPECT_EQ(GetMethylationLevel(read, 0), 0);
}

TEST_F(AlleleCounterTest, GetMethylationLevelReturnsZeroIfIndexOutOfBounds) {
  Read read;
  std::vector<uint8_t> mod_values = {static_cast<uint8_t>(42)};
  read.base_modifications[nucleus::k5mC].assign(mod_values.begin(),
                                                mod_values.end());
  EXPECT_EQ(GetMethylationLevel(read, -1), 0);
  EXPECT_EQ(GetMethylationLevel(read, 1), 0);
}

TEST_F(AlleleCounterTest, TestAddMethylatedRead) {
  // Set up AlleleCounter with methylation calling enabled
  AlleleCounterOptions options;
  options.mutable_read_requirements()->set_min_mapping_quality(10);
  options.set_enable_methylation_calling(true);
  options.set_methylation_calling_threshold(0.5);
  options.set_track_ref_reads(true);

  // By default, DV won't store supporting read alleles for ref sites.
  // However, when track_ref_reads is true and a given position is a candidate,
  // we will store the supporting read alleles for that positions.
  // For this test, we will force these 5 ref sites to be candidates to
  // test the methylation assignment of each of them.
  // This logic will be needed for methylation-aware phasing.
  std::vector<int> candidate_positions = {10, 11, 12, 13, 14};

  auto allele_counter = MakeCounterWithCandidates(candidate_positions, options);

  // Create a read of REF "TCCGT"
  auto read = MakeRead(chr_, start_, seq_, {"5M"});

  // Methylation values for each base
  std::vector<uint8_t> mod_values = {0, 255, 0, 0, 0};
  read.base_modifications[nucleus::k5mC].assign(mod_values.begin(),
                                                mod_values.end());

  // Add the read to AlleleCounter
  allele_counter->Add(read, "sample");

  // Retrieve allele counts
  const auto& allele_counts = allele_counter->Counts();

  ASSERT_EQ(allele_counts.size(), 5) << "Expected 5 allele counts (TCCGT).";

  // Verify methylation assignment
  auto check_methylation = [&](int index, bool expected_methylation) {
    ASSERT_FALSE(allele_counts[index].read_alleles().empty())
        << "No reads assigned for position " << index;

    auto it = allele_counts[index].read_alleles().begin();
    EXPECT_EQ(it->second.is_methylated(), expected_methylation)
        << "Mismatch at position " << index;
  };

  check_methylation(0, false);  // "T" should not be methylated
  check_methylation(1, true);   // "C" should be methylated
  check_methylation(2, false);  // "C" should not be methylated
  check_methylation(3, false);  // "G" should not be methylated
  check_methylation(4, false);  // "T" should not be methylated
}

TEST_F(AlleleCounterTest, TestAddSubstitutionRead) {
  for (const size_t subi : {0, 1, 2, 3, 4}) {
    string bases = seq_;
    bases[subi] = 'A';
    std::vector<std::vector<Allele>> expected;
    for (size_t i = 0; i < bases.length(); ++i) {
      auto type = subi == i ? AlleleType::SUBSTITUTION : AlleleType::REFERENCE;
      auto allele = MakeAllele(bases.substr(i, 1), type, 1);
      expected.push_back({allele});
    }
    AddAndCheckReads(MakeRead(chr_, start_, bases, {"5M"}), expected);
  }
}

TEST_F(AlleleCounterTest, TestSimpleInsertion1) {
  AddAndCheckReads(MakeRead(chr_, start_, "TCAAACGT", {"2M", "3I", "3M"}),
                   {
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                       {MakeAllele("CAAA", AlleleType::INSERTION, 1)},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("G", AlleleType::REFERENCE, 1)},
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                   });
}

TEST_F(AlleleCounterTest, TestSimpleInsertion2) {
  AddAndCheckReads(MakeRead(chr_, start_, "TAAACCGT", {"1M", "3I", "4M"}),
                   {
                       {MakeAllele("TAAA", AlleleType::INSERTION, 1)},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("G", AlleleType::REFERENCE, 1)},
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                   });
}

TEST_F(AlleleCounterTest, TestSimpleInsertion3) {
  AddAndCheckReads(MakeRead(chr_, start_, "TCCGTAAA", {"5M", "3I"}),
                   {
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("G", AlleleType::REFERENCE, 1)},
                       {MakeAllele("TAAA", AlleleType::INSERTION, 1)},
                   });
}

TEST_F(AlleleCounterTest, TestDiffInsertionSizes) {
  for (int size = 1; size < 10; ++size) {
    const string bases(size, 'A');
    AddAndCheckReads(
        MakeRead(chr_, start_, absl::StrCat("TC", bases, "CGT"),
                 {"2M", absl::StrCat(size, "I"), "3M"}),
        {
            {MakeAllele("T", AlleleType::REFERENCE, 1)},
            {MakeAllele(absl::StrCat("C", bases), AlleleType::INSERTION, 1)},
            {MakeAllele("C", AlleleType::REFERENCE, 1)},
            {MakeAllele("G", AlleleType::REFERENCE, 1)},
            {MakeAllele("T", AlleleType::REFERENCE, 1)},
        });
  }
}

TEST_F(AlleleCounterTest, TestStartInsertionIsDroppedAtStartOfInterval) {
  // Starting insertion at the start of our interval gets dropped.
  AddAndCheckReads(MakeRead(chr_, start_, "AAATCCGT", {"3I", "5M"}),
                   {
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("G", AlleleType::REFERENCE, 1)},
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                   });
}

TEST_F(AlleleCounterTest, TestStartInsertionIsKeptWithinInterval) {
  // Starting an insertion is recorded when the read doesn't start at the start
  // of the interval.
  AddAndCheckReads(MakeRead(chr_, start_ + 1, "AAACCGT", {"3I", "4M"}),
                   {
                       {MakeAllele("TAAA", AlleleType::INSERTION, 1)},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("G", AlleleType::REFERENCE, 1)},
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                   });
}

TEST_F(AlleleCounterTest, TestSimpleDeletion1) {
  AddAndCheckReads(MakeRead(chr_, start_, "TCGT", {"2M", "1D", "2M"}),
                   {
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                       {MakeAllele("CC", AlleleType::DELETION, 1)},
                       {},
                       {MakeAllele("G", AlleleType::REFERENCE, 1)},
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                   });
}

TEST_F(AlleleCounterTest, TestSimpleDeletion2) {
  AddAndCheckReads(MakeRead(chr_, start_, "TCGT", {"1M", "1D", "3M"}),
                   {
                       {MakeAllele("TC", AlleleType::DELETION, 1)},
                       {},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("G", AlleleType::REFERENCE, 1)},
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                   });
}

TEST_F(AlleleCounterTest, TestSimpleDeletion3) {
  AddAndCheckReads(MakeRead(chr_, start_, "TCCT", {"3M", "1D", "1M"}),
                   {
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("CG", AlleleType::DELETION, 1)},
                       {},
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                   });
}

TEST_F(AlleleCounterTest, TestDeletionSize2) {
  AddAndCheckReads(MakeRead(chr_, start_, "TGT", {"1M", "2D", "2M"}),
                   {
                       {MakeAllele("TCC", AlleleType::DELETION, 1)},
                       {},
                       {},
                       {MakeAllele("G", AlleleType::REFERENCE, 1)},
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                   });
}

TEST_F(AlleleCounterTest, TestDeletionSize3) {
  AddAndCheckReads(MakeRead(chr_, start_, "TT", {"1M", "3D", "1M"}),
                   {
                       {MakeAllele("TCCG", AlleleType::DELETION, 1)},
                       {},
                       {},
                       {},
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                   });
}

TEST_F(AlleleCounterTest, TestDeletionSize4) {
  AddAndCheckReads(MakeRead(chr_, start_, "T", {"1M", "4D"}),
                   {
                       {MakeAllele("TCCGT", AlleleType::DELETION, 1)},
                       {},
                       {},
                       {},
                       {},
                   });
}

TEST_F(AlleleCounterTest, TestStartingDeletions) {
  // A read starting with a deletion causes us to just lose the coverage over
  // the deleted base and since the deletion conceptually belongs at previous
  // base, which is right before our interval, we lose the event as well.
  AddAndCheckReads(MakeRead(chr_, start_, "CCGT", {"1D", "4M"}),
                   {
                       {},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("G", AlleleType::REFERENCE, 1)},
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                   });

  // Test that we would have recorded the event had the read started earlier.
  AddAndCheckReads(MakeRead(chr_, start_ + 1, "CGT", {"1D", "3M"}),
                   {
                       {MakeAllele("TC", AlleleType::DELETION, 1)},
                       {},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("G", AlleleType::REFERENCE, 1)},
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                   });
}

TEST_F(AlleleCounterTest, TestDeletionSpanningToEndOfInterval) {
  // It's no problem to have a deletion go up to the end of the interval.
  AddAndCheckReads(MakeRead(chr_, start_, "TCCG", {"4M", "1D"}),
                   {
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("GT", AlleleType::DELETION, 1)},
                       {},
                   });
}

TEST_F(AlleleCounterTest, TestDeletionSpanningOffInterval) {
  // We can have a deletion span off the interval, and it's handled properly.
  // Here our deletion spans 2 bp beyond the end of our interval.
  AddAndCheckReads(MakeRead(chr_, start_, "TCCG", {"4M", "3D"}),
                   {
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("GTGA", AlleleType::DELETION, 1)},
                       {},
                   });
}

TEST_F(AlleleCounterTest, TestMultipleReads) {
  // Tests that we can add up multiple reads with different starts, cigars, and
  // ends.
  AddAndCheckReads(
      {
          MakeRead(chr_, start_, "TCCGT", {"5M"}),
          MakeRead(chr_, start_, "TCGT", {"2M", "1D", "2M"}),
          MakeRead(chr_, start_ + 2, "CGT", {"3M"}),
          MakeRead(chr_, start_, "TCCAGT", {"3M", "1I", "2M"}),
          MakeRead(chr_, start_ + 2, "CG", {"2M"}),
      },
      {
          {MakeAllele("T", AlleleType::REFERENCE, 3)},
          {MakeAllele("C", AlleleType::REFERENCE, 2),
           MakeAllele("CC", AlleleType::DELETION, 1)},
          {MakeAllele("C", AlleleType::REFERENCE, 3),
           MakeAllele("CA", AlleleType::INSERTION, 1)},
          {MakeAllele("G", AlleleType::REFERENCE, 5)},
          {MakeAllele("T", AlleleType::REFERENCE, 4)},
      });
}

TEST_F(AlleleCounterTest, TestSoftClips1) {
  AddAndCheckReads(MakeRead(chr_, start_ + 2, "AACGT", {"2S", "3M"}),
                   {
                       {},
                       {MakeAllele("CAA", AlleleType::SOFT_CLIP, 1)},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("G", AlleleType::REFERENCE, 1)},
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                   });
}

TEST_F(AlleleCounterTest, TestSoftClips2) {
  AddAndCheckReads(MakeRead(chr_, start_ + 1, "ACCGT", {"1S", "4M"}),
                   {
                       {MakeAllele("TA", AlleleType::SOFT_CLIP, 1)},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("G", AlleleType::REFERENCE, 1)},
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                   });
}

TEST_F(AlleleCounterTest, TestSoftClips3) {
  // Soft clip at the start of interval is dropped
  AddAndCheckReads(MakeRead(chr_, start_, "AATCCGT", {"2S", "5M"}),
                   {
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("G", AlleleType::REFERENCE, 1)},
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                   });
}

TEST_F(AlleleCounterTest, TestSoftClips4) {
  AddAndCheckReads(MakeRead(chr_, start_, "TCCGTAA", {"5M", "2S"}),
                   {
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("G", AlleleType::REFERENCE, 1)},
                       {MakeAllele("TAA", AlleleType::SOFT_CLIP, 1)},
                   });
}

TEST_F(AlleleCounterTest, TestInsertionAtChrStart) {
  const int64_t chr_start = 0;
  for (const auto op : {"2S", "2I"}) {
    AddAndCheckReads(MakeRead(chr_, chr_start, "AAAC", {op, "2M"}),
                     {
                         {MakeAllele("A", AlleleType::REFERENCE, 1)},
                         {MakeAllele("C", AlleleType::REFERENCE, 1)},
                     },
                     MakeCounter(chr_, chr_start, 2).get());
  }
}

TEST_F(AlleleCounterTest, TestAtChrEnd1) {
  // Our test are built to operate when start is 2 before the last base in the
  // genome on kChr. Load the reference and set chr_start and chr_end
  // appropriately.
  const int64_t chr_end = ref_->Contig(chr_).ValueOrDie()->n_bases();
  const int64_t chr_start = chr_end - 2;

  for (const auto op : {"2S", "2I"}) {
    auto type =
        op == string("2I") ? AlleleType::INSERTION : AlleleType::SOFT_CLIP;
    AddAndCheckReads(MakeRead(chr_, chr_start, "GAAA", {"2M", op}),
                     {
                         {MakeAllele("G", AlleleType::REFERENCE, 1)},
                         {MakeAllele("AAA", type, 1)},
                     },
                     MakeCounter(chr_, chr_start, chr_end).get());
  }

  // We can have a read ending in a deletion going off the chromosome and it's
  // still ok.  Will generate a warning but not crash the problem.
  AddAndCheckReads(MakeRead(chr_, chr_start, "GA", {"2M", "2D"}),
                   {
                       {MakeAllele("G", AlleleType::REFERENCE, 1)},
                       {MakeAllele("A", AlleleType::REFERENCE, 1)},
                   },
                   MakeCounter(chr_, chr_start, chr_end).get());

  // Here's a read with matching bases going off the chromosome, which can
  // happen with aligners that don't clip the reads down to the end of the
  // chromosome. Make sure we don't blow up.
  AddAndCheckReads(MakeRead(chr_, chr_start, "GAAAAAAA", {"8M"}),
                   {
                       {MakeAllele("G", AlleleType::REFERENCE, 1)},
                       {MakeAllele("A", AlleleType::REFERENCE, 1)},
                   },
                   MakeCounter(chr_, chr_start, chr_end).get());
}

TEST_F(AlleleCounterTest, TestDeletionAtChrStart) {
  const int64_t chr_start = 0;
  // Deletion at the start of the chrom.
  AddAndCheckReads(MakeRead(chr_, chr_start, "CA", {"2D", "2M"}),
                   {
                       {},
                       {},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("A", AlleleType::REFERENCE, 1)},
                   },
                   MakeCounter(chr_, chr_start, 4).get());
}

TEST_F(AlleleCounterTest, TestLowMapqReadsAreIgnored) {
  nucleus::RangeStruct range{"chr1", 0, 4};
  AlleleCounterOptions options;
  options.mutable_read_requirements()->set_min_mapping_quality(10);
  AlleleCounter allele_counter(ref_.get(), range, std::vector<int>(), options);
  auto read = MakeRead("chr1", 0, "ACGT", {"4M"});
  read.alignment.mapping_quality = 0;
  allele_counter.Add(read, "sample_id");

  // Since the read has a mapping quality below our minimum, we have no counts.
  for (int i = 0; i < 4; i++) {
    EXPECT_THAT(TotalAlleleCounts(allele_counter.Counts()[i]), Eq(0));
  }
}

TEST_F(AlleleCounterTest, TestMinBaseQualSNP) {
  for (const uint8_t bad_pos : {0, 1, 2, 3, 4}) {
    auto read = MakeRead(chr_, start_, "TCCGT", {"5M"});
    std::vector<std::vector<Allele>> expected = {
        {MakeAllele("T", AlleleType::REFERENCE, 1)},
        {MakeAllele("C", AlleleType::REFERENCE, 1)},
        {MakeAllele("C", AlleleType::REFERENCE, 1)},
        {MakeAllele("G", AlleleType::REFERENCE, 1)},
        {MakeAllele("T", AlleleType::REFERENCE, 1)},
    };
    read.aligned_quality.at(bad_pos) = min_base_quality() - 1;
    expected[bad_pos].clear();
    AddAndCheckReads(read, expected);
  }
}

TEST_F(AlleleCounterTest, TestMinBaseQualInsertion) {
  // A bad base in the insertion stops us from adding that allele but it
  // preserves our good base before the insertion.
  std::vector<std::vector<Allele>> expected = {
      // If our INS was a good quality we would have the following vector:
      // [INS (TAAA), REF(C)]
      // But due to a low quality base we don't count INS in SumAlleleCounts
      // Now our vector is [REF(C)]
      // It is very confusing to not have REF(T) in our vector. But, if we keep
      // it there we would overcount ref alleles  while analyzing the insertion.
      {}, {MakeAllele("C", AlleleType::REFERENCE, 1)}, {}, {}, {},
  };

  for (const int bad_pos : {1, 2, 3}) {
    auto read = MakeRead(chr_, start_, "TAAAC", {"1M", "3I", "1M"});
    for (int i = 0; i < read.aligned_sequence.size(); i++) {
      read.aligned_quality[i] = min_base_quality() + 1;
    }
    read.aligned_quality.at(bad_pos) = min_base_quality() - 3;
    AddAndCheckReads(read, expected);
  }
}

TEST_F(AlleleCounterTest, TestMinBaseQualIndelBadInitialBase) {
  // A bad base in the insertion stops us from adding that allele but it
  // preserves our good base before the insertion.
  auto read = MakeRead(chr_, start_, "TCAAACGT", {"2M", "3I", "3M"});
  // Good case -- no bad bases.
  AddAndCheckReads(read, {
                             {MakeAllele("T", AlleleType::REFERENCE, 1)},
                             {MakeAllele("CAAA", AlleleType::INSERTION, 1)},
                             {MakeAllele("C", AlleleType::REFERENCE, 1)},
                             {MakeAllele("G", AlleleType::REFERENCE, 1)},
                             {MakeAllele("T", AlleleType::REFERENCE, 1)},
                         });

  // The insertion has a bad base, but the C anchor is good so instead of the
  // Cxxx allele we see C as a match.
  for (int i = 0; i < read.aligned_sequence.size(); i++) {
    read.aligned_quality[i] = min_base_quality() + 1;
  }
  read.aligned_quality.at(3) = min_base_quality() - 4;
  AddAndCheckReads(read, {
                             {MakeAllele("T", AlleleType::REFERENCE, 1)},
                             {},
                             {MakeAllele("C", AlleleType::REFERENCE, 1)},
                             {MakeAllele("G", AlleleType::REFERENCE, 1)},
                             {MakeAllele("T", AlleleType::REFERENCE, 1)},
                         });

  // This case has both the insertion and the anchor base being bad, so there's
  // no count anywhere.
  read.aligned_quality.at(1) = min_base_quality() - 1;
  AddAndCheckReads(read, {
                             {MakeAllele("T", AlleleType::REFERENCE, 1)},
                             {},
                             {MakeAllele("C", AlleleType::REFERENCE, 1)},
                             {MakeAllele("G", AlleleType::REFERENCE, 1)},
                             {MakeAllele("T", AlleleType::REFERENCE, 1)},
                         });

  // Interestingly, if the previous base is bad but the insertion is good we
  // get the same alleles as in the all good bases case since representing the
  // insertion requires us to encode the anchor base.
  read.aligned_quality.at(3) = min_base_quality() + 1;
  AddAndCheckReads(read, {
                             {MakeAllele("T", AlleleType::REFERENCE, 1)},
                             {MakeAllele("CAAA", AlleleType::INSERTION, 1)},
                             {MakeAllele("C", AlleleType::REFERENCE, 1)},
                             {MakeAllele("G", AlleleType::REFERENCE, 1)},
                             {MakeAllele("T", AlleleType::REFERENCE, 1)},
                         });
}

TEST_F(AlleleCounterTest, TestSNPIndel) {
  // Test that we get the right counts when a read contains a substitution
  // immediately followed by an indel.
  AddAndCheckReads(MakeRead(chr_, start_, "TAAAACGT", {"2M", "3I", "3M"}),
                   {
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                       {MakeAllele("AAAA", AlleleType::INSERTION, 1)},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("G", AlleleType::REFERENCE, 1)},
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                   });
}

TEST_F(AlleleCounterTest, TestPairedReads) {
  // Tests that we count properly reads that have the same fragment_name but
  // have different read numbers (first and second of pair, for example).
  Read read1 = MakeRead(chr_, start_, "TCCAT", {"5M"});
  Read read2 = MakeRead(chr_, start_, "TCAAT", {"5M"});
  read1.fragment_name = "fragment";
  read1.read_number = 0;
  read2.fragment_name = "fragment";
  read2.read_number = 1;
  AddAndCheckReads({read1, read2},
                   {
                       {MakeAllele("T", AlleleType::REFERENCE, 2)},
                       {MakeAllele("C", AlleleType::REFERENCE, 2)},
                       {MakeAllele("C", AlleleType::REFERENCE, 1),
                        MakeAllele("A", AlleleType::SUBSTITUTION, 1)},
                       {MakeAllele("A", AlleleType::SUBSTITUTION, 2)},
                       {MakeAllele("T", AlleleType::REFERENCE, 2)},
                   });
}

TEST_F(AlleleCounterTest, TestCanonicalBases) {
  // We ignore an N base in our read that matches.
  AddAndCheckReads(MakeRead(chr_, start_, "TCNGT", {"5M"}),
                   {
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {},
                       {MakeAllele("G", AlleleType::REFERENCE, 1)},
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                   });

  // We ignore an N base that anchors an indel, skipping the event entirely.
  AddAndCheckReads(MakeRead(chr_, start_, "TNGT", {"2M", "1D", "2M"}),
                   {
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                       {},
                       {},
                       {MakeAllele("G", AlleleType::REFERENCE, 1)},
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                   });

  AddAndCheckReads(MakeRead(chr_, start_, "TCNAGT", {"3M", "1I", "2M"}),
                   {
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {},
                       {MakeAllele("G", AlleleType::REFERENCE, 1)},
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                   });

  // We ignore an N base that occurs in insertion, but the anchor base is good
  // so it now appears as a reference match in the counts.
  AddAndCheckReads(MakeRead(chr_, start_, "TCCNGT", {"3M", "1I", "2M"}),
                   {
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("G", AlleleType::REFERENCE, 1)},
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                   });
}

TEST_F(AlleleCounterTest, TestCanonicalBasesReference) {
  // Test that we handle N reference bases correctly. This involves checking
  // that we can count reads that have a canonical base at a reference N. It
  // also checks that we handle deletion alleles that span reference N bases.
  // Note that we have to use "chr2" which contains an N in the reference
  // "CGCTNCG..." is the start of chr2.
  const string chr = "chr2";
  const int start = 2;
  const int end = start + 5;

  // Our read has an A over the N base.
  AddAndCheckReads(MakeRead(chr, start, "CTACG", {"5M"}),
                   {
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                       {MakeAllele("A", AlleleType::SUBSTITUTION, 1)},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("G", AlleleType::REFERENCE, 1)},
                   },
                   MakeCounter(chr, start, end).get());

  // We delete away this N, and therefore the deletion allele has an N base and
  // so isn't counted.
  AddAndCheckReads(MakeRead(chr, start, "CTCG", {"2M", "1D", "2M"}),
                   {
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("T", AlleleType::REFERENCE, 1)},
                       {},
                       {MakeAllele("C", AlleleType::REFERENCE, 1)},
                       {MakeAllele("G", AlleleType::REFERENCE, 1)},
                   },
                   MakeCounter(chr, start, end).get());
}

TEST_F(AlleleCounterTest, TestCountSummaries) {
  std::unique_ptr<AlleleCounter> counter = MakeCounter("chr1", 1, 4);
  AddNReads(1, 1, "C", counter.get());
  AddNReads(1, 2, "T", counter.get());
  AddNReads(2, 3, "C", counter.get());
  AddNReads(2, 4, "T", counter.get());
  AddNReads(3, 5, "A", counter.get());
  AddNReads(3, 6, "T", counter.get());

  std::vector<AlleleCountSummary> summaries = counter->SummaryCounts();
  EXPECT_THAT(summaries, SizeIs(3));

  for (int i = 0; i < 3; ++i) {
    // Checks that the reference names and positions are correct.
    EXPECT_EQ(summaries[i].reference_name(), "chr1");
    EXPECT_EQ(summaries[i].position(), i + 1);
    EXPECT_EQ(summaries[i].ref_nonconfident_read_count(), 0);
  }

  // Itemized checks that the summary counts are correct for each position.
  EXPECT_EQ(summaries[0].ref_base(), "C");
  EXPECT_EQ(summaries[0].ref_supporting_read_count(), 1);
  EXPECT_EQ(summaries[0].total_read_count(), 3);
  EXPECT_EQ(summaries[1].ref_base(), "C");
  EXPECT_EQ(summaries[1].ref_supporting_read_count(), 3);
  EXPECT_EQ(summaries[1].total_read_count(), 7);
  EXPECT_EQ(summaries[2].ref_base(), "A");
  EXPECT_EQ(summaries[2].ref_supporting_read_count(), 5);
  EXPECT_EQ(summaries[2].total_read_count(), 11);
}

TEST_F(AlleleCounterTest, TestAlleleIndex) {
  std::unique_ptr<AlleleCounter> allele_counter = MakeCounter("chr1", 1, 4);
  AddNReads(1, 1, "C", allele_counter.get());
  AddNReads(1, 2, "T", allele_counter.get());
  AddNReads(2, 3, "C", allele_counter.get());
  AddNReads(2, 4, "T", allele_counter.get());
  AddNReads(3, 5, "A", allele_counter.get());
  AddNReads(3, 6, "T", allele_counter.get());
  AddNReads(4, 7, "A", allele_counter.get());
  AddNReads(4, 8, "T", allele_counter.get());
  AddNReads(5, 9, "A", allele_counter.get());
  AddNReads(5, 10, "T", allele_counter.get());

  const std::vector<AlleleCount>& allele_count = allele_counter->Counts();
  // Check middle position
  int pos_3 = AlleleIndex(allele_count, 3);
  EXPECT_EQ(pos_3, 2);
  EXPECT_EQ(allele_count[pos_3].position().position(), 3);
  EXPECT_EQ(allele_count[pos_3].ref_supporting_read_count(), 5);
  EXPECT_EQ(allele_count[pos_3].ref_base(), "A");
  EXPECT_EQ(allele_count[pos_3].sample_alleles_size(), 1);

  int pos_6 = AlleleIndex(allele_count, 6);
  EXPECT_EQ(pos_6, -1);
}

//

TEST_F(AlleleCounterTest, TestAlleleSamplSupport_one_read_per_sample) {
  auto allele_counter = MakeCounter(chr_, start_, end_);
  // REF TCCGT.
  // Create 3 reads each one from a different sample. Each read has a SNP at
  // position 2.
  // Make sure that sample_alleles map is filled correctly by allele_counter.

  // SNP C to T at start_ + 2
  allele_counter->Add(MakeRead(chr_, start_, "TCTGT", {"5M"}), "sample_1");
  // SNP C to A at start_ + 2
  allele_counter->Add(MakeRead(chr_, start_, "TCAGT", {"5M"}), "sample_2");
  // SNP C to G at start_ + 2
  allele_counter->Add(MakeRead(chr_, start_, "TCGGT", {"5M"}), "sample_3");

  // Fill out the expected sample_alleles proto.
  AlleleCount expected_allele_count;
  auto exptected_sample_alleles =
      expected_allele_count.mutable_sample_alleles();
  Allele* new_allele = (*exptected_sample_alleles)["sample_1"].add_alleles();
  new_allele->MergeFrom(
      MakeAllele("T", AlleleType::SUBSTITUTION, 1, false, 90, 30));

  new_allele = (*exptected_sample_alleles)["sample_2"].add_alleles();
  new_allele->MergeFrom(
      MakeAllele("A", AlleleType::SUBSTITUTION, 1, false, 90, 30));

  new_allele = (*exptected_sample_alleles)["sample_3"].add_alleles();
  new_allele->MergeFrom(
      MakeAllele("G", AlleleType::SUBSTITUTION, 1, false, 90, 30));

  // Get allele count for the variant at position 2.
  auto allele_count = allele_counter->Counts()[2];

  // Each map value contains a list of alleles (in our case just one allele).
  // For each map pair find a matching one from expected_allele_count and
  // compare.
  for (auto& sample_alleles : allele_count.sample_alleles()) {
    string sample_id = sample_alleles.first;
    AlleleCount_Alleles alleles = sample_alleles.second;
    const auto& expected_alleles =
        expected_allele_count.sample_alleles().find(sample_id);
    EXPECT_THAT(
        alleles.alleles(),
        UnorderedPointwise(EqualsProto(), expected_alleles->second.alleles()));
  }
}

TEST_F(AlleleCounterTest, TestAlleleSamplSupport_one_sample_three_reads) {
  auto allele_counter = MakeCounter(chr_, start_, end_);
  // REF TCCGT.
  // Create 3 reads each one from the same sample. Each read has a SNP at
  // position 2.
  // Make sure that sample_alleles map is filled correctly by allele_counter.

  // SNP C to T at start_ + 2
  allele_counter->Add(MakeRead(chr_, start_, "TCTGT", {"5M"}), "sample_1");
  // SNP C to A at start_ + 2
  allele_counter->Add(MakeRead(chr_, start_, "TCAGT", {"5M"}), "sample_1");
  // SNP C to G at start_ + 2
  allele_counter->Add(MakeRead(chr_, start_, "TCGGT", {"5M"}), "sample_1");

  // Fill out the expected sample_alleles proto.
  AlleleCount expected_allele_count;
  auto exptected_sample_alleles =
      expected_allele_count.mutable_sample_alleles();
  Allele* new_allele = (*exptected_sample_alleles)["sample_1"].add_alleles();
  new_allele->MergeFrom(
      MakeAllele("T", AlleleType::SUBSTITUTION, 1, false, 90, 30));

  new_allele = (*exptected_sample_alleles)["sample_1"].add_alleles();
  new_allele->MergeFrom(
      MakeAllele("A", AlleleType::SUBSTITUTION, 1, false, 90, 30));

  new_allele = (*exptected_sample_alleles)["sample_1"].add_alleles();
  new_allele->MergeFrom(
      MakeAllele("G", AlleleType::SUBSTITUTION, 1, false, 90, 30));

  // Get allele count for the variant at position 2.
  auto allele_count = allele_counter->Counts()[2];

  // Each map value contains a list of alleles (in our case just one allele).
  // For each map pair find a matching one from expected_allele_count and
  // compare.
  for (auto& sample_alleles : allele_count.sample_alleles()) {
    string sample_id = sample_alleles.first;
    AlleleCount_Alleles alleles = sample_alleles.second;
    const auto& expected_alleles =
        expected_allele_count.sample_alleles().find(sample_id);
    EXPECT_THAT(
        alleles.alleles(),
        UnorderedPointwise(EqualsProto(), expected_alleles->second.alleles()));
  }
}

// Normal case of non-normalized DEL surrounded by REFs. Read has 12 bases
// deletion in the middle. After normalization DEL has to be moved to the left.
// REF preceding the DEL has to be reduced in length, REF following the DEL has
// to be increased in length.
TEST_F(AlleleCounterTest, NormalizeCigarDel) {
  int kNum = 1;
  std::vector<ContigInfo> contigs(kNum);
  std::vector<ReferenceSequence> seqs(kNum);

  // Creating a InMemoryFastaReader with a test sequence.
  CreateTestSeq("chr1", 0, 0, 151,
                "GTCAAAGGGTGTTGCATCTGCTTAAACTCACACATCTCGAAGGTTGCTGTGAAGGTAAACAG"
                "AAAGCAACGTAAGGCACGGATGTTGATTCGTGTGTCGTGTGTGTGTGTGTGTGTGTGTGTGT"
                "GCGAAATTTGTACAGCAGTACCTGCAT", &contigs, &seqs);
  std::unique_ptr<nucleus::InMemoryFastaReader> ref = std::move(
      nucleus::InMemoryFastaReader::Create(contigs, seqs).ValueOrDie());

  // Create AlleleCounter object with our test reference.
  std::unique_ptr<AlleleCounter> allele_counts =
      MakeCounter(ref.get(), "chr1", 0, 151);

  // Read is made by taking substring of a reference and removing 12 bases to
  // create a deletion. Deletion is deliberately created non left aligned.
  auto read = MakeRead(
      "chr1", 82, "TGTTGATTCGTGTGTCGTGTGTGTGTGTGTGCGAAATTTGTACAGCAGTACCTGCAT",
      {"31M", "12D", "26M"});

  // After shifting the deletion to the left we should get the following cigar.
  // Note that extra REF is added following the deletion to fill the sampe after
  // the deletion.
  std::vector<nucleus::CigarOp> expected_cigar =
      deepvariant_MakeCigar({"16M", "12D", "41M"});

  // Initialize input/output norm_cigar with the original alignment.
  std::vector<nucleus::CigarOp> norm_cigar(read.alignment.cigar.begin(),
                                           read.alignment.cigar.end());
  int read_shift = 0;
  allele_counts->NormalizeCigar(read.aligned_sequence, 0 + 82, norm_cigar,
                                read_shift);

  EXPECT_EQ(read_shift, 0);
  EXPECT_THAT(norm_cigar, UnorderedPointwise(EqualsCigar(), expected_cigar));
}

// Normal case of non-normalized INS surrounded by REFs. Read has 2 bases
// insertion in the middle. After normalization INS has to be moved to the left.
// REF preceding the INS has to be reduced in length, REF following the INS has
// to be increased in length.
TEST_F(AlleleCounterTest, NormalizeCigarIns) {
  int kNum = 1;
  std::vector<ContigInfo> contigs(kNum);
  std::vector<ReferenceSequence> seqs(kNum);

  // Creating a InMemoryFastaReader with a test sequence.
  CreateTestSeq("chr1", 0, 0, 151,
                "GTCAAAGGGTGTTGCATCTGCTTAAACTCACACATCTCGAAGGTTGCTGTGAAGGTAAACAG"
                "AAAGCAACGTAAGGCACGGATGTTGATTCGTGTGTCGTGTGTGTGTGTGTGTGTGTGTGTGT"
                "GCGAAATTTGTACAGCAGTACCTGCAT", &contigs, &seqs);
  std::unique_ptr<nucleus::InMemoryFastaReader> ref = std::move(
      nucleus::InMemoryFastaReader::Create(contigs, seqs).ValueOrDie());

  // Create AlleleCounter object with our test reference.
  std::unique_ptr<AlleleCounter> allele_counts =
      MakeCounter(ref.get(), "chr1", 0, 151);

  // Read is made by taking substring of a reference and removing 12 bases to
  // create a deletion. Deletion is deliberately created non left aligned.
  auto read = MakeRead(
      "chr1", 82,
      "TGTTGATTCGTGTGTGTCGTGTGTGTGTGTGTGTGTGTGTGTGTGCGAAATTTGTACAGCAGTACCTGCAT",
      {"13M", "2I", "56M"});

  // After shifting the deletion to the left we should get the following cigar.
  // Note that extra REF is added following the deletion to fill the sampe after
  // the deletion.
  std::vector<nucleus::CigarOp> expected_cigar =
      deepvariant_MakeCigar({"9M", "2I", "60M"});

  // Initialize input/output norm_cigar with the original alignment.
  std::vector<nucleus::CigarOp> norm_cigar(read.alignment.cigar.begin(),
                                           read.alignment.cigar.end());
  int read_shift = 0;
  allele_counts->NormalizeCigar(read.aligned_sequence, 0 + 82, norm_cigar,
                                read_shift);

  EXPECT_EQ(read_shift, 0);
  EXPECT_THAT(norm_cigar, UnorderedPointwise(EqualsCigar(), expected_cigar));
}

// Normal case of non-normalized INS surrounded by REFs. Read has 2 bases
// insertion in the middle. There is a SNP preceding the INS. In this case INS
// cannot be shifted left. After normalization INS stays the same.
TEST_F(AlleleCounterTest, NormalizeCigarInsFollowingSnp) {
  int kNum = 1;
  std::vector<ContigInfo> contigs(kNum);
  std::vector<ReferenceSequence> seqs(kNum);

  // Creating a InMemoryFastaReader with a test sequence.
  CreateTestSeq("chr1", 0, 0, 151,
                "GTCAAAGGGTGTTGCATCTGCTTAAACTCACACATCTCGAAGGTTGCTGTGAAGGTAAACAG"
                "AAAGCAACGTAAGGCACGGATGTTGATTCGTGTGTCGTGTGTGTGTGTGTGTGTGTGTGTGT"
                "GCGAAATTTGTACAGCAGTACCTGCAT",
                &contigs, &seqs);
  std::unique_ptr<nucleus::InMemoryFastaReader> ref = std::move(
      nucleus::InMemoryFastaReader::Create(contigs, seqs).ValueOrDie());

  // Create AlleleCounter object with our test reference.
  std::unique_ptr<AlleleCounter> allele_counts =
      MakeCounter(ref.get(), "chr1", 0, 151);

  // Read is made by taking substring of a reference and removing 12 bases to
  // create a deletion. Deletion is deliberately created non left aligned.
  auto read = MakeRead(
      "chr1", 82,
      "TGTTGATTCGTGAGTGTCGTGTGTGTGTGTGTGTGTGTGTGTGTGCGAAATTTGTACAGCAGTACCTGCAT",
      {"13M", "2I", "56M"});

  // After shifting the deletion to the left we should get the following cigar.
  // Note that extra REF is added following the deletion to fill the sampe after
  // the deletion.
  std::vector<nucleus::CigarOp> expected_cigar =
      deepvariant_MakeCigar({"13M", "2I", "56M"});

  // Initialize input/output norm_cigar with the original alignment.
  std::vector<nucleus::CigarOp> norm_cigar(read.alignment.cigar.begin(),
                                           read.alignment.cigar.end());
  int read_shift = 0;
  allele_counts->NormalizeCigar(read.aligned_sequence, 0 + 82, norm_cigar,
                                read_shift);

  EXPECT_EQ(read_shift, 0);
  EXPECT_THAT(norm_cigar, UnorderedPointwise(EqualsCigar(), expected_cigar));
}

TEST_F(AlleleCounterTest, NormalizeCigarInsDel) {
  int kNum = 1;
  std::vector<ContigInfo> contigs(kNum);
  std::vector<ReferenceSequence> seqs(kNum);

  // Creating a InMemoryFastaReader with a test sequence.
  CreateTestSeq("chr1", 0, 0, 19, "AGTGGGGGGGGGATGGGGG", &contigs, &seqs);
  std::unique_ptr<nucleus::InMemoryFastaReader> ref = std::move(
      nucleus::InMemoryFastaReader::Create(contigs, seqs).ValueOrDie());

  // Create AlleleCounter object with our test reference.
  std::unique_ptr<AlleleCounter> allele_counts =
      MakeCounter(ref.get(), "chr1", 0, 19);

  // Read is made by taking substring of a reference and removing 12 bases to
  // create a deletion. Deletion is deliberately created non left aligned.
  auto read = MakeRead("chr1", 0, "AGTGGGGGGGGGGATGGGG",
                       {"7M", "1I", "10M", "1D", "1M"});

  // After shifting the deletion to the left we should get the following cigar.
  // Note that extra REF is added following the deletion to fill the sampe after
  // the deletion.
  std::vector<nucleus::CigarOp> expected_cigar =
      deepvariant_MakeCigar({"3M", "1I", "11M", "1D", "4M"});

  // Initialize input/output norm_cigar with the original alignment.
  std::vector<nucleus::CigarOp> norm_cigar(read.alignment.cigar.begin(),
                                           read.alignment.cigar.end());
  int read_shift = 0;
  allele_counts->NormalizeCigar(read.aligned_sequence, 0, norm_cigar,
                                read_shift);

  EXPECT_EQ(read_shift, 0);
  EXPECT_THAT(norm_cigar, UnorderedPointwise(EqualsCigar(), expected_cigar));
}

TEST_F(AlleleCounterTest, NormalizeCigarInsertAtTheEnd) {
  int kNum = 1;
  std::vector<ContigInfo> contigs(kNum);
  std::vector<ReferenceSequence> seqs(kNum);

  // Creating a InMemoryFastaReader with a test sequence.
  CreateTestSeq("chr1", 0, 0, 19, "AGTGGGGGGGGGATGGGGG", &contigs, &seqs);
  std::unique_ptr<nucleus::InMemoryFastaReader> ref = std::move(
      nucleus::InMemoryFastaReader::Create(contigs, seqs).ValueOrDie());

  // Create AlleleCounter object with our test reference.
  std::unique_ptr<AlleleCounter> allele_counts =
      MakeCounter(ref.get(), "chr1", 0, 19);

  // Read is made by taking substring of a reference and inserting "GG" at the
  // end. INS is deliberately created non left aligned.
  auto read = MakeRead("chr1", 0, "AGTGGGGGGGGGGG", {"12M", "2I"});

  // After shifting the INS to the left we should get the following cigar.
  // Note that extra REF is added following the INS to fill the cigar after
  // after the INS.
  std::vector<nucleus::CigarOp> expected_cigar =
      deepvariant_MakeCigar({"3M", "2I", "9M"});

  // Initialize input/output norm_cigar with the original alignment.
  std::vector<nucleus::CigarOp> norm_cigar(read.alignment.cigar.begin(),
                                           read.alignment.cigar.end());
  int read_shift = 0;
  allele_counts->NormalizeCigar(read.aligned_sequence, 0, norm_cigar,
                                read_shift);

  EXPECT_EQ(read_shift, 0);
  EXPECT_THAT(norm_cigar, UnorderedPointwise(EqualsCigar(), expected_cigar));
}

TEST_F(AlleleCounterTest, NormalizeCigarTwoDelsMerged) {
  int kNum = 1;
  std::vector<ContigInfo> contigs(kNum);
  std::vector<ReferenceSequence> seqs(kNum);

  // Creating a InMemoryFastaReader with a test sequence.
  CreateTestSeq("chr1", 0, 0, 26,
                "ATAGACAGATAGATAGATCGATAGAT", &contigs, &seqs);  // AGAT-repeat
                                                                 // separated by
                                                                 // "C"
  std::unique_ptr<nucleus::InMemoryFastaReader> ref = std::move(
      nucleus::InMemoryFastaReader::Create(contigs, seqs).ValueOrDie());

  // Create AlleleCounter object with our test reference.
  std::unique_ptr<AlleleCounter> allele_counts =
      MakeCounter(ref.get(), "chr1", 0, 22);

  // Read is made by taking substring of a reference and removing 12 bases to
  // create a deletion. Deletion is deliberately created non left aligned.
  int interval_offset = 5;
  auto read = MakeRead("chr1", interval_offset, "CAGATAGA",
                       // Ref:  CAGA TAGATAGAT C GAT AGA
                       // Read: CAGA _________ T ___ AGA. This is an example
                       // taken from HG003 chr1:8,089,255
                       {"4M", "9D", "1M", "3D", "3M"});

  // Most right DEL is shifted to the left and become adjacent to the DEL on the
  // left. Two DELs should be merged. The resulting DEL should be normalized
  // again.
  std::vector<nucleus::CigarOp> expected_cigar =
      deepvariant_MakeCigar({"2M", "12D", "6M"});

  // Initialize input/output norm_cigar with the original alignment.
  std::vector<nucleus::CigarOp> norm_cigar(read.alignment.cigar.begin(),
                                           read.alignment.cigar.end());
  int read_shift = 0;
  allele_counts->NormalizeCigar(read.aligned_sequence, interval_offset,
                                norm_cigar, read_shift);

  EXPECT_EQ(read_shift, 0);
  EXPECT_THAT(norm_cigar, UnorderedPointwise(EqualsCigar(), expected_cigar));
}

TEST_F(AlleleCounterTest, NormalizeCigarDelInsMerged) {
  int kNum = 1;
  std::vector<ContigInfo> contigs(kNum);
  std::vector<ReferenceSequence> seqs(kNum);

  // Creating a InMemoryFastaReader with a test sequence.
  CreateTestSeq("chr1", 0, 0, 34,
      "ATGTTCCTTCCTTCCTTCCTTCCTTCCTTCCACT", &contigs, &seqs);  // sequence
                                                             // of TTCC-repeat.
  std::unique_ptr<nucleus::InMemoryFastaReader> ref = std::move(
      nucleus::InMemoryFastaReader::Create(contigs, seqs).ValueOrDie());

  // Create AlleleCounter object with our test reference.
  std::unique_ptr<AlleleCounter> allele_counts =
      MakeCounter(ref.get(), "chr1", 0, 34);

  // Read is made by taking substring of a reference and removing 12 bases to
  // create a deletion. Deletion is deliberately created non left aligned.
  int interval_offset = 4;
  auto read =
      MakeRead("chr1", interval_offset, "TCCTTCCTTCCTCCTTCCTTCCTTCCTTCCTTCCA",
               // Ref:  TCCTTCCTTCC T TCCT ________ TCCTTCCTTCCA
               // Read: TCCTTCCTTCC _ TCCT TCCTTCCT TCCTTCCTTCCA.
               {"11M", "1D", "4M", "8I", "12M"});

  // Most right INS is shifted to the left and become ajacent to the DEL
  // 1D and 8I should not be merged.
  std::vector<nucleus::CigarOp> expected_cigar =
      deepvariant_MakeCigar({"11M", "1D", "8I", "16M"});

  // Initialize input/output norm_cigar with the original alignment.
  std::vector<nucleus::CigarOp> norm_cigar(read.alignment.cigar.begin(),
                                           read.alignment.cigar.end());
  int read_shift = 0;
  allele_counts->NormalizeCigar(read.aligned_sequence, interval_offset,
                                norm_cigar, read_shift);
  EXPECT_EQ(read_shift, 0);
  EXPECT_THAT(norm_cigar, UnorderedPointwise(EqualsCigar(), expected_cigar));
}

TEST_F(AlleleCounterTest, NormalizeCigarInsShiftedToEdge) {
  int kNum = 1;
  std::vector<ContigInfo> contigs(kNum);
  std::vector<ReferenceSequence> seqs(kNum);

  // Creating a InMemoryFastaReader with a test sequence.
  CreateTestSeq("chr1", 0, 0, 34,
      "ATGTTCCTTCCTTCCTTCCTTCCTTCCTTCCACT", &contigs, &seqs);  // sequence
                                   // of TTCC-repeats
  std::unique_ptr<nucleus::InMemoryFastaReader> ref = std::move(
      nucleus::InMemoryFastaReader::Create(contigs, seqs).ValueOrDie());

  // Create AlleleCounter object with our test reference.
  std::unique_ptr<AlleleCounter> allele_counts =
      MakeCounter(ref.get(), "chr1", 0, 34);

  // Read is made by taking substring of a reference and inserting 4 bases
  // at 8th position.
  int interval_offset = 8;
  auto read = MakeRead("chr1", interval_offset,
                       "TCCTTCCTTCCTTCCTTCCTTCCTTCCTTCCACT",
                       {"4M", "4I", "26M"});

  // INS at the beginning has to be replaced to M and position is shifted by 4.
  std::vector<nucleus::CigarOp> expected_cigar =
      deepvariant_MakeCigar({"4I", "30M"});

  // Initialize input/output norm_cigar with the original alignment.
  std::vector<nucleus::CigarOp> norm_cigar(read.alignment.cigar.begin(),
                                           read.alignment.cigar.end());
  int read_shift = 0;
  allele_counts->NormalizeCigar(read.aligned_sequence, interval_offset,
                                norm_cigar, read_shift);

  EXPECT_EQ(read_shift, 0);
  EXPECT_THAT(norm_cigar, UnorderedPointwise(EqualsCigar(), expected_cigar));
}

TEST_F(AlleleCounterTest, NormalizeCigarInsShiftedAllTheWayToSoftClip) {
  int kNum = 1;
  std::vector<ContigInfo> contigs(kNum);
  std::vector<ReferenceSequence> seqs(kNum);

  // Creating a InMemoryFastaReader with a test sequence.
  CreateTestSeq("chr1", 0, 0, 34, "ATGTTCCTTCCTTCCTTCCTTCCTTCCTTCCACT",
                &contigs, &seqs);  // sequence
                                   // of TTCC-repeats
  std::unique_ptr<nucleus::InMemoryFastaReader> ref = std::move(
      nucleus::InMemoryFastaReader::Create(contigs, seqs).ValueOrDie());

  // Create AlleleCounter object with our test reference.
  std::unique_ptr<AlleleCounter> allele_counts =
      MakeCounter(ref.get(), "chr1", 0, 34);

  // Read is made by taking substring of a reference and inserting 4 bases so
  // that the insertion is not normalized. In addition there are 3 soft clip
  // bases. Read is aligned starting from 4th base (first 3 bases are clipped).
  int interval_offset = 8;
  auto read =
      MakeRead("chr1", interval_offset, "GGGTCCTTCCTTCCTTCCTTCCTTCCTTCCTTCCACT",
               {"3S", "4M", "4I", "26M"});

  // INS is shifted to the beginning of the read. INS at the beginning is
  // converted to reference and read alignment is shifted by -4.
  std::vector<nucleus::CigarOp> expected_cigar =
      deepvariant_MakeCigar({"3S", "4I", "30M"});

  // Initialize input/output norm_cigar with the original alignment.
  std::vector<nucleus::CigarOp> norm_cigar(read.alignment.cigar.begin(),
                                           read.alignment.cigar.end());
  int read_shift = 0;
  allele_counts->NormalizeCigar(read.aligned_sequence, interval_offset,
                                norm_cigar, read_shift);

  EXPECT_EQ(read_shift, 0);
  EXPECT_THAT(norm_cigar, UnorderedPointwise(EqualsCigar(), expected_cigar));
}

TEST_F(AlleleCounterTest, NormalizeCigarDelInsMergedNoShift) {
  int kNum = 1;
  std::vector<ContigInfo> contigs(kNum);
  std::vector<ReferenceSequence> seqs(kNum);

  // Creating a InMemoryFastaReader with a test sequence.
  CreateTestSeq("chr1", 0, 0, 34,
      "ATGTTCCTTCCTTCCTTCCTTCCTTCCTTCCACT", &contigs, &seqs);  // sequence
                                   // of TTCC-repeat.
  std::unique_ptr<nucleus::InMemoryFastaReader> ref = std::move(
      nucleus::InMemoryFastaReader::Create(contigs, seqs).ValueOrDie());

  // Create AlleleCounter object with our test reference.
  std::unique_ptr<AlleleCounter> allele_counts =
      MakeCounter(ref.get(), "chr1", 0, 34);

  // Read is made by taking substring of a reference and removing 12 bases to
  // create a deletion. Deletion is deliberately created non left aligned.
  int interval_offset = 4;
  auto read =
      MakeRead("chr1", interval_offset, "TCCTTCCTTCCTCCTTCCTTCCTTCCTTCCTTCCA",
               // Ref:  TCCTTCCTTCC T ________ TCCTTCCTTCCA
               // Read: TCCTTCCTTCC _ TCCTTCCT TCCTTCCTTCCTTCCA.
               {"11M", "1D", "8I", "16M"});

  // Most right INS is shifted to the left and become ajacent to the DEL
  // 1D and 8I should not be merged.
  std::vector<nucleus::CigarOp> expected_cigar =
      deepvariant_MakeCigar({"11M", "1D", "8I", "16M"});

  // Initialize input/output norm_cigar with the original alignment.
  std::vector<nucleus::CigarOp> norm_cigar(read.alignment.cigar.begin(),
                                           read.alignment.cigar.end());
  int read_shift = 0;
  allele_counts->NormalizeCigar(read.aligned_sequence, interval_offset,
                                norm_cigar, read_shift);
  EXPECT_EQ(read_shift, 0);
  EXPECT_THAT(norm_cigar, UnorderedPointwise(EqualsCigar(), expected_cigar));
}

// Exercises the resume point of NormalizeCigar: the second pass resumes two
// ops before the shifted indel, and the shifted indel merges into the op at
// that resume index itself.
TEST_F(AlleleCounterTest, NormalizeCigarShiftedDelMergesIntoResumeOp) {
  int kNum = 1;
  std::vector<ContigInfo> contigs(kNum);
  std::vector<ReferenceSequence> seqs(kNum);

  // "CC" followed by 7 copies of the AGAT repeat unit.
  CreateTestSeq("chr1", 0, 0, 30, "CCAGATAGATAGATAGATAGATAGATAGAT", &contigs,
                &seqs);
  std::unique_ptr<nucleus::InMemoryFastaReader> ref = std::move(
      nucleus::InMemoryFastaReader::Create(contigs, seqs).ValueOrDie());

  std::unique_ptr<AlleleCounter> allele_counts =
      MakeCounter(ref.get(), "chr1", 0, 30);

  // Two non left-aligned 4 bp deletions of one repeat unit each.
  // Ref:  CCAGAT AGAT AGATAGATAGATA GATA GAT
  // Read: CCAGAT ____ AGATAGATAGATA ____ GAT
  int interval_offset = 0;
  auto read = MakeRead("chr1", interval_offset, "CCAGATAGATAGATAGATAGAT",
                       {"6M", "4D", "13M", "4D", "3M"});

  // Pass 1 shifts the first 4D to the left (6M -> 2M). Pass 2 shifts the
  // second 4D all the way through the 13M (17M after pass 1) so that it merges
  // with the first 4D, which sits at the resume index start_idx = 1.
  std::vector<nucleus::CigarOp> expected_cigar =
      deepvariant_MakeCigar({"2M", "8D", "20M"});

  std::vector<nucleus::CigarOp> norm_cigar(read.alignment.cigar.begin(),
                                           read.alignment.cigar.end());
  int read_shift = 0;
  allele_counts->NormalizeCigar(read.aligned_sequence, interval_offset,
                                norm_cigar, read_shift);
  EXPECT_EQ(read_shift, 0);
  EXPECT_THAT(norm_cigar, UnorderedPointwise(EqualsCigar(), expected_cigar));
}

// Verifies that NormalizeCigar terminates immediately (instead of spinning
// 100,000 iterations) when an insertion reaches a leading soft clip or an
// adjacent deletion on a read with many CIGAR operations.
TEST_F(AlleleCounterTest, NormalizeCigarTerminatesWithoutSpinOnNoOpShift) {
  int kNum = 1;
  std::vector<ContigInfo> contigs(kNum);
  std::vector<ReferenceSequence> seqs(kNum);

  std::string ref_bases = "ATGTTCCTTCCTTCCTTCCTTCCTTCCTTCCACT";
  for (int i = 0; i < 500; ++i) {
    ref_bases += "ACGT";
  }
  CreateTestSeq("chr1", 0, 0, ref_bases.size(), ref_bases, &contigs, &seqs);
  std::unique_ptr<nucleus::InMemoryFastaReader> ref = std::move(
      nucleus::InMemoryFastaReader::Create(contigs, seqs).ValueOrDie());

  std::unique_ptr<AlleleCounter> allele_counts =
      MakeCounter(ref.get(), "chr1", 0, ref_bases.size());

  std::string read_bases = "GGGTCCTTCCTTCCTTCCTTCCTTCCTTCCTTCCACT";
  std::vector<std::string> cigar_ops = {"3S", "4M", "4I", "26M"};
  for (int i = 0; i < 500; ++i) {
    read_bases += "ACGT";
    cigar_ops.push_back("1=");
    cigar_ops.push_back("1X");
    cigar_ops.push_back("2=");
  }
  auto read = MakeRead("chr1", 8, read_bases, cigar_ops);
  int read_shift = 0;
  std::unique_ptr<std::vector<nucleus::CigarOp>> norm_cigar;
  // Calling NormalizeAndAddPython 20 times on a 1,500-op CIGAR would take >3
  // billion operations if the 100,000-iteration spin bug were present; with the
  // fix it finishes in milliseconds.
  for (int iter = 0; iter < 20; ++iter) {
    read_shift = 0;
    norm_cigar =
        allele_counts->NormalizeAndAddPython(read, "sample_id", &read_shift);
    ASSERT_NE(norm_cigar, nullptr);
  }
  EXPECT_EQ(read_shift, 0);
  ASSERT_EQ(norm_cigar->size(), 3);
  EXPECT_EQ((*norm_cigar)[0].operation, CigarOpType::CLIP_SOFT);
  EXPECT_EQ((*norm_cigar)[0].operation_length, 3);
  EXPECT_EQ((*norm_cigar)[1].operation, CigarOpType::INSERT);
  EXPECT_EQ((*norm_cigar)[1].operation_length, 4);
  EXPECT_EQ((*norm_cigar)[2].operation, CigarOpType::ALIGNMENT_MATCH);
  EXPECT_EQ((*norm_cigar)[2].operation_length, 2030);
}

// Verifies that NormalizeCigar shifts multiple isolated homopolymer indels
// flanked by matches in a single pass and stops scanning once
// cur_interval_offset exceeds ref_bases_.size().
TEST_F(AlleleCounterTest, NormalizeCigarMultipleHomopolymerIndelsFastPath) {
  int kNum = 1;
  std::vector<ContigInfo> contigs(kNum);
  std::vector<ReferenceSequence> seqs(kNum);

  // Two homopolymers ("GGGGGG") separated by non-repeating bases, followed by
  // sequence beyond the AlleleCounter interval.
  std::string ref_bases = "ACGTGGGGGGACGTGGGGGGACGTACGT";
  CreateTestSeq("chr1", 0, 0, ref_bases.size(), ref_bases, &contigs, &seqs);
  std::unique_ptr<nucleus::InMemoryFastaReader> ref = std::move(
      nucleus::InMemoryFastaReader::Create(contigs, seqs).ValueOrDie());

  // Counter interval covers the first 24 bases (both homopolymers).
  std::unique_ptr<AlleleCounter> allele_counts =
      MakeCounter(ref.get(), "chr1", 0, 24);

  // Read has a non-left-aligned 1I in the first G-homopolymer and a
  // non-left-aligned 1D in the second G-homopolymer, plus bases extending past
  // the 24 bp interval.
  auto read = MakeRead("chr1", 0, "ACGTGGGGGGGACGTGGGGGACGTACGT",
                       {"8M", "1I", "9M", "1D", "10M"});

  int read_shift = 0;
  std::unique_ptr<std::vector<nucleus::CigarOp>> norm_cigar =
      allele_counts->NormalizeAndAddPython(read, "sample_id", &read_shift);
  ASSERT_NE(norm_cigar, nullptr);
  EXPECT_EQ(read_shift, 0);

  std::vector<nucleus::CigarOp> expected_cigar =
      deepvariant_MakeCigar({"4M", "1I", "10M", "1D", "13M"});
  EXPECT_THAT(*norm_cigar, UnorderedPointwise(EqualsCigar(), expected_cigar));
}

TEST_F(AlleleCounterTest, TrackRefReadsCandidateBitmapAndInteriorFastPath) {
  // Reference on chr1 [start_, start_ + 5) is "TCCGT".
  nucleus::RangeStruct range{chr_, start_, start_ + 5};
  AlleleCounterOptions options;
  options.set_track_ref_reads(true);
  options.mutable_read_requirements()->set_min_base_quality(10);
  // Include out-of-range positions on both sides; only `start_ + 2` is inside
  // the interval.
  std::vector<int> candidate_positions = {static_cast<int>(start_ - 1),
                                          static_cast<int>(start_ + 2),
                                          static_cast<int>(start_ + 10)};
  AlleleCounter counter(ref_.get(), range, candidate_positions, options);

  // All-reference 5M read, a read with an insertion after position 1, and a
  // read starting at position 3 and extending past the interval end (whose
  // overlapping bases are all non-candidate interior ref matches).
  Read ref_read = MakeRead(chr_, start_, "TCCGT", {"5M"});
  ref_read.fragment_name = "ref_frag";
  // Set base 0 to low quality (< 10): under keep_legacy_behavior=false,
  // interior low-quality ref bases must not increment
  // ref_supporting_read_count.
  ref_read.aligned_quality[0] = 5;
  counter.Add(ref_read, "sample_id");

  Read ins_read = MakeRead(chr_, start_, "TCACGT", {"2M", "1I", "3M"});
  ins_read.fragment_name = "ins_frag";
  counter.Add(ins_read, "sample_id");

  // Read starting at start_ + 3 extending beyond range.end leaves `to_add`
  // completely empty because all overlapping bases are interior ref matches.
  Read overhang_read = MakeRead(chr_, start_ + 3, "GTTCC", {"5M"});
  overhang_read.fragment_name = "overhang_frag";
  counter.Add(overhang_read, "sample_id");

  const std::vector<AlleleCount>& counts = counter.Counts();
  ASSERT_THAT(counts, SizeIs(5));

  // Position 0: ins_read counts (1), ref_read is skipped as low quality;
  // read_alleles and sample_alleles stay empty for non-candidate ref sites.
  EXPECT_EQ(counts[0].ref_supporting_read_count(), 1);
  EXPECT_THAT(counts[0].read_alleles(), IsEmpty());
  EXPECT_THAT(counts[0].sample_alleles(), IsEmpty());

  // Position 1: 1 ref read and 1 insertion ("CA") superseding the 2nd match
  // base of `ins_read`, keyed under deferred ReadKey and `sample_id`.
  EXPECT_EQ(counts[1].ref_supporting_read_count(), 1);
  EXPECT_THAT(counts[1].read_alleles(), SizeIs(1));
  ASSERT_EQ(counts[1].read_alleles().count("ins_frag/0"), 1);
  EXPECT_EQ(counts[1].read_alleles().at("ins_frag/0").bases(), "CA");
  ASSERT_EQ(counts[1].sample_alleles().count("sample_id"), 1);
  EXPECT_THAT(counts[1].sample_alleles().at("sample_id").alleles(), SizeIs(1));

  // Candidate position 2 tracks reference reads in `read_alleles` and
  // `sample_alleles` for both `ref_read` and `ins_read`.
  EXPECT_EQ(counts[2].ref_supporting_read_count(), 2);
  EXPECT_THAT(counts[2].read_alleles(), SizeIs(2));
  EXPECT_EQ(counts[2].read_alleles().count("ref_frag/0"), 1);
  EXPECT_EQ(counts[2].read_alleles().count("ins_frag/0"), 1);
  ASSERT_EQ(counts[2].sample_alleles().count("sample_id"), 1);
  EXPECT_THAT(counts[2].sample_alleles().at("sample_id").alleles(), SizeIs(2));

  // Position 3: non-candidate interior match base across all 3 reads.
  EXPECT_EQ(counts[3].ref_supporting_read_count(), 3);
  EXPECT_THAT(counts[3].read_alleles(), IsEmpty());
  EXPECT_THAT(counts[3].sample_alleles(), IsEmpty());

  // Position 4: trailing match base for ref_read and ins_read, plus interior
  // match base for overhang_read -> 3 ref reads, no read_alleles entries.
  EXPECT_EQ(counts[4].ref_supporting_read_count(), 3);
  EXPECT_THAT(counts[4].read_alleles(), IsEmpty());
  EXPECT_THAT(counts[4].sample_alleles(), IsEmpty());
}

TEST_F(AlleleCounterTest, FastPathDisabledWhenTrackRefReadsOffOrLegacyQuality) {
  // Reference on chr1 [start_, start_ + 5) is "TCCGT".
  nucleus::RangeStruct range{chr_, start_, start_ + 5};
  AlleleCounterOptions options;
  options.set_track_ref_reads(false);
  options.set_keep_legacy_behavior(true);
  options.mutable_read_requirements()->set_min_base_quality(10);
  // Even with candidate positions provided, `track_ref_reads=false` skips
  // populating `read_alleles` for reference matches.
  std::vector<int> candidate_positions = {static_cast<int>(start_ + 1),
                                          static_cast<int>(start_ + 2)};
  AlleleCounter counter(ref_.get(), range, candidate_positions, options);

  // Base 0 low-quality ref (skipped under keep_legacy_behavior=true),
  // base 1 high-quality candidate ref, base 2 non-canonical 'N' (skipped),
  // base 3 low-quality substitution 'A' (skipped under legacy), base 4 ref.
  Read read = MakeRead(chr_, start_, "TCNAT", {"5M"});
  read.fragment_name = "legacy_frag";
  read.aligned_quality[0] = 5;
  read.aligned_quality[3] = 5;
  counter.Add(read, "sample_id");

  const std::vector<AlleleCount>& counts = counter.Counts();
  ASSERT_THAT(counts, SizeIs(5));
  EXPECT_EQ(counts[0].ref_supporting_read_count(), 0);
  EXPECT_EQ(counts[1].ref_supporting_read_count(), 1);
  EXPECT_THAT(counts[1].read_alleles(), IsEmpty());
  EXPECT_EQ(counts[2].ref_supporting_read_count(), 0);
  EXPECT_THAT(counts[2].read_alleles(), IsEmpty());
  EXPECT_EQ(counts[3].ref_supporting_read_count(), 0);
  EXPECT_THAT(counts[3].read_alleles(), IsEmpty());
  EXPECT_EQ(counts[4].ref_supporting_read_count(), 1);
  EXPECT_THAT(counts[4].read_alleles(), IsEmpty());
}

TEST_F(AlleleCounterTest, FastPathPreservesMethylationPhasingAndModLevels) {
  // Reference on chr1 [start_, start_ + 4) is "TCCG".
  nucleus::RangeStruct range{chr_, start_, start_ + 4};
  const std::vector<uint8_t> mod_levels = {0, 200, 100, 250};

  // Case 1: `enable_methylation_aware_phasing=true` (with
  // `enable_methylation_calling=false` and `track_ref_reads=false`) disables
  // the interior ref fast path and records methylation metadata on ref alleles.
  AlleleCounterOptions phasing_options;
  phasing_options.set_enable_methylation_aware_phasing(true);
  phasing_options.set_enable_methylation_calling(false);
  phasing_options.set_track_ref_reads(false);
  phasing_options.set_methylation_calling_threshold(0.5);
  AlleleCounter phasing_counter(ref_.get(), range, /*candidate_positions=*/{},
                                phasing_options);

  Read meth_ref_read = MakeRead(chr_, start_, "TCCG", {"4M"});
  meth_ref_read.fragment_name = "meth_ref";
  meth_ref_read.base_modifications[nucleus::k5mC].assign(mod_levels.begin(),
                                                         mod_levels.end());
  phasing_counter.Add(meth_ref_read, "sample_id");

  const std::vector<AlleleCount>& phasing_counts = phasing_counter.Counts();
  ASSERT_THAT(phasing_counts, SizeIs(4));
  // Interior non-candidate ref base 1 (level 200/255 > 0.5) is recorded as
  // methylated; base 2 (100/255 < 0.5) is recorded as unmethylated.
  ASSERT_EQ(phasing_counts[1].read_alleles().count("meth_ref/0"), 1);
  EXPECT_TRUE(
      phasing_counts[1].read_alleles().at("meth_ref/0").is_methylated());
  EXPECT_EQ(
      phasing_counts[1].read_alleles().at("meth_ref/0").methylation_level(),
      200);
  ASSERT_EQ(phasing_counts[2].read_alleles().count("meth_ref/0"), 1);
  EXPECT_FALSE(
      phasing_counts[2].read_alleles().at("meth_ref/0").is_methylated());
  EXPECT_EQ(
      phasing_counts[2].read_alleles().at("meth_ref/0").methylation_level(),
      100);

  // Case 2: `base_modifications` present while methylation tracking is
  // disabled: slow-path alleles (substitution at base 1) still record raw
  // `methylation_level` with `is_methylated=false`, while interior
  // non-candidate ref bases (base 0, base 2) take the fast path.
  AlleleCounterOptions no_meth_options;
  no_meth_options.set_enable_methylation_aware_phasing(false);
  no_meth_options.set_enable_methylation_calling(false);
  AlleleCounter no_meth_counter(ref_.get(), range, /*candidate_positions=*/{},
                                no_meth_options);

  Read mod_sub_read = MakeRead(chr_, start_, "TACG", {"4M"});
  mod_sub_read.fragment_name = "mod_sub";
  mod_sub_read.base_modifications[nucleus::k5mC].assign(mod_levels.begin(),
                                                        mod_levels.end());
  no_meth_counter.Add(mod_sub_read, "sample_id");

  const std::vector<AlleleCount>& no_meth_counts = no_meth_counter.Counts();
  ASSERT_THAT(no_meth_counts, SizeIs(4));
  EXPECT_EQ(no_meth_counts[0].ref_supporting_read_count(), 1);
  EXPECT_THAT(no_meth_counts[0].read_alleles(), IsEmpty());
  ASSERT_EQ(no_meth_counts[1].read_alleles().count("mod_sub/0"), 1);
  const Allele& sub_allele = no_meth_counts[1].read_alleles().at("mod_sub/0");
  EXPECT_EQ(sub_allele.type(), AlleleType::SUBSTITUTION);
  EXPECT_FALSE(sub_allele.is_methylated());
  EXPECT_EQ(sub_allele.methylation_level(), 200);
}

}  // namespace deepvariant
}  // namespace genomics
}  // namespace learning
