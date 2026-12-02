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

#include "deepvariant/direct_phasing.h"

#include <sys/types.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <sstream>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

#include "deepvariant/deep_variant_call_struct.h"
#include "deepvariant/protos/deepvariant.pb.h"
#include "deepvariant/testing_utils.h"
#include <gmock/gmock.h>
#include <gmock/gmock-matchers.h>
#include <gmock/gmock-more-matchers.h>

#include "tensorflow/core/platform/test.h"
#include "absl/container/flat_hash_map.h"
#include "absl/log/log.h"
#include "absl/strings/str_cat.h"
#include "absl/types/span.h"
#include "third_party/nucleus/core/statusor.h"
#include "third_party/nucleus/io/read_struct.h"
#include "third_party/nucleus/io/variant_struct.h"

namespace learning {
namespace genomics {
namespace deepvariant {

using ::testing::ElementsAreArray;
using ::testing::UnorderedElementsAreArray;
using AlleleSupportMap =
    absl::flat_hash_map<std::string, std::vector<std::string>>;
using RefSupport = std::vector<std::string>;

namespace {
DirectPhasing CreateDefaultDirectPhasing() {
  DirectPhasingOptions options;
  options.set_min_alleles_to_phase(2);
  return DirectPhasing(options);
}
}  // namespace

DeepVariantCallStruct MakeCandidate(
    int64_t start, int64_t end,
    const AlleleSupportMap& allele_support = AlleleSupportMap(),
    const RefSupport& ref_support = RefSupport()) {
  DeepVariantCallStruct candidate;
  candidate.variant.start = start;
  candidate.variant.end = end;
  candidate.variant.reference_bases = std::string(end - start, 'A');
  if (!allele_support.empty()) {
    for (const auto& one_allele_support : allele_support) {
      if (one_allele_support.first != "UNCALLED_ALLELE") {
        candidate.variant.alternate_bases.push_back(one_allele_support.first);
      }
      auto& support_infos =
          candidate.allele_support_ext[one_allele_support.first];
      for (const auto& read_name : one_allele_support.second) {
        ReadSupportStruct read_info;
        read_info.read_name = read_name;
        read_info.is_low_quality = false;
        support_infos.push_back(read_info);
      }
    }
    std::sort(candidate.variant.alternate_bases.begin(),
              candidate.variant.alternate_bases.end());
  }
  if (!ref_support.empty()) {
    for (const auto& ref_support_read : ref_support) {
      ReadSupportStruct read_info;
      read_info.read_name = ref_support_read;
      read_info.is_low_quality = false;
      candidate.ref_support_ext.push_back(read_info);
    }
  }
  return candidate;
}

TEST(DirectPhasingTest, TestAlleleTypeFromCandidateSubstitution) {
  EXPECT_EQ(AlleleType::SUBSTITUTION,
            AlleleTypeFromCandidate("CC", MakeCandidate(100, 102)));
}

TEST(DirectPhasingTest, TestAlleleTypeFromCandidateDeletion) {
  EXPECT_EQ(AlleleType::DELETION,
            AlleleTypeFromCandidate("C", MakeCandidate(100, 102)));
}

TEST(DirectPhasingTest, TestAlleleTypeFromCandidateInsertion) {
  EXPECT_EQ(AlleleType::INSERTION,
            AlleleTypeFromCandidate("CCC", MakeCandidate(100, 101)));
}

TEST(DirectPhasingTest, TestAlleleTypeFromCandidateOneBaseSubstitution) {
  EXPECT_EQ(AlleleType::SUBSTITUTION,
            AlleleTypeFromCandidate("A", MakeCandidate(100, 101)));
}

TEST(DirectPhasingTest, TestNumOfIndelAlleles2Sub1Indel) {
  EXPECT_EQ(1,
    NumOfIndelAlleles(MakeCandidate(100, 101, {
      {"A", {"read1", "read2", "read3"}},  // SUB allele
      {"C", {"read4", "read5"}},          // SUB allele
      {"CC", {"read6", "read7"}}}         // INDEL allele
      )));
}

TEST(DirectPhasingTest, TestNumOfIndelAllelesUncalledPresent) {
  EXPECT_EQ(2,
    NumOfIndelAlleles(MakeCandidate(100, 103, {
      {"UNCALLED_ALLELE", {"read1", "read2", "read3"}},  // Uncalled allele
      {"C", {"read4", "read5"}},          // DEL allele
      {"CCCC", {"read6", "read7"}}}         // INS allele
      )));
}

TEST(DirectPhasingTest, TestSubstitutionAllelesDepth2SubAlleles) {
  EXPECT_EQ(5,
    SubstitutionAllelesDepth(MakeCandidate(100, 101, {
      {"A", {"read1", "read2", "read3"}},  // SUB allele
      {"C", {"read4", "read5"}},          // SUB allele
      {"CC", {"read6", "read7"}}}         // INDEL allele
      )));
}

TEST(DirectPhasingTest, TestSubstitutionAllelesDepth1UncalledAnd2Indels) {
  EXPECT_EQ(0,
    SubstitutionAllelesDepth(MakeCandidate(100, 103, {
      {"UNCALLED_ALLELE", {"read1", "read2", "read3"}},  // Uncalled allele
      {"C", {"read4", "read5"}},          // DEL allele
      {"CCCC", {"read6", "read7"}}}         // INS allele
      )));
}

void PopulateReadSupportInfo(
    absl::Span<const std::pair<std::string, bool>> read_supports,
    std::vector<ReadSupportStruct>& read_support_structs) {
  for (const auto& read_support : read_supports) {
    ReadSupportStruct read_info;
    read_info.read_name = read_support.first;
    read_info.is_low_quality = read_support.second;
    read_support_structs.push_back(read_info);
  }
}

TEST(DirectPhasingTest, ReadSupportFromStructSimple) {
  std::vector<ReadSupportInfo> expected_read_support_infos{
      {1, false},
      {2, false},
  };
  DirectPhasing direct_phasing = CreateDefaultDirectPhasing();
  std::vector<ReadSupportStruct> read_support_structs;
  PopulateReadSupportInfo({{"read1", false}, {"read2", false}},
                          read_support_structs);

  direct_phasing.read_to_index_ = {
      {"read1", 1}, {"read2", 2}, {"read3", 3}, {"read4", 4}, {"read5", 5}};

  EXPECT_THAT(direct_phasing.ReadSupportFromStruct(read_support_structs),
              UnorderedElementsAreArray(expected_read_support_infos));
}

TEST(DirectPhasingTest, ReadSupportFromStructLQReads) {
  std::vector<ReadSupportInfo> expected_read_support_infos{
      {1, false},
      {2, false},
  };
  DirectPhasing direct_phasing = CreateDefaultDirectPhasing();
  std::vector<ReadSupportStruct> read_support_structs;
  PopulateReadSupportInfo({{"read1", false}, {"read2", false}, {"read3", true}},
                          read_support_structs);

  direct_phasing.read_to_index_ = {
      {"read1", 1}, {"read2", 2}, {"read3", 3}, {"read4", 4}, {"read5", 5}};

  EXPECT_THAT(direct_phasing.ReadSupportFromStruct(read_support_structs),
              UnorderedElementsAreArray(expected_read_support_infos));
}

// Creates test reads.
// Only read names are used in tests. All other read fields do not affect the
// logic of tests.
std::vector<const nucleus::ReadStruct*> CreateTestReads(int num_of_reads) {
  std::vector<const nucleus::ReadStruct*> reads_out;
  for (int i = 1; i <= num_of_reads; i++) {
    reads_out.push_back(
        new nucleus::ReadStruct(learning::genomics::deepvariant::MakeRead(
            "chr1", 89 + i, "ACGTTGACTTGC", {"12M"},
            absl::StrCat("read", std::to_string(i)))));
  }
  return reads_out;
}

std::vector<const DeepVariantCallStruct*> CandidatePtrs(
    absl::Span<const DeepVariantCallStruct> candidates) {
  std::vector<const DeepVariantCallStruct*> ptrs;
  ptrs.reserve(candidates.size());
  for (const auto& c : candidates) {
    ptrs.push_back(&c);
  }
  return ptrs;
}

TEST(DirectPhasingTest, BuildGraphSimple) {
  DirectPhasing direct_phasing = CreateDefaultDirectPhasing();

  // Create test candidates.
  std::vector<DeepVariantCallStruct> candidates = {
      MakeCandidate(100, 101,
                    {{"A", {"read1/0", "read2/0", "read3/0"}},  // SUB allele
                     {"C", {"read4/0", "read5/0", "read6/0"}}}  // SUB allele
                    ),
      MakeCandidate(105, 106, {{"C", {"read1/0", "read2/0", "read3/0"}}},
                    {"read4/0", "read5/0", "read6/0"}),
      MakeCandidate(110, 111,
                    {{"T", {"read1/0", "read2/0", "read3/0"}},  // SUB allele
                     {"G", {"read4/0", "read5/0"}}}             // SUB allele
                    )};

  std::vector<const nucleus::ReadStruct*> reads = CreateTestReads(6);

  // Manually define an expected vertices.
  std::vector<AlleleInfo> expected_vertices_list = {
      AlleleInfo{.type = AlleleType::SUBSTITUTION,
                 .position = 100,
                 .bases = "A",
                 .read_support = {{0, false}, {1, false}, {2, false}}},
      AlleleInfo{.type = AlleleType::SUBSTITUTION,
                 .position = 100,
                 .bases = "C",
                 .read_support = {{3, false}, {4, false}, {5, false}}},
      AlleleInfo{.type = AlleleType::SUBSTITUTION,
                 .position = 105,
                 .bases = "C",
                 .read_support = {{0, false}, {1, false}, {2, false}}},
      AlleleInfo{.type = AlleleType::REFERENCE,
                 .position = 105,
                 .bases = "REF",
                 .read_support = {{3, false}, {4, false}, {5, false}}},
      AlleleInfo{.type = AlleleType::SUBSTITUTION,
                 .position = 110,
                 .bases = "T",
                 .read_support = {{0, false}, {1, false}, {2, false}}},
      AlleleInfo{.type = AlleleType::SUBSTITUTION,
                 .position = 110,
                 .bases = "G",
                 .read_support = {{3, false}, {4, false}}}};

  // Manually define expected edges.
  std::vector<std::pair<AlleleInfo, AlleleInfo>> expected_edges_list = {
      {expected_vertices_list[0], expected_vertices_list[2]},
      {expected_vertices_list[1], expected_vertices_list[3]},
      {expected_vertices_list[2], expected_vertices_list[4]},
      {expected_vertices_list[3], expected_vertices_list[5]},
  };

  direct_phasing.Build(CandidatePtrs(candidates), reads);

  // Populate a list of edges that can be used by test comparator.
  std::vector<std::pair<AlleleInfo, AlleleInfo>> graph_edges;
  DirectPhasing::EdgeIterator ei, eend;
  std::tie(ei, eend) = boost::edges(direct_phasing.graph_);
  for (; ei != eend; ei++) {
    graph_edges.push_back(
        std::pair(direct_phasing.graph_[ei->m_source].allele_info,
                  direct_phasing.graph_[ei->m_target].allele_info));
    // gtest comparator does not output per field differences. If test fails
    // it is easier to debug if edges are printed here.
    LOG(WARNING) << "Edge: "
        << direct_phasing.graph_[ei->m_source].allele_info.position << " "
        << direct_phasing.graph_[ei->m_source].allele_info.bases << "-"
        << direct_phasing.graph_[ei->m_target].allele_info.position << " "
        << direct_phasing.graph_[ei->m_target].allele_info.bases;
  }
  std::vector<AlleleInfo> graph_vertices;
  DirectPhasing::VertexIterator vi, vend;
  std::tie(vi, vend) = boost::vertices(direct_phasing.graph_);
  for (; vi != vend; ++vi) {
    // gtest comparator does not output per field differences. If test fails
    // it is easier to debug if vertices are printed here.
    std::ostringstream ss;
    for (auto read_info :
             direct_phasing.graph_[*vi].allele_info.read_support) {
      ss << read_info.read_index << ",";
    }
    LOG(WARNING) << "Vertex: "
        << direct_phasing.graph_[*vi].allele_info.position << " "
        << direct_phasing.graph_[*vi].allele_info.bases << " "
        << ss.str();
    graph_vertices.push_back(direct_phasing.graph_[*vi].allele_info);
    // gtest comparator does not output per field differences. If test fails
    // it is easier to debug if edges are printed here.
  }

  EXPECT_THAT(graph_vertices, UnorderedElementsAreArray(
      expected_vertices_list));
  EXPECT_THAT(graph_edges, UnorderedElementsAreArray(expected_edges_list));

  // Release memory.
  for (auto read : reads) {
    delete read;
  }
}

DirectPhasing::VertexIterator FindVertex(const DirectPhasing::BoostGraph& graph,
                                         const AlleleInfo& ai) {
  DirectPhasing::VertexIterator vi, vi_end;
  for (std::tie(vi, vi_end) = vertices(graph); vi != vi_end; ++vi) {
    if (graph[*vi].allele_info.position == ai.position &&
        graph[*vi].allele_info.bases == ai.bases)
      return vi;
  }
  return vi_end;
}

bool operator==(const DirectPhasing::Score& score1,
                const DirectPhasing::Score& score2) {
  return score1.score == score2.score &&
         std::equal(std::begin(score1.from), std::end(score1.from),
                    std::begin(score2.from)) &&
         std::equal(std::begin(score1.read_support),
                    std::end(score1.read_support),
                    std::begin(score2.read_support));
}

TEST(DirectPhasingTest, CalculateScoreFirstIteration) {
  DirectPhasing direct_phasing = CreateDefaultDirectPhasing();

  // Create test candidates.
  std::vector<DeepVariantCallStruct> candidates = {
      MakeCandidate(100, 101,
                    {{"A", {"read1/0", "read2/0", "read3/0"}},  // SUB allele
                     {"C", {"read4/0", "read5/0"}}}             // SUB allele
                    ),
      MakeCandidate(105, 106,
                    {{"C", {"read1/0", "read2/0", "read4/0", "read5/0"}}},
                    {"read6/0", "read7/0", "read8/0"}),
      MakeCandidate(110, 111,
                    {{"T", {"read1/0", "read2/0", "read3/0"}},  // SUB allele
                     {"G", {"read4/0", "read5/0"}}}             // SUB allele
                    )};

  std::vector<const nucleus::ReadStruct*> reads = CreateTestReads(8);

  direct_phasing.Build(CandidatePtrs(candidates), reads);
  DirectPhasing::Vertex v_100_a = *FindVertex(
      direct_phasing.graph_, {AlleleType::SUBSTITUTION, 100, "A", {}});
  DirectPhasing::Vertex v_100_c = *FindVertex(
      direct_phasing.graph_, {AlleleType::SUBSTITUTION, 100, "C", {}});
  DirectPhasing::Vertex v_105_c = *FindVertex(
      direct_phasing.graph_, {AlleleType::SUBSTITUTION, 105, "C", {}});
  direct_phasing.UpdateStartingScore({v_100_a, v_100_c});
  DirectPhasing::Edge edge1, edge2;
  bool found = false;
  tie(edge1, found) = boost::edge(v_100_a, v_105_c, direct_phasing.graph_);
  EXPECT_TRUE(found);
  tie(edge2, found) = boost::edge(v_100_c, v_105_c, direct_phasing.graph_);
  EXPECT_TRUE(found);

  DirectPhasing::Score calculated_score =
      direct_phasing.CalculateScore(edge1, edge2);
  EXPECT_EQ(calculated_score,
            (DirectPhasing::Score{.score = 5 + 4,
                                  .from = {v_100_a, v_100_c},
                                  .read_support = {{0, 1}, {3, 4}}}));

  // Release memory.
  for (auto read : reads) {
    delete read;
  }
}

TEST(DirectPhasingTest, CalculateScoreWithPreviousScore) {
  DirectPhasing direct_phasing = CreateDefaultDirectPhasing();

  // Create test candidates.
  std::vector<DeepVariantCallStruct> candidates = {
      MakeCandidate(100, 101,
                    {{"A", {"read1/0", "read2/0", "read3/0"}},  // SUB allele
                     {"C", {"read4/0", "read5/0"}}}             // SUB allele
                    ),
      MakeCandidate(105, 106,
                    {{"C", {"read1/0", "read2/0", "read4/0", "read5/0"}}},
                    {"read6/0", "read7/0", "read8/0"}),
      MakeCandidate(110, 111,
                    {{"T", {"read1/0", "read2/0", "read3/0"}},  // SUB allele
                     {"G", {"read4/0", "read5/0"}}}             // SUB allele
                    )};

  std::vector<const nucleus::ReadStruct*> reads = CreateTestReads(8);

  // Build graph
  direct_phasing.Build(CandidatePtrs(candidates), reads);

  // Find all vertices.
  DirectPhasing::Vertex v_100_a = *FindVertex(
      direct_phasing.graph_, {AlleleType::SUBSTITUTION, 100, "A", {}});
  DirectPhasing::Vertex v_100_c = *FindVertex(
      direct_phasing.graph_, {AlleleType::SUBSTITUTION, 100, "C", {}});
  DirectPhasing::Vertex v_105_c = *FindVertex(
      direct_phasing.graph_, {AlleleType::SUBSTITUTION, 105, "C", {}});
  DirectPhasing::Vertex v_110_t = *FindVertex(
      direct_phasing.graph_, {AlleleType::SUBSTITUTION, 110, "T", {}});
  DirectPhasing::Vertex v_110_g = *FindVertex(
      direct_phasing.graph_, {AlleleType::SUBSTITUTION, 110, "G", {}});

  // Update starting score.
  direct_phasing.UpdateStartingScore({v_100_a, v_100_c});
  DirectPhasing::Edge edge1, edge2;
  bool found = false;

  // Update the score for {edge1, edge2}
  tie(edge1, found) = boost::edge(v_100_a, v_105_c, direct_phasing.graph_);
  EXPECT_TRUE(found);
  tie(edge2, found) = boost::edge(v_100_c, v_105_c, direct_phasing.graph_);
  EXPECT_TRUE(found);
  direct_phasing.scores_[{v_105_c, v_105_c}] = direct_phasing.CalculateScore(
      edge1, edge2);

  // Verify scores for all combinations of edge1 and edge2.
  tie(edge1, found) = boost::edge(v_105_c, v_110_t, direct_phasing.graph_);
  EXPECT_TRUE(found);
  tie(edge2, found) = boost::edge(v_105_c, v_110_g, direct_phasing.graph_);
  EXPECT_TRUE(found);

  EXPECT_EQ(direct_phasing.CalculateScore(edge1, edge1),
            (DirectPhasing::Score{.score = 5 + 4 + 2,
                                  .from = {v_105_c, v_105_c},
                                  .read_support = {{0, 1}, {}}}));
  EXPECT_EQ(direct_phasing.CalculateScore(edge2, edge2),
            (DirectPhasing::Score{.score = 5 + 4 + 2,
                                  .from = {v_105_c, v_105_c},
                                  .read_support = {{}, {3, 4}}}));
  EXPECT_EQ(direct_phasing.CalculateScore(edge1, edge2),
            (DirectPhasing::Score{.score = 5 + 4 + 4,
                                  .from = {v_105_c, v_105_c},
                                  .read_support = {{0, 1}, {3, 4}}}));
  EXPECT_EQ(direct_phasing.CalculateScore(edge2, edge1),
            (DirectPhasing::Score{.score = 5 + 4 + 0,
                                  .from = {v_105_c, v_105_c},
                                  .read_support = {{}, {}}}));

  // Release memory.
  for (auto read : reads) {
    delete read;
  }
}

TEST(DirectPhasingTest, PhaseReadSimpleTest) {
  DirectPhasing direct_phasing = CreateDefaultDirectPhasing();

  // Create test candidates.
  std::vector<DeepVariantCallStruct> candidates = {
      MakeCandidate(100, 101,
                    {{"A", {"read1/0", "read2/0", "read3/0"}},  // SUB allele
                     {"C", {"read4/0", "read5/0"}}}             // SUB allele
                    ),
      MakeCandidate(105, 106,
                    {{"C", {"read1/0", "read2/0", "read4/0", "read5/0"}}}),
      MakeCandidate(110, 111,
                    {{"T", {"read1/0", "read2/0", "read3/0"}},  // SUB allele
                     {"G", {"read4/0", "read5/0"}}}             // SUB allele
                    )};

  std::vector<const nucleus::ReadStruct*> reads = CreateTestReads(5);

  nucleus::StatusOr<std::vector<int>> phases =
      direct_phasing.PhaseReads(CandidatePtrs(candidates), reads);
  EXPECT_TRUE(phases.ok());
  EXPECT_THAT(phases.ValueOrDie(), ElementsAreArray({1, 1, 1, 2, 2}));

  // Release memory.
  for (auto read : reads) {
    delete read;
  }
}

TEST(DirectPhasingTest, PhaseReadWithErrorCorrection) {
  DirectPhasing direct_phasing = CreateDefaultDirectPhasing();

  // Create test candidates.
  // read3 supports phase 1 in the candidate at 100, but it also supports
  // phase 2 in the candidate at 110.
  std::vector<DeepVariantCallStruct> candidates = {
      MakeCandidate(100, 101,
                    {{"A", {"read1/0", "read2/0", "read3/0"}},  // SUB allele
                     {"C", {"read4/0", "read5/0"}}}             // SUB allele
                    ),
      MakeCandidate(
          105, 106,
          {{"C", {"read1/0", "read2/0", "read3/0", "read4/0", "read5/0"}}}),
      MakeCandidate(110, 111,
                    {{"T", {"read1/0", "read2/0"}},             // SUB allele
                     {"G", {"read3/0", "read4/0", "read5/0"}}}  // SUB allele
                    ),
      MakeCandidate(120, 121,
                    {{"T", {"read1/0", "read2/0", "read3/0"}},  // SUB allele
                     {"G", {"read4/0", "read5/0"}}}             // SUB allele
                    )};

  std::vector<const nucleus::ReadStruct*> reads = CreateTestReads(5);

  nucleus::StatusOr<std::vector<int>> phases =
      direct_phasing.PhaseReads(CandidatePtrs(candidates), reads);
  EXPECT_TRUE(phases.ok());
  EXPECT_THAT(phases.ValueOrDie(), ElementsAreArray({1, 1, 1, 2, 2}));

  // Release memory.
  for (auto read : reads) {
    delete read;
  }
}

TEST(DirectPhasingTest, PhaseReadChangedOrderOfAlleles) {
  DirectPhasing direct_phasing = CreateDefaultDirectPhasing();

  // Create test candidates.
  // read3 supports phase 1 in the candidate at 100, but it also supports
  // phase 2 in the candidate at 110.
  std::vector<DeepVariantCallStruct> candidates = {
      MakeCandidate(100, 101,
                    {{"A", {"read1/0", "read2/0", "read3/0"}},  // SUB allele
                     {"C", {"read4/0", "read5/0"}}}             // SUB allele
                    ),
      MakeCandidate(
          105, 106,
          {{"C", {"read1/0", "read2/0", "read3/0", "read4/0", "read5/0"}}}),
      MakeCandidate(110, 111,
                    {{"T", {"read4/0", "read5/0"}},             // SUB allele
                     {"G", {"read1/0", "read2/0", "read3/0"}}}  // SUB allele
                    ),
      MakeCandidate(120, 121,
                    {
                        {"G", {"read4/0", "read5/0"}},            // SUB allele
                        {"T", {"read1/0", "read2/0", "read3/0"}}  // SUB allele
                    })};

  std::vector<const nucleus::ReadStruct*> reads = CreateTestReads(5);

  nucleus::StatusOr<std::vector<int>> phases =
      direct_phasing.PhaseReads(CandidatePtrs(candidates), reads);
  EXPECT_TRUE(phases.ok());
  EXPECT_THAT(phases.ValueOrDie(), ElementsAreArray({1, 1, 1, 2, 2}));

  // Release memory.
  for (auto read : reads) {
    delete read;
  }
}

TEST(DirectPhasingTest, PhaseReadUnphasedRead) {
  DirectPhasing direct_phasing = CreateDefaultDirectPhasing();

  // Create test candidates.
  // read 3 overlaps one allele phase1, one allele phase 2 and pne homozygous
  // allele. Phase of read 3 has to be unassigned.
  std::vector<DeepVariantCallStruct> candidates = {
      MakeCandidate(100, 101,
                    {{"A", {"read1/0", "read2/0", "read3/0"}},  // SUB allele
                     {"C", {"read4/0", "read5/0"}}}             // SUB allele
                    ),
      MakeCandidate(
          105, 106,
          {{"C", {"read1/0", "read2/0", "read3/0", "read4/0", "read5/0"}}}),
      MakeCandidate(110, 111,
                    {{"T", {"read1/0", "read2/0"}},             // SUB allele
                     {"G", {"read4/0", "read5/0", "read3/0"}}}  // SUB allele
                    )};

  std::vector<const nucleus::ReadStruct*> reads = CreateTestReads(5);

  nucleus::StatusOr<std::vector<int>> phases =
      direct_phasing.PhaseReads(CandidatePtrs(candidates), reads);
  EXPECT_TRUE(phases.ok());
  EXPECT_THAT(phases.ValueOrDie(), ElementsAreArray({1, 1, 0, 2, 2}));

  // Release memory.
  for (auto read : reads) {
    delete read;
  }
}

TEST(DirectPhasingTest, PhaseReadBrokenPath) {
  DirectPhasing direct_phasing = CreateDefaultDirectPhasing();

  // Create test candidates.
  // No edge between A at 100 and G at 105
  // 100     105     110
  // A       G ----- T   Phase 1
  //
  // C ----- C ----- G   Phase 2
  // In this example reads 1,2,3 can be assigned any phase 1 or no phase, but
  // algorithm favors assigning phase1.
  std::vector<DeepVariantCallStruct> candidates = {
      MakeCandidate(100, 101,
                    {{"A", {"read1/0", "read2/0", "read3/0"}},  // SUB allele
                     {"C", {"read4/0", "read5/0"}}}             // SUB allele
                    ),
      MakeCandidate(
          105, 106,
          {{"C", {"read4/0", "read5/0"}}, {"G", {"read6/0", "read7/0"}}}),
      MakeCandidate(110, 111,
                    {{"T", {"read6/0", "read7/0"}},  // SUB allele
                     {"G", {"read4/0", "read5/0"}}}  // SUB allele
                    )};

  std::vector<const nucleus::ReadStruct*> reads = CreateTestReads(7);

  nucleus::StatusOr<std::vector<int>> phases =
      direct_phasing.PhaseReads(CandidatePtrs(candidates), reads);
  EXPECT_TRUE(phases.ok());
  EXPECT_THAT(phases.ValueOrDie(), ElementsAreArray({0, 0, 0, 2, 2, 1, 1}));
  DirectPhasing::Vertex v_105_g = *FindVertex(
      direct_phasing.graph_, {AlleleType::SUBSTITUTION, 105, "G", {}});
  DirectPhasing::Vertex v_105_c = *FindVertex(
      direct_phasing.graph_, {AlleleType::SUBSTITUTION, 105, "C", {}});

  EXPECT_THAT(direct_phasing.graph_[v_105_g].allele_info.read_support,
              UnorderedElementsAreArray(
      {
        ReadSupportInfo{
          .read_index = 5,
          .is_low_quality = false,
          .is_first_allele = true
        },
        ReadSupportInfo{
          .read_index = 6,
          .is_low_quality = false,
          .is_first_allele = true
        }
      }));

  EXPECT_THAT(direct_phasing.graph_[v_105_c].allele_info.read_support,
              UnorderedElementsAreArray(
      {
        ReadSupportInfo{
          .read_index = 3,
          .is_low_quality = false,
          .is_first_allele = false
        },
        ReadSupportInfo{
          .read_index = 4,
          .is_low_quality = false,
          .is_first_allele = false
        }
      }));

  // Release memory.
  for (auto read : reads) {
    delete read;
  }
}

TEST(DirectPhasingTest, PhaseReadBrokenPathNoConnection) {
  DirectPhasing direct_phasing = CreateDefaultDirectPhasing();

  // Create test candidates.
  // No edge between C at 105 and G at 110, and not edges between G at 105 and
  // C at 110. There is no connection between subragphs, so we should restart
  // phasing from position 110.
  // 100     105   110    120
  // A ---- C      G ----- T   Phase 1
  //
  // C ---- G      C ----- G   Phase 2
  // In this example reads 1,2,3 can be assigned any phase 1 or no phase, but
  // algorithm favors assigning phase1.
  std::vector<DeepVariantCallStruct> candidates = {
      MakeCandidate(100, 101,
                    {{"A", {"read1/0", "read2/0", "read3/0"}},
                     {"C", {"read4/0", "read5/0"}}}),
      MakeCandidate(105, 106,
                    {{"C", {"read1/0", "read2/0", "read3/0"}},
                     {"G", {"read4/0", "read5/0"}}}),
      MakeCandidate(
          110, 111,
          {{"C", {"read6/0", "read7/0"}}, {"G", {"read8/0", "read9/0"}}}),
      MakeCandidate(
          120, 121,
          {{"T", {"read6/0", "read7/0"}}, {"G", {"read8/0", "read9/0"}}})};

  std::vector<const nucleus::ReadStruct*> reads = CreateTestReads(9);

  nucleus::StatusOr<std::vector<int>> phases =
      direct_phasing.PhaseReads(CandidatePtrs(candidates), reads);
  EXPECT_TRUE(phases.ok());
  EXPECT_THAT(phases.ValueOrDie(),
              ElementsAreArray({1, 1, 1, 2, 2, 1, 1, 2, 2}));
  DirectPhasing::Vertex v_110_g = *FindVertex(
      direct_phasing.graph_, {AlleleType::SUBSTITUTION, 110, "G", {}});
  DirectPhasing::Vertex v_110_c = *FindVertex(
      direct_phasing.graph_, {AlleleType::SUBSTITUTION, 110, "C", {}});
  DirectPhasing::Score score_110_C_G =
      DirectPhasingPeer::FindScore(direct_phasing, v_110_c, v_110_g);

  EXPECT_EQ(score_110_C_G.score, 4);

  // Release memory.
  for (auto read : reads) {
    delete read;
  }
}

TEST(DirectPhasingTest, NotPhasablePosition) {
  DirectPhasing direct_phasing = CreateDefaultDirectPhasing();

  // Create test candidates.
  // At position 110 all possible partitions yield the same score. In this case
  // we cannot phase this position.
  // 100     105   110    120    125
  // A ---- C ---- G      T ---- A  Phase 1
  //          \ /
  //          / \
  // C ---- G ---- C      G ---- T   Phase 2
  // This test also verifies the case when a position does not have incoming and
  // outcoming edges. In that case we need to set scores to 0. The example is
  // position 110. Since phasing cannoe be done at position 110, we need to
  // restart phasing at position 110, but then there is no connection the
  // next position.
  std::vector<DeepVariantCallStruct> candidates = {
      MakeCandidate(100, 101,
                    {{"A", {"read1/0", "read2/0", "read3/0", "read10/0"}},
                     {"C", {"read4/0", "read5/0"}}}),
      MakeCandidate(
          105, 106,
          {{"C", {"read1/0", "read2/0", "read3/0", "read10/0", "read11/0"}},
           {"G", {"read4/0", "read5/0", "read12/0", "read13/0"}}}),
      MakeCandidate(
          110, 111,
          {{"C", {"read10/0", "read13/0"}}, {"G", {"read11/0", "read12/0"}}}),
      MakeCandidate(
          120, 121,
          {{"T", {"read6/0", "read7/0"}}, {"G", {"read8/0", "read9/0"}}}),
      MakeCandidate(
          125, 126,
          {{"A", {"read6/0", "read7/0"}}, {"T", {"read8/0", "read9/0"}}})};

  std::vector<const nucleus::ReadStruct*> reads = CreateTestReads(13);

  nucleus::StatusOr<std::vector<int>> phases =
      direct_phasing.PhaseReads(CandidatePtrs(candidates), reads);
  EXPECT_TRUE(phases.ok());
  // EXPECT_THAT(phases.ValueOrDie(),
  //             ElementsAreArray({1, 1, 1, 2, 2, 2, 2, 1, 1, 0, 0, 0, 0}));
  DirectPhasing::Vertex v_110_g = *FindVertex(
      direct_phasing.graph_, {AlleleType::SUBSTITUTION, 110, "G", {}});
  DirectPhasing::Vertex v_110_c = *FindVertex(
      direct_phasing.graph_, {AlleleType::SUBSTITUTION, 110, "C", {}});

  DirectPhasing::Score score_110_C_G =
      DirectPhasingPeer::FindScore(direct_phasing, v_110_c, v_110_g);
  DirectPhasing::Score score_110_C_C =
      DirectPhasingPeer::FindScore(direct_phasing, v_110_c, v_110_c);
  DirectPhasing::Score score_110_G_G =
      DirectPhasingPeer::FindScore(direct_phasing, v_110_g, v_110_g);

  // Since all scores are the same we cannot phase this position, therefore
  // scoring is reset from position 110 and initial scores are calculated for
  // position 110.
  EXPECT_EQ(score_110_C_G.score, 4);
  EXPECT_EQ(score_110_C_C.score, 2);
  EXPECT_EQ(score_110_G_G.score, 2);
  // Candidate at 110 should be unphased.
  EXPECT_EQ(direct_phasing.graph_[v_110_g].allele_info.phase, 0);
  EXPECT_EQ(direct_phasing.graph_[v_110_c].allele_info.phase, 0);

  // Release memory.
  for (auto read : reads) {
    delete read;
  }
}

TEST(DirectPhasingTest, PhaseReadFullyConnectedGraph) {
  DirectPhasing direct_phasing = CreateDefaultDirectPhasing();

  // Create test candidates.
  std::vector<DeepVariantCallStruct> candidates = {
      MakeCandidate(100, 101,
                    {{"A", {"read1/0", "read2/0", "read3/0"}},  // SUB allele
                     {"C", {"read4/0", "read5/0", "read6/0"}}}  // SUB allele
                    ),
      MakeCandidate(105, 106,
                    {{"C", {"read4/0", "read5/0", "read1/0"}},
                     {"G", {"read2/0", "read3/0", "read6/0"}}}),
      MakeCandidate(110, 111,
                    {{"T", {"read1/0", "read2/0", "read3/0"}},  // SUB allele
                     {"G", {"read4/0", "read5/0", "read6/0"}}}  // SUB allele
                    )};

  std::vector<const nucleus::ReadStruct*> reads = CreateTestReads(6);

  nucleus::StatusOr<std::vector<int>> phases =
      direct_phasing.PhaseReads(CandidatePtrs(candidates), reads);
  EXPECT_TRUE(phases.ok());
  EXPECT_THAT(phases.ValueOrDie(), ElementsAreArray({1, 1, 1, 2, 2, 2}));

  // Release memory.
  for (auto read : reads) {
    delete read;
  }
}

TEST(DirectPhasingTest, PhaseReadUnorderedInputFail) {
  DirectPhasing direct_phasing = CreateDefaultDirectPhasing();

  // Create test candidates that are not ordered by position.
  std::vector<DeepVariantCallStruct> candidates = {
      MakeCandidate(105, 106,
                    {{"C", {"read4/0", "read5/0", "read1/0"}},
                     {"G", {"read2/0", "read3/0", "read6/0"}}}),
      MakeCandidate(100, 101,
                    {{"A", {"read1/0", "read2/0", "read3/0"}},  // SUB allele
                     {"C", {"read4/0", "read5/0", "read6/0"}}}  // SUB allele
                    ),
      MakeCandidate(110, 111,
                    {{"T", {"read1/0", "read2/0", "read3/0"}},  // SUB allele
                     {"G", {"read4/0", "read5/0", "read6/0"}}}  // SUB allele
                    )};

  std::vector<const nucleus::ReadStruct*> reads = CreateTestReads(6);

  EXPECT_DEATH(direct_phasing.PhaseReads(CandidatePtrs(candidates), reads), "");

  // Release memory.
  for (auto read : reads) {
    delete read;
  }
}

TEST(DirectPhasingTest, PhaseReadCandidateOutOfOrderInTheMiddle) {
  DirectPhasing direct_phasing = CreateDefaultDirectPhasing();

  // Create test candidates that are not ordered by position.
  std::vector<DeepVariantCallStruct> candidates = {
      MakeCandidate(100, 101,
                    {{"A", {"read1/0", "read2/0", "read3/0"}},  // SUB allele
                     {"C", {"read4/0", "read5/0", "read6/0"}}}  // SUB allele
                    ),
      MakeCandidate(105, 106,
                    {{"C", {"read4/0", "read5/0", "read1/0"}},
                     {"G", {"read2/0", "read3/0", "read6/0"}}}),
      MakeCandidate(104, 105,
                    {{"T", {"read1/0", "read2/0", "read3/0"}},  // SUB allele
                     {"G", {"read4/0", "read5/0", "read6/0"}}}  // SUB allele
                    ),
      MakeCandidate(110, 111,
                    {{"T", {"read1/0", "read2/0", "read3/0"}},  // SUB allele
                     {"G", {"read4/0", "read5/0", "read6/0"}}}  // SUB allele
                    )};

  std::vector<const nucleus::ReadStruct*> reads = CreateTestReads(6);

  EXPECT_DEATH(direct_phasing.PhaseReads(CandidatePtrs(candidates), reads), "");

  // Release memory.
  for (auto read : reads) {
    delete read;
  }
}

TEST(DirectPhasingTest, PhaseReadTwoBlocksWithScoreTie) {
  DirectPhasing direct_phasing = CreateDefaultDirectPhasing();

  // This test creates two separate phasing blocks. The score for the start of
  // the first block (pos 110) is the same as the score of the second block
  // (pos 120). This exposed a bug where the score tie would cause the phasing
  // of the first block to be incorrectly terminated.
  std::vector<DeepVariantCallStruct> candidates = {
      // Block A
      MakeCandidate(
          100, 101,
          {{"A", {"read1/0", "read2/0"}}, {"C", {"read3/0", "read4/0"}}}),
      MakeCandidate(
          110, 111,
          {{"G", {"read1/0", "read2/0"}}, {"T", {"read3/0", "read4/0"}}}),
      // Block B (unrelated reads, separated by position, single variant)
      MakeCandidate(120, 121,
                    {{"A", {"read5/0", "read6/0", "read7/0", "read8/0"}},
                     {"C", {"read9/0", "read10/0", "read11/0", "read12/0"}}}),
  };

  std::vector<const nucleus::ReadStruct*> reads = CreateTestReads(12);

  nucleus::StatusOr<std::vector<int>> phases =
      direct_phasing.PhaseReads(CandidatePtrs(candidates), reads);
  EXPECT_TRUE(phases.ok());
  // Block A (reads 1-4) is phased.
  // Block B (reads 5-12) is a single variant, so it cannot be phased.
  EXPECT_THAT(phases.ValueOrDie(),
              ElementsAreArray({1, 1, 2, 2, 0, 0, 0, 0, 0, 0, 0, 0}));

  // Verify the phased variants. With the fix, Block A is phased correctly.
  // Without the fix, the score tie causes Block A to be unphased, resulting in
  // an empty vector.
  EXPECT_THAT(direct_phasing.GetPhasedVariants(),
              ElementsAreArray(
                  std::vector<PhasedVariant>{{.position = 100,
                                              .phase_1_bases = "A",
                                              .phase_2_bases = "C",
                                              .is_first_in_block = true},
                                             {.position = 110,
                                              .phase_1_bases = "G",
                                              .phase_2_bases = "T",
                                              .is_first_in_block = false}}));

  // Release memory.
  for (auto read : reads) {
    delete read;
  }
}

// Test verifies that candidate that has only one allele and less than 3 reads
// supporting reference is filtered out.
TEST(DirectPhasingTest, FilterOneAlleleCandidate) {
  DirectPhasing direct_phasing = CreateDefaultDirectPhasing();

  std::vector<DeepVariantCallStruct> candidates = {
      MakeCandidate(100, 101,
                    {{"C", {"read4/0", "read5/0", "read6/0"}}},  // SUB allele
                    {"read7/0"}  // One read supporting REF
                    ),
      MakeCandidate(110, 111,
                    {{"T", {"read1/0", "read2/0", "read3/0"}},  // SUB allele
                     {"G", {"read4/0", "read5/0", "read6/0"}}}  // SUB allele
                    )};

  std::vector<const nucleus::ReadStruct*> reads = CreateTestReads(7);

  AlleleInfo v_100_c = {AlleleType::SUBSTITUTION, 100, "C", {}};

  direct_phasing.Build(CandidatePtrs(candidates), reads);

  // We expect that vertex at position 100 is not created.
  DirectPhasing::VertexIterator vi = FindVertex(direct_phasing.graph_, v_100_c);
  EXPECT_EQ(vi, direct_phasing.graph_.m_vertices.cend());

  // Release memory.
  for (auto read : reads) {
    delete read;
  }
}

// Test verifies that candidate containing INDEL is filtered out.
TEST(DirectPhasingTest, FilterCandidateWithIndel) {
  DirectPhasing direct_phasing = CreateDefaultDirectPhasing();

  std::vector<DeepVariantCallStruct> candidates = {
      MakeCandidate(
          100, 102,
          {
              {"CC", {"read4/0", "read5/0", "read6/0"}},  // SUB allele
              {"A", {"read1/0", "read2/0"}},              // INDEL allele
          },
          {"read7/0"}  // One read supporting REF
          ),
      MakeCandidate(110, 111,
                    {{"T", {"read1/0", "read2/0", "read3/0"}},  // SUB allele
                     {"G", {"read4/0", "read5/0", "read6/0"}}}  // SUB allele
                    )};

  std::vector<const nucleus::ReadStruct*> reads = CreateTestReads(7);

  AlleleInfo v_100_c = {AlleleType::SUBSTITUTION, 100, "C", {}};

  direct_phasing.Build(CandidatePtrs(candidates), reads);

  // We expect that vertex at positopm 100 is not created.
  DirectPhasing::VertexIterator vi = FindVertex(direct_phasing.graph_, v_100_c);
  EXPECT_EQ(vi, direct_phasing.graph_.m_vertices.cend());

  // Release memory.
  for (auto read : reads) {
    delete read;
  }
}

TEST(DirectPhasingTest, DirectPhasingReuseObject) {
  DirectPhasing direct_phasing = CreateDefaultDirectPhasing();

  // Create test candidates.
  std::vector<DeepVariantCallStruct> candidates = {
      MakeCandidate(100, 101,
                    {{"A", {"read1/0", "read2/0", "read3/0"}},  // SUB allele
                     {"C", {"read4/0", "read5/0"}}}             // SUB allele
                    ),
      MakeCandidate(105, 106,
                    {{"C", {"read1/0", "read2/0", "read4/0", "read5/0"}}}),
      MakeCandidate(110, 111,
                    {{"T", {"read1/0", "read2/0", "read3/0"}},  // SUB allele
                     {"G", {"read4/0", "read5/0"}}}             // SUB allele
                    )};

  std::vector<const nucleus::ReadStruct*> reads = CreateTestReads(5);

  nucleus::StatusOr<std::vector<int>> phases =
      direct_phasing.PhaseReads(CandidatePtrs(candidates), reads);
  EXPECT_TRUE(phases.ok());
  EXPECT_THAT(phases.ValueOrDie(), ElementsAreArray({1, 1, 1, 2, 2}));

  std::vector<DeepVariantCallStruct> candidates2 = {
      MakeCandidate(120, 121,
                    {{"G", {"read1/0", "read2/0", "read3/0"}},
                     {"A", {"read4/0", "read5/0"}}}),
      MakeCandidate(
          130, 131,
          {{"T", {"read1/0", "read2/0", "read3/0", "read4/0", "read5/0"}}})};

  nucleus::StatusOr<std::vector<int>> phases2 =
      direct_phasing.PhaseReads(CandidatePtrs(candidates2), reads);
  EXPECT_TRUE(phases2.ok());
  EXPECT_THAT(phases2.ValueOrDie(), ElementsAreArray({0, 0, 0, 0, 0}));

  // Release memory.
  for (auto read : reads) {
    delete read;
  }
}

bool operator==(const PhasedVariant& a, const PhasedVariant& b) {
  return a.position == b.position && a.phase_1_bases == b.phase_1_bases &&
         a.phase_2_bases == b.phase_2_bases &&
         a.is_first_in_block == b.is_first_in_block;
}

TEST(DirectPhasingTest, GetPhasedVariantsSanity) {
  DirectPhasing direct_phasing = CreateDefaultDirectPhasing();

  // Create test candidates.
  std::vector<DeepVariantCallStruct> candidates = {
      MakeCandidate(100, 101,
                    {{"A", {"read1/0", "read2/0", "read3/0"}},  // SUB allele
                     {"C", {"read4/0", "read5/0", "read6/0"}}}  // SUB allele
                    ),
      MakeCandidate(105, 106,
                    {{"C", {"read4/0", "read5/0", "read1/0"}},
                     {"G", {"read2/0", "read3/0", "read6/0"}}}),
      MakeCandidate(110, 111,
                    {{"T", {"read1/0", "read2/0", "read3/0"}},  // SUB allele
                     {"G", {"read4/0", "read5/0", "read6/0"}}}  // SUB allele
                    )};

  std::vector<const nucleus::ReadStruct*> reads = CreateTestReads(6);

  nucleus::StatusOr<std::vector<int>> phases =
      direct_phasing.PhaseReads(CandidatePtrs(candidates), reads);
  EXPECT_TRUE(phases.ok());

  EXPECT_THAT(direct_phasing.GetPhasedVariants(),
              ElementsAreArray(
                  std::vector<PhasedVariant>{{.position = 100,
                                              .phase_1_bases = "A",
                                              .phase_2_bases = "C",
                                              .is_first_in_block = true},
                                             {.position = 105,
                                              .phase_1_bases = "G",
                                              .phase_2_bases = "C",
                                              .is_first_in_block = false},
                                             {.position = 110,
                                              .phase_1_bases = "T",
                                              .phase_2_bases = "G",
                                              .is_first_in_block = false}}));

  // Release memory.
  for (auto read : reads) {
    delete read;
  }
}

TEST(DirectPhasingTest, GetPhasedVariantsWithBrokenPhase) {
  DirectPhasing direct_phasing = CreateDefaultDirectPhasing();

  // Create test candidates.
  std::vector<DeepVariantCallStruct> candidates = {
      MakeCandidate(100, 101,
                    {{"A", {"read1/0", "read2/0", "read3/0", "read10/0"}},
                     {"C", {"read4/0", "read5/0"}}}),
      MakeCandidate(
          105, 106,
          {{"C", {"read1/0", "read2/0", "read3/0", "read10/0", "read11/0"}},
           {"G", {"read4/0", "read5/0", "read12/0", "read13/0"}}}),
      MakeCandidate(
          110, 111,
          {{"C", {"read10/0", "read13/0"}}, {"G", {"read11/0", "read12/0"}}}),
      MakeCandidate(
          120, 121,
          {{"T", {"read6/0", "read7/0"}}, {"G", {"read8/0", "read9/0"}}}),
      MakeCandidate(
          125, 126,
          {{"A", {"read6/0", "read7/0"}}, {"T", {"read8/0", "read9/0"}}})};

  std::vector<const nucleus::ReadStruct*> reads = CreateTestReads(13);

  nucleus::StatusOr<std::vector<int>> phases =
      direct_phasing.PhaseReads(CandidatePtrs(candidates), reads);
  EXPECT_TRUE(phases.ok());

  EXPECT_THAT(direct_phasing.GetPhasedVariants(),
              ElementsAreArray(std::vector<PhasedVariant>{
                  {.position = 100,
                   .phase_1_bases = "A",
                   .phase_2_bases = "C",
                   .is_first_in_block = true},
                  {.position = 105,
                   .phase_1_bases = "C",
                   .phase_2_bases = "G",
                   .is_first_in_block = false},
                  // This posistion is not present in the output because the
                  // variant at this position could not be phased.
                  // {.position = 110, .phase_1_bases = "C", .phase_2_bases =
                  // "C", .is_first_in_block = false},
                  {.position = 120,
                   .phase_1_bases = "G",
                   .phase_2_bases = "T",
                   .is_first_in_block = true},
                  {.position = 125,
                   .phase_1_bases = "T",
                   .phase_2_bases = "A",
                   .is_first_in_block = false}}));

  // Release memory.
  for (auto read : reads) {
    delete read;
  }
}

TEST(DirectPhasingTest, GetPhasedVariantsBrokenPhaseNoConnection) {
  DirectPhasing direct_phasing = CreateDefaultDirectPhasing();

  // Create test candidates.
  std::vector<DeepVariantCallStruct> candidates = {
      MakeCandidate(100, 101,
                    {{"A", {"read1/0", "read2/0", "read3/0"}},  // SUB allele
                     {"C", {"read4/0", "read5/0", "read6/0"}}}  // SUB allele
                    ),
      MakeCandidate(105, 106,
                    {{"C", {"read4/0", "read5/0", "read1/0"}},
                     {"G", {"read2/0", "read3/0", "read6/0"}}}),
      MakeCandidate(110, 111,
                    {{"C", {"read7/0", "read8/0", "read9/0"}},
                     {"G", {"read10/0", "read11/0", "read12/0"}}}),
      MakeCandidate(120, 121,
                    {{"T", {"read10/0", "read11/0", "read9/0"}},  // SUB allele
                     {"G", {"read7/0", "read8/0", "read12/0"}}}   // SUB allele
                    )};

  std::vector<const nucleus::ReadStruct*> reads = CreateTestReads(12);

  nucleus::StatusOr<std::vector<int>> phases =
      direct_phasing.PhaseReads(CandidatePtrs(candidates), reads);
  EXPECT_TRUE(phases.ok());

  EXPECT_THAT(direct_phasing.GetPhasedVariants(),
              ElementsAreArray(
                  std::vector<PhasedVariant>{{.position = 100,
                                              .phase_1_bases = "A",
                                              .phase_2_bases = "C",
                                              .is_first_in_block = true},
                                             {.position = 105,
                                              .phase_1_bases = "G",
                                              .phase_2_bases = "C",
                                              .is_first_in_block = false},
                                             {.position = 110,
                                              .phase_1_bases = "C",
                                              .phase_2_bases = "G",
                                              .is_first_in_block = true},
                                             {.position = 120,
                                              .phase_1_bases = "G",
                                              .phase_2_bases = "T",
                                              .is_first_in_block = false}}));

  // Release memory.
  for (auto read : reads) {
    delete read;
  }
}


// Test that PhaseReads produces deterministic results across repeated runs
// on the same input. This catches non-determinism from hash map iteration
// order, pointer-based comparisons, or incomplete tie-breaking.
TEST(DirectPhasingTest, DeterminismLoop) {
  // Use a complex scenario with fully connected graph to stress ordering.
  std::vector<DeepVariantCallStruct> candidates = {
      MakeCandidate(100, 101,
                    {{"A", {"read1/0", "read2/0", "read3/0"}},
                     {"C", {"read4/0", "read5/0", "read6/0"}}}),
      MakeCandidate(105, 106,
                    {{"C", {"read4/0", "read5/0", "read1/0"}},
                     {"G", {"read2/0", "read3/0", "read6/0"}}}),
      MakeCandidate(110, 111,
                    {{"T", {"read1/0", "read2/0", "read3/0"}},
                     {"G", {"read4/0", "read5/0", "read6/0"}}})};

  std::vector<const DeepVariantCallStruct*> candidate_ptrs =
      CandidatePtrs(candidates);
  std::vector<const nucleus::ReadStruct*> reads = CreateTestReads(6);

  // Run once to get the reference result.
  DirectPhasing reference_dp = CreateDefaultDirectPhasing();
  nucleus::StatusOr<std::vector<int>> reference_phases =
      reference_dp.PhaseReads(candidate_ptrs, reads);
  ASSERT_TRUE(reference_phases.ok());

  // Run 49 more times and verify identical output each time.
  for (int iter = 1; iter < 50; ++iter) {
    DirectPhasing dp = CreateDefaultDirectPhasing();
    nucleus::StatusOr<std::vector<int>> phases =
        dp.PhaseReads(candidate_ptrs, reads);
    ASSERT_TRUE(phases.ok()) << "Iteration " << iter << " failed";
    EXPECT_THAT(phases.ValueOrDie(),
                ElementsAreArray(reference_phases.ValueOrDie()))
        << "Non-determinism detected at iteration " << iter;
  }

  // Release memory.
  for (auto read : reads) {
    delete read;
  }
}

// Test determinism for PhaseFromCandidates with multi-allelic, symmetric sites.
TEST(DirectPhasingTest, DeterminismLoopPhaseFromCandidates) {
  std::vector<DeepVariantCallStruct> candidates = {
      MakeCandidate(100, 101,
                    {{"A", {"read1/0", "read2/0", "read3/0"}},
                     {"C", {"read4/0", "read5/0", "read6/0"}}}),
      MakeCandidate(105, 106,
                    {{"C", {"read4/0", "read5/0", "read1/0"}},
                     {"G", {"read2/0", "read3/0", "read6/0"}}}),
      MakeCandidate(110, 111,
                    {{"T", {"read1/0", "read2/0", "read3/0"}},
                     {"G", {"read4/0", "read5/0", "read6/0"}}})};

  std::vector<const DeepVariantCallStruct*> candidate_ptrs =
      CandidatePtrs(candidates);
  std::vector<const nucleus::ReadStruct*> reads = CreateTestReads(6);

  // Run once to get the reference result.
  DirectPhasing reference_dp = CreateDefaultDirectPhasing();
  nucleus::StatusOr<std::vector<int>> reference_phases =
      reference_dp.PhaseFromCandidates(candidate_ptrs, candidate_ptrs, reads,
                                       reads);
  ASSERT_TRUE(reference_phases.ok());

  // Run 49 more times and verify identical output each time.
  for (int iter = 1; iter < 50; ++iter) {
    DirectPhasing dp = CreateDefaultDirectPhasing();
    nucleus::StatusOr<std::vector<int>> phases =
        dp.PhaseFromCandidates(candidate_ptrs, candidate_ptrs, reads, reads);
    ASSERT_TRUE(phases.ok()) << "Iteration " << iter << " failed";
    EXPECT_THAT(phases.ValueOrDie(),
                ElementsAreArray(reference_phases.ValueOrDie()))
        << "Non-determinism detected at iteration " << iter;
  }

  // Release memory.
  for (auto read : reads) {
    delete read;
  }
}

TEST(DirectPhasingTest, PhaseReadsWithMethylatedRefCandidates) {
  auto make_methylated_ref_candidate =
      [](int64_t start, const std::string& mf_val,
         absl::Span<const std::string> methylated_reads,
         absl::Span<const std::string> unmethylated_reads) {
        DeepVariantCallStruct candidate;
        candidate.variant.start = start;
        candidate.variant.end = start + 1;
        candidate.variant.reference_bases = "C";
        candidate.variant.alternate_bases = {"."};
        nucleus::VariantCallStruct call;
        if (!mf_val.empty()) {
          call.info["MF"] = {mf_val};
        }
        candidate.variant.calls.push_back(call);
        for (const auto& read_name : methylated_reads) {
          ReadSupportStruct rs;
          rs.read_name = read_name;
          rs.is_methylated = true;
          candidate.ref_support_ext.push_back(rs);
        }
        for (const auto& read_name : unmethylated_reads) {
          ReadSupportStruct rs;
          rs.read_name = read_name;
          rs.is_methylated = false;
          candidate.ref_support_ext.push_back(rs);
        }
        return candidate;
      };

  // Include:
  // - Position 90: invalid MF ("invalid") -> ignored
  // - Position 95: out-of-range MF ("0.05") -> ignored
  // - Position 100: heterozygous methylated ref site (MF = "0.5") with unsorted
  //   methylated and unmethylated reads
  // - Position 105: heterozygous SNP linking haplotype 1 and haplotype 2
  // - Position 110: heterozygous methylated ref site (MF = "0.5")
  std::vector<DeepVariantCallStruct> candidates = {
      make_methylated_ref_candidate(
          90, "invalid", {"read3/0", "read1/0"}, {"read6/0", "read4/0"}),
      make_methylated_ref_candidate(
          95, "0.05", {"read3/0", "read1/0"}, {"read6/0", "read4/0"}),
      make_methylated_ref_candidate(
          100, "0.5", {"read3/0", "read1/0", "read2/0"},
          {"read6/0", "read4/0", "read5/0"}),
      MakeCandidate(105, 106,
                    {{"A", {"read1/0", "read2/0", "read3/0"}},
                     {"G", {"read4/0", "read5/0", "read6/0"}}}),
      make_methylated_ref_candidate(
          110, "0.5", {"read2/0", "read1/0", "read3/0"},
          {"read5/0", "read4/0", "read6/0"}),
  };

  std::vector<const DeepVariantCallStruct*> candidate_ptrs =
      CandidatePtrs(candidates);
  std::vector<const nucleus::ReadStruct*> reads = CreateTestReads(6);

  DirectPhasing dp = CreateDefaultDirectPhasing();
  nucleus::StatusOr<std::vector<int>> phases =
      dp.PhaseReads(candidate_ptrs, reads);
  ASSERT_TRUE(phases.ok());
  EXPECT_THAT(phases.ValueOrDie(),
              testing::AnyOf(ElementsAreArray({1, 1, 1, 2, 2, 2}),
                             ElementsAreArray({2, 2, 2, 1, 1, 1})));
  EXPECT_THAT(dp.GetPhasedVariants(),
              testing::AnyOf(
                  ElementsAreArray(std::vector<PhasedVariant>{
                      {.position = 100,
                       .phase_1_bases = "M",
                       .phase_2_bases = "U",
                       .is_first_in_block = true},
                      {.position = 105,
                       .phase_1_bases = "A",
                       .phase_2_bases = "G",
                       .is_first_in_block = false},
                      {.position = 110,
                       .phase_1_bases = "M",
                       .phase_2_bases = "U",
                       .is_first_in_block = false}}),
                  ElementsAreArray(std::vector<PhasedVariant>{
                      {.position = 100,
                       .phase_1_bases = "U",
                       .phase_2_bases = "M",
                       .is_first_in_block = true},
                      {.position = 105,
                       .phase_1_bases = "G",
                       .phase_2_bases = "A",
                       .is_first_in_block = false},
                      {.position = 110,
                       .phase_1_bases = "U",
                       .phase_2_bases = "M",
                       .is_first_in_block = false}})));

  for (auto read : reads) {
    delete read;
  }
}

TEST(DirectPhasingTest, UnphasableFirstPositionDoesNotDereferenceEndIterator) {
  DirectPhasing direct_phasing = CreateDefaultDirectPhasing();

  // Position 100 has two alleles supported by the exact same reads (e.g.
  // duplicate read keys from supplementary alignments), which simultaneously:
  // 1. Exercises Build() when a read supports two alleles at positions_[0]
  //    (pos_it == positions_.begin()).
  // 2. Makes all starting scores at position 100 equal so MaxScore(0) returns
  //    scores_.end() after positions 110 and 120 have been phased.
  std::vector<DeepVariantCallStruct> candidates = {
      MakeCandidate(
          100, 101,
          {{"A", {"read1/0", "read2/0"}}, {"C", {"read1/0", "read2/0"}}}),
      MakeCandidate(110, 111,
                    {{"A", {"read3/0", "read4/0", "read5/0"}},
                     {"C", {"read6/0", "read7/0", "read8/0"}}}),
      MakeCandidate(120, 121,
                    {{"G", {"read3/0", "read4/0", "read5/0"}},
                     {"T", {"read6/0", "read7/0", "read8/0"}}}),
  };

  std::vector<const nucleus::ReadStruct*> reads = CreateTestReads(8);

  nucleus::StatusOr<std::vector<int>> phases =
      direct_phasing.PhaseReads(CandidatePtrs(candidates), reads);
  ASSERT_TRUE(phases.ok());
  EXPECT_THAT(phases.ValueOrDie(), ElementsAreArray({0, 0, 1, 1, 1, 2, 2, 2}));
  EXPECT_THAT(direct_phasing.GetPhasedVariants(),
              ElementsAreArray(
                  std::vector<PhasedVariant>{{.position = 110,
                                              .phase_1_bases = "A",
                                              .phase_2_bases = "C",
                                              .is_first_in_block = true},
                                             {.position = 120,
                                              .phase_1_bases = "G",
                                              .phase_2_bases = "T",
                                              .is_first_in_block = false}}));

  for (auto read : reads) {
    delete read;
  }
}

TEST(DirectPhasingTest,
     DuplicateReadSupportAtSecondPositionPreservesFirstPosition) {
  DirectPhasing direct_phasing = CreateDefaultDirectPhasing();

  // read10/0 supports both alleles at position 110 (positions_[1]). Ensure no
  // spurious same-position edge is added at 110 that would drop position 100
  // from GetPhasedVariants().
  std::vector<DeepVariantCallStruct> candidates = {
      MakeCandidate(100, 101,
                    {{"A", {"read1/0", "read2/0", "read3/0"}},
                     {"C", {"read4/0", "read5/0", "read6/0"}}}),
      MakeCandidate(110, 111,
                    {{"A", {"read1/0", "read2/0", "read3/0", "read10/0"}},
                     {"C", {"read7/0", "read8/0", "read9/0", "read10/0"}}}),
      MakeCandidate(120, 121,
                    {{"G", {"read1/0", "read2/0", "read3/0"}},
                     {"T", {"read7/0", "read8/0", "read9/0"}}}),
  };

  std::vector<const nucleus::ReadStruct*> reads = CreateTestReads(10);

  nucleus::StatusOr<std::vector<int>> phases =
      direct_phasing.PhaseReads(CandidatePtrs(candidates), reads);
  ASSERT_TRUE(phases.ok());
  EXPECT_THAT(direct_phasing.GetPhasedVariants(),
              testing::AnyOf(ElementsAreArray(std::vector<PhasedVariant>{
                                 {.position = 100,
                                  .phase_1_bases = "A",
                                  .phase_2_bases = "C",
                                  .is_first_in_block = true},
                                 {.position = 110,
                                  .phase_1_bases = "A",
                                  .phase_2_bases = "C",
                                  .is_first_in_block = false},
                                 {.position = 120,
                                  .phase_1_bases = "G",
                                  .phase_2_bases = "T",
                                  .is_first_in_block = false}}),
                             ElementsAreArray(std::vector<PhasedVariant>{
                                 {.position = 100,
                                  .phase_1_bases = "C",
                                  .phase_2_bases = "A",
                                  .is_first_in_block = true},
                                 {.position = 110,
                                  .phase_1_bases = "C",
                                  .phase_2_bases = "A",
                                  .is_first_in_block = false},
                                 {.position = 120,
                                  .phase_1_bases = "T",
                                  .phase_2_bases = "G",
                                  .is_first_in_block = false}})));

  for (auto read : reads) {
    delete read;
  }
}

TEST(DirectPhasingTest,
     SharedReadNamesAcrossSamplesInExtAreDeduplicated) {
  // Duplicate read_names across two samples in allele_support_ext and
  // ref_support_ext must not double-count ref depth or duplicate graph edges.
  auto make_shared_candidate = [](int64_t pos,
                                  const AlleleSupportMap& alt_map,
                                  const RefSupport& ref_reads) {
    DeepVariantCallStruct c = MakeCandidate(pos, pos + 1, alt_map, ref_reads);
    for (auto& [allele, infos] : c.allele_support_ext) {
      for (auto& info : infos) {
        info.sample_name = "tumor";
      }
      const size_t orig = infos.size();
      for (size_t i = 0; i < orig; ++i) {
        ReadSupportStruct dup = infos[i];
        dup.sample_name = "normal";
        infos.push_back(std::move(dup));
      }
    }
    for (auto& info : c.ref_support_ext) {
      info.sample_name = "tumor";
    }
    const size_t orig_ref = c.ref_support_ext.size();
    for (size_t i = 0; i < orig_ref; ++i) {
      ReadSupportStruct dup = c.ref_support_ext[i];
      dup.sample_name = "normal";
      c.ref_support_ext.push_back(std::move(dup));
    }
    return c;
  };

  std::vector<DeepVariantCallStruct> unique_candidates = {
      MakeCandidate(100, 101, {{"C", {"read1/0", "read2/0", "read3/0"}}},
                    {"read4/0", "read5/0", "read6/0"}),
      MakeCandidate(110, 111, {{"G", {"read1/0", "read2/0", "read3/0"}}},
                    {"read4/0", "read5/0", "read6/0"}),
      // 2 unique ref reads (below kMinRefAlleleDepth=3). Duplicating them
      // across samples gives 4, which must not pass the depth filter.
      MakeCandidate(120, 121, {{"T", {"read1/0", "read2/0", "read3/0"}}},
                    {"read4/0", "read5/0"}),
  };
  std::vector<DeepVariantCallStruct> shared_candidates = {
      make_shared_candidate(100, {{"C", {"read1/0", "read2/0", "read3/0"}}},
                            {"read4/0", "read5/0", "read6/0"}),
      make_shared_candidate(110, {{"G", {"read1/0", "read2/0", "read3/0"}}},
                            {"read4/0", "read5/0", "read6/0"}),
      make_shared_candidate(120, {{"T", {"read1/0", "read2/0", "read3/0"}}},
                            {"read4/0", "read5/0"}),
  };

  std::vector<const nucleus::ReadStruct*> reads = CreateTestReads(6);

  DirectPhasing dp_unique = CreateDefaultDirectPhasing();
  nucleus::StatusOr<std::vector<int>> phases_unique =
      dp_unique.PhaseReads(CandidatePtrs(unique_candidates), reads);
  ASSERT_TRUE(phases_unique.ok());

  DirectPhasing dp_shared = CreateDefaultDirectPhasing();
  nucleus::StatusOr<std::vector<int>> phases_shared =
      dp_shared.PhaseReads(CandidatePtrs(shared_candidates), reads);
  ASSERT_TRUE(phases_shared.ok());

  EXPECT_EQ(phases_shared.ValueOrDie(), phases_unique.ValueOrDie());
  EXPECT_EQ(dp_shared.GetPhasedVariants().size(), 2);
  EXPECT_EQ(dp_shared.GetPhasedVariants(), dp_unique.GetPhasedVariants());

  for (auto read : reads) {
    delete read;
  }
}

}  // namespace deepvariant
}  // namespace genomics
}  // namespace learning
