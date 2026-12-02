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

#ifndef LEARNING_GENOMICS_DEEPVARIANT_DIRECT_PHASING_H_
#define LEARNING_GENOMICS_DEEPVARIANT_DIRECT_PHASING_H_

#ifndef FRIEND_TEST
#define FRIEND_TEST(test_case_name, test_name)\
friend class test_case_name##_##test_name##_Test
#endif

#include <cstdint>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "deepvariant/deep_variant_call_struct.h"
#include "deepvariant/protos/deepvariant.pb.h"
#include "third_party/nucleus/io/read_struct.h"
#include "absl/container/btree_map.h"
#include "absl/container/flat_hash_map.h"
#include "absl/container/flat_hash_set.h"
#include "absl/hash/hash.h"
#include "absl/strings/string_view.h"
#include "absl/types/span.h"
#include "boost/graph/adjacency_list.hpp"
#include "boost/graph/graph_traits.hpp"
#include "third_party/nucleus/core/statusor.h"

namespace learning {
namespace genomics {
namespace deepvariant {

inline constexpr absl::string_view kUncalledAllele = "UNCALLED_ALLELE";

using ReadIndex = int;

// Data type storing read id and mapping quality. It is used in AlleleInfo.
struct ReadSupportInfo {
  ReadIndex read_index;
  bool is_low_quality;
  bool is_first_allele;
  bool operator==(const ReadSupportInfo& rs) const {
    return rs.read_index == read_index && rs.is_low_quality == is_low_quality;
  }
};

// Data type associated with graph nodes. It uniquely defines an allele by its
// type and bases along with the vector of supporting read ids.
struct AlleleInfo {
  AlleleType type;
  int64_t position = 0;
  std::string bases = "";
  std::string normalized_allele = "";
  int phase = 0;
  std::vector<ReadSupportInfo> read_support;
  bool is_first_in_block = false;
};

// Data structure to hold variant phases. It is only used for reporting.
struct PhasedVariant {
  int64_t position;
  std::string phase_1_bases;
  std::string phase_2_bases;
  bool is_first_in_block = false;
};

inline bool operator==(const AlleleInfo& lhs, const AlleleInfo& rhs) {
  return lhs.type == rhs.type && lhs.position == rhs.position &&
         lhs.bases == rhs.bases && lhs.read_support == rhs.read_support;
}

// Class that implements Direct Phasing algorithm. This class is only used by
// make_examples.py. There are two exported methods:
// * PhaseReads - called for each region and returns read phases calculated from
//                candidates.
// * GraphViz - auxiliary methods to create graphviz output for debugging
//              purposes.
class DirectPhasing {
 public:
  explicit DirectPhasing(const DirectPhasingOptions& options)
      : options_(options) {}

  struct VertexInfo {
    AlleleInfo allele_info;
    uint32_t id = 0;  // Stable sequential index for deterministic ordering.
    // Sorted unique read indices supporting this allele (and those for which
    // this allele is the read's first supported allele).
    std::vector<ReadIndex> reads;
    std::vector<ReadIndex> first_reads;
  };

  struct EdgeInfo {
    float weight;
    uint32_t id = 0;  // Stable sequential index for deterministic ordering.
  };

  using BoostGraph =
      boost::adjacency_list<boost::setS,            // Out edge list type.
                            boost::listS,           // Vertex list type.
                            boost::bidirectionalS,  // Directed graph.
                            VertexInfo,             // Vertex label.
                            EdgeInfo>;              // Edge label.

  using Vertex = boost::graph_traits<BoostGraph>::vertex_descriptor;
  using Edge = boost::graph_traits<BoostGraph>::edge_descriptor;
  using RawVertexIndexMap = absl::flat_hash_map<Vertex, int>;
  using VertexIndexMap =
      boost::const_associative_property_map<RawVertexIndexMap>;

  using VertexIterator = boost::graph_traits<BoostGraph>::vertex_iterator;
  using EdgeIterator = boost::graph_traits<BoostGraph>::edge_iterator;
  using InEdgeIterator = boost::graph_traits<BoostGraph>::in_edge_iterator;
  using AdjacencyIterator = boost::graph_traits<BoostGraph>::adjacency_iterator;

  struct AlleleSupport {
    bool is_set = false;
    Vertex vertex;
    ReadSupportInfo read_support;
  };

  struct VertexPair {
    Vertex phase_1_vertex;
    Vertex phase_2_vertex;

    template <typename H>
    friend H AbslHashValue(H h, const VertexPair& vertex_pair) {
      return H::combine(std::move(h), vertex_pair.phase_1_vertex,
                        vertex_pair.phase_2_vertex);
    }

    bool operator==(const VertexPair& vert_pair) const {
      return this->phase_1_vertex == vert_pair.phase_1_vertex &&
             this->phase_2_vertex == vert_pair.phase_2_vertex;
    }
  };

  struct Score {
    int score = 0;
    // Source vertices are needed for back tracking.
    Vertex from[2];  // Phase 1: Vertex[0], Phase 2: Vertex[1].
    std::vector<ReadIndex> read_support[2];  // Sorted unique read support for
                                             // phase 1 and phase 2.
  };

  struct CandidateInfo {
    std::vector<std::string> alleles;  // alt alleles of the candidate.
    int ref_support;  // number of reads supporting the reference allele.
  };

  // Function returns read phases for each read in the input reads preserving
  // the order. Python wrapper will be used to add phases to read protos in
  // order to avoid copying gigabytes of memory.
  nucleus::StatusOr<std::vector<int>> PhaseReads(
      absl::Span<const DeepVariantCallStruct* const> candidates,
      absl::Span<const nucleus::ReadStruct* const> reads,
      absl::Span<const nucleus::ReadStruct* const> reads_of_interest = {});

  nucleus::StatusOr<std::vector<int>> PhaseFromCandidates(
      absl::Span<const DeepVariantCallStruct* const> candidates,
      absl::Span<const DeepVariantCallStruct* const> candidates_of_interest,
      absl::Span<const nucleus::ReadStruct* const> reads,
      absl::Span<const nucleus::ReadStruct* const> reads_of_interest);

  std::vector<int> PhaseFromCandidatesPython(
      const std::vector<const DeepVariantCallStruct*>& candidates,
      const std::vector<const DeepVariantCallStruct*>& candidates_of_interest,
      const std::vector<const nucleus::ReadStruct*>& reads,
      const std::vector<const nucleus::ReadStruct*>& reads_of_interest) {
    return PhaseFromCandidates(candidates, candidates_of_interest, reads,
                               reads_of_interest)
        .ValueOrDie();
  }

  // PhaseReads wrapper for Python interface.
  std::vector<int> PhaseReadsPython(
      const std::vector<const DeepVariantCallStruct*>& candidates,
      const std::vector<const nucleus::ReadStruct*>& reads) {
    return PhaseReads(candidates, reads).ValueOrDie();
  }

  // Helper function to output graph into graphviz for debugging. This function
  // is exported to Python.
  std::string GraphViz() const;

  // Returns variant phases. It is only used for reporting purposes.
  std::vector<PhasedVariant> GetPhasedVariants() const;

 private:
  friend class DirectPhasingPeer;

  // Dynamic score for the partition. This score defines the best phasing up to
  // a certain position.

  // Convert Read structs to ReadSupportInfo, filtering low quality reads.
  std::vector<ReadSupportInfo> ReadSupportFromStruct(
      absl::Span<const ReadSupportStruct> read_support) const;

  // Build graph from candidates.
  void Build(
      absl::Span<const DeepVariantCallStruct* const> candidates,
      absl::Span<const nucleus::ReadStruct* const> reads,
      absl::Span<const nucleus::ReadStruct* const> reads_of_interest = {});

  // Add nodes to the graph for each allele of the candidate. Fill auxiliary
  // data structures.
  bool AddCandidate(const DeepVariantCallStruct& candidate);

  // Methylation-aware phasing for REF sites.
  bool AddMethylatedRefCandidate(const DeepVariantCallStruct& candidate);

  // Initializes all members of the class.
  void Clear();

  void InitializeReadMaps(
      absl::Span<const nucleus::ReadStruct* const> reads,
      absl::Span<const nucleus::ReadStruct* const> reads_of_interest = {});

  Vertex AddVertex(int64_t position, AlleleType allele_type,
                   absl::string_view bases, absl::string_view normalized_allele,
                   absl::Span<const ReadSupportStruct> reads);

  // Add edge to the graph using the provided weight.
  Edge AddEdge(const Vertex& in_vertex, const Vertex& out_vertex, float weight);

  // Add edge to the graph. The weight is calculated from read support for
  // starting and ending vertices.
  Edge AddEdge(const Vertex& in_vertex, bool is_low_quality_in,
               const Vertex& out_vertex, bool is_low_quality_out);

  void RebuildIndexMap();

  // Update internal structures. It is assumed that this function is called
  // once and only once for every vertex.
  void UpdateReadToAllelesMap(const Vertex& v);

  // Find all reads supporting starting_score partition and <vertex>.
  std::vector<ReadIndex> FindSupportingReads(const Vertex& vertex,
                                             const Score& starting_score,
                                             int phase) const;

  // Calculate phasing score for pair of vertices that end <edge1> and <edge2>
  // The score is calculated by adding a number of reads that support this path
  // to the preceding score.
  Score CalculateScore(const Edge& edge1, const Edge& edge2) const;

  // Calculate phasing score for all pairs of verts when there are no incoming
  // edges to any of the vers.
  void UpdateStartingScore(const std::vector<Vertex>& verts);

  // Assign phase to vertices. Some vertices will stay unassigned.
  // Scores are assigned starting from the last position following the best
  // score path.
  void AssignPhasesToVertices();

  // Iterate all scores at position and find the maximum. If all scores are the
  // same then scores_.end() is returned.
  absl::flat_hash_map<VertexPair, Score>::const_iterator MaxScore(
      int position) const;

  bool AllScoresAreTheSame(
      const absl::btree_map<
          std::tuple<std::string, std::string, uint32_t, uint32_t>, Edge>&
          keyed_edges) const;

  // Assign phase to each read. Return a vector containing phases (0, 1, 2)
  // for each read in the same order as input <reads>. Read objects are large
  // therefore phases are returned in a separate vector instead of modifying
  // input <reads>.
  std::vector<int> AssignPhasesToReads(
      absl::Span<const nucleus::ReadStruct* const> reads) const;

  bool CompareVertexPairByBases(const Vertex& v1_1, const Vertex& v1_2,
                                const Vertex& v2_1, const Vertex& v2_2) const;

  bool HasAtLeastOneIncomingEdge(const std::vector<Vertex>& vertecies) const;

  std::string NormalizeAllele(absl::string_view allele,
                              absl::string_view ref_bases) const;

  bool AlleleFilter(std::string_view allele, int position) const {
    return allele_filter_fn_(allele, position);
  }

  bool RefAlleleFilter(int position) const {
    return ref_allele_filter_fn_(position);
  }

 private:
  DirectPhasingOptions options_;
  BoostGraph graph_;
  RawVertexIndexMap vertex_index_map_;  // This is needed for GraphViz.
  absl::flat_hash_set<int> hom_positions_;

  // Ordered candidate positions
  std::vector<int> positions_;

  // Helper structure to keep track of vertices at each position.
  // Key is a position and value is a vector of vertices at this position.
  absl::flat_hash_map<int, std::vector<Vertex>> vertices_by_position_;

  // Pair of vertices define a partition (phasing) for a candidate.
  // scores_ allows to keep track of the current best score for each partition.
  absl::flat_hash_map<VertexPair, Score> scores_;

  // Allele support for each read. Map is keyed by read id. Alleles are sorted
  // by position. This map allows to quickly query all alleles that a read
  // supports. Boolean variable designates if read to allele support is
  // low_quality. If true then read supports the allele with low quality.
  absl::btree_map<ReadIndex, std::vector<AlleleSupport>> read_to_alleles_;

  // Map read name to read id.
  absl::flat_hash_map<std::string, ReadIndex> read_to_index_;
  absl::flat_hash_map<ReadIndex, std::string> index_to_read_name_;

  // Allele filter function. Default is to keep all alleles.
  std::function<bool(std::string_view, int)> allele_filter_fn_ =
      [](std::string_view allele, int) { return true; };

  // Ref allele filter function.
  std::function<bool(int)> ref_allele_filter_fn_ = [](int) { return true; };

  // Set to true in PhaseFromCandidates to allow indels during guided phasing.
  bool allow_indels_ = false;

  // Monotonic counters for assigning deterministic IDs to vertices and edges.
  uint32_t next_vertex_id_ = 0;
  uint32_t next_edge_id_ = 0;

  // Graph Vizualization
  VertexIndexMap IndexMap() const;

  // Unit test helper functions.
  struct ReadFields {
    std::string read_name;
  };

  FRIEND_TEST(DirectPhasingTest, ReadSupportFromStructSimple);
  FRIEND_TEST(DirectPhasingTest, ReadSupportFromStructLQReads);
  FRIEND_TEST(DirectPhasingTest, BuildGraphSimple);
  FRIEND_TEST(DirectPhasingTest, CalculateScoreFirstIteration);
  FRIEND_TEST(DirectPhasingTest, CalculateScoreWithPreviousScore);
  FRIEND_TEST(DirectPhasingTest, PhaseReadBrokenPath);
  FRIEND_TEST(DirectPhasingTest, FilterOneAlleleCandidate);
  FRIEND_TEST(DirectPhasingTest, FilterCandidateWithIndel);
  FRIEND_TEST(DirectPhasingTest, PhaseReadBrokenPathNoConnection);
  FRIEND_TEST(DirectPhasingTest, NotPhasablePosition);
};

// Helper functions.

// Calculate AlleleType by comparing alt allele size and candidate interval.
AlleleType AlleleTypeFromCandidate(std::string_view bases,
                                   const DeepVariantCallStruct& candidate);

// Calculate number of alt alleles that are INDELs.
int NumOfIndelAlleles(const DeepVariantCallStruct& candidate);

// Calculate the depth of all SUB alt alleles. This is done by enumerating all
// supporting reads for all SUB alleles.
int SubstitutionAllelesDepth(const DeepVariantCallStruct& candidate);

class DirectPhasingPeer {
 public:
  static DirectPhasing::Score FindScore(const DirectPhasing& direct_phasing,
                                        const DirectPhasing::Vertex& v1,
                                        const DirectPhasing::Vertex& v2) {
    // Uncomment for debugging unit tests.
    // for (const auto& [vv, score] : direct_phasing.scores_) {
    //   LOG(INFO) << "v1: "
    //       << direct_phasing.graph_[vv.phase_1_vertex].allele_info.bases
    //       << " "
    //       << direct_phasing.graph_[vv.phase_1_vertex].allele_info.position
    //       << ", "
    //       << " v2: "
    //       << direct_phasing.graph_[vv.phase_2_vertex].allele_info.bases
    //       << " "
    //       << direct_phasing.graph_[vv.phase_2_vertex].allele_info.position
    //       << " score: " << score.score;
    // }
    auto it = direct_phasing.scores_.find({v1, v2});
    if (it != direct_phasing.scores_.end()) {
      return it->second;
    }
    return DirectPhasing::Score();
  }
};

}  // namespace deepvariant
}  // namespace genomics
}  // namespace learning

#endif  // LEARNING_GENOMICS_DEEPVARIANT_DIRECT_PHASING_H_
