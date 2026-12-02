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

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <ostream>
#include <sstream>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

#include "deepvariant/deep_variant_call_struct.h"
#include "deepvariant/protos/deepvariant.pb.h"
#include "absl/algorithm/container.h"
#include "absl/container/btree_map.h"
#include "absl/container/btree_set.h"
#include "absl/container/flat_hash_map.h"
#include "absl/container/flat_hash_set.h"
#include "absl/log/check.h"
#include "absl/log/log.h"
#include "absl/strings/numbers.h"
#include "absl/strings/str_cat.h"
#include "absl/strings/string_view.h"
#include "absl/types/span.h"
#include "boost/graph/graphviz.hpp"
#include "third_party/nucleus/core/statusor.h"
#include "third_party/nucleus/io/read_struct.h"

namespace learning {
namespace genomics {
namespace deepvariant {

const int kMinRefAlleleDepth = 3;
constexpr absl::string_view kRef = "REF";
const int kNumOfPhases = 2;
const float kMinMethylationThreshold = 0.4;
const float kMaxMethylationThreshold = 0.6;

namespace {

void SortAndUnique(std::vector<ReadIndex>* reads) {
  std::sort(reads->begin(), reads->end());
  reads->erase(std::unique(reads->begin(), reads->end()), reads->end());
}

std::vector<ReadIndex> SetUnion(absl::Span<const ReadIndex> a,
                                absl::Span<const ReadIndex> b) {
  std::vector<ReadIndex> result;
  result.reserve(a.size() + b.size());
  std::set_union(a.begin(), a.end(), b.begin(), b.end(),
                 std::back_inserter(result));
  return result;
}

int UniqueReadCount(absl::Span<const ReadSupportStruct> read_support) {
  absl::flat_hash_set<absl::string_view> seen;
  seen.reserve(read_support.size());
  for (const auto& item : read_support) {
    seen.insert(item.read_name);
  }
  return static_cast<int>(seen.size());
}

}  // namespace

std::string ReadKey(const nucleus::ReadStruct& read) {
  return absl::StrCat(read.fragment_name, "/", read.read_number);
}

nucleus::StatusOr<std::vector<int>> DirectPhasing::PhaseFromCandidates(
    absl::Span<const DeepVariantCallStruct* const> candidates,
    absl::Span<const DeepVariantCallStruct* const> candidates_of_interest,
    absl::Span<const nucleus::ReadStruct* const> reads,
    absl::Span<const nucleus::ReadStruct* const> reads_of_interest) {
  Clear();
  absl::flat_hash_map<int, CandidateInfo>
      candidates_of_interest_by_position;
  for (const auto* candidate : candidates_of_interest) {
    CHECK(candidate != nullptr);
    candidates_of_interest_by_position[candidate->variant.start].ref_support =
        UniqueReadCount(candidate->ref_support_ext);
    for (const auto& allele : candidate->variant.alternate_bases) {
      std::string real_allele =
          NormalizeAllele(allele, candidate->variant.reference_bases);
      candidates_of_interest_by_position[candidate->variant.start]
          .alleles.push_back(real_allele);
    }
  }

  allele_filter_fn_ = [candidates_of_interest_by_position](
                            absl::string_view allele, int position) -> bool {
    auto it = candidates_of_interest_by_position.find(position);
    if (it == candidates_of_interest_by_position.end()) {
      return false;
    }
    for (const auto& allele_ : it->second.alleles) {
      if (allele == allele_) {
        return true;
      }
    }
    return false;
  };

  ref_allele_filter_fn_ = [candidates_of_interest_by_position](
                                        int position) -> bool {
    auto it = candidates_of_interest_by_position.find(position);
    if (it == candidates_of_interest_by_position.end()) {
      return true;
    }
    if (it->second.ref_support < kMinRefAlleleDepth) {
      return false;
    }
    return true;
  };
  allow_indels_ = true;
  auto result = PhaseReads(candidates, reads, reads_of_interest);
  allow_indels_ = false;
  return result;
}

nucleus::StatusOr<std::vector<int>> DirectPhasing::PhaseReads(
    absl::Span<const DeepVariantCallStruct* const> candidates,
    absl::Span<const nucleus::ReadStruct* const> reads,
    absl::Span<const nucleus::ReadStruct* const> reads_of_interest) {
  // Build graph from candidates.
  Build(candidates, reads, reads_of_interest);
  // Iterate positions in order. Calculate the score for each combination of
  // allele pairs.
  for (int i = 0; i < positions_.size(); i++) {
    // Score is calculated differently for the first position.
    if (i == 0) {
      UpdateStartingScore(vertices_by_position_[positions_[i]]);
      continue;
    }

    // If any of the vertices have no incoming edges we create zero-weighted
    // edges connecting to all vertices in the previous position. This is
    // needed so that we can consider a "broken" path.
    // Example:
    // ... ------- A -------- C   ------ G ------ ...
    // ... --------C        [ T ] ------ A ------ ...
    // This is a simplified example showing how a broken path may still
    // need to be considered. In this case we will create extra edges
    // connecting T with C.
    // Custom comparator using stable vertex/edge IDs instead of raw
    // pointers, which vary across processes.
    auto edge_cmp = [this](const Edge& a, const Edge& b) {
      uint32_t a_src = graph_[a.m_source].id;
      uint32_t b_src = graph_[b.m_source].id;
      if (a_src != b_src) return a_src < b_src;
      uint32_t a_tgt = graph_[a.m_target].id;
      uint32_t b_tgt = graph_[b.m_target].id;
      if (a_tgt != b_tgt) return a_tgt < b_tgt;
      return graph_[a].id < graph_[b].id;
    };
    absl::btree_set<Edge, decltype(edge_cmp)> incoming_edges(edge_cmp);
    if (i > 0 &&
        HasAtLeastOneIncomingEdge(vertices_by_position_[positions_[i]])) {
      for (const auto& v : vertices_by_position_[positions_[i]]) {
        auto [start, end] = boost::in_edges(v, graph_);

        // If there are no incoming edges for the vertex create zero weight
        // edges to all previous vertices to connect the graph.
        if (start == end && i > 0) {
          for (const auto& prev_v : vertices_by_position_[positions_[i - 1]]) {
            incoming_edges.insert(AddEdge(prev_v, v, 0));
          }
        }
        incoming_edges.insert(start, end);
      }
    } else {
      UpdateStartingScore(vertices_by_position_[positions_[i]]);
      continue;
    }

    // Include source/target vertex IDs in the key so edges between
    // different vertices that share the same base strings are not
    // overwritten.
    absl::btree_map<std::tuple<std::string, std::string, uint32_t, uint32_t>,
                    Edge>
        keyed_edges;
    for (const auto& edge : incoming_edges) {
      std::string edge_source = graph_[edge.m_source].allele_info.bases;
      std::string edge_target = graph_[edge.m_target].allele_info.bases;
      keyed_edges[{edge_source, edge_target, graph_[edge.m_source].id,
                   graph_[edge.m_target].id}] = edge;
    }

    // Enumerate all edge pairs
    bool found_advancing_score = false;
    for (const auto& edge_1 : keyed_edges) {
      for (const auto& edge_2 : keyed_edges) {
        const Vertex& to_1 = edge_1.second.m_target;
        const Vertex& to_2 = edge_2.second.m_target;
        auto prev_score_it =
            scores_.find({edge_1.second.m_source, edge_2.second.m_source});
        if (prev_score_it == scores_.end()) {
          continue;
        }
        Score score = CalculateScore(edge_1.second, edge_2.second);
        // If score cannot advance then phasing cannot be continued. We need to
        // have at least one combination that advances the score.
        if (prev_score_it->second.score < score.score) {
          found_advancing_score = true;
        }
        // If the score for the given vertices already exists then we update
        // it if the new score is higher.
        auto existing_score_it = scores_.find({to_1, to_2});
        // If the score for the given vertices does not exist then we create it.
        if (existing_score_it == scores_.end()) {
          scores_[{to_1, to_2}] = std::move(score);
          // If the score for the given vertices already exists then we update
          // it.
        } else if (existing_score_it->second.score < score.score) {
          existing_score_it->second = std::move(score);
          // If the existing score is the same then we try to distinguish two
          // scores by comparing allele bases in "from" verteces.
        } else if (existing_score_it->second.score == score.score) {
          if (CompareVertexPairByBases(score.from[0], score.from[1],
                                      existing_score_it->second.from[0],
                                       existing_score_it->second.from[1])) {
            existing_score_it->second = std::move(score);
          }
        }
      }  // for edge_2
    }    // for edge_1

    // If after assigning all score we find out that all scores are the same
    // we cannot phase this position. In that case the phasing is restarted from
    // the next position. The exception is when we are at the last position. In
    // that case we don't do anything.
    if (i < positions_.size() - 1 && (!found_advancing_score
                                      || AllScoresAreTheSame(keyed_edges))) {
        UpdateStartingScore(vertices_by_position_[positions_[i]]);
        continue;
    }
  }  // for i in positions_
  // Backtrack from the last position. For each position where best partition is
  // not homozygous assign phases to vertices (alleles).
  AssignPhasesToVertices();

  // Phases are assigned to reads based on a set of alleles the read overlap.
  // If read overlaps more alleles of phase 1 then it is assigned a phase 1.
  // There 3 possible assignments: 0, 1, 2 where 0 is "phase unassigned".
  return AssignPhasesToReads(reads);
}

bool DirectPhasing::HasAtLeastOneIncomingEdge(
    const std::vector<Vertex>& vertecies) const {
  for (const auto& v : vertecies) {
    auto [start, end] = boost::in_edges(v, graph_);
    if (start != end) {
      return true;
      break;
    }
  }
  return false;
}

bool DirectPhasing::AllScoresAreTheSame(
    const absl::btree_map<
        std::tuple<std::string, std::string, uint32_t, uint32_t>, Edge>&
        keyed_edges) const {
  int min_score = std::numeric_limits<int>::max();
  int max_score = 0;
  for (const auto& edge_1 : keyed_edges) {
    for (const auto& edge_2 : keyed_edges) {
      const Vertex& to_1 = edge_1.second.m_target;
      const Vertex& to_2 = edge_2.second.m_target;
      auto score_it = scores_.find({to_1, to_2});
      if (score_it == scores_.end()) {
        continue;
      }
      if (score_it->second.score < min_score) {
        min_score = score_it->second.score;
      }
      if (score_it->second.score > max_score) {
        max_score = score_it->second.score;
      }
    }
  }
  if (max_score - min_score > 1) {
    return false;
  } else {
    return true;
  }
}

bool DirectPhasing::CompareVertexPairByBases(
    const Vertex& v1_1, const Vertex& v1_2,
    const Vertex& v2_1, const Vertex& v2_2) const {
  if (v1_1 == nullptr || v1_2 == nullptr) {
    return false;
  }
  if (v2_1 == nullptr || v2_2 == nullptr) {
    return true;
  }
  // Primary: compare phase 1 bases.
  if (graph_[v1_1].allele_info.bases != graph_[v2_1].allele_info.bases) {
    return graph_[v1_1].allele_info.bases > graph_[v2_1].allele_info.bases;
  }
  // Secondary: compare phase 2 bases.
  if (graph_[v1_2].allele_info.bases != graph_[v2_2].allele_info.bases) {
    return graph_[v1_2].allele_info.bases > graph_[v2_2].allele_info.bases;
  }
  // Tertiary: compare stable vertex IDs for complete tie-breaking.
  if (graph_[v1_1].id != graph_[v2_1].id) {
    return graph_[v1_1].id > graph_[v2_1].id;
  }
  return graph_[v1_2].id > graph_[v2_2].id;
}

absl::flat_hash_map<DirectPhasing::VertexPair,
                    DirectPhasing::Score>::const_iterator
DirectPhasing::MaxScore(int position) const {
  absl::flat_hash_map<VertexPair, Score>::const_iterator max_score_it =
      scores_.end();
  int max_score = 0;
  bool all_scores_equal = false;
  // Iterate all scores at positions_[position] and find the maximum.
  for (const Vertex& v1 : vertices_by_position_.at(positions_[position])) {
    for (const Vertex& v2 : vertices_by_position_.at(positions_[position])) {
      auto scores_it = scores_.find({v1, v2});
      if (scores_it == scores_.end()) {
        continue;
      }
      // TODO Add unit test for checking case where all scores are
      // equal for the candidate. This used to cause the non deterministic
      // behaviour and was fixed by adding allele bases comparison.
      if (scores_it->second.score > max_score) {
        max_score_it = scores_it;
        max_score = scores_it->second.score;
      } else if (scores_it->second.score == max_score) {
        // If scores are equal we will try to distinguish them by allele
        // bases
        if (max_score_it == scores_.end()
         || CompareVertexPairByBases(scores_it->first.phase_1_vertex,
                                     scores_it->first.phase_2_vertex,
                                     max_score_it->first.phase_1_vertex,
                                     max_score_it->first.phase_2_vertex)) {
          max_score_it = scores_it;
          max_score = scores_it->second.score;
        }
      }
    }
  }

  // If all the scores are the same at this position that means we couldn't
  // phase, move to the previous position.
  all_scores_equal = true;
  for (const Vertex& v1 : vertices_by_position_.at(positions_[position])) {
    for (const Vertex& v2 : vertices_by_position_.at(positions_[position])) {
      auto scores_it = scores_.find({v1, v2});
      if (scores_it != scores_.end()) {
        if (scores_it->second.score != max_score) {
          //  if (true) {
          all_scores_equal = false;
          break;
        }
      }
    }
    if (!all_scores_equal) break;
  }
  if (!all_scores_equal) {
    return max_score_it;
  } else {
    return scores_.end();
  }
}

void DirectPhasing::AssignPhasesToVertices() {
  if (scores_.empty()) {
    return;
  }
  absl::flat_hash_map<VertexPair, Score>::const_iterator max_score_it =
      scores_.end();
  int i = positions_.size() - 1;
  absl::flat_hash_map<VertexPair, Score>::const_iterator prev_score =
      scores_.end();
  // Going backward from the last positions find the first position that can
  // be phased.
  while (i >= 0) {
    // Skip position if max score cannot be found. In that case alleles at this
    // position can not be phased.
    while (i >= 0) {
      max_score_it = MaxScore(i);
      if (max_score_it == scores_.end()) {
        i--;
      } else {
        break;
      }
    }

    // Unwind from the last position up and record phases at each position.
    if (prev_score == scores_.end()) {
      prev_score = max_score_it;
    } else {
      // Mark the first position in the block.
      graph_[prev_score->first.phase_1_vertex]
          .allele_info.is_first_in_block = true;
      graph_[prev_score->first.phase_2_vertex]
          .allele_info.is_first_in_block = true;
    }
    // bool is_first_in_block = true;
    int num_verts_in_block = 0;
    while (max_score_it != scores_.end()) {
      num_verts_in_block++;
      // If phase_1 and phase_2 vertices are different then we assign phase 1
      // to the first vertex and phase 2 to the second vertex.
      if (max_score_it->first.phase_1_vertex !=
          max_score_it->first.phase_2_vertex) {
        graph_[max_score_it->first.phase_1_vertex].allele_info.phase = 1;
        graph_[max_score_it->first.phase_2_vertex].allele_info.phase = 2;
      // If phase_1 and phase_2 vertices are the same then we have a homozygous
      // position.
      } else {
        graph_[max_score_it->first.phase_1_vertex].allele_info.phase = 0;
        graph_[max_score_it->first.phase_2_vertex].allele_info.phase = 0;
      }
      // This should not happen because score is always increasing, or phasing
      // is restarted if there is no increase.
      // prev_score can be the same as current score if we start a new block and
      // last score happens to be the same as current score.
      if (max_score_it != prev_score && num_verts_in_block > 1 &&
          max_score_it->second.score == prev_score->second.score) {
        // Phasing cannot be continued. We have to break here.
        graph_[max_score_it->first.phase_1_vertex].allele_info.phase = 0;
        graph_[max_score_it->first.phase_2_vertex].allele_info.phase = 0;
        i--;
        break;
      }
      // Go to the next score.
      auto next_max_score_it = scores_.find(
          {max_score_it->second.from[0], max_score_it->second.from[1]});
      if (next_max_score_it == scores_.end()) {
        // If continuous phasing block consists of just one vertex then we
        // cannot phase this block.
        if (num_verts_in_block == 1)  {
          graph_[max_score_it->first.phase_1_vertex].allele_info.phase = 0;
          graph_[max_score_it->first.phase_2_vertex].allele_info.phase = 0;
        }
        i--;
        prev_score = max_score_it;
        break;
      }
      if (max_score_it == next_max_score_it) {
        LOG(WARNING) << "Loop detected at position " << positions_[i];
        i--;
        break;
      }
      prev_score = max_score_it;
      max_score_it = next_max_score_it;
      i--;
    }
  }  // while all positions
  if (prev_score != scores_.end() && max_score_it != scores_.end()) {
    graph_[max_score_it->first.phase_1_vertex]
        .allele_info.is_first_in_block = true;
    graph_[max_score_it->first.phase_2_vertex]
        .allele_info.is_first_in_block = true;
  }
}

std::vector<PhasedVariant> DirectPhasing::GetPhasedVariants() const {
  std::vector<PhasedVariant> phased_variants;
  for (int pos : positions_) {
    auto it = vertices_by_position_.find(pos);
    if (it == vertices_by_position_.end()) {
      continue;
    }

    std::array<std::string, 2> bases = {"", ""};
    bool is_first_in_block = false;
    for (const Vertex& v : it->second) {
      const auto& vertex = graph_[v];
      if (vertex.allele_info.phase == 1) {
        bases[0] = vertex.allele_info.bases;
      } else if (vertex.allele_info.phase == 2) {
        bases[1] = vertex.allele_info.bases;
      }
      is_first_in_block = vertex.allele_info.is_first_in_block;
    }
    if (!bases[0].empty() && !bases[1].empty()) {
      phased_variants.push_back({.position = pos,
                                 .phase_1_bases = bases[0],
                                 .phase_2_bases = bases[1],
                                 .is_first_in_block = is_first_in_block});
    }
  }
  return phased_variants;
}

std::vector<int> DirectPhasing::AssignPhasesToReads(
    absl::Span<const nucleus::ReadStruct* const> reads) const {
  // Assign phase reads
  // 1. For each read find all allele the read overlaps.
  // 2. Assign the phase to the read based on the majority phase of all
  // overlapped alleles.
  // Each read is assigned a phase (1,2) or 0 if phase cannot be determined.
  std::vector<int> phases(reads.size(), 0);
  for (int i = 0; i < reads.size(); i++) {
    ReadIndex read_index = read_to_index_.at(ReadKey(*reads[i]));

    // Calculate the number of alleles of each phase the read overlaps.
    auto it = read_to_alleles_.find(read_index);
    if (it != read_to_alleles_.end()) {
      std::array<int, 3> read_phases = {0};

      for (const auto& allele_support : it->second) {
        const Vertex& v = allele_support.vertex;
        read_phases[graph_[v].allele_info.phase]++;
      }
      if (read_phases[1] > read_phases[2] &&
          read_phases[1] >= options_.min_alleles_to_phase()) {
        phases[i] = 1;
      } else if (read_phases[2] > read_phases[1] &&
                 read_phases[2] >= options_.min_alleles_to_phase()) {
        phases[i] = 2;
      } else {
        phases[i] = 0;
      }
    } else {
      phases[i] = 0;
    }
  }
  return phases;
}

void DirectPhasing::InitializeReadMaps(
    absl::Span<const nucleus::ReadStruct* const> reads,
    absl::Span<const nucleus::ReadStruct* const> reads_of_interest) {
  size_t index = 0;
  for (const auto& read : reads) {
    read_to_index_[ReadKey(*read)] = index;
    index_to_read_name_[index] = read->fragment_name;
    index++;
  }
  for (const auto& read : reads_of_interest) {
    read_to_index_[ReadKey(*read)] = index;
    index_to_read_name_[index] = read->fragment_name;
    index++;
  }
}

// From <starting_score> we know the originating vertex. We need to find all the
// reads that support a connection between originating vertex in
// <starting_score> and a new <vertex>.
std::vector<ReadIndex> DirectPhasing::FindSupportingReads(
    const Vertex& vertex, const Score& starting_score, int phase) const {
  CHECK_GE(phase, 0);
  CHECK_LT(phase, kNumOfPhases);
  const VertexInfo& vertex_info = graph_[vertex];
  const std::vector<ReadIndex>& prev_reads = starting_score.read_support[phase];
  std::vector<ReadIndex> reads;
  reads.reserve(std::min(vertex_info.reads.size(), prev_reads.size()));
  std::set_intersection(vertex_info.reads.begin(), vertex_info.reads.end(),
                        prev_reads.begin(), prev_reads.end(),
                        std::back_inserter(reads));
  return reads;
}

DirectPhasing::Score DirectPhasing::CalculateScore(const Edge& edge1,
                                                   const Edge& edge2) const {
  Vertex from_vertices[2] = {edge1.m_source, edge2.m_source};
  Vertex to_vertices[2] = {edge1.m_target, edge2.m_target};

  // The function should not be called if preceding score does not exist.
  // TODO Replace with assert.
  auto prev_it = scores_.find({from_vertices[0], from_vertices[1]});
  if (prev_it == scores_.end()) {
    return Score();
  }

  // Getting a preceding score.
  const Score& prev_score = prev_it->second;

  // Get all reads that support a given path. There are two sets of reads that
  // support each phase. The first set is reads that overlap previous vertex and
  // current vertex. The second set is reads that start at current vertex.
  std::array<std::vector<ReadIndex>, kNumOfPhases> supporting_reads_by_phase;
  for (int phase = 0; phase < kNumOfPhases; phase++) {
    supporting_reads_by_phase[phase] =
        FindSupportingReads(to_vertices[phase], prev_score, phase);
  }

  std::vector<ReadIndex> all_supporting_reads =
      SetUnion(supporting_reads_by_phase[0], supporting_reads_by_phase[1]);
  std::vector<ReadIndex> all_first_allele_reads = SetUnion(
      graph_[to_vertices[0]].first_reads, graph_[to_vertices[1]].first_reads);

  std::array<std::vector<ReadIndex>, kNumOfPhases> read_support_by_phase;
  for (int phase = 0; phase < kNumOfPhases; phase++) {
    // First set is reads that overlap previous vertex and current vertex.
    // Second set is reads that start at current vertex.
    read_support_by_phase[phase] =
        SetUnion(supporting_reads_by_phase[phase],
                 graph_[to_vertices[phase]].first_reads);
  }
  // New score is old score + number of all supporting reads.
  // Reads that start at the new vertex are worth half as much as reads that
  // support the new vertex.
  // TODO Calculate score from mapping quality of supporting reads.
  int score = prev_score.score + all_supporting_reads.size() +
              all_first_allele_reads.size() / 2;
  // At least 2 reads overlapping previous vertex and current vertex are
  // required for each pase.
  if (supporting_reads_by_phase[0].size() < 2 &&
      supporting_reads_by_phase[1].size() < 2) {
    score = prev_score.score;
  }
  return Score{.score = score,
               .from = {from_vertices[0], from_vertices[1]},
               .read_support = {std::move(read_support_by_phase[0]),
                                std::move(read_support_by_phase[1])}};
}

void DirectPhasing::UpdateStartingScore(const std::vector<Vertex>& verts) {
  // Remove all scores that may have been created in previous iterations.
  for (int i = 0; i < verts.size(); i++) {
    for (int j = 0; j < verts.size(); j++) {
      const auto& v1 = verts[i];
      const auto& v2 = verts[j];
      scores_.erase({v1, v2});
    }
  }
  // Iterate all pairs of vertices.
  for (int i = 0; i < verts.size(); i++) {
    for (int j = i; j < verts.size(); j++) {
      const auto& v1 = verts[i];
      const auto& v2 = verts[j];
      const std::vector<ReadIndex>& cur1_support = graph_[v1].reads;
      const std::vector<ReadIndex>& cur2_support = graph_[v2].reads;
      // Score equals the total number of unique supporting reads. If candidate
      // is heterozygous then supporting reads are disjoint sets. If candidate
      // is homozygous then supporting reads are equal sets. With that in mind
      // we can optimzie the union of supporting reads with the following
      // expression.
      int score = (cur1_support == cur2_support)
                      ? cur1_support.size()
                      : cur1_support.size() + cur2_support.size();
      scores_[{v1, v2}] = Score{.score = score,
                                .from = {Vertex(), Vertex()},
                                .read_support = {cur1_support, cur2_support}};
    }
  }
}

std::string DirectPhasing::NormalizeAllele(absl::string_view allele,
                                           absl::string_view ref_bases) const {
  // Allele bases between samples may be represented differently. For
  // example, deletion may be represented as "AAAA->AA" in one sample and
  // "AAA->A" in another. In that case we need to represent the allele in
  // a consistent way. We also need to be able to distinguish between
  // insertions and deletions. We do this by prepending the allele with "+"
  // or "-" sign.
  std::string normalized = std::string(allele);
  if (allele.length() > ref_bases.length()) {  // INS
    normalized = "+";
    normalized.append(allele.substr(ref_bases.length()));
  } else if (allele.length() < ref_bases.length()) {  // DEL
    normalized = "-";
    normalized.append(ref_bases.substr(allele.length()));
  }
  return normalized;
}

std::vector<ReadSupportInfo> DirectPhasing::ReadSupportFromStruct(
    absl::Span<const ReadSupportStruct> read_support) const {
  std::vector<ReadSupportInfo> read_support_infos;
  read_support_infos.reserve(read_support.size());
  absl::flat_hash_set<int> seen_read_indices;
  seen_read_indices.reserve(read_support.size());
  for (const auto& read_support_item : read_support) {
    auto it = read_to_index_.find(read_support_item.read_name);
    if (it != read_to_index_.end() && !read_support_item.is_low_quality &&
        seen_read_indices.insert(it->second).second) {
      read_support_infos.push_back(
          ReadSupportInfo{.read_index = it->second,
                          .is_low_quality = read_support_item.is_low_quality});
    }
  }
  return read_support_infos;
}

DirectPhasing::Vertex DirectPhasing::AddVertex(
    int64_t position, AlleleType allele_type, absl::string_view bases,
    absl::string_view normalized_allele,
    absl::Span<const ReadSupportStruct> reads) {
  Vertex v = boost::add_vertex(
      VertexInfo{
          .allele_info =
              AlleleInfo{.type = allele_type,
                         .position = position,
                         .bases = std::string(bases),
                         .normalized_allele = std::string(normalized_allele),
                         .read_support = ReadSupportFromStruct(reads)},
          .id = next_vertex_id_++},
      graph_);
  return v;
}

DirectPhasing::Edge DirectPhasing::AddEdge(const Vertex& in_vertex,
                                           const Vertex& out_vertex,
                                           float weight) {
  bool was_present;
  Edge edge;
  std::tie(edge, was_present) = boost::edge(in_vertex, out_vertex, graph_);
  if (!was_present) {
    std::tie(edge, std::ignore) =
        boost::add_edge(in_vertex, out_vertex, EdgeInfo{0, next_edge_id_++},
                        graph_);
  }
  EdgeInfo& ei = graph_[edge];
  ei.weight += weight;
  return edge;
}

DirectPhasing::Edge DirectPhasing::AddEdge(const Vertex& in_vertex,
                                           bool is_low_quality_in,
                                           const Vertex& out_vertex,
                                           bool is_low_quality_out) {
  float edge_weight =
      (is_low_quality_in ? 0.25 : 0.5) + (is_low_quality_out ? 0.25 : 0.5);
  return AddEdge(in_vertex, out_vertex, edge_weight);
}

void DirectPhasing::UpdateReadToAllelesMap(const Vertex& v) {
  VertexInfo& vertex_info = graph_[v];
  vertices_by_position_[vertex_info.allele_info.position].push_back(v);

  vertex_info.reads.reserve(vertex_info.allele_info.read_support.size());
  for (auto& read_support_info : vertex_info.allele_info.read_support) {
    bool is_first = (read_to_alleles_.find(read_support_info.read_index) ==
                     read_to_alleles_.end());
    read_support_info.is_first_allele = is_first;
    read_to_alleles_[read_support_info.read_index].push_back(
        AlleleSupport{.is_set = true,
                      .vertex = v,
                      .read_support = ReadSupportInfo{
                          .read_index = read_support_info.read_index,
                          .is_low_quality = read_support_info.is_low_quality,
                          .is_first_allele = is_first,
                      }});
    vertex_info.reads.push_back(read_support_info.read_index);
    if (is_first) {
      vertex_info.first_reads.push_back(read_support_info.read_index);
    }
  }
  SortAndUnique(&vertex_info.reads);
  SortAndUnique(&vertex_info.first_reads);
}

bool DirectPhasing::AddMethylatedRefCandidate(
    const DeepVariantCallStruct& candidate) {
  // Retrieve REF supporting reads.
  const std::vector<ReadSupportStruct>& ref_reads = candidate.ref_support_ext;

  std::vector<ReadSupportStruct> methyl_reads;
  std::vector<ReadSupportStruct> unmethyl_reads;

  // Extract MF from INFO fields.
  float ref_methylation = 0.0f;
  if (!candidate.variant.calls.empty()) {
    auto mf_it = candidate.variant.calls[0].info.find("MF");
    if (mf_it != candidate.variant.calls[0].info.end() &&
        !mf_it->second.empty()) {
      if (!absl::SimpleAtof(mf_it->second[0], &ref_methylation)) {
        ref_methylation = 0.0f;
      }
    }
  }

  // Keep only potentially heterozygous methylation sites.
  if (ref_methylation <= kMinMethylationThreshold ||
      ref_methylation >= kMaxMethylationThreshold) {
    return false;
  }

  // Separate methylated and unmethylated REF reads.
  for (const auto& read : ref_reads) {
    if (read.is_methylated) {
      methyl_reads.push_back(read);
    } else {
      unmethyl_reads.push_back(read);
    }
  }

  std::sort(methyl_reads.begin(), methyl_reads.end(),
            [](const ReadSupportStruct& a, const ReadSupportStruct& b) {
              return a.read_name < b.read_name;
            });

  std::sort(unmethyl_reads.begin(), unmethyl_reads.end(),
            [](const ReadSupportStruct& a, const ReadSupportStruct& b) {
              return a.read_name < b.read_name;
            });

  // Add methylated REF reads.
  // Represent methylation state as "M" (methylated) and "U" (unmethylated),
  // analogous to how alleles are encoded.
  bool candidate_added = false;
  if (!methyl_reads.empty()) {
    UpdateReadToAllelesMap(AddVertex(candidate.variant.start,
                                     AlleleType::REFERENCE, "M", "M",
                                     methyl_reads));
    candidate_added = true;
  }

  // Add unmethylated REF reads.
  if (!unmethyl_reads.empty()) {
    UpdateReadToAllelesMap(AddVertex(candidate.variant.start,
                                     AlleleType::REFERENCE, "U", "U",
                                     unmethyl_reads));
    candidate_added = true;
  }
  return candidate_added;
}

bool DirectPhasing::AddCandidate(const DeepVariantCallStruct& candidate) {
  // Reference sites are included as candidates in
  // CallVariantPosition() only if they have methylated reads.
  // This check for reference site (i.e., the alternate
  // base is ".") helps identify positions where we need to perform phasing for
  // reference sites with methylation-specific signals separately.
  bool is_ref_site = candidate.variant.alternate_bases.size() == 1 &&
                     candidate.variant.alternate_bases[0] == ".";

  if (is_ref_site) {
    return AddMethylatedRefCandidate(candidate);
  }

  // Add alt alleles.
  struct AlleleSupportItem {
    std::string allele;
    std::string real_allele;
    const std::vector<ReadSupportStruct>* read_support;
    bool operator < (const AlleleSupportItem& other) const {
      return allele < other.allele;
    }
  };

  // We need alleles sorted in order to make the algorithm deterministic.
  // Without it alleles order (and therefore phase assignment)
  // is random, but phasing is still correct.
  absl::btree_set<AlleleSupportItem> alleles;
  for (const auto& [allele, read_support] : candidate.allele_support_ext) {
    std::string real_allele =
        NormalizeAllele(allele, candidate.variant.reference_bases);
    if (allele != kUncalledAllele &&
        AlleleFilter(real_allele, candidate.variant.start)) {
      alleles.insert(AlleleSupportItem{allele, real_allele, &read_support});
    }
  }

  const std::vector<ReadSupportStruct>& ref_reads = candidate.ref_support_ext;
  const int unique_ref_reads = UniqueReadCount(ref_reads);

  // Node is created if there are multiple alleles or one allele and enough
  // ref support for ref allele.
  if (alleles.size() > 1 ||
      (alleles.size() == 1 && unique_ref_reads >= kMinRefAlleleDepth)) {
    // Add REF if it has read support.
    if (RefAlleleFilter(candidate.variant.start) &&
        unique_ref_reads >= kMinRefAlleleDepth) {
      UpdateReadToAllelesMap(AddVertex(candidate.variant.start,
                                       AlleleType::REFERENCE, kRef, kRef,
                                       ref_reads));
    }

    for (const auto& allele_support : alleles) {
      UpdateReadToAllelesMap(
          AddVertex(candidate.variant.start,
                    AlleleTypeFromCandidate(allele_support.allele, candidate),
                    allele_support.allele, allele_support.real_allele,
                    *allele_support.read_support));
    }
    return true;
  }
  return false;
}

// Filters out all homozygous candidates and candidates containing indels.
bool CandidateFilter(const DeepVariantCallStruct& candidate,
                     uint32_t* indel_end, bool allow_indels) {
  // If there is only one allele and not enough support for the ref then
  // empirically we can consider this candidate homozygous.
  const int num_called_alleles = absl::c_count_if(
      candidate.allele_support_ext,
      [](const auto& p) { return p.first != kUncalledAllele; });

  if (num_called_alleles <= 1 &&
      UniqueReadCount(candidate.ref_support_ext) < kMinRefAlleleDepth) {
    return false;
  }
  // The test filters out all candidates containing indels.
  for (const auto& [allele, read_support] : candidate.allele_support_ext) {
    if (allele == kUncalledAllele) {
      continue;
    }
    // Allele must not be overlapped by an INDEL and allele has to be a SNP.
    if (!allow_indels) {
      if (candidate.variant.end <= *indel_end ||
          allele.size() != candidate.variant.end - candidate.variant.start) {
        if (*indel_end < candidate.variant.end) {
          *indel_end = candidate.variant.end;
        }
        return false;
      }
    }
  }
  return true;
}

void DirectPhasing::Clear() {
  hom_positions_.clear();
  positions_.clear();
  vertices_by_position_.clear();
  vertex_index_map_.clear();
  scores_.clear();
  read_to_alleles_.clear();
  read_to_index_.clear();
  graph_.clear();
  next_vertex_id_ = 0;
  next_edge_id_ = 0;
}

// Iterate through all candidates in the region. For each potentially
// heterozygous SNP candidate create a graph vertex corresponding to each
// allele. Candidate is heterozygous if there is a ref allele, or there are
// multiple distinctive alt alleles.
void DirectPhasing::Build(
    absl::Span<const DeepVariantCallStruct* const> candidates,
    absl::Span<const nucleus::ReadStruct* const> reads,
    absl::Span<const nucleus::ReadStruct* const> reads_of_interest) {
  Clear();
  InitializeReadMaps(reads, reads_of_interest);

  // Iterate all candidates and create graph nodes.
  // It is assumed that candidates are processed in the position order.
  uint32_t indel_end = 0;
  for (int i = 0; i < candidates.size(); i++) {
    CHECK(candidates[i] != nullptr);
    const auto& candidate = *candidates[i];
    if (i > 0) {
      CHECK_LT(candidates[i - 1]->variant.start, candidate.variant.start);
    }
    if (CandidateFilter(candidate, &indel_end, allow_indels_)) {
      if (AddCandidate(candidate)) {
        // Keep an ordered vector of positions.
        positions_.push_back(candidate.variant.start);
      }
    }
  }  // for candidates

  // Add edges. Edges are created only between consecutive positions.
  // read_to_vert contains a vector of alleles that the read supports. Alleles
  // are sorted by position.
  for (const auto& read_to_vert : read_to_alleles_) {
    bool is_first = true;
    AlleleSupport prev_allele_support;
    for (const auto& allele_support : read_to_vert.second) {
      if (is_first) {
        is_first = false;
        prev_allele_support = allele_support;
        continue;
      }
      CHECK(prev_allele_support.is_set);
      auto pos_it =
          std::lower_bound(positions_.begin(), positions_.end(),
                           graph_[allele_support.vertex].allele_info.position);
      if (pos_it == positions_.begin()) {
        prev_allele_support = allele_support;
        continue;
      }
      int prev_pos = *(--pos_it);
      int prev_allele_pos =
          graph_[prev_allele_support.vertex].allele_info.position;
      if (prev_pos == prev_allele_pos) {
        AddEdge(prev_allele_support.vertex,
                prev_allele_support.read_support.is_low_quality,
                allele_support.vertex,
                allele_support.read_support.is_low_quality);
      }
      prev_allele_support = allele_support;
    }
  }

  // TODO Control Pruning with parameter. It should be off for testing.
  // Also, investigate if it helps the algorithm.
  //  Prune();
  RebuildIndexMap();
}

void DirectPhasing::RebuildIndexMap() {
  RawVertexIndexMap table;
  VertexIterator vi, vend;
  std::tie(vi, vend) = boost::vertices(graph_);
  int index = 0;
  for (; vi != vend; ++vi) {
    table[*vi] = index;
    ++index;
  }
  vertex_index_map_ = table;
}

// Helper functions.
AlleleType AlleleTypeFromCandidate(std::string_view bases,
                                   const DeepVariantCallStruct& candidate) {
  if (bases.size() > candidate.variant.end - candidate.variant.start) {
    return AlleleType::INSERTION;
  }
  if (bases.size() < candidate.variant.end - candidate.variant.start) {
    return AlleleType::DELETION;
  }
  if (bases.size() == candidate.variant.end - candidate.variant.start) {
    return AlleleType::SUBSTITUTION;
  }
  return AlleleType::UNSPECIFIED;
}

int NumOfIndelAlleles(const DeepVariantCallStruct& candidate) {
  return std::count_if(
      candidate.allele_support_ext.begin(), candidate.allele_support_ext.end(),
      [&candidate](const auto& it) {
        return (it.first != kUncalledAllele &&
                (AlleleTypeFromCandidate(it.first, candidate) ==
                     AlleleType::DELETION ||
                 AlleleTypeFromCandidate(it.first, candidate) ==
                     AlleleType::INSERTION));
      });
}

int SubstitutionAllelesDepth(const DeepVariantCallStruct& candidate) {
  int count = 0;
  for (const auto& allele_info_it : candidate.allele_support_ext) {
    if (allele_info_it.first != kUncalledAllele &&
        AlleleTypeFromCandidate(allele_info_it.first, candidate) ==
            AlleleType::SUBSTITUTION) {
      // TODO Low quality reads are included here. To be verified.
      count += UniqueReadCount(allele_info_it.second);
    }
  }
  return count;
}

template <class BoostGraph>
class EdgeLabelWriter {
 public:
  explicit EdgeLabelWriter(const BoostGraph& g) : g_(g) {}

  void operator()(std::ostream& out, const DirectPhasing::Edge e) const {
    DirectPhasing::EdgeInfo ei = g_[e];
    out << "[label=" << ei.weight << "]";
  }

 private:
  const BoostGraph& g_;
};

template <class BoostGraph>
class VertexLabelWriter {
 public:
  explicit VertexLabelWriter(const BoostGraph& g) : g_(g) {}

  void operator()(std::ostream& out, const DirectPhasing::Vertex v) const {
    DirectPhasing::VertexInfo vi = g_[v];
    out << "[label=\"" << vi.allele_info.position
        << " " << vi.allele_info.bases << "\"]";
  }

 private:
  const BoostGraph& g_;
};

DirectPhasing::VertexIndexMap DirectPhasing::IndexMap() const {
  boost::const_associative_property_map<RawVertexIndexMap> vmap(
      vertex_index_map_);
  return vmap;
}

std::string DirectPhasing::GraphViz() const {
  std::stringstream graphviz;
  boost::write_graphviz(
      graphviz,
      graph_,
      VertexLabelWriter<BoostGraph>(graph_),
      EdgeLabelWriter<BoostGraph>(graph_),
      boost::default_writer(),
      IndexMap());
  return graphviz.str();
}

}  // namespace deepvariant
}  // namespace genomics
}  // namespace learning
