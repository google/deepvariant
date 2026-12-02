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

#ifndef LEARNING_GENOMICS_DEEPVARIANT_REALIGNER_DEBRUIJN_GRAPH_EXP_H_
#define LEARNING_GENOMICS_DEEPVARIANT_REALIGNER_DEBRUIJN_GRAPH_EXP_H_

#include <map>
#include <memory>
#include <queue>
#include <vector>

#include "deepvariant/protos/realigner.pb.h"
#include "absl/container/flat_hash_map.h"
#include "absl/container/flat_hash_set.h"
#include "absl/strings/string_view.h"
#include "absl/types/span.h"
#include "boost/graph/adjacency_list.hpp"
#include "boost/graph/graph_traits.hpp"
#include "third_party/nucleus/io/read_struct.h"
#include "third_party/nucleus/platform/types.h"
#include "third_party/nucleus/protos/reads.pb.h"
#include "third_party/nucleus/util/proto_ptr.h"

namespace learning {
namespace genomics {
namespace deepvariant {

using std::string;

struct VertexInfoExp {
  string kmer;
  int frequency;
};

struct EdgeInfoExp {
  int weight;   // The # of multiedges this edge represents.
  bool is_ref;  // True iff this edge is reflected by the reference sequence.
};

using BoostGraphExp =
    boost::adjacency_list<boost::setS,            // Out edge list type.
                          boost::listS,           // Vertex list type.
                          boost::bidirectionalS,  // Directed graph.
                          VertexInfoExp,          // Vertex label.
                          EdgeInfoExp>;           // EdgeExp label.

using VertexExp = boost::graph_traits<BoostGraphExp>::vertex_descriptor;
using EdgeExp = boost::graph_traits<BoostGraphExp>::edge_descriptor;

struct PathExp {
  std::vector<VertexExp> path;
  double score;
  bool operator<(const PathExp& other) const { return score > other.score; }
};

class DeBruijnGraphExp {
 private:
  using VertexIterator = boost::graph_traits<BoostGraphExp>::vertex_iterator;
  using EdgeIterator = boost::graph_traits<BoostGraphExp>::edge_iterator;
  using AdjacencyIterator =
      boost::graph_traits<BoostGraphExp>::adjacency_iterator;

 public:
  using RawVertexIndexMap = absl::flat_hash_map<VertexExp, int>;
  using VertexIndexMap =
      boost::const_associative_property_map<RawVertexIndexMap>;

  using Options = DeBruijnGraphOptions;

 private:
  // A read prepared once per Build() call and reused for every kmer size k.
  struct PreparedRead {
    // Upper-cased aligned_sequence of the read.
    string bases;
    // Sorted positions in `bases` that cannot be part of a kmer: non-ACGT
    // bases and bases with quality below options.min_base_quality().
    std::vector<int> bad_positions;
  };

  // Returns the reads with mapping_quality >= options.min_mapq() (sample reads
  // first, then pangenome reads, each in input order), prepared for kmer
  // extraction. Building this once avoids re-upper-casing each read and
  // re-scanning it for bad bases for every kmer size tried by Build().
  static std::vector<PreparedRead> PrepareReads(
      absl::Span<const nucleus::ReadStruct* const> reads,
      absl::Span<const nucleus::ReadStruct* const> pangenome_reads,
      const Options& options);

  // Returns whether the graph built from `reads` with kmer size `k` (before
  // pruning) would contain a cycle. This builds only the kmer adjacency, which
  // has exactly the same edges as the full graph, so the answer equals
  // HasCycle() on the full graph, at a fraction of the cost.
  static bool HasCycleForK(absl::Span<const PreparedRead> reads, int k);

  // Convenience method for rebuilding a table usable as the vertex_index_t
  // property that algorithms require.
  void RebuildIndexMap();

  // Accessor for the vertex index table.
  VertexIndexMap IndexMap() const;

  // Ensure a vertex with label kmer is present--adding if necessary.
  VertexExp EnsureVertex(absl::string_view kmer);

  // Look up the vertex with this kmer label.
  VertexExp VertexForKmer(absl::string_view kmer) const;

  // Is this graph cyclic?
  bool HasCycle() const;

  // Private constructor.  Public interface via factory only allows access to
  // acyclic DeBruijn graphs.  Argument `k` is used to construct the graph;
  // filtering settings are taken from options.
  DeBruijnGraphExp(absl::string_view ref, absl::Span<const PreparedRead> reads,
                   const Options& options, int k);

  // Add edge, implicitly adding the vertices if needed.  If such an edge is
  // already present, we merely increment its weight to reflect its "multiedge"
  // degree.
  EdgeExp AddEdge(VertexExp from_vertex, VertexExp to_vertex, bool is_ref);

  // Adds kmers from bases starting at start and stopping at end. We add a kmer
  // at each i from start to end (inclusive), and edges between all sequential
  // kmers. Since the first kmer spans k bases starting at start, start + k must
  // be <= bases.size(). Since the last kmer we add starts at end and is k bases
  // long, end + k <= bases.size() as well. Note that this function tolerates
  // end < 0, which causes the code to return immediately.
  void AddKmersAndEdges(absl::string_view bases, int start, int end,
                        bool is_ref);

  // Add all the edges implied by the given reference string.
  void AddEdgesForReference(absl::string_view ref);

  // Add all the edges implied by the given read (and according to our edge
  // filtering criteria).
  void AddEdgesForRead(const PreparedRead& read);

  // Returns candidate haplotype paths through the graph.  If more that
  // options.max_num_paths paths are found, this will return an empty vector.
  std::vector<PathExp> CandidatePaths() const;

  // Returns candidate haplotype paths through the graph using scoring.
  std::vector<PathExp> CandidatePathsRanked() const;

  // Helper for CandidatePathsRanked. Performs a Depth-First Search (DFS) to
  // find candidate paths. Paths are scored by summing the log10 probabilities
  // of transitions at branch points (where out-degree > 1). The ranking score
  // is a logarithm of the probability and is negative or zero (if there are no
  // branches).
  //
  // The transition probability from vertex `u` to a neighbor `v` is calculated
  // as: frequency(v) / sum(frequency(w) for w in neighbors(u)).
  //
  // Maintains a priority queue of the top paths with the highest scores.
  //
  // `path_visit_counts` holds, for each vertex, how many times it occurs in
  // `current_path`; it is updated together with `current_path` so that
  // revisits (cycles) are detected without rescanning the path.
  void CandidatePathsRankedHelper(
      VertexExp u, const absl::flat_hash_set<VertexExp>& sink_nodes,
      PathExp& current_path,
      absl::flat_hash_map<VertexExp, int>& path_visit_counts,
      std::priority_queue<PathExp>& pq, int& num_paths) const;

  // Returns the string traced by a path through the graph.
  string HaplotypeForPath(const PathExp& path) const;

  // Lite version of Prune(). Only removes isolated vertices (those with zero
  // in-degree and zero out-degree).
  void PruneLite();

  // Returns all vertices with zero in-degree and non-zero out-degree.
  std::vector<VertexExp> StartNodes() const;

  // Returns all vertices with non-zero in-degree and zero out-degree.
  std::vector<VertexExp> SinkNodes() const;

 public:
  // We attempt to build acyclic graphs with increasing kmer size until we
  // achieve an acyclic graph---kmer size starts with options.min_k and goes
  // linearly up to options.max_k, stepping by options.step_k.  If we are able
  // to construct an acyclic DeBruijn graph in this manner, it is returned;
  // otherwise we return nullptr.
  static std::unique_ptr<DeBruijnGraphExp> Build(
      absl::string_view ref,
      const std::vector<const nucleus::ReadStruct*>& reads,
      const Options& options,
      const std::vector<const nucleus::ReadStruct*>& pangenome_reads);

  // Collapses linear paths.
  void Collapse();

  // Returns candidate haplotypes ranked by score.
  std::vector<string> CandidateHaplotypesRanked(
      int min_haplotype_len = 200) const;

  // Gets a GraphViz representation of the graph.
  string GraphViz() const;

  // Gets the kmer size used in this graph.
  int KmerSize() const { return k_; }

 private:
  BoostGraphExp g_;
  Options options_;
  int k_;

  // N.B.: kmer strings are owned by VertexInfoExp objects;
  // map keys are merely pointers.
  absl::flat_hash_map<absl::string_view, VertexExp> kmer_to_vertex_;
  RawVertexIndexMap vertex_index_map_;
};

}  // namespace deepvariant
}  // namespace genomics
}  // namespace learning

#endif  // LEARNING_GENOMICS_DEEPVARIANT_REALIGNER_DEBRUIJN_GRAPH_EXP_H_
