# Copyright 2017 Google LLC.
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions
# are met:
#
# 1. Redistributions of source code must retain the above copyright notice,
#    this list of conditions and the following disclaimer.
#
# 2. Redistributions in binary form must reproduce the above copyright
#    notice, this list of conditions and the following disclaimer in the
#    documentation and/or other materials provided with the distribution.
#
# 3. Neither the name of the copyright holder nor the names of its
#    contributors may be used to endorse or promote products derived from this
#    software without specific prior written permission.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
# AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
# IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
# ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
# LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
# CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
# SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
# INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
# CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
# ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
# POSSIBILITY OF SUCH DAMAGE.
"""Correct read alignment by realigning the read to its most likely haplotype.

This is achieved by constructing de-Bruijn graphs in candidate regions with
potential variations, and determining the mostly likely X haplotypes (where X is
the ploidy).
"""

import csv
import dataclasses
import enum
import os
import os.path
from typing import Sequence

from absl import flags
from etils import epath
from google.protobuf import text_format

from deepvariant.protos import realigner_pb2
from deepvariant.realigner import window_selector
from deepvariant.realigner.python import debruijn_graph
from deepvariant.realigner.python import debruijn_graph_exp
from deepvariant.realigner.python import fast_pass_aligner
from deepvariant.vendor import timer
from third_party.nucleus.io import sam
from third_party.nucleus.io.python import range_struct
from third_party.nucleus.io.python import read_struct
from third_party.nucleus.protos import cigar_pb2
from third_party.nucleus.protos import reads_pb2
from third_party.nucleus.util import cigar as cigar_utils
from third_party.nucleus.util import ranges
from third_party.nucleus.util import utils
from third_party.nucleus.util.cigar import READ_ADVANCING_OPS
from third_party.nucleus.util.cigar import REF_ADVANCING_OPS

_UNSET_WS_INT_FLAG = -1


@dataclasses.dataclass(frozen=True)
class CandidateHaplotypes:
  """Encapsulates a list of candidate haplotype sequences for a genomic region.

  Attributes:
    span: The genomic region containing the candidate haplotypes.
    haplotypes: The list of candidate haplotype sequences. Each individual
      haplotype is represented by its nucleotide sequence.
  """

  span: range_struct.RangeStruct
  haplotypes: Sequence[str] = dataclasses.field(default_factory=list)


_WS_USE_WINDOW_SELECTOR_MODEL = flags.DEFINE_bool(
    'ws_use_window_selector_model',
    False,
    'Activate the use of window selector models.',
)
_WS_WINDOW_SELECTOR_MODEL = flags.DEFINE_string(
    'ws_window_selector_model',
    None,
    'Path to a text format proto of the window selector model to use.',
)
_WS_MIN_NUM_SUPPORTING_READS = flags.DEFINE_integer(
    'ws_min_num_supporting_reads',
    _UNSET_WS_INT_FLAG,
    (
        'Minimum number of supporting reads to call a reference position for'
        ' local assembly.'
    ),
)
_WS_MAX_NUM_SUPPORTING_READS = flags.DEFINE_integer(
    'ws_max_num_supporting_reads',
    _UNSET_WS_INT_FLAG,
    (
        'Maximum number of supporting reads to call a reference position for'
        ' local assembly.'
    ),
)
_WS_MIN_MAPQ = flags.DEFINE_integer(
    'ws_min_mapq',
    20,
    (
        'Minimum read alignment quality to consider in calling a reference '
        'position for local assembly.'
    ),
)
_WS_MIN_BASE_QUALITY = flags.DEFINE_integer(
    'ws_min_base_quality',
    20,
    (
        'Minimum base quality to consider in calling a reference position for '
        'local assembly.'
    ),
)
_WS_MIN_WINDOWS_DISTANCE = flags.DEFINE_integer(
    'ws_min_windows_distance',
    80,
    'Minimum distance between candidate windows for local assembly.',
)
_WS_MAX_WINDOW_SIZE = flags.DEFINE_integer(
    'ws_max_window_size',
    1000,
    (
        'Maximum window size to consider for local assembly. Large noisy'
        ' regions are skipped for realignment.'
    ),
)
_REALIGN_ALL = flags.DEFINE_bool(
    'realign_all',
    False,
    'If True, realign all regions. With this options window selector is not'
    'used.',
)
_WS_REGION_EXPANSION_IN_BP = flags.DEFINE_integer(
    'ws_region_expansion_in_bp',
    20,
    (
        'Number of bases to expand the region when calculating windows; larger'
        ' values add overhead but allow larger nearby events to contribute'
        ' evidence for assembling an region even if they are not contained by'
        ' the region.'
    ),
)
_DBG_MIN_K = flags.DEFINE_integer(
    'dbg_min_k', 10, 'Initial k-mer size to build the graph.'
)
_DBG_MAX_K = flags.DEFINE_integer(
    'dbg_max_k',
    101,
    'Maximum k-mer size. Larger k-mer size is used to resolve graph cycles.',
)
_DBG_STEP_K = flags.DEFINE_integer(
    'dbg_step_k', 1, 'Increment size for k to try in resolving graph cycles.'
)
_DBG_MIN_MAPQ = flags.DEFINE_integer(
    'dbg_min_mapq',
    14,
    'Minimum read alignment quality to consider in building the graph.',
)
_DBG_MIN_BASE_QUALITY = flags.DEFINE_integer(
    'dbg_min_base_quality',
    15,
    (
        'Minimum base quality in a k-mer sequence to consider in building the '
        'graph.'
    ),
)
_DBG_MIN_EDGE_WEIGHT = flags.DEFINE_integer(
    'dbg_min_edge_weight',
    2,
    'Minimum number of supporting reads to keep an edge.',
)
_DBG_MAX_NUM_PATHS = flags.DEFINE_integer(
    'dbg_max_num_paths',
    256,
    (
        'Maximum number of paths within a graph to consider for realignment. '
        'Set max_num_paths to 0 to have unlimited number of paths.'
    ),
)
_ALN_MATCH = flags.DEFINE_integer(
    'aln_match', 4, 'Match score (expected to be a non-negative score).'
)
_ALN_MISMATCH = flags.DEFINE_integer(
    'aln_mismatch', 6, 'Mismatch score (expected to be a non-negative score).'
)
_ALN_GAP_OPEN = flags.DEFINE_integer(
    'aln_gap_open',
    8,
    (
        'Gap open score (expected to be a non-negative score). '
        'Score for a gap of length g is -(gap_open + (g - 1) * gap_extend).'
    ),
)
_ALN_GAP_EXTEND = flags.DEFINE_integer(
    'aln_gap_extend',
    2,
    (
        'Gap extend score (expected to be a non-negative score). '
        'Score for a gap of length g is -(gap_open + (g - 1) * gap_extend).'
    ),
)
_ALN_K = flags.DEFINE_integer(
    'aln_k', 23, 'k-mer size used to index target sequence.'
)
_ALN_ERROR_RATE = flags.DEFINE_float(
    'aln_error_rate', 0.01, 'Estimated sequencing error rate.'
)
_REALIGNER_DIAGNOSTICS = flags.DEFINE_string(
    'realigner_diagnostics',
    '',
    (
        'Root directory where the realigner should place diagnostic output'
        ' (such as a dump of the DeBruijn graph, and a log of metrics'
        ' reflecting the graph and  realignment to the haplotypes).  If empty,'
        ' no diagnostics are output.'
    ),
)
_EMIT_REALIGNED_READS = flags.DEFINE_bool(
    'emit_realigned_reads',
    False,
    (
        'If True, we will emit realigned reads if our realigner_diagnostics are'
        ' also enabled.'
    ),
)
_MAX_NUM_MISMATCHES = flags.DEFINE_integer(
    'max_num_mismatches',
    2,
    'Num of maximum allowed mismatches for quick read to haplotype alignment.',
)
_REALIGNMENT_SIMILARITY_THRESHOLD = flags.DEFINE_float(
    'realignment_similarity_threshold',
    0.16934,
    'Similarity threshold used in realigner in Smith-Watermanalignment.',
)
_SPLIT_SKIP_READS = flags.DEFINE_bool(
    'split_skip_reads',
    False,
    (
        'If True, splits reads with large SKIP cigar operations '
        'into individual reads. Resulting read parts that are less than '
        '15 bp are filtered out.'
    ),
)
_KMER_SIZE = flags.DEFINE_integer(
    'kmer_size', 32, 'K-mer size for fast pass alinger reads index.'
)

_USE_EXP_DEBRUIJN_GRAPH = flags.DEFINE_bool(
    'use_exp_debruijn_graph',
    False,
    'If True, use the experimental de Bruijn graph implementation.',
)

_MIN_HAPLOTYPE_LEN = flags.DEFINE_integer(
    'min_haplotype_len',
    0,
    'Minimum length of a haplotype to be considered for realignment. Only used'
    'for the experimental de Bruijn graph implementation.',
)


class RealignmentMode(enum.Enum):
  """Enum for the realignment mode."""

  DEBRUIJN_GRAPH = 1


# Margin added to the reference sequence for the aligner module.
_REF_ALIGN_MARGIN = 200
_REF_ALIGN_MARGIN_EXP = 200

_DEFAULT_MIN_SUPPORTING_READS = 2
_DEFAULT_MAX_SUPPORTING_READS = 300
_ALLELE_COUNT_LINEAR_MODEL_DEFAULT = realigner_pb2.WindowSelectorModel(
    model_type=realigner_pb2.WindowSelectorModel.ALLELE_COUNT_LINEAR,
    allele_count_linear_model=realigner_pb2.WindowSelectorModel.AlleleCountLinearModel(
        bias=-0.683379,
        coeff_soft_clip=2.997000,
        coeff_substitution=-0.086644,
        coeff_insertion=2.493585,
        coeff_deletion=1.795914,
        coeff_reference=-0.059787,
        decision_boundary=3,
    ),
)
_DBG_DISABLE_GRAPH_PRUNING = flags.DEFINE_bool(
    'dbg_disable_graph_pruning',
    False,
    'If True, graph pruning will be disabled.',
)

# Minimum length of read to retain following splitting with --split_skip_reads.
_MIN_SPLIT_LEN = 15

# Minimum number of supporting reads to retain an allele for window selection.
_MIN_ALLELE_SUPPORT = 2

# Padding used when pangenome is trimmed to the realignment window.
_PANGENOME_TRIM_PADDING_BP = 150

# ---------------------------------------------------------------------------
# Set configuration settings.
# ---------------------------------------------------------------------------


def window_selector_config(
    keep_legacy_allele_counter_behavior=False,
    enable_strict_insertion_filter=False,
):
  """Creates a WindowSelectorOptions proto based on input and default settings.

  Args:
    keep_legacy_allele_counter_behavior: bool. If True, keep legacy behavior for
      window selector.
    enable_strict_insertion_filter: bool. If True, filter insertion candidates
      strictly.

  Returns:
    WindowSelectorOptions proto.

  Raises:
    ValueError: If ws_min_num_supporting_reads or ws_max_num_supporting_reads
      are specified and ws_use_window_selector_model is True.
      Or if ws_use_window_selector_model is False and
      ws_window_selector_model is not None.
  """
  if not _WS_USE_WINDOW_SELECTOR_MODEL.value:
    if _WS_WINDOW_SELECTOR_MODEL.value is not None:
      raise ValueError(
          'Cannot specify a ws_window_selector_model '
          'if ws_use_window_selector_model is False.'
      )

    min_num_supporting_reads = (
        _DEFAULT_MIN_SUPPORTING_READS
        if _WS_MIN_NUM_SUPPORTING_READS.value == _UNSET_WS_INT_FLAG
        else _WS_MIN_NUM_SUPPORTING_READS.value
    )
    max_num_supporting_reads = (
        _DEFAULT_MAX_SUPPORTING_READS
        if _WS_MAX_NUM_SUPPORTING_READS.value == _UNSET_WS_INT_FLAG
        else _WS_MAX_NUM_SUPPORTING_READS.value
    )
    window_selector_model = realigner_pb2.WindowSelectorModel(
        model_type=realigner_pb2.WindowSelectorModel.VARIANT_READS,
        variant_reads_model=realigner_pb2.WindowSelectorModel.VariantReadsThresholdModel(
            min_num_supporting_reads=min_num_supporting_reads,
            max_num_supporting_reads=max_num_supporting_reads,
        ),
    )
  else:
    if _WS_MIN_NUM_SUPPORTING_READS.value != _UNSET_WS_INT_FLAG:
      raise ValueError(
          'Cannot use both ws_min_num_supporting_reads and '
          'ws_use_window_selector_model flags.'
      )
    if _WS_MAX_NUM_SUPPORTING_READS.value != _UNSET_WS_INT_FLAG:
      raise ValueError(
          'Cannot use both ws_max_num_supporting_reads and '
          'ws_use_window_selector_model flags.'
      )

    if _WS_WINDOW_SELECTOR_MODEL.value is None:
      window_selector_model = _ALLELE_COUNT_LINEAR_MODEL_DEFAULT
    else:
      with epath.Path(_WS_WINDOW_SELECTOR_MODEL.value).open() as f:
        window_selector_model = text_format.Parse(
            f.read(), realigner_pb2.WindowSelectorModel()
        )

  if (
      window_selector_model.model_type
      == realigner_pb2.WindowSelectorModel.VARIANT_READS
  ):
    model = window_selector_model.variant_reads_model
    if model.max_num_supporting_reads < model.min_num_supporting_reads:
      raise ValueError(
          'ws_min_supporting_reads should be smaller than '
          'ws_max_supporting_reads.'
      )

  ws_config = realigner_pb2.WindowSelectorOptions(
      min_mapq=_WS_MIN_MAPQ.value,
      min_base_quality=_WS_MIN_BASE_QUALITY.value,
      min_windows_distance=_WS_MIN_WINDOWS_DISTANCE.value,
      max_window_size=_WS_MAX_WINDOW_SIZE.value,
      region_expansion_in_bp=_WS_REGION_EXPANSION_IN_BP.value,
      window_selector_model=window_selector_model,
      keep_legacy_behavior=keep_legacy_allele_counter_behavior,
      realign_all=_REALIGN_ALL.value,
      min_allele_support=_MIN_ALLELE_SUPPORT,
      enable_strict_insertion_filter=enable_strict_insertion_filter,
  )

  return ws_config


def realigner_config(
    normalize_reads=False,
    keep_legacy_allele_counter_behavior=False,
    enable_strict_insertion_filter=False,
):
  """Creates a RealignerOptions proto based on input and default settings.

  Args:
    normalize_reads: bool. If True, enable normalize reads for Realigner.
    keep_legacy_allele_counter_behavior: bool. If True, keep legacy behavior for
      window selector.
    enable_strict_insertion_filter: bool. If True, filter insertion candidates
      strictly.

  Returns:
    RealignerOptions proto.
  """
  ws_config = window_selector_config(
      keep_legacy_allele_counter_behavior=keep_legacy_allele_counter_behavior,
      enable_strict_insertion_filter=enable_strict_insertion_filter,
  )

  dbg_config = realigner_pb2.DeBruijnGraphOptions(
      min_k=_DBG_MIN_K.value,
      max_k=_DBG_MAX_K.value,
      step_k=_DBG_STEP_K.value,
      min_mapq=_DBG_MIN_MAPQ.value,
      min_base_quality=_DBG_MIN_BASE_QUALITY.value,
      min_edge_weight=_DBG_MIN_EDGE_WEIGHT.value,
      max_num_paths=_DBG_MAX_NUM_PATHS.value,
      disable_graph_pruning=_DBG_DISABLE_GRAPH_PRUNING.value,
      use_exp_debruijn_graph=_USE_EXP_DEBRUIJN_GRAPH.value,
      min_haplotype_len=_MIN_HAPLOTYPE_LEN.value,
  )

  aln_config = realigner_pb2.AlignerOptions(
      match=_ALN_MATCH.value,
      mismatch=_ALN_MISMATCH.value,
      gap_open=_ALN_GAP_OPEN.value,
      gap_extend=_ALN_GAP_EXTEND.value,
      k=_ALN_K.value,
      error_rate=_ALN_ERROR_RATE.value,
      max_num_of_mismatches=_MAX_NUM_MISMATCHES.value,
      realignment_similarity_threshold=_REALIGNMENT_SIMILARITY_THRESHOLD.value,
      kmer_size=_KMER_SIZE.value,
      force_alignment=False,
      realign_all=_REALIGN_ALL.value,
      use_dbg_exp=_USE_EXP_DEBRUIJN_GRAPH.value,
  )

  diagnostics = realigner_pb2.Diagnostics(
      enabled=bool(_REALIGNER_DIAGNOSTICS.value),
      output_root=_REALIGNER_DIAGNOSTICS.value,
      emit_realigned_reads=_EMIT_REALIGNED_READS.value,
  )

  return realigner_pb2.RealignerOptions(
      ws_config=ws_config,
      dbg_config=dbg_config,
      aln_config=aln_config,
      diagnostics=diagnostics,
      split_skip_reads=_SPLIT_SKIP_READS.value,
      normalize_reads=normalize_reads,
  )


class DiagnosticLogger(object):
  """Writes diagnostic information about the assembler."""

  def __init__(
      self,
      config,
      graph_filename='graph.dot',
      metrics_filename='realigner_metrics.csv',
      realigned_reads_filename='realigned_reads.bam',
  ):
    self.config = config
    self.graph_filename = graph_filename
    self.metrics_filename = metrics_filename
    self.realigned_reads_filename = realigned_reads_filename

    # Setup diagnostics outputs if requested.
    if self.enabled:
      self._csv_file = open(self._root_join(self.metrics_filename), 'w')
      self._csv_writer = csv.writer(self._csv_file)
      self._write_csv_line('window', 'k', 'n_haplotypes', 'time')
    else:
      self._csv_file = None
      self._csv_writer = None

  def close(self):
    if self.enabled:
      assert self._csv_file is not None
      self._csv_file.close()

  @property
  def enabled(self):
    return self.config and self.config.enabled

  def _root_join(self, path: str, makedirs: bool = True) -> str:
    fullpath = os.path.join(self.config.output_root, path)
    subdir = os.path.dirname(fullpath)
    if makedirs and subdir:
      epath.Path(subdir).mkdir(parents=True, exist_ok=True)
    return fullpath

  def _write_csv_line(self, *args):
    assert self.enabled, 'only callable when diagnostics are on'
    assert self._csv_writer is not None
    self._csv_writer.writerow(args)

  def _file_for_region(self, region, sample_name, basename):
    """Returns the path to a file in a region-specific subdirectory."""
    assert self.enabled, 'only callable when diagnostics are on'
    return self._root_join(
        os.path.join(ranges.to_literal(region), f'{sample_name}_{basename}')
    )

  def log_realigned_reads(self, region, reads, sample_role, shared_header=None):
    """Logs, if enabled, the realigned reads for region."""
    if (
        self.enabled
        and self.config.emit_realigned_reads
        and shared_header is not None
    ):
      path = self._file_for_region(
          region, sample_role, self.realigned_reads_filename
      )
      with sam.SamWriter(path, header=shared_header) as writer:
        # For realigned reads, sorting by just looking at starting position is
        # enough.
        for read in sorted(
            reads, key=lambda read: read.alignment.position.position
        ):
          read_proto = reads_pb2.Read()
          read_struct.ReadStructToProto(read_proto, read)
          writer.write(read_proto)

  def log_graph_metrics(
      self,
      region,
      graph,
      candidate_haplotypes,
      graph_building_time,
      sample_role,
  ):
    """Logs, if enabled, graph construction information for region."""
    if self.enabled:
      if graph:
        dest_file = self._file_for_region(
            region, sample_role, self.graph_filename
        )
        with epath.Path(dest_file).open('w') as f:
          f.write(graph.graphviz())
      self._write_csv_line(
          ranges.to_literal(region),
          graph.kmer_size if graph else 'NA',
          len(candidate_haplotypes),
          graph_building_time,
      )


class AssemblyRegion(object):
  """A region to assemble, holding the region Range and the reads.

  It is not safe to directly modify any of the attributes here. Use the accessor
  functions to add a read to the reads.

  Attributes:
    candidate_haplotypes: CandidateHaplotypes for this region.
    reads: list[read_struct.ReadStruct]. Reads for this region.
    region: range_struct.RangeStruct. This is the span of the assembled region
      on the genome.
    read_span: range_struct.RangeStruct. This is the span of reads added to this
      region. The read_span in general is expected to be wider than the region
      itself, since we often include all reads that overlap the region at all.
      It is possible that read_span will be smaller than region, which can
      happen, for example, when we only have reads starts in the middle of the
      region. Here's a picture of when this can happen: ref : acgtACGTACgtgt
      region : ------ read1 : GGa

  read_span: ---
  """

  def __init__(self, candidate_haplotypes):
    self.candidate_haplotypes = candidate_haplotypes
    self.reads = []
    self._read_span = None

  def __str__(self):
    return (
        'AssemblyRegion(region={}, span={}) with {} haplotypes and {} reads'
    ).format(
        ranges.to_literal(self.region),
        ranges.to_literal(self.read_span),
        len(self.haplotypes),
        len(self.reads),
    )

  @property
  def haplotypes(self):
    """Returns the haplotypes list[str] of our candidate_haplotypes."""
    return self.candidate_haplotypes.haplotypes

  @property
  def region(self):
    return self.candidate_haplotypes.span

  @property
  def read_span(self):
    if self._read_span is None and self.reads:
      spans = [utils.read_range(r) for r in self.reads]
      self._read_span = ranges.make_range(
          spans[0].reference_name,
          min(s.start for s in spans),
          max(s.end for s in spans),
      )
    return self._read_span

  def add_read(self, read):
    self.reads.append(read)
    self._read_span = None  # Adding a read invalidates our _read_span cache.


def assign_reads_to_assembled_regions(assembled_regions, reads):
  """Assign each read to the maximally overlapped window.

  Args:
    assembled_regions: list[AssemblyRegion], list of AssemblyRegion to assign
      reads to. Does not assume AssemblyRegion are sorted.
    reads: iterable[learning.genomics.genomics.Read], to be processed. Does not
      assume the reads are sorted.

  Returns:
    [AssemblyRegion], information on assigned reads for each assembled region.
    list[learning.genomics.genomics.Read], the list of unassigned reads.
  """
  regions = [ar.region for ar in assembled_regions]
  unassigned_reads = []
  for read in reads:
    read_range = utils.read_range(read)
    window_i = ranges.find_max_overlapping(read_range, regions)
    if window_i is not None:
      assembled_regions[window_i].add_read(read)
    else:
      unassigned_reads.append(read)
  return unassigned_reads


def copy_read(read, part):
  """Copies a read proto to create a new read part."""
  new_read = read_struct.ReadStruct()
  new_read.CopyFrom(read)

  # Reset alignment information.
  # Note: If long reads will be used here, convert
  # to approach used for read trimming.
  new_read.alignment.Clear()
  new_read.aligned_quality = bytes()
  new_read.aligned_sequence = ''
  new_read.alignment.position.reference_name = (
      read.alignment.position.reference_name
  )
  new_read.alignment.position.reverse_strand = (
      read.alignment.position.reverse_strand
  )
  new_read.alignment.mapping_quality = read.alignment.mapping_quality
  new_read.has_alignment = read.has_alignment
  new_read.fragment_name = f'{new_read.fragment_name}_p{part}'
  return new_read


def split_reads(reads):
  """Splits reads containing SKIP cigar operations into multiple parts."""

  read_split = []
  for read in reads:
    # Check for SKIP operations within the Cigar String
    if not any(
        int(c.operation) == cigar_pb2.CigarUnit.SKIP
        for c in read.alignment.cigar
    ):
      read_split.append(read)
      continue
    part = 0
    new_read = copy_read(read, part)
    new_cigar = []
    # Get alignment position
    read_start = 0
    read_offset = 0
    reference_offset = 0

    for n, cigar in enumerate(read.alignment.cigar):
      on_last_operation = n + 1 == len(read.alignment.cigar)

      c_op = int(cigar.operation)

      if c_op in REF_ADVANCING_OPS:
        # Set position where the first ref op encountered.
        if not new_read.alignment.position.position:
          new_read.alignment.position.position = (
              read.alignment.position.position + reference_offset
          )
        reference_offset += cigar.operation_length

      if c_op in READ_ADVANCING_OPS:
        read_offset += cigar.operation_length

      if c_op != cigar_pb2.CigarUnit.SKIP:
        # Append a new C++ object so the references are detached
        new_op = read_struct.CigarOp()
        new_op.operation = read_struct.CigarOpType(int(cigar.operation))
        new_op.operation_length = cigar.operation_length
        new_cigar.append(new_op)

      if c_op == cigar_pb2.CigarUnit.SKIP or on_last_operation:
        new_read.alignment.cigar = new_cigar
        new_read.aligned_sequence = read.aligned_sequence[
            read_start:read_offset
        ]
        new_read.aligned_quality = read.aligned_quality[read_start:read_offset]
        if len(new_read.aligned_sequence) >= _MIN_SPLIT_LEN:
          read_split.append(new_read)
        if not on_last_operation:
          read_start = read_offset
          part += 1
          new_read = copy_read(read, part)
          new_cigar = []

  return read_split


class Realigner(object):
  """Realign reads in regions to assembled haplotypes.

  This class helps us to realign reads in regions by:

  (1) Create smaller windows in which to operate over the region. These windows
  are created by finding evidence of genetic variation surrounded by stretches
  of reference-matching seqence.

  (2) Build a de-Bruijn assembly graph of the window. Edges are pruned if they
  don't meet the required weight threshold. Every remaining haplotype is listed
  by traversing the graph.

  (3) Realign reads using a Smith-Waterman algorithm to the best candidate
  haplotype and then realign that haplotype to the reference sequence to modify
  the read's alignment.
  """

  def __init__(self, config, ref_reader, shared_header=None):
    """Creates a new Realigner.

    Args:
      config: realigner_pb2.RealignerOptions protobuf.
      ref_reader: GenomeReferenceFai, indexed reference genome to query bases.
      shared_header: header info from the input bam file
    """
    self.config = config
    self.ref_reader = ref_reader
    self.diagnostic_logger = DiagnosticLogger(self.config.diagnostics)
    self.shared_header = shared_header

  def call_debruijn_graph(
      self, windows, reads, sample_role, pangenome_reads=None
  ):
    """Helper function to call debruijn_graph module."""
    windows_haplotypes = []
    # Build and process de-Bruijn graph for each window.
    sam_reader = sam.InMemorySamReader(reads)

    for window in windows:
      if window.end - window.start > self.config.ws_config.max_window_size:
        continue
      if not self.ref_reader.is_valid(window):
        continue
      ref = self.ref_reader.query(window)
      window_reads = list(sam_reader.query(window))

      with timer.Timer() as t:
        if self.config.dbg_config.use_exp_debruijn_graph:

          if pangenome_reads:
            pangenome_trim_region = ranges.make_range(
                window.reference_name,
                max(0, window.start - _PANGENOME_TRIM_PADDING_BP),
                window.end + _PANGENOME_TRIM_PADDING_BP,
            )
            window_pangenome_reads = [
                trim_read(r, pangenome_trim_region) for r in pangenome_reads
            ]
          else:
            window_pangenome_reads = []
          graph = debruijn_graph_exp.build(
              ref, window_reads, self.config.dbg_config, window_pangenome_reads
          )
        else:
          graph = debruijn_graph.build(
              ref, window_reads, self.config.dbg_config
          )

      graph_building_time = t.GetDuration()

      if not graph:
        candidate_haplotypes = [ref]
      else:
        candidate_haplotypes = graph.candidate_haplotypes(
            self.config.dbg_config.min_haplotype_len
        )
      if candidate_haplotypes and candidate_haplotypes != [ref]:
        candidate_haplotypes_info = CandidateHaplotypes(
            span=window,
            haplotypes=candidate_haplotypes,
        )
        windows_haplotypes.append(candidate_haplotypes_info)

      self.diagnostic_logger.log_graph_metrics(
          window,
          graph,
          candidate_haplotypes,
          graph_building_time,
          sample_role,
      )

    return windows_haplotypes

  def call_fast_pass_aligner(self, assembled_region, sample_role='main'):
    """Helper function to call fast pass aligner module."""
    if not assembled_region.reads:
      return []

    contig = assembled_region.region.reference_name
    ref_align_margin = (
        _REF_ALIGN_MARGIN_EXP
        if self.config.dbg_config.use_exp_debruijn_graph
        else _REF_ALIGN_MARGIN
    )
    ref_start = max(
        0,
        min(assembled_region.read_span.start, assembled_region.region.start)
        - ref_align_margin,
    )
    ref_end = min(
        self.ref_reader.contig(contig).n_bases,
        max(assembled_region.read_span.end, assembled_region.region.end)
        + ref_align_margin,
    )

    ref_prefix = self.ref_reader.query(
        ranges.make_range(contig, ref_start, assembled_region.region.start)
    )
    ref = self.ref_reader.query(assembled_region.region)

    # If we can't create the ref suffix then return the original alignments.
    if ref_end <= assembled_region.region.end:
      return assembled_region.reads
    else:
      ref_suffix = self.ref_reader.query(
          ranges.make_range(contig, assembled_region.region.end, ref_end)
      )

    ref_seq = ref_prefix + ref + ref_suffix

    fast_pass_realigner = fast_pass_aligner.FastPassAligner()
    # Read sizes may vary. We need this for realigner initialization and sanity
    # checks.
    self.config.aln_config.read_size = len(
        assembled_region.reads[0].aligned_sequence
    )
    self.config.aln_config.force_alignment = False
    fast_pass_realigner.set_normalize_reads(self.config.normalize_reads)
    fast_pass_realigner.set_options(self.config.aln_config)
    fast_pass_realigner.set_reference(ref_seq)
    fast_pass_realigner.set_ref_start(contig, ref_start)
    fast_pass_realigner.set_ref_prefix_len(len(ref_prefix))
    fast_pass_realigner.set_ref_suffix_len(len(ref_suffix))
    if self.config.dbg_config.use_exp_debruijn_graph:
      fast_pass_realigner.set_haplotypes(assembled_region.haplotypes)
    else:
      fast_pass_realigner.set_haplotypes([
          ref_prefix + target + ref_suffix
          for target in assembled_region.haplotypes
      ])
    fast_pass_realigner.set_contig_length(
        self.ref_reader.contig(contig).n_bases
    )
    if self.config.diagnostics.enabled:
      region_dir = os.path.join(
          self.config.diagnostics.output_root,
          ranges.to_literal(assembled_region.region),
          sample_role,
      )
      epath.Path(region_dir).mkdir(parents=True, exist_ok=True)
      fast_pass_realigner.set_diagnostics_dir(region_dir)

    return fast_pass_realigner.realign_reads(assembled_region.reads)

  def realign_reads(
      self,
      reads,
      region,
      sample_role='main',
      pangenome_reads=None,
  ):
    """Run realigner.

    This is the main function that
      - parses the input reads and reference sequence.
      - select candidate windows for local assembly (WindowSelector (ws)
        module).
        - Windows larger than max_window_size are skipped.
      - build pruned De-Bruijn graph for each candidate window (DeBruijnGraph
        (dbg) module).
        - Graphs with more than max_num_paths candidate haplotypes or
          with reference sequence as the only candidate are skipped.
      - Align reads based on candidate haplotypes (Aligner (aln) module).
      - Output all input reads (whether they required realignment or not).

    Args:
      reads: [read_struct.ReadStruct]. The list of input reads to realign.
      region: range_struct.RangeStruct. Specifies the region on the genome we
        should process.
      sample_role: A string representing the sample role (e.g. 'main', 'joint')
        used for diagnostic outputs.
      pangenome_reads: List of reads from the pangenome sample.

    Returns:
      list[CandidateHaplotypes]. Information on the list of candidate
        haplotypes.
      list[read_struct.ReadStruct]. The realigned reads for the region. NOTE
        THESE READS MAY NO LONGER BE IN THE SAME ORDER AS BEFORE.
    """

    if not reads:
      return [], []

    # Split reads containing SKIP operations.
    if self.config.split_skip_reads:
      reads = split_reads(reads)

    # Compute the windows where we need to assemble in the region.
    candidate_windows = window_selector.select_windows(
        self.config.ws_config, self.ref_reader, reads, region
    )

    # Assemble each of those regions.
    candidate_haplotypes = self.call_debruijn_graph(
        candidate_windows, reads, sample_role, pangenome_reads
    )
    # Create our simple container to store candidate / read mappings.
    assembled_regions = [AssemblyRegion(ch) for ch in candidate_haplotypes]

    # Our realigned_reads start off with all of the unassigned reads.
    realigned_reads = assign_reads_to_assembled_regions(
        assembled_regions, reads
    )

    # Walk over each region and align the reads in that region, adding them to
    # our realigned_reads.
    for assembled_region in assembled_regions:
      realigned_reads.extend(
          self.call_fast_pass_aligner(assembled_region, sample_role)
      )

    self.diagnostic_logger.log_realigned_reads(
        region, realigned_reads, sample_role, self.shared_header
    )

    return candidate_haplotypes, realigned_reads

  def align_to_haplotype(
      self, this_haplotype, haplotypes, prefix, suffix, reads, contig, ref_start
  ):
    """Align reads to a given haplotype, not necessarily the reference.

    Align reads to a graph of haplotypes, reporting the alignments relative
    to a specific haplotype. This allows treating any alternate allele as
    the reference.

    Args:
      this_haplotype: string. Sequence of the haplotype to treat as reference,
        reporting alignments according to its coordinates.
      haplotypes: list of strings. All haplotypes to use in the graph, including
        this_haplotype.
      prefix: string. Sequence to the left of where the haplotypes differ.
      suffix: string. Sequence to the right of where the haplotypes differ.
      reads: reads to align.
      contig: string. Name of the 'reference' to report in read alignments.
      ref_start: integer. Start position of the region to report in read
        alignments. This should mark the beginning of the prefix sequence.

    Returns:
      Reads. Realigned and reported relative to the chosen haplotype.
    """
    if not reads:
      return []
    fast_pass_realigner = fast_pass_aligner.FastPassAligner()
    aln_config = self.config.aln_config
    aln_config.read_size = len(reads[0].aligned_sequence)
    aln_config.force_alignment = True
    fast_pass_realigner.set_options(aln_config)
    fast_pass_realigner.set_reference(prefix + this_haplotype + suffix)
    fast_pass_realigner.set_ref_start(contig, ref_start)

    # Testing found that when the prefix and suffix both go right up to the
    # ref/alt variants, the alignment does not work well, so a margin of 100
    # bases on each side of the variant are used here to pad each
    # haplotype with enough sequence to align against. While some further
    # testing showed this could be reduced, 100 is the only value that has been
    # tested with a full training experiment.
    central_allele_margin = min(len(prefix), len(suffix), 100)
    fast_pass_realigner.set_ref_prefix_len(len(prefix) - central_allele_margin)
    fast_pass_realigner.set_ref_suffix_len(len(suffix) - central_allele_margin)
    extended_haplotypes = [prefix + target + suffix for target in haplotypes]
    fast_pass_realigner.set_haplotypes(extended_haplotypes)
    return fast_pass_realigner.realign_reads(reads)


def _group_cigar_units(cigar):
  """Groups cigar units into Match blocks, Clip blocks, and Indel blocks."""
  blocks = []
  i = 0
  n = len(cigar)
  while i < n:
    unit = cigar[i]
    op = int(unit.operation)
    op_len = unit.operation_length
    advances_ref = op in cigar_utils.REF_ADVANCING_OPS
    advances_read = op in cigar_utils.READ_ADVANCING_OPS

    if advances_ref and advances_read:
      # Match / Sequence match / Sequence mismatch (M, =, X)
      blocks.append({
          'type': 'match',
          'op': op,
          'read_len': op_len,
          'ref_len': op_len,
      })
      i += 1
    elif not advances_ref and not advances_read:
      # Hard clip / Pad (H, P)
      i += 1
    else:
      # Indel operation: either read-only (I, S) or ref-only (D, N)
      # Collect all consecutive indel operations
      indel_ops = []
      read_len = 0
      ref_len = 0
      while i < n:
        curr_unit = cigar[i]
        curr_op = int(curr_unit.operation)
        curr_adv_ref = curr_op in cigar_utils.REF_ADVANCING_OPS
        curr_adv_read = curr_op in cigar_utils.READ_ADVANCING_OPS
        if curr_adv_ref and curr_adv_read:
          break
        if not curr_adv_ref and not curr_adv_read:
          i += 1
          continue
        indel_ops.append(curr_unit)
        if curr_adv_read:
          read_len += curr_unit.operation_length
        if curr_adv_ref:
          ref_len += curr_unit.operation_length
        i += 1

      blocks.append({
          'type': 'indel',
          'ops': indel_ops,
          'read_len': read_len,
          'ref_len': ref_len,
      })
  return blocks


# This implementation addresses an issue in VG mapper that causes large adjacent
# insertions and deletions in cigar strings. When that happens we can end up
# with haplotypes trimmed to empty string, or vice versa - haplotypes that are
# too large to be useful. The algorithm implemented here is aimed to mitigate
# that issue.
def trim_cigar(cigar, ref_trim, ref_length):
  """Trim a cigar string to a certain reference length.

  Args:
    cigar: list of `nucleus.protos.CigarUnit`s of the original read alignment.
    ref_trim: integer. Number of reference bases to trim off the beginning of
      the read.
    ref_length: integer. Number of reference bases to cover with the read, the
      middle part that is not trimmed from the start or end of the read.

  Returns:
    new_cigar: list of `nucleus.protos.CigarUnit`s of the final read alignment,
        after the left and/or right have been trimmed off.
    read_trim: The number of bases of the read that are trimmed off.
    new_read_length: The number of bases of the read that remain after trimming.
        This is different from the final number of reference bases; for example,
        an insertion makes the read longer without affecting the reference.
  """
  # First consume the ref until the trim is covered.
  trim_remaining = ref_trim
  # Then consume the ref until the ref_length is covered.
  ref_to_cover_remaining = ref_length
  read_trim = 0
  new_cigar = []
  new_read_length = 0

  blocks = _group_cigar_units(cigar)

  for block in blocks:
    if trim_remaining == 0 and ref_to_cover_remaining == 0:
      break

    b_type = block['type']

    if b_type == 'match':
      op = block['op']
      ref_len = block['ref_len']
      read_len = block['read_len']

      # 1. Trimming phase
      if trim_remaining > 0:
        if ref_len <= trim_remaining:
          trim_remaining -= ref_len
          read_trim += read_len
          continue
        else:
          ref_trim_here = trim_remaining
          trim_remaining = 0
          read_trim += ref_trim_here
          ref_len -= ref_trim_here
          read_len -= ref_trim_here

      # 2. Covering phase
      if trim_remaining == 0 and ref_to_cover_remaining > 0:
        ref_cover_here = min(ref_to_cover_remaining, ref_len)
        new_cigar.append(
            cigar_pb2.CigarUnit(
                operation=op,  # type: ignore[bad-argument-type]
                operation_length=ref_cover_here,
            )
        )
        new_read_length += ref_cover_here
        ref_to_cover_remaining -= ref_cover_here

    elif b_type == 'indel':
      ops = block['ops']
      ref_len = block['ref_len']
      read_len = block['read_len']

      # Pure insertion (ref_len == 0)
      if ref_len == 0:
        if trim_remaining > 0:
          # Insertion happens before or at the trim point, so it is trimmed.
          read_trim += read_len
        elif trim_remaining == 0 and ref_to_cover_remaining > 0:
          # Insertion is within the window.
          for u in ops:
            new_cigar.append(
                cigar_pb2.CigarUnit(
                    operation=int(u.operation),  # type: ignore[bad-argument-type]
                    operation_length=u.operation_length,
                )
            )
          new_read_length += read_len
        # If trim_remaining == 0 and ref_to_cover_remaining == 0:
        # Insertion is after the window, so ignore it.

      # Pure deletion (read_len == 0)
      elif read_len == 0:
        if trim_remaining > 0:
          if ref_len <= trim_remaining:
            trim_remaining -= ref_len
            continue
          else:
            ref_trim_here = trim_remaining
            trim_remaining = 0
            ref_len -= ref_trim_here

        if trim_remaining == 0 and ref_to_cover_remaining > 0:
          ref_cover_here = min(ref_to_cover_remaining, ref_len)
          del_op = int(ops[0].operation) if ops else cigar_pb2.CigarUnit.DELETE
          new_cigar.append(
              cigar_pb2.CigarUnit(
                  operation=del_op,  # type: ignore[bad-argument-type]
                  operation_length=ref_cover_here,
              )
          )
          ref_to_cover_remaining -= ref_cover_here

      # Combined replacement / indel block (ref_len > 0 and read_len > 0)
      else:
        if trim_remaining > 0:
          ref_trim_here = min(trim_remaining, ref_len)
          read_trim_here = min(
              read_len, round(ref_trim_here * read_len / ref_len)
          )
          read_trim += read_trim_here
          trim_remaining -= ref_trim_here
          ref_len -= ref_trim_here
          read_len -= read_trim_here
          if ref_len == 0:
            read_trim += read_len
            read_len = 0
            continue

        if trim_remaining == 0 and ref_to_cover_remaining > 0 and ref_len > 0:
          ref_cover_here = min(ref_to_cover_remaining, ref_len)
          if ref_cover_here == ref_len:
            read_cover_here = read_len
          else:
            read_cover_here = min(
                read_len, round(ref_cover_here * read_len / ref_len)
            )

          ref_to_cover_remaining -= ref_cover_here
          ref_len -= ref_cover_here
          read_len -= read_cover_here
          new_read_length += read_cover_here

          first_op = int(ops[0].operation)
          if first_op in cigar_utils.REF_ADVANCING_OPS:
            if ref_cover_here > 0:
              new_cigar.append(
                  cigar_pb2.CigarUnit(
                      operation=cigar_pb2.CigarUnit.DELETE,  # type: ignore[bad-argument-type]
                      operation_length=ref_cover_here,
                  )
              )
            if read_cover_here > 0:
              new_cigar.append(
                  cigar_pb2.CigarUnit(
                      operation=cigar_pb2.CigarUnit.INSERT,  # type: ignore[bad-argument-type]
                      operation_length=read_cover_here,
                  )
              )
          else:
            if read_cover_here > 0:
              new_cigar.append(
                  cigar_pb2.CigarUnit(
                      operation=cigar_pb2.CigarUnit.INSERT,  # type: ignore[bad-argument-type]
                      operation_length=read_cover_here,
                  )
              )
            if ref_cover_here > 0:
              new_cigar.append(
                  cigar_pb2.CigarUnit(
                      operation=cigar_pb2.CigarUnit.DELETE,  # type: ignore[bad-argument-type]
                      operation_length=ref_cover_here,
                  )
              )

  return new_cigar, read_trim, new_read_length


def trim_read(read, region):
  """Trim a read down to the part that aligns within a given region.

  The following properties of the read are updated, trimming on both sides as
  necessary to save only the parts of the read that fit fully within the
  region, potentially starting and ending at the region's boundaries:
  - The alignment position (read.alignment.position.position).
  - The read sequence (read.aligned_sequence).
  - Base qualities (read.aligned_quality).
  - The cigar string of the alignment (read.alignment.cigar)

  Args:
    read: A `nucleus.protos.Read` that is aligned to the region.
    region: A `nucleus.protos.Range` region.

  Returns:
    a new `nucleus.protos.Read` trimmed to the region.
  """
  if not read.alignment:
    raise ValueError('Read must already be aligned.')

  read_start = read.alignment.position.position

  trim_left = max(region.start - read_start, 0)

  ref_length = max(0, region.end - max(region.start, read_start))
  new_cigar, read_trim, new_read_length = trim_cigar(
      read.alignment.cigar, trim_left, ref_length
  )

  # Copy everything but aligned_sequence and aligned_quality fields of the read
  # to get all recursive properties and prevent mutating the original.
  new_read = read_struct.ReadStruct()
  new_read.fragment_name = read.fragment_name
  new_read.id = read.id
  new_read.read_group_id = read.read_group_id
  new_read.read_group_set_id = read.read_group_set_id
  new_read.read_number = read.read_number
  new_read.fragment_length = read.fragment_length
  new_read.number_reads = read.number_reads
  for each_info_key in read.info:
    if hasattr(new_read, 'set_info'):
      new_read.set_info(each_info_key, read.get_info_values(each_info_key))
    else:
      new_read.info[each_info_key].CopyFrom(read.info[each_info_key])
  new_read.alignment.position.position = read.alignment.position.position
  new_read.alignment.position.reference_name = (
      read.alignment.position.reference_name
  )
  new_read.alignment.position.reverse_strand = (
      read.alignment.position.reverse_strand
  )
  new_read.alignment.mapping_quality = read.alignment.mapping_quality
  new_read.has_alignment = read.has_alignment
  # Following fields are not needed but we copy them for consistency:
  if read.has_next_mate_position:
    new_read.has_next_mate_position = True
    new_read.next_mate_position.position = read.next_mate_position.position
    new_read.next_mate_position.reference_name = (
        read.next_mate_position.reference_name
    )
    new_read.next_mate_position.reverse_strand = (
        read.next_mate_position.reverse_strand
    )
  new_read.proper_placement = read.proper_placement
  new_read.duplicate_fragment = read.duplicate_fragment
  new_read.failed_vendor_quality_checks = read.failed_vendor_quality_checks
  new_read.secondary_alignment = read.secondary_alignment
  new_read.supplementary_alignment = read.supplementary_alignment

  if trim_left != 0:
    new_read.alignment.position.position = region.start
  # Set aligned_sequence, a string:
  new_read.aligned_sequence = read.aligned_sequence[
      read_trim : read_trim + new_read_length
  ]
  # Set aligned_quality, a string:
  new_read.aligned_quality = read.aligned_quality[
      read_trim : read_trim + new_read_length
  ]

  # Set base_modifications
  # Assign dictionary back as a whole to trigger C++ setter
  new_base_mods = (
      dict(new_read.base_modifications)
      if hasattr(new_read.base_modifications, 'keys')
      else {}
  )
  for key in read.base_modifications:
    new_base_mods[key] = read.base_modifications[key][
        read_trim : read_trim + new_read_length
    ]
  new_read.base_modifications = new_base_mods

  # Direct assignment on a repeated message field is not allowed for protos
  # but for ReadStruct we must assign a list to trigger C++ setter.
  if hasattr(new_read, 'set_info'):  # hacky check to see if it's ReadStruct
    cigar_ops = [
        read_struct.CigarOp(
            operation=read_struct.CigarOpType(c.operation),
            operation_length=c.operation_length,
        )
        for c in new_cigar
    ]
    new_read.alignment.cigar = list(new_read.alignment.cigar) + cigar_ops
  else:
    new_read.alignment.cigar.extend(new_cigar)

  return new_read
