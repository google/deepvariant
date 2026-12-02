# Copyright 2023 Google LLC.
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
"""Module for generating small model examples."""

import collections
from collections.abc import Sequence
import dataclasses
import enum
import functools
import itertools

import tensorflow as tf

from deepvariant.labeler import customized_classes_labeler
from deepvariant.labeler import variant_labeler
from deepvariant.protos import deepvariant_pb2
from deepvariant.python import deep_variant_call_struct
from third_party.nucleus.io import fasta
from third_party.nucleus.io.python import variant_struct
from third_party.nucleus.util import ranges
from third_party.nucleus.util import variant_utils

# Example encoding keys
FEATURES_ENCODED = 'features/encoded'
IDS_ENCODED = 'ids/encoded'
LABEL_ENCODED = 'label/encoded'
GENOTYPE_ENCODED = 'genotype/encoded'


class GenotypeEncoding(enum.Enum):
  REF = 0
  HET = 1
  HOM_ALT = 2


class Haplotype(enum.Enum):
  HP_0 = 0
  HP_1 = 1
  HP_2 = 2


class SmallModelFeature(enum.Enum):
  """Ordered list of features used in the small model."""


class IdentifyingFeature(SmallModelFeature):
  """Features used to identify each candidate."""

  CONTIG = 'contig'
  START = 'start'
  END = 'end'
  REF = 'ref'
  ALT = 'alt'


class TruthFeature(SmallModelFeature):
  """A single truth label for the candidate."""

  GENOTYPE = 'genotype'


class BaseFeature(SmallModelFeature):
  """Set of basic features that can be computed over a subset of reads."""

  NUM_READS_SUPPORTS_REF = 'num_reads_supports_ref'
  NUM_READS_SUPPORTS_ALT = 'num_reads_supports_alt'
  ALT_INDICES_DEPTH = 'alt_indices_depth'
  TOTAL_DEPTH = 'total_depth'
  VARIANT_ALLELE_FREQUENCY = 'variant_allele_frequency'
  ALT_INDICES_VARIANT_ALLELE_FREQUENCY = 'alt_indices_variant_allele_frequency'
  REF_MAPPING_QUALITY = 'ref_mapping_quality'
  ALT_MAPPING_QUALITY = 'alt_mapping_quality'
  REF_BASE_QUALITY = 'ref_base_quality'
  ALT_BASE_QUALITY = 'alt_base_quality'
  REF_REVERSE_STRAND_RATIO = 'ref_reverse_strand_ratio'
  ALT_REVERSE_STRAND_RATIO = 'alt_reverse_strand_ratio'
  TOTAL_DEPTH_WITH_OVERLAPPING_DELETIONS = (
      'total_depth_with_overlapping_deletions'
  )
  VARIANT_ALLELE_FREQUENCY_WITH_OVERLAPPING_DELETIONS = (
      'variant_allele_frequency_with_overlapping_deletions'
  )
  TEST_EXPERIMENTAL_FEATURE = 'test_experimental_feature'


class VariantFeature(SmallModelFeature):
  """Set of features that describe the variant candidate."""

  IS_SNP = 'is_snp'
  IS_INSERTION = 'is_insertion'
  IS_DELETION = 'is_deletion'
  INSERTION_LENGTH = 'insertion_length'
  DELETION_LENGTH = 'deletion_length'
  IS_MULTIALLELIC = 'is_multiallelic'
  IS_MULTIPLE_ALT_ALLELES = 'is_multiple_alt_alleles'


class KmerRunLengthFeature(SmallModelFeature):
  """Set of features describing k-mer run lengths around the variant."""

  K1_UPSTREAM_RUN_LENGTH = 'k1_upstream_run_length'
  K2_UPSTREAM_RUN_LENGTH = 'k2_upstream_run_length'
  K3_UPSTREAM_RUN_LENGTH = 'k3_upstream_run_length'
  K4_UPSTREAM_RUN_LENGTH = 'k4_upstream_run_length'
  K5_UPSTREAM_RUN_LENGTH = 'k5_upstream_run_length'
  K1_DOWNSTREAM_RUN_LENGTH = 'k1_downstream_run_length'
  K2_DOWNSTREAM_RUN_LENGTH = 'k2_downstream_run_length'
  K3_DOWNSTREAM_RUN_LENGTH = 'k3_downstream_run_length'
  K4_DOWNSTREAM_RUN_LENGTH = 'k4_downstream_run_length'
  K5_DOWNSTREAM_RUN_LENGTH = 'k5_downstream_run_length'


ENCODING_BY_GENOTYPE = {
    (0, 0): GenotypeEncoding.REF.value,
    (0, 1): GenotypeEncoding.HET.value,
    (1, 0): GenotypeEncoding.HET.value,
    (1, 1): GenotypeEncoding.HOM_ALT.value,
    (0,): GenotypeEncoding.REF.value,
    (1,): GenotypeEncoding.HOM_ALT.value,
}
FAKE_CANDIDATE = deep_variant_call_struct.DeepVariantCallStruct(
    variant=variant_struct.VariantStruct(alternate_bases=['']),
    allele_support_ext={'': []},
)
DEFAULT_ALT_ALLELE_INDICES = (0,)

# List of features that have not been implemented for models at v1.10.0.
# This is temporary until all models have a config file that specifies their
# features.
# TODO: Remove once all models have a config file.
_EXPERIMENTAL_FEATURES: list[str] = [
    BaseFeature.TOTAL_DEPTH_WITH_OVERLAPPING_DELETIONS.value,
    BaseFeature.VARIANT_ALLELE_FREQUENCY_WITH_OVERLAPPING_DELETIONS.value,
    BaseFeature.TEST_EXPERIMENTAL_FEATURE.value,
    *[feature.value for feature in KmerRunLengthFeature],
]


def _mean_for_attribute(
    read_infos: Sequence[deep_variant_call_struct.ReadSupportStruct],
    attribute_name: str,
    multiplier: int = 1,
) -> int:
  """Calculates the mean of an attribute for a list of reads."""
  if not read_infos:
    return 0
  return (
      multiplier * sum(getattr(r, attribute_name) for r in read_infos)
  ) // len(read_infos)


def _filter_by_haplotype(
    read_infos: Sequence[deep_variant_call_struct.ReadSupportStruct],
    read_phases: dict[str, int],
    haplotype: int | None = None,
) -> Sequence[deep_variant_call_struct.ReadSupportStruct]:
  """Filters the reads by haplotype."""
  return [r for r in read_infos if read_phases.get(r.read_name, 0) == haplotype]


def _filter_by_sample(
    read_infos: Sequence[deep_variant_call_struct.ReadSupportStruct],
    sample_name: str,
) -> Sequence[deep_variant_call_struct.ReadSupportStruct]:
  """Filters the reads by sample."""
  return [r for r in read_infos if r.sample_name == sample_name]


def _get_context_allele_frequency_offsets(
    vaf_context_window_size: int,
) -> Sequence[int]:
  """Returns the list of offsets for the given context window size."""
  if not vaf_context_window_size:
    return []
  half_window_size = vaf_context_window_size // 2
  return list(range(-half_window_size, half_window_size + 1))


def get_set_of_allele_indices(
    candidate: deep_variant_call_struct.DeepVariantCallStruct,
) -> list[tuple[int, ...]]:
  """Returns the complete set of allele indices for the candidate."""
  num_alt_alleles = len(candidate.variant.alternate_bases)
  biallelic = [(i,) for i in range(num_alt_alleles)]
  multiallelic = list(itertools.combinations(range(num_alt_alleles), 2))
  return biallelic + multiallelic  # pyrefly: ignore[bad-return]


def _get_alt_read_infos(
    candidate: deep_variant_call_struct.DeepVariantCallStruct,
    alt_allele_indices: tuple[int, ...],
    allele_support_ext: (
        dict[str, Sequence[deep_variant_call_struct.ReadSupportStruct]] | None
    ) = None,
    alternate_bases: Sequence[str] | None = None,
) -> Sequence[deep_variant_call_struct.ReadSupportStruct]:
  """Returns the read infos for the given allele index, where -1 is ref.

  Args:
    candidate: Candidate variant call struct containing read support maps.
    alt_allele_indices: Tuple of 0-based alternate allele indices to collect.
    allele_support_ext: Optional pre-fetched `candidate.allele_support_ext` map
      to avoid repeated pybind11 container copies.
    alternate_bases: Optional pre-fetched `candidate.variant.alternate_bases`
      sequence to avoid repeated pybind11 copies.

  Returns:
    A list of `ReadSupportStruct` entries supporting the specified alt alleles.
  """
  if allele_support_ext is None:
    allele_support_ext = candidate.allele_support_ext
  if alternate_bases is None:
    alternate_bases = candidate.variant.alternate_bases
  read_infos = []
  for allele_index in alt_allele_indices:
    alt_base = alternate_bases[allele_index]
    if alt_base not in allele_support_ext:
      raise ValueError(f'Alt base "{alt_base}" not found in candidate.')
    read_infos.extend(allele_support_ext[alt_base])
  return read_infos


def get_exclude_alleles(
    candidate: deep_variant_call_struct.DeepVariantCallStruct,
    alt_allele_indices: tuple[int, ...],
) -> list[str]:
  """Returns the list of alleles to exclude from the candidate."""
  return [
      alternate_bases
      for i, alternate_bases in enumerate(candidate.variant.alternate_bases)
      if i not in alt_allele_indices
  ]


_DEFAULT_EXCLUDED_ALT_ALLELES = frozenset(('<*>', '<NON_REF>', '.'))
_BASE_FEATURE_ORDER = tuple(BaseFeature)
_VARIANT_FEATURE_ORDER = tuple(VariantFeature)


@dataclasses.dataclass
class _CandidateReadStats:
  """Pre-aggregated read-support and variant statistics for one candidate.

  Attributes:
    variant: Cached `VariantStruct` for the candidate.
    ref_bases: Reference allele bases string.
    ref_len: Length of `ref_bases` in base pairs.
    alt_bases: List of alternate allele base strings.
    is_biallelic: True if the candidate has exactly one non-symbolic alt allele.
    is_snp_candidate: True if the candidate (all non-symbolic alts) is a SNP.
    is_multiallelic: 1 if the candidate has >1 non-symbolic alt alleles, else 0.
    total_depth: Total read depth across `ref_support_ext` and all entries of
      `allele_support_ext`.
    ref_all: 4-element list `[count, sum_mq, sum_bq, sum_rev]` for all ref
      reads, where `sum_rev` is `100 * num_reverse_strand_reads`.
    ref_by_sample: Mapping from sample name to `[count, sum_mq, sum_bq,
      sum_rev]` for ref reads of that sample.
    ref_by_sample_hp: Mapping from `(sample_name, haplotype)` to `[count,
      sum_mq, sum_bq, sum_rev]` for ref reads of that sample and haplotype.
    alt_all: Per-alt-allele list of `[count, sum_mq, sum_bq, sum_rev]`.
    alt_by_sample: Per-alt-allele mapping from sample name to `[count, sum_mq,
      sum_bq, sum_rev]`.
    alt_by_sample_hp: Per-alt-allele mapping from `(sample_name, haplotype)` to
      `[count, sum_mq, sum_bq, sum_rev]`.
    vaf_by_pos: Cached `allele_frequency_at_position` map for context VAFs.
  """

  variant: variant_struct.VariantStruct
  ref_bases: str
  ref_len: int
  alt_bases: list[str]
  is_biallelic: bool
  is_snp_candidate: bool
  is_multiallelic: int
  total_depth: int
  ref_all: list[int]
  ref_by_sample: dict[str, list[int]]
  ref_by_sample_hp: dict[tuple[str, int], list[int]]
  alt_all: list[list[int]]
  alt_by_sample: list[dict[str, list[int]]]
  alt_by_sample_hp: list[dict[tuple[str, int], list[int]]]
  vaf_by_pos: dict[int, int]


def _accumulate_group_read_stats(
    reads: Sequence[deep_variant_call_struct.ReadSupportStruct],
    sample_names: Sequence[str],
    multi_sample: bool,
    expand_by_haplotype: bool,
    read_phases: dict[str, int] | None,
) -> tuple[list[int], dict[str, list[int]], dict[tuple[str, int], list[int]]]:
  """Accumulates read counts and quality sums in a single pass over `reads`.

  Args:
    reads: Sequence of `ReadSupportStruct` objects to summarize.
    sample_names: Configured sample names in the factory.
    multi_sample: Whether per-sample statistics should be accumulated.
    expand_by_haplotype: Whether per-(sample, haplotype) statistics should be
      accumulated.
    read_phases: Optional mapping from read name to haplotype integer (0, 1, 2).
      When None, haplotype filtering is not applied, matching `FeatureEncoder`.

  Returns:
    A 3-tuple `(all_stats, by_sample, by_sample_hp)` where each stats entry is a
    4-element list `[count, sum_mapping_quality, sum_base_quality,
    sum_reverse_strand_x100]`.
  """
  total_count = len(reads)
  total_mq = 0
  total_bq = 0
  total_rev = 0
  need_sample_buckets = multi_sample or expand_by_haplotype
  by_sample: dict[str, list[int]] = (
      {s: [0, 0, 0, 0] for s in sample_names} if need_sample_buckets else {}
  )
  use_hp_filter = expand_by_haplotype and read_phases is not None
  by_sample_hp: dict[tuple[str, int], list[int]] = {}
  if use_hp_filter:
    for s in sample_names:
      for hp in Haplotype:
        by_sample_hp[(s, hp.value)] = [0, 0, 0, 0]

  if not need_sample_buckets:
    for r in reads:
      total_mq += r.mapping_quality
      total_bq += r.average_base_quality
      if r.is_reverse_strand:
        total_rev += 100
    return [total_count, total_mq, total_bq, total_rev], by_sample, by_sample_hp

  for r in reads:
    mq = r.mapping_quality
    bq = r.average_base_quality
    rev = 100 if r.is_reverse_strand else 0
    total_mq += mq
    total_bq += bq
    total_rev += rev
    s = r.sample_name
    s_stats = by_sample.get(s)
    if s_stats is not None:
      s_stats[0] += 1
      s_stats[1] += mq
      s_stats[2] += bq
      s_stats[3] += rev
      if use_hp_filter:
        hp = read_phases.get(r.read_name, 0)  # pyrefly: ignore[missing-attribute]
        hp_stats = by_sample_hp.get((s, hp))
        if hp_stats is not None:
          hp_stats[0] += 1
          hp_stats[1] += mq
          hp_stats[2] += bq
          hp_stats[3] += rev

  # Match FeatureEncoder behavior when sample name is empty string (no sample
  # filter applied) or when read_phases is None (no haplotype filter applied).
  if '' in by_sample:
    by_sample[''] = [total_count, total_mq, total_bq, total_rev]
    if use_hp_filter:
      for hp in Haplotype:
        by_sample_hp[('', hp.value)] = [0, 0, 0, 0]
      for r in reads:
        hp = read_phases.get(r.read_name, 0)  # pyrefly: ignore[missing-attribute]
        hp_stats = by_sample_hp.get(('', hp))
        if hp_stats is not None:
          hp_stats[0] += 1
          hp_stats[1] += r.mapping_quality
          hp_stats[2] += r.average_base_quality
          if r.is_reverse_strand:
            hp_stats[3] += 100
  if expand_by_haplotype and read_phases is None:
    for s in sample_names:
      s_val = (
          by_sample[s] if s else [total_count, total_mq, total_bq, total_rev]
      )
      for hp in Haplotype:
        by_sample_hp[(s, hp.value)] = list(s_val)

  return [total_count, total_mq, total_bq, total_rev], by_sample, by_sample_hp


def _sum_alt_stats(
    per_alt_stats: Sequence[list[int]],
    alt_allele_indices: tuple[int, ...],
) -> list[int]:
  """Sums `[count, sum_mq, sum_bq, sum_rev]` across `alt_allele_indices`.

  Args:
    per_alt_stats: Sequence of 4-element stat lists indexed by alt allele index.
    alt_allele_indices: Tuple of alt allele indices to combine.

  Returns:
    A 4-element list `[count, sum_mq, sum_bq, sum_rev]`.
  """
  if len(alt_allele_indices) == 1:
    return per_alt_stats[alt_allele_indices[0]]
  c = 0
  mq = 0
  bq = 0
  rev = 0
  for idx in alt_allele_indices:
    s = per_alt_stats[idx]
    c += s[0]
    mq += s[1]
    bq += s[2]
    rev += s[3]
  return [c, mq, bq, rev]


def _compute_base_feature_values(
    ref_stats: list[int],
    alt_stats: list[int],
    total_dp: int,
    num_overlapping_deletion_alleles: int = 0,
    include_experimental: bool = False,
) -> list[int]:
  """Computes `BaseFeature` integer values from pre-accumulated read stats.

  Args:
    ref_stats: 4-element list `[count, sum_mq, sum_bq, sum_rev]` for ref reads.
    alt_stats: 4-element list `[count, sum_mq, sum_bq, sum_rev]` for alt reads.
    total_dp: Total candidate read depth across all alleles and samples.
    num_overlapping_deletion_alleles: Count of overlapping deletion alleles at
      the candidate start position.
    include_experimental: If True, appends the 3 experimental `BaseFeature`
      values (`total_depth_with_overlapping_deletions`,
      `variant_allele_frequency_with_overlapping_deletions`,
      `test_experimental_feature`).

  Returns:
    List of 12 (or 15 when `include_experimental=True`) integer feature values
    in `BaseFeature` enum declaration order.
  """
  ref_c, ref_mq, ref_bq, ref_rev = ref_stats
  alt_c, alt_mq, alt_bq, alt_rev = alt_stats
  alt_dp = ref_c + alt_c
  values = [
      ref_c,
      alt_c,
      alt_dp,
      total_dp,
      (100 * alt_c // total_dp) if total_dp else 0,
      (100 * alt_c // alt_dp) if alt_dp else 0,
      (ref_mq // ref_c) if ref_c else 0,
      (alt_mq // alt_c) if alt_c else 0,
      (ref_bq // ref_c) if ref_c else 0,
      (alt_bq // alt_c) if alt_c else 0,
      (ref_rev // ref_c) if ref_c else 0,
      (alt_rev // alt_c) if alt_c else 0,
  ]
  if include_experimental:
    dp_ovl = total_dp + num_overlapping_deletion_alleles
    values.extend([
        dp_ovl,
        (100 * alt_c // dp_ovl) if dp_ovl else 0,
        0,
    ])
  return values


def _compute_variant_feature_values(
    ref_len: int,
    alt_bases: Sequence[str],
    alt_allele_indices: tuple[int, ...],
    is_multiallelic: int,
) -> list[int]:
  """Computes the 7 `VariantFeature` values in `VariantFeature` enum order.

  Args:
    ref_len: Length of the candidate's reference bases.
    alt_bases: Sequence of alternate allele strings for the candidate.
    alt_allele_indices: Tuple of active alt allele indices for this example.
    is_multiallelic: Precomputed `int(variant_utils.is_multiallelic(variant))`.

  Returns:
    List of 7 integer values corresponding to `VariantFeature` enum order.
  """
  if len(alt_allele_indices) == len(alt_bases):
    relevant_alts = alt_bases
  else:
    excluded = {
        alt_bases[i]
        for i in range(len(alt_bases))
        if i not in alt_allele_indices
    }
    relevant_alts = [a for a in alt_bases if a not in excluded]

  if relevant_alts:
    is_snp = int(ref_len == 1 and all(len(a) == 1 for a in relevant_alts))
    is_ins = int(all(ref_len < len(a) for a in relevant_alts))
    is_del = int(all(ref_len > len(a) for a in relevant_alts))
  else:
    is_snp = 0
    is_ins = 0
    is_del = 0

  ins_len = max(0, max(len(alt_bases[i]) - ref_len for i in alt_allele_indices))
  del_len = max(0, max(ref_len - len(alt_bases[i]) for i in alt_allele_indices))
  return [
      is_snp,
      is_ins,
      is_del,
      ins_len,
      del_len,
      is_multiallelic,
      int(len(alt_allele_indices) > 1),
  ]


def compute_kmer_run_length(
    sequence: str, k: int, direction: str = 'downstream'
) -> int:
  """Calculates the run length of the seed k-mer adjacent to the boundary."""
  if len(sequence) < k:
    return 0

  if direction == 'downstream':
    pattern = sequence[:k]
    count = 0
    idx = 0
    while idx + k <= len(sequence) and sequence[idx : idx + k] == pattern:
      count += 1
      idx += k
    return count
  elif direction == 'upstream':
    pattern = sequence[-k:]
    count = 0
    idx = len(sequence)
    while idx - k >= 0 and sequence[idx - k : idx] == pattern:
      count += 1
      idx -= k
    return count
  else:
    raise ValueError(f'Invalid direction: {direction}')


class FeatureEncoder:
  """Class for encoding small model features for a single candidate."""

  def __init__(
      self,
      candidate: deep_variant_call_struct.DeepVariantCallStruct,
      alt_allele_indices: tuple[int, ...],
      num_overlapping_deletion_alleles: int,
      sample: str | None = None,
      haplotype: int | None = None,
      read_phases: dict[str, int] | None = None,
      ref_reader: fasta.FastaReader | fasta.IndexedFastaReader | None = None,
  ):
    """Initializes the feature encoder.

    Args:
      candidate: the candidate struct from which to extract the feature.
      alt_allele_indices: the indices of the alt alleles to consider when
        computing the feature values.
      num_overlapping_deletion_alleles: the number of overlapping deletion
        alleles in the candidate.
      sample: (optional) the sample name to use for filtering reads.
      haplotype: (optional) the haplotype tag to use for filtering reads.
      read_phases: (optional) a dictionary of read names to haplotype phases.
      ref_reader: (optional) fasta reader for querying reference bases.
    """
    self.candidate = candidate
    self.haplotype = haplotype
    self.ref_reader = ref_reader
    self.alt_allele_indices = alt_allele_indices
    ref_support_ext = list(self.candidate.ref_support_ext)
    allele_support_ext = self.candidate.allele_support_ext
    alternate_bases = list(self.candidate.variant.alternate_bases)
    self._total_depth = len(ref_support_ext) + sum(
        len(r) for r in allele_support_ext.values()
    )
    self.ref_read_infos = ref_support_ext
    self.alt_read_infos = _get_alt_read_infos(
        candidate,
        self.alt_allele_indices,
        allele_support_ext=allele_support_ext,
        alternate_bases=alternate_bases,
    )
    self.all_alt_read_infos = _get_alt_read_infos(
        candidate,
        tuple(range(len(alternate_bases))),
        allele_support_ext=allele_support_ext,
        alternate_bases=alternate_bases,
    )
    if sample:
      self.ref_read_infos = _filter_by_sample(self.ref_read_infos, sample)
      self.alt_read_infos = _filter_by_sample(self.alt_read_infos, sample)
      self.all_alt_read_infos = _filter_by_sample(
          self.all_alt_read_infos, sample
      )
    if haplotype is not None and read_phases is not None:
      self.ref_read_infos = _filter_by_haplotype(
          self.ref_read_infos, read_phases, haplotype
      )
      self.alt_read_infos = _filter_by_haplotype(
          self.alt_read_infos, read_phases, haplotype
      )
      self.all_alt_read_infos = _filter_by_haplotype(
          self.all_alt_read_infos, read_phases, haplotype
      )
    self.ref_read_infos_count = len(self.ref_read_infos)
    self.alt_read_infos_count = len(self.alt_read_infos)
    self.all_alt_read_infos_count = len(self.all_alt_read_infos)
    self.exclude_alleles = [
        alt_base
        for i, alt_base in enumerate(alternate_bases)
        if i not in alt_allele_indices
    ]
    self.num_overlapping_deletion_alleles = num_overlapping_deletion_alleles
    self._cached_full_ref_bases: str | None = None

  def _get_contig(self) -> str:
    """Returns the contig of the candidate."""
    return self.candidate.variant.reference_name

  def _get_start(self) -> str:
    """Returns the start position of the candidate."""
    return str(self.candidate.variant.start)

  def _get_end(self) -> str:
    """Returns the end position of the candidate."""
    return str(self.candidate.variant.end)

  def _get_ref(self) -> str:
    """Returns the reference base of the candidate."""
    return self.candidate.variant.reference_bases

  def _get_alt(self) -> str:
    """Returns the first alternate base of the candidate."""
    return '|'.join(
        self.candidate.variant.alternate_bases[allele_index]
        for allele_index in self.alt_allele_indices
    )

  def _get_num_reads_supports_ref(self) -> int:
    """Returns the number of reads supporting the reference base."""
    return self.ref_read_infos_count

  def _get_num_reads_supports_alt(self) -> int:
    """Returns the number of reads supporting the alternate base."""
    return self.alt_read_infos_count

  def _get_alt_indices_depth(self) -> int:
    """Returns the depth of the alt indices."""
    return self.ref_read_infos_count + self.alt_read_infos_count

  def _get_total_depth(self) -> int:
    """Returns the total depth of the candidate."""
    return self._total_depth

  def _get_total_depth_with_overlapping_deletions(self) -> int:
    """Returns the total depth of the candidate."""
    return self._get_total_depth() + self.num_overlapping_deletion_alleles

  def _get_alt_indices_variant_allele_frequency(self) -> int:
    """Returns the ref allele frequency of the candidate."""
    dp = self._get_alt_indices_depth()
    if dp == 0:
      return 0
    return 100 * self.alt_read_infos_count // dp

  def _get_variant_allele_frequency(self) -> int:
    """Returns the variant allele frequency of the candidate."""
    dp = self._get_total_depth()
    if dp == 0:
      return 0
    return 100 * self.alt_read_infos_count // dp

  def _get_variant_allele_frequency_with_overlapping_deletions(
      self,
  ) -> int:
    """Returns the variant allele frequency of the candidate."""
    dp = self._get_total_depth_with_overlapping_deletions()
    if dp == 0:
      return 0
    return 100 * self.alt_read_infos_count // dp

  def _get_ref_mapping_quality(self) -> int:
    """Returns the mapping quality of the candidate."""
    return _mean_for_attribute(self.ref_read_infos, 'mapping_quality')

  def _get_alt_mapping_quality(self) -> int:
    """Returns the mapping quality of the candidate."""
    return _mean_for_attribute(self.alt_read_infos, 'mapping_quality')

  def _get_ref_base_quality(self) -> int:
    """Returns the mapping quality of the candidate."""
    return _mean_for_attribute(self.ref_read_infos, 'average_base_quality')

  def _get_alt_base_quality(self) -> int:
    """Returns the mapping quality of the candidate."""
    return _mean_for_attribute(self.alt_read_infos, 'average_base_quality')

  def _get_ref_reverse_strand_ratio(self) -> int:
    """Returns the reverse strand ratio of the candidate."""
    return _mean_for_attribute(
        self.ref_read_infos, 'is_reverse_strand', multiplier=100
    )

  def _get_alt_reverse_strand_ratio(self) -> int:
    """Returns the reverse strand ratio of the candidate."""
    return _mean_for_attribute(
        self.alt_read_infos, 'is_reverse_strand', multiplier=100
    )

  def _get_is_snp(self) -> int:
    """Returns 1 if the candidate is a SNP, 0 otherwise."""
    return int(
        variant_utils.is_snp(self.candidate.variant, self.exclude_alleles)
    )

  def _get_is_insertion(self) -> int:
    """Returns 1 if the candidate is an insertion, 0 otherwise."""
    return int(
        variant_utils.variant_is_insertion(
            self.candidate.variant, self.exclude_alleles
        )
    )

  def _get_is_deletion(self) -> int:
    """Returns 1 if the candidate is an insertion, 0 otherwise."""
    return int(
        variant_utils.variant_is_deletion(
            self.candidate.variant, self.exclude_alleles
        )
    )

  def _get_is_multiallelic(self) -> int:
    """Returns 1 if the candidate is a multiallelic, 0 otherwise."""
    return int(variant_utils.is_multiallelic(self.candidate.variant))

  def _get_insertion_length(self) -> int:
    """Returns the insertion length of the candidate."""
    insertion_lengths = [
        len(self.candidate.variant.alternate_bases[i])
        - len(self.candidate.variant.reference_bases)
        for i in self.alt_allele_indices
    ]
    return max(0, max(insertion_lengths))

  def _get_deletion_length(self) -> int:
    """Returns the deletion length of the candidate."""
    deletion_lengths = [
        len(self.candidate.variant.reference_bases)
        - len(self.candidate.variant.alternate_bases[i])
        for i in self.alt_allele_indices
    ]
    return max(0, max(deletion_lengths))

  def _get_is_multiple_alt_alleles(self) -> int:
    """Returns the length of the alt allele indices."""
    return int(len(self.alt_allele_indices) > 1)

  def _genotype_label(self, label: variant_labeler.VariantLabel) -> int:
    """Returns the genotype of the candidate."""
    if variant_utils.is_biallelic(self.candidate.variant):
      return ENCODING_BY_GENOTYPE[label.genotype]  # pyrefly: ignore[bad-index]
    return label.label_for_alt_alleles(self.alt_allele_indices)

  def encode_base_feature(
      self,
      feature: BaseFeature,
  ) -> int:
    """Encodes the given base feature for the candidate.

    Args:
      feature: specifies which feature to extract

    Returns:
      The extracted value for that base feature for the candidate.
    """
    if feature == BaseFeature.NUM_READS_SUPPORTS_REF:
      return self._get_num_reads_supports_ref()
    elif feature == BaseFeature.NUM_READS_SUPPORTS_ALT:
      return self._get_num_reads_supports_alt()
    elif feature == BaseFeature.ALT_INDICES_DEPTH:
      return self._get_alt_indices_depth()
    elif feature == BaseFeature.TOTAL_DEPTH:
      return self._get_total_depth()
    elif feature == BaseFeature.ALT_INDICES_VARIANT_ALLELE_FREQUENCY:
      return self._get_alt_indices_variant_allele_frequency()
    elif feature == BaseFeature.VARIANT_ALLELE_FREQUENCY:
      return self._get_variant_allele_frequency()
    elif feature == BaseFeature.REF_MAPPING_QUALITY:
      return self._get_ref_mapping_quality()
    elif feature == BaseFeature.ALT_MAPPING_QUALITY:
      return self._get_alt_mapping_quality()
    elif feature == BaseFeature.REF_BASE_QUALITY:
      return self._get_ref_base_quality()
    elif feature == BaseFeature.ALT_BASE_QUALITY:
      return self._get_alt_base_quality()
    elif feature == BaseFeature.REF_REVERSE_STRAND_RATIO:
      return self._get_ref_reverse_strand_ratio()
    elif feature == BaseFeature.ALT_REVERSE_STRAND_RATIO:
      return self._get_alt_reverse_strand_ratio()
    elif feature == BaseFeature.TOTAL_DEPTH_WITH_OVERLAPPING_DELETIONS:
      return self._get_total_depth_with_overlapping_deletions()
    elif (
        feature
        == BaseFeature.VARIANT_ALLELE_FREQUENCY_WITH_OVERLAPPING_DELETIONS
    ):
      return self._get_variant_allele_frequency_with_overlapping_deletions()
    elif feature == BaseFeature.TEST_EXPERIMENTAL_FEATURE:
      return 0
    else:
      raise ValueError(f'{feature.value} does not map to a callable.')

  def encode_variant_feature(
      self,
      feature: VariantFeature,
  ) -> int:
    """Encodes the given variant feature for the candidate.

    Args:
      feature: specifies which feature to extract

    Returns:
      The extracted value for that variant feature for the candidate.
    """
    if feature == VariantFeature.IS_SNP:
      return self._get_is_snp()
    elif feature == VariantFeature.IS_INSERTION:
      return self._get_is_insertion()
    elif feature == VariantFeature.IS_DELETION:
      return self._get_is_deletion()
    elif feature == VariantFeature.INSERTION_LENGTH:
      return self._get_insertion_length()
    elif feature == VariantFeature.DELETION_LENGTH:
      return self._get_deletion_length()
    elif feature == VariantFeature.IS_MULTIALLELIC:
      return self._get_is_multiallelic()
    elif feature == VariantFeature.IS_MULTIPLE_ALT_ALLELES:
      return self._get_is_multiple_alt_alleles()
    else:
      raise ValueError(f'{feature.value} does not map to a callable.')

  def encode_kmer_run_length_feature(
      self,
      feature: KmerRunLengthFeature,
  ) -> int:
    """Encodes the given k-mer run length feature for the candidate."""
    if self.ref_reader is None:
      return 0

    contig = self.candidate.variant.reference_name
    start = self.candidate.variant.start
    ref_len = len(self.candidate.variant.reference_bases)

    up_start = max(0, start - 100)
    down_end = start + ref_len + 100
    if hasattr(self.ref_reader, 'contig'):
      try:
        contig_nbp = self.ref_reader.contig(contig).n_bases
        down_end = min(down_end, contig_nbp)
      except (AttributeError, KeyError, ValueError):
        pass

    if up_start >= down_end:
      return 0

    if self._cached_full_ref_bases is None:
      region = ranges.make_range(contig, up_start, down_end)
      if hasattr(self.ref_reader, 'is_valid') and not self.ref_reader.is_valid(
          region
      ):
        return 0
      self._cached_full_ref_bases = self.ref_reader.query(region)
    full_ref_bases = self._cached_full_ref_bases

    parts = feature.value.split('_')
    k = int(parts[0][1:])
    direction = parts[1]

    match direction:
      case 'upstream':
        ref_bases = full_ref_bases[: (start - up_start)]
        return compute_kmer_run_length(ref_bases, k, direction='upstream')
      case 'downstream':
        ref_bases = full_ref_bases[(start - up_start + ref_len) :]
        return compute_kmer_run_length(ref_bases, k, direction='downstream')
      case _:
        raise ValueError(f'Invalid direction in feature {feature.value}')

  def encode_identifying_feature(
      self,
      feature: IdentifyingFeature,
  ) -> str:
    """Encodes the given identifying feature for the candidate.

    Args:
      feature: specifies which feature to extract

    Returns:
      The extracted value for that identifying feature for the candidate.
    """
    if feature == IdentifyingFeature.CONTIG:
      return self._get_contig()
    elif feature == IdentifyingFeature.START:
      return self._get_start()
    elif feature == IdentifyingFeature.END:
      return self._get_end()
    elif feature == IdentifyingFeature.REF:
      return self._get_ref()
    elif feature == IdentifyingFeature.ALT:
      return self._get_alt()
    else:
      raise ValueError(f'{feature.value} does not map to a callable.')

  def encode_variant_allele_frequency_at_position(
      self,
      vaf_context_window_size: int,
  ) -> dict[str, int]:
    """Returns the VAF for the candidate at the given position.

    Args:
      vaf_context_window_size: the context window size to use for the VAF.

    Returns:
      A dictionary mapping context VAF feature names to values.
    """
    if not vaf_context_window_size:
      return {}
    allele_frequencies_at_positions = {}
    vaf_by_pos = self.candidate.allele_frequency_at_position
    start = self.candidate.variant.start
    for offset in _get_context_allele_frequency_offsets(
        vaf_context_window_size
    ):
      position = start + offset
      direction = 'minus' if offset < 0 else 'plus'
      feature_name = f'variant_allele_frequency_at_{direction}_{abs(offset)}'
      allele_frequencies_at_positions[feature_name] = vaf_by_pos.get(
          position, 0
      )

    return allele_frequencies_at_positions

  def encode_label(
      self,
      label: (
          variant_labeler.VariantLabel
          | customized_classes_labeler.CustomizedClassesVariantLabel
      ),
  ) -> Sequence[int]:
    """Returns a one-hot encoded genotype.

    Args:
      label: the label to encode into a genotype.

    Returns:
      A one-hot encoded genotype.
    """
    if isinstance(
        label, customized_classes_labeler.CustomizedClassesVariantLabel
    ):
      encoded_class = label.get_class()
    else:
      encoded_class = self._genotype_label(label)

    value = [0 for _ in GenotypeEncoding]
    value[encoded_class] = 1
    return value

  def encode_genotype(
      self,
      label: (
          variant_labeler.VariantLabel
          | customized_classes_labeler.CustomizedClassesVariantLabel
      ),
  ) -> Sequence[int]:
    """Returns a one-hot encoded genotype."""
    if isinstance(
        label, customized_classes_labeler.CustomizedClassesVariantLabel
    ):
      # Class can serve as a proxy for genotype.
      return [label.get_class()]
    else:
      return label.genotype  # pyrefly: ignore[bad-return]


@dataclasses.dataclass
class InferenceExampleSet:
  """A set of small model examples."""

  skipped_candidates: list[deep_variant_call_struct.DeepVariantCallStruct] = (
      dataclasses.field(default_factory=list)
  )
  candidates_with_alt_allele_indices: list[
      tuple[deep_variant_call_struct.DeepVariantCallStruct, tuple[int, ...]]
  ] = dataclasses.field(default_factory=list)
  inference_examples: list[Sequence[int]] = dataclasses.field(
      default_factory=list
  )
  n_stats: deepvariant_pb2.MakeExamplesStats = dataclasses.field(
      default_factory=deepvariant_pb2.MakeExamplesStats
  )


class SmallModelExampleFactory:
  """Class for making small model examples."""

  def __init__(
      self,
      vaf_context_window_size: int,
      sample_names: Sequence[str],
      accept_snps: bool = True,
      accept_indels: bool = True,
      accept_multiallelics: bool = True,
      expand_by_haplotype: bool = False,
      model_features: Sequence[str] | None = None,
      exclude_features: Sequence[str] | None = None,
      ref_reader: fasta.FastaReader | fasta.IndexedFastaReader | None = None,
  ):
    self.sample_names = sample_names
    self.accept_snps = accept_snps
    self.accept_indels = accept_indels
    self.accept_multiallelics = accept_multiallelics
    self.expand_by_haplotype = expand_by_haplotype
    self.vaf_context_window_size = vaf_context_window_size
    self._vaf_offsets = tuple(
        _get_context_allele_frequency_offsets(self.vaf_context_window_size)
    )
    self._vaf_feature_names = tuple(
        f'variant_allele_frequency_at_{"minus" if offset < 0 else "plus"}_{abs(offset)}'
        for offset in self._vaf_offsets
    )
    self.exclude_features = exclude_features
    self.ref_reader = ref_reader
    self.model_features = self._get_and_validate_model_features(model_features)
    self._model_features_set = set(self.model_features)
    self._needs_kmer_features = any(
        feature.value in self._model_features_set
        for feature in KmerRunLengthFeature
    )
    self._needs_overlapping_deletion_features = any(
        'with_overlapping_deletions' in feature
        for feature in self._model_features_set
    )
    self._use_default_feature_layout = list(self.model_features) == list(
        self._default_layout_feature_names()
    )

  def _default_layout_feature_names(self) -> Sequence[str]:
    """Returns the feature names emitted by the default-layout fast path.

    The fast path in `_encode_model_features` only emits the core
    (non-experimental) `BaseFeature` values. It must only be used when the model
    features match this layout exactly, otherwise features promoted out of
    `_EXPERIMENTAL_FEATURES` would be silently dropped.
    """
    num_core_base = len(
        _compute_base_feature_values(
            [0, 0, 0, 0], [0, 0, 0, 0], 0, include_experimental=False
        )
    )
    core_base = [
        feature.value for feature in _BASE_FEATURE_ORDER[:num_core_base]
    ]
    names = list(core_base)
    if len(self.sample_names) > 1:
      for sample_name in self.sample_names:
        names.extend(f'{sample_name}_{f}' for f in core_base)
    names.extend(feature.value for feature in _VARIANT_FEATURE_ORDER)
    if self.vaf_context_window_size:
      names.extend(self._vaf_feature_names)
    if self.expand_by_haplotype:
      for sample_name in self.sample_names:
        for haplotype in Haplotype:
          names.extend(
              f'{sample_name}_{f}_hp_{haplotype.value}' for f in core_base
          )
    return names

  @functools.cached_property
  def _all_possible_features(self) -> Sequence[str]:
    """Returns all possible features for the small model."""
    return list(
        self._encode_candidate_feature_dict(
            candidate=FAKE_CANDIDATE,
            alt_allele_indices=DEFAULT_ALT_ALLELE_INDICES,
            num_overlapping_deletion_alleles=0,
            read_phases=None,
            sample_order=list(range(len(self.sample_names))),
            include_kmer=True,
        ).keys()
    )

  @functools.cached_property
  def all_available_features(self) -> Sequence[str]:
    """Returns all possible features (excluding experimental)."""

    # TODO: Remove once all models have a config file.
    def is_experimental(feature: str) -> bool:
      return any(
          exp_feature in feature for exp_feature in _EXPERIMENTAL_FEATURES
      )

    return [
        feature
        for feature in self._all_possible_features
        if not is_experimental(feature)
    ]

  def _get_and_validate_model_features(
      self,
      model_features: Sequence[str] | None,
  ) -> Sequence[str]:
    """Returns the model features for the small model."""
    if model_features:
      # Validate that all specified model features are valid.
      if not set(model_features).issubset(self._all_possible_features):
        unrecognized_features = set(model_features).difference(
            self._all_possible_features
        )
        raise ValueError(
            'The specified small model features are invalid:'
            f' {",".join(unrecognized_features)}'
        )
    else:
      model_features = self.all_available_features
    if self.exclude_features:
      model_features = [
          feature
          for feature in model_features
          if feature not in self.exclude_features
      ]
    return model_features

  def _pass_candidate_to_small_model(
      self,
      candidate: deep_variant_call_struct.DeepVariantCallStruct,
  ) -> bool:
    """Determines if the candidate is eligible for the small model."""
    if not variant_utils.is_biallelic(candidate.variant):
      return self.accept_multiallelics
    elif variant_utils.is_snp(candidate.variant):
      return self.accept_snps
    else:
      return self.accept_indels

  def _build_candidate_read_stats(
      self,
      candidate: deep_variant_call_struct.DeepVariantCallStruct,
      read_phases: dict[str, int] | None,
      need_vaf: bool = True,
  ) -> _CandidateReadStats:
    """Extracts and pre-aggregates all read-support stats for `candidate` once.

    Each pybind11 container property on `DeepVariantCallStruct`
    (`ref_support_ext`, `allele_support_ext`, `allele_frequency_at_position`)
    copies the underlying C++ container on every attribute access. Calling this
    helper once per candidate eliminates dozens of redundant C++ -> Python
    container copies across samples, haplotypes, and base features.

    Args:
      candidate: Candidate variant call struct to summarize.
      read_phases: Optional mapping from read name to haplotype integer (0, 1,
        2).
      need_vaf: Whether `allele_frequency_at_position` needs to be fetched.

    Returns:
      A `_CandidateReadStats` instance containing pre-accumulated counts and
      sums for reference and alternate reads.
    """
    variant = candidate.variant
    ref_bases = variant.reference_bases
    ref_len = len(ref_bases)
    alt_bases = list(variant.alternate_bases)
    non_excluded_alts = [
        a for a in alt_bases if a not in _DEFAULT_EXCLUDED_ALT_ALLELES
    ]
    is_biallelic = len(non_excluded_alts) == 1
    is_multiallelic = int(len(non_excluded_alts) > 1)
    is_snp_candidate = bool(
        non_excluded_alts
        and ref_len == 1
        and all(len(a) == 1 for a in non_excluded_alts)
    )

    ref_reads = candidate.ref_support_ext
    allele_support_ext = candidate.allele_support_ext
    total_depth = len(ref_reads) + sum(
        len(r) for r in allele_support_ext.values()
    )

    multi_sample = len(self.sample_names) > 1
    ref_all, ref_by_sample, ref_by_sample_hp = _accumulate_group_read_stats(
        ref_reads,
        self.sample_names,
        multi_sample,
        self.expand_by_haplotype,
        read_phases,
    )

    alt_all: list[list[int]] = []
    alt_by_sample: list[dict[str, list[int]]] = []
    alt_by_sample_hp: list[dict[tuple[str, int], list[int]]] = []
    for alt_base in alt_bases:
      if alt_base not in allele_support_ext:
        raise ValueError(f'Alt base "{alt_base}" not found in candidate.')
      alt_reads = allele_support_ext[alt_base]
      a_all, a_sample, a_sample_hp = _accumulate_group_read_stats(
          alt_reads,
          self.sample_names,
          multi_sample,
          self.expand_by_haplotype,
          read_phases,
      )
      alt_all.append(a_all)
      alt_by_sample.append(a_sample)
      alt_by_sample_hp.append(a_sample_hp)

    vaf_by_pos = (
        candidate.allele_frequency_at_position
        if (need_vaf and self.vaf_context_window_size)
        else {}
    )
    return _CandidateReadStats(
        variant=variant,
        ref_bases=ref_bases,
        ref_len=ref_len,
        alt_bases=alt_bases,
        is_biallelic=is_biallelic,
        is_snp_candidate=is_snp_candidate,
        is_multiallelic=is_multiallelic,
        total_depth=total_depth,
        ref_all=ref_all,
        ref_by_sample=ref_by_sample,
        ref_by_sample_hp=ref_by_sample_hp,
        alt_all=alt_all,
        alt_by_sample=alt_by_sample,
        alt_by_sample_hp=alt_by_sample_hp,
        vaf_by_pos=vaf_by_pos,
    )

  def _encode_candidate_feature_dict(
      self,
      candidate: deep_variant_call_struct.DeepVariantCallStruct,
      alt_allele_indices: tuple[int, ...],
      num_overlapping_deletion_alleles: int,
      read_phases: dict[str, int] | None,
      sample_order: Sequence[int],
      cand_stats: _CandidateReadStats | None = None,
      include_kmer: bool | None = None,
  ) -> dict[str, int]:
    """Encodes all model features for a given candidate into a key-value dict.

    Args:
      candidate: Candidate variant call struct to encode.
      alt_allele_indices: Tuple of active alt allele indices for this example.
      num_overlapping_deletion_alleles: Count of overlapping deletion alleles at
        the candidate start position.
      read_phases: Optional mapping from read name to haplotype integer.
      sample_order: Indices into `self.sample_names` specifying sample order.
      cand_stats: Optional pre-aggregated `_CandidateReadStats` for `candidate`.
      include_kmer: Optional override for whether to compute
        `KmerRunLengthFeature` values.

    Returns:
      Dictionary mapping feature name to encoded integer value.
    """
    if cand_stats is None:
      cand_stats = self._build_candidate_read_stats(candidate, read_phases)
    if include_kmer is None:
      include_kmer = self._needs_kmer_features

    candidate_example: dict[str, int] = {}
    total_dp = cand_stats.total_depth

    base_vals = _compute_base_feature_values(
        cand_stats.ref_all,
        _sum_alt_stats(cand_stats.alt_all, alt_allele_indices),
        total_dp,
        num_overlapping_deletion_alleles,
        include_experimental=True,
    )
    for feature, val in zip(_BASE_FEATURE_ORDER, base_vals, strict=True):
      candidate_example[feature.value] = val

    if len(self.sample_names) > 1:
      for sample_index in sample_order:
        sample_name = self.sample_names[sample_index]
        s_ref = cand_stats.ref_by_sample[sample_name]
        s_alt = _sum_alt_stats(
            [d[sample_name] for d in cand_stats.alt_by_sample],
            alt_allele_indices,
        )
        s_vals = _compute_base_feature_values(
            s_ref,
            s_alt,
            total_dp,
            num_overlapping_deletion_alleles,
            include_experimental=True,
        )
        for feature, val in zip(_BASE_FEATURE_ORDER, s_vals, strict=True):
          candidate_example[f'{sample_name}_{feature.value}'] = val

    var_vals = _compute_variant_feature_values(
        cand_stats.ref_len,
        cand_stats.alt_bases,
        alt_allele_indices,
        cand_stats.is_multiallelic,
    )
    for feature, val in zip(_VARIANT_FEATURE_ORDER, var_vals, strict=True):
      candidate_example[feature.value] = val

    if include_kmer and self.ref_reader is not None:
      kmer_encoder = FeatureEncoder(
          candidate,
          alt_allele_indices,
          num_overlapping_deletion_alleles,
          sample=None,
          ref_reader=self.ref_reader,
      )
      for feature in KmerRunLengthFeature:
        candidate_example[feature.value] = (
            kmer_encoder.encode_kmer_run_length_feature(feature)
        )
    else:
      for feature in KmerRunLengthFeature:
        candidate_example[feature.value] = 0

    if self.vaf_context_window_size:
      start = cand_stats.variant.start
      vaf_by_pos = cand_stats.vaf_by_pos
      for offset, feat_name in zip(self._vaf_offsets, self._vaf_feature_names):
        candidate_example[feat_name] = vaf_by_pos.get(start + offset, 0)

    if self.expand_by_haplotype:
      for sample_index in sample_order:
        sample_name = self.sample_names[sample_index]
        for haplotype in Haplotype:
          hp_key = (sample_name, haplotype.value)
          hp_ref = cand_stats.ref_by_sample_hp[hp_key]
          hp_alt = _sum_alt_stats(
              [d[hp_key] for d in cand_stats.alt_by_sample_hp],
              alt_allele_indices,
          )
          hp_vals = _compute_base_feature_values(
              hp_ref,
              hp_alt,
              total_dp,
              num_overlapping_deletion_alleles,
              include_experimental=True,
          )
          for feature, val in zip(_BASE_FEATURE_ORDER, hp_vals, strict=True):
            candidate_example[
                f'{sample_name}_{feature.value}_hp_{haplotype.value}'
            ] = val
    return candidate_example

  def _encode_model_features(
      self,
      candidate: deep_variant_call_struct.DeepVariantCallStruct,
      alt_allele_indices: tuple[int, ...],
      num_overlapping_deletion_alleles: int,
      read_phases: dict[str, int] | None,
      sample_order: Sequence[int],
      cand_stats: _CandidateReadStats | None = None,
  ) -> Sequence[int]:
    """Encodes a candidate example into the selected model features.

    Args:
      candidate: The candidate to be encoded.
      alt_allele_indices: The alt-allele indices to use for the candidate.
      num_overlapping_deletion_alleles: The number of overlapping deletion
        alleles for the candidate.
      read_phases: A dictionary mapping read names to haplotype tags.
      sample_order: The order in which the samples are to be encoded.
      cand_stats: Optional pre-aggregated `_CandidateReadStats` for `candidate`.

    Returns:
      A feature vector.
    """
    if cand_stats is None:
      cand_stats = self._build_candidate_read_stats(candidate, read_phases)

    if self._use_default_feature_layout:
      total_dp = cand_stats.total_depth
      features = _compute_base_feature_values(
          cand_stats.ref_all,
          _sum_alt_stats(cand_stats.alt_all, alt_allele_indices),
          total_dp,
          include_experimental=False,
      )
      if len(self.sample_names) > 1:
        for sample_index in sample_order:
          sample_name = self.sample_names[sample_index]
          s_ref = cand_stats.ref_by_sample[sample_name]
          s_alt = _sum_alt_stats(
              [d[sample_name] for d in cand_stats.alt_by_sample],
              alt_allele_indices,
          )
          features.extend(
              _compute_base_feature_values(
                  s_ref, s_alt, total_dp, include_experimental=False
              )
          )
      features.extend(
          _compute_variant_feature_values(
              cand_stats.ref_len,
              cand_stats.alt_bases,
              alt_allele_indices,
              cand_stats.is_multiallelic,
          )
      )
      if self.vaf_context_window_size:
        start = cand_stats.variant.start
        vaf_by_pos = cand_stats.vaf_by_pos
        for offset in self._vaf_offsets:
          features.append(vaf_by_pos.get(start + offset, 0))
      if self.expand_by_haplotype:
        for sample_index in sample_order:
          sample_name = self.sample_names[sample_index]
          for haplotype in Haplotype:
            hp_key = (sample_name, haplotype.value)
            hp_ref = cand_stats.ref_by_sample_hp[hp_key]
            hp_alt = _sum_alt_stats(
                [d[hp_key] for d in cand_stats.alt_by_sample_hp],
                alt_allele_indices,
            )
            features.extend(
                _compute_base_feature_values(
                    hp_ref, hp_alt, total_dp, include_experimental=False
                )
            )
      return features

    encoded_candidate = self._encode_candidate_feature_dict(
        candidate,
        alt_allele_indices,
        num_overlapping_deletion_alleles,
        read_phases,
        sample_order,
        cand_stats=cand_stats,
    )
    return [
        value
        for feature, value in encoded_candidate.items()
        if feature in self._model_features_set
    ]

  def _encode_training_example(
      self,
      candidate: deep_variant_call_struct.DeepVariantCallStruct,
      alt_allele_indices: tuple[int, ...],
      num_overlapping_deletion_alleles: int,
      label: variant_labeler.VariantLabel,
      read_phases: dict[str, int],
      sample_order: Sequence[int],
      cand_stats: _CandidateReadStats | None = None,
  ) -> tf.train.Example:
    """Encodes a candidate example."""
    if cand_stats is None:
      cand_stats = self._build_candidate_read_stats(candidate, read_phases)
    variant = cand_stats.variant
    alt_str = '|'.join(
        cand_stats.alt_bases[allele_index]
        for allele_index in alt_allele_indices
    )
    ids_bytes = [
        variant.reference_name.encode(),
        str(variant.start).encode(),
        str(variant.end).encode(),
        cand_stats.ref_bases.encode(),
        alt_str.encode(),
    ]
    if isinstance(
        label, customized_classes_labeler.CustomizedClassesVariantLabel
    ):
      encoded_class = label.get_class()
      encoded_genotype = [encoded_class]
    else:
      if cand_stats.is_biallelic:
        encoded_class = ENCODING_BY_GENOTYPE[label.genotype]  # pyrefly: ignore[bad-index]
      else:
        encoded_class = label.label_for_alt_alleles(alt_allele_indices)
      encoded_genotype = label.genotype
    one_hot_label = [0, 0, 0]
    one_hot_label[encoded_class] = 1

    return tf.train.Example(
        features=tf.train.Features(
            feature={
                FEATURES_ENCODED: tf.train.Feature(
                    int64_list=tf.train.Int64List(
                        value=self._encode_model_features(
                            candidate,
                            alt_allele_indices,
                            num_overlapping_deletion_alleles,
                            read_phases,
                            sample_order,
                            cand_stats=cand_stats,
                        )
                    )
                ),
                IDS_ENCODED: tf.train.Feature(
                    bytes_list=tf.train.BytesList(value=ids_bytes)
                ),
                LABEL_ENCODED: tf.train.Feature(
                    int64_list=tf.train.Int64List(value=one_hot_label)
                ),
                GENOTYPE_ENCODED: tf.train.Feature(
                    int64_list=tf.train.Int64List(value=encoded_genotype)
                ),
            }
        )
    )

  def _reduce_alleles_by_longest_common_suffix(
      self, ref_allele: str, alt_allele: str
  ) -> tuple[str, str]:
    """Returns the reduced alleles by the longest common suffix."""
    ref_allele_len = len(ref_allele)
    alt_allele_len = len(alt_allele)
    common_suffix_len = 0
    while (
        common_suffix_len < alt_allele_len
        and ref_allele[-common_suffix_len - 1]
        == alt_allele[-common_suffix_len - 1]
    ):
      common_suffix_len += 1
    return (
        ref_allele[: ref_allele_len - common_suffix_len],
        alt_allele[: alt_allele_len - common_suffix_len],
    )

  def _compute_overlapping_deletion_alleles(
      self, candidates: Sequence[deep_variant_call_struct.DeepVariantCallStruct]
  ) -> dict[int, int]:
    """Returns a mapping of position to the number of overlapping deletion alleles."""
    num_overlapping_deletion_alleles_by_position = collections.defaultdict(int)
    for candidate in candidates:
      variant = candidate.variant
      ref_bases = variant.reference_bases
      if len(ref_bases) < 2:
        continue
      allele_support_ext = None
      start = variant.start
      for alt_base in variant.alternate_bases:
        if len(alt_base) < len(ref_bases):
          if allele_support_ext is None:
            allele_support_ext = candidate.allele_support_ext
          read_infos_len = len(allele_support_ext[alt_base])
          ref_allele, alt_allele = (
              self._reduce_alleles_by_longest_common_suffix(ref_bases, alt_base)
          )
          for relative_position in range(len(alt_allele), len(ref_allele)):
            position = start + relative_position
            num_overlapping_deletion_alleles_by_position[
                position
            ] += read_infos_len
    return num_overlapping_deletion_alleles_by_position

  def _update_stats(
      self,
      n_stats: deepvariant_pb2.MakeExamplesStats,
      candidate: deep_variant_call_struct.DeepVariantCallStruct,
      example: tf.train.Example | Sequence[int],
      label: variant_labeler.VariantLabel | None = None,
      is_snp: bool | None = None,
  ):
    """Updates the stats for the small model."""
    n_stats.num_examples += 1
    if is_snp is None:
      is_snp = variant_utils.is_snp(candidate.variant)
    if is_snp:
      n_stats.num_snps += 1
    else:
      n_stats.num_indels += 1
    if label:
      if label.is_denovo:
        n_stats.num_denovo += 1
      else:
        n_stats.num_nondenovo += 1
      encoded_label = example.features.feature[LABEL_ENCODED].int64_list.value  # pyrefly: ignore[missing-attribute]
      n_stats.num_class_0 += encoded_label[0]
      n_stats.num_class_1 += encoded_label[1]
      n_stats.num_class_2 += encoded_label[2]

  def encode_training_examples(
      self,
      candidates_with_label: Sequence[
          tuple[
              deep_variant_call_struct.DeepVariantCallStruct,
              variant_labeler.VariantLabel,
          ]
      ],
      read_phases: dict[str, int],
      sample_order: Sequence[int],
  ) -> tuple[Sequence[tf.train.Example], deepvariant_pb2.MakeExamplesStats]:
    """Generates examples from the given candidates for training.

    Args:
      candidates_with_label: list of candidates with labels to be processed into
        examples.
      read_phases: A dictionary mapping read names to haplotype tags.
      sample_order: The order in which the samples are to be encoded.

    Returns:
      A list of encoded candidate examples.
    """
    training_examples = []
    n_stats = deepvariant_pb2.MakeExamplesStats()
    num_overlapping_deletion_alleles_by_position = {}
    if self._needs_overlapping_deletion_features:
      num_overlapping_deletion_alleles_by_position = (
          self._compute_overlapping_deletion_alleles(
              [candidate for candidate, _ in candidates_with_label]
          )
      )
    for candidate, label in candidates_with_label:
      cand_stats = self._build_candidate_read_stats(candidate, read_phases)
      if not cand_stats.is_biallelic:
        eligible = self.accept_multiallelics
      elif cand_stats.is_snp_candidate:
        eligible = self.accept_snps
      else:
        eligible = self.accept_indels
      if not eligible:
        continue
      num_alts = len(cand_stats.alt_bases)
      alt_allele_indices_set = [(i,) for i in range(num_alts)] + list(
          itertools.combinations(range(num_alts), 2)
      )
      num_ovl_del = 0
      if num_overlapping_deletion_alleles_by_position:
        num_ovl_del = num_overlapping_deletion_alleles_by_position.get(
            cand_stats.variant.start, 0
        )
      for alt_allele_indices in alt_allele_indices_set:
        candidate_example = self._encode_training_example(
            candidate,
            alt_allele_indices,
            num_ovl_del,
            label,
            read_phases,
            sample_order,
            cand_stats=cand_stats,
        )
        training_examples.append(candidate_example)
        self._update_stats(
            n_stats,
            candidate,
            candidate_example,
            label,
            is_snp=cand_stats.is_snp_candidate,
        )
    return training_examples, n_stats

  def encode_inference_examples(
      self,
      candidates: Sequence[deep_variant_call_struct.DeepVariantCallStruct],
      read_phases: dict[str, int],
      sample_order: Sequence[int],
  ) -> InferenceExampleSet:
    """Generates examples from the given candidates for inference.

    Args:
      candidates: list of candidates to be processed into a summary.
      read_phases: A dictionary mapping read names to haplotype tags.
      sample_order: The order in which the samples are to be encoded.

    Returns:
      A InferenceExampleSet containing:
        skipped_candidates: A list of all candidates that were skipped.
        candidates_with_alt_allele_indices: A list of candidates and
        alt-allele-indices pairs for which
        examples were generated.
        inference_examples: A list of encoded candidate examples.
        n_stats: A MakeExamplesStats proto used to accumulate counts.
    """
    example_set = InferenceExampleSet()
    num_overlapping_deletion_alleles_by_position = {}
    if self._needs_overlapping_deletion_features:
      num_overlapping_deletion_alleles_by_position = (
          self._compute_overlapping_deletion_alleles(candidates)
      )
    for candidate in candidates:
      cand_stats = self._build_candidate_read_stats(candidate, read_phases)
      if not cand_stats.is_biallelic:
        eligible = self.accept_multiallelics
      elif cand_stats.is_snp_candidate:
        eligible = self.accept_snps
      else:
        eligible = self.accept_indels
      if not eligible:
        example_set.skipped_candidates.append(candidate)
        continue
      num_alts = len(cand_stats.alt_bases)
      alt_allele_indices_set = [(i,) for i in range(num_alts)] + list(
          itertools.combinations(range(num_alts), 2)
      )
      num_ovl_del = 0
      if num_overlapping_deletion_alleles_by_position:
        num_ovl_del = num_overlapping_deletion_alleles_by_position.get(
            cand_stats.variant.start, 0
        )
      for alt_allele_indices in alt_allele_indices_set:
        example_set.candidates_with_alt_allele_indices.append(
            (candidate, alt_allele_indices)
        )
        candidate_example = self._encode_model_features(
            candidate,
            alt_allele_indices,
            num_ovl_del,
            read_phases,
            sample_order,
            cand_stats=cand_stats,
        )
        self._update_stats(
            example_set.n_stats,
            candidate,
            candidate_example,
            is_snp=cand_stats.is_snp_candidate,
        )
        example_set.inference_examples.append(candidate_example)
    return example_set
