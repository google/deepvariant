# Copyright 2019 Google LLC.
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
r"""Library to produce variant statistics from a VCF file."""

import collections
from collections.abc import Iterable, Sequence
import math
from typing import Any

import numpy as np

from deepvariant import vcf_stats_vis
from third_party.nucleus.util import variant_utils
from third_party.nucleus.util import variantcall_utils

BIALLELIC_SNP = 'Biallelic_SNP'
BIALLELIC_INSERTION = 'Biallelic_Insertion'
BIALLELIC_DELETION = 'Biallelic_Deletion'
BIALLELIC_MNP = 'Biallelic_MNP'
MULTIALLELIC_SNP = 'Multiallelic_SNP'
MULTIALLELIC_INSERTION = 'Multiallelic_Insertion'
MULTIALLELIC_DELETION = 'Multiallelic_Deletion'
MULTIALLELIC_COMPLEX = 'Multiallelic_Complex'
REFCALL = 'RefCall'

_DEFAULT_VAF_NUM_BINS = 50
_PLACEHOLDER_VAF_BINS = (0.0, 0.5, 1.0)
_REQUIRED_GENOTYPES = (
    '[0, 0]',
    '[0, 1]',
    '[1, 1]',
    '[-1, -1]',
    '[1, 2]',
)


def _get_variant_type(variant: Any) -> str:
  """Returns the variant category string for a single VCF record.

  Args:
    variant: A Nucleus Variant proto representing one VCF record.

  Returns:
    One of the variant type constants (for example, BIALLELIC_SNP or REFCALL).
  """
  if variant_utils.is_variant_call(variant):
    biallelic = variant_utils.is_biallelic(variant)
    snp = variant_utils.is_snp(variant)
    insertion = variant_utils.variant_is_insertion(variant)
    deletion = variant_utils.variant_is_deletion(variant)

    if biallelic:
      if snp:
        return BIALLELIC_SNP
      elif insertion:
        return BIALLELIC_INSERTION
      elif deletion:
        return BIALLELIC_DELETION
      else:
        return BIALLELIC_MNP
    else:
      if snp:
        return MULTIALLELIC_SNP
      elif insertion:
        return MULTIALLELIC_INSERTION
      elif deletion:
        return MULTIALLELIC_DELETION
      else:
        return MULTIALLELIC_COMPLEX
  else:
    return REFCALL


def _format_histogram_for_vega(
    counts: Sequence[int],
    bins: Sequence[float],
) -> list[dict[str, float | int]]:
  """Formats histogram bin counts and edges for Vega charts.

  Args:
    counts: Sequence of N integer bin counts.
    bins: Sequence of N + 1 numeric bin edges.

  Returns:
    A list of dicts with s (bin start), e (bin end), and c (bin count) for each
    bin in the histogram.
  """
  # Avoid floats becoming 0.6000000000000001 to save space in output json.
  rounded_bins = [round(x, 10) for x in bins]
  return [
      {'s': rounded_bins[idx], 'e': rounded_bins[idx + 1], 'c': count}
      for idx, count in enumerate(counts)
  ]


def _add_value_to_unit_histogram(
    value: float | None,
    bin_counts: list[int],
    bin_edges: Sequence[float],
) -> None:
  """Increments the matching bin in [0, 1] for a single value.

  Matches numpy.histogram(..., bins=len(bin_counts), range=(0, 1)) bin
  assignment: values outside [0, 1], NaN, or None are ignored, and 1.0 is
  placed in the final bin.

  Args:
    value: Numeric value to bin in [0, 1], or None (ignored).
    bin_counts: Mutable per-bin counts of length N updated in place.
    bin_edges: Monotonic bin edges of length N + 1 spanning [0.0, 1.0].
  """
  if value is None or not (0.0 <= value <= 1.0):
    return
  num_bins = len(bin_counts)
  if value == 1.0:
    bin_idx = num_bins - 1
  else:
    bin_idx = min(int(value * num_bins), num_bins - 1)
    if value < bin_edges[bin_idx]:
      bin_idx -= 1
    elif bin_idx + 1 < num_bins and value >= bin_edges[bin_idx + 1]:
      bin_idx += 1
  bin_counts[bin_idx] += 1


class _VcfStatsAccumulator:
  """Accumulates Variant protos into summary histograms in constant memory."""

  def __init__(
      self,
      vaf_available: bool = False,
      vcf_reader: Any = None,
      vaf_num_bins: int = _DEFAULT_VAF_NUM_BINS,
  ):
    """Initializes empty counters and histogram bins.

    Args:
      vaf_available: Whether the VCF header declares a FORMAT/VAF field.
      vcf_reader: Optional VcfReader used to decode FORMAT/VAF values.
      vaf_num_bins: Number of equal-width bins in [0, 1] for VAF histograms.
    """
    self._vaf_available = vaf_available
    self._vcf_reader = vcf_reader
    self._vaf_num_bins = vaf_num_bins
    self._vaf_bin_edges = np.linspace(0.0, 1.0, vaf_num_bins + 1).tolist()

    self._titv_counts: dict[str, int] = {'Transition': 0, 'Transversion': 0}
    self._variant_type_counts: collections.Counter[str] = collections.Counter()
    self._base_changes: collections.Counter[tuple[str, str]] = (
        collections.Counter()
    )
    self._indel_sizes: collections.Counter[int] = collections.Counter()
    self._vaf_counts_by_genotype: dict[tuple[int, ...], list[int]] = {}
    self._qual_counts: collections.Counter[int] = collections.Counter()
    self._gq_counts: collections.Counter[int] = collections.Counter()
    self._depth_counts: collections.Counter[int] = collections.Counter()

  def add(self, variant: Any) -> None:
    """Updates all summary counters from a single Variant proto.

    Args:
      variant: A Nucleus Variant proto representing one VCF record.
    """
    variant_type = _get_variant_type(variant)
    self._variant_type_counts[variant_type] += 1

    if variant_type == BIALLELIC_SNP:
      ref = variant.reference_bases
      alt = variant.alternate_bases[0]
      if variant_utils.is_transition(ref, alt):
        self._titv_counts['Transition'] += 1
      else:
        self._titv_counts['Transversion'] += 1
      self._base_changes[(ref, alt)] += 1
    elif variant_type in (BIALLELIC_INSERTION, BIALLELIC_DELETION):
      size = len(variant.alternate_bases[0]) - len(variant.reference_bases)
      self._indel_sizes[size] += 1

    call = variant_utils.only_call(variant)
    genotype_key = tuple(sorted(variantcall_utils.get_gt(call)))
    vaf_counts = self._vaf_counts_by_genotype.get(genotype_key)
    if vaf_counts is None:
      vaf_counts = [0] * self._vaf_num_bins
      self._vaf_counts_by_genotype[genotype_key] = vaf_counts
    if self._vaf_available:
      vaf = sum(variantcall_utils.get_format(call, 'VAF', self._vcf_reader))
      _add_value_to_unit_histogram(vaf, vaf_counts, self._vaf_bin_edges)

    qual = variant.quality
    if math.isfinite(qual):
      self._qual_counts[math.floor(round(qual, 4))] += 1

    gq = variantcall_utils.get_gq(call)
    if gq is not None and not isinstance(gq, list):
      self._gq_counts[gq] += 1

    depth = variantcall_utils.get_format(call, 'DP')
    if depth is not None and not isinstance(depth, list):
      self._depth_counts[depth] += 1

  def to_vis_data(self) -> dict[str, Any]:
    """Finalizes accumulated statistics into the dict expected by vcf_stats_vis.

    Returns:
      A dict with keys vaf_histograms_by_genotype, indel_sizes, base_changes,
      qual_histogram, gq_histogram, variant_type_counts, depth_histogram, and
      titv_counts.
    """
    vaf_histograms = {
        genotype: _format_histogram_for_vega([0, 0], _PLACEHOLDER_VAF_BINS)
        for genotype in _REQUIRED_GENOTYPES
    }
    for genotype_key, counts in sorted(
        self._vaf_counts_by_genotype.items(),
        key=lambda item: str(list(item[0])),
    ):
      vaf_histograms[str(list(genotype_key))] = _format_histogram_for_vega(
          counts, self._vaf_bin_edges
      )

    base_changes = [
        [ref, alt, count] for (ref, alt), count in self._base_changes.items()
    ]
    indel_sizes = [
        [int(size), count] for size, count in self._indel_sizes.items()
    ]
    qual_histogram = [
        {'s': float(qual_bin), 'e': float(qual_bin + 1), 'c': count}
        for qual_bin, count in sorted(self._qual_counts.items())
    ]
    gq_histogram = [
        [gq, count] for gq, count in sorted(self._gq_counts.items())
    ]
    depth_histogram = [
        [depth, count] for depth, count in sorted(self._depth_counts.items())
    ]

    return {
        'vaf_histograms_by_genotype': vaf_histograms,
        'indel_sizes': indel_sizes,
        'base_changes': base_changes,
        'qual_histogram': qual_histogram,
        'gq_histogram': gq_histogram,
        'variant_type_counts': dict(self._variant_type_counts),
        'depth_histogram': depth_histogram,
        'titv_counts': dict(self._titv_counts),
    }


def _compute_variant_stats_for_charts(
    variants: Iterable[Any],
    vcf_reader: Any = None,
    vaf_num_bins: int = _DEFAULT_VAF_NUM_BINS,
) -> dict[str, Any]:
  """Streams variants and computes summarized data prepared for charts.

  Args:
    variants: Iterable of Nucleus Variant protos.
    vcf_reader: Optional VcfReader used to check header FORMAT fields and read
      VAF values.
    vaf_num_bins: Number of bins in [0, 1] for VAF histograms.

  Returns:
    A dict with summarized data prepared for vcf_stats_vis charts.
  """
  vaf_available = False
  if vcf_reader is not None:
    vcf_columns = [col.id for col in vcf_reader.header.formats]
    vaf_available = 'VAF' in vcf_columns

  accumulator = _VcfStatsAccumulator(
      vaf_available=vaf_available,
      vcf_reader=vcf_reader,
      vaf_num_bins=vaf_num_bins,
  )
  for variant in variants:
    accumulator.add(variant)
  return accumulator.to_vis_data()


def create_vcf_report(
    variants: Iterable[Any],
    output_basename: str,
    title: str | None = None,
    vcf_reader: Any = None,
) -> None:
  """Calculates VCF stats in a streaming pass and writes a visual HTML report.

  Args:
    variants: Iterable of Nucleus Variant protos.
    output_basename: Output file prefix; writes
      `<output_basename>.visual_report.html`.
    title: Optional title shown at the top of the HTML report.
    vcf_reader: Optional VcfReader used to inspect FORMAT headers and read VAF.
  """
  vis_data = _compute_variant_stats_for_charts(
      variants=variants, vcf_reader=vcf_reader
  )

  vcf_stats_vis.create_visual_report(
      basename=output_basename, vis_data=vis_data, title=title
  )
