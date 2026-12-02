# Copyright 2026 Google LLC.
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
"""Haplotype-aware variant labeler for DeepVariant training examples."""

from collections.abc import Iterable, Sequence
from typing import Any

from deepvariant.labeler import variant_labeler
from third_party.nucleus.protos import range_pb2
from third_party.nucleus.protos import variants_pb2
from third_party.nucleus.util import ranges
from third_party.nucleus.util import variant_utils
from third_party.nucleus.util import vcf_constants

_STAR_ALLELES: frozenset[str] = frozenset(
    {vcf_constants.STAR_ALLELE, vcf_constants.GVCF_ALT_ALLELE}
)


def build_haplotype_nt(
    template_seq: str,
    contig_position: int,
    variants: Sequence[variants_pb2.Variant],
    alleles: Sequence[int],
) -> str | None:
  """Constructs a haploid sequence by splicing `alleles` onto `template_seq`.

  For each active non-reference allele (`allele > 0`), shared trailing bases
  between `reference_bases` and the chosen `alternate_bases[allele - 1]` are
  trimmed via `variant_utils.simplify_alleles` before checking for overlap and
  splicing onto `template_seq`.

  Args:
    template_seq: Reference nucleotide string starting at `contig_position`.
    contig_position: 0-based genomic start coordinate of `template_seq`.
    variants: Sequence of `Variant` protos.
    alleles: Sequence of integer allele indices (0 = ref, >0 = 1-based alt)
      corresponding 1-to-1 with `variants`.

  Returns:
    The spliced haplotype sequence string, or `None` if active variants overlap
    or extend outside `template_seq`.
  """
  active_pairs = [
      (variant, allele)
      for variant, allele in zip(variants, alleles, strict=True)
      if allele > 0
  ]
  if not active_pairs:
    return template_seq
  active_pairs.sort(key=lambda pair: pair[0].start)

  output_parts: list[str] = []
  template_offset = 0

  for variant, allele in active_pairs:
    alternate = variant.alternate_bases[allele - 1]
    if alternate in _STAR_ALLELES or alternate == variant.reference_bases:
      continue
    trimmed_ref, trimmed_alt = variant_utils.simplify_alleles(
        variant.reference_bases, alternate
    )
    variant_relative_start = variant.start - contig_position
    if variant_relative_start < template_offset or variant_relative_start + len(
        trimmed_ref
    ) > len(template_seq):
      return None
    output_parts.append(template_seq[template_offset:variant_relative_start])
    output_parts.append(trimmed_alt)
    template_offset = variant_relative_start + len(trimmed_ref)

  output_parts.append(template_seq[template_offset:])
  return ''.join(output_parts)


class HaplotypeLabeler(variant_labeler.VariantLabeler):
  """Labels candidate variants against truth variants using haplotype matching."""

  def __init__(
      self,
      truth_vcf_reader: Any,
      ref_reader: Any,
      confident_regions: ranges.RangeSet | ranges.CompactRangeSet | None,
  ):
    """Creates a new `HaplotypeLabeler` (v2).

    Args:
      truth_vcf_reader: A `VcfReader` object pointing to the truth variant set.
      ref_reader: A reader object used to query reference bases.
      confident_regions: A `RangeSet` containing all confidently called regions.
        A variant falling outside these regions receives `is_confident=False`.

    Raises:
      ValueError: If `confident_regions` is None.
    """
    if confident_regions is None:
      raise ValueError('confident_regions cannot be None for HaplotypeLabeler.')
    super().__init__(
        truth_vcf_reader=truth_vcf_reader,
        confident_regions=confident_regions,
        ref_reader=ref_reader,
    )
    self._confident_regions: ranges.RangeSet | ranges.CompactRangeSet = (
        confident_regions
    )

  def label_variants(
      self,
      variants: Sequence[variants_pb2.Variant],
      region: range_pb2.Range | None = None,
  ) -> Iterable[variant_labeler.VariantLabel]:
    """Labels candidate variants.

    Args:
      variants: A sequence of candidate variants (`variants_pb2.Variant`).
      region: The genomic region (`range_pb2.Range`) being processed.

    Returns:
      `variant_labeler.VariantLabel` instances in the same order as `variants`.

    Raises:
      NotImplementedError: HAPLOTYPE_LABELER_V2 is not implemented yet.
    """
    del variants, region  # Unused in stub implementation.
    raise NotImplementedError('HAPLOTYPE_LABELER_V2 is not implemented yet.')
