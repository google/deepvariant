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
"""variant_labeler for DeepVariant."""

from collections.abc import Iterable, Iterator, Sequence
from typing import Any, Optional

from deepvariant.labeler import positional_labeler
from deepvariant.labeler import variant_labeler
from third_party.nucleus.io.python import range_struct
from third_party.nucleus.protos import variants_pb2
from third_party.nucleus.util import struct_utils


def strip_variant_affixes(pos: int, ref: str, alt: str) -> tuple[int, str, str]:
  """Strips common suffix and prefix between REF and ALT alleles."""
  while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
    ref = ref[:-1]
    alt = alt[:-1]
  while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
    ref = ref[1:]
    alt = alt[1:]
    pos += 1
  return pos, ref, alt


# ---------------------------------------------------------------------------
# CustomizedClassesVariantLabel
#
class CustomizedClassesVariantLabel(variant_labeler.VariantLabel):
  """Dataclass containing information about a label assigned to a variant.

  NOTE: This labeler is used specifically for DeepSomatic (somatic variant
  calling), where `--labeler_algorithm=customized_classes_labeler` and
  `--customized_classes_labeler_classes_list="ref,germline,somatic"`. Standard
  germline DeepVariant uses HaplotypeVariantLabeler / VariantLabel (diploid
  0/0, 0/1, 1/1) and is completely unaffected by this class.

  Attributes:
    is_confident: bool. True if we could confidently assign a label to this
      variant, False otherwise.
    variant: nucleus.protos.Variant proto that we assigned a label for.
    truth_variants: Sequence of nucleus.protos.Variant truth variants at this
      position.
    classes_dict: dict[str, int]. Map of class name to integer label.
    info_field_name: string. Name of the INFO field in truth VCF containing
      class status.
  """

  def __init__(
      self,
      is_confident: bool,
      variant: variants_pb2.Variant,
      truth_variants: Optional[Sequence[variants_pb2.Variant]],
      classes_list: str,
      info_field_name: str,
  ):
    super().__init__(is_confident=is_confident, variant=variant)
    self.info_field_name: str = info_field_name
    self.classes_dict: dict[str, int] = {
        k: v for v, k in enumerate(classes_list.split(','))
    }
    self.is_confident: bool = is_confident
    self.variant: variants_pb2.Variant = variant
    self.truth_variants: Sequence[variants_pb2.Variant] = [
        tv.to_proto() if hasattr(tv, 'to_proto') else tv
        for tv in truth_variants or []
    ]

  @property
  def truth_variant(self) -> Optional[variants_pb2.Variant]:
    """Backwards compatibility property returning the first truth variant."""
    return self.truth_variants[0] if self.truth_variants else None

  def get_class(self) -> int:
    """Returns the class of the label."""
    try:
      classes = [
          self.classes_dict[self.get_class_status(tv.info)]
          for tv in self.truth_variants
          if tv.info and self.info_field_name in tv.info
      ]
      return max(classes) if classes else 0
    except ValueError:
      return 0

  def _strip_variant_affixes(
      self, pos: int, ref: str, alt: str
  ) -> tuple[int, str, str]:
    """Strips common suffix and prefix between REF and ALT alleles."""
    return strip_variant_affixes(pos, ref, alt)

  def label_for_alt_alleles(self, alt_alleles_indices: Sequence[int]) -> int:
    """Computes the label value for an example in DeepSomatic.

    This function computes the integer classification label (0, 1, 2, .. N-1)
    for DeepSomatic training examples (e.g. 0=ref, 1=germline, 2=somatic).
    When candidate alternate alleles match multiple overlapping truth variants,
    the label with highest priority (determined by list order in
    `--customized_classes_labeler_classes_list`, e.g. somatic > germline > ref)
    is retained.

    Args:
      alt_alleles_indices: Sequence[int]. A list of the alt_allele_indices.

    Returns:
      int >= 0. Label for the classes in `classes_dict`.
    """
    if not self.truth_variants:
      return 0

    # Default is label 0. Usually reference.
    label = 0

    for ind in alt_alleles_indices:
      cand_pos, cand_ref, cand_alt = self._strip_variant_affixes(
          self.variant.start,
          self.variant.reference_bases,
          self.variant.alternate_bases[ind],
      )

      for truth_var in self.truth_variants:
        if truth_var.calls and truth_var.calls[0].genotype == [0, 0]:
          continue

        for truth_alt_base in truth_var.alternate_bases:
          t_pos, t_ref, t_alt = self._strip_variant_affixes(
              truth_var.start, truth_var.reference_bases, truth_alt_base
          )

          # Check exact match on affix-stripped (start, ref, alt).
          # This handles:
          # 1. Indel representation differences (e.g. truth ref='GAAA',
          #    alt='GAA' vs candidate ref='GA', alt='G' both strip to
          #    (pos, 'GA', 'G')).
          # 2. Multi-allelic truth records with >1 alt allele.
          # 3. Multiple overlapping truth records at the same position.
          if cand_pos == t_pos and cand_ref == t_ref and cand_alt == t_alt:
            true_class_status = self.get_class_status(truth_var.info)
            cand_label = self.classes_dict[true_class_status]
            if cand_label > label:
              label = cand_label
            break

    return label

  def get_class_status(self, info_field: Any) -> str:
    """Extract class status from nucleus.protos.Variant.info.

    Args:
      info_field: INFO field of nucleus.protos.Variant proto to extract the
        classes status from. Must contain `info_field_name` field which is set
        to one of self.classes_dict.keys().

    Returns:
      string. Class status. Has to be one of the keys of `classes_dict`.

    Raises:
      ValueError: if type is missing in info_field
      ValueError: if type is not in self.classes_dict.keys()
    """

    if self.info_field_name not in info_field.keys():
      raise ValueError(
          'Cannot create class labels: '
          + 'VCF file does not contain INFO/{} field'.format(
              self.info_field_name
          )
      )

    class_status = struct_utils.get_string_field(
        info_field, self.info_field_name, True
    )

    if class_status not in self.classes_dict:
      raise ValueError(
          'class_status status unknown: {}. Known status: {}'.format(
              class_status, list(self.classes_dict.keys())
          )
      )
    return class_status


# ---------------------------------------------------------------------------
# CustomizedClassesVariantLabeler
#
class CustomizedClassesVariantLabeler(
    positional_labeler.PositionalVariantLabeler
):
  """Extracts the class of the variant for DeepSomatic.

  Used in DeepSomatic example generation to assign multi-class labels (such as
  ref, germline, somatic) from the INFO/`info_field_name` field in the truth
  VCF.
  """

  def __init__(
      self,
      truth_vcf_reader: Any,
      confident_regions: Any,
      classes_list: str,
      info_field_name: str,
      max_insertion_size: Optional[int] = None,
      max_deletion_size: Optional[int] = None,
      filter_unmatched_indels_only: bool = True,
  ):
    """Creates a new CustomizedClassesVariantLabeler.

    Args:
      truth_vcf_reader: a VcfReader object that points to our truth variant set.
      confident_regions: A RangeSet containing all of the confidently called
        regions. A variant that falls outside of one of these regions will be
        receive a special not-confident marker.
      classes_list: A common-separated string of classes.
      info_field_name: the name in INFO field where we should get the customized
        field from.
      max_insertion_size: Optional[int]. Maximum insertion size (in bp) for
        candidate variants. Candidates exceeding this threshold will be marked
        as not confident (is_confident=False).
      max_deletion_size: Optional[int]. Maximum deletion size (in bp) for
        candidate variants. Candidates exceeding this threshold will be marked
        as not confident (is_confident=False).
      filter_unmatched_indels_only: bool. If True, only filter candidate indels
        exceeding max size that do not match a truth variant. If False, filter
        all candidate indels exceeding max size regardless of truth match.

    Raises:
      ValueError: if vcf_reader is None.
    """
    super(CustomizedClassesVariantLabeler, self).__init__(
        truth_vcf_reader=truth_vcf_reader, confident_regions=confident_regions
    )
    self.classes_list: str = classes_list
    self.info_field_name: str = info_field_name
    self.max_insertion_size: Optional[int] = max_insertion_size
    self.max_deletion_size: Optional[int] = max_deletion_size
    self.filter_unmatched_indels_only: bool = filter_unmatched_indels_only

  def _variant_exceeds_indel_size(
      self,
      variant: variants_pb2.Variant,
      truth_variants: Sequence[variants_pb2.Variant],
  ) -> bool:
    """Checks if candidate variant has an indel exceeding size limits."""
    for alt in variant.alternate_bases:
      cand_pos, cand_ref, cand_alt = strip_variant_affixes(
          variant.start, variant.reference_bases, alt
      )
      ins_size = (
          len(cand_alt) - len(cand_ref) if len(cand_alt) > len(cand_ref) else 0
      )
      del_size = (
          len(cand_ref) - len(cand_alt) if len(cand_ref) > len(cand_alt) else 0
      )

      is_exceeding = (
          self.max_insertion_size is not None
          and ins_size > self.max_insertion_size
      ) or (
          self.max_deletion_size is not None
          and del_size > self.max_deletion_size
      )

      if is_exceeding:
        if not self.filter_unmatched_indels_only:
          return True

        # When filter_unmatched_indels_only is True, check if this specific
        # exceeding allele matches a truth variant.
        allele_matches_truth = False
        for truth_var in truth_variants:
          if truth_var.calls and truth_var.calls[0].genotype == [0, 0]:
            continue
          for truth_alt in truth_var.alternate_bases:
            t_pos, t_ref, t_alt = strip_variant_affixes(
                truth_var.start, truth_var.reference_bases, truth_alt
            )
            if cand_pos == t_pos and cand_ref == t_ref and cand_alt == t_alt:
              allele_matches_truth = True
              break
          if allele_matches_truth:
            break

        # If any exceeding allele fails to match truth, drop the candidate.
        if not allele_matches_truth:
          return True

    return False

  def label_variants(
      self,
      variants: Iterable[variants_pb2.Variant],
      region: Optional[range_struct.RangeStruct] = None,
  ) -> Iterator[CustomizedClassesVariantLabel]:
    """Gets label information for each variant in variants.

    This is the primary API for assigning labels to variants. This function
    takes and iterable of variants and yield a VariantLabel object for each
    variant. The VariantLabel can be used to determine the variant type label
    for each variant suitable for training a DeepVariant model. The API accepts
    an iterable of Variants because, in the general case, the labeling of
    variants aren't independent, in that the label assigned to one variant may
    impact the label we assign to a nearby variant.

    Args:
      variants: iterable[nucleus.protos.Variant]: An iterable of variants to
        label. The variants should be in coordinate-sorted order and all on the
        same chromosome.
      region: A nucleus.genomics.v1.Range object specifying the region over
        which we are labeling variants. This should span at least the span of
        variants, but may be larger. Statistics about the labeling will be
        computed over region.

    Yields:
      A VariantLabel object for each variant in variants, in order.
    """
    for variant in variants:
      is_confident, truth_variants = self._match_all(variant)

      if is_confident and (
          self.max_insertion_size is not None
          or self.max_deletion_size is not None
      ):
        if self._variant_exceeds_indel_size(variant, truth_variants):
          is_confident = False

      yield CustomizedClassesVariantLabel(
          is_confident=is_confident,
          variant=variant,
          truth_variants=truth_variants,
          classes_list=self.classes_list,
          info_field_name=self.info_field_name,
      )
