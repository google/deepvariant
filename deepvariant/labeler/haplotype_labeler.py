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
"""Haplotype-based labeling algorithm for DeepVariant.

This module provides a haplotype-aware labeling algorithm. This is a more
sophisticated approach to labeling that allows for slight representational
differences between candidate and truth variant sets. See:

https://github.com/ga4gh/benchmarking-tools
https://www.biorxiv.org/content/early/2018/03/15/270157

for an introduction to the concepts and why this is important.


The module is implemented in two big pieces of functionality:

find_best_matching_haplotypes(candidates, truths) provides an function that
accepts a list of candidate variants and a list of truth variants with known
genotypes and finds an assignment of genotypes for candidates and truth that
results in the same two haplotype sequences in the region. Since the truth
variants have known genotypes, the search there is constrained to those
genotypes and their potential set of false negatives (e.g., if truth is (0, 1)
we may have missed the variant so we consider both (0, 1) and (0, 0)). The
returned value is a HaplotypeMatch object describing the genotype assignments
for candidates and truth.

HaplotypeLabeler implements the variant_labeler.VariantLabeler API by calling
our find_best_matching_haplotypes function to get the HaplotypeMatch objects and
returning variant_labeler.VariantLabel objects for each candidate variant.
"""

import collections
import copy
import enum
import heapq
import itertools
import operator
import time

from absl import logging

from deepvariant.labeler import variant_labeler
from deepvariant.protos import deepvariant_pb2
from third_party.nucleus.util import struct_utils
from third_party.nucleus.util import variant_utils
from third_party.nucleus.util import variantcall_utils

VariantAndGenotypes = collections.namedtuple(
    'VariantAndGenotype', ['variant', 'genotypes']
)

# The default maximum size of a variant group we'll try to label. See
# the HaplotypeLabeler class for more information.
_MAX_GROUP_SIZE = 8

# The default maximum distance between subsequent variants within a group. See
# the HaplotypeLabeler class for more information.
_MAX_SEPARATION_WITHIN_VARIANT_GROUP = 30

# The default maximum product of possible genotypes combinations.
_MAX_GT_OPTIONS_PRODUCT = 100000

# The maximum number of iterations we allow during haplotype enumeration
# to prevent indefinite hangs in highly complex regions (e.g., dense
# homopolymers).
# This is set to match _MAX_GT_OPTIONS_PRODUCT to keep complexity limits
# consistent across variant grouping and enumeration.
_MAX_ENUMERATION_ITERATIONS = 100000

# The variants that are within this value will be forcefully grouped together.
# This is to ensure that we don't decouple a candidate with its truth variant
# in variant dense regions.
# The value of this is set to 0bp because 1bp creates a lot of overhead.
# Context about the value: internal#comment3
_FORCE_GROUP_WITHIN_BP = 0

# The threshold in seconds above which progress and completion logging for
# haplotype enumeration will be emitted as INFO level rather than DEBUG level.
_ENUMERATION_LOG_THRESHOLD_SECONDS = 10

# True we will generate enough information into our logs to help debug bad
# regions.
_DEBUG_PRINTING_IS_ENABLED = False


class HaplotypeLabeler(variant_labeler.VariantLabeler):
  """Haplotype-based variant labeler."""

  def __init__(
      self,
      truth_vcf_reader,
      ref_reader,
      confident_regions,
      max_group_size=_MAX_GROUP_SIZE,
      max_separation=_MAX_SEPARATION_WITHIN_VARIANT_GROUP,
      max_gt_options_product=_MAX_GT_OPTIONS_PRODUCT,
      use_phasing=False,
  ):
    """Creates a new HaplotypeVariantLabeler.

    Args:
      truth_vcf_reader: a VcfReader object that points to our truth variant set.
      ref_reader: A FastaReader object we can use to get reference bases.
      confident_regions: A RangeSet containing all of the confidently called
        regions. A variant that falls outside of one of these regions will be
        receive a special not-confident marker.
      max_group_size: int >= 1. The maximum number of variants we'll attempt to
        label together. Larger values increase the runtime of the algorithm.
      max_separation: int >= 0. The maximum distance between variants within a
        group. Sequential variants separated by more than this value will be
        placed in separate groups for labeling.
      max_gt_options_product: int >= 0. The maximum number of combinations of
        genotypes (product of all genotypes in the group).
      use_phasing: bool. If True, use phased truth genotypes to break ties
        between candidate labelings that spell the same haplotypes in repeats.
        See find_best_matching_haplotypes.

    Raises:
      ValueError: if vcf_reader is None.
    """
    super().__init__(
        truth_vcf_reader=truth_vcf_reader,
        confident_regions=confident_regions,
        ref_reader=ref_reader,
    )
    if confident_regions is None:
      raise ValueError('confident_regions cannot be None for HaplotypeLabeler.')
    self.max_group_size = max_group_size
    self.max_separation = max_separation
    self.max_gt_options_product = max_gt_options_product
    self.use_phasing = use_phasing
    self._metrics = deepvariant_pb2.LabelingMetrics()

  def label_variants(self, variants, region):
    # Grab our truth variants and group up variants + truth into small enough
    # chunks that we can safely send them into our find_best_matching_haplotypes
    # function.
    truths = list(self._get_truth_variants(region))
    if truths:
      # Filter out homozygous reference labels.
      truths = [
          y
          for x, y in zip(
              map(lambda x: sum(x) > 0, _variant_genotypes(truths)), truths
          )
          if x
      ]
    grouped = group_variants(
        candidates=list(variants),
        truths=truths,
        max_group_size=self.max_group_size,
        max_separation=self.max_separation,
        max_gt_options_product=self.max_gt_options_product,
    )

    # Now loop over our grouped variants, labeling them, and yielding
    # VariantLabel objects.
    for candidates_group, truth_group, is_complexity_split in grouped:
      # Fast path: when there are no truth variants in this group, the optimal
      # match against empty (reference) truth is always homozygous reference
      # (0, 0) for all candidates. Skip reference FASTA extraction, sequence
      # slicing, and haplotype alignment for the entire group.
      if not truth_group:
        for candidate in candidates_group:
          is_confident = self._confident_regions.variant_overlaps(candidate)
          if not is_confident:
            self._metrics.n_non_confident_candidate_variant_sites += 1
          else:
            n_alts = len(candidate.alternate_bases)
            self._metrics.n_candidate_variant_sites += 1
            self._metrics.n_candidate_variant_alleles += n_alts
            self._metrics.n_false_positive_sites += 1
            self._metrics.n_false_positive_alleles += n_alts

          labeled = copy.deepcopy(candidate)
          if is_complexity_split:
            struct_utils.set_bool_field(labeled.info, 'FALLBACK_LABELED', True)
          yield variant_labeler.VariantLabel(
              is_confident=is_confident,
              genotype=(0, 0),
              variant=labeled,
          )
        continue

      ref = self.make_labeler_ref(candidates_group, truth_group)
      labeling = find_best_matching_haplotypes(
          candidates_group, truth_group, ref, use_phasing=self.use_phasing
      )
      if labeling is None:
        # Note this test must be 'is None' since label_variants can return an
        # empty list. When labeling is None due to complexity, we skip this
        # group and assign hom-ref genotypes to all candidates.
        logging.warning(
            'Failed to assign labels for group (%d candidates, %d truths).'
            ' Assigning hom-ref genotypes.',
            len(candidates_group),
            len(truth_group),
        )
        for candidate in candidates_group:
          labeled = copy.deepcopy(candidate)
          call = labeled.calls[0] if labeled.calls else labeled.calls.add()
          variantcall_utils.set_gt(call, (0, 0))
          struct_utils.set_bool_field(labeled.info, 'FALLBACK_LABELED', True)
          yield variant_labeler.VariantLabel(
              is_confident=self._confident_regions.variant_overlaps(labeled),
              genotype=(0, 0),
              variant=labeled,
          )
        continue

      self._update_metrics(labeling)
      for labeled in labeling.candidates_with_assigned_genotypes():
        # This logic doesn't make a huge amount of sense when you are doing
        # haplotype-based labeling. Currently we only say a variant is confident
        # if it overlaps the confident regions, which is the baseline behavior.
        # However, it may be useful to rethink how we establish a variant is
        # confident, as the "event" may be within the confident regions but
        # shifted outside due to differences in representational choices. Seems
        # like another approach would be to assign confidence if it has a
        # non-ref genotype (as we only consider confident truth variants) or if
        # it overlaps the confident regions.
        if is_complexity_split:
          # This group was split off from a larger group because the combined
          # genotype product exceeded max_gt_options_product. Tag it so it can
          # be identified and potentially filtered during training.
          struct_utils.set_bool_field(labeled.info, 'FALLBACK_LABELED', True)
        yield variant_labeler.VariantLabel(
            is_confident=self._confident_regions.variant_overlaps(labeled),
            genotype=tuple(labeled.calls[0].genotype),
            variant=labeled,
        )

  @property
  def metrics(self):
    """Gets the LabelingMetrics proto tracking metrics for this labeler."""
    return self._metrics

  def _update_metrics(self, labeling):
    """Update self._metrics with the HaplotypeMatch labeling results.

    This function updates the LabelingMetrics information in self._metrics using
    the labeling results in labeling.

    Args:
      labeling: HaplotypeMatch. The labeling information to use to update our
        LabelingMetrics.
    """

    def _n_alts_by_genotype(gt):
      """Returns the number of distinct alt alleles with non-zero genotype."""
      return len({g for g in gt if g > 0})

    def _is_hom_ref(gt):
      """Are all genotypes in gt the reference alleles (i.e., == 0)?"""
      return all(g == 0 for g in gt)

    def _has_alt_genotypes(gt):
      """Is any genotype in gt a non-ref (> 0) genotype?"""
      return any(g > 0 for g in gt)

    # Iterate over the truth variant and its associated original genotypes
    # (those provided by the input VCF) and the assigned genotypes (i.e., the
    # genotypes assigned to truth to make candidates and truth match haplotypes)
    # and compute a few metric values.
    for truth, original_gt, assigned_gt in zip(
        labeling.truths,
        labeling.original_truth_genotypes,
        labeling.truth_genotypes,
    ):
      n_alts_original = _n_alts_by_genotype(original_gt)

      self._metrics.n_truth_variant_sites += 1
      self._metrics.n_truth_variant_alleles += n_alts_original
      self._metrics.n_true_positive_sites += _has_alt_genotypes(assigned_gt)
      self._metrics.n_false_negative_sites += _is_hom_ref(assigned_gt)

      # If we have more than one alt allele in the original genotypes and the
      # assigned genotypes imply more or more are missing then we've got a
      # multi-allelic truth variant with some missing alleles.
      if (
          n_alts_original > 1
          and _n_alts_by_genotype(assigned_gt) < n_alts_original
      ):
        self._metrics.n_truth_multiallelics_sites_with_missed_alleles += 1

      # Iterate over the original and assigned genotypes for the truth variants
      # and count up the number of true positive alleles (i.e. original and
      # assigned genotypes are non-ref) and false negative alleles (i.e.,
      # original is non-ref but assigned is ref).
      for og, ag in zip(original_gt, assigned_gt):
        if og > 0:
          if ag > 0:
            self._metrics.n_true_positive_alleles += 1
          elif ag == 0:
            self._metrics.n_false_negative_alleles += 1

    # Create a dict from the start of truth to the truth variant itself and its
    # assigned genotypes. This is needed to compute site match counts below.
    truth_by_pos = {
        truth.start: (truth, gt)
        for truth, gt in zip(labeling.truths, labeling.truth_genotypes)
    }

    # Iterate over the candidates and their assigned genotypes to compute
    # the remaining metrics.
    #
    # Note that this counts all candidates, not just the ones in the confident
    # regions of the genome. This seems like a reasonable first approach, but it
    # may be necessary to restrict ourselves to only those overlapping the
    # confident regions.
    for candidate, genotype in zip(
        labeling.candidates, labeling.candidate_genotypes
    ):
      # If candidate isn't confident, add it to the non_confident count and
      # continue as the other metrics are only computed over confident
      # candidates.
      if not self._confident_regions.variant_overlaps(candidate):
        self._metrics.n_non_confident_candidate_variant_sites += 1
        continue

      n_alt_alleles = len(candidate.alternate_bases)
      self._metrics.n_candidate_variant_sites += 1
      self._metrics.n_candidate_variant_alleles += n_alt_alleles
      self._metrics.n_false_positive_sites += _is_hom_ref(genotype)
      self._metrics.n_false_positive_alleles += (
          n_alt_alleles - _n_alts_by_genotype(genotype)
      )

      # Use the truth_by_pos dict to determine which candidates occur at the
      # same position as a truth variant. If there is one, grab it and its
      # genotypes so we can compute metrics on exact position, allele, genotype
      # matches. If not, update the number of inexact matches if our candidate
      # is non-reference itself.
      truth, assigned_gt = truth_by_pos.get(candidate.start, (None, None))
      if truth:
        self._metrics.n_exact_position_matches += 1
        if sorted(candidate.alternate_bases) == sorted(truth.alternate_bases):
          self._metrics.n_exact_position_and_allele_matches += 1
          if sorted(genotype) == sorted(assigned_gt):
            self._metrics.n_exact_position_and_allele_and_genotype_matches += 1
      elif _has_alt_genotypes(genotype):
        self._metrics.n_inexact_position_matches += 1


ReferenceRegion = variant_labeler.ReferenceRegion


_CANDIDATE_MARKER = 'candidate'
_TRUTH_MARKER = 'truth'
_VariantToGroup = collections.namedtuple(
    '_VariantToGroup', ['start', 'type', 'variant']
)


def _raise_if_not_sorted_or_not_on_same_chromosome(variants):
  """Raises a ValueError if variants isn't sorted on the same chromosome."""
  if not variant_utils.variants_are_sorted(variants):
    raise ValueError('Variants must be sorted', variants)
  for v in variants[1:]:
    if variants[0].reference_name != v.reference_name:
      raise ValueError(
          'Variants (v1={}, v2={}) not on the same chromosome'.format(
              v.reference_name, variants[0].reference_name
          )
      )


def group_variants(
    candidates,
    truths,
    max_group_size=_MAX_GROUP_SIZE,
    max_separation=_MAX_SEPARATION_WITHIN_VARIANT_GROUP,
    max_gt_options_product=_MAX_GT_OPTIONS_PRODUCT,
    force_group_within_bp=_FORCE_GROUP_WITHIN_BP,
):
  """Splits candidate and truth variants into smaller groups if necessary.

  This function takes in a list of candidate and truth variants and splits up
  those lists into groups that respect the requirements of the max_group_size
  and max_separation arguments. This is necessary because the labeling algorithm
  is very expensive as a function of the number of input variants, so to avoid
  excessive runtime we break up our potentially large list of candidate and
  truth variants into smaller groups (max number controlled by max_group_size)
  based on a maximum distance allowed between the closest variants within the
  group.

  The current algorithm is a simple greedy one; we effectively merge the two
  variant lists together, make groups greedily on that list until either the
  maximum number of elements of a specific type (i.e., max_group_size of 2
  implies we can have up to two candidate variants or truth variants within a
  group) or we encounter a variant further away from the closest variant within
  the current group than allowed by max_separation.

  Args:
    candidates: list[nucleus.proto.Variant]. A sorted list of candidate variants
      on the same chromosome.
    truths: list[nucleus.proto.Variant]. A sorted list of truth variants on the
      same chromosome.
    max_group_size: int >= 0. The maximum number of variants of a specific type
      allowed within a group.
    max_separation: int >= 0. The maximum distance, in basepairs, allowed
      between the closest variants within a group.
    max_gt_options_product: int >= 0. The maximum number of combinations of
      genotypes (product of all genotypes in the group).
    force_group_within_bp: int >= 0. Variants within this many bps will be
      forced to be put in the same group. This is to ensure that we do not
      decouple candidates and truths in variant-dense regions. This value can be
      set to -1 for unit-test purposes. Setting -1 will not force any grouping
      of variants.

  Returns:
    A list of grouped variants in 2-tuples, such as:

      [(candidates1, truth_variants1), ...]

    where each tuple contains the candidate and truth variants for that group.

  Raises:
    ValueError: if any of the inputs are malformed.
  """
  if max_group_size < 0:
    raise ValueError('max_group_size={} must be >= 0'.format(max_group_size))
  if max_separation < 0:
    raise ValueError('max_separation={} must be >= 0'.format(max_separation))
  if max_gt_options_product < 0:
    raise ValueError(
        'max_gt_options_product={} must be >= 0'.format(max_gt_options_product)
    )
  _raise_if_not_sorted_or_not_on_same_chromosome(candidates)
  _raise_if_not_sorted_or_not_on_same_chromosome(truths)

  def _num_genotypes(variant):
    """For example, if there is 2 alts, there are 6 (==4*3/2) possible GTs."""
    num_ref_and_alts = len(variant.alternate_bases) + 1
    return (num_ref_and_alts + 1) * num_ref_and_alts / 2

  def to_grouped_variants(variants, candidate_type):
    """Converts a Variant proto to a _VariantToGroup tuple."""
    return [_VariantToGroup(v.start, candidate_type, v) for v in variants]

  def _of_type(group, required_type):
    """Selects a list of Variant protos from list[_VariantToGroup] of type."""
    return [gv.variant for gv in group if gv.type == required_type]

  def _split_grouped_variants(group, is_complexity_split):
    """Splits a list of _VariantToGroup into candidate and truth variants."""
    return (
        _of_type(group, _CANDIDATE_MARKER),
        _of_type(group, _TRUTH_MARKER),
        is_complexity_split,
    )

  def _include_in_variant_group(group, group_variant, new_gt_options_product):
    if not group:
      return True, False
    if new_gt_options_product >= max_gt_options_product:
      logging.debug(
          (
              'Not including more because genotype_options_product will '
              'be %s, which exceeds max(=%s)'
          ),
          new_gt_options_product,
          max_gt_options_product,
      )
      return False, True  # excluded due to complexity
    n_of_type = sum(1 for g in group if g.type == group_variant.type)
    if n_of_type >= max_group_size:
      return False, False
    else:
      return (
          any(
              group_variant.variant.start - g.variant.end + 1 <= max_separation
              for g in group
          ),
          False,
      )

  def _include_group_by_end_in_variant_group(
      group, group_by_end, new_gt_options_product
  ):
    """Returns (include, is_complexity_split)."""
    is_complexity_split = False
    for variant in group_by_end:
      include, complexity_split = _include_in_variant_group(
          group, variant, new_gt_options_product
      )
      if not include:
        is_complexity_split = is_complexity_split or complexity_split
        return False, is_complexity_split
    return True, False

  def _regroup_by_end(current_group, force_group_within_bp):
    """Regroups variants by end positions, if force_group_within_bp >= 0."""
    # If force_group_within_bp is negative, we don't need to group variants
    # by .end. Each variant should be in its own group.
    if force_group_within_bp < 0:
      return [[v] for v in current_group]

    # Group the elements based on the 'variant.end' attribute.
    # Here, I didn't sort by variant.end. The list should be sorted by
    # variant.start already, and I'm using that order.
    new_groups = []
    for _, group_items in itertools.groupby(
        current_group, key=operator.attrgetter('variant.end')
    ):
      new_groups.append(list(group_items))
    return new_groups

  # Convert our lists of variant protos into _VariantToGroup tuples compatible
  # with the heapq API (sorts on tuples), so we get a single iterable of
  # variants with marked types and sorted by start position (first element of
  # each tuple).
  groupable_variants = heapq.merge(
      to_grouped_variants(candidates, _CANDIDATE_MARKER),
      to_grouped_variants(truths, _TRUTH_MARKER),
  )

  # Go through groupable_variants:
  # First, group by variant.end if force_group_within_bp >= 0. Because any
  # variant that has the same end has to be in the same group anyway.
  # Then, consider each group, and merge them into groups according to
  # the predicate _include_group_by_end_in_variant_group.
  groups = []
  # Tracks whether each group was forced to split due to complexity.
  groups_complexity_split = []
  current_group = []
  current_gt_options_product = 1
  previous_pos_end = 0
  # Whether the *next* group to be emitted was split off due to complexity.
  next_group_is_complexity_split = False
  variants_groups_by_end = _regroup_by_end(
      groupable_variants, force_group_within_bp
  )
  for group_by_end in variants_groups_by_end:
    new_gt_options_product = current_gt_options_product
    for group_variant in group_by_end:
      new_gt_options_product *= _num_genotypes(group_variant.variant)
    distance_from_prev_variant = group_by_end[0].variant.end - previous_pos_end
    include, is_complexity_split = _include_group_by_end_in_variant_group(
        current_group, group_by_end, new_gt_options_product
    )
    if include or distance_from_prev_variant <= force_group_within_bp:
      current_group.extend(group_by_end)
      current_gt_options_product = new_gt_options_product
    else:
      groups.append(current_group)
      groups_complexity_split.append(next_group_is_complexity_split)
      current_group = group_by_end
      next_group_is_complexity_split = is_complexity_split
      current_gt_options_product = 1
      for v in group_by_end:
        current_gt_options_product *= _num_genotypes(v.variant)
    previous_pos_end = group_by_end[0].variant.end
  if current_group:
    groups.append(current_group)
    groups_complexity_split.append(next_group_is_complexity_split)

  # Finally split up each group into candidates, truths, and complexity flag.
  return [
      _split_grouped_variants(g, cs)
      for g, cs in zip(groups, groups_complexity_split)
  ]


def with_false_negative_genotypes(gt):
  """Returns a set of genotypes that includes false negatives.

  This function takes a concrete genotype for a Variant, such as (0, 1), and
  returns a set of genotypes that includes gt as well as all possible genotypes
  consistent with some of the alleles in gt being missed. For example, here are
  a few outputs for help understand what this means:

    input genotype (gt) => returned set of genotypes
    ------------------------------------------------

    # A hom-ref genotype doesn't have any alleles to miss.
    (0, 0)  => {(0, 0)}

    # Might miss the 1 allele, or not.
    (0, 1)  => {(0, 0), (0, 1)}

    # We could miss one, or both of the 1 alleles.
    (1, 1)  => {(0, 0), (0, 1), (1, 1)}

    # Multi-allelics are more complex, in that we could miss either the 1 or the
    # 2 allele, or both.
    (1, 2)  => {(0, 0), (0, 1), (0, 2), (1, 2)}

  Args:
    gt: iterable[int]: A genotype for a Variant, such as [0, 1] or [1, 1].

  Returns:
    A sorted list of tuples containing diploid genotypes.
  """
  alts = set(gt) - {0}
  return sorted(list({(0, 0), tuple(gt)} | {(0, alt) for alt in alts}))


class ImpossibleHaplotype(Exception):
  """Indicates that an impossible haplotype configuration has been observed."""

  pass


def _truth_allele_phase(variant, allele_index):
  """Returns which side of a phased truth genotype holds allele_index.

  Args:
    variant: nucleus.protos.Variant. A truth variant.
    allele_index: int. The allele index (0 for ref, >= 1 for alt).

  Returns:
    1 or 2 if the first call is phased and allele_index is on only that side of
    the genotype (e.g. 2 for allele 1 in 0|1), otherwise 0 (unknown).
  """
  if allele_index == 0 or not variant.calls or not variant.calls[0].is_phased:
    return 0
  gt = tuple(variant.calls[0].genotype)
  if len(gt) != 2 or gt[0] == gt[1]:
    return 0
  if gt[0] == allele_index:
    return 1
  if gt[1] == allele_index:
    return 2
  return 0


def _combine_phases(phase1, phase2):
  """Returns the phase of a haplotype made of two parts, or None on a conflict.

  Args:
    phase1: int or None. 0 (unknown), 1, or 2.
    phase2: int or None. 0 (unknown), 1, or 2.

  Returns:
    The known phase if the two parts agree (0 counts as agreeing with
    anything), or None if they hold alleles from opposite sides, or if either
    part is already None.
  """
  if phase1 is None or phase2 is None:
    return None
  if phase1 and phase2 and phase1 != phase2:
    return None
  return phase1 or phase2


def _haplotype_phase(variants, haploid_genotype):
  """Returns the phase of the alleles placed on one haplotype.

  Phased truth variants of a labeling group are assumed to share one phase set.
  Note that this only forbids putting alleles from both sides of the phased
  genotypes on one haplotype; it does not force two same-side alleles onto the
  same haplotype.

  Args:
    variants: Sequence[nucleus.protos.Variant]. The truth variants of a group.
    haploid_genotype: Sequence[int]. One allele index per variant.

  Returns:
    0, 1, or 2 (see _combine_phases), or None on a conflict.
  """
  phase = 0
  for variant, allele_index in zip(variants, haploid_genotype):
    phase = _combine_phases(phase, _truth_allele_phase(variant, allele_index))
  return phase


def enumerate_all_possible_haplotypes(
    variants,
    ref,
    enumeration_type,
    max_enumeration_iterations=_MAX_ENUMERATION_ITERATIONS,
    use_phasing=False,
):
  """Returns all possible haplotype/genotype combinations for variants.

  Args:
    variants: list[nucleus.protos.Variant]. A list of candidate variants, in
      coordinate-sorted order, all on the same chromosome.
    ref: ReferenceRegion. Used to get reference bases for variants. Must cover
      at least the span of the variants.
    enumeration_type: EnumerationType enum value. What kind of enumeration do we
      want to do? Can be either CANDIDATES or TRUTH.
    max_enumeration_iterations: int. The maximum product of genotype options to
      enumerate. If exceeded, we abort and return None.
    use_phasing: bool. If True, never put alleles from opposite sides of phased
      genotypes on one haplotype (see _haplotype_phase). If False (default),
      phase is ignored.

  Returns:
    Dict[Haplotypes, List[Genotypes]]
      where
      Genotypes = List[Genotype]
      Haplotypes = FrozenSet[str]

    Haplotypes is a set of either one or two strings, where each string is a
    haplotype (i.e., a series of bases) generated by the genotypes assigned to
    each variant. genotypes is a list of genotype tuples, in the same order as
    variants, indicating the genotype assignment for each variant. These
    genotypes are phased, so [(0, 1), (0, 1)] is not the same as
    [(0, 1), (1, 0)].
  """

  def create_haplotypes_recursive(variants_and_genotypes, last_pos):
    """Recursive driver to enumerate all haplotypes."""
    if not variants_and_genotypes:
      ref_str = ref.bases(last_pos, ref.end) if last_pos != ref.end else ''
      yield {(ref_str, 0)} if use_phasing else {ref_str}
    else:
      group, remaining = split_independent_variants(variants_and_genotypes)
      group_haplotypes, next_pos = phased_genotypes_to_haplotypes(
          group, last_pos, ref
      )
      prefix_haplotypes = list(
          all_diploid_haplotypes(
              group, group_haplotypes, use_phasing=use_phasing
          )
      )

      if not prefix_haplotypes:
        # prefix_haplotypes can be empty when group contains incompatible
        # variants making it impossible to construct any haplotypes for group.
        # For example, if group is:
        #   variant(start=6, alleles=("AAT", "A"), genotype=(0, 1))
        #   variant(start=7, alleles=("AT", "T"), genotype=(1, 1))
        # prefix_haplotypes will be empty because there's no way to construct
        # the haplotype where the variant@6 has a 1 genotype since it is
        # deleting away bases that overlap the variant@7 which has a genotype of
        # (1, 1), meaning it *has* to be present in some haplotype. In this
        # situation we raise a ImpossibleHaplotype exception, which is caught
        # in the outer loop, allowing us to bail out of the search ASAP.
        raise ImpossibleHaplotype

      for haplotypes in create_haplotypes_recursive(remaining, next_pos):
        for result in extend_haplotypes(prefix_haplotypes, haplotypes):
          yield result

  def create_haplotypes(variants_and_genotypes, last_pos):
    try:
      for r in create_haplotypes_recursive(variants_and_genotypes, last_pos):
        yield r
    except ImpossibleHaplotype:
      # See comment in create_haplotypes_recursive for more information, but in
      # this case we simply `pass`, as we cannot construct any valid haplotypes.
      pass

  t0_enum = time.time()
  genotype_options = genotype_options_for_variants(variants, enumeration_type)
  haplotypes_to_genotypes_dict = collections.OrderedDict()
  n_genotype_combos = 0
  for genotypes in itertools.product(*genotype_options):
    n_genotype_combos += 1
    if n_genotype_combos > max_enumeration_iterations:
      logging.warning(
          'Aborting haplotype enumeration: exceeded %d iterations for %d '
          'variants (type=%s). This group is too complex for haplotype '
          'labeling.',
          max_enumeration_iterations,
          len(variants),
          enumeration_type,
      )
      return None
    if n_genotype_combos % 5000 == 0:
      progress_elapsed = time.time() - t0_enum
      progress_log_fn = (
          logging.info
          if progress_elapsed > _ENUMERATION_LOG_THRESHOLD_SECONDS
          else logging.debug
      )
      progress_log_fn(
          'enumerate_all_possible_haplotypes progress: processed %d genotype '
          'combos (%.1fs elapsed)',
          n_genotype_combos,
          progress_elapsed,
      )
    paired = [VariantAndGenotypes(v, g) for v, g in zip(variants, genotypes)]
    for haplotypes in create_haplotypes(paired, ref.start):
      if use_phasing:
        # Phases only constrain the enumeration; matching uses sequences.
        key = frozenset(seq for seq, _ in haplotypes)
      else:
        key = frozenset(haplotypes)
      if key not in haplotypes_to_genotypes_dict:
        haplotypes_to_genotypes_dict[key] = []
      haplotypes_to_genotypes_dict[key].append(genotypes)
  elapsed = time.time() - t0_enum
  log_fn = (
      logging.info
      if elapsed > _ENUMERATION_LOG_THRESHOLD_SECONDS
      else logging.debug
  )
  log_fn(
      'enumerate_all_possible_haplotypes done: processed %d genotype combos '
      'in %.1fs',
      n_genotype_combos,
      elapsed,
  )
  return haplotypes_to_genotypes_dict


def all_diploid_haplotypes(
    variants_and_genotypes, genotypes2haplotype, use_phasing=False
):
  """Yields all diploid haplotypes for variants given their genotypes.

  Args:
    variants_and_genotypes: list[VariantAndGenotypes]. The variants of one group
      and the genotype assigned to each of them.
    genotypes2haplotype: dict[tuple[int], str]. Maps each haploid genotype (one
      allele index per variant) to the haplotype sequence it spells.
    use_phasing: bool. If False, yields sets of 1 or 2 haplotype strings. If
      True, yields sets of 1 or 2 (string, phase) tuples (see _haplotype_phase),
      and skips pairings where a haplotype would hold alleles from opposite
      sides of phased genotypes.

  Yields:
    Sets of 1 or 2 haplotypes (strings, or tuples if use_phasing is True).
  """

  def complement_haploid_genotype(haploid_genotype, genotypes):
    assert len(haploid_genotype) == len(genotypes)
    return tuple(
        g1[1] if hg1 == g1[0] and len(g1) == 2 else g1[0]
        for hg1, g1 in zip(haploid_genotype, genotypes)
    )

  genotypes = [vg.genotypes for vg in variants_and_genotypes]
  variants = [vg.variant for vg in variants_and_genotypes]
  generated_already = set()
  for haploid_genotype, haplotype in genotypes2haplotype.items():
    complement = complement_haploid_genotype(haploid_genotype, genotypes)
    complement_haplotype = genotypes2haplotype.get(complement, None)
    if complement_haplotype is not None and complement not in generated_already:
      if not use_phasing:
        generated_already.add(haploid_genotype)
        yield {haplotype, complement_haplotype}
        continue
      phase1 = _haplotype_phase(variants, haploid_genotype)
      phase2 = _haplotype_phase(variants, complement)
      if phase1 is None or phase2 is None:
        continue
      generated_already.add(haploid_genotype)
      yield {(haplotype, phase1), (complement_haplotype, phase2)}


class EnumerationType(enum.Enum):
  """Enumeration type indicating how we should explore genotype configurations.

  See genotype_options_for_variants for more information.
  """

  # This enumeration produces all possible genotype combinations for a variant.
  CANDIDATES = 1
  # This enumeration type will produce all combinations of the provided genotype
  # for the variant with genotypes that allow for one or more of the
  # non-reference genotypes to be missed.
  TRUTH = 2
  # This enumeration type will only produce a single (0, 0) genotype option for
  # each variant.
  ONLY_HOM_REF = 3


def genotype_options_for_variants(variants, enumeration_type):
  """Returns a list of sets of possible genotypes for each variant in variants.

  This function takes a list of variants and enumeration_type and produces a
  list of possible genotypes for each variant in order.

  If enumeration_type is ONLY_HOM_REF, then we return a singleton set for each
  variant containing only the hom-ref genotype (0, 0). If enumeration_type is
  TRUTH, then each variant must have an associated genotype field values, say
  (A, B), and we return the set genotype as well as all possible false negative
  genotypes. In our example, this means we'd return {(A, B), (0, A), (0, B),
  (0, 0)} as we could miss either the A, the B, or both alleles. If the
  enumeration_type is CANDIDATES, we don't require the Variant protos to have
  existing genotype field values and instead enumerate all possible unphased
  genotypes for each variant given its alternative alleles of each variant. For
  example, if we have a Variant with alleles = 'A' and 'C', we would return the
  three possible diploid genotypes {(0, 0), (0, 1), (1, 1)}.

  Args:
    variants: List[nucleus.protos.Variant]. A list of Variant protos to provide
      genotype options for. Some enumeration types may require the protos to
      have existing genotypes in their calls[] subfield.
    enumeration_type: EnumerationType. The kind of genotypes we want to explore
      for each variant.

  Returns:
    A list of sets with the same length and "order" as variants. Each set
    contains one or more diploid genotype tuples [e.g., (0, 1)] that
    collectively represent the possible genotypes we need to explore.

  Raises:
    ValueError: if enumeration_type isn't one of the valid options.
  """
  if enumeration_type == EnumerationType.TRUTH:
    return [
        with_false_negative_genotypes(x) for x in _variant_genotypes(variants)
    ]
  elif enumeration_type == EnumerationType.CANDIDATES:
    return [
        [
            (i, j)
            for i, j, _, _ in variant_utils.genotype_ordering_in_likelihoods(v)
        ]
        for v in variants
    ]
  elif enumeration_type == EnumerationType.ONLY_HOM_REF:
    return [{(0, 0)}] * len(variants)
  else:
    raise ValueError('Unexpected EnumerationType', enumeration_type)


def split_independent_variants(variants_and_genotypes):
  """Splits variants_and_genotypes into an overlapping group and remaining."""
  if not variants_and_genotypes:
    raise ValueError('Expected at least one value in variants_and_genotypes')

  overlaps = [variants_and_genotypes[0]]
  for i in range(1, len(variants_and_genotypes)):
    vgi = variants_and_genotypes[i].variant
    if any(variant_utils.variants_overlap(vg.variant, vgi) for vg in overlaps):
      overlaps.append(variants_and_genotypes[i])
    else:
      return overlaps, variants_and_genotypes[i:]
  return overlaps, []


def extend_haplotypes(prefix_haplotypes_list, haplotypes):
  """Yields all diploid combinations of prefix_haplotypes_list x haplotypes.

  Args:
    prefix_haplotypes_list: list[set[string]]: prefix_haplotypes_list contains a
      list of set[string], which are just like haplotypes (i.e., contains 1 or 2
      strings), that collectively represent all possible prefixes of haplotypes.
      With phasing (see enumerate_all_possible_haplotypes), the elements are
      (string, phase) tuples instead of strings.
    haplotypes: set[string]. A set containing 1 or 2 haplotype strings. So it
      looks like {h} or {h1, h2}. With phasing, (string, phase) tuples.

  Yields:
    A series of set[string], each containing 1 or 2 haplotype strings. With
    phasing, sets of (string, phase) tuples, and only the combinations
    whose phases agree.

  Raises:
    ValueError: if any of the arguments are invalid.
  """
  if not prefix_haplotypes_list:
    raise ValueError('prefix_haplotypes_list cannot be empty')
  if len(haplotypes) not in {1, 2}:
    raise ValueError('haplotypes must have exactly 1 or 2 elements', haplotypes)

  if isinstance(next(iter(haplotypes)), tuple):
    yield from _extend_phased_haplotypes(prefix_haplotypes_list, haplotypes)
    return

  for prefix_haplotypes in prefix_haplotypes_list:
    if len(prefix_haplotypes) == 1:
      (f,) = prefix_haplotypes
      yield {f + h for h in haplotypes}
    else:
      f1, f2 = sorted(prefix_haplotypes)
      if len(haplotypes) == 1:
        (h,) = haplotypes
        yield {f1 + h, f2 + h}
      else:
        h1, h2 = sorted(haplotypes)
        yield {f1 + h1, f2 + h2}
        yield {f1 + h2, f2 + h1}


def _extend_phased_haplotypes(prefix_haplotypes_list, haplotypes):
  """Version of extend_haplotypes for (string, phase) tuples.

  Same pairings as extend_haplotypes, but a prefix and a suffix are only joined
  if their phases agree (see _combine_phases).

  Args:
    prefix_haplotypes_list: list[set[tuple[str, int]]]. All possible prefixes.
    haplotypes: set[tuple[str, int]]. 1 or 2 haplotypes to append.

  Yields:
    Sets of 1 or 2 (string, phase) tuples.
  """
  suffixes = sorted(haplotypes)
  for prefix_haplotypes in prefix_haplotypes_list:
    prefixes = sorted(prefix_haplotypes)
    if len(prefixes) == 1:
      pairings = [[(prefixes[0], h) for h in suffixes]]
    elif len(suffixes) == 1:
      pairings = [[(f, suffixes[0]) for f in prefixes]]
    else:
      pairings = [
          zip(prefixes, suffixes),
          zip(prefixes, reversed(suffixes)),
      ]
    for pairing in pairings:
      joined = set()
      for (f_seq, f_phase), (h_seq, h_phase) in pairing:
        phase = _combine_phases(f_phase, h_phase)
        if phase is None:
          break
        joined.add((f_seq + h_seq, phase))
      else:
        yield joined


def phased_genotypes_to_haplotypes(variants_and_genotypes, start, ref):
  """Returns a map from phased genotypes => haplotype sequences.

  This function creates a map from all possible haploid genotypes of the
  genotypes in variants_and_genotypes to their corresponding haplotype sequences
  implied by the variants, ref, start, and their genotypes. This map can be used
  to efficiently look up the haplotype sequence for any haploid genotype.

  Args:
    variants_and_genotypes: list[VariantAndGenotypes]. The variants and
      associated genotypes to use to build the dictionary.
    start: int >= 0. The position on the genome to start constructing our
      haplotypes at.
    ref: ReferenceRegion. Object containing the reference genome bases we use to
      construct our haplotypes.

  Returns:
    A 2-tuple. The first element is a dictionary[tuple, string], where each key
    is a phased haploid genotype and its value is the haplotype sequence implied
    by that genotype given the variants and the reference genome. The second
    position is the ending position of the haplotype on the reference genome.
  """
  genotypes_to_haplotypes = {}
  genotypes = [vg.genotypes for vg in variants_and_genotypes]
  variants = [vg.variant for vg in variants_and_genotypes]
  all_haploid_genotypes = sorted(set(itertools.product(*genotypes)))
  end = max(v.end for v in variants)
  for phased in all_haploid_genotypes:
    haplotype = build_haplotype(variants, phased, ref, start, end)
    if haplotype:
      genotypes_to_haplotypes[phased] = haplotype
  return genotypes_to_haplotypes, end


def _get_longest_common_suffix_length(allele_a, allele_b):
  """Returns the length of the longest common suffix between two alleles.

  This helps to reduce deletions like GAA -> GA that has common suffix bases.

  Args:
    allele_a: str. The first allele.
    allele_b: str. The second allele.
  """
  if not allele_a or not allele_b:
    return 0
  i = len(allele_a)
  j = len(allele_b)
  longest_common_suffix_length = 0
  while i > 0 and j > 0 and allele_a[i - 1] == allele_b[j - 1]:
    i -= 1
    j -= 1
    longest_common_suffix_length += 1
  return longest_common_suffix_length


def build_haplotype(variants, allele_indices, ref, ref_start, ref_end):
  """Builds the haplotype string from variants and its phased gneotypes.

  This function takes a list of variants and associated phased genotypes and
  constructs the haplotype sequence implied by variants and its genotypes. For
  example, suppose we have two variants:

    ref: CAGC where the first base (C) is at position 10.
    chr20:10 A=>C
    chr20:11 G=>T
    allele_indices: [0, 1]

  We would receive arguments here of a list of two variants and a list of the
  allele_indices [0, 1]. We now look up which base is implied for the variant
  (e.g., [0, 1] takes the reference bases from variant 1 at 10 and then the
  first alternate allele of variant 2 at 11). If ref_start is 9, we would then
  construct the haplotype as:

  haplotype is 'CATC' derived as follows:
    'C' [ref_prefix, since ref_start=]
    +
    'A' (variant1 has a genotype of 0)
    +
    'T' (variant2 has a genotype of 1)
    +
    'C' [ref_postfix if ref_end == 13]
    = 'CATC'

  Args:
    variants: list[nucleus.protos.Variant]: The variants to use in constructing
      the haplotype.
    allele_indices: list[int]: The list of allele_indexes (where 0 means
      reference_bases and > 0 implies alternative bases, following the
      VariantCall genotypes semantics).
    ref: ReferenceRegion. Used to get the reference bases.
    ref_start: int >= 0. The first position (zero-indexed, inclusive) in the
      genome where we want to start constructing our haplotype.
    ref_end: int >= 0 and > ref_start. The last position (zero-indexed,
      exclusive) in the genome where we want to end constructing our haplotype.

  Returns:
    A string containing the haplotype bases, or None, if any variant starts
    before ref_start and has a non-reference genotype.

  Raises:
    ValueError: If any of the input arguments are malformed or otherwise violate
    the assumptions of this algorithm.
  """
  if len(variants) != len(allele_indices):
    raise ValueError(
        'Expected the same number of variants {} as allele_indices {}'.format(
            len(variants), len(allele_indices)
        )
    )
  if ref_start < 0 or ref_start >= ref_end:
    raise ValueError(
        'expected ref_start {} < ref_end {}'.format(ref_start, ref_end)
    )

  parts = []
  position = ref_start
  for variant, allele_index in zip(variants, allele_indices):
    if variant.start < position:
      if allele_index != 0:
        return None
    else:
      ref_prefix = ref.bases(position, variant.start)
      reference_allele = variant.reference_bases
      allele = _allele_from_index(variant, allele_index)
      # This is to check if we can reduce the variant that has common suffix
      # like GAA -> GA.
      longest_common_suffix_length = _get_longest_common_suffix_length(
          reference_allele, allele
      )
      if allele_index == 0:
        # Update our position variable to be the next reference base we want to
        # use when further constructing our haplotype string. If we are using
        # the reference base, we start our position at the base after variant
        # start, whereas if we are using a non-reference base we use the
        # variant.end.
        #
        # This special-case is needed to handle deletion alleles properly. If we
        # have a deletion (e.g., AA => A with start = 10 and end = 12) then we
        # only want to skip to position 12 for the next reference bases if we
        # have have the deletion, otherwise we'd miss the second 'A' base which
        # is really there (the variant isn't present, after all). Another
        # consequence of this choice we only want to add the first base of the
        # reference allele, not the whole string, since this would append all of
        # deletion bases inappropriately to our haplotype.
        allele = allele[0]
        position = variant.start + 1
      elif (
          len(reference_allele) == 1
          or len(allele) == 1
          or longest_common_suffix_length == 0
      ):
        # This is a simple case where the alleles are synonmyms in length, or
        # an insertion. So, we can just use the variant.end position.
        # In other case, if longest_common_suffix_length is 0, it means we can't
        # reduce the variant, so we have to use the entire alt_allele.
        position = variant.end
      else:
        # This is where we handle deletions like [GAA -> G, GA] which has common
        # bases. If we are dealing with GAA ->GA then we don't need to move the
        # position to the end of the alt_allele, as there could be a SNP at the
        # third position which is not in the variant list.
        allele = allele[:-longest_common_suffix_length]
        position = variant.end - longest_common_suffix_length
      parts.append(ref_prefix + allele)

  # We have some bases left to add between the position of our last variant
  # and the ref_end, so append those now.
  if position < ref_end:
    parts.append(ref.bases(position, ref_end))

  return ''.join(parts)


class HaplotypeMatch:
  """DataClass holding information about a matching of variants.

  The haplotype labeling algorithm, at its core, searches for an assignment of
  genotypes to the candidate variants and the truth variants that result in the
  same diploid haplotype sequences, which we call a match. All of the
  information in that previous sentence is captured here as class attributes:

  Attributes:
    haplotypes: list[str]. The sorted list of haplotypes produced by this match.
    candidates: list[nucleus.proto.Variant]: The list of candidate variants.
    truths: list[nucleus.proto.Variant]: The list of true variants.
    candidate_genotypes: list[tuple]: The genotypes that, when assigned to the
      candidate variants, give rise to haplotypes.
    truth_genotypes: list[tuple]: The genotypes that, when assigned to the known
      variants, give rise to haplotypes.
  """

  def __init__(
      self, haplotypes, candidates, candidate_genotypes, truths, truth_genotypes
  ):
    if len(haplotypes) not in {1, 2}:
      raise ValueError('Expected 1 or 2 haplotypes but got', haplotypes)
    if len(candidates) != len(candidate_genotypes):
      raise ValueError(
          'candidates and candidate_genotypes should have the same length'
      )
    if len(truths) != len(truth_genotypes):
      raise ValueError('truths and truth_genotypes should have the same length')

    self.haplotypes = sorted(haplotypes)
    self.candidates = candidates
    self.truths = truths
    self.candidate_genotypes = candidate_genotypes
    self.truth_genotypes = truth_genotypes

    # Computed on-demand.
    self._n_false_positives = None
    self._n_false_negatives = None

  def __str__(self):
    return (
        'HaplotypeMatch(haplotypes={}, false_negatives={}, '
        'false_positives={} true_positives={} match_metrics={}, '
        'variant_gts={}, true_gts={})'
    ).format(
        self.haplotypes,
        self.n_false_negatives,
        self.n_false_positives,
        self.n_true_positives,
        self.match_metrics,
        self.candidate_genotypes,
        self.truth_genotypes,
    )

  __repr__ = __str__

  @property
  def original_truth_genotypes(self):
    return _variant_genotypes(self.truths)

  @property
  def match_metrics(self):
    """Quality of this match.

    Lower scores are better.

    Returns:
      tuple[int] where all elements are >= 0: The tuple is suitable for sorting
      matches, so that sorted(matches, key=lambda x: x.match_metrics) will rank
      matches so that the best option is first.
    """
    return (
        self.n_false_negatives,
        self.n_false_positives,
        self.n_true_positives,
    )

  @property
  def n_true_positives(self):
    """Gets the number of candidates whose matched genotype is not (0, 0).

    Since the candidates don't have expected genotypes, we can only count each
    site instead of each genotype. So this is the number of candidates whose
    matched genotype is not (0, 0).

    Returns:
      int >= 0.
    """
    return len(self.candidate_genotypes) - self.n_false_positives

  @property
  def n_false_positives(self):
    """Gets the number of candidates whose matched genotype is (0, 0).

    Since the candidates don't have expected genotypes, we can only count each
    site instead of each genotype. So this is the number of candidates whose
    matched genotype is (0, 0).

    Returns:
      int >= 0.
    """
    if self._n_false_positives is None:
      self._n_false_positives = sum(
          sum(gt) == 0 for gt in self.candidate_genotypes
      )
    return self._n_false_positives

  @property
  def n_false_negatives(self):
    """Gets the number of missed true genotypes.

    This is the sum of missed non-ref genotypes over all truth variants. So if
    we have a matched truth genotype of (0, 1) and the true genotype is (1, 1),
    then we have 1 FN. If the matched genotype were (0, 0), we'd have 2 FNs.

    Returns:
      int >= 0.
    """
    if self._n_false_negatives is None:
      self._n_false_negatives = sum(
          n_zeroes(assigned_gt) - n_zeroes(original_gt)
          for original_gt, assigned_gt in zip(
              self.original_truth_genotypes, self.truth_genotypes
          )
      )
    return self._n_false_negatives

  def candidates_with_assigned_genotypes(self):
    """Gets a copy of our candidates with their matched genotypes.

    Returns:
      list[Variant protobuf]: Returns a copy of self.candidates in order, with
      genotypes corresponding to their matched genotypes. Any previous genotypes
      in these Variants will be overwrite. If no VariantCall is present one will
      be added.
    """
    with_gts = [copy.deepcopy(v) for v in self.candidates]
    for variant, gt in zip(with_gts, self.candidate_genotypes):
      call = variant.calls[0] if variant.calls else variant.calls.add()
      variantcall_utils.set_gt(call, gt)
    return with_gts


def deduplicate_haplotypes(haplotypes_to_genotypes_dict):
  """Returns a new dictionary with deduplicated value.

  Type description:
    Genotype = Tuple[int, int]
    Genotypes = List[Genotype]
    Haplotypes = FrozenSet[str]

  The type of the input `haplotypes_to_genotypes_dict` is:
    Dict[Haplotypes, List[Genotypes]]

  whereas the return type of deduplicate_haplotypes (this function) is:

  Dict[Haplotypes, Genotypes].

  This function goes through the values in `haplotypes_to_genotypes_dict` and
  keeps only a single example of Genotypes if there are multiple elements of
  the list that have the same haplotypes. Duplicates are expected
  in the list because different genotype configurations can sometimes produce
  the same set of haplotypes, and analyzing a dict of possible
  haplotypes/genotypes combinations with duplicates is much harder and less
  efficient than the deduplicated dict.

  Args:
    haplotypes_to_genotypes_dict: Dict[Haplotypes, List[Genotypes]].

  Returns:
    Dict[Haplotypes, Genotypes].
  """
  retval = {}
  for haplotypes, genotypes in haplotypes_to_genotypes_dict.items():
    # Pick the lexicographically largest genotype combination for
    # determinism and to prefer left-aligned variant representations.
    # Previously we kept genotypes[-1] from a sorted list, which had the
    # same effect.
    retval[haplotypes] = max(genotypes)
  return retval


def _is_partial_representation(candidate, truth):
  """Checks if candidate is a partial representation of a truth variant.

  A candidate is considered partial when it represents a different
  normalization or subset of a truth variant that cannot be reconciled by
  downstream evaluation tools like hap.py. Specifically:

  1. Same position, different REF: The candidate uses a different reference
     representation than truth, meaning its ALT alleles encode a different
     genomic span and cannot directly correspond to truth alleles.

  2. Candidate within truth's span: The candidate starts at a position
     strictly within the truth variant's reference span, indicating it
     captures only a portion of the truth's larger event.

  Note: Same position and same REF with fewer ALT alleles is NOT considered
  partial — the candidate legitimately represents a subset of truth alleles.

  Args:
    candidate: nucleus.protos.Variant. The candidate variant.
    truth: nucleus.protos.Variant. The truth variant.

  Returns:
    True if the candidate is a partial representation of the truth.
  """
  if candidate.start == truth.start:
    # Same position but different REF alleles: the candidate uses a different
    # reference representation, so its ALT alleles cannot directly correspond
    # to truth ALT alleles. This is a representation mismatch.
    if candidate.reference_bases != truth.reference_bases:
      return True
    # Same position, same REF: candidate legitimately represents a subset of
    # truth alleles (e.g., truth has ALTs G,C and candidate has ALT C).
    return False

  # Candidate starts within the truth variant's reference span: the candidate
  # captures only a sub-region of a larger truth event.
  if truth.start < candidate.start < truth.end:
    return True

  return False


def _demote_partial_matches(match):
  """Demotes candidates that are partial representations of degraded truths.

  When the best haplotype match has false negatives (truth variants whose
  assigned genotype has fewer non-ref alleles than the original), this function
  checks if any candidate with a non-ref genotype positionally overlaps a
  degraded truth variant and is a partial representation of it. If so, the
  candidate's genotype is demoted to hom-ref (0, 0).

  This prevents the labeler from confidently assigning non-ref genotypes to
  candidates that only partially capture a complex truth variant. Such partial
  matches cause downstream evaluation tools (e.g., hap.py) to reject the
  candidate as a false positive while counting the truth as a false negative.

  Args:
    match: HaplotypeMatch. The best match from select_best_haplotype_match.

  Returns:
    A HaplotypeMatch with demoted candidate genotypes, or the original match
    if no candidates were demoted.
  """
  if match.n_false_negatives == 0:
    return match

  new_candidate_genotypes = list(match.candidate_genotypes)
  changed = False

  for truth, orig_gt, assigned_gt in zip(
      match.truths, match.original_truth_genotypes, match.truth_genotypes
  ):
    # Check if this truth variant was degraded (assigned fewer non-ref
    # alleles than the original genotype).
    orig_nonref = sum(1 for g in orig_gt if g > 0)
    assigned_nonref = sum(1 for g in assigned_gt if g > 0)
    if assigned_nonref >= orig_nonref:
      continue

    # This truth has missed alleles. Check for overlapping candidates.
    for c_idx, (candidate, c_gt) in enumerate(
        zip(match.candidates, new_candidate_genotypes)
    ):
      if sum(c_gt) == 0:
        continue  # Already hom-ref, skip.

      # Check positional overlap between candidate and truth.
      if not (candidate.start < truth.end and truth.start < candidate.end):
        continue

      # Check if this candidate is a partial representation of the truth.
      if _is_partial_representation(candidate, truth):
        new_candidate_genotypes[c_idx] = (0, 0)
        changed = True

  if changed:
    return HaplotypeMatch(
        haplotypes=match.haplotypes,
        candidates=match.candidates,
        candidate_genotypes=new_candidate_genotypes,
        truths=match.truths,
        truth_genotypes=match.truth_genotypes,
    )
  return match


# TODO: Create a comparison engine that accepts an iterable of
# variants and truths, and yields information about each variant and
# truth variant sequentially. This should be the primary API. Refactor
# label_examples to use this new API. Then create a new implementation that does
# the fast version.
def find_best_matching_haplotypes(candidates, truths, ref, use_phasing=False):
  """Assigns genotypes to each variant to best match truths.

  See the module-level documentation for general information on how this
  algorithm works.

  Args:
    candidates: list[nucleus.protos.Variant]. A list of candidate variants, in
      coordinate-sorted order, all on the same chromosome.
    truths: list[nucleus.protos.Variant]. A list of truth variants, in
      coordinate-sorted order, for the same interval on the genome as variants.
    ref: ReferenceRegion. Used to get reference bases for variants. Must cover
      at least the span of the variants.
    use_phasing: bool. If True, truth haplotypes are only built in ways that
      agree with phased truth genotypes (see enumerate_all_possible_haplotypes).
      This decides between candidate genotypes that spell the same haplotypes in
      repeats. Candidate phase (e.g. ALT_PS) is not used.

  Returns:
    A HaplotypeMatch object describing the best assignment of genotypes between
    the candidates and truth_variants, or None, if no consistent assignment can
    be found.

  Raises:
    ValueError: If any inputs are malformed.
  """
  candidates = list(candidates)
  truths = list(truths)

  if _DEBUG_PRINTING_IS_ENABLED:
    _log_variants('candidates', candidates)
    _log_variants('truth', truths)

  if not variant_utils.variants_are_sorted(candidates):
    raise ValueError('candidates are not sorted', candidates)
  if not variant_utils.variants_are_sorted(truths):
    raise ValueError('truths are not sorted', truths)

  def _hom_ref_enum_if_empty(list_of_variants, non_empty_enum):
    """If list_of_variants is empty, use a ONLY_HOM_REF enum for speed."""
    return non_empty_enum if list_of_variants else EnumerationType.ONLY_HOM_REF

  truth_haplotypes_raw = enumerate_all_possible_haplotypes(
      truths,
      ref,
      _hom_ref_enum_if_empty(candidates, EnumerationType.TRUTH),
      use_phasing=use_phasing,
  )
  if truth_haplotypes_raw is None:
    logging.warning(
        'Truth haplotype enumeration aborted due to complexity. '
        'Falling back to None labeling for %d candidates, %d truths.',
        len(candidates),
        len(truths),
    )
    return None
  truth_haplotypes = deduplicate_haplotypes(truth_haplotypes_raw)

  candidate_enum_type = _hom_ref_enum_if_empty(
      truths, EnumerationType.CANDIDATES
  )
  # Note, it may be worth deduplicating these haplotypes as well.
  variant_haplotypes = enumerate_all_possible_haplotypes(
      candidates,
      ref,
      candidate_enum_type,
  )
  if variant_haplotypes is None:
    logging.warning(
        'Candidate haplotype enumeration aborted due to complexity. '
        'Falling back to None labeling for %d candidates, %d truths.',
        len(candidates),
        len(truths),
    )
    return None

  found = []
  for vh, vgt_list in variant_haplotypes.items():
    tgt = truth_haplotypes.get(vh)
    # Explicitly check tgt is  None, because () is a valid value for tgt
    # here to continue.
    if tgt is None:
      continue
    for vgt in vgt_list:
      found.append(
          HaplotypeMatch(
              haplotypes=vh,
              candidates=candidates,
              candidate_genotypes=vgt,
              truths=truths,
              truth_genotypes=tgt,
          )
      )

  if not found:
    return None
  else:
    best = select_best_haplotype_match(found)
    # Post-process: demote candidates that are partial representations of
    # degraded truth variants. This prevents confident labeling of candidates
    # that only partially capture a complex truth variant.
    best = _demote_partial_matches(best)
    return best


def _match_sort_key(match):
  """Returns a fully-deterministic sort key for a HaplotypeMatch.

  The primary key is match_metrics (lower is better).  When multiple matches
  tie on match_metrics we break ties by the candidate and truth genotype
  tuples so that the same match is always selected regardless of iteration
  order.

  Args:
    match: HaplotypeMatch. The match object to get the sort key for.
  """
  return (
      match.match_metrics,
      tuple(match.candidate_genotypes),
      tuple(match.truth_genotypes),
  )


def select_best_haplotype_match(all_matches):
  """Returns the best HaplotypeMatch among all_matches.

  The best matching HaplotypeMatch is the one with the lowest match_metrics
  score.  When multiple matches tie on match_metrics, the one with the
  lexicographically smallest (candidate_genotypes, truth_genotypes) is chosen
  for determinism.

  Args:
    all_matches: iterable[HaplotypeMatch]. An iterable of HaplotypeMatch objects
      we want to select the best match from.

  Returns:
    The best matching HaplotypeMatch object.
  """
  sorted_matches = sorted(all_matches, key=_match_sort_key)
  best = sorted_matches[0]
  equivalents = [
      f for f in all_matches if f.match_metrics == best.match_metrics
  ]

  # TODO: Why is this triggering so much?
  if len(equivalents) > 1:
    for i, f in enumerate(equivalents):
      extra_info = 'best' if i == 0 else i
      if _DEBUG_PRINTING_IS_ENABLED:
        logging.warning('Equivalent match to best: %s [%s]', f, extra_info)

  return sorted_matches[0]


# -----------------------------------------------------------------------------
#
# Private utility functions
#
# -----------------------------------------------------------------------------


def _variant_genotypes(variants, missing_genotypes_default=(-1, -1)):
  """Returns the genotypes of variants as a list of tuples.

  Args:
    variants: iterable[nucleus.protos.Variant]. The variants whose genotypes we
      want to get.
    missing_genotypes_default: tuple. If a variant in variants doesn't have
      genotypes, this value is returned. The default value is (-1, -1), the
      standard representation for "missing" diploid genotypes.

  Returns:
    list[nucleus.protos.Variant] protos in the same order as variants.
  """
  return [
      tuple(v.calls[0].genotype) if v.calls else missing_genotypes_default
      for v in variants
  ]


def _log_haplotypes(name, haplotypes):
  """Write basic information about haplotypes to logging.info."""
  logging.info('haplotypes: %s', name)
  for haplotype, genotypes in haplotypes:
    logging.info('  %s with %s', haplotype, genotypes)


def _log_variants(name, variants):
  """Write basic information about variants to logging.info."""
  logging.info('variants: %s [%d]', name, len(variants))
  for v in variants:
    logging.info(
        '  %s gt=%s', variant_utils.variant_key(v), _variant_genotypes([v])[0]
    )


def n_zeroes(l):
  """Returns the number of elements of l that are 0."""
  return sum(1 for x in l if x == 0)


def _allele_from_index(variant, allele_index):
  """Gets the reference_bases or alternative_bases for allele_index."""
  if allele_index == 0:
    return variant.reference_bases
  else:
    return variant.alternate_bases[allele_index - 1]
