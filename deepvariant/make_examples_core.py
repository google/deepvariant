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
"""Core functionality for step one of DeepVariant: Making examples."""

import collections
import copy
import fcntl
import gzip
import io
import itertools
import json
import math
import os
import random
import re
import struct
import sys
import tempfile
import time
from typing import (
    Any,
    DefaultDict,
    Dict,
    Iterable,
    Iterator,
    List,
    Mapping,
    Optional,
    Sequence,
    Set,
    Tuple,
    Union,
)

from absl import flags
from absl import logging
from etils import epath
from google.protobuf import text_format
import numpy as np


from deepvariant import allele_frequency
from deepvariant import calling_regions_utils
from deepvariant import dv_constants
from deepvariant import dv_utils
from deepvariant import dv_vcf_constants
from deepvariant import read_info_utils
from deepvariant import resources
from deepvariant import sample as sample_lib
from deepvariant import variant_caller as vc_base
from deepvariant import vcf_candidate_importer
from deepvariant import very_sensitive_caller
from deepvariant.gbz_base import gbz_base_reader
from deepvariant.labeler import combined_labeler
from deepvariant.labeler import customized_classes_labeler
from deepvariant.labeler import haplotype_labeler
from deepvariant.labeler import haplotype_labeler_v2
from deepvariant.labeler import positional_labeler
from deepvariant.labeler import variant_labeler
from deepvariant.protos import deepvariant_pb2
from deepvariant.python import allelecounter
from deepvariant.python import deep_variant_call_struct
from deepvariant.python import direct_phasing
from deepvariant.python import make_examples_native as make_examples_native_module
from deepvariant.python import methylation_aware_phasing
from deepvariant.python import pileup_image_native
from deepvariant.realigner import realigner as realigner_module
from deepvariant.small_model import inference as small_model_inference
from deepvariant.small_model import make_small_model_examples
from deepvariant.small_model import small_model_json
from deepvariant.vendor import timer
from tensorflow.python.platform import gfile
from third_party.nucleus.io import fasta
from third_party.nucleus.io import genomics_reader
from third_party.nucleus.io import sam
from third_party.nucleus.io import sharded_file_utils
from third_party.nucleus.io import vcf
from third_party.nucleus.io.python import range_struct
from third_party.nucleus.io.python import read_struct
from third_party.nucleus.protos import reads_pb2
from third_party.nucleus.protos import reference_pb2
from third_party.nucleus.protos import variants_pb2
from third_party.nucleus.util import ranges
from third_party.nucleus.util import utils
from third_party.nucleus.util import variant_utils
from third_party.nucleus.util import variantcall_utils

# pylint: disable=g-direct-tensorflow-import
from tensorflow.core.example import example_pb2
from tensorflow.core.example import feature_pb2
from tensorflow.python.lib.io import tf_record

# pylint: enable=g-direct-tensorflow-import

# For --runtime_by_region, these columns will be written out in this order.
RUNTIME_BY_REGION_COLUMNS = (
    'region',
    'get reads',
    'find candidates',
    'make pileup images',
    'write outputs',
    'num reads',
    'num candidates',
    'num examples',
    'small model generate examples',
    'small model call examples',
    'small model write variants',
    'small model total',
)

# For --read_phases_output, these columns will be written out in this order.
READ_PHASES_OUTPUT_COLUMNS = ('fragment_name', 'phase', 'region_order')

PHASING_ERROR_STATS_OUTPUT_COLUMNS = (
    'region',
    'num_reads_phase_1',
    'num_reads_phase_2',
    'num_reads_phase_0',
    'num_phase_errors',
)

CANDIDATES_TSV_COLUMNS_SINGLE_SAMPLE = (
    'chrom',
    'start',
    'end',
    'ref',
    'alt',
    'var_type',
    'label',
    'is_confident',
    'dp',
    'ad',
    'vaf',
)

CANDIDATES_TSV_COLUMNS = (
    'chrom',
    'start',
    'end',
    'ref',
    'alt',
    'var_type',
    'label',
    'is_confident',
    'dp',
    'ad',
    'vaf',
    'ndp',
    'nad',
    'naf',
)

# The name used for a sample if one is not specified or present in the reads.
_UNKNOWN_SAMPLE = 'UNKNOWN'

# candidate position -1 designates the end of region.
END_OF_REGION = -1

# candidate position -2 designate the end of partition. This is used to merge
# candidate positions from all shards.
END_OF_PARTITION = -2

# Maximum length of partition in bases. It is limited by available memory.
# TODO: For better flexibility it may be beneficial to expose it as a
# flag.
MAX_PARTITION_LEN = 1000000

# Non DNA regions larger than this value are excluded from processing.
MIN_NON_DNA_REGION = 300000

# Number of regions to use for computing mean coverage.
NUM_REGIONS_FOR_MEAN_COVERAGE = 1500

# Number of loci to use for computing mean coverage.
NUM_LOCI_FOR_MEAN_COVERAGE = 10

# Minimum difference between number of reads supporting each phase of an allele.
# This constant is used to determine allele phase by counting the number of
# supporting reads of each phase.
MIN_DIFF_READS_FOR_ALLELE_PHASE = 3

# Maximum number of reads supporting an opposite phase when allele phase is
# calculated. If number of reads for an opposite phase is larger than this
# value, we will assign phase 0 to the allele.
MAX_NUM_READS_FOR_OPPOSITE_PHASE = 2

# Ploidy of the organism.
PLOIDY = 2

# Minimum number of non-conflicting normal heterozygous SNPs overlapped by a
# single tumor read required to project the normal phase onto that read.
MIN_SNPS_FOR_NORMAL_PROJECTION = 1

# Minimum number of phased normal heterozygous SNPs overlapped by a single
# tumor read required to apply consensus fallback when conflicting votes exist.
MIN_SNPS_FOR_PROJECTION_CONSENSUS = 5

# Minimum fraction of overlapped phased normal heterozygous SNPs agreeing on the
# same haplotype required to assign a phase under consensus fallback.
MIN_FRACTION_FOR_PROJECTION_CONSENSUS = 0.80

# Default maximum genomic distance between consecutive phased normal variants
# before starting a new normal phase block during normal phase projection.
DEFAULT_PROJECTION_PHASING_MAX_GAP_SIZE = 10000

# ---------------------------------------------------------------------------
# Selecting variants of specific types (e.g., SNPs)
# ---------------------------------------------------------------------------


def _select_biallelic_snps(v):
  return variant_utils.is_snp(v) and variant_utils.is_biallelic(v)


def _select_biallelic_indels(v):
  return variant_utils.is_indel(v) and variant_utils.is_biallelic(v)


def _select_biallelic_insertions(v):
  return variant_utils.has_insertion(v) and variant_utils.is_biallelic(v)


def _select_biallelic_deletions(v):
  return variant_utils.has_deletion(v) and variant_utils.is_biallelic(v)


VARIANT_TYPE_SELECTORS = {
    'snps': _select_biallelic_snps,
    'indels': _select_biallelic_indels,
    'insertions': _select_biallelic_insertions,
    'deletions': _select_biallelic_deletions,
    'multi-allelics': variant_utils.is_multiallelic,
    'all': lambda v: True,
}

# ---------------------------------------------------------------------------
# Option handling
# ---------------------------------------------------------------------------


def assign_sample_name(sample_name_flag: str, reads_filenames: str) -> str:
  """Returns sample name derived from either sample_name flag or input BAM.

  Function derives sample_name from the flag. If flag is not set then
  sample_name is derived from input BAM.

  Args:
    sample_name_flag: string. sample_name flag value.
    reads_filenames: A list of filenames of an alignments file, e.g. BAM. The
      first of these will be used. May be empty.

  Returns:
    string. Derived sample name.
  """
  if sample_name_flag:
    sample_name = sample_name_flag
  elif reads_filenames:
    sam_header = sam.parse_sam_header(reads_filenames.split(',')[0])
    sample_name = extract_sample_name_from_sam_header(sam_header)
  else:
    sample_name = _UNKNOWN_SAMPLE
  return sample_name


def make_vc_options(
    sample_name: str, flags_obj: flags.FlagValues
) -> deepvariant_pb2.VariantCallerOptions:
  haploid_contigs_str = flags_obj.haploid_contigs or ''
  return deepvariant_pb2.VariantCallerOptions(
      min_count_snps=flags_obj.vsc_min_count_snps,
      min_count_indels=flags_obj.vsc_min_count_indels,
      min_fraction_snps=flags_obj.vsc_min_fraction_snps,
      min_fraction_indels=flags_obj.vsc_min_fraction_indels,
      min_fraction_multiplier=flags_obj.vsc_min_fraction_multiplier,
      require_non_target_allele_for_multiplier=(
          flags_obj.vsc_require_non_target_allele_for_multiplier
      ),
      max_fraction_indels_for_non_target_sample=flags_obj.vsc_max_fraction_indels_for_non_target_sample,
      max_fraction_snps_for_non_target_sample=flags_obj.vsc_max_fraction_snps_for_non_target_sample,
      vsc_min_indel_fraction_for_small_indels=flags_obj.vsc_min_indel_fraction_for_small_indels,
      vsc_min_indel_fraction_for_large_indels=flags_obj.vsc_min_indel_fraction_for_large_indels,
      vsc_small_indel_threshold=flags_obj.vsc_small_indel_threshold,
      vsc_min_fraction_for_small_insertions=flags_obj.vsc_min_fraction_for_small_insertions,
      vsc_min_fraction_for_large_insertions=flags_obj.vsc_min_fraction_for_large_insertions,
      vsc_small_insertion_threshold=flags_obj.vsc_small_insertion_threshold,
      vsc_min_fraction_for_small_deletions=flags_obj.vsc_min_fraction_for_small_deletions,
      vsc_min_fraction_for_large_deletions=flags_obj.vsc_min_fraction_for_large_deletions,
      vsc_small_deletion_threshold=flags_obj.vsc_small_deletion_threshold,
      # Not specified by default: fraction_reference_sites_to_emit,
      # Fixed random seed produced with 'od -vAn -N4 -tu4 < /dev/urandom'.
      random_seed=1400605801,
      sample_name=sample_name,
      p_error=flags_obj.p_error,
      max_gq=50,
      gq_resolution=flags_obj.gvcf_gq_binsize,
      ploidy=PLOIDY,
      skip_uncalled_genotypes=flags_obj.mode == 'training',
      phase_reads_region_padding_pct=dv_constants.PHASE_READS_REGION_PADDING_PCT,
      track_ref_reads=flags_obj.track_ref_reads,
      small_model_vaf_context_window_size=flags_obj.small_model_vaf_context_window_size,
      haploid_contigs=haploid_contigs_str.split(','),
      par_regions_bed=flags_obj.par_regions_bed,
      create_complex_alleles=flags_obj.create_complex_alleles,
      enable_methylation_aware_phasing=flags_obj.enable_methylation_aware_phasing,
      exclude_contigs_for_methylation_phasing=flags_obj.exclude_contigs_for_methylation_phasing,
      enable_methylation_calling=flags_obj.enable_methylation_calling,
      use_rejected_alleles=flags_obj.use_rejected_alleles,
  )


def parse_proto_enum_flag(
    proto_enum_pb2, flag_value, skip_unspecified_option=True
):
  """Parses a command line flag string value into a protobuf Enum value.

  Args:
    proto_enum_pb2: a enum_type_wrapper.EnumTypeWrapper type containing a proto
      enum definition. For example, this would be
      deepvariant_pb2.MakeExamplesOptions.Mode to get the MakeExamplesOptions
      Mode enum. See:
      https://developers.google.com/protocol-buffers/docs/reference/python-generated#enum
        for more information.
    flag_value: str. The name of the proto enum option from the command line we
      want to convert into the enum value.
    skip_unspecified_option: bool. If True, any enum options that include the
      string 'unspecified' (in any case) will be excluded from the list of
      allowed options in the ValueError raised if flag_value isn't valid.

  Returns:
    The enum value for flag_value in proto_enum_pb2

  Raises:
    ValueError: if flag_value isn't a valid enum name in proto_enum_pb2.
  """
  try:
    return proto_enum_pb2.Value(flag_value)
  except ValueError as exception:
    options = proto_enum_pb2.keys()
    if skip_unspecified_option:
      options = [o for o in options if 'unspecified' not in o.lower()]
    raise ValueError(
        'Unknown enum option "{}". Allowed options are {}'.format(
            flag_value, ','.join(sorted(options))
        )
    ) from exception


def resolve_sam_aux_fields(
    flags_obj: flags.FlagValues,
    provided_channels: List[str],
) -> List[str]:
  """Determines which auxiliary fields to parse based on passed options.

  Previously, options were used to set the aux fields to parse, but the list
  of AUX tags we require can be determined based on the set of flags
  or channels that are passed in.

  Args:
    flags_obj: DeepVariant Flag Options.
    provided_channels: The list of channels provided by the user.

  Returns:
    A list of auxiliary fields to parse.
  """
  aux_fields = set()

  # If the user is not phasing reads natively, but wants to sort by existing HP
  # haplotype tag, then add HP to aux fields to parse.
  if flags_obj.output_phasing_error_stats:
    logging.info(
        'Parsing HP AUX tag because --output_phasing_error_stats is set.'
    )
    aux_fields.add('HP')

  if not flags_obj.phase_reads:
    if (
        flags_obj.sort_by_haplotypes
        or flags_obj.reverse_haplotypes
        or flags_obj.random_reverse_haplotypes
        or 'haplotype' in provided_channels
    ):
      logging.info(
          'Parsing HP AUX tag because --phase_reads=False and'
          ' --sort_by_haplotypes, --reverse_haplotypes,'
          ' --random_reverse_haplotypes, and/or haplotype'
          ' channel is present.'
      )
      aux_fields.add('HP')

  # Original quality scores require the OQ tag.
  if flags_obj.use_original_quality_scores:
    logging.info(
        'Parsing OQ AUX tag because --use_original_quality_scores is set.'
    )
    aux_fields.add('OQ')

  # Add fields required for channels.
  if (
      'homopolymer_insertion_quality' in provided_channels
      or 'homopolymer_deletion_quality' in provided_channels
  ):
    logging.info(
        'Parsing tp AUX tag because homopolymer_insertion_quality or '
        'homopolymer_deletion_quality channel is present.'
    )
    aux_fields.add('tp')

  if 'inter_homopolymer_insertion_quality' in provided_channels:
    logging.info(
        'Parsing t0 AUX tag because inter_homopolymer_insertion_quality '
        'channel is present.'
    )
    aux_fields.add('t0')

  for base_mod_channel in ['base_methylation', 'base_6ma']:
    if base_mod_channel in provided_channels:
      logging.info(
          'Parsing MM, ML, and MN AUX tags because of base modification'
          ' channel.'
      )
      aux_fields.update(['MM', 'ML', 'MN'])

  if (
      flags_obj.enable_methylation_calling
      or flags_obj.enable_methylation_aware_phasing
  ):
    logging.info(
        'Parsing MM, ML, and MN AUX tags because --enable_methylation_calling'
        ' is set.'
    )
    aux_fields.update(['MM', 'ML', 'MN'])

  return list(aux_fields)


def logging_with_options(
    options: deepvariant_pb2.MakeExamplesOptions, message: str
):
  """If options contain multiple shards, log with task/shard prefix."""
  if options.num_shards > 1:
    prefix = 'Task {}/{}: '.format(options.task_id, options.num_shards)
  else:
    prefix = ''
  logging.info('%s%s', prefix, message)


def log_summary_stats(
    options: deepvariant_pb2.MakeExamplesOptions,
    candidate_metrics: deepvariant_pb2.CandidateMetrics,
    cnn_stats: deepvariant_pb2.MakeExamplesStats,
    small_model_stats: deepvariant_pb2.MakeExamplesStats,
) -> None:
  """Prints the summary stats in a neatly-formatted way."""
  message_rows = ['Summary stats:']
  message_rows.append(
      f'\t{str(candidate_metrics.n_candidates).rjust(12)} candidate variants'
      ' found'
  )
  if options.output_phase_info:
    message_rows.append(
        f'\t{str(candidate_metrics.n_phased_candidates).rjust(12)} candidate'
        ' variants phased'
    )
  if not options.skip_pileup_image_generation:
    message_rows.append(
        f'\t{str(cnn_stats.num_examples).rjust(12)} CNN examples written'
    )
  if options.write_small_model_examples:
    message_rows.append(
        f'\t{str(small_model_stats.num_examples).rjust(12)} small model'
        ' examples written'
    )
  if options.call_small_model_examples:
    message_rows.append(
        f'\t{str(small_model_stats.num_small_model_calls).rjust(12)} small'
        ' model examples called'
    )
  if options.filter_low_vaf_candidates:
    message_rows.append(
        f'\t{str(candidate_metrics.n_filtered_low_vaf).rjust(12)} candidates'
        ' filtered due to low VAF'
    )
  logging_with_options(options, '\n'.join(message_rows))


# ---------------------------------------------------------------------------
# Simple utilities
# ---------------------------------------------------------------------------


def in_training_mode(options):
  return options.mode == deepvariant_pb2.MakeExamplesOptions.TRAINING


def in_calling_mode(options):
  return options.mode == deepvariant_pb2.MakeExamplesOptions.CALLING


def in_calling_mode_from_flag(mode_flag):
  mode = deepvariant_pb2.MakeExamplesOptions.UNSPECIFIED
  if mode_flag:
    mode = parse_proto_enum_flag(
        deepvariant_pb2.MakeExamplesOptions.Mode, mode_flag.upper()
    )
  return mode == deepvariant_pb2.MakeExamplesOptions.CALLING


def in_candidate_sweep_mode(options):
  return options.mode == deepvariant_pb2.MakeExamplesOptions.CANDIDATE_SWEEP


def gvcf_output_enabled(options):
  """Returns True if we should be generating gVCF output."""
  return bool(options.gvcf_filename)


def only_true(
    *elts: List[reference_pb2.ContigInfo],
) -> List[List[reference_pb2.ContigInfo]]:
  """Returns the sublist of elements that evaluate to True."""
  return [elt for elt in elts if elt]


def extract_sample_name_from_sam_header(sam_header: reads_pb2.SamHeader) -> str:
  """Returns the sample name as derived from the SAM header.

  Args:
    sam_header: A SamHeader proto.

  Returns:
    The sample ID annotated in the read group.
  """
  samples_list = [rg.sample_id for rg in sam_header.read_groups if rg.sample_id]
  samples = set(samples_list)
  if not samples:
    logging.warning(
        (
            'No non-empty sample name found in the input reads. '
            'DeepVariant will use %s as the sample name. You can also '
            'provide a sample name with the --sample_name argument.'
        ),
        dv_constants.DEFAULT_SAMPLE_NAME,
    )
    return dv_constants.DEFAULT_SAMPLE_NAME
  elif len(samples) > 1:
    logging.warning(
        (
            'Multiple samples (%s) were found in the input reads. '
            'Please confirm this is intended. For now, DeepVariant '
            'will use the first sample name %s.'
        ),
        ', '.join(sorted(samples)),
        samples_list[0],
    )
    return samples_list[0]
  return next(iter(samples))


def trim_runtime(seconds: float) -> float:
  """Round seconds (float) to the nearest millisecond."""
  return round(seconds, 3)


# ---------------------------------------------------------------------------
# Utilities for working with labeling metrics
#
# ---------------------------------------------------------------------------


def read_make_examples_run_info(path):
  """Reads a MakeExamplesRunInfo proto in text_format from path."""
  with epath.Path(path).open() as f:
    return text_format.Parse(f.read(), deepvariant_pb2.MakeExamplesRunInfo())


def write_make_examples_run_info(run_info_proto, path):
  """Writes a MakeExamplesRunInfo proto in text_format to path."""
  with epath.Path(path).open('w') as writer:
    writer.write(
        '# proto-file: learning/genomics/deepvariant/protos/deepvariant.proto\n'
        '# proto-message: MakeExamplesRunInfo\n'
    )
    writer.write(text_format.MessageToString(run_info_proto))


# ---------------------------------------------------------------------------
# Region processing
# ---------------------------------------------------------------------------


def _ensure_consistent_contigs(
    ref_contigs: List[reference_pb2.ContigInfo],
    sam_contigs: List[reference_pb2.ContigInfo],
    vcf_contigs: Optional[List[reference_pb2.ContigInfo]],
    exclude_contig_names: Optional[Sequence[str]] = None,
    min_coverage_fraction: float = 1.0,
):
  """Returns the common contigs after ensuring 'enough' overlap.

  Args:
    ref_contigs: list of reference_pb2.ContigInfo protos in the reference
      genome.
    sam_contigs: list of reference_pb2.ContigInfo protos in the SAM/BAM file.
    vcf_contigs: list of reference_pb2.ContigInfo protos in the VCF if in
      training mode, or None otherwise.
    exclude_contig_names: list of strings of contig names to exclude from
      overlap consideration.
    min_coverage_fraction: The fraction of the reference contigs that must be
      shared with all inputs.

  Returns:
    The list of contigs common between all input sources.

  Raises:
    ValueError: The contigs are not sufficiently similar across input sources.
  """
  # Remove any excluded contigs from the ref_contigs, as we want to use the
  # selected contigs for our overlap comparison.
  if exclude_contig_names:
    ref_contigs = [c for c in ref_contigs if c.name not in exclude_contig_names]

  # Compute the common contigs among our inputs, and check that the contigs are
  # sufficiently consistent among each other.
  contigs = common_contigs(only_true(ref_contigs, sam_contigs))
  if vcf_contigs:
    # If VCF contigs exist, we just check the name (not the length).
    vcf_contigs_names = set([x.name for x in vcf_contigs])
    contigs = [x for x in contigs if x.name in vcf_contigs_names]
  validate_reference_contig_coverage(
      ref_contigs, contigs, min_coverage_fraction
  )
  return contigs


def common_contigs(
    contigs_list: List[List[reference_pb2.ContigInfo]],
) -> List[reference_pb2.ContigInfo]:
  """Gets a list of contigs found in all contigs in contigs_list.

  A common contig is considered one where the name and length in basepairs are
  the same.

  Args:
    contigs_list: A sequence of lists of ContigInfo protos.

  Returns:
    A list of ContigInfo protos. Note that the individual protos found in this
    returned list are shared with the ContigInfo protos found in contigs_list,
    so should not be modified.
  """

  def common2(
      contigs1: List[reference_pb2.ContigInfo],
      contigs2: List[reference_pb2.ContigInfo],
  ) -> List[reference_pb2.ContigInfo]:
    """Computes the common contigs between contigs1 and contigs2."""
    map2 = ranges.contigs_dict(contigs2)

    def is_common(contig1: reference_pb2.ContigInfo) -> bool:
      contig2 = map2.get(contig1.name, None)
      return contig2 and contig1.n_bases == contig2.n_bases  # pyrefly: ignore[bad-return]

    return [c for c in contigs1 if is_common(c)]

  # Compute the common contigs by recursively getting common contigs of our
  # cumulative set of contigs (common) and each contig in other_contigs.
  common = contigs_list[0]
  for other_contigs in contigs_list[1:]:
    common = common2(common, other_contigs)

  return common


def validate_reference_contig_coverage(
    ref_contigs: List[reference_pb2.ContigInfo],
    shared_contigs: List[reference_pb2.ContigInfo],
    min_coverage_fraction: float,
):
  """Validates that shared_contigs spans a sufficient amount of ref_contigs.

  Args:
    ref_contigs: List of ContigInfo protos. All of the contigs from our
      reference genome.
    shared_contigs: The subset of ref_contigs that we found in common with
      ref_contigs and all other genomics data sources.
    min_coverage_fraction: The minimum fraction of basepairs of ref_contigs that
      should be found among the shared_contigs.

  Raises:
    ValueError: If the fraction of covered bases is less than
      min_coverage_fraction.
  """

  def format_contig_matches():
    pieces = []
    common_map = ranges.contigs_dict(shared_contigs)
    for ref_contig in ref_contigs:
      status = 'matched' if ref_contig.name in common_map else 'IS MISSING'
      pieces.append(
          '\n"{}" is {} bp and {}'.format(
              ref_contig.name, ref_contig.n_bases, status
          )
      )
    return ', '.join(pieces)

  ref_bp = ranges.contigs_n_bases(ref_contigs)
  common_bp = ranges.contigs_n_bases(shared_contigs)
  coverage = common_bp / (1.0 * ref_bp)
  if not shared_contigs or coverage < min_coverage_fraction:
    raise ValueError(
        'Reference contigs span {} bases but only {} bases '
        '({:.2%}) were found in common among our input files. '
        'Check that the sources were created on a common genome '
        'reference build. Contig matches were: {}. Here is a '
        'useful article about different human genome reference '
        'builds:\n'
        'https://gatkforums.broadinstitute.org/gatk/discussion/'
        '11010/human-genome-reference-builds-grch38-hg38-b37-hg19'
        '\nPlease make sure the --ref input matches the build '
        'used for the input in --reads.'.format(
            ref_bp, common_bp, coverage, format_contig_matches()
        )
    )


def find_ref_n_regions(
    ref_reader: genomics_reader.GenomicsReader, min_region_len: int
) -> List[range_struct.RangeStruct]:
  """Returns List[nucleus.RangeStruct] regions containing Ns.

  Args:
    ref_reader: genomics_reader.GenomicsReader. Nucleus Fasta reader.
    min_region_len: int. Only regions larger than min_region_len are returned.

  Returns:
    A List of nucleus.RangeStruct containing regions of Ns in the
    reference.
  """
  ref_n_regions = []
  # ref_reader returns tuples of contig_name and vector of bases.
  for ref_name, bases in ref_reader.iterate():
    i = min_region_len - 1
    while i < len(bases):
      b = bases[i]
      if b not in vc_base.CANONICAL_DNA_BASES:
        # Seek back to find the start of N-region.
        j = i
        while j > 0 and bases[j] not in vc_base.CANONICAL_DNA_BASES:
          j -= 1
        start = j if j == 0 else j + 1
        # Seek forward to find the end of N-region.
        j = i
        while j < len(bases) and bases[j] not in vc_base.CANONICAL_DNA_BASES:
          j += 1
        end = j
        if end - start >= min_region_len:
          logging.info('Excluding %s:%d-%d', ref_name, start, end)
          ref_n_regions.append(ranges.make_range_struct(ref_name, start, end))
        i = end
      else:
        i += min_region_len - 1
  return ref_n_regions


def partition_by_candidates(
    regions: ranges.RangeSet, candidate_positions: List[int], max_size: int
) -> List[range_struct.RangeStruct]:
  """Splits our intervals so that none contain more than max_size candidates.

  Slices up the intervals in this RangeSet into a equivalent set of intervals
  (i.e., spanning the same number of candidates), each of which contains at most
  max_size candidates.

  This function does not modify this RangeSet.


  Args:
    regions: All calling regions that we need to process in all shards.
    candidate_positions: List[int]. List of candidate positions. Candidate
      positions are sorted within each genome contig. Candidates in each contig
      are terminated with END_OF_REGION.
    max_size: int > 0. The maximum number of candidates per interval.

  Returns:
    nucleus.RangeStruct objects, in sorted order.

  Raises:
    ValueError: if max_size <= 0.
  """
  if max_size <= 0:
    raise ValueError('max_size must be > 0: {}'.format(max_size))

  partitioned = []
  candidate_it = 0  # Current candidate's index
  # Iterate over regions and cut partitions with equal number of candidates.
  # candidate positions are local to for each region.
  # Candidate position = END_OF_REGION designates the last candidate in a
  # region. (Example: 1, 5, 7, -1, 2, 4, 7, -1)
  for interval in regions:
    num_of_candidates = 0
    refname = interval.reference_name
    partition_start = interval.start
    partition_end = interval.start
    # candidate_positions[candidate_it] == END_OF_REGION designates the last
    # candidate in the region. If it is reached then we need to close the
    # partition.
    while (
        candidate_it < len(candidate_positions)
        and candidate_positions[candidate_it] != END_OF_REGION
        and interval.start <= candidate_positions[candidate_it] < interval.end
    ):
      if (
          num_of_candidates == max_size
          or partition_end - partition_start >= MAX_PARTITION_LEN
      ):
        # It may happen that there are no candidates over the a very long span
        # (For example HG0002 chr1:125,000,000 - 140,000,000). In that case we
        # need to break this interval into smaller partitions. Making allele
        # counters for the very long intervals exhausts the memory quickly.
        for pos in range(partition_start, partition_end, MAX_PARTITION_LEN):
          partitioned.append(
              ranges.make_range_struct(
                  refname, pos, min(partition_end, pos + MAX_PARTITION_LEN)
              )
          )
        partition_start = partition_end
        partition_end = partition_start + 1
        num_of_candidates = 0
      else:
        partition_end = candidate_positions[candidate_it] + 1
        num_of_candidates += 1
      candidate_it += 1

    if (
        candidate_it < len(candidate_positions)
        and candidate_positions[candidate_it] == END_OF_REGION
    ):
      for pos in range(partition_start, interval.end, MAX_PARTITION_LEN):
        partitioned.append(
            ranges.make_range_struct(
                refname, pos, min(interval.end, pos + MAX_PARTITION_LEN)
            )
        )
      candidate_it += 1
    else:
      raise ValueError('Terminating item is missing in candidates list')
  return partitioned


def regions_to_process(
    contigs: Sequence[reference_pb2.ContigInfo],
    partition_size: int,
    calling_regions: Optional[ranges.RangeSet] = None,
    task_id: Optional[int] = None,
    num_shards: Optional[int] = None,
    candidates: Optional[List[int]] = None,
    round_robin_sampling: bool = True,
) -> Iterable[range_struct.RangeStruct]:
  """Determines the regions to process and partitions them into pieces.

  This function divides the genomes into regions we should process by
  intersecting the Ranges spanning all of the contigs with those from
  calling_regions, if provided. These intersected regions are then partitioned
  into pieces no bigger than partition_size bp in length.

  By construction we ensure that the regions are in genomic order, first w.r.t.
  the contigs and then within each contig by start and end of each region.

  This function can further subdivide these regions into a subset appropriate
  for a single task (task_id) among N tasks (num_shards) to process. The
  function ensures that:

    set(all_regions) = union(regions(task_0), ..., regions(task_n))

  when called with task_ids 0 ... N for num_shards = N.

  Args:
    contigs: Sequence of ContigInfo protos. Used to determine the initial ranges
      to process (i.e., all bases of these contigs) and the order of returned
      ranges.
    partition_size: The maximum size to make any region when partitioning.
    calling_regions: None or RangeSet. If provided, we will intersect the
      regions to process so that only those that overlap a region in this set
      are included.
    task_id: int >= 0 or None. The task_id of this job, which will be used to
      subdivide the total set of regions to process into just those that should
      be processed by this job. Must be < num_shards.
    num_shards: int >= 0 or None. The number of shards (i.e., the total number
      of tasks) we are running in parallel. Together with task_id determines the
      subset of regions we want to process.
    candidates: numpy array of int32 containing candidate positions. If
      candidate is provided then partition_by_candidates logic is used.
    round_robin_sampling: If true, sample regions are sampled among tasks in a
      round-robin fashion. This can help balance high-density regions among
      tasks, but results in candidates being output out of order.

  Returns:
    An iterable of nucleus.RangeStruct objects.

  Raises:
    ValueError: if task_id and num_shards are bad or inconsistent.
  """
  if (task_id is None) != (num_shards is None):
    raise ValueError(
        'Both task_id and num_shards must be present if either is',
        task_id,
        num_shards,
    )
  if num_shards:
    if num_shards < 0:
      raise ValueError('num_shards={} must be >= 0'.format(num_shards))
    if task_id < 0 or task_id >= num_shards:  # pyrefly: ignore[unsupported-operation]
      raise ValueError(
          'task_id={} should be >= 0 and < num_shards={}'.format(
              task_id, num_shards
          )
      )

  regions = ranges.RangeSet.from_contigs(contigs)
  if calling_regions:
    regions = regions.intersection(calling_regions)

  # Depending on candidates parameter we choose the partitioning method.
  if candidates is not None:
    partitioned = list(partition_by_candidates(regions, candidates, 200))
  else:
    # Get number of partitions
    partitioned = list(regions.partition(partition_size, as_struct=True))

  if num_shards:
    if round_robin_sampling:
      return (r for i, r in enumerate(partitioned) if i % num_shards == task_id)
    else:
      regions_per_shard = math.ceil(len(partitioned) / num_shards)
      return partitioned[
          task_id * regions_per_shard : (task_id + 1) * regions_per_shard  # pyrefly: ignore[unsupported-operation]
      ]
  else:
    return partitioned


def fetch_vcf_positions(
    vcf_paths: List[str],
    contigs: Sequence[reference_pb2.ContigInfo],
    calling_regions: Optional[ranges.RangeSet],
) -> List[range_struct.RangeStruct]:
  """Fetches variants present in calling_regions.

  Args:
    vcf_paths: List of paths to VCFs from which to fetch positions.
    contigs: Sequence of ContigInfo protos. Used to determine the initial ranges
      to process (i.e., all bases of these contigs) and the order of returned
      ranges.
    calling_regions: A list of acceptable calling regions.

  Returns:
    Variant positions present in calling_regions.
  """
  # Fetch the set of regions being queried.
  regions = ranges.RangeSet.from_contigs(contigs)
  if calling_regions:
    regions = regions.intersection(calling_regions)

  variant_positions = []
  for vcf_path in vcf_paths:
    with vcf.VcfReader(vcf_path) as vcf_reader:
      for region in regions:
        for variant in vcf_reader.query(region):
          variant_positions.append(
              ranges.range_to_struct(variant_utils.variant_position(variant))
          )

  return variant_positions


def filter_regions_by_vcf(
    regions: List[range_struct.RangeStruct],
    variant_positions: List[range_struct.RangeStruct],
) -> List[range_struct.RangeStruct]:
  """Filter a list of regions to only those that contain variants.

  Args:
    regions: a list of Range objects representing regions to filter on.
    variant_positions: a list of Range objects containing the positions of
      variants.

  Returns:
    filtered_regions: a list of Range objects, each of which appeared in the
        input regions and contains at least one of the input variants.
  """

  def dict_by_chromosome(
      list_of_ranges: List[range_struct.RangeStruct],
  ) -> Dict[str, List[range_struct.RangeStruct]]:
    d = collections.defaultdict(list)
    for r in list_of_ranges:
      d[r.reference_name].append(r)
    for c in d:
      d[c] = sorted(d[c], key=lambda x: (x.start, x.end))
    return d

  region_dict = dict_by_chromosome(regions)
  variant_dict = dict_by_chromosome(variant_positions)
  filtered_regions = []
  for c in region_dict:
    ri = 0
    vi = 0
    if c not in variant_dict:
      # Skip chromosomes with no variants.
      continue
    while ri < len(region_dict[c]) and vi < len(variant_dict[c]):
      region = region_dict[c][ri]
      variant = variant_dict[c][vi]
      if variant.start >= region.start and variant.start < region.end:
        # When the variant falls within the region, then keep the region.
        filtered_regions.append(region)
        # Move both indices because we're already keeping this region, and we
        # don't need to see any more variants inside this same region.
        ri += 1
        vi += 1
      elif region.start < variant.start:
        # Move past this region since the next variant comes later.
        ri += 1
      else:
        # Found another variant in the previous region we already included.
        vi += 1

  return filtered_regions


def filter_regions_by_confident_regions(
    regions: Sequence[range_struct.RangeStruct],
    confident_regions: ranges.CompactRangeSet,
) -> List[range_struct.RangeStruct]:
  """Filters a sequence of regions to only those overlapping confident regions.

  This function filters an input sequence of partition regions (e.g. from
  regions_to_process) so that only partitions overlapping at least one interval
  in confident_regions are preserved. Partitions disjoint from confident_regions
  are omitted, saving compute time and I/O in unconfident areas during training.

  Args:
    regions: Sequence of RangeStruct objects representing candidate partition
      regions to filter.
    confident_regions: A ranges.CompactRangeSet of confident intervals.

  Returns:
    A list of RangeStruct objects from the input regions that have non-zero
    overlap with confident_regions.
  """
  return [
      r
      for r in regions
      if confident_regions.overlaps_range(r.reference_name, r.start, r.end)
  ]


# ---------------------------------------------------------------------------
# Region processor
# ---------------------------------------------------------------------------


def read_confident_regions(
    options: deepvariant_pb2.MakeExamplesOptions,
    calling_regions: Optional[
        Union[ranges.RangeSet, Sequence[range_struct.RangeStruct]]
    ] = None,
) -> Optional[ranges.CompactRangeSet]:
  """Reads in bed file of confident regions.

  Args:
    options: MakeExamplesOptions proto.
    calling_regions: calling regions to intersect with confident regions.

  Returns:
    CompactRangeSet containing confident intervals, or None if option is not
    set. CompactRangeSet keeps memory low for BED files with many intervals.
  """
  if options.confident_regions_filename:
    confident_regions = ranges.CompactRangeSet.from_bed(
        options.confident_regions_filename,
        intersect_ranges=calling_regions,
    )
    return confident_regions
  else:
    return None


def read_denovo_regions(
    denovo_regions_filename: str,
) -> Optional[ranges.RangeSet]:
  """Read the bedfile provided in options and return a rangeset.

  Args:
    denovo_regions_filename: filename to read denovo regions from.

  Returns:
    List of ranges from denovo region option or none if option is not set.
  """
  if denovo_regions_filename:
    return ranges.RangeSet.from_bed(denovo_regions_filename)
  else:
    return None


def filter_candidates(
    candidates: Iterable[deep_variant_call_struct.DeepVariantCallStruct],
    select_variant_types: Sequence[str],
) -> Iterable[deep_variant_call_struct.DeepVariantCallStruct]:
  """Yields the candidate variants whose type is one of select_variant_types.

  This function iterates through candidates and yield each candidate in order
  if it satisfies any of the type constraints implied by select_variant_types.
  For example, if select_variant_types = ['snps'] this function will yield
  candidates that are bi-allelic SNPs only. Multiple select types are treated
  as OR'd together, so ['snps', 'indels'] yields candidates that are bi-allelic
  SNPs or indels.

  Args:
    candidates: Iterable of Variant protos. The candidates we want to select
      from.
    select_variant_types: List of str. The names of the variant type selectors
      we want to use to keep/remove variants. Each string must be part of
      VARIANT_TYPE_SELECTORS or an error will be raised.

  Raises:
    ValueError: if any str in select_variant_types isn't present in
      VARIANT_TYPE_SELECTORS.

  Yields:
    Candidates in order.
  """
  if not all(s in VARIANT_TYPE_SELECTORS for s in select_variant_types):
    raise ValueError('Unexpected select variant type', select_variant_types)

  for candidate in candidates:
    v = candidate.variant
    for select_type in select_variant_types:
      selector = VARIANT_TYPE_SELECTORS[select_type]
      if selector(v):
        yield candidate
        break


def annotate_tandem_duplications(
    candidates: Sequence[deep_variant_call_struct.DeepVariantCallStruct],
    ref_reader,
) -> None:
  """Annotates insertion candidates as tandem or near-tandem duplications.

  For each candidate, checks if any alt allele is an insertion whose inserted
  sequence matches the reference immediately after the insertion point:

  1. **Exact tandem duplication** (IS_TANDEM_DUP): insertion >= 5bp with 100%
     match to adjacent reference.
  2. **Near-tandem duplication** (IS_NEAR_TANDEM_DUP): insertion > 10bp with
     >= 70% base-level match to adjacent reference. Only set if the variant
     does not already qualify as an exact tandem duplication.

  Short insertions (< 5bp for exact, <= 10bp for near) are excluded because
  they are typically homopolymer or short tandem repeat (STR) expansions, not
  the structural tandem duplications where normal short reads fail to
  distinguish the duplicated haplotype from reference.

  These annotations flow through the pipeline (make_examples -> call_variants
  -> postprocess_variants) and are used by the RESCUED filter in
  postprocess_variants to identify somatic tandem duplications.

  Args:
    candidates: Sequence of DeepVariantCall protos to annotate.
    ref_reader: A FastaReader (IndexedFastaReader or InMemoryFastaReader) for
      looking up reference bases.
  """
  for candidate in candidates:
    variant = candidate.variant
    for alt in variant.alternate_bases:
      if len(alt) <= len(variant.reference_bases):
        continue  # Not an insertion.
      inserted_seq = alt[len(variant.reference_bases) :]
      insert_len = len(inserted_seq)
      if insert_len < dv_constants.MIN_TANDEM_DUP_INSERT_LENGTH:
        continue  # Too short for any tandem dup annotation.
      chrom = variant.reference_name
      # Check if inserted sequence matches reference after the variant.
      # TODO: Do we need to consider the reverse?
      #   REF_SEQ_A + INSERTION_SEQ_A vs INSERTION_SEQ_A + REF_SEQ_A
      #   Currently we only check one direction.
      check_start = variant.end
      check_end = check_start + insert_len
      region = ranges.make_range(chrom, check_start, check_end)
      try:
        if not ref_reader.is_valid(region):
          continue
        ref_after = ref_reader.query(region)
        if inserted_seq.upper() == ref_after.upper():
          variant.set_info('IS_TANDEM_DUP', True)
          break  # One matching alt is enough.
        # Check for near-tandem duplication (>10bp, >=70% match).
        if insert_len >= dv_constants.MIN_NEAR_TANDEM_DUP_INSERT_LENGTH:
          matches = sum(
              a == b for a, b in zip(inserted_seq.upper(), ref_after.upper())
          )
          if (
              matches / insert_len
              >= dv_constants.MIN_NEAR_TANDEM_DUP_MATCH_FRACTION
          ):
            variant.set_info('IS_NEAR_TANDEM_DUP', True)
            break
      except (ValueError, KeyError):
        continue


# ---------------------------------------------------------------------------
# A modified version of reservoir_sample for reads.
# ---------------------------------------------------------------------------


def reservoir_sample_reads(
    iterable_of_reads: Iterator[read_struct.ReadStruct],
    k: int,
    region: range_struct.RangeStruct,
    max_bases_to_cover: int,
    random_generator: Optional[np.random.RandomState] = None,
) -> List[read_struct.ReadStruct]:
  """Samples k reads (or cover up to `max_bases_to_cover`) uniformly.

  Only reference bases inside `region` count toward coverage; CigarOpType.SKIP
  (N) introns do not. Reads with no such bases in `region` (e.g. spliced reads
  that cross `region` only through an intron) are skipped.

  Args:
    iterable_of_reads: The iterable to sample from.
    k: The number of elements to sample.
    region: The region we're sampling from. This can be used to determine how
      many bases are covered in the region.
    max_bases_to_cover: If this maximum number of bases is reached, the sampling
      will stop.
    random_generator: A random number generator or None.

  Returns:
    A list containing the sample reads.

  Raises:
    ValueError: If k is negative. Or, if k and max_bases_to_cover are both 0.
  """
  # If `max_bases_to_cover` is not set, use the simpler
  # reservoir_sample implementation.
  if not max_bases_to_cover:
    return utils.reservoir_sample(
        (
            r
            for r in iterable_of_reads
            if make_examples_native_module.read_non_skip_overlap_len(r, region)
            > 0
        ),
        k,
        random_generator,
    )

  if k < 0:
    raise ValueError('k must be nonnegative, but got {}'.format(k))
  elif k == 0:
    # Because this function is now used both for selecting up to `k` or
    # covering `max_bases_to_cover`, if k is 0, we should set it to a large
    # number (meaning not limiting on that).
    k = float('inf')  # pyrefly: ignore[bad-assignment]

  if random_generator is None:
    random_generator = np.random  # pyrefly: ignore[bad-assignment]

  sampled_reads = []
  # Keep a list of the number of bases each `sampled_reads` have in the region.
  sampled_reads_overlap_len = []
  bases_covered = 0
  seen = 0

  for read in iterable_of_reads:
    overlap_len = make_examples_native_module.read_non_skip_overlap_len(
        read, region
    )
    if overlap_len == 0:
      continue
    if len(sampled_reads) < k and bases_covered < max_bases_to_cover:
      sampled_reads.append(read)
      sampled_reads_overlap_len.append(overlap_len)
      bases_covered += overlap_len
    else:
      j = random_generator.randint(0, seen + 1)  # pyrefly: ignore[missing-attribute]
      if j < len(sampled_reads):
        # Because this replaces the read at sampled_reads[j], subtract first.
        bases_covered -= sampled_reads_overlap_len[j]
        sampled_reads[j] = read
        sampled_reads_overlap_len[j] = overlap_len
        bases_covered += overlap_len
    seen += 1

  # At the end, report cases where we covered max_bases_to_cover or more.
  if bases_covered >= max_bases_to_cover:
    # Empirically, bases_covered is likely much more than max_bases_to_cover at
    # this point. Let's do another round of trimming.
    total_bases = 0
    for i, overlap_len in enumerate(sampled_reads_overlap_len):
      total_bases += overlap_len
      if total_bases > max_bases_to_cover:
        sampled_reads = sampled_reads[: i + 1]
        bases_covered = total_bases
        break
    logging.info(
        (
            'In %s:%d-%d: reservoir_sample_reads sampled len(reads)=%s '
            'because bases_covered(%s) > max_bases_to_cover(%s).'
        ),
        region.reference_name,
        region.start,
        region.end,
        len(sampled_reads),
        bases_covered,
        max_bases_to_cover,
    )
  return sampled_reads


class DiagnosticLogger:
  """Writes diagnostic information about the assembler."""

  def __init__(
      self, output_root, normalized_reads_filename='normalized_reads.bam'
  ):
    self.normalized_reads_filename = normalized_reads_filename
    self.output_root = output_root

  def _root_join(self, path, makedirs=True):
    fullpath = os.path.join(self.output_root, path)
    subdir = os.path.dirname(fullpath)
    if makedirs and subdir:
      epath.Path(subdir).mkdir(parents=True, exist_ok=True)
    return fullpath

  def _file_for_region(self, region, basename):
    """Returns the path to a file in a region-specific subdirectory."""
    return self._root_join(os.path.join(ranges.to_literal(region), basename))

  def log_realigned_reads(self, region, reads, shared_header=None):
    """Logs, if enabled, the realigned reads for region."""
    path = self._file_for_region(region, self.normalized_reads_filename)
    logging.warning('writing %d normalized reads to %s', len(reads), path)
    with sam.SamWriter(path, header=shared_header) as writer:
      for read in reads:
        writer.write(read)


# LINT.IfChange(_accumulate_make_examples_stats)
def _accumulate_make_examples_stats(
    target: deepvariant_pb2.MakeExamplesStats,
    source: deepvariant_pb2.MakeExamplesStats,
):
  """Accumulates fields from source MakeExamplesStats into target."""
  target.num_examples += source.num_examples
  target.num_indels += source.num_indels
  target.num_snps += source.num_snps
  target.num_class_0 += source.num_class_0
  target.num_class_1 += source.num_class_1
  target.num_class_2 += source.num_class_2
  target.num_denovo += source.num_denovo
  target.num_nondenovo += source.num_nondenovo
  target.num_small_model_calls += source.num_small_model_calls
  target.num_reads_unphased += source.num_reads_unphased
  target.num_reads_hp1 += source.num_reads_hp1
  target.num_reads_hp2 += source.num_reads_hp2
  target.num_fallback_labeled += source.num_fallback_labeled
# LINT.ThenChange(protos/deepvariant.proto)


class RawFd3Writer:
  """Writes length-prefixed serialized protos directly to file descriptor 3."""

  def __init__(self):
    """Initializes the instance.

    Raises:
      ValueError: If file descriptor 3 is not open or writable.
    """
    self._fd = 3
    try:
      os.fstat(self._fd)
    except OSError as e:
      raise ValueError(f'FD 3 is not open or writable: {e}') from None

  def _write_all(self, data):
    """Ensures that all bytes in `data` are written to the file descriptor."""
    view = memoryview(data)
    while view:
      try:
        n = os.write(self._fd, view)
        view = view[n:]
      except InterruptedError:
        continue

  def write(self, serialized_proto: bytes):
    """Writes a serialized proto to file descriptor 3.

    Args:
      serialized_proto: The serialized proto to write.
    """
    length = len(serialized_proto)
    self._write_all(struct.pack('<I', length))
    self._write_all(serialized_proto)

  @classmethod
  def close(cls):
    pass

  @classmethod
  def stream_metadata(cls, features_dict: dict[str, bytes]):
    """Wraps binary metadata into a tf.Example and writes it to fd3.

    This is used when make_examples is run as a subprocess of a pipeline
    pipeline.
    Metadata (e.g. RunInfo protos, example_info JSON) is wrapped in a
    tf.Example so it can be routed through the same fd3 pipe as variant
    examples.

    Args:
      features_dict: A mapping of feature key to raw bytes value. Each entry
        becomes a bytes_list feature in the tf.Example.
    """
    feature_map = {}
    for key, value in features_dict.items():
      feature_map[key] = feature_pb2.Feature(
          bytes_list=feature_pb2.BytesList(value=[value])
      )
    tf_example = example_pb2.Example(
        features=feature_pb2.Features(feature=feature_map)
    )
    fd3_writer = cls()
    fd3_writer.write(tf_example.SerializeToString())
    fd3_writer.close()


class OutputsWriter:
  """Manages all of the outputs of make_examples in a single place."""

  def __init__(self, options, suffix=None):
    outputs = [
        'candidates',
        'candidates_tsv',
        'examples',
        'gvcfs',
        'runtime',
        'read_phases',
        'small_model_examples',
        'call_variant_outputs',
        'phasing_error_stats',
    ]
    self._writers = {k: None for k in outputs}
    self.examples_filename = None
    self.small_model_examples_filename = None
    self._has_normal = any(s.role == 'normal' for s in options.sample_options)

    if options.candidates_filename:
      self._add_writer(
          'candidates',
          dv_utils.get_tf_record_writer(
              self._add_suffix(options.candidates_filename, suffix)
          ),
      )

    if options.examples_filename:
      clean_basename = re.sub(
          r'(\@[0-9]+|-\*?\d*-of-\*?\d*|\.gz)',
          '',
          os.path.basename(options.examples_filename.lower()),
      )
      if not clean_basename.endswith(('tfrecord', 'tfrecords', 'fd3')):
        raise ValueError(
            'Unsupported file extension: %s.\n'
            % os.path.basename(options.examples_filename)
        )
      self.examples_filename = self._add_suffix(
          options.examples_filename, suffix
      )

    if options.gvcf_filename:
      self._add_writer(
          'gvcfs',
          dv_utils.get_tf_record_writer(
              self._add_suffix(options.gvcf_filename, suffix)
          ),
      )

    if options.runtime_by_region:
      self._add_writer(
          'runtime', epath.Path(options.runtime_by_region).open('w')
      )
      writer = self._writers['runtime']
      if writer is not None:
        writer.__enter__()
        writer.write('\t'.join(RUNTIME_BY_REGION_COLUMNS) + '\n')

    if options.call_small_model_examples:
      self._add_writer(
          'call_variant_outputs',
          dv_utils.get_tf_record_writer(
              self._add_suffix(self.examples_filename, 'call_variant_outputs')
          ),
      )

    if options.phasing_error_stats_output:
      self._add_writer(
          'phasing_error_stats',
          epath.Path(options.phasing_error_stats_output).open('w'),
      )
      writer = self._writers['phasing_error_stats']
      if writer is not None:
        writer.__enter__()
        writer.write('\t'.join(PHASING_ERROR_STATS_OUTPUT_COLUMNS) + '\n')

    if options.read_phases_output:
      if options.read_phases_output.endswith('.tsv'):
        self._add_writer(
            'read_phases', epath.Path(options.read_phases_output).open('w')
        )
        writer = self._writers['read_phases']
        if writer is not None:
          writer.__enter__()
          writer.write('\t'.join(READ_PHASES_OUTPUT_COLUMNS) + '\n')
      elif options.read_phases_output.endswith('.bam'):
        input_bam_header = sam.parse_sam_header(
            options.sample_options[0].reads_filenames[0]
        )
        self._add_writer(
            'read_phases',
            sam.SamWriter(options.read_phases_output, header=input_bam_header),
        )
        writer = self._writers['read_phases']
        if writer is not None:
          writer.__enter__()
      else:
        raise ValueError(
            'Unsupported file extension: %s. Must be either .tsv or .bam.\n'
            % options.read_phases_output
        )

    if options.candidates_tsv:
      candidates_tsv_fname = self._add_suffix(options.candidates_tsv, suffix)
      if candidates_tsv_fname.endswith('.gz'):
        self._add_writer(
            'candidates_tsv',
            gzip.open(epath.Path(candidates_tsv_fname).open('wb'), mode='wt'),
        )
      else:
        self._add_writer(
            'candidates_tsv', epath.Path(candidates_tsv_fname).open('w')
        )
      writer = self._writers['candidates_tsv']
      if writer is not None:
        header_cols = (
            CANDIDATES_TSV_COLUMNS
            if self._has_normal
            else CANDIDATES_TSV_COLUMNS_SINGLE_SAMPLE
        )
        writer.write('\t'.join(header_cols) + '\n')

    if options.write_small_model_examples:
      self.small_model_examples_filename = self._add_suffix(
          self.examples_filename, 'small_model'
      )
      if self.examples_filename and self.examples_filename.endswith('.fd3'):
        self._add_writer('small_model_examples', RawFd3Writer())
      else:
        self._add_writer(
            'small_model_examples',
            dv_utils.get_tf_record_writer(self.small_model_examples_filename),
        )

    self._deterministic_serialization = options.deterministic_serialization

  def _add_suffix(self, file_path, suffix):
    """Adds suffix to file name if a suffix is given."""
    if not suffix:
      return file_path

    file_dir, file_base = os.path.split(file_path)

    file_split = file_base.split('.')
    file_split[0] = f'{file_split[0]}_{suffix}'
    new_file_base = ('.').join(file_split)

    new_file = os.path.join(file_dir, new_file_base)
    return new_file

  def write_examples(self, *examples):
    self._write('examples', *examples)

  def write_gvcfs(self, *gvcfs):
    self._write('gvcfs', *gvcfs)

  def write_candidates(self, *candidates):
    if self._writers['candidates'] is None:
      return
    self._write('candidates', *(c.to_proto() for c in candidates))

  def write_call_variant_outputs(self, *call_variant_outputs):
    self._write('call_variant_outputs', *call_variant_outputs)

  def write_small_model_examples(self, *examples):
    self._write('small_model_examples', *examples)

  def write_candidate_tsv(
      self,
      candidate: deep_variant_call_struct.DeepVariantCallStruct,
      label: Optional[variant_labeler.VariantLabel] = None,
  ):
    """Writes a candidate variant row to the candidates_tsv output."""
    writer = self._writers['candidates_tsv']
    if writer is None:
      return
    variant = candidate.variant
    chrom = variant.reference_name
    start = variant.start
    end = variant.end
    ref = variant.reference_bases
    for alt_idx, alt in enumerate(variant.alternate_bases):
      # Determine variant type (SNP, INDEL, etc.)
      is_snp = len(ref) == 1 and len(alt) == 1
      var_type = 'SNP' if is_snp else 'INDEL'

      # Determine label and confidence
      label_val = -1
      is_confident = 0
      if label is not None:
        is_confident = 1 if label.is_confident else 0
        if hasattr(label, 'label_for_alt_alleles'):
          label_val = label.label_for_alt_alleles([alt_idx])
        elif hasattr(label, 'get_class'):
          label_val = label.get_class()
      # Extract candidate depths and allele frequencies
      dp_val = 'NA'
      ad_val = 'NA'
      vaf_val = 'NA'
      ndp_val = 'NA'
      nad_val = 'NA'
      naf_val = 'NA'
      if variant.calls:
        first_call = variant.calls[0]
        # DP
        dp = variantcall_utils.get_format(first_call, 'DP')
        if dp is not None:
          dp_val = str(dp)
        # AD (ref count at index 0, alt count at index 1 + alt_idx)
        ad_list = variantcall_utils.get_ad(first_call)
        if ad_list is not None and len(ad_list) > alt_idx + 1:
          ad_val = str(ad_list[alt_idx + 1])
        # VAF
        vaf_list = variantcall_utils.get_format(first_call, 'VAF')
        if vaf_list is not None and len(vaf_list) > alt_idx:
          vaf_val = f'{vaf_list[alt_idx]:.4f}'
        if self._has_normal:
          # NDP
          ndp = variantcall_utils.get_ndp(first_call)
          if isinstance(ndp, int):
            ndp_val = str(ndp)
          # NAD
          nad_list = variantcall_utils.get_nad(first_call)
          if nad_list is not None and len(nad_list) > alt_idx + 1:
            nad_val = str(nad_list[alt_idx + 1])
          # NAF
          naf_list = [float(x) for x in first_call.info.get('NAF', [])]
          if naf_list:
            if len(naf_list) > alt_idx:
              naf_val = f'{naf_list[alt_idx]:.4f}'
            else:
              naf_val = f'{naf_list[0]:.4f}'

      row = [
          chrom,
          str(start),
          str(end),
          ref,
          alt,
          var_type,
          str(label_val),
          str(is_confident),
          dp_val,
          ad_val,
          vaf_val,
      ]
      if self._has_normal:
        row.extend([ndp_val, nad_val, naf_val])
      writer.write('\t'.join(row) + '\n')

  def write_runtime(self, stats_dict: Dict[str, Any]):
    columns = [str(stats_dict.get(k, 'NA')) for k in RUNTIME_BY_REGION_COLUMNS]
    writer = self._writers['runtime']
    if writer is None:
      raise ValueError('Runtime writer unexpectedly found to be None.')
    writer.write('\t'.join(columns) + '\n')

  def write_read_phase(self, read, phase, region_n):
    """Writes a read phase to a TSV or BAM file."""
    writer = self._writers['read_phases']
    if writer is not None:
      if isinstance(writer, io.TextIOWrapper):
        read_key = read.fragment_name
        writer.write('\t'.join([read_key, str(phase), str(region_n)]) + '\n')
      else:
        writer.write(read)

  def write_phasing_error_stats(self, stats_dict: Dict[str, Any]):
    columns = [
        str(stats_dict.get(k, 'NA')) for k in PHASING_ERROR_STATS_OUTPUT_COLUMNS
    ]
    writer = self._writers['phasing_error_stats']
    if writer is not None:
      writer.write('\t'.join(columns) + '\n')

  def _add_writer(self, name: str, writer: tf_record.TFRecordWriter):
    """Adds a writer to the writers dict.

    Args:
      name: The name of the writer to add.
      writer: The writer to add.
    """
    if name not in self._writers:
      raise ValueError(
          'Expected writer {} to have a None binding in writers.'.format(name)
      )
    if self._writers[name] is not None:
      raise ValueError(
          'Expected writer {} to be bound to None in writers but '
          'saw {} instead'.format(name, self._writers[name])
      )
    if hasattr(writer, '__enter__'):
      self._writers[name] = writer.__enter__()
    else:
      self._writers[name] = writer

  def __enter__(self):
    """API function to support with syntax."""
    for writer in self._writers.values():
      if writer is not None:
        writer.__enter__()
    return self

  def __exit__(self, exception_type, exception_value, traceback):
    for writer in self._writers.values():
      if writer is not None:
        writer.__exit__(exception_type, exception_value, traceback)

  def _write(self, writer_name: str, *protos):
    writer = self._writers[writer_name]
    if writer:
      for proto in protos:
        writer.write(
            proto.SerializeToString(
                deterministic=self._deterministic_serialization
            )
        )

  def _write_text(self, writer_name: str, line: str):
    writer = self._writers[writer_name]
    if writer:
      writer.write(line)

  def close_all(self):
    for writer in self._writers.values():
      if writer is not None:
        writer.close()


class RegionProcessor:
  """Creates DeepVariant example protos for a single region on the genome.

  This class helps us to run the very sensitive caller, pileup image creator,
  and variant labeler operations on a single region in parallel across many
  regions using the PoolExecutor API. In order to do this we need three
  separate
  key operations:

  (1) Collect all of the info needed to create our resources (e.g., ref
  reader)
      at construction. We cannot actually initialize those resources in the
      constructor, though, since we actually want different resources in each
      worker process/thread. I.e., we need lazy resource initialization.

  (2) Actually initialize these resources *after* the worker has been forked
      in our process pool. This gives us a fresh resource to use in each
      separate process.

  (3) Process the region to find candidate variants and process those into our
      tf.Example protos.
  """

  def __init__(
      self,
      options: deepvariant_pb2.MakeExamplesOptions,
      calling_regions: Optional[Sequence[range_struct.RangeStruct]] = None,
  ):
    """Creates a new RegionProcess.

    Args:
      options: deepvariant.MakeExamplesOptions proto used to specify our
        resources for calling (e.g., reference_filename).
      calling_regions: A list of ranges to call variants in.
    """
    self.options = options
    self.calling_regions = calling_regions
    self.samples = [
        sample_lib.Sample(options=x) for x in self.options.sample_options
    ]
    self.mean_coverage_per_sample = None
    self.initialized = False
    self._realigner = None
    self._labeler = None
    self._population_vcf_readers = None
    self._ref_reader = None
    self._make_examples_native = None
    self.region_number = 0
    if self.options.phase_reads:
      # One instance of DirectPhasing per lifetime of make_examples.
      self.direct_phasing_cpp = self._make_direct_phasing_obj()
    self.writers_dict = {}
    self.contig_dict = ranges.contigs_dict(
        fasta.IndexedFastaReader(self.options.reference_filename).header.contigs
    )

  @property
  def realigner(self) -> realigner_module.Realigner:
    if self._realigner is None:
      raise ValueError('realigner is not initialized.')
    return self._realigner

  @realigner.setter
  def realigner(self, realigner: realigner_module.Realigner):
    self._realigner = realigner

  @property
  def labeler(
      self,
  ) -> (
      positional_labeler.PositionalVariantLabeler
      | haplotype_labeler.HaplotypeLabeler
      | haplotype_labeler_v2.HaplotypeLabeler
  ):
    if self._labeler is None:
      raise ValueError('labeler is not initialized.')
    return self._labeler

  @labeler.setter
  def labeler(
      self,
      labeler: (
          positional_labeler.PositionalVariantLabeler
          | haplotype_labeler.HaplotypeLabeler
          | haplotype_labeler_v2.HaplotypeLabeler
      ),
  ):
    self._labeler = labeler

  @property
  def population_vcf_readers(self) -> DefaultDict[str, Optional[vcf.VcfReader]]:
    if self._population_vcf_readers is None:
      raise ValueError('population_vcf_readers is not initialized.')
    return self._population_vcf_readers

  @population_vcf_readers.setter
  def population_vcf_readers(
      self, population_vcf_readers: DefaultDict[str, Optional[vcf.VcfReader]]
  ):
    self._population_vcf_readers = population_vcf_readers

  @property
  def ref_reader(self) -> fasta.IndexedFastaReader:
    if self._ref_reader is None:
      raise ValueError('ref_reader is not initialized.')
    return self._ref_reader

  @ref_reader.setter
  def ref_reader(self, ref_reader: fasta.IndexedFastaReader):
    self._ref_reader = ref_reader

  @property
  def make_examples_native(
      self,
  ) -> make_examples_native_module.ExamplesGenerator:
    if self._make_examples_native is None:
      raise ValueError('make_examples_native is not initialized.')
    return self._make_examples_native

  @make_examples_native.setter
  def make_examples_native(
      self,
      make_examples_native: make_examples_native_module.ExamplesGenerator,
  ):
    self._make_examples_native = make_examples_native

  def _make_direct_phasing_obj(self) -> direct_phasing.DirectPhasing:
    return direct_phasing.DirectPhasing(self.options.direct_phasing_options)

  def _make_allele_counter_for_region(
      self, region: range_struct.RangeStruct, candidate_positions: Iterable[int]
  ) -> allelecounter.AlleleCounter:
    return allelecounter.AlleleCounter(
        self.ref_reader.c_reader,
        region,
        candidate_positions,
        self.options.allele_counter_options,
    )

  def _make_allele_counter_for_read_overlap_region(
      self,
      region: range_struct.RangeStruct,
      full_region: range_struct.RangeStruct,
      candidate_positions: Iterable[int],
  ) -> allelecounter.AlleleCounter:
    return allelecounter.AlleleCounter.Default(
        self.ref_reader.c_reader,
        region,
        full_region,
        candidate_positions,
        self.options.allele_counter_options,
    )

  def _encode_tensor(
      self, image_tensor: np.ndarray
  ) -> Tuple[str, Tuple[int, int, int]]:
    return image_tensor.tostring(), image_tensor.shape  # pyrefly: ignore[missing-attribute]

  def _make_sam_readers(
      self,
      reads_filenames: Sequence[str],
      downsample_fraction: float,
  ) -> Optional[List[sam.SamReader]]:
    """Creates a list of SamReaders, one from each filename.

    Args:
      reads_filenames: A list of string read filenames (e.g. for BAM/CRAM
        files). The list may contain empty strings or None, which will be
        skipped.
      downsample_fraction: Fraction by which to downsample. This applies to each
        file in reads_filenames separately.

    Returns:
      A list of sam readers with handles to the files. This may be shorter than
      the input reads_filenames if any of the filenames were empty.
    """
    logging_with_options(
        self.options,
        (
            'Starting from v0.9.0, --use_ref_for_cram is default to true. '
            'If you are using CRAM input, note that we will decode CRAM '
            'using the reference you passed in with --ref'
        ),
    )
    readers = []
    for reads_filename in reads_filenames:
      if reads_filename:
        if reads_filename.endswith(('.db', '.gbz')):
          db_path = self.options.gbz_base_db or reads_filename
          if not db_path.endswith('.db'):
            db_path = f'{db_path}.db'
          if not epath.Path(db_path).exists() and reads_filename.endswith(
              '.gbz'
          ):
            db_dir = os.path.dirname(os.path.abspath(db_path)) or '.'
            if not os.access(db_dir, os.W_OK):
              db_path = os.path.join(
                  tempfile.gettempdir(), os.path.basename(db_path)
              )
            with open(f'{db_path}.lock', 'w') as lock_file:
              fcntl.flock(lock_file, fcntl.LOCK_EX)
              if not epath.Path(db_path).exists():
                logging.info(
                    'GBZ-base database %s not found; constructing from %s...',
                    db_path,
                    reads_filename,
                )
                tmp_db_path = f'{db_path}.tmp.{os.getpid()}'
                gbz_base_reader.construct_db(reads_filename, tmp_db_path)
                os.replace(tmp_db_path, db_path)
          gbz_reader = gbz_base_reader.GbzBaseReader(
              db_path=db_path,
              sample_name=self.options.ref_name_pangenome,
              context=self.options.allele_counter_options.partition_size,
              chrom_prefix=self.options.ref_chrom_prefix,
          )
          # TODO: Replace with a subsample logic.
          if self.options.max_pangenome_haplotypes > 0:
            num_haplotypes = gbz_reader.num_haplotypes()
            if num_haplotypes > self.options.max_pangenome_haplotypes:
              gbz_reader.close()
              raise ValueError(
                  f'Pangenome database {db_path!r} contains {num_haplotypes}'
                  ' non-reference haplotypes, which exceeds'
                  ' --max_pangenome_haplotypes='
                  f'{self.options.max_pangenome_haplotypes}.'
                  ' Use a subsampled graph, or pass'
                  ' --max_pangenome_haplotypes=0 (with'
                  ' run_pangenome_aware_deepvariant:'
                  ' --make_examples_extra_args="max_pangenome_haplotypes=0")'
                  ' to disable.'
              )
          readers.append(gbz_reader)
        else:
          readers.append(
              sam.SamReader(
                  reads_filename,
                  ref_path=self.options.reference_filename
                  if self.options.use_ref_for_cram
                  else None,
                  read_requirements=self.options.read_requirements,
                  parse_aux_fields=self.options.parse_sam_aux_fields,
                  aux_fields_to_keep=self.options.aux_fields_to_keep,
                  hts_block_size=self.options.hts_block_size,
                  downsample_fraction=downsample_fraction,
                  random_seed=self.options.random_seed,
                  use_original_base_quality_scores=self.options.use_original_quality_scores,
                  strip_base_quality_scores=self.options.strip_base_quality_scores,
              )
          )
    return readers

  def _is_methylated_reference_site(
      self, candidate: deep_variant_call_struct.DeepVariantCallStruct
  ) -> bool:
    """Checks if the candidate is a methylated reference site.

    Any reference site that were included as candidate has been checked for
    methylation, hence it's sufficient to only check that it is a reference
    site.

    Args:
      candidate: A DeepVariantCall proto.

    Returns:
      True if the candidate is a methylated reference site.
    """
    return (
        len(candidate.variant.alternate_bases) == 1
        and candidate.variant.alternate_bases[0] == '.'
    )

  def _should_filter_low_vaf(
      self,
      candidate: deep_variant_call_struct.DeepVariantCallStruct,
      target_sample_name: str,
  ) -> bool:
    """Returns True if the candidate should be filtered based on low VAF criteria."""
    if not self.options.filter_low_vaf_candidates:
      return False

    target_ref_reads = [
        r
        for r in candidate.ref_support_ext
        if r.sample_name == target_sample_name
    ]

    # Loop through all alt alleles and check if any of them are valid based on
    # VAF, quality, and strand support.
    allele_support_ext = candidate.allele_support_ext
    for alt_allele in candidate.variant.alternate_bases:
      alt_ext = allele_support_ext.get(alt_allele)
      if not alt_ext:
        continue

      # Get all reads for the alt allele that are from the target sample.
      target_alt_reads = [
          r for r in alt_ext if r.sample_name == target_sample_name
      ]

      if not target_alt_reads:
        continue

      # TODO: Evaluate filtering AD=1 SNP candidates in pangenome
      # mode and guard behind an explicit flag or platform check.

      dp = len(target_alt_reads) + len(target_ref_reads)
      if dp == 0:
        continue

      vaf = len(target_alt_reads) / dp
      if vaf > self.options.low_vaf_threshold:
        return False

      # If VAF is low, check quality and strand support.
      avg_bq = sum(r.average_base_quality for r in target_alt_reads) / len(
          target_alt_reads
      )
      avg_mapq = sum(r.mapping_quality for r in target_alt_reads) / len(
          target_alt_reads
      )

      if (
          avg_bq >= self.options.low_vaf_max_base_quality
          and avg_mapq >= self.options.low_vaf_max_mapping_quality
      ):
        return False

    # If we are here, no allele was found to be valid.
    return True

  def _initialize(self):
    """Initialize the resources needed for this work in the current env."""
    if self.initialized:
      raise ValueError('Cannot initialize this object twice')

    if self.options.filter_low_vaf_candidates:
      logging_with_options(
          self.options, 'Low VAF candidate filtering is enabled.'
      )

    self.ref_reader = fasta.IndexedFastaReader(self.options.reference_filename)

    for sample in self.samples:
      sample.sam_readers = self._make_sam_readers(
          reads_filenames=sample.options.reads_filenames,
          downsample_fraction=sample.options.downsample_fraction,
      )
      sample.in_memory_sam_reader = sam.InMemorySamReader([])
      sample.variant_caller = self._make_variant_caller_from_options(
          sample.options.variant_caller_options,
          sample.options.proposed_variants_filename,
      )
      if (
          self.options.call_small_model_examples
          or self.options.write_small_model_examples
      ):
        model_features = (
            small_model_json.maybe_get_model_features_from_model_config(
                sample.options.small_model_path
            )
        )
        sample_names = [s.options.name for s in self.samples]
        # Training uses numeric sample names ("0", "1", ...) but
        # inference uses actual sample names. Translate the feature
        # names from the model config to match.
        if model_features:
          model_features = small_model_json.translate_numeric_sample_prefixes(
              model_features, sample_names
          )
        sample.small_model_example_factory = make_small_model_examples.SmallModelExampleFactory(
            self.options.small_model_vaf_context_window_size,
            sample_names=sample_names,
            accept_snps=self.options.small_model_snp_gq_threshold > -1,
            accept_indels=self.options.small_model_indel_gq_threshold > -1,
            accept_multiallelics=self.options.small_model_call_multiallelics,
            expand_by_haplotype=self.options.phase_reads,
            model_features=model_features,
            ref_reader=self.ref_reader,
        )
      if (
          self.options.call_small_model_examples
          and sample.options.small_model_path
      ):
        sample.small_model_variant_caller = small_model_inference.SmallModelVariantCaller.from_model_path(
            model_path=sample.options.small_model_path,
            snp_gq_threshold=self.options.small_model_snp_gq_threshold,
            indel_gq_threshold=self.options.small_model_indel_gq_threshold,
            batch_size=self.options.small_model_inference_batch_size,
            emit_all_candidates=self.options.small_model_emit_all_candidates,
        )

    if 'allele_frequency' in self.options.pic_options.channels:
      population_vcf_readers = allele_frequency.make_population_vcf_readers(
          self.options.population_vcf_filenames
      )
      self.population_vcf_readers = population_vcf_readers

    if self.options.exclude_variants_vcf_filename:
      self.exclude_variants_vcf_reader = vcf.VcfReader(
          self.options.exclude_variants_vcf_filename
      )
    initialize_dbg_realigner = (
        self.options.realigner_enabled
        or self.options.pic_options.alt_aligned_pileup != 'none'
        or self.options.allele_counter_options.track_ref_reads
    )

    if initialize_dbg_realigner:
      main_sample = self.samples[self.options.main_sample_index]
      input_bam_header = sam.parse_sam_header(
          main_sample.options.reads_filenames[0]
      )
      self.realigner = realigner_module.Realigner(
          self.options.realigner_options,
          self.ref_reader,
          shared_header=input_bam_header,
      )

    self.options.allele_counter_options.enable_methylation_calling = (
        self.options.enable_methylation_calling
    )
    self.options.allele_counter_options.methylation_calling_threshold = (
        self.options.methylation_calling_threshold
    )
    self.options.allele_counter_options.enable_methylation_aware_phasing = (
        self.options.enable_methylation_aware_phasing
    )

    self._channels_enum = pileup_image_native.PileupImageEncoderNative(
        self.options.pic_options
    ).all_channels_enum(self.options.pic_options.alt_aligned_pileup)

    if in_training_mode(self.options):
      self.labeler = self._make_labeler_from_options()

    self.initialized = True

  def initialize(self):
    if not self.initialized:
      self._initialize()

  def _make_labeler_from_options(self):
    """Creates the labeler from options."""
    truth_vcf_reader = vcf.VcfReader(
        self.options.truth_variants_filename,
        excluded_format_fields=['GL', 'GQ', 'PL'],
    )
    confident_regions = read_confident_regions(
        self.options, self.calling_regions
    )

    if (
        self.options.variant_caller
        == deepvariant_pb2.MakeExamplesOptions.VCF_CANDIDATE_IMPORTER
    ):
      logging.info(
          'For --variant_caller=vcf_candidate_importer, we '
          'default the labeler_algorithm to positional_labeler.'
      )
      return positional_labeler.PositionalVariantLabeler(
          truth_vcf_reader=truth_vcf_reader, confident_regions=confident_regions
      )

    if (
        self.options.labeler_algorithm
        == deepvariant_pb2.MakeExamplesOptions.POSITIONAL_LABELER
    ):
      return positional_labeler.PositionalVariantLabeler(
          truth_vcf_reader=truth_vcf_reader, confident_regions=confident_regions
      )
    elif (
        self.options.labeler_algorithm
        == deepvariant_pb2.MakeExamplesOptions.HAPLOTYPE_LABELER
    ):
      return haplotype_labeler.HaplotypeLabeler(
          truth_vcf_reader=truth_vcf_reader,
          ref_reader=self.ref_reader,
          confident_regions=confident_regions,
          use_phasing=self.options.haplotype_labeler_use_phasing,
      )
    elif (
        self.options.labeler_algorithm
        == deepvariant_pb2.MakeExamplesOptions.HAPLOTYPE_LABELER_V2
    ):
      return haplotype_labeler_v2.HaplotypeLabeler(
          truth_vcf_reader=truth_vcf_reader,
          ref_reader=self.ref_reader,
          confident_regions=confident_regions,
      )
    elif (
        self.options.labeler_algorithm
        == deepvariant_pb2.MakeExamplesOptions.COMBINED_LABELER
    ):
      return combined_labeler.CombinedLabeler(
          truth_vcf_reader=truth_vcf_reader,
          ref_reader=self.ref_reader,
          confident_regions=confident_regions,
      )
    elif (
        self.options.labeler_algorithm
        == deepvariant_pb2.MakeExamplesOptions.CUSTOMIZED_CLASSES_LABELER
    ):
      if (
          not self.options.customized_classes_labeler_classes_list
          or not self.options.customized_classes_labeler_info_field_name
      ):
        raise ValueError(
            'For -labeler_algorithm=customized_classes_labeler, '
            'you need to set '
            '-customized_classes_labeler_classes_list and '
            '-customized_classes_labeler_info_field_name.'
        )
      return customized_classes_labeler.CustomizedClassesVariantLabeler(
          truth_vcf_reader=truth_vcf_reader,
          confident_regions=confident_regions,
          classes_list=self.options.customized_classes_labeler_classes_list,
          info_field_name=self.options.customized_classes_labeler_info_field_name,
          max_insertion_size=(
              self.options.customized_classes_labeler_max_insertion_size
              if self.options.customized_classes_labeler_max_insertion_size > 0
              else None
          ),
          max_deletion_size=(
              self.options.customized_classes_labeler_max_deletion_size
              if self.options.customized_classes_labeler_max_deletion_size > 0
              else None
          ),
          filter_unmatched_indels_only=(
              self.options.customized_classes_labeler_filter_unmatched_indels_only
          ),
      )
    else:
      raise ValueError(
          'Unexpected labeler_algorithm', self.options.labeler_algorithm
      )

  def _make_variant_caller_from_options(
      self,
      variant_caller_options: deepvariant_pb2.VariantCallerOptions,
      proposed_variants_filename: str,
  ) -> vc_base.VariantCaller:
    """Creates the variant_caller from options."""
    if (
        self.options.variant_caller
        == deepvariant_pb2.MakeExamplesOptions.VCF_CANDIDATE_IMPORTER
    ):
      if in_training_mode(self.options):
        candidates_vcf = self.options.truth_variants_filename
      else:
        candidates_vcf = proposed_variants_filename
      return vcf_candidate_importer.VcfCandidateImporter(
          variant_caller_options, candidates_vcf
      )
    elif (
        self.options.variant_caller
        == deepvariant_pb2.MakeExamplesOptions.VERY_SENSITIVE_CALLER
    ):
      return very_sensitive_caller.VerySensitiveCaller(variant_caller_options)
    else:
      raise ValueError('Unexpected variant_caller', self.options.variant_caller)

  def writes_examples_in_region(
      self,
      candidates: Sequence[deep_variant_call_struct.DeepVariantCallStruct],
      sample_order: List[int],
      n_stats: deepvariant_pb2.MakeExamplesStats,
      runtimes: Dict[str, float],
      role: str,
      labeled_candidates: Sequence[
          tuple[
              deep_variant_call_struct.DeepVariantCallStruct,
              variant_labeler.VariantLabel,
          ]
      ],
  ) -> Optional[List[int]]:
    """Generates and writes out the examples in a region.

    Note: This Python method is named writes_examples_in_region (with an 's'),
    whereas the underlying C++ native method on make_examples_native is
    write_examples_in_region.

    Args:
      candidates: List of candidates to be processed into examples.
      sample_order: Order of the samples to use when generating examples.
      n_stats: A MakeExamplesStats proto that accumulates counts for reporting.
      runtimes: A dictionary that recorded runtime information for reporting.
      role: The role that we make examples for.
      labeled_candidates: List of candidates and their labels to be processed.

    Returns:
      example_shape: a list of 3 integers, representing the example shape in the
        region. If the region contains no examples, return None.
    """
    before_make_pileup_images = time.time()
    example_shape = None
    # Create A tf.Example proto, which includes the candidate variant, the
    # pileup image, and, if in training mode, the truth variants and labels
    # needed for training.
    if in_training_mode(self.options):
      if len(labeled_candidates) == 0:
        return None
      # Initialize labels and types to be updated in the for loop below.
      reads_per_sample = []
      pileup_height = 0
      for sample in self.samples:
        if self.options.skip_image_data_for_oracle_analysis:
          # Skip reading BAM data — images will be skipped by the C++
          # fast path, so reads are not needed.
          reads_per_sample.append([])
        else:
          reads_per_sample.append(sample.in_memory_sam_reader.iterate())  # pyrefly: ignore[missing-attribute]
        pileup_height += sample.options.pileup_height
      # Unzip list of tuples.
      candidates_list = []
      for candidate, label in labeled_candidates:
        candidates_list.append(candidate)
        # pylint: disable=unidiomatic-typecheck
        if type(label) is variant_labeler.VariantLabel:
          self.make_examples_native.append_label(
              make_examples_native_module.VariantLabel(
                  label.is_confident,
                  label.variant,
                  label.genotype,
                  label.is_denovo,
              )
          )
        elif (
            # pylint: disable=unidiomatic-typecheck
            type(label)
            is customized_classes_labeler.CustomizedClassesVariantLabel
        ):
          self.make_examples_native.append_label(
              make_examples_native_module.CustomizedClassesLabel(
                  label.is_confident,
                  label.variant,
                  label.truth_variants,
                  label.classes_dict,
                  label.info_field_name,
              )
          )
        else:
          raise ValueError('Unknown VariantLabel type: %s' % (type(label),))

      n_stats_one_region, example_shape_one = (
          self.make_examples_native.write_examples_in_region(
              candidates_list,
              reads_per_sample,
              sample_order,
              role,
              [0.0] * len(self.samples),
          )
      )

      _accumulate_make_examples_stats(n_stats, n_stats_one_region)
      if n_stats_one_region.num_examples > 0:
        if 'num examples' not in runtimes:
          runtimes['num examples'] = 0
        runtimes['num examples'] += n_stats_one_region.num_examples

      if example_shape is None and example_shape_one[0] > 0:
        example_shape = example_shape_one

    else:
      if len(candidates) == 0:
        return None
      reads_per_sample = []
      pileup_height = 0
      for sample in self.samples:
        if self.options.skip_image_data_for_oracle_analysis:
          # Skip reading BAM data — images will be skipped by the C++
          # fast path, so reads are not needed.
          reads_per_sample.append([])
        else:
          reads_per_sample.append(sample.in_memory_sam_reader.iterate())  # pyrefly: ignore[missing-attribute]
        pileup_height += sample.options.pileup_height

      n_stats_one_region, example_shape_one = (
          self.make_examples_native.write_examples_in_region(
              candidates,
              reads_per_sample,
              sample_order,
              role,
              [0.0] * len(self.samples),
          )
      )

      _accumulate_make_examples_stats(n_stats, n_stats_one_region)
      if n_stats_one_region.num_examples > 0:
        if 'num examples' not in runtimes:
          runtimes['num examples'] = 0
        runtimes['num examples'] += n_stats_one_region.num_examples

      if example_shape is None and example_shape_one[0] > 0:
        example_shape = example_shape_one

    runtimes['make pileup images'] = trim_runtime(
        time.time() - before_make_pileup_images
    )
    return example_shape

  def write_small_model_examples_in_region(
      self,
      labeled_candidates: Sequence[
          tuple[
              deep_variant_call_struct.DeepVariantCallStruct,
              variant_labeler.VariantLabel,
          ]
      ],
      read_phases: Dict[str, int],
      sample: sample_lib.Sample,
      writer: OutputsWriter,
      n_stats: deepvariant_pb2.MakeExamplesStats,
      runtimes: Dict[str, float],
  ) -> None:
    """Writes out the small model training examples in a region.

    Args:
      labeled_candidates: List of candidates and their labels to be processed.
      read_phases: A dictionary of read names to haplotype phases.
      sample: The sample for which to generate small model examples.
      writer: A OutputsWriter used to write out examples.
      n_stats: A MakeExamplesStats proto used to accumulate counts.
      runtimes: A dictionary that recorded runtime information for reporting.
    """
    before_make_summaries = time.time()
    if not in_training_mode(self.options):
      raise ValueError(
          'Writing small model examples is only supported in training mode.'
      )
    assert sample.small_model_example_factory is not None
    training_examples, n_stats_one_region = (
        sample.small_model_example_factory.encode_training_examples(
            labeled_candidates,
            read_phases,
            sample.options.order,
        )
    )
    writer.write_small_model_examples(*training_examples)
    runtimes['make small_model_examples'] = trim_runtime(
        time.time() - before_make_summaries
    )
    _accumulate_make_examples_stats(n_stats, n_stats_one_region)

  def call_small_model_examples_in_region(
      self,
      candidates: Sequence[deep_variant_call_struct.DeepVariantCallStruct],
      read_phases: Dict[str, int],
      sample: sample_lib.Sample,
      writer: OutputsWriter,
      n_stats: deepvariant_pb2.MakeExamplesStats,
      runtimes: Dict[str, float],
  ) -> Tuple[Sequence[deep_variant_call_struct.DeepVariantCallStruct], int]:
    """Creates and calls small model examples on candidates in a region.

    Args:
      candidates: List of candidates to be processed into examples.
      read_phases: A dictionary of read names to haplotype phases.
      sample: The sample for which to call small model examples.
      writer: A OutputsWriter used to write out examples.
      n_stats: A MakeExamplesStats proto used to accumulate counts.
      runtimes: A dictionary that recorded runtime information for reporting.

    Returns:
      A list of all candidates to be passed to the regular model, either
          because they were skipped or did not pass quality filters.
    """
    before_generate_small_model_examples = time.time()

    assert sample.small_model_example_factory is not None
    inference_example_set = (
        sample.small_model_example_factory.encode_inference_examples(
            candidates, read_phases, sample.options.order
        )
    )
    _accumulate_make_examples_stats(n_stats, inference_example_set.n_stats)
    runtimes['small model generate examples'] = trim_runtime(
        time.time() - before_generate_small_model_examples
    )
    if not inference_example_set.candidates_with_alt_allele_indices:
      return inference_example_set.skipped_candidates, 0

    # filtered candidates did not pass the GQ threshold.
    before_call_small_model_examples = time.time()
    assert sample.small_model_variant_caller is not None
    call_variant_outputs, candidates_not_called = (
        sample.small_model_variant_caller.call_variants(
            inference_example_set.candidates_with_alt_allele_indices,
            inference_example_set.inference_examples,
        )
    )
    runtimes['small model call examples'] = trim_runtime(
        time.time() - before_call_small_model_examples
    )
    before_write_variants = time.time()
    writer.write_call_variant_outputs(*call_variant_outputs)
    runtimes['small model write variants'] = trim_runtime(
        time.time() - before_write_variants
    )

    runtimes['small model total'] = trim_runtime(
        time.time() - before_generate_small_model_examples
    )
    # pass skipped and filtered candidates to the large model
    inference_example_set.skipped_candidates.extend(candidates_not_called)
    return inference_example_set.skipped_candidates, len(call_variant_outputs)

  def find_candidate_positions(
      self, region: range_struct.RangeStruct
  ) -> Iterator[int]:
    """Finds all candidate positions within a given region."""
    main_sample = self.samples[self.options.main_sample_index]
    for sample in self.samples:
      reads = itertools.chain()
      for _, sam_reader in enumerate(sample.sam_readers):  # pyrefly: ignore[bad-argument-type, not-iterable]
        reads = itertools.chain(reads, sam_reader.query(region))
      try:
        # Candidate sweep downsamples using sweep-window coordinates (affecting
        # only partition boundaries); process() draws per-partition reads later.
        reads = self._downsample_reads_for_region(reads, region, sample.options)
        sample.in_memory_sam_reader.replace_reads(reads)  # pyrefly: ignore[missing-attribute]
        sample.reads = sample.in_memory_sam_reader.query(region)  # pyrefly: ignore[missing-attribute]
        max_bases_to_cover = 0
        if self.options.max_reads_for_dynamic_bases_per_region > 0:
          max_bases_to_cover = (
              self.options.max_reads_for_dynamic_bases_per_region
              * (region.end - region.start)
          )
        if self.options.max_reads_per_partition > 0 or max_bases_to_cover > 0:
          random_for_region = np.random.RandomState(self.options.random_seed)
          sample.reads = reservoir_sample_reads(
              sample.reads,
              self.options.max_reads_per_partition,
              region,
              max_bases_to_cover,
              random_for_region,
          )

        sample.allele_counter = self._make_allele_counter_for_region(region, [])

        if sample.options.reads_filenames:
          for read in sample.reads:
            sample.allele_counter.add(read, sample.options.name)
      except ValueError as err:
        error_message = str(err)
        if error_message.startswith('DATA_LOSS:'):
          raise ValueError(
              error_message
              + '\nFailed to parse BAM/CRAM file. '
              'This is often caused by:\n'
              '(1) When using a CRAM file, and setting '
              '--use_ref_for_cram to false (which means you want '
              'to use the embedded ref instead of a ref file), '
              'this error could be because of inability to find '
              'the embedded ref file.\n'
              '(2) Your BAM/CRAM file could be corrupted. Please '
              'check its md5.\n'
              'If you cannot find out the reason why this error '
              'is occurring, please report to '
              'https://github.com/google/deepvariant/issues'
          ) from err
        elif error_message.startswith('NOT_FOUND: Unknown reference_name '):
          raise ValueError(
              '{}\nThe region {} does not exist in {}.'.format(
                  error_message,
                  ranges.to_literal(region),
                  sample.options.reads_filenames,
              )
          ) from err
        else:
          # By default, raise the ValueError as is for now.
          raise err

    # end of self.samples loop:

    allele_counters = {s.options.name: s.allele_counter for s in self.samples}
    # TODO: For phasing we calculate candidates for all samples.
    # If it is done here then we can reuse these results for phasing thus
    # saving runtime.
    candidate_positions = main_sample.variant_caller.get_candidate_positions(  # pyrefly: ignore[missing-attribute]
        allele_counters=allele_counters, sample_name=main_sample.options.name
    )
    for pos in candidate_positions:
      yield pos
    # Mark the end of partition
    yield END_OF_PARTITION

  def _only_contains_alts_above_threshold(
      self, variant: variants_pb2.Variant, threshold: float
  ) -> bool:
    """Returns True if the variant only contains alts above the threshold."""
    dict_allele_frequency = allele_frequency.find_matching_allele_frequency(
        variant=variant,
        population_vcf_reader=self.exclude_variants_vcf_reader,
        ref_reader=self.ref_reader,
    )
    alt_afs = [dict_allele_frequency[alt] for alt in variant.alternate_bases]
    if not alt_afs:
      return True
    elif min(alt_afs) >= threshold:
      return True
    return False

  def can_realign(
      self, sample: sample_lib.Sample, allow_pangenome: bool = False
  ) -> bool:
    """Returns True if the sample can be realigned."""
    return sample.in_memory_sam_reader is not None and (
        allow_pangenome or sample.options.role != 'pangenome'
    )

  def perform_read_realignment(
      self,
      region: range_struct.RangeStruct,
      realignment_mode: realigner_module.RealignmentMode = realigner_module.RealignmentMode.DEBRUIJN_GRAPH,
  ) -> tuple[int, bool]:
    """Performs read realignment for the given region.

    This method does the following:
      1. collects reads for realignment from multiple BAMs.
      2. runs realignment (joint or per sample).
      3. replaces reads with updated CIGARs in memory.

    Args:
      region: The region to collect reads for.
      realignment_mode: [optional] The realignment mode to use.

    Returns:
      A tuple of (num_reads, has_realigned).
    """
    sample_reads_list_to_realign = []
    # Keep the list of reads for all samples in case we need them for phasing.
    sample_reads_list_all = []
    num_reads = 0
    for sample in self.samples:
      if sample.in_memory_sam_reader is None:
        sample_reads_list_to_realign.append([])
        sample_reads_list_all.append([])
        continue

      # Realigner is called outside region_reads_norealign().
      sample_reads = self.region_reads_norealign(
          region=region,
          sam_readers=sample.sam_readers,
          reads_filenames=sample.options.reads_filenames,
          sample_options=sample.options,
      )
      num_reads += len(sample_reads)
      if self.can_realign(sample, False):
        sample_reads_list_to_realign.append(sample_reads)
        sample_reads_list_all.append([])
      else:
        sample_reads_list_all.append(sample_reads)
        sample_reads_list_to_realign.append([])
    if self.options.joint_realignment:
      realigned_sample_reads_list, has_realigned = (
          self.realign_reads_joint_multisample(
              sample_reads_list_to_realign,
              region,
              realignment_mode,
          )
      )
    else:
      realigned_sample_reads_list = self.realign_reads_per_sample_multisample(
          sample_reads_list_to_realign, sample_reads_list_all, region
      )
      has_realigned = bool(realigned_sample_reads_list)

    for sample_index, sample in enumerate(self.samples):
      if sample.in_memory_sam_reader is None:
        continue
      if has_realigned and realigned_sample_reads_list[sample_index]:
        sample.in_memory_sam_reader.replace_reads(
            realigned_sample_reads_list[sample_index]
        )
      elif sample_reads_list_all[sample_index]:
        sample.in_memory_sam_reader.replace_reads(
            sample_reads_list_all[sample_index]
        )
      else:
        # Clear stale reads from any previous region when the current region has
        # zero reads so padded queries (e.g. DirectPhasing) cannot observe them.
        sample.in_memory_sam_reader.replace_reads([])

    return num_reads, has_realigned

  def process(
      self,
      region: range_struct.RangeStruct,
      n_stats: deepvariant_pb2.CandidateMetrics,
      region_n: Optional[int] = None,
  ) -> Tuple[
      Dict[str, Sequence[deep_variant_call_struct.DeepVariantCallStruct]],
      Dict[str, Sequence[variants_pb2.Variant]],
      Dict[str, Union[float, int]],
      Dict[str, Dict[str, int]],
      int,
  ]:
    """Finds candidates and creates corresponding examples in a region.

    Args:
      region: A nucleus.RangeStruct. Specifies the region on the genome we
        should process.
      n_stats: A dictionary for collecting statistics.
      region_n: Order number of the region being processed by this process.

    Returns:
      (candidates_by_sample, gvcfs_by_sample, runtimes)
      1. candidates_by_sample: A dict keyed by sample role, each a list of
      candidates found, which are deepvariant.DeepVariantCall objects.
      2. gvcfs_by_sample: A dict keyed by sample, each a list of
      nucleus.genomics.v1.Variant protos containing gVCF information for all
      reference sites, if gvcf generation is enabled, otherwise this value is
      [].
      3. runtimes: A dict of runtimes in seconds keyed by stage.
      4. read_phases_by_sample: A dict keyed by sample role, each a dict of
      read_name & read_number to read_phase.
      5. phased_candidates_count: The number of candidates that were phased.
    """
    runtimes = {}

    if not self.initialized:
      self.initialize()

    # Keep track the number of regions processed.
    self.region_number += 1

    # Run realignment.
    before_get_reads = time.time()
    num_reads, _ = self.perform_read_realignment(region)
    runtimes['num reads'] = num_reads
    runtimes['get reads'] = trim_runtime(time.time() - before_get_reads)

    before_find_candidates = time.time()
    # Region is expanded by region_padding number of bases. This functionality
    # is only needed when phase_reads flag is on.
    region_expanded = None
    region_padding_percent = self.options.phase_reads_region_padding_pct
    if self.options.phase_reads and region_padding_percent > 0:
      # When candidate partitioning is used region size is variable. Therefore
      # we need to calculate the padding for each region.
      padding_fraction = int(
          (region.end - region.start) * region_padding_percent / 100
      )
      region_expanded = ranges.expand(
          region, padding_fraction, self.contig_dict
      )
    (
        candidates_by_sample,
        gvcfs_by_sample,
        read_phases_by_sample,
        phased_candidates_count,
    ) = self.candidates_in_region(
        region=region,
        region_n=region_n,
        padded_region=region_expanded,
        include_gvcfs=True,
    )

    for sample in self.samples:
      role = sample.options.role
      if sample.options.skip_output_generation:
        continue
      if role not in candidates_by_sample:
        continue
      candidates = candidates_by_sample[role]

      if self.options.select_variant_types:
        candidates = list(
            filter_candidates(candidates, self.options.select_variant_types)
        )

      if self.options.filter_low_vaf_candidates and len(self.samples) > 1:
        candidates_before_filtering = len(candidates)
        candidates = [
            c
            for c in candidates
            if not self._should_filter_low_vaf(c, sample.options.name)
        ]
        candidates_after_filtering = len(candidates)
        num_filtered = candidates_before_filtering - candidates_after_filtering
        if num_filtered > 0:
          n_stats.n_filtered_low_vaf += num_filtered
        candidates_by_sample[role] = candidates

      if (
          hasattr(self, 'exclude_variants_vcf_reader')
          and self.exclude_variants_vcf_reader is not None
      ):
        candidates = [
            candidate
            for candidate in candidates
            if not self._only_contains_alts_above_threshold(
                candidate.variant, self.options.exclude_variants_af_threshold
            )
        ]

      runtimes['find candidates'] = trim_runtime(
          time.time() - before_find_candidates
      )
      before_make_pileup_images = time.time()

      # Get allele frequencies for candidates.
      if 'allele_frequency' in self.options.pic_options.channels:
        candidates = list(
            allele_frequency.add_allele_frequencies_to_candidates(
                candidates=candidates,
                population_vcf_reader=self.population_vcf_readers[
                    region.reference_name
                ],
                ref_reader=self.ref_reader,
            )
        )

      # Annotate tandem duplications for somatic rescue.
      if role == 'tumor':
        annotate_tandem_duplications(candidates, self.ref_reader)

      # After any filtering and other changes above, set candidates for sample.
      candidates_by_sample[role] = candidates

      runtimes['make pileup images'] = trim_runtime(
          time.time() - before_make_pileup_images
      )
    runtimes['num candidates'] = sum(
        [len(x) for x in candidates_by_sample.values()]
    )
    return (
        candidates_by_sample,
        gvcfs_by_sample,
        runtimes,
        read_phases_by_sample,
        phased_candidates_count,
    )

  def _downsample_reads_for_region(
      self,
      reads: Iterator[read_struct.ReadStruct],
      region: range_struct.RangeStruct,
      sample_options: Optional[deepvariant_pb2.SampleOptions],
  ) -> Iterator[read_struct.ReadStruct]:
    """Downsamples reads for a region if uniform downsampling is configured.

    Draws a keep probability uniformly from U(downsample_fraction_min,
    downsample_fraction_max) using a deterministic RNG seeded by
    (random_seed, region.reference_name, region.start, region.end,
    sample_options.role, basenames of sample_options.reads_filenames). No-op
    unless both downsample_fraction_min and downsample_fraction_max are > 0.

    Args:
      reads: Input iterator of ReadStruct objects overlapping the region.
      region: Genomic region being processed (used to seed the regional RNG).
      sample_options: SampleOptions proto for the sample, or None to skip.

    Returns:
      A one-shot iterator yielding kept ReadStruct objects in read-stream order.
    """
    if (
        sample_options is not None
        and sample_options.downsample_fraction_min > 0.0
        and sample_options.downsample_fraction_max > 0.0
    ):
      sample_bams = ','.join(
          os.path.basename(f) for f in sample_options.reads_filenames if f
      )
      rng = random.Random(
          f'{self.options.random_seed}:{region.reference_name}:'
          f'{region.start}:{region.end}:{sample_options.role}:'
          f'{sample_bams}:downsample_reads'
      )
      keep_prob = rng.uniform(
          sample_options.downsample_fraction_min,
          sample_options.downsample_fraction_max,
      )
      if keep_prob < 1.0:
        return (r for r in reads if rng.random() < keep_prob)
    return reads

  def region_reads_norealign(
      self,
      region: range_struct.RangeStruct,
      sam_readers: Optional[
          Sequence[Union[sam.SamReader, sam.InMemorySamReader]]
      ],
      reads_filenames: Optional[Sequence[str]],
      sample_options: Optional[deepvariant_pb2.SampleOptions] = None,
  ) -> List[read_struct.ReadStruct]:
    """Gets reads overlapping the region.

    Args:
      region: A nucleus.genomics.v1.Range object specifying the region we want
        to query reads.
      sam_readers: An iterable of sam.SamReader to query from.
      reads_filenames: Filenames matching sam_readers. This is only used for
        throwing more informative error messages.
      sample_options: Optional SampleOptions proto for per-region uniform
        downsampling.

    Returns:
      [genomics.deepvariant.core.genomics.Read], reads overlapping the region.
    """
    if sam_readers is None:
      return []

    # reads = itertools.chain([reader.query(region) for reader in sam_readers])
    reads = itertools.chain()
    for sam_reader in sam_readers:
      reads = itertools.chain(reads, sam_reader.query(region))

    try:
      reads = self._downsample_reads_for_region(reads, region, sample_options)
      max_bases_to_cover = 0
      if self.options.max_reads_for_dynamic_bases_per_region > 0:
        max_bases_to_cover = (
            self.options.max_reads_for_dynamic_bases_per_region
            * (region.end - region.start)
        )
      if self.options.max_reads_per_partition > 0 or max_bases_to_cover > 0:
        random_for_region = np.random.RandomState(self.options.random_seed)
        reads = reservoir_sample_reads(
            reads,
            self.options.max_reads_per_partition,
            region,
            max_bases_to_cover,
            random_for_region,
        )
      return list(reads)
    except ValueError as err:
      error_message = str(err)
      if error_message.startswith('DATA_LOSS:'):
        raise ValueError(
            error_message
            + '\nFailed to parse BAM/CRAM file. '
            'This is often caused by:\n'
            '(1) When using a CRAM file, and setting '
            '--use_ref_for_cram to false (which means you want '
            'to use the embedded ref instead of a ref file), '
            'this error could be because of inability to find '
            'the embedded ref file.\n'
            '(2) Your BAM/CRAM file could be corrupted. Please '
            'check its md5.\n'
            'If you cannot find out the reason why this error '
            'is occurring, please report to '
            'https://github.com/google/deepvariant/issues'
        ) from err
      elif error_message.startswith('NOT_FOUND: Unknown reference_name '):
        raise ValueError(
            '{}\nThe region {} does not exist in {}.'.format(
                error_message, ranges.to_literal(region), reads_filenames
            )
        ) from err
      else:
        # By default, raise the ValueError as is for now.
        raise err

  def realign_reads(
      self,
      reads: List[read_struct.ReadStruct],
      region: range_struct.RangeStruct,
      sample_role: str = 'main',
      pangenome_reads: Optional[List[read_struct.ReadStruct]] = None,
  ) -> List[read_struct.ReadStruct]:
    """Realign reads overlapping the region.

    Args:
      reads: list of reads.
      region: A nucleus.genomics.v1.Range object specifying the region we want
        to realign reads.
      sample_role: A string representing the sample role (e.g. 'main', 'joint')
        used for diagnostic outputs.
      pangenome_reads: List of reads from the pangenome sample.

    Returns:
      genomics.deepvariant.core.genomics.Read: realigned reads
    """
    if not self.options.realigner_enabled:
      return reads

    max_read_length_to_realign = self.options.max_read_length_to_realign
    if max_read_length_to_realign == 0:
      logging.log_first_n(
          logging.INFO,
          'max_read_length_to_realign=0. Realigning reads of all lengths.',
          1,
      )
      _, reads = self.realigner.realign_reads(
          reads, region, sample_role, pangenome_reads
      )
      return reads

    long_reads = [
        read
        for read in reads
        if len(read.aligned_sequence) > max_read_length_to_realign
    ]
    short_reads = [
        read
        for read in reads
        if len(read.aligned_sequence) <= max_read_length_to_realign
    ]
    if pangenome_reads is not None:
      _, realigned_short_reads = self.realigner.realign_reads(
          short_reads, region, sample_role, pangenome_reads
      )
    else:
      _, realigned_short_reads = self.realigner.realign_reads(
          short_reads, region, sample_role
      )
    # Long reads will be listed before short reads when both are present.
    # Examples with only short or only long reads will be unaffected.
    return long_reads + realigned_short_reads

  def realign_reads_per_sample_multisample(
      self,
      sample_reads_list: List[List[read_struct.ReadStruct]],
      all_reads: Optional[List[List[read_struct.ReadStruct]]],
      region: range_struct.RangeStruct,
  ) -> List[List[read_struct.ReadStruct]]:
    """Realign reads overlapping the region.

    Args:
      sample_reads_list: list of reads-list per sample.
      all_reads: list of all reads per sample.
      region: A nucleus.genomics.v1.Range object specifying the region we want
        to realign reads.

    Returns:
      [genomics.deepvariant.core.genomics.Read], realigned reads per sample
    """
    pangenome_reads = None
    if all_reads:
      for sample_index, reads_per_sample in enumerate(all_reads):
        if self.samples[sample_index].options.role == 'pangenome':
          pangenome_reads = reads_per_sample
          break
    if pangenome_reads is not None:
      return [
          self.realign_reads(
              reads_per_sample,
              region,
              self.samples[i].options.role,
              pangenome_reads,
          )
          for i, reads_per_sample in enumerate(sample_reads_list)
      ]
    return [
        self.realign_reads(
            reads_per_sample,
            region,
            self.samples[i].options.role,
        )
        for i, reads_per_sample in enumerate(sample_reads_list)
    ]

  def realign_reads_joint_multisample(
      self,
      sample_reads_list: list[list[read_struct.ReadStruct]],
      region: range_struct.RangeStruct,
      realignment_mode: realigner_module.RealignmentMode = realigner_module.RealignmentMode.DEBRUIJN_GRAPH,
  ) -> tuple[list[list[read_struct.ReadStruct]], bool]:
    """Realign reads overlapping the region.

    Args:
      sample_reads_list: list of reads-list per sample.
      region: A nucleus.genomics.v1.Range object specifying the region we want
        to realign reads.
      realignment_mode: The realignment mode to use.

    Returns:
      list of realigned reads for each sample.
    """
    # join reads from all samples
    if len(sample_reads_list) > 1:
      reads = []
      for sample_index, sample_reads in enumerate(sample_reads_list):
        for read in sample_reads:
          read.fragment_name += f'.{sample_index}'
        reads.extend(sample_reads)
    else:
      reads = sample_reads_list[0]
    has_realigned = True
    match realignment_mode:
      case realigner_module.RealignmentMode.DEBRUIJN_GRAPH:
        realigned_reads = self.realign_reads(reads, region, 'joint')
        has_realigned = bool(realigned_reads)

    sample_realigned_reads_list = [[] for _ in sample_reads_list]

    # demultiplex reads
    if len(sample_reads_list) > 1:
      for read in realigned_reads:
        read.fragment_name, sample_index = read.fragment_name.rsplit('.', 1)
        sample_index = int(sample_index)
        sample_realigned_reads_list[sample_index].append(read)
    else:
      sample_realigned_reads_list = [realigned_reads]
    return sample_realigned_reads_list, has_realigned

  def filter_candidates_by_region(
      self,
      candidates: np.ndarray,
      region: range_struct.RangeStruct,
  ) -> np.ndarray:
    """Filters candidate variants by region.

    This function takes a list of candidate variants and a region,
    and returns a list of candidate variants that are within the region.

    Args:
      candidates: A list of DeepVariantCall protos.
      region: A nucleus.genomics.v1.Range object specifying the region we want
        to filter for.

    Returns:
      A list of DeepVariantCall protos in an np.array
    """

    if len(candidates) > 0:
      reg_start = region.start
      reg_end = region.end
      return np.array(
          [c for c in candidates if reg_start <= c.variant.start < reg_end]
      )
    else:
      return np.array([])

  def _root_join(self, path, makedirs=True):
    fullpath = os.path.join(
        self.options.realigner_options.diagnostics.output_root, path
    )
    subdir = os.path.dirname(fullpath)
    if makedirs and subdir:
      epath.Path(subdir).mkdir(parents=True, exist_ok=True)
    return fullpath

  def _file_for_region_and_sample(self, region, sample_name, basename):
    """Returns the path to a file in a region-specific subdirectory."""
    return self._root_join(
        os.path.join(ranges.to_literal(region), f'{sample_name}_{basename}')
    )

  def log_graph_metrics(self, region, sample, graph):
    """Logs, if enabled, graph construction information for region."""
    if graph:
      dest_file = self._file_for_region_and_sample(
          region, sample.options.role, 'graph.dot'
      )
      with epath.Path(dest_file).open('w') as f:
        f.write(graph.graphviz())

  def _get_phased_genotype_from_counts(
      self,
      phase_1_count: int,
      phase_2_count: int,
      min_diff_reads_for_allele_phase: int,
      max_num_reads_for_opposite_phase: int,
  ) -> int:
    """Determines the phased genotype (1, 2, or 0) from phase counts.

    Assigns phase to the allele that is supported by more reads. The difference
    between the number of reads supporting each phase must be at least
    min_diff_reads_for_allele_phase, and the count of the opposite phase must
    not exceed max_num_reads_for_opposite_phase. Returns 0 if no phase is
    assigned.

    Args:
      phase_1_count: The number of reads supporting phase 1.
      phase_2_count: The number of reads supporting phase 2.
      min_diff_reads_for_allele_phase: The minimum difference in read counts
        between the two phases to assign a phase.
      max_num_reads_for_opposite_phase: The maximum number of reads that can
        support the opposite phase.

    Returns:
      1 if phase 1 is confidently assigned, 2 if phase 2 is confidently
      assigned, otherwise 0.
    """
    if (
        phase_1_count > phase_2_count
        and phase_1_count - phase_2_count > min_diff_reads_for_allele_phase
        and phase_2_count <= max_num_reads_for_opposite_phase
    ):
      return 1
    elif (
        phase_2_count > phase_1_count
        and phase_2_count - phase_1_count > min_diff_reads_for_allele_phase
        and phase_1_count <= max_num_reads_for_opposite_phase
    ):
      return 2
    else:
      return 0

  def _count_haplotypes(self, candidate, read_id_to_phase):
    """Counts reads supporting each haplotype for each allele.

    Args:
      candidate: DeepVariantCall.
      read_id_to_phase: dict(str, int). Map from read key to phase (1 or 2).

    Returns:
      ad_hp1: list(int). Counts of reads supporting HP1 for each allele.
      ad_hp2: list(int). Counts of reads supporting HP2 for each allele.
    """
    num_alleles = len(candidate.variant.alternate_bases) + 1
    ad_hp1 = [0] * num_alleles
    ad_hp2 = [0] * num_alleles

    # REF reads (allele index 0)
    seen_ref_reads = set()
    for read_info in candidate.ref_support_ext:
      if read_info.read_name in seen_ref_reads:
        continue
      seen_ref_reads.add(read_info.read_name)
      phase = read_id_to_phase.get(read_info.read_name, 0)
      if phase == 1:
        ad_hp1[0] += 1
      elif phase == 2:
        ad_hp2[0] += 1

    # ALT reads (allele indices 1..N)
    allele_support = candidate.allele_support
    for i, alt_base in enumerate(candidate.variant.alternate_bases):
      alt_reads = allele_support.get(alt_base)
      if alt_reads:
        for read_name in alt_reads:
          phase = read_id_to_phase.get(read_name, 0)
          if phase == 1:
            ad_hp1[i + 1] += 1
          elif phase == 2:
            ad_hp2[i + 1] += 1
    return ad_hp1, ad_hp2

  def infer_allele_phase(
      self, alternate_bases, ref_support_ext, allele_support, read_id_to_phase
  ):
    """Infers allele phase from supporting reads."""
    phased_genotype = [0] * (len(alternate_bases) + 1)
    index = 0
    for allele_index in range(len(alternate_bases) + 1):
      phases = [0, 0, 0]  # number of reads supporting each phase.
      # allele_index == 0 is REF
      if allele_index == 0:
        # Get REF supporting reads.
        seen_ref_reads = set()
        for ref_read_support in ref_support_ext:
          if ref_read_support.read_name in seen_ref_reads:
            continue
          seen_ref_reads.add(ref_read_support.read_name)
          # In multi-sample mode we have reads that support an allele but
          # come from a non-target sample. We ignore these reads.
          if ref_read_support.read_name in read_id_to_phase:
            phases[read_id_to_phase[ref_read_support.read_name]] += 1
      else:
        # Find allele bases, then get supporting reads.
        if allele_index > len(alternate_bases) or allele_index < 1:
          continue
        alt_bases = alternate_bases[allele_index - 1]
        # Unlike protobuf maps (which auto-create an empty SupportingReads entry
        # on missing keys), DeepVariantCallStruct.allele_support is a Python
        # dict. Methylation reference sites have alternate_bases=['.'] with no
        # entry in allele_support, so use .get(alt_bases, []).
        for read_name in allele_support.get(alt_bases, []):
          if read_name in read_id_to_phase:
            phases[read_id_to_phase[read_name]] += 1

      phased_genotype[index] = self._get_phased_genotype_from_counts(
          phases[1],
          phases[2],
          MIN_DIFF_READS_FOR_ALLELE_PHASE,
          MAX_NUM_READS_FOR_OPPOSITE_PHASE,
      )
      index += 1
    return phased_genotype

  def add_phasing_to_candidate(
      self,
      candidates: Sequence[deep_variant_call_struct.DeepVariantCallStruct],
      read_id_to_phase: Mapping[str, int],
      use_projection_phasing: bool = False,
      reverse_haplotypes: bool = False,
  ) -> int:
    """Adds phasing information to candidates.

    Args:
      candidates: A list of DeepVariantCall protos where is written to.
      read_id_to_phase: A dict of read key to phase.
      use_projection_phasing: If True, always infer candidate allele phases from
        projected read phases in read_id_to_phase rather than querying raw
        direct_phasing_cpp state.
      reverse_haplotypes: If True, swaps haplotype phases 1 and 2 on directly
        phased variants so ALT_PS matches reversed read HP tags and AD_HP1/2.

    This function populates the ALT_PS and PS_CONTIG info fields in the
    candidate variant protos. The ALT_PS field is a phased genotype.
    The PS_CONTIG field is a string that identifies the continuous contig
    within which the phasing is consistent.

    Returns:
      The number of phased variants.
    """
    # Calling into direct_phasing_cpp to get phased alleles.
    # direct_phasing_cpp preserves the state until the next call to
    # phase().
    phased_variants = (
        []
        if use_projection_phasing
        else self.direct_phasing_cpp.get_phased_variants()
    )
    # phased_variants contains a subset of candidates because not all
    # candidates are phased. We iterate over candidates and
    # phased_variants simultaneously. If candidate is phased, we add phase
    # information to it. If candidate is not phased, we infer phase from
    # supporting reads.
    phased_variants_index = 0
    num_inferred_phased = 0
    phase_contig = f'{self.options.task_id}-{self.region_number}'
    for candidate in candidates:
      ad_hp1, ad_hp2 = self._count_haplotypes(candidate, read_id_to_phase)
      # If variant is phased we can use phasing information from
      # phased_variants.
      if (
          phased_variants_index < len(phased_variants)
          and candidate.variant.start
          == phased_variants[phased_variants_index].position
      ):
        alt_alleles = ['REF', *candidate.variant.alternate_bases]
        phased_genotype = [0] * len(alt_alleles)
        # phased_variants contains alleles ordered by phase.
        alt_1_order = [
            i
            for i, e in enumerate(alt_alleles)
            if e == phased_variants[phased_variants_index].phase_1_bases
        ]
        alt_2_order = [
            i
            for i, e in enumerate(alt_alleles)
            if e == phased_variants[phased_variants_index].phase_2_bases
        ]
        if alt_1_order and alt_2_order:
          phased_genotype[alt_1_order[0]] = 2 if reverse_haplotypes else 1
          phased_genotype[alt_2_order[0]] = 1 if reverse_haplotypes else 2
          variant_utils.set_info(
              candidate.variant, dv_constants.PHASED_GENOTYPE, phased_genotype
          )
          variant_utils.set_info(
              candidate.variant, dv_constants.VARIANT_PHASE_SET, phase_contig
          )
          variant_utils.set_info(
              candidate.variant,
              dv_constants.FIRST_VARIANT_IN_PHASE_SET,
              phased_variants[phased_variants_index].is_first_in_block,
          )
        phased_variants_index += 1
      # If variant is not phased, we infer phase from read phases and supporting
      # reads using the per-haplotype counts already computed above.
      else:
        phased_genotype = [
            self._get_phased_genotype_from_counts(
                hp1_count,
                hp2_count,
                MIN_DIFF_READS_FOR_ALLELE_PHASE,
                MAX_NUM_READS_FOR_OPPOSITE_PHASE,
            )
            for hp1_count, hp2_count in zip(ad_hp1, ad_hp2)
        ]
        if any(p in (1, 2) for p in phased_genotype):
          num_inferred_phased += 1
        variant_utils.set_info(
            candidate.variant, dv_constants.PHASED_GENOTYPE, phased_genotype
        )
        variant_utils.set_info(
            candidate.variant, dv_constants.VARIANT_PHASE_SET, phase_contig
        )
        variant_utils.set_info(
            candidate.variant,
            dv_constants.FIRST_VARIANT_IN_PHASE_SET,
            False,
        )

      variantcall_utils.set_ad_hp1(candidate.variant.calls[0], ad_hp1)
      variantcall_utils.set_ad_hp2(candidate.variant.calls[0], ad_hp2)

    return (
        num_inferred_phased if use_projection_phasing else len(phased_variants)
    )

  def _get_tumor_ref_reads_at_positions(
      self,
      effective_region: range_struct.RangeStruct,
      positions: Sequence[int],
      tumor_reads: Sequence[read_struct.ReadStruct],
  ) -> Dict[int, List[str]]:
    """Collects tumor REF-supporting read keys at untracked genomic positions.

    When normal phase projection runs in an LOH region where the tumor lost the
    normal ALT allele, the tumor has no candidate of its own at that phased
    normal SNP, so tumor.allele_counter did not track REF read names there.
    Running an isolated local AlleleCounter over only the needed span recovers
    the tumor REF read names without adding normal candidate positions to
    tumor.allele_counter (preserving tumor allele_frequency_at_position and
    normal ref_support_ext).

    Args:
      effective_region: Region over which candidate calling and phasing run.
      positions: Sorted 0-based genomic positions needing tumor REF read names.
      tumor_reads: Tumor reads spanning effective_region to query for REF bases.

    Returns:
      Mapping from 0-based genomic position to list of tumor REF read keys
      ('fragment_name/read_number').
    """
    in_region_positions = sorted(
        pos
        for pos in positions
        if effective_region.start <= pos < effective_region.end
    )
    if not in_region_positions or not tumor_reads or self._ref_reader is None:
      return {}

    tumor_sample_name = 'tumor'
    for sample in self.samples:
      if sample.options.role == 'tumor' and sample.options.name:
        tumor_sample_name = sample.options.name
        break

    span_region = range_struct.RangeStruct(
        reference_name=effective_region.reference_name,
        start=in_region_positions[0],
        end=in_region_positions[-1] + 1,
    )
    ac_options = copy.deepcopy(self.options.allele_counter_options)
    ac_options.track_ref_reads = True
    aux_ac = allelecounter.AlleleCounter(
        self.ref_reader.c_reader,
        span_region,
        in_region_positions,
        ac_options,
    )
    for read in tumor_reads:
      aux_ac.add(read, tumor_sample_name)

    counts = aux_ac.counts()
    ref_reads_by_pos: Dict[int, List[str]] = {}
    for pos in in_region_positions:
      allele_count = counts[pos - span_region.start]
      ref_reads_by_pos[pos] = [
          read_name
          for read_name, allele in allele_count.read_alleles.items()
          if allele.type == deepvariant_pb2.AlleleType.REFERENCE
          and not allele.is_low_quality
      ]
    return ref_reads_by_pos

  def _resolve_projected_read_phase(
      self, phase_1_count: int, phase_2_count: int
  ) -> int:
    """Resolves a single read's projected phase from haplotype SNP counts."""
    total_count = phase_1_count + phase_2_count
    if (
        min(phase_1_count, phase_2_count) == 0
        and total_count >= MIN_SNPS_FOR_NORMAL_PROJECTION
    ):
      # Clean evidence of phase: all overlapped phased normal SNPs on this
      # read agree on the same haplotype with zero conflicting votes.
      return 1 if phase_1_count > 0 else 2

    # Conflicting SNP votes exist on this read; require more stringent
    # margin/consensus criteria before assigning a phase.
    phase = self._get_phased_genotype_from_counts(
        phase_1_count,
        phase_2_count,
        MIN_DIFF_READS_FOR_ALLELE_PHASE,
        MAX_NUM_READS_FOR_OPPOSITE_PHASE,
    )
    if phase == 0 and total_count >= MIN_SNPS_FOR_PROJECTION_CONSENSUS:
      if phase_1_count / total_count >= MIN_FRACTION_FOR_PROJECTION_CONSENSUS:
        phase = 1
      elif phase_2_count / total_count >= MIN_FRACTION_FOR_PROJECTION_CONSENSUS:
        phase = 2
    return phase

  def assign_phase_from_normal(
      self,
      normal_candidates: Sequence[
          deep_variant_call_struct.DeepVariantCallStruct
      ],
      tumor_reads_to_phase: Sequence[read_struct.ReadStruct],
      effective_region: Optional[range_struct.RangeStruct] = None,
      tumor_tracked_positions: Optional[Set[int]] = None,
  ) -> List[int]:
    """Use phase information from the normal sample to assign phase to tumor."""
    normal_phased_variants = {
        x.position: x for x in self.direct_phasing_cpp.get_phased_variants()
    }
    # Construct counters for each read.
    phase_counter = collections.OrderedDict(
        (f'{read.fragment_name}/{read.read_number}', collections.Counter())
        for read in tumor_reads_to_phase
    )

    normal_pos_to_block = {}
    current_block_id = 0
    prev_pos = None
    for pos, variant in sorted(normal_phased_variants.items()):
      if prev_pos is not None and (
          variant.is_first_in_block
          or pos - prev_pos > DEFAULT_PROJECTION_PHASING_MAX_GAP_SIZE
      ):
        current_block_id += 1
      normal_pos_to_block[pos] = current_block_id
      prev_pos = pos

    if len(normal_candidates) > 0:  # pylint: disable=g-explicit-length-test
      extra_tumor_ref_reads_by_pos: Dict[int, List[str]] = {}
      if (
          effective_region is not None
          and self.options.allele_counter_options.track_ref_reads
      ):
        tracked_positions = tumor_tracked_positions or set()
        missing_ref_positions = sorted(
            pos
            for pos, pv in normal_phased_variants.items()
            if 'REF' in (pv.phase_1_bases, pv.phase_2_bases)
            and pos not in tracked_positions
        )
        if missing_ref_positions:
          extra_tumor_ref_reads_by_pos = self._get_tumor_ref_reads_at_positions(
              effective_region, missing_ref_positions, tumor_reads_to_phase
          )

      read_block_counters = collections.defaultdict(
          lambda: collections.defaultdict(collections.Counter)
      )
      for normal_candidate in normal_candidates:
        pos = normal_candidate.variant.start
        if pos not in normal_phased_variants:
          continue
        phased_variant = normal_phased_variants[pos]
        block_id = normal_pos_to_block[pos]
        allele_support_ext = getattr(
            normal_candidate, 'allele_support_ext', None
        )
        has_ext_map = isinstance(allele_support_ext, Mapping) and bool(
            allele_support_ext
        )
        if has_ext_map:
          allele_support_reads = {
              allele: list(
                  dict.fromkeys(
                      r.read_name for r in ext_list if not r.is_low_quality
                  )
              )
              for allele, ext_list in allele_support_ext.items()
          }
        else:
          allele_support_reads = dict(normal_candidate.allele_support)

        ref_support_ext = getattr(normal_candidate, 'ref_support_ext', None)
        if isinstance(ref_support_ext, (list, tuple)) and (
            ref_support_ext or has_ext_map
        ):
          ref_reads = list(
              dict.fromkeys(
                  r.read_name for r in ref_support_ext if not r.is_low_quality
              )
          )
        else:
          ref_reads = list(normal_candidate.ref_support)

        extra_ref_reads = extra_tumor_ref_reads_by_pos.get(pos)
        if extra_ref_reads:
          existing_ref_reads = set(ref_reads)
          ref_reads.extend(
              r for r in extra_ref_reads if r not in existing_ref_reads
          )
        allele_support_reads['REF'] = ref_reads
        for allele, read_set in allele_support_reads.items():
          if allele == phased_variant.phase_1_bases:
            phase_key = 1
          elif allele == phased_variant.phase_2_bases:
            phase_key = 2
          else:
            continue
          for read_name in read_set:
            if read_name in phase_counter:
              read_block_counters[read_name][block_id][phase_key] += 1

      # If a long read spans multiple normal phase blocks, prioritize blocks
      # that resolve to a non-zero phase, then use the block where the read
      # overlaps the most phased SNPs (breaking ties by the largest margin
      # between phase 1 and phase 2 votes).
      for read_name, block_counters in read_block_counters.items():
        phase_counter[read_name] = max(
            block_counters.values(),
            key=lambda counts: (
                int(
                    self._resolve_projected_read_phase(
                        counts.get(1, 0), counts.get(2, 0)
                    )
                    != 0
                ),
                counts[1] + counts[2],
                abs(counts[1] - counts[2]),
            ),
        )

    # Now assign phase information to reads.
    read_phases = []
    for read in tumor_reads_to_phase:
      read_key = f'{read.fragment_name}/{read.read_number}'
      read_phase_counter = phase_counter[read_key]
      phase = self._resolve_projected_read_phase(
          read_phase_counter.get(1, 0),
          read_phase_counter.get(2, 0),
      )
      read_phases.append(phase)

    return read_phases

  def assign_phase_from_pangenome_reads(
      self,
      reads_to_phase: List[read_struct.ReadStruct],
      pangenome_reads: List[read_struct.ReadStruct],
      pangenome_phases: List[int],
      reads_candidates: List[deep_variant_call_struct.DeepVariantCallStruct],
      pangenome_candidates: List[
          deep_variant_call_struct.DeepVariantCallStruct
      ],
  ) -> List[int]:
    """Assigns phase to reads by matching alleles to pangenome haplotypes.

    For each read (or pair of reads sharing the same fragment_name), counts how
    many alleles it shares with each haplotype at candidate loci. The haplotype
    phase with the most allele matches wins. If the best phase-1 score equals
    the best phase-2 score (or there are no overlapping loci), the read is
    assigned phase 0.

    Paired reads (same fragment_name, any read_number) are treated as a single
    entity: allele evidence from all reads in the pair is pooled. When reads
    from the same fragment support multiple alleles at a locus, the last
    visited allele wins. candidate.allele_support entries are visited in a
    fixed order ('UNCALLED_ALLELE' first, then alleles in sorted order) so that
    the assignment is deterministic across runs and a called alt allele takes
    precedence over 'UNCALLED_ALLELE'.

    Args:
      reads_to_phase: List of reads to assign phase to.
      pangenome_reads: List of pangenome reads (haplotypes).
      pangenome_phases: List of phases for pangenome reads.
      reads_candidates: List of DeepVariantCall candidates from the short-read
        sample. Used to determine which allele each read supports at each locus.
      pangenome_candidates: List of DeepVariantCall candidates from the
        pangenome sample. Used to determine which allele each haplotype carries
        at each locus.

    Returns:
      A list of phases (0, 1, or 2) corresponding to reads_to_phase.
    """
    # Sentinel value used when recording reference-allele support.
    ref_allele = 'REF'
    # Key used in allele_support for reads whose allele failed calling
    # thresholds. See kSupportingUncalledAllele in variant_calling_utils.cc.
    uncalled_allele = 'UNCALLED_ALLELE'

    def ordered_allele_support(candidate):
      """Returns candidate.allele_support items in a deterministic order.

      allele_support is a proto map whose iteration order is not stable across
      processes. Since later alleles overwrite earlier ones for a fragment,
      'UNCALLED_ALLELE' is visited first so called alt alleles take precedence.

      Args:
        candidate: DeepVariantCall proto.

      Returns:
        List of (allele, SupportingReads) tuples.
      """
      return sorted(
          candidate.allele_support.items(),
          key=lambda item: (item[0] != uncalled_allele, item[0]),
      )

    if not reads_to_phase:
      return []

    hap_phase = {}
    for hap_read, pang_phase in zip(pangenome_reads, pangenome_phases):
      if 1 <= pang_phase <= PLOIDY:
        hap_phase[hap_read.fragment_name] = pang_phase

    if not hap_phase or not reads_candidates or not pangenome_candidates:
      return [0] * len(reads_to_phase)

    # ------------------------------------------------------------------ #
    # Step 1: Build read_to_alleles
    #   read_to_alleles[fragment_name][(chrom, pos)] = allele_string
    #
    # Keyed by fragment_name only so that paired reads (same fragment_name,
    # different read_number) and supplementary/secondary alignments are pooled.
    # ------------------------------------------------------------------ #
    read_to_alleles = collections.defaultdict(dict)
    for candidate in reads_candidates:
      variant = candidate.variant
      locus_key = (variant.reference_name, variant.start)

      # Reference-allele supporting reads (visited first so alt alleles
      # visited below overwrite REF and take precedence).
      for read_name in candidate.ref_support:
        fragment_name = read_name.partition('/')[0]
        read_to_alleles[fragment_name][locus_key] = ref_allele

      # Alt-allele supporting reads.
      for alt_allele, supporting_reads in ordered_allele_support(candidate):
        for read_name in supporting_reads:
          fragment_name = read_name.partition('/')[0]
          read_to_alleles[fragment_name][locus_key] = alt_allele

    # ------------------------------------------------------------------ #
    # Step 2: Build inverted index locus_allele_to_haps[(locus, allele)]
    #   mapping each (locus, allele) to the indices of phased haplotypes
    #   carrying that allele.
    # ------------------------------------------------------------------ #
    hap_frag_to_idx = {}
    phase1_indices = []
    phase2_indices = []
    for hap_idx, (hap_frag, hap_p) in enumerate(hap_phase.items()):
      hap_frag_to_idx[hap_frag] = hap_idx
      if hap_p == 1:
        phase1_indices.append(hap_idx)
      elif hap_p == 2:
        phase2_indices.append(hap_idx)

    num_haps = len(hap_frag_to_idx)
    hap_loci_by_idx = [{} for _ in range(num_haps)]
    for candidate in pangenome_candidates:
      variant = candidate.variant
      locus_key = (variant.reference_name, variant.start)

      for read_name in candidate.ref_support:
        hap_idx = hap_frag_to_idx.get(read_name.partition('/')[0])
        if hap_idx is not None:
          hap_loci_by_idx[hap_idx][locus_key] = ref_allele

      for alt_allele, supporting_reads in ordered_allele_support(candidate):
        for read_name in supporting_reads:
          hap_idx = hap_frag_to_idx.get(read_name.partition('/')[0])
          if hap_idx is not None:
            hap_loci_by_idx[hap_idx][locus_key] = alt_allele

    locus_allele_to_haps = collections.defaultdict(list)
    for hap_idx, hap_loci in enumerate(hap_loci_by_idx):
      for item in hap_loci.items():
        locus_allele_to_haps[item].append(hap_idx)

    # ------------------------------------------------------------------ #
    # Step 3: Score each unique fragment against each haplotype and assign
    # phase.
    # ------------------------------------------------------------------ #
    fragment_phases = {}
    unique_fragments = dict.fromkeys(r.fragment_name for r in reads_to_phase)

    for fragment_name in unique_fragments:
      read_loci = read_to_alleles.get(fragment_name)
      if not read_loci:
        fragment_phases[fragment_name] = 0
        continue

      hap_scores = [0] * num_haps
      any_match = False
      for item in read_loci.items():
        matching_haps = locus_allele_to_haps.get(item)
        if matching_haps:
          any_match = True
          for hap_idx in matching_haps:
            hap_scores[hap_idx] += 1

      if not any_match:
        fragment_phases[fragment_name] = 0
        continue

      best_phase1_score = max(
          (hap_scores[i] for i in phase1_indices), default=0
      )
      best_phase2_score = max(
          (hap_scores[i] for i in phase2_indices), default=0
      )

      if best_phase1_score > best_phase2_score:
        fragment_phases[fragment_name] = 1
      elif best_phase2_score > best_phase1_score:
        fragment_phases[fragment_name] = 2
      else:
        fragment_phases[fragment_name] = 0

    # Reconstruct read phases in original order.
    read_phases = [
        fragment_phases[read.fragment_name] for read in reads_to_phase
    ]

    return read_phases

  def candidates_in_region(
      self,
      region: range_struct.RangeStruct,
      region_n: Optional[int] = None,
      padded_region: Optional[range_struct.RangeStruct] = None,
      preserve_existing_phasing: bool = False,
      include_gvcfs: bool = True,
  ) -> Tuple[
      Dict[str, Sequence[deep_variant_call_struct.DeepVariantCallStruct]],
      Dict[str, Sequence[variants_pb2.Variant]],
      Dict[str, Dict[str, int]],
      int,
  ]:
    """Finds candidates in the region using the designated variant caller.

    Args:
      region: A nucleus.RangeStruct object specifying the region we want to get
        candidates for.
      region_n: Order number of the region being processed by this process.
      padded_region: A nucleus.RangeStruct object specifying the padded region.
      preserve_existing_phasing: If True, preserves existing HP tags on reads
        and skips re-running DirectPhasing.
      include_gvcfs: If False, skips computing the gVCF records even when gVCF
        output is enabled, and the returned gvcfs are [] for every sample.

    Returns:
      A 3-tuple of (candidates, gvcfs, read_phases).
      The first value, candidates, is a dict keyed by sample role, where each
      item is a list of deepvariant_pb2.DeepVariantCalls objects, in
      coordinate order.
      The second value, gvcfs, is a dict keyed by sample role, where
      each item is a list of nucleus.genomics.v1.Variant protos containing gVCF
      information for all reference sites, if gvcf generation is enabled,
      otherwise the gvcfs value is [].
      The third value, read_phases, is a dict keyed by sample role, where each
      item is a dict keyed by the read name and number, where the value is the
      phase/HP tag of the
      read.
      The fourth value, phased_candidates_count, is the number of candidates
      that were phased.
    """
    for sample in self.samples:
      sample.reads = list(sample.in_memory_sam_reader.query(region))  # pyrefly: ignore[missing-attribute]

    effective_region = padded_region or region

    allele_counters = {}
    candidate_positions = []
    if self.options.allele_counter_options.track_ref_reads:
      # Calculate potential candidate positions from allele counts.
      for sample in self.samples:
        if (
            sample.options.reads_filenames
            and not sample.options.skip_candidate_calling
        ):
          # Calculate potential candidate positions from allele counts.
          # Samples with skip_candidate_calling=True (e.g., pangenome) don't
          # need this initial pass because their candidate positions are never
          # used. Their allele counters will be built in Loop 2 below, which
          # also performs the in-place CIGAR normalization needed for pileup
          # image generation.
          sample.allele_counter = self._make_allele_counter_for_region(
              effective_region, []
          )

          for read in sample.reads:  # pyrefly: ignore[not-iterable]
            if (
                self.options.allele_counter_options.normalize_reads
                and not sample.options.skip_normalization
            ):
              sample.allele_counter.normalize_and_add(read, sample.options.name)
            else:
              sample.allele_counter.add(read, sample.options.name)
      allele_counters = {
          s.options.name: s.allele_counter
          for s in self.samples
          if hasattr(s, 'allele_counter') and s.allele_counter is not None
      }

    tracked_positions_by_role: Dict[str, Set[int]] = {}
    for sample in self.samples:
      if (
          self.options.allele_counter_options.track_ref_reads
          and not sample.options.skip_candidate_calling
      ):
        candidate_positions = sample.variant_caller.get_candidate_positions(  # pyrefly: ignore[missing-attribute]
            allele_counters=allele_counters, sample_name=sample.options.name
        )
        tracked_positions_by_role[sample.options.role] = set(
            candidate_positions
        )
      if sample.options.reads_filenames:
        if (
            self.options.allele_counter_options.normalize_reads
            and not sample.options.skip_normalization
        ):
          reads_start = region.start
          reads_end = region.end
          contig_max_pos = (
              self.ref_reader.contig(region.reference_name).n_bases - 1
          )
          for read in sample.reads:  # pyrefly: ignore[not-iterable]
            read_last_pos = min(contig_max_pos, utils.read_end(read))
            if read.alignment.position.position < reads_start:
              reads_start = read.alignment.position.position
            if read_last_pos > reads_end:
              reads_end = read_last_pos
          reads_start = max(0, reads_start)
          full_range = range_struct.RangeStruct(
              reference_name=region.reference_name,
              start=reads_start,
              end=max(reads_start, reads_end),
          )

          sample.allele_counter = (
              self._make_allele_counter_for_read_overlap_region(
                  effective_region, full_range, candidate_positions
              )
          )
        else:
          sample.allele_counter = self._make_allele_counter_for_region(
              effective_region, candidate_positions
          )

        for read in sample.reads:  # pyrefly: ignore[not-iterable]
          if (
              self.options.allele_counter_options.normalize_reads
              and not sample.options.skip_normalization
          ):
            cigar_list, read_shift = sample.allele_counter.normalize_and_add(
                read, sample.options.name
            )
            if cigar_list:
              if read_shift != 0:
                read.alignment.position.position += read_shift
              read.alignment.cigar = cigar_list
          else:
            sample.allele_counter.add(read, sample.options.name)

        allele_counters[sample.options.name] = sample.allele_counter

    candidates = {}
    gvcfs = {}
    read_phases_by_sample = {}
    phased_candidates_count = 0
    left_padding = 0
    right_padding = 0
    if padded_region is not None:
      left_padding = region.start - padded_region.start
      right_padding = padded_region.end - region.end
    pangenome_reads = []
    pangenome_phases = []
    for sample in self.samples:
      role = sample.options.role
      if not sample.options.reads_filenames:
        continue
      if sample.options.skip_candidate_calling:
        candidates[role] = []
        gvcfs[role] = []
        continue
      candidates[role], gvcfs[role] = sample.variant_caller.calls_and_gvcfs(  # pyrefly: ignore[missing-attribute]
          allele_counters=allele_counters,
          target_sample=sample.options.name,
          target_role=sample.options.role,
          include_gvcfs=gvcf_output_enabled(self.options) and include_gvcfs,
          include_med_dp=self.options.include_med_dp,
          left_padding=left_padding,
          right_padding=right_padding,
      )

    reverse_haplotypes_for_region = self.options.pic_options.reverse_haplotypes
    if self.options.pic_options.random_reverse_haplotypes:
      hap_rng = random.Random(
          f'{self.options.random_seed}:{region.reference_name}:'
          f'{region.start}:{region.end}:reverse_haplotypes'
      )
      reverse_haplotypes_for_region = hap_rng.random() < 0.5

    normal_was_phased = False
    unfiltered_normal_candidates = None
    for sample in self.samples:
      role = sample.options.role
      writer = None
      if role in self.writers_dict:
        writer = self.writers_dict[role]
      if not sample.options.reads_filenames:
        continue
      read_phases_by_sample[role] = {}

      # If methylation-aware phasing is enabled, filter for methylated reference
      # sites and SNP candidates.
      # SNP candidates will be phased using direct phasing.
      # Methylated reference sites will be phased using methylation-aware
      # phasing after direct phasing.
      # Store candidates in a numpy array for easier indexing.
      candidates[role] = np.array(candidates[role])
      phasing_candidate_idx = np.arange(len(candidates[role]))
      methylated_ref_site_idx = np.array([])
      methylated_ref_sites = np.array([])
      if self.options.enable_methylation_aware_phasing:
        # If methylation aware phasing is enabled, filter for methylated
        # reference sites and SNP candidates.
        is_methylated_ref_site = np.array(
            list(map(self._is_methylated_reference_site, candidates[role]))
        )
        methylated_ref_site_idx = np.where(is_methylated_ref_site)[0]
        methylated_ref_sites = candidates[role][methylated_ref_site_idx]

        phasing_candidate_idx = np.where(~is_methylated_ref_site)[0]

      # Only use SNP candidates for direct phasing
      phasing_candidates = candidates[role][phasing_candidate_idx]

      if self.options.phase_reads and not sample.options.skip_phasing:
        reads_to_phase = list(
            sample.in_memory_sam_reader.query(effective_region)  # pyrefly: ignore[missing-attribute]
        )
        read_phases = []

        if preserve_existing_phasing:
          read_phases = [
              read_info_utils.get_info_int(read, 'HP', index=0)
              if read_info_utils.has_info(read, 'HP')
              else 0
              for read in reads_to_phase
          ]

        use_normal_projection = bool(
            self.options.assign_phase_from_normal
            and role == 'tumor'
            and 'normal' in candidates
        )
        # Skip phasing if number of candidates is over phase_max_candidates
        # (or, for normal projection onto tumor, if the normal sample was not
        # phased in this region).
        if not preserve_existing_phasing and use_normal_projection:
          skip_phasing = not normal_was_phased
        else:
          skip_phasing = bool(
              not preserve_existing_phasing
              and self.options.phase_max_candidates
              and len(phasing_candidates) > self.options.phase_max_candidates
          )
        if skip_phasing:
          if use_normal_projection:
            logging_with_options(
                self.options,
                'Skip phasing for tumor: normal sample was not phased.',
            )
          else:
            logging_with_options(
                self.options,
                'Skip phasing: len(candidates[%s]) is %s.'
                % (role, len(phasing_candidates)),
            )
          read_id_to_phase = {}
          for read in reads_to_phase:
            read_phase = (
                read_info_utils.get_info_int(read, 'HP', index=0)
                if read_info_utils.has_info(read, 'HP')
                else 0
            )
            read_key = read.fragment_name + '/' + str(read.read_number)
            read_id_to_phase[read_key] = read_phase
            read_phases_by_sample[role][read_key] = read_phase
          if self.options.output_phase_info and any(read_id_to_phase.values()):
            phased_candidates_count += self.add_phasing_to_candidate(
                candidates[role],
                read_id_to_phase,
                use_projection_phasing=use_normal_projection,
            )
        else:
          if not preserve_existing_phasing:
            if not self.options.phasing_error_stats_output:
              for read in reads_to_phase:
                # Remove existing values
                read_info_utils.clear_info(read, 'HP')
            # Assign phase information from normal to tumor.
            if use_normal_projection:
              normal_cands_for_projection = (
                  unfiltered_normal_candidates
                  if unfiltered_normal_candidates is not None
                  else candidates['normal']
              )
              read_phases = self.assign_phase_from_normal(
                  normal_cands_for_projection,
                  reads_to_phase,
                  effective_region=effective_region,
                  tumor_tracked_positions=tracked_positions_by_role.get(
                      'tumor'
                  ),
              )
            # Assign phase information from pangenome.
            elif self.options.assign_phase_from_pangenome:
              # Here we rely on the order of samples. Pangenome goes first. By
              # the time we get to this point, phasing is already assigned to
              # pangenome candidates.
              # TODO: Add a check to make sure pangenome sample is
              # the first sample.
              if role == 'reads':
                read_phases = self.assign_phase_from_pangenome_reads(
                    reads_to_phase,
                    pangenome_reads,
                    pangenome_phases,
                    list(candidates['reads']),
                    list(candidates.get('pangenome', [])),
                )
              elif role == 'pangenome':
                candidates_of_interest = list(candidates['reads'])
                pangenome_phases = self.direct_phasing_cpp.phase_from_candidates(
                    phasing_candidates,
                    candidates_of_interest,
                    reads_to_phase,
                    list(
                        self.samples[self.options.main_sample_index].in_memory_sam_reader.query(effective_region)  # pyrefly: ignore[missing-attribute]
                    ),
                )
                pangenome_reads = reads_to_phase
                read_phases = pangenome_phases
              else:
                raise ValueError(
                    f'Unexpected role for assign_phase_from_pangenome: {role}'
                )
            else:
              read_phases = self.direct_phasing_cpp.phase(
                  phasing_candidates, reads_to_phase
              )
              if role == 'normal':
                normal_was_phased = True
                unfiltered_normal_candidates = phasing_candidates

            # If methylation-aware phasing is enabled, run it on unphased reads.
            if (
                self.options.enable_methylation_aware_phasing
                and methylated_ref_sites.size
            ):
              # Before performing methylation-aware phasing, tag phased reads
              # with the snp-based phasing:
              for read, phase in zip(reads_to_phase, read_phases):
                if phase in [1, 2]:
                  read_info_utils.add_info_string(read, 'XP', 'snp')

              # Perform methylation-aware phasing on unphased reads from direct
              # phasing. This call also returns the p-values from a Wilcoxon
              # signed rank test for each methylated reference site and its
              # association with existing haplotypes.
              methylated_ref_sites_protos = [
                  site.to_proto() if hasattr(site, 'to_proto') else site
                  for site in methylated_ref_sites
              ]
              read_phases, methyl_p_values = methylation_aware_phasing.phase(
                  reads_to_phase, read_phases, methylated_ref_sites_protos
              )

              assert len(methyl_p_values) == len(methylated_ref_sites)

              # After methylation-aware phasing, tag newly-phased reads as being
              # phased using 5mC calls.
              for read, phase in zip(reads_to_phase, read_phases):
                if not read.info.get('XP') and phase in [1, 2]:
                  read_info_utils.add_info_string(read, 'XP', '5mC')

              for candidate, p_value in zip(
                  candidates[role][methylated_ref_site_idx], methyl_p_values
              ):
                for call in candidate.variant.calls:
                  if p_value > 0:
                    variantcall_utils.set_mi(call, p_value)

          # Assign phase tag to reads after direct phasing and/or
          # methylation-aware phasing.
          read_id_to_phase = {}
          phase_error_stats = {}

          if self.options.phasing_error_stats_output:
            phase_error_stats['region'] = '%s:%d-%d' % (
                region.reference_name,
                region.start,
                region.end,
            )
          phase_error_stats['num_phase_errors'] = 0
          phase_error_stats['num_reads_phase_0'] = 0
          phase_error_stats['num_reads_phase_1'] = 0
          phase_error_stats['num_reads_phase_2'] = 0
          for read_phase, read in zip(read_phases, reads_to_phase):
            # Calculate phasing stats.
            if self.options.phasing_error_stats_output:
              original_phase = 0
              if read_info_utils.has_info(read, 'HP'):
                original_phase = read_info_utils.get_info_int(
                    read, 'HP', index=0
                )
              if (
                  original_phase != read_phase
                  and read_phase != 0
                  and original_phase != 0
              ):
                phase_error_stats['num_phase_errors'] += 1
              if read_phase == 0:
                phase_error_stats['num_reads_phase_0'] += 1
              elif read_phase == 1:
                phase_error_stats['num_reads_phase_1'] += 1
              elif read_phase == 2:
                phase_error_stats['num_reads_phase_2'] += 1

            # Remove existing values
            read_info_utils.clear_info(read, 'HP')
            read_key = read.fragment_name + '/' + str(read.read_number)

            if reverse_haplotypes_for_region and not preserve_existing_phasing:
              if read_phase in [1, 2]:
                read_phase = 1 + (read_phase % 2)
            read_id_to_phase[read_key] = read_phase
            read_info_utils.add_info_int(
                read, 'HP', read_phase
            )  # Haplotype phase
            read_phases_by_sample[role][read_key] = read_phase
            if (
                writer
                and self.options.read_phases_output
                and not preserve_existing_phasing
            ):
              writer.write_read_phase(read, read_phase, region_n)
          if self.options.output_phase_info:
            # TODO: Keep track of phased candidates count per
            # sample.
            phased_candidates_count += self.add_phasing_to_candidate(
                candidates[role],
                read_id_to_phase,
                use_projection_phasing=use_normal_projection,
                reverse_haplotypes=(
                    reverse_haplotypes_for_region
                    and not preserve_existing_phasing
                ),
            )
          # This logic below will write out the DOT files under the directory
          # specified by the flag --realigner_diagnostics, if phase_reads is
          # set to True.

          if (
              self.options.phasing_error_stats_output
              and not preserve_existing_phasing
          ):
            if (
                phase_error_stats['num_phase_errors']
                > (
                    phase_error_stats['num_reads_phase_1']
                    + phase_error_stats['num_reads_phase_2']
                )
                / 2
            ):
              phase_error_stats['num_phase_errors'] = (
                  phase_error_stats['num_reads_phase_1']
                  + phase_error_stats['num_reads_phase_2']
                  - phase_error_stats['num_phase_errors']
              )
            self.writers_dict[role].write_phasing_error_stats(phase_error_stats)
      elif preserve_existing_phasing:
        for read in sample.in_memory_sam_reader.query(effective_region):  # pyrefly: ignore[missing-attribute]
          if read_info_utils.has_info(read, 'HP'):
            read_key = read.fragment_name + '/' + str(read.read_number)
            read_phases_by_sample[role][read_key] = (
                read_info_utils.get_info_int(read, 'HP', index=0)
            )
      elif reverse_haplotypes_for_region:
        for read in sample.in_memory_sam_reader.query(effective_region):  # pyrefly: ignore[missing-attribute]
          if read_info_utils.has_info(read, 'HP'):
            read_key = read.fragment_name + '/' + str(read.read_number)
            read_phase = read_info_utils.get_info_int(read, 'HP', index=0)
            if read_phase in [1, 2]:
              read_phase = 1 + (read_phase % 2)
              read_info_utils.clear_info(read, 'HP')
              read_info_utils.add_info_int(read, 'HP', read_phase)
            read_phases_by_sample[role][read_key] = read_phase
      if (
          self.options.phase_reads
          and self.options.realigner_options.diagnostics.output_root
      ):
        self.log_graph_metrics(region, sample, self.direct_phasing_cpp)

      # If methylation-aware phasing is enabled, but methylation-calling is
      # disabled, then filter out methylation ref sites from output.
      if (
          not self.options.enable_methylation_calling
          and self.options.enable_methylation_aware_phasing
      ):
        # Filter out methylated ref site indices from candidates.
        candidates[role] = candidates[role][phasing_candidate_idx]

      if padded_region is not None:
        candidates[role] = self.filter_candidates_by_region(
            candidates[role], region
        )
    return candidates, gvcfs, read_phases_by_sample, phased_candidates_count

  def get_channels(self) -> List[int]:
    # All the example would have the same list of channels.
    return self._channels_enum

  def label_candidates(
      self,
      candidates: Sequence[deep_variant_call_struct.DeepVariantCallStruct],
      region: range_struct.RangeStruct,
      denovo_regions: Optional[ranges.RangeSet],
  ) -> Iterator[
      Tuple[
          deep_variant_call_struct.DeepVariantCallStruct,
          variant_labeler.VariantLabel,
      ]
  ]:
    """Gets label information for each candidate.

    Args:
      candidates: list[DeepVariantCalls]: The list of candidate variant calls we
        want to label.
      region: A nucleus.genomics.v1.Range object specifying the region we want
        to get candidates for.
      denovo_regions: Optional[ranges.RangeSet]: The denovo regions to be used
        for labeling.

    Yields:
      Tuples of (candidate, label_variants.Label objects) for each candidate in
      candidates that could be assigned a label. Candidates that couldn't be
      labeled will not be returned.
    """
    # Set BAM filename (used for training stats).
    for candidate in candidates:
      candidate.variant.set_info('BAM_FNAME', self.options.bam_fname)

    # Convert variants to protos once because labelers expect Variant protos.
    labels = self.labeler.label_variants(
        [candidate.variant.to_proto() for candidate in candidates], region
    )

    def _sample_seed_str(s: deepvariant_pb2.SampleOptions) -> str:
      bams = ','.join(os.path.basename(f) for f in s.reads_filenames if f)
      if s.downsample_fraction_min > 0.0 or s.downsample_fraction_max > 0.0:
        return (
            f'{bams}:{s.downsample_fraction:g}:'
            f'{s.downsample_fraction_min:g}:{s.downsample_fraction_max:g}'
        )
      return f'{bams}:{s.downsample_fraction:g}'

    sample_seed = '|'.join(
        _sample_seed_str(s) for s in self.options.sample_options
    )
    downsample_rng = random.Random(
        f'{self.options.random_seed}:{region.reference_name}:'
        f'{region.start}:{region.end}:{self.options.bam_fname}:{sample_seed}'
    )
    # Remove any candidates we couldn't label, yielding candidate, label pairs.
    for candidate, label in zip(candidates, labels):
      if label.is_confident:
        # Downsample candidates if enabled.
        if (
            self.options.mode
            == deepvariant_pb2.MakeExamplesOptions.Mode.TRAINING
            and self.options.downsample_classes
        ):
          if (
              downsample_rng.random()
              > self.options.downsample_classes[label.get_class()]
          ):
            continue
        is_denovo = bool(
            denovo_regions
            and denovo_regions.variant_overlaps(candidate.variant)
        )
        label.is_denovo = is_denovo
        if label.genotype is None:
          label.genotype = [-1, -1]
        yield candidate, label


def move_to_the_next_non_exhausted_shard(
    shard_index: int, i_th_index: List[int], position_arrays: List[Any]
) -> int:
  """Returns the index of the next non-exhausted shard.

  Args:
    shard_index: int. Index of the current shard being processed.
    i_th_index: List[int]. Current position within i-th shard.
    position_arrays: List[Any]. List of arrays containing candidate positions
      for each shard.

  Returns:
    int. Index of the next shard to be processed.
  """
  i = 0
  while i < len(position_arrays):
    shard_index += 1
    if shard_index >= len(position_arrays):
      shard_index = 0
    if i_th_index[shard_index] < len(position_arrays[shard_index]):
      break
    i += 1
  return shard_index


def merge_ranges_from_files_sequential(position_arrays: List[Any]) -> List[int]:
  """Merges input arrays containing sorted candidate positions.

  positions_array contains all candidate positions for each shart. make_examples
  generates candidate positions in a round robin pattern. So, in order to merge
  all candidate positions from all shards we take candidate positions from the
  first shard, first partition, then second shard first partition and so on.
  Partitions within a shard are separated by END_OF_PARTITION special number.
  <Shard_1 candidates, partition_1>, <Shard_2 candidates, partition_1>, ...
  <Shard_N candidates, partition_1>,
  <Shard_1 candidates, partition_2>, <Shard_2 candidates, partition_2> ...
  <Shard_N candidates, partition_2>,
  ...
  <Shard_N candidates, partition_M>, <Shard_2 candidates, partition_M> ...
  <Shard_N candidates, partition_M>,

  position_arrays is a list of arrays of int32 values. Each list's item contains
  candidate positions for one shard. Candidates positions within each shard are
  not continuous. See regions_to_process() for details.

  Args:
    position_arrays: list of numpy arrays of int32 containing candidate
      positions for each shard.

  Returns:
    List[int] Sorted candidate positions with END_OF_REGION separators.
  """
  candidate_positions_sorted = []
  i_th_index = [0] * len(position_arrays)
  shard_index = 0
  num_arrays_left = len(position_arrays)
  # Iterate until all shards are consumed
  # Add sorted items until -1 is reached. -1 is added as well.
  while num_arrays_left > 0:
    items_added = 0
    # Iterate over positions in one shard.
    while i_th_index[shard_index] < len(position_arrays[shard_index]):
      # Once END_OF_PARTITION is reached we need to move to the next shard.
      if (
          position_arrays[shard_index][i_th_index[shard_index]]
          == END_OF_PARTITION
      ):
        i_th_index[shard_index] += 1
        # If END_OF_REGION is encountered we need to move to the next shard.
        if (
            i_th_index[shard_index] < len(position_arrays[shard_index])
            and position_arrays[shard_index][i_th_index[shard_index]]
            == END_OF_REGION
        ):
          candidate_positions_sorted.append(END_OF_REGION)
          i_th_index[shard_index] += 1
        # Move to the next shard.
        break
      else:
        # Assert that items are sorted
        if candidate_positions_sorted:
          assert (
              position_arrays[shard_index][i_th_index[shard_index]]
              > candidate_positions_sorted[-1]
          )
        candidate_positions_sorted.append(
            position_arrays[shard_index][i_th_index[shard_index]]
        )
        i_th_index[shard_index] += 1
        items_added += 1

    # If all items of the shard are consumed then remove the shard from
    # processing.
    if i_th_index[shard_index] == len(position_arrays[shard_index]):
      num_arrays_left -= 1
    # Move to the next shard
    shard_index = move_to_the_next_non_exhausted_shard(
        shard_index, i_th_index, position_arrays
    )

  logging.info(
      'Total number of candidates: %d', len(candidate_positions_sorted)
  )
  return candidate_positions_sorted


def load_candidate_positions(candidate_path: Any) -> List[int]:
  """Load candidate positions from input file(s)."""
  paths = sharded_file_utils.maybe_generate_sharded_filenames(candidate_path)
  positions = []
  for file_path in paths:
    try:
      with epath.Path(file_path).open('rb') as my_file:
        positions.append(np.frombuffer(my_file.read(), dtype=np.int32))
    except IOError:
      continue
  return merge_ranges_from_files_sequential(positions)


def processing_regions_from_options(
    options: deepvariant_pb2.MakeExamplesOptions,
) -> Tuple[List[range_struct.RangeStruct], Optional[ranges.RangeSet]]:
  """Computes the calling regions from our options.

  This function does all of the work needed to read our input files and region
  specifications to determine the list of regions we should generate examples
  over. It also computes the confident regions needed to label variants.

  Args:
    options: deepvariant.MakeExamplesOptions proto containing information about
      our input data sources.

  Raises:
    ValueError: if the regions to call is empty.

  Returns:
    A tuple of two values, (regions, calling_regions).
    regions: a list of nucleus.genomics.v1.Range protos of the regions we should
    process.
    calling_regions: a RangeSet containing the calling regions calculated from
    intersection of input regions, confident regions and regions to exclude.
  """
  # Load candidate_positions if the flag is set. Partitioning logic will depend
  # on whether candidate_positions is set.
  candidate_positions = None
  mode_candidate_sweep = deepvariant_pb2.MakeExamplesOptions.CANDIDATE_SWEEP
  main_sample_options = options.sample_options[options.main_sample_index]
  if (
      options.mode != mode_candidate_sweep
      and main_sample_options.candidate_positions
  ):
    candidate_positions = load_candidate_positions(
        main_sample_options.candidate_positions
    )

  ref_contigs = fasta.IndexedFastaReader(
      options.reference_filename
  ).header.contigs

  ref_n_regions = None
  if options.discard_non_dna_regions and not options.calling_regions:
    ref_n_regions = find_ref_n_regions(
        fasta.IndexedFastaReader(options.reference_filename), MIN_NON_DNA_REGION
    )

  # Add in confident regions and vcf_contigs if in training mode.
  vcf_contigs = None
  if in_training_mode(options):
    vcf_contigs = vcf.VcfReader(options.truth_variants_filename).header.contigs  # pyrefly: ignore[missing-attribute]
    if all([x.n_bases == 0 for x in vcf_contigs]):
      logging.info(
          (
              '%s header does not contain contig lengths. Will skip contig '
              'consistency checking for this file.'
          ),
          options.truth_variants_filename,
      )
      vcf_contigs = None

  main_sample = options.sample_options[options.main_sample_index]
  all_sam_contigs = [
      list(sam.parse_sam_header(reads_file).contigs)
      for reads_file in main_sample.reads_filenames
  ]
  sam_contigs = common_contigs(only_true(*all_sam_contigs))

  contigs = _ensure_consistent_contigs(
      ref_contigs,
      sam_contigs,
      vcf_contigs,
      options.exclude_contigs,
      options.min_shared_contigs_basepairs,
  )
  logging_with_options(
      options, 'Common contigs are %s' % [c.name for c in contigs]
  )
  calling_regions = calling_regions_utils.build_calling_regions(
      ref_contigs,
      options.calling_regions,
      options.exclude_calling_regions,
      ref_n_regions,
  )
  if not calling_regions:
    raise ValueError(
        'The regions to call is empty. Check your --regions and '
        '--exclude_regions flags to make sure they are not '
        'resulting in set of empty region to process. This also '
        'happens if you use "chr20" for a BAM where contig names '
        'don\'t have "chr"s (or vice versa).'
    )

  confident_regions = None
  if (
      options.intersect_calling_regions_with_confident_regions
      and options.confident_regions_filename
  ):
    # Pass calling_regions to bound BED reading to relevant intervals when
    # a tabix index is available.
    confident_regions = read_confident_regions(options, calling_regions)
    if confident_regions is not None:
      # Short-circuit overlap check: verify at least one calling region
      # overlaps a confident interval without constructing a full RangeSet
      # intersection.
      has_overlap = any(
          confident_regions.overlaps_range(r.reference_name, r.start, r.end)
          for r in calling_regions
      )
      if not has_overlap:
        raise ValueError(
            'The intersection between calling regions and confident regions is'
            ' empty. Check that --confident_regions'
            f' ({options.confident_regions_filename}) overlaps with the'
            ' specified --regions / reference contigs.'
        )
  # Enable round-robin sampling only when writing to standard tfrecord files.
  round_robin_sampling = (
      'tfrecord' in options.examples_filename.lower()
      and not options.examples_filename.endswith('.fd3')
  )
  regions = regions_to_process(
      contigs=contigs,
      partition_size=options.allele_counter_options.partition_size,
      calling_regions=calling_regions,
      task_id=options.task_id,
      num_shards=options.num_shards,
      candidates=candidate_positions,
      round_robin_sampling=round_robin_sampling,
  )

  region_list = list(regions)

  if confident_regions is not None:
    region_list = filter_regions_by_confident_regions(
        region_list, confident_regions
    )

  # When using VcfCandidateImporter, it is safe to skip regions without
  # candidates as long as gVCF output is not needed. There is a tradeoff
  # though because it takes time to read the VCF, which is only worth it if
  # there are enough regions.
  if main_sample.proposed_variants_filename and not gvcf_output_enabled(
      options
  ):
    logging_with_options(
        options,
        (
            'Reading VCF to skip processing some regions without '
            'variants in the --proposed_variants VCF.'
        ),
    )
    before = time.time()
    variant_positions = fetch_vcf_positions(
        [
            sample_option.proposed_variants_filename
            for sample_option in options.sample_options
        ],
        contigs,
        calling_regions,
    )
    filtered_regions = filter_regions_by_vcf(region_list, variant_positions)
    time_elapsed = time.time() - before
    logging_with_options(
        options,
        'Filtering regions took {} seconds and reduced the number of '
        'regions to process from {} to {} regions containing variants '
        'from the supplied VCF of proposed variants.'.format(
            trim_runtime(time_elapsed), len(region_list), len(filtered_regions)
        ),
    )
    region_list, calling_regions = filtered_regions, None

  if (
      options.shuffle_training_regions
      and round_robin_sampling
      and in_training_mode(options)
  ):
    # Process this task's partitions in a random (but reproducible) order so
    # its output shard is not sorted by genomic position.
    random.Random(f'{options.random_seed}:{options.task_id}').shuffle(
        region_list
    )
    logging_with_options(
        options, 'Shuffled the order of %d regions.' % len(region_list)
    )
  return region_list, calling_regions


def make_examples_runner(options: deepvariant_pb2.MakeExamplesOptions):
  """Runs examples creation stage of deepvariant."""
  resource_monitor = resources.ResourceMonitor().start()
  before_initializing_inputs = time.time()

  logging_with_options(options, 'Preparing inputs')
  (
      regions,
      calling_regions,
  ) = processing_regions_from_options(options)
  main_sample = options.sample_options[options.main_sample_index]
  mode_candidate_sweep = deepvariant_pb2.MakeExamplesOptions.CANDIDATE_SWEEP
  candidates_writer = None
  if options.mode == mode_candidate_sweep and main_sample.candidate_positions:
    _, candidate_positions_filename = sharded_file_utils.resolve_filespecs(
        options.task_id, main_sample.candidate_positions
    )
    candidates_writer = (
        epath.Path(candidate_positions_filename).open('wb').__enter__()
    )

  # Create a processor to create candidates and examples for each region.
  # Replace path in calling regions with the actual calling regions.
  calling_regions = list(calling_regions) if calling_regions else None
  region_processor = RegionProcessor(options, calling_regions)
  region_processor.initialize()

  if options.candidates_filename:
    logging_with_options(
        options, 'Writing candidates to %s' % options.candidates_filename
    )
  if options.gvcf_filename:
    logging_with_options(
        options, 'Writing gvcf records to %s' % options.gvcf_filename
    )

  last_reported = 0

  writers_dict = {}
  samples_that_need_writers = [
      sample
      for sample in region_processor.samples
      if not sample.options.skip_output_generation
  ]
  if not samples_that_need_writers:
    raise ValueError(
        'At least one sample should have skip_output_generation=False.'
    )

  if in_training_mode(options) or len(samples_that_need_writers) == 1:
    writers_dict[options.sample_role_to_train] = OutputsWriter(
        options, suffix=None
    )
  else:
    for sample in samples_that_need_writers:
      if sample.sam_readers is not None:
        writers_dict[sample.options.role] = OutputsWriter(
            options, suffix=sample.options.role
        )
  region_processor.writers_dict = writers_dict
  example_filenames = {
      role: writers_dict[role].examples_filename
      for role in writers_dict
      if writers_dict[role].examples_filename
  }
  region_processor.make_examples_native = (
      make_examples_native_module.ExamplesGenerator(options, example_filenames)
  )

  example_files = [
      writer.examples_filename
      for writer in writers_dict.values()
      if writer.examples_filename
  ]
  if example_files:
    logging_with_options(
        options,
        'Writing examples to %s' % ', '.join(example_files),
    )

  logging_with_options(
      options,
      'Overhead for preparing inputs: %d seconds'
      % (time.time() - before_initializing_inputs),
  )

  running_timer = timer.TimerStart()
  # Ideally this would use dv_constants.NUM_CLASSES, which requires generalizing
  # deepvariant_pb2.MakeExamplesStats to use an array for the class counts.
  n_stats = deepvariant_pb2.CandidateMetrics()
  n_cnn_stats = deepvariant_pb2.MakeExamplesStats()
  n_small_model_stats = deepvariant_pb2.MakeExamplesStats()
  cnn_stats_by_contig = collections.defaultdict(
      deepvariant_pb2.MakeExamplesStats
  )
  small_model_stats_by_contig = collections.defaultdict(
      deepvariant_pb2.MakeExamplesStats
  )
  example_shape = None
  region_n = 0
  # Get all denovo regions
  denovo_regions = read_denovo_regions(options.denovo_regions_filename)
  for region in regions:
    region_n += 1
    if options.output_debug_info:
      logging_with_options(
          options,
          'Processing %s:%d-%d'
          % (region.reference_name, region.start, region.end),
      )

    if options.mode == mode_candidate_sweep and candidates_writer:
      candidates_in_region = list(
          region_processor.find_candidate_positions(region)
      )
      candidates_writer.write(
          np.array(candidates_in_region, dtype=np.int32).tobytes()
      )
      # Here we mark the end of the calling region
      for cr in calling_regions:  # pyrefly: ignore[not-iterable]
        if cr.reference_name == region.reference_name and cr.end == region.end:
          candidates_writer.write(
              np.array([END_OF_REGION], dtype=np.int32).tobytes()
          )
      continue

    (
        candidates_by_sample,
        gvcfs_by_sample,
        runtimes,
        read_phases_by_sample,
        phased_candidates_count,
    ) = region_processor.process(region, n_stats, region_n)
    for sample_read_phases in read_phases_by_sample.values():
      for phase in sample_read_phases.values():
        if phase == 1:
          n_cnn_stats.num_reads_hp1 += 1
        if phase == 2:
          n_cnn_stats.num_reads_hp2 += 1
        if phase == 0:
          n_cnn_stats.num_reads_unphased += 1
    for sample in samples_that_need_writers:
      role = sample.options.role
      if role not in candidates_by_sample:
        continue
      if in_training_mode(options) and options.sample_role_to_train != role:
        continue
      if sample.options.skip_output_generation:
        continue
      writer = writers_dict[role]

      labeled_candidates = []
      if in_training_mode(options):
        labeled_candidates = list(
            region_processor.label_candidates(
                candidates_by_sample[role], region, denovo_regions
            )
        )

      region_cnn_stats = deepvariant_pb2.MakeExamplesStats()
      region_small_model_stats = deepvariant_pb2.MakeExamplesStats()
      if options.write_small_model_examples:
        region_processor.write_small_model_examples_in_region(
            labeled_candidates,
            read_phases_by_sample[role],
            sample,
            writer,
            region_small_model_stats,
            runtimes,
        )

      candidates_for_pileup_images = candidates_by_sample[role]
      if options.call_small_model_examples:
        candidates_not_called_by_small_model, num_calls = (
            region_processor.call_small_model_examples_in_region(
                candidates_by_sample[role],
                read_phases_by_sample[role],
                sample,
                writer,
                region_small_model_stats,
                runtimes,
            )
        )
        region_small_model_stats.num_small_model_calls += num_calls
        candidates_for_pileup_images = candidates_not_called_by_small_model

      should_write_examples = bool(options.examples_filename) and (
          not options.skip_pileup_image_generation
          or options.skip_image_data_for_oracle_analysis
      )
      has_candidates_to_write = (
          len(labeled_candidates) > 0
          if in_training_mode(options)
          else len(candidates_for_pileup_images) > 0
      )
      if should_write_examples and has_candidates_to_write:
        region_example_shape = region_processor.writes_examples_in_region(
            candidates_for_pileup_images,
            sample.options.order,  # pyrefly: ignore[bad-argument-type]
            region_cnn_stats,
            runtimes,
            role,
            labeled_candidates,
        )
        if example_shape is None and region_example_shape is not None:
          example_shape = region_example_shape
      for total, by_contig, region_stats in (
          (n_cnn_stats, cnn_stats_by_contig, region_cnn_stats),
          (
              n_small_model_stats,
              small_model_stats_by_contig,
              region_small_model_stats,
          ),
      ):
        _accumulate_make_examples_stats(total, region_stats)
        if region_stats.ByteSize():  # Any nonzero count.
          _accumulate_make_examples_stats(
              by_contig[region.reference_name], region_stats
          )
      gvcfs = gvcfs_by_sample[role]

      n_stats.n_candidates += len(candidates_by_sample[role])
      n_stats.n_regions += 1
      n_stats.n_phased_candidates += phased_candidates_count

      before_write_outputs = time.time()
      writer.write_candidates(*candidates_by_sample[role])

      if options.candidates_tsv:
        if in_training_mode(options):
          for candidate, label in labeled_candidates:
            writer.write_candidate_tsv(candidate, label)
        else:
          for candidate in candidates_by_sample[role]:
            writer.write_candidate_tsv(candidate)

      # If we have any gvcf records, write them out. This also serves to
      # protect us from trying to write to the gvcfs output of writer when gvcf
      # generation is turned off. In that case, gvcfs will always be empty and
      # we'll never execute the write.
      if gvcfs:
        writer.write_gvcfs(*gvcfs)

      if options.runtime_by_region:
        runtimes['write outputs'] = runtimes.get('write outputs', 0) + (
            trim_runtime(time.time() - before_write_outputs)
        )
        runtimes['region'] = ranges.to_literal(region)

      # Output timing for every N candidates.
      if (
          int(n_stats.n_candidates / options.logging_every_n_candidates)
          > last_reported
          or n_stats.n_regions == 1
      ):
        last_reported = int(
            n_stats.n_candidates / options.logging_every_n_candidates
        )
        logging_with_options(
            options,
            '%s candidates (%s examples) [%0.2fs elapsed]'
            % (
                n_stats.n_candidates,
                n_cnn_stats.num_examples + n_small_model_stats.num_examples,
                running_timer.Stop(),
            ),
        )
        running_timer = timer.TimerStart()
    if options.runtime_by_region:
      # Runtimes are for all samples, so write this only once.
      writers_dict[options.sample_role_to_train].write_runtime(
          stats_dict=runtimes
      )

  for writer in writers_dict.values():
    writer.close_all()
  if options.mode == mode_candidate_sweep and candidates_writer:
    candidates_writer.close()

  is_streaming_to_fd3 = (
      options.examples_filename and options.examples_filename.endswith('.fd3')
  )

  # Construct and then write out our MakeExamplesRunInfo proto.
  if options.run_info_filename:
    run_info = deepvariant_pb2.MakeExamplesRunInfo(
        options=options,
        resource_metrics=resource_monitor.metrics(),
        cnn_stats=n_cnn_stats,
        small_model_stats=n_small_model_stats,
        candidate_metrics=n_stats,
    )
    for contig, stats in cnn_stats_by_contig.items():
      run_info.cnn_stats_by_contig[contig].CopyFrom(stats)
    for contig, stats in small_model_stats_by_contig.items():
      run_info.small_model_stats_by_contig[contig].CopyFrom(stats)
    if in_training_mode(options):
      if (
          region_processor.labeler is not None
          and region_processor.labeler.metrics is not None
      ):
        run_info.labeling_metrics.CopyFrom(region_processor.labeler.metrics)
      else:
        logging.warning(
            (
                'Labeling metrics requested but the selected labeling '
                'algorithm %s does not collect metrics; skipping.'
            ),
            options.labeler_algorithm,
        )
    if is_streaming_to_fd3:
      logging_with_options(
          options, 'Streaming MakeExamplesRunInfo via fd3 wrapped in Example'
      )
      bam_fname = 'UNKNOWN'
      for sample in samples_that_need_writers:
        if sample.options.role == options.sample_role_to_train:
          bam_fname = '+'.join(
              os.path.basename(f) for f in sample.options.reads_filenames
          )

      RawFd3Writer.stream_metadata({
          'make_examples_run_info/encoded': run_info.SerializeToString(),
          'bam_fname/encoded': bam_fname.encode('utf-8'),
      })
    else:
      logging_with_options(
          options,
          'Writing MakeExamplesRunInfo to %s' % options.run_info_filename,
      )
      write_make_examples_run_info(run_info, path=options.run_info_filename)

  # Write to .example_info file. Here we use the examples_filename as prefix.
  # If the examples_filename is sharded, we only write to the first shard.
  # Currently, even in multi-sample scenario, the suffix is not used here
  # because currently all the multiple-sample output will have the same shape
  # and list of channels.
  example_info_filename = None
  if options.examples_filename:
    example_info_filename = dv_utils.get_example_info_json_filename(
        options.examples_filename, options.task_id
    )
  example_channels = region_processor.get_channels()
  if example_shape is None:
    example_shape = get_example_shape(options)
  example_info_dict = {
      'version': dv_vcf_constants.DEEP_VARIANT_VERSION,
      'shape': example_shape,
      'channels': example_channels,
  }

  if is_streaming_to_fd3:
    logging_with_options(
        options, 'Streaming example_info.json via fd3 wrapped in Example'
    )
    RawFd3Writer.stream_metadata({
        'example_info_json/encoded': (
            json.dumps(example_info_dict).encode('utf-8')
        ),
    })
  elif example_info_filename is not None:
    logging_with_options(
        options, 'Writing example info to %s' % example_info_filename
    )
    logging.info('example_shape = %s', str(example_shape))
    logging.info('example_channels = %s', str(example_channels))
    with epath.Path(example_info_filename).open('w') as fout:
      json.dump(example_info_dict, fout)

  # Write small model example JSON.
  if options.write_small_model_examples and options.task_id == 0:
    for sample in samples_that_need_writers:
      if sample.small_model_example_factory is None:
        continue
      writer = writers_dict[sample.options.role]
      small_model_json.write_model_info_from_model_features(
          writer.small_model_examples_filename,
          model_features=sample.small_model_example_factory.model_features,
      )

  region_processor.make_examples_native.signal_shard_finished()
  log_summary_stats(options, n_stats, n_cnn_stats, n_small_model_stats)


def get_model_example_info_json_path(
    checkpoint: str, checkpoint_json: Optional[str] = None
) -> str:
  """Returns the path to the example_info.json file for the given checkpoint path."""
  if checkpoint_json:
    return checkpoint_json

  # --checkpoint flag may contain the path to saved model or a checkpoint.
  # Example: --checkpoint=/some/path/to/saved_model/
  # Example: --checkpoint=/some/path/to/checkpoint/model.ckpt
  # The algorithm of calculating the path to example_info.json should
  # handle all previous releases, both ckpt and saved model cases.
  # We assume that the name is example_info.json if checkpoint flag points
  # to a saved model.
  # File name may vary if checkpoint is set with cktp path.
  # If checkpoint is a directory containing saved_model.pb then it is a
  # saved model.
  if gfile.Exists(f'{checkpoint}/saved_model.pb'):
    model_example_info_json = f'{checkpoint}/model.example_info.json'
    example_info_json = f'{checkpoint}/example_info.json'
  else:
    # checkpoint is a ckpt path. We need to strip the last part of the path
    # to get the directory. Inside, we need to find the file which ends
    # with example_info.json.
    model_dir = os.path.dirname(checkpoint)
    # We expect the json file to be in the same directory as the checkpoint.
    model_example_info_json = f'{model_dir}/model.example_info.json'
    example_info_json = f'{model_dir}/example_info.json'
  if gfile.Exists(model_example_info_json):
    return model_example_info_json

  if gfile.Exists(example_info_json):
    logging.warning(
        'model.example_info.json not found in %s. Fallback to an'
        ' example_info.json file in the same directory.',
        checkpoint,
    )
    return example_info_json

  raise ValueError(
      f'model.example_info.json not found in {checkpoint}. Please'
      ' check the checkpoint path.'
  )


def apply_flags_for_calling(flags_obj: flags.FlagValues):
  """Read flags for calling from the model.example_info.json file and apply them to the flag values object.

  Flag values are resolved in the following order:
  1. Command Line: User-provided flags take the highest priority.
  2. model.example_info.json: Flags defined in the example_info.json
     file are applied next.
  3. Default Values: If a flag is not specified elsewhere,
     its default value is used.

  This function will also check that the partition_size and
  max_reads_per_partition flags are both set or not set at all.

  Args:
    flags_obj: The flag values object.
  """
  example_info_filename: Optional[str] = None

  if in_calling_mode_from_flag(flags_obj.mode):
    if flags_obj.checkpoint:
      # If --checkpoint is set, resolve example_info.json from the checkpoint
      # directory, with --checkpoint_json as an optional override.
      try:
        example_info_filename = get_model_example_info_json_path(
            flags_obj.checkpoint, flags_obj.checkpoint_json
        )
      except ValueError as e:
        logging.exception(
            'Error: Failed to get model.example_info.json path: %s', e
        )
    elif flags_obj.checkpoint_json:
      # If --checkpoint_json is set without --checkpoint, use it directly.
      example_info_filename = flags_obj.checkpoint_json
      if not gfile.Exists(example_info_filename):  # pyrefly: ignore[bad-argument-type]
        raise ValueError(
            f'--checkpoint_json is set to {example_info_filename} but the'
            ' file does not exist. Please check the path.'
        )

  logging.info('model.example_info filename: %s', example_info_filename)

  flags_map = {}
  if example_info_filename is not None:
    logging.info('Reading flags_for_calling from %s', example_info_filename)

    try:
      with epath.Path(example_info_filename).open('r') as fin:
        flags_map = json.load(fin)['flags_for_calling']
    except IOError:
      logging.info(
          'Example info file not found. Options will only be set that have been'
          ' passed in directly.'
      )
    except KeyError:
      logging.info(
          'No options are set from the `model.example_info.json` file because'
          " the 'flags_for_calling' section is missing."
      )

  if flags_map:
    logging.info(
        'Flags for calling:\n%s',
        '\n'.join([f'{k}: {v}' for k, v in flags_map.items()]),
    )

  for flag_name in flags_map:
    if flag_name not in flags_obj:
      logging.error(
          'Error: Flag "%s" is not defined as an application flag.', flag_name
      )
      sys.exit(1)

    flag = flags_obj[flag_name]
    if flag.present:
      logging.warning(
          'Flag %s is specified in model.example_info.json [%s] but overridden'
          ' by command line with value [%s]',
          flag_name,
          flags_map[flag_name],
          flag.value,
      )
      continue

    flag.value = flags_map[flag_name]

  if (
      flags_obj['partition_size'].present
      != flags_obj['max_reads_per_partition'].present
  ):
    raise ValueError(
        'Both --partition_size and --max_reads_per_partition must be set '
        'together, or not at all.'
    )


def calculate_pileup_image_height(
    options: deepvariant_pb2.MakeExamplesOptions,
) -> int:
  """Calculates the height of the pileup image from options."""
  pileup_image_height = 0
  global_alt_aligned_pileup = options.pic_options.alt_aligned_pileup
  for sample_options in options.sample_options:
    sample_alt_aligned_pileup = (
        sample_options.alt_aligned_pileup or global_alt_aligned_pileup
    )
    if sample_alt_aligned_pileup == 'rows':
      num_rows_for_sample = 3
    elif sample_alt_aligned_pileup == 'single_row':
      num_rows_for_sample = 2
    else:
      num_rows_for_sample = 1

    pileup_height = sample_options.pileup_height
    if pileup_height == 0:
      pileup_height = options.pic_options.height
    pileup_image_height += pileup_height * num_rows_for_sample
  return pileup_image_height


def get_example_shape(
    options: deepvariant_pb2.MakeExamplesOptions,
) -> list[int]:
  """Returns the [height, width, depth] shape of examples from options."""
  return [
      calculate_pileup_image_height(options),
      options.pic_options.width,
      len(options.pic_options.channels),
  ]
