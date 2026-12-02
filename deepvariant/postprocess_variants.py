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
"""Postprocess output from call_variants to produce a VCF file."""

# TODO: Add type annotations to this module
import collections
from collections.abc import Callable, Iterable, Iterator, Sequence
import concurrent.futures
import contextlib
import functools
import itertools
import json
from multiprocessing import context as mp_context
import os
import resource
import struct
import tempfile
import time
import types

from absl import flags
from absl import logging
from google.protobuf import json_format
import numpy as np
import pysam
import tensorflow as tf

from deepvariant import calling_regions_utils
from deepvariant import dv_constants
from deepvariant import dv_utils
from deepvariant import dv_vcf_constants
from deepvariant import haplotypes
from deepvariant import logging_level
from deepvariant.protos import deepvariant_pb2
from deepvariant.python import merge_phased_reads as merge_phased_reads_lib
from deepvariant.python import postprocess_variants as postprocess_variants_lib
from deepvariant.small_model import inference as small_model_inference
from absl import app
import multiprocessing
from third_party.nucleus.io import sharded_file_utils
from third_party.nucleus.io import tabix
from third_party.nucleus.io import tfrecord
from third_party.nucleus.io import vcf
from third_party.nucleus.io.python import merge_variants
from third_party.nucleus.io.python import range_struct
from third_party.nucleus.io.python import vcf_concat
from third_party.nucleus.protos import reference_pb2
from third_party.nucleus.protos import variants_pb2
from third_party.nucleus.util import errors
from third_party.nucleus.util import genomics_math
from third_party.nucleus.util import proto_utils
from third_party.nucleus.util import ranges
from third_party.nucleus.util import struct_utils
from third_party.nucleus.util import variant_utils
from third_party.nucleus.util import variantcall_utils


_INFILE = flags.DEFINE_string(
    'infile',
    None,
    (
        'Required. Path(s) to CallVariantOutput protos in TFRecord format to '
        'postprocess. These should be the complete set of outputs for '
        'call_variants.py.'
    ),
)
_OUTFILE = flags.DEFINE_string(
    'outfile',
    None,
    (
        'Required. Destination path where we will write output variant calls in'
        ' VCF format.'
    ),
)
_REF = flags.DEFINE_string(
    'ref',
    None,
    (
        'Required. Genome reference in FAI-indexed FASTA format. Used to'
        ' determine the sort order for the emitted variants and the VCF header.'
    ),
)
_SMALL_MODEL_CVO_RECORDS = flags.DEFINE_string(
    'small_model_cvo_records',
    None,
    (
        'Optional. Path(s) to CallVariantOutput protos in TFRecord format that'
        ' were called by the small model to include in postprocess .'
    ),
)
_QUAL_FILTER = flags.DEFINE_float(
    'qual_filter',
    1.0,
    'Any variant with QUAL < qual_filter will be filtered in the VCF file.',
)
_CNN_HOMREF_CALL_MIN_GQ = flags.DEFINE_float(
    'cnn_homref_call_min_gq',
    20.0,
    (
        'All CNN RefCalls whose GQ is less than this value will have ./.'
        ' genotype instead of 0/0.'
    ),
)
_MULT_ALLELIC_QUAL_FILTER = flags.DEFINE_float(
    'multi_allelic_qual_filter',
    1.0,
    'The qual value below which to filter multi-allelic variants.',
)
_NONVARIANT_SITE_TFRECORD_PATH = flags.DEFINE_string(
    'nonvariant_site_tfrecord_path',
    None,
    (
        'Optional. Path(s) to the non-variant sites protos in TFRecord format'
        ' to convert to gVCF file. This should be the complete set of outputs'
        ' from the --gvcf flag of make_examples.py.'
    ),
)
_PHASED_READS_INPUT_PATH = flags.DEFINE_string(
    'phased_reads_input_path',
    None,
    (
        'Optional. Path to a TSV file containing phased read information, '
        'typically an output of the make_examples step. This information '
        'will be used to extend phase blocks in the output VCF.'
    ),
)
_CHECKPOINT_JSON = flags.DEFINE_string(
    'checkpoint_json',
    None,
    'Optional. Path to the json file containing the flags for postprocessing.',
)
_PHASED_READS_SWITCHES_OUTPUT_PATH = flags.DEFINE_string(
    'phased_reads_switches_output_path',
    None,
    (
        'Optional. Path to a TSV file where switches information '
        'will be written during postprocessing. If not set, '
        'a unique temporary path is generated automatically.'
    ),
)
_PHASED_READS_CORRECTED_OUTPUT_PATH = flags.DEFINE_string(
    'phased_reads_corrected_output_path',
    None,
    (
        'Optional. Path to a TSV file where corrected phased read information '
        'will be written during postprocessing. If not set, no corrected reads '
        'file is produced.'
    ),
)
_GVCF_OUTFILE = flags.DEFINE_string(
    'gvcf_outfile',
    None,
    'Optional. Destination path where we will write the Genomic VCF output.',
)
_GROUP_VARIANTS = flags.DEFINE_boolean(
    'group_variants',
    True,
    (
        'If using vcf_candidate_importer and multi-allelic '
        'sites are split across multiple lines in VCF, set to False so that '
        'variants are not grouped when transforming CallVariantsOutput to '
        'Variants.'
    ),
)
_SAMPLE_NAME = flags.DEFINE_string(
    'sample_name',
    None,
    (
        'Optional. If set, this will only be used if the sample name cannot be '
        'determined from the CallVariantsOutput or non-variant sites protos.'
    ),
)
_MULTIALLELIC_MODE = flags.DEFINE_enum(
    'multiallelic_mode',
    'product',
    ['min', 'product'],
    'The fusion rule for merging probabilities in multiallelic calling.',
)
_DEBUG_OUTPUT_ALL_CANDIDATES = flags.DEFINE_enum(
    'debug_output_all_candidates',
    None,
    ['ALT', 'INFO'],
    (
        'Outputs all candidates considered by DeepVariant as additional ALT'
        ' alleles  or as an INFO field. For ALT, filtered candidates are'
        ' assigned a GL=0 and added as ALTs alleles, but do not appear in any'
        ' sample genotypes. This flag is useful for debugging purposes.'
    ),
)
_ONLY_KEEP_PASS = flags.DEFINE_boolean(
    'only_keep_pass', False, 'If True, only keep PASS calls.'
)
_HAPLOID_CONTIGS = flags.DEFINE_string(
    'haploid_contigs',
    None,
    (
        'Optional list of non autosomal chromosomes. For all listed chromosomes'
        'HET probabilities are not considered. The list can be either comma '
        'or space-separated.'
    ),
)
_CPUS = flags.DEFINE_integer(
    'cpus',
    multiprocessing.cpu_count(),
    'Number of worker processes to use. Set --cpus < 2 to disable parallel'
    ' processing.',
    short_name='j',
    required=False,
)
_NUM_PARTITIONS = flags.DEFINE_integer(
    'num_partitions',
    0,
    'Number of partitions to use for parallel or sequential processing. When'
    ' --cpus > 1, at least 2 * --cpus partitions are used (smaller values are'
    ' raised to that). Set a larger --num_partitions to trade runtime for'
    ' lower memory usage. Set --num_partitions < 2 and --cpus < 2 to disable'
    ' partitioning.',
    required=False,
)
_TEMP_DIR = flags.DEFINE_string(
    'temp_dir',
    None,
    (
        'Optional. Local directory to use for temporary partition and bucket'
        ' files during postprocessing. Defaults to the system temporary'
        ' directory (e.g., TMPDIR).'
    ),
)
_PAR_REGIONS = flags.DEFINE_string(
    'par_regions_bed',
    None,
    (
        'Optional BED file containing Human Pseudoautosomal Region (PAR) '
        'regions.'
        'Variants within this region are unaffected by genotype reallocation '
        'applied on regions supplied by --haploid_contigs flag.'
    ),
)
_REGIONS = flags.DEFINE_string(
    'regions',
    '',
    (
        'Optional. Space-separated list of regions we want to process. Elements'
        ' can be region literals (e.g., chr20:10-20) or paths to BED/BEDPE'
        ' files. This should match the flag passed to make_examples.py.'
    ),
)
_PROCESS_SOMATIC = flags.DEFINE_boolean(
    'process_somatic',
    False,
    'Optional. If specified the input is treated as somatic.',
)
_PON_FILTERING = flags.DEFINE_string(
    'pon_filtering',
    None,
    (
        'Optional. Only used if --process_somatic is true. '
        'A VCF file with Panel of Normals (PON) data.'
        'If set, the output VCF will be filtered: any variants that appear in '
        'PON will be marked with a PON filter, and PASS filter value will be '
        'removed.'
    ),
)
_PON_MIN_AF = flags.DEFINE_float(
    'pon_min_af',
    1e-4,
    (
        'Optional. Only used if --process_somatic is true and --pon_filtering'
        ' is set. Minimum allele frequency (INFO/AF) in the PON VCF required to'
        ' mark a matching variant with the PON filter. PON records without an'
        ' INFO/AF field (such as sites-only PON VCFs) are always filtered'
        ' regardless of this threshold. Set to 0.0 to filter all variants in'
        ' the PON.'
    ),
    lower_bound=0.0,
    upper_bound=1.0,
)
_RESCUED_MIN_VAF = flags.DEFINE_float(
    'rescued_min_vaf',
    0.0,
    (
        'Only used if --process_somatic is true. Minimum tumor VAF to rescue a'
        ' (near-)tandem duplication insertion as potentially somatic. Set to 0'
        ' to disable rescue. When enabled, (near-)tandem duplication insertions'
        ' (labeled IS_TANDEM_DUP or IS_NEAR_TANDEM_DUP by make_examples) with'
        ' tumor VAF >= this threshold and zero normal alt allele depth (NAD alt'
        ' = 0) will be assigned the RESCUED filter regardless of their original'
        ' filter (RefCall, GERMLINE, LowQual, PASS, or NoCall). Short'
        ' insertions (< 5bp for exact tandem dups, <= 10bp for near-tandem'
        ' dups) are excluded as they are typically homopolymer or STR'
        ' expansions. This is an experimental feature. Current use case is for'
        ' DeepSomatic Hybrid (PacBio Tumor and Illumina Normal) model.'
    ),
)
_SOMATIC_MIN_PROB_RATIO = flags.DEFINE_float(
    'somatic_min_prob_ratio',
    None,
    (
        'Optional. Only used if --process_somatic is true. When set, a'
        ' biallelic call whose most likely class is germline (0/1) is called'
        ' somatic (1/1) instead if P(somatic) / (P(germline) + P(somatic)) >='
        ' this value. Values below 0.5 favor somatic calls over the GERMLINE'
        ' filter, trading germline false positives for somatic recall.'
        ' Intended for tumor-only calling of samples known to be high purity'
        ' (e.g. >= ~80%), where clonal somatic variants have germline-like'
        ' VAFs; ~0.3 is a reasonable starting point. It reduces accuracy on'
        ' lower-purity samples, so leave it unset unless purity is known to'
        ' be high. Multi-allelic sites are unaffected. Unset (default) keeps'
        ' the argmax genotype.'
    ),
    lower_bound=0.0,
    upper_bound=1.0,
)
_RESOLVE_CALL_VARIANTS_OUTPUTS_BY_MODEL = flags.DEFINE_bool(
    'resolve_call_variants_outputs_by_model',
    False,
    '[Experimental] If true, postprocess_variants expects 2 CVO records for'
    ' each example, one from each model. One of the CVO record is chosen based'
    ' on the value of the `--small_model_gq_threshold` flag. This mirrors the'
    ' same behavior that normally happens in `make_examples` during inference.'
    ' The purpose is to explore the joint accuracy of the two'
    ' models as a function of GQ thresholds.',
)
_SMALL_MODEL_GQ_THRESHOLD = flags.DEFINE_integer(
    'small_model_gq_threshold',
    -1,
    '[Experimental] The GQ threshold for accepting classifications from the'
    ' small model. Used when `--resolve_call_variants_outputs_by_model` is'
    ' true.',
)

# Some format fields are indexed by alt allele, such as AD (depth by allele).
# These need to be cleaned up if we remove any alt alleles. Any info field
# listed here will be have its values cleaned up if we've removed any alt
# alleles.
# Each tuple contains: field name, ref_is_zero.
_ALT_ALLELE_INDEXED_FORMAT_FIELDS = dv_utils.ALT_ALLELE_INDEXED_FORMAT_FIELDS

# The number of places past the decimal point to round QUAL estimates to.
_QUAL_PRECISION = 7

# When this was set, it's about 20 seconds per log.
_LOG_EVERY_N = 100000

# When outputting all alt alleles, use placeholder value to indicate genotype
# will be soft-filtered.
_FILTERED_ALT_PROB = -9.0

# The number of genotype probabilities in a diploid sample.
_NUM_GENOTYPE_PROBABILITIES = 3

RESCUABLE_FILTERS = frozenset([
    dv_vcf_constants.DEEP_VARIANT_REF_FILTER,
    dv_vcf_constants.DEEP_VARIANT_GERMLINE,
    dv_vcf_constants.DEEP_VARIANT_QUAL_FILTER,
    dv_vcf_constants.DEEP_VARIANT_PASS,
    dv_vcf_constants.DEEP_VARIANT_NO_CALL,
])


def _extract_single_sample_name(
    record: deepvariant_pb2.CallVariantsOutput,
) -> str:
  """Returns the name of the single sample within the CallVariantsOutput file.

  Args:
    record: A deepvariant_pb2.CallVariantsOutput record.

  Returns:
    The name of the single individual in the first proto in the file.

  Raises:
    ValueError: There is not exactly one VariantCall in the proto or the
        call_set_name of the VariantCall is not populated.
  """
  variant = record.variant
  call = variant_utils.only_call(variant)
  name = call.call_set_name
  if not name:
    raise ValueError(
        'Error extracting name: no call_set_name set: {}'.format(record)
    )

  return name


def _pysam_resolve_file_path(file_path: str) -> str:
  """Prepends a prefix to the file_path when accessing Google files.

  Args:
    file_path: str. Full path pointing a specific file to access with pysam.

  Returns:
    str. The full configured file path for pysam to open.
  """
  return file_path


def most_likely_genotype(
    predictions: Sequence[float], ploidy: int = 2, n_alleles: int = 2
) -> tuple[int, list[int]]:
  """Gets the most likely genotype from predictions.

  From https://samtools.github.io/hts-specs/VCFv4.3.pdf:

  Genotype Ordering. In general case of ploidy P and N alternate alleles (0 is
  the REF and 1..N the alternate alleles), the ordering of genotypes for the
  likelihoods can be expressed by the following pseudocode with as many nested
  loops as ploidy:

  * Note that we use inclusive for loop boundaries.
  for a_P = 0 . . . N
    for a_P-1 = 0 . . . aP
      . . .
      for a_1 = 0 . . . a2
        println a1 a2 . . . aP

  Alternatively, the same can be achieved recursively with the following
  pseudocode:

    Ordering (P , N , suffix =""):
      for a in 0 . . . N
        if (P == 1) println str (a) + suffix
        if (P > 1) Ordering (P -1 , a, str (a) + suffix)

  Examples:
  * for P=2 and N=1, the ordering is 00,01,11
  * for P=2 and N=2, the ordering is 00,01,11,02,12,22
  * for P=3 and N=2, the ordering is 000,001,011,111,002,012,112,022,122,222
  * for P=1, the index of the genotype a is a
  * for P=2, the index of the genotype "a/b", where a <= b, is b(b + 1)/2 + a
  * for P=2 and arbitrary N, the ordering can be easily derived from a
    triangular matrix:
      b / a 0 1 2 3
      0     0
      1     1 2
      2     3 4 5
      3     6 7 8 9

  Args:
    predictions: N element array-like. The real-space probabilities of each
      genotype state for this variant. The number of elements in predictions is
      related to ploidy and n_alleles is given by N = choose(ploidy + n_alleles
      - 1, n_alleles -1) for more information see:
      http://genome.sph.umich.edu/wiki/Relationship_between_Ploidy,_Alleles_and_Genotypes
    ploidy: int >= 1. The ploidy (e.g., number of chromosomes) of this sample.
    n_alleles: int >= 2. The number of alleles (ref + n_alts).

  Returns:
    Two values. The first is the index of the most likely prediction in
    predictions. The second is a list of P elements with the VCF-style genotype
    indices corresponding to this index. For example, with P = 2 and an index of
    1, this returns the value (1, [0, 1]).

  Raises:
    NotImplementedError: if ploidy != 2 as this not yet implemented.
    ValueError: If n_alleles < 2.
    ValueError: If we cannot determine the genotype given prediction, n_alts,
      and ploidy.
  """
  # TODO: This can be memoized for efficiency.
  if ploidy != 2:
    raise NotImplementedError('Ploidy != 2 not yet implemented.')
  if n_alleles < 2:
    raise ValueError('n_alleles must be >= 2 but got', n_alleles)
  # TODO: would be nice to add test that predictions has the right
  # number of elements. But that would involve calculating the binomial
  # coefficient of n_alleles and ploidy, which would be expensive. Probably
  # need to memoize the whole function if we are going to add this.
  index_of_max = np.argmax(predictions)
  # This is the general case solution for fixed ploidy of 2 and arbitrary
  # n_alleles. We should generalize this code to the arbitrary ploidy case when
  # needed and memoize the mapping here.
  index = 0
  for h1 in range(0, n_alleles + 1):
    for h2 in range(0, h1 + 1):
      if index == index_of_max:
        return index, [h2, h1]
      index += 1
  raise ValueError('No corresponding GenotypeType for predictions', predictions)


def uncall_gt_if_no_ad(variant: variants_pb2.Variant) -> None:
  """Converts genotype to "./." if sum(AD)=0."""
  vcall = variant_utils.only_call(variant)
  if sum(variantcall_utils.get_ad(vcall)) == 0:
    # Set GT to ./.; GLs set to 0; GQ=0
    vcall.genotype[:] = [-1, -1]
    vcall.genotype_likelihood[:] = [0, 0]
    variantcall_utils.set_gq(vcall, 0)


def uncall_homref_gt_if_lowqual(
    variant: variants_pb2.Variant, min_homref_gq: float
) -> None:
  """Converts genotype to "./." if variant is CNN RefCall and has low GQ.

  If the variant has "RefCall" filter (which means an example was created for
  this site but CNN didn't call this as variant) and if the GQ is less than
  the given min_homref_gq threshold, set the genotype of the variant proto
  to "./.". See http://internal for more info.

  Args:
    variant: third_party.nucleus.protos.Variant proto.
    min_homref_gq: float.
  """
  vcall = variant_utils.only_call(variant)
  if (
      variant.filter == [dv_vcf_constants.DEEP_VARIANT_REF_FILTER]
      and variantcall_utils.get_gq(vcall) < min_homref_gq
  ):
    vcall.genotype[:] = [-1, -1]
    variant.filter[:] = [dv_vcf_constants.DEEP_VARIANT_NO_CALL]


# TODO: Implement ingration test to test phased output.
def maybe_phase_genotype(
    variant: variants_pb2.Variant,
    genotype: list[int],
) -> tuple[bool, list[int]]:
  """Phases the genotype if phase information is available.

  The `ALT_PS` field contains phases assigned to each allele in range [0..2],
  for HP tags 0,1,2. The length of this array is number of alleles + 1, since
  REF is added implicitly.

  For example, [1,2] means that REF allele is assigned phase 1 and ALT_1 allele
  is assigned a phase 2. [2,1] means that REF allele is assigned phase 2 and
  ALT_1 allele is assigned phase 1. [2,2,1,1] means REF is phase 2, ALT_1 is
  phase 2, ALT_2 is phase 1, and ALT_3 is phase 1, etc.

  Args:
    variant: third_party.nucleus.protos.Variant proto.
    genotype: list of ints. The genotype indices to be written to the VCF.

  Returns:
    is_phased: bool. Whether it was possible to phase the genotype.
    genotype: genotype in the correct phasing order, if phased.
  """
  if not (
      variant_utils.get_info(variant, dv_constants.VARIANT_PHASE_SET)
      and variant_utils.get_info(variant, dv_constants.PHASED_GENOTYPE)
  ):
    return False, genotype
  phase_info = [
      p.int_value for p in variant.info[dv_constants.PHASED_GENOTYPE].values
  ]
  if max(genotype) >= len(phase_info):
    logging.warning(
        (
            'Genotype %s is out of range for phase info %s for variant %s. '
            'Phasing was not applied.'
        ),
        genotype,
        phase_info,
        variant,
    )
    return False, genotype

  allele_1_haplotype = phase_info[genotype[0]]
  allele_2_haplotype = phase_info[genotype[1]]
  is_phased = (
      0 not in (allele_1_haplotype, allele_2_haplotype)
      and allele_1_haplotype != allele_2_haplotype
  )
  if is_phased:
    genotype = [
        genotype[allele_1_haplotype - 1],
        genotype[allele_2_haplotype - 1],
    ]
  return is_phased, genotype


def maybe_promote_germline_to_somatic(
    predictions: Sequence[float],
    index: int,
    genotype: list[int],
    n_alleles: int,
    somatic_min_prob_ratio: float | None,
) -> tuple[int, list[int]]:
  """Calls a biallelic germline (0/1) prediction somatic (1/1) if warranted.

  DeepSomatic's three classes are (ref, germline, somatic), written as 0/0, 0/1
  and 1/1. By default the argmax class is used, so a site is GERMLINE whenever
  P(germline) > P(somatic). This lets callers rebalance that decision.

  Args:
    predictions: Real-space class probabilities (ref, germline, somatic).
    index: Index of the argmax genotype from most_likely_genotype.
    genotype: Genotype corresponding to `index`.
    n_alleles: Number of alleles (ref + alts) at the site.
    somatic_min_prob_ratio: Minimum P(somatic) / (P(germline) + P(somatic))
      required to call a germline-argmax site somatic. None disables.

  Returns:
    The (possibly updated) genotype index and genotype.
  """
  if somatic_min_prob_ratio is None or n_alleles != 2 or index != 1:
    return index, genotype
  p_germline, p_somatic = predictions[1], predictions[2]
  denom = p_germline + p_somatic
  if denom > 0 and p_somatic / denom >= somatic_min_prob_ratio:
    return 2, [1, 1]
  return index, genotype


def add_call_to_variant(
    variant: variants_pb2.Variant,
    predictions: Sequence[float],
    qual_filter: float,
    sample_name: str | None,
    somatic_min_prob_ratio: float | None = None,
) -> variants_pb2.Variant:
  """Fills in Variant record using the prediction probabilities.

  This functions sets the call[0].genotype, call[0].info['GQ'],
  call[0].genotype_probabilities, variant.filter, and variant.quality fields of
  variant based on the genotype likelihoods in predictions.

  Args:
    variant: third_party.nucleus.protos.Variant protobuf to be filled in with
      info derived from predictions.
    predictions: N element array-like. The real-space probabilities of each
      genotype state for this variant.
    qual_filter: float. If predictions implies that this isn't a reference call
      and the QUAL of the prediction isn't larger than qual_filter variant will
      be marked as FILTERed.
    sample_name: str. The name of the sample to assign to the Variant proto
      call_set_name field.
    somatic_min_prob_ratio: Optional. See maybe_promote_germline_to_somatic.
      Only meaningful for somatic calling.

  Returns:
    A tuple of the Variant record and its phase information.

  Raises:
    ValueError: If variant doesn't have exactly one variant.call record.
  """
  call = variant_utils.only_call(variant)
  n_alleles = len(variant.alternate_bases) + 1
  index, genotype = most_likely_genotype(predictions, n_alleles=n_alleles)
  index, genotype = maybe_promote_germline_to_somatic(
      predictions, index, genotype, n_alleles, somatic_min_prob_ratio
  )
  gq, variant.quality = compute_quals(predictions, index)
  call.call_set_name = sample_name
  call.is_phased, genotype = maybe_phase_genotype(
      variant,
      genotype,
  )
  if is_methylated(call):
    mf = variantcall_utils.get_mf(call)
    mt = variantcall_utils.determine_methylation_type(mf)
    mi = variantcall_utils.get_mi(call)
    variantcall_utils.set_mt(call, mt)
    variantcall_utils.set_mi(call, mi)
  variantcall_utils.set_gt(call, genotype)
  variantcall_utils.set_gq(call, gq)
  gls = [genomics_math.perror_to_bounded_log10_perror(gp) for gp in predictions]
  variantcall_utils.set_gl(call, gls)
  uncall_gt_if_no_ad(variant)
  variant.filter[:] = dv_vcf_constants.compute_filter_fields(
      variant, qual_filter
  )
  uncall_homref_gt_if_lowqual(variant, _CNN_HOMREF_CALL_MIN_GQ.value)
  return variant


def compute_quals(
    predictions: Sequence[float], prediction_index: int
) -> tuple[int, int]:
  """Computes GQ and QUAL values from a set of prediction probabilities.

  Prediction probabilities are represented as a probability distribution over
  the N genotype states (e.g., for 3 genotype states {HOM_REF, HET, HOM_VAR}).
  Genotype Quality (or GQ) represents the PHRED scaled confidence in the
  particular genotype assignment. Likewise the QUAL representes the PHRED scaled
  confidence in variant as compared to reference, that is, P(NON_REF) / P(ALL)
  which in the diploid genotype case is P(HET) + P(HOM_VAR) / P(ALL). These
  quality scores are capped by _MAX_CONFIDENCE.

  Args:
    predictions: N element array-like. The real-space probabilities of each
      genotype state for this variant.
    prediction_index: int. The actual called genotype from the distribution.

  Returns:
    GQ and QUAL values for output in a Variant record.
  """
  # GQ is prob(genotype) / prob(all genotypes)
  # GQ is rounded to the nearest integer to comply with the VCF spec.
  gq = int(
      np.around(
          genomics_math.ptrue_to_bounded_phred(predictions[prediction_index])
      )
  )
  # QUAL is prob(variant genotype) / prob(all genotypes)
  # Taking the min to avoid minor numerical issues than can push sum > 1.0.
  # TODO: this is equivalent to the likely better implementation:
  #   genomics_math.perror_to_phred(max(predictions[0], min_ref_confidence))
  # where min_ref_confidence is roughly 1.25e-10 (producing a qual of 99).
  qual = genomics_math.ptrue_to_bounded_phred(min(sum(predictions[1:]), 1.0))
  rounded_qual = round(qual, _QUAL_PRECISION)
  return gq, rounded_qual


def expected_alt_allele_indices(num_alternate_bases: int) -> list[list[int]]:
  """Returns (sorted) expected list of alt_allele_indices, given #alt bases."""
  num_alleles = num_alternate_bases + 1
  alt_allele_indices_list = [
      sorted(list(set(x) - {0}))
      for x in itertools.combinations(range(num_alleles), 2)
  ]
  # alt_allele_indices starts from 0, where 0 refers to the first alt allele.
  # pylint: disable=g-complex-comprehension
  return sorted([
      [i - 1 for i in alt_allele_indices]
      for alt_allele_indices in alt_allele_indices_list
  ])
  # pylint: enable=g-complex-comprehension


def _check_alt_allele_indices(
    call_variants_outputs: Sequence[deepvariant_pb2.CallVariantsOutput],
) -> bool:
  """Returns True if and only if the alt allele indices are valid."""
  all_alt_allele_indices = sorted([
      list(call_variants_output.alt_allele_indices.indices)
      for call_variants_output in call_variants_outputs
  ])
  if all_alt_allele_indices != expected_alt_allele_indices(
      len(call_variants_outputs[0].variant.alternate_bases)
  ):
    logging.warning(
        (
            'Alt allele indices found from call_variants_outputs for '
            'variant %s is %s, which is invalid.'
        ),
        call_variants_outputs[0].variant,
        all_alt_allele_indices,
    )
    return False
  return True


def variants_are_equal(
    variant_1: variants_pb2.Variant,
    variant_2: variants_pb2.Variant,
) -> bool:
  """Returns True if the variants are the same, ignoring the calls field.

  The `calls` field is ignored because the `VariantCall` object might originate
  from the small model (during make_examples) or the CNN model (during
  call_variants); what matters is that the `Variant` objects themselves match.

  Args:
    variant_1: The first variant to compare.
    variant_2: The second variant to compare.

  Returns:
    True if the variants are the same, otherwise False.
  """
  variant_1_vars = json_format.MessageToDict(variant_1)
  variant_2_vars = json_format.MessageToDict(variant_2)
  del variant_1_vars['calls']
  del variant_2_vars['calls']
  if 'info' in variant_1_vars:
    del variant_1_vars['info']
  if 'info' in variant_2_vars:
    del variant_2_vars['info']
  return variant_1_vars == variant_2_vars


def is_valid_call_variants_outputs(
    call_variants_outputs: Sequence[deepvariant_pb2.CallVariantsOutput],
) -> bool:
  """Returns True if the call_variants_outputs follows our assumptions.

  Args:
    call_variants_outputs: list of CallVariantsOutput to check.

  Returns:
    True if the sanity check passes.
  """

  if not call_variants_outputs:
    return True  # An empty list is a degenerate case.

  if (
      not _check_alt_allele_indices(call_variants_outputs)
      and not _RESOLVE_CALL_VARIANTS_OUTPUTS_BY_MODEL.value
  ):
    return False

  first_call, other_calls = call_variants_outputs[0], call_variants_outputs[1:]
  # Sanity check that all call_variants_outputs have the same `variant`.
  for call_to_check in other_calls:
    if not variants_are_equal(first_call.variant, call_to_check.variant):
      logging.warning(
          (
              'Expected all inputs to merge_predictions to have the '
              'same `variant`, but getting %s and %s.'
          ),
          first_call.variant,
          call_to_check.variant,
      )
      return False
  return True


def convert_call_variants_outputs_to_probs_dict(
    canonical_variant: variants_pb2.Variant,
    call_variants_outputs: Sequence[deepvariant_pb2.CallVariantsOutput],
    alt_alleles_to_remove: set[str],
    debug_output_all_candidates: str | None = None,
) -> dict[tuple[str, str], list[float]]:
  """Converts a list of CallVariantsOutput to an internal allele probs dict.

  Args:
    canonical_variant: variants_pb2.Variant.
    call_variants_outputs: list of CallVariantsOutput.
    alt_alleles_to_remove: set of strings. Alleles to remove.
    debug_output_all_candidates: If 'ALT', set low qual alleles to be
      soft-filtered.

  Returns:
    Dictionary of {(allele1, allele2): list of probabilities},
    where allele1 and allele2 are strings.
  """
  flattened_dict = collections.defaultdict(list)
  if not call_variants_outputs:
    return flattened_dict

  for call_variants_output in call_variants_outputs:
    allele_set1 = frozenset([canonical_variant.reference_bases])
    allele_set2 = frozenset(
        canonical_variant.alternate_bases[index]
        for index in call_variants_output.alt_allele_indices.indices
    )
    has_alleles_to_rm = bool(alt_alleles_to_remove.intersection(allele_set2))
    if has_alleles_to_rm and debug_output_all_candidates != 'ALT':
      continue
    if has_alleles_to_rm:
      # This block is run when debug_output_all_candidates=ALT
      # It sets genotype likelihood to a placeholder value,
      # which is later used to set GL=1.0 (prob=0).
      p11, p12, p22 = (
          _FILTERED_ALT_PROB,
          _FILTERED_ALT_PROB,
          _FILTERED_ALT_PROB,
      )
    else:
      p11, p12, p22 = call_variants_output.genotype_probabilities
    for set1, set2, p in [
        (allele_set1, allele_set1, p11),
        (allele_set1, allele_set2, p12),
        (allele_set2, allele_set2, p22),
    ]:
      for indices in itertools.product(set1, set2):
        flattened_dict[indices].append(p)
  return flattened_dict


def get_alt_alleles_to_remove(
    call_variants_outputs: Sequence[deepvariant_pb2.CallVariantsOutput],
    qual_filter: float,
) -> set[str]:
  """Returns all the alt alleles with quality below qual_filter.

  Quality is defined as (1-p(ref/ref)). This removes all alt alleles whose
  quality is below the filter value, with the exception that if the set of
  removed alt alleles covers everything in the alternate_bases, the single alt
  allele where the 1-p(ref/ref) is the highest is retained.

  Args:
    call_variants_outputs: list of CallVariantsOutput.
    qual_filter: double. The qual value below which to filter variants.

  Returns:
    Set of strings: alt alleles to remove.
  """
  alt_alleles_to_remove = set()  # first alt is represented as 0.
  if not qual_filter or not call_variants_outputs:
    return alt_alleles_to_remove

  max_qual, max_qual_allele = None, None
  canonical_variant = call_variants_outputs[0].variant
  for call_variants_output in call_variants_outputs:
    # Go through the ones where alt_allele_indices has
    # exactly one element. There are the pileup images that contains information
    # like:
    #    p00, p01, p11
    # or p00, p02, p22
    # ...p00, p0N, pNN
    if len(call_variants_output.alt_allele_indices.indices) == 1:
      # From here, we want to see which ones of these alt alleles (1-N) that we
      # can skip. We can use the concept of QUAL in VCF, and filter out ones
      # where QUAL < FLAGS.qual_filter. This is because if QUAL is too low,
      # it means it is unlikely this has a variant genotype.
      _, qual = compute_quals(
          call_variants_output.genotype_probabilities, prediction_index=0
      )
      alt_allele_index = call_variants_output.alt_allele_indices.indices[0]
      # Keep track of one alt allele with the highest qual score.
      if max_qual is None or max_qual < qual:
        max_qual, max_qual_allele = (
            qual,
            canonical_variant.alternate_bases[alt_allele_index],
        )
      if qual < qual_filter:
        alt_alleles_to_remove.add(
            canonical_variant.alternate_bases[alt_allele_index]
        )

  # If all alt alleles are below `qual_filter`, keep at least one.
  if len(alt_alleles_to_remove) == len(canonical_variant.alternate_bases):
    alt_alleles_to_remove -= set([max_qual_allele])
  return alt_alleles_to_remove


def is_methylated(call: variants_pb2.VariantCall) -> bool:
  """Determines if a VariantCall is methylated.

  A variant is considered methylated if any of its methylation fractions
  (MF) for the reference or alternate alleles is greater than 0.

  Args:
    call: A `variants_pb2.VariantCall` object.

  Returns:
    bool: True if any `methylation_fraction` value is greater than 0,
          otherwise False.
  """
  if 'MF' not in call.info:
    return False

  mf_values = variantcall_utils.get_mf(call)
  if any(mf > 0 for mf in mf_values):
    return True

  return False


def normalize_predictions(predictions: Sequence[float]) -> Sequence[float]:
  """Normalize predictions and handle soft-filtered alt alleles."""
  if sum(predictions) == 0:
    predictions = [1.0] * len(predictions)
  denominator = (
      sum([i if i != _FILTERED_ALT_PROB else 0.0 for i in predictions]) or 1.0
  )
  normalized_predictions = [
      i / denominator if i != _FILTERED_ALT_PROB else 0.0 for i in predictions
  ]
  return normalized_predictions


def correct_nonautosome_probabilities(
    probabilities: list[float],
    variant: variants_pb2.Variant,
) -> Sequence[float]:
  """Recalculate probabilities for non-autosome heterozygous calls."""
  n_alleles = len(variant.alternate_bases) + 1

  # It is assumed that probabilities are stored in the specific order. See
  # most_likely_genotype for details.
  # Each heterozyhous probability is zeroed. For example, for biallelic case
  # the probability of 0/1 genotype becomes zero.
  index = 0
  for h1 in range(0, n_alleles):
    for h2 in range(0, h1 + 1):
      if h2 != h1:
        if len(probabilities) <= index:
          raise ValueError("Probabilties array doesn't match alt alleles.")
        probabilities[index] = 0
      index += 1

  new_sum = sum(probabilities) or 1.0
  return list(map(lambda p: p / new_sum, probabilities))


def is_non_autosome(variant: variants_pb2.Variant) -> bool:
  """Returns True if variant is non_autosome."""
  haploid_contigs_str = _HAPLOID_CONTIGS.value or ''
  parts = haploid_contigs_str.split(',')
  # pylint: disable=g-complex-comprehension
  haploid_contigs = [item for part in parts for item in part.split()]
  # pylint: enable=g-complex-comprehension
  return haploid_contigs and variant.reference_name in haploid_contigs  # pyrefly: ignore[bad-return]


def is_in_regions(
    variant: variants_pb2.Variant, regions: ranges.RangeSet
) -> bool:
  """Returns True of variant overlaps one of the regions."""
  if regions:
    return regions.variant_overlaps(variant)
  else:
    return False


@functools.lru_cache
def get_par_regions() -> ranges.RangeSet | None:
  """Returns the cached par regions if specified, else None."""
  if _PAR_REGIONS.value:
    return ranges.RangeSet.from_bed(_PAR_REGIONS.value, enable_logging=False)
  else:
    return None


def resolve_call_variant_outputs_by_model(
    call_variants_outputs: Sequence[deepvariant_pb2.CallVariantsOutput],
    gq_threshold: float,
) -> Sequence[deepvariant_pb2.CallVariantsOutput]:
  """Picks one of the CVO pairs by model ID based on the GQ threshold.

  In GQ debug mode, CVOs are written by both models. This means for every
  candidate <> alt_allele_indices combination, there are 2 CVOs with class
  probabilities from each model. For every alt_allele_indices set, one of the
  CVOs is picked based on the GQ threshold, following the same logic as happens
  in make_examples: if the GQ threshold is met, the CVO from the small model is
  picked. Otherwise, the CVO from the deepvariant model is picked. This allows
  multiple postprocess_variant commands to produce many VCFs from a single
  deepvariant run, allowing for a detailed analysis of which GQ threshold
  is optimal.

  Args:
    call_variants_outputs: list of CVOs for a given variant site.
    gq_threshold: GQ threshold.

  Returns:
    A list of CVOs, one for each alt_allele_indices set from one of the models.
  """
  filtered_by_gq = []
  cvos_grouped_by_alt_allele_indices = itertools.groupby(
      call_variants_outputs,
      lambda x: x.alt_allele_indices,
  )
  for _, cvo_pair in cvos_grouped_by_alt_allele_indices:
    # every group should have 2 CVOs, one for each model, which are sorted into
    # alphabetical order by model ID: ["deepvariant", "small_model"]
    deepvariant_call, small_model_call = sorted(
        cvo_pair,
        key=lambda x: variantcall_utils.get_model_id(x.variant.calls[0]),
    )
    if small_model_inference.passes_confidence_threshold(
        small_model_call.genotype_probabilities, gq_threshold
    ):
      filtered_by_gq.append(small_model_call)
    else:
      filtered_by_gq.append(deepvariant_call)
  return filtered_by_gq


def merge_predictions(
    call_variants_outputs: Sequence[deepvariant_pb2.CallVariantsOutput],
    qual_filter: float | None = None,
    debug_output_all_candidates: str | None = None,
) -> tuple[variants_pb2.Variant, Sequence[float]]:
  """Merges the predictions from the multi-allelic calls."""
  # See the logic described in the class PileupImageCreator pileup_image.py
  #
  # Because of the logic above, this function expects all cases above to have
  # genotype_predictions that we can combine from.
  if _RESOLVE_CALL_VARIANTS_OUTPUTS_BY_MODEL.value:
    call_variants_outputs = resolve_call_variant_outputs_by_model(
        call_variants_outputs, _SMALL_MODEL_GQ_THRESHOLD.value
    )

  par_regions = get_par_regions()

  if not call_variants_outputs:
    raise ValueError('Expected 1 or more call_variants_outputs.')

  if not is_valid_call_variants_outputs(call_variants_outputs):
    raise ValueError('`call_variants_outputs` did not pass sanity check.')

  first_call, other_calls = call_variants_outputs[0], call_variants_outputs[1:]
  canonical_variant = first_call.variant
  if not other_calls:
    canonical_variant = variant_utils.simplify_variant_alleles(
        canonical_variant
    )
    if is_non_autosome(canonical_variant) and not is_in_regions(
        canonical_variant, par_regions  # pyrefly: ignore[bad-argument-type]
    ):
      return canonical_variant, correct_nonautosome_probabilities(
          list(first_call.genotype_probabilities), canonical_variant
      )
    return canonical_variant, first_call.genotype_probabilities

  # Special handling of multiallelic variants
  alt_alleles_to_remove = get_alt_alleles_to_remove(
      call_variants_outputs, qual_filter  # pyrefly: ignore[bad-argument-type]
  )

  if debug_output_all_candidates == 'INFO':
    struct_utils.add_string_field(
        canonical_variant.info,
        'CANDIDATES',
        '|'.join(canonical_variant.alternate_bases),
    )
  if debug_output_all_candidates != 'ALT':
    canonical_variant = dv_utils.prune_alleles(
        canonical_variant, alt_alleles_to_remove
    )
  if _MULTIALLELIC_MODE.value == 'product':
    # New logic: "overlap-count" with product fusion.
    # 1. Collect information about each CVO's example.
    example_info = []
    original_variant = call_variants_outputs[0].variant
    for cvo in call_variants_outputs:
      example_alt_alleles = frozenset(
          original_variant.alternate_bases[i]
          for i in cvo.alt_allele_indices.indices
      )
      is_for_pruned_allele = bool(
          alt_alleles_to_remove.intersection(example_alt_alleles)
      )
      if is_for_pruned_allele and debug_output_all_candidates != 'ALT':
        continue
      probs = (
          (_FILTERED_ALT_PROB,) * _NUM_GENOTYPE_PROBABILITIES
          if is_for_pruned_allele
          else cvo.genotype_probabilities
      )
      example_info.append({'probs': probs, 'alts': example_alt_alleles})

    # 2. Calculate raw probability for each possible genotype.
    predictions = []
    genotype_ordering = variant_utils.genotype_ordering_in_likelihoods(
        canonical_variant
    )
    for _, _, allele1_str, allele2_str in genotype_ordering:
      prob_list_for_genotype = []
      for example in example_info:
        # Check each allele of the diploid genotype independently against the
        # example's alternate alleles. This correctly calculates an overlap of 2
        # for homozygous alternate genotypes.
        overlap = int(allele1_str in example['alts']) + int(
            allele2_str in example['alts']
        )
        prob_list_for_genotype.append(example['probs'][overlap])

      # 3. Fuse probabilities with product.
      if _FILTERED_ALT_PROB in prob_list_for_genotype:
        fused_prob = _FILTERED_ALT_PROB
      else:
        fused_prob = np.prod(prob_list_for_genotype)
      predictions.append(fused_prob)

    # 4. Normalize the final predictions.
    normalized_predictions = normalize_predictions(predictions)
  else:
    flattened_probs_dict = convert_call_variants_outputs_to_probs_dict(
        call_variants_outputs[0].variant,
        call_variants_outputs,
        alt_alleles_to_remove,
        debug_output_all_candidates,
    )

    def min_alt_filter(probs):
      return min([x for x in probs if x != _FILTERED_ALT_PROB] or [0])

    predictions = [
        min_alt_filter(flattened_probs_dict[(m, n)])
        for _, _, m, n in variant_utils.genotype_ordering_in_likelihoods(
            canonical_variant
        )
    ]
    if sum(predictions) == 0:
      predictions = [1.0] * len(predictions)
    normalized_predictions = normalize_predictions(predictions)

  # Note the simplify_variant_alleles call *must* happen after the predictions
  # calculation above. flattened_probs_dict is indexed by alt allele, and
  # simplify can change those alleles so we cannot simplify until afterwards.
  canonical_variant = variant_utils.simplify_variant_alleles(canonical_variant)
  if is_non_autosome(canonical_variant) and not is_in_regions(
      canonical_variant, par_regions  # pyrefly: ignore[bad-argument-type]
  ):
    return canonical_variant, correct_nonautosome_probabilities(
        normalized_predictions, canonical_variant  # pyrefly: ignore[bad-argument-type]
    )
  else:
    return canonical_variant, normalized_predictions


def get_vcf_contigs(vcf_reader: vcf.VcfReader) -> frozenset[str]:
  """Returns the names of the contigs declared in the VCF header."""
  header = vcf_reader.header
  contigs = frozenset(c.name for c in header.contigs) if header else frozenset()
  if not contigs:
    raise ValueError('The VCF header has no ##contig lines.')
  return contigs


def _pon_variant_meets_min_af(
    pon_variant: variants_pb2.Variant, min_af_f32: float
) -> bool:
  """Returns True if pon_variant has no INFO/AF or max(INFO/AF) >= min_af_f32."""
  if min_af_f32 <= 0.0 or 'AF' not in pon_variant.info:
    return True
  af_values = struct_utils.get_number_field(pon_variant.info, 'AF')
  if not af_values:
    return True
  return max(af_values) >= min_af_f32


def should_filter(
    variant: variants_pb2.Variant,
    pon_vcf_reader: vcf.VcfReader | None,
    padding_bases: int = 0,
    pon_min_af: float = 0.0,
) -> bool:
  """Returns True if the variant should be filtered based on PON.

  Args:
    variant: The variant to look up in the PON.
    pon_vcf_reader: Reader for the PON VCF, or None when there is no PON.
    padding_bases: Number of bases to pad the lookup region on each side.
    pon_min_af: Minimum INFO/AF in the PON VCF required to filter a matching
      variant. PON records without INFO/AF are always filtered.

  Returns:
    True if a matching PON record lacks INFO/AF or has INFO/AF >= pon_min_af.
  """
  if pon_vcf_reader is None:
    return False
  query_region = ranges.make_range(
      chrom=variant.reference_name,
      start=variant.start - padding_bases,
      end=variant.end + padding_bases,
  )
  pon_variants = list(pon_vcf_reader.query(query_region))
  if not pon_variants:
    return False
  # htslib stores VCF Float INFO values as IEEE-754 float32, so a literal like
  # AF=0.0001 reads back as 9.999999747378752e-05 in float64. Round pon_min_af
  # to float32 so variants at the exact threshold are kept in the filter.
  min_af_f32 = (
      struct.unpack('f', struct.pack('f', pon_min_af))[0]
      if pon_min_af > 0.0
      else 0.0
  )
  # TODO: Consider improving this logic to directly match the
  # contig name, the position, and REF and ALT directly.
  variant_key = variant_utils.variant_key(variant)
  for pon_variant in pon_variants:
    if variant_key == variant_utils.variant_key(
        pon_variant
    ) and _pon_variant_meets_min_af(pon_variant, min_af_f32):
      return True
  return False


def add_pon_filter(
    variant_generator: Iterator[variants_pb2.Variant],
    pon_vcf_reader: vcf.VcfReader,
    pon_min_af: float = 0.0,
) -> Iterator[variants_pb2.Variant]:
  """Yields variants, replacing PASS with the PON filter for PON variants."""
  pon_contigs = get_vcf_contigs(pon_vcf_reader)
  skipped_contigs = set()
  for variant in variant_generator:
    if dv_vcf_constants.DEEP_VARIANT_PASS in variant.filter:
      if variant.reference_name not in pon_contigs:
        if variant.reference_name not in skipped_contigs:
          skipped_contigs.add(variant.reference_name)
          logging.warning(
              'Contig %s is not in the PON VCF; calls on it are not PON'
              ' filtered.',
              variant.reference_name,
          )
      elif should_filter(
          variant,
          pon_vcf_reader,
          pon_min_af=pon_min_af,
      ):
        variant.filter.remove(dv_vcf_constants.DEEP_VARIANT_PASS)
        variant.filter.append(dv_vcf_constants.DEEP_VARIANT_PON)
    yield variant


def maybe_rescue_missed_calls(
    variant: variants_pb2.Variant, min_vaf: float
) -> None:
  """Rescues tandem dup insertions with high tumor VAF and no normal support.

  For somatic calling, tandem duplications can be missed because normal short
  reads may still align to the alt haplotype. This function rescues such
  variants by checking:
    1. The variant is labeled as a tandem duplication (IS_TANDEM_DUP for
       exact matches >= 5bp, or IS_NEAR_TANDEM_DUP for near matches > 10bp
       with >= 70% sequence similarity to the adjacent reference).
    2. The resolved alt allele is an insertion >= 5bp for IS_TANDEM_DUP or
       > 10bp for IS_NEAR_TANDEM_DUP (guards against multi-allelic candidates
       where a sibling alt was the tandem dup).
    3. The variant is currently filtered as RefCall, GERMLINE, LowQual,
       PASS, or NoCall. (PASS variants are included because WriteSomatic in
       vcf_writer.cc can overwrite heterozygous PASS to GERMLINE.)
    4. Tumor VAF is >= min_vaf.
    5. Normal has zero alt allele depth (NAD alt = 0).

  If all conditions are met, the FILTER is changed to RESCUED. For variants
  that are already GERMLINE, or that are heterozygous PASS (which WriteSomatic
  in vcf_writer.cc would override to GERMLINE), the filter is set to
  GERMLINE;RESCUED to preserve the germline classification.

  Args:
    variant: Variant proto to potentially rescue.
    min_vaf: Minimum tumor VAF threshold for rescue.
  """
  if not min_vaf or min_vaf <= 0:
    return  # Rescue disabled.

  # Check for tandem duplication labels set by make_examples.
  is_tandem_dup = struct_utils.get_bool_field(
      variant.info, 'IS_TANDEM_DUP', is_single_field=True
  )
  is_near_tandem_dup = struct_utils.get_bool_field(
      variant.info, 'IS_NEAR_TANDEM_DUP', is_single_field=True
  )
  if not is_tandem_dup and not is_near_tandem_dup:
    return

  # Verify the resolved alt allele is actually an insertion of sufficient
  # length. IS_TANDEM_DUP requires >= 5bp, IS_NEAR_TANDEM_DUP requires > 10bp.
  if len(variant.alternate_bases) != 1:
    return  # Unexpected: postprocess should have resolved to a single alt.
  alt = variant.alternate_bases[0]
  ref = variant.reference_bases
  insert_len = len(alt) - len(ref)
  if is_tandem_dup and insert_len < dv_constants.MIN_TANDEM_DUP_INSERT_LENGTH:
    return  # Not an insertion >= 5bp; skip.
  if (
      is_near_tandem_dup
      and not is_tandem_dup
      and insert_len < dv_constants.MIN_NEAR_TANDEM_DUP_INSERT_LENGTH
  ):
    return  # Not an insertion > 10bp; skip.

  # Only rescue variants with a rescuable filter.
  if not set(variant.filter).intersection(RESCUABLE_FILTERS):
    return

  call = variant_utils.only_call(variant)

  # Check tumor VAF.
  if 'VAF' not in call.info:
    return
  vaf_values = [v.number_value for v in call.info['VAF'].values]
  if not vaf_values:
    return
  max_vaf = max(vaf_values)
  if max_vaf < min_vaf:
    return  # Tumor VAF too low.

  # Check normal allelic depth (NAD).
  nad_values = variantcall_utils.get_nad(call)
  if nad_values:
    # NAD[0] is ref count, NAD[1:] are alt counts.
    alt_nad = nad_values[1:] if len(nad_values) > 1 else []
    if any(count > 0 for count in alt_nad):
      return  # Normal has alt support; likely germline.

  # All conditions met: rescue this variant.
  # Preserve GERMLINE alongside RESCUED (written as "GERMLINE;RESCUED" in VCF)
  # because it is informative: it tells downstream users the model classified
  # the variant as germline but we overrode that based on tandem dup evidence.
  # For other filters (RefCall, LowQual, NoCall), just RESCUED is sufficient.
  #
  # There are TWO sources of the GERMLINE filter:
  # 1. add_somatic_germline_filter() in Python (based on NAF threshold) — this
  #    runs before rescue, so GERMLINE is already in variant.filter.
  # 2. WriteSomatic() in vcf_writer.cc — overrides heterozygous PASS variants
  #    to GERMLINE.  This runs AFTER rescue, so we must proactively detect
  #    would-be-GERMLINE variants (heterozygous + PASS) and tag them now.
  is_germline = dv_vcf_constants.DEEP_VARIANT_GERMLINE in variant.filter
  if not is_germline:
    # Check if WriteSomatic would override this to GERMLINE:
    # heterozygous genotype (not 0/0, not ./., not 1/1) and currently PASS.
    genotype = tuple(call.genotype)
    is_het = len(genotype) == 2 and genotype not in ((0, 0), (-1, -1), (1, 1))
    if is_het and dv_vcf_constants.DEEP_VARIANT_PASS in variant.filter:
      is_germline = True
  if is_germline:
    variant.filter[:] = [
        dv_vcf_constants.DEEP_VARIANT_GERMLINE,
        dv_vcf_constants.DEEP_VARIANT_RESCUED,
    ]
  else:
    variant.filter[:] = [dv_vcf_constants.DEEP_VARIANT_RESCUED]


def add_rescue_filter(
    variant_generator: Iterator[variants_pb2.Variant],
    min_vaf: float,
) -> Iterator[variants_pb2.Variant]:
  """Applies rescue filtering to a variant stream.

  Args:
    variant_generator: Iterator of Variant protos.
    min_vaf: Minimum tumor VAF to rescue.

  Yields:
    Variant protos with RESCUED filter applied where appropriate.
  """
  for variant in variant_generator:
    maybe_rescue_missed_calls(variant, min_vaf)
    yield variant


def write_variants_to_vcf(
    variant_iterable: Iterator[variants_pb2.Variant],
    output_vcf_path: str,
    header: variants_pb2.VcfHeader,
):
  """Writes Variant protos to a VCF file.

  Args:
    variant_iterable: iterable. An iterable of sorted Variant protos.
    output_vcf_path: str. Output file in VCF format.
    header: VcfHeader proto. The VCF header to use for writing the variants.
  """
  logging.info('Writing output to VCF file: %s', output_vcf_path)
  with vcf.VcfWriter(
      output_vcf_path, header=header, round_qualities=True
  ) as writer:
    count = 0
    for variant in variant_iterable:
      if not _ONLY_KEEP_PASS.value or variant.filter == [
          dv_vcf_constants.DEEP_VARIANT_PASS
      ]:
        count += 1
        if _PROCESS_SOMATIC.value:
          maybe_rescue_missed_calls(variant, _RESCUED_MIN_VAF.value)
          writer.write_somatic(variant)
        else:
          writer.write(variant)
        logging.log_every_n(
            logging.INFO, '%s variants written.', _LOG_EVERY_N, count
        )
    logging.info('Total variants written: %s', count)


def _sort_grouped_variants(group: Sequence[deepvariant_pb2.CallVariantsOutput]):
  return sorted(group, key=lambda x: sorted(x.alt_allele_indices.indices))


def _transform_call_variant_group_to_output_variant(
    call_variant_group: Sequence[deepvariant_pb2.CallVariantsOutput],
    qual_filter: float,
    multi_allelic_qual_filter: float,
    sample_name: str,
    debug_output_all_candidates: str | None,
) -> variants_pb2.Variant:
  """Transforms a group of CalVariantOutput to VariantOutput.

  The group of CVOs present in the call_variant_group are converted to the
  Variant proto, with the following filters applied: 1) variants are omitted
  if their quality is lower than the `qual_filter` threshold. 2) multi-allelic
  variants omit individual alleles whose qualities are lower than the
  `multi_allelic_qual_filter` threshold.

  Args:
    call_variant_group: list[CVO]. A group of CallVariantsOutput protos.
    qual_filter: double. The qual value below which to filter variants.
    multi_allelic_qual_filter: double. The qual value below which to filter
      multi-allelic variants.
    sample_name: str. Sample name to write to VCF file.
    debug_output_all_candidates: if 'ALT', output all alleles considered by
      DeepVariant as ALT alleles.

  Returns:
    the Variant proto.
  """
  outputs = _sort_grouped_variants(call_variant_group)
  canonical_variant, predictions = merge_predictions(
      outputs,
      multi_allelic_qual_filter,
      debug_output_all_candidates=debug_output_all_candidates,
  )
  return add_call_to_variant(
      canonical_variant,
      predictions,
      qual_filter=qual_filter,
      sample_name=sample_name,
      somatic_min_prob_ratio=(
          _SOMATIC_MIN_PROB_RATIO.value if _PROCESS_SOMATIC.value else None
      ),
  )


def _transform_call_variants_output_to_variants(
    input_sorted_tfrecord_path: str,
    sample_name: str,
) -> Iterator[variants_pb2.Variant]:
  """Yields Variant protos in sorted order from CallVariantsOutput protos.

  Args:
    input_sorted_tfrecord_path: str. TFRecord format file containing sorted
      CallVariantsOutput protos.
    sample_name: str. Sample name use in the output VCF and gVCF.

  Yields:
    Variant protos in sorted order representing the CallVariantsOutput calls.
  """
  for call_variant_group in group_call_variants_outputs(
      input_sorted_tfrecord_path, _GROUP_VARIANTS.value
  ):
    yield _transform_call_variant_group_to_output_variant(
        call_variant_group,
        _QUAL_FILTER.value,
        _MULT_ALLELIC_QUAL_FILTER.value,
        sample_name,
        _DEBUG_OUTPUT_ALL_CANDIDATES.value,
    )


def _get_temp_dir() -> str | None:
  """Returns the configured temporary directory, creating it if needed.

  Returns:
    Path string from `--temp_dir` if set, or `None` to use the system default
    temporary directory (`TMPDIR`).
  """
  if _TEMP_DIR.value:
    os.makedirs(_TEMP_DIR.value, exist_ok=True)
    return _TEMP_DIR.value
  return None


def dump_variants_to_temp_file(
    variant_protos: Iterator[variants_pb2.Variant],
) -> tempfile._TemporaryFileWrapper:
  temp = tempfile.NamedTemporaryFile(dir=_get_temp_dir())
  tfrecord.write_tfrecords(variant_protos, temp.name)
  return temp


def group_call_variants_outputs(
    input_sorted_tfrecord_path: str, group_variants: bool
) -> Iterator[Sequence[deepvariant_pb2.CallVariantsOutput]]:
  """Yields CallVariantOutputs grouped by their variant range.

  Args:
    input_sorted_tfrecord_path: str. TFRecord format file containing sorted
      CallVariantsOutput protos.
    group_variants: bool. If true, group variants that have same start and end
      position.
  """
  group_fn = None
  if group_variants:
    group_fn = lambda x: variant_utils.variant_range(x.variant)
  for _, group in itertools.groupby(
      tfrecord.read_tfrecords(
          input_sorted_tfrecord_path, proto=deepvariant_pb2.CallVariantsOutput
      ),
      group_fn,
  ):
    yield list(group)


def _concat_vcf(
    output_file: str,
    temp_vcf_files: Sequence[str | tempfile._TemporaryFileWrapper],
) -> None:
  """Concatenates an ordered sequence of temporary (g)VCF shard files."""
  vcf_files_to_concat = [
      f if isinstance(f, str) else f.name for f in temp_vcf_files
  ]
  vcf_concat.concat(output_file, vcf_files_to_concat)


def process_contiguous_partition(
    contiguous_range_set: Sequence[range_struct.RangeStruct],
    contigs: Sequence[reference_pb2.ContigInfo],
    cvo_paths: Sequence[str],
    temp_file_name: str,
    sample_name: str,
    pre_routed: bool = False,
) -> Iterator[variants_pb2.Variant]:
  """Postprocess all CVOs in the given partition and returns an iterator.

  Args:
    contiguous_range_set: set of contiguous ranges to load and transform.
    contigs: all contigs from ref
    cvo_paths: paths to all CVO files (or pre-routed bucket files for this
      partition when `pre_routed` is True).
    temp_file_name: path to temp file to write sorted variants to.
    sample_name: the sample name to use for the output VCF and gVCF.
    pre_routed: if True, `cvo_paths` already contain only records belonging to
      `contiguous_range_set`, so range re-filtering is skipped and the temporary
      `cvo_paths` bucket files are deleted immediately after sorting.

  Returns:
    An iterator of processed variants.
  """
  start_time = time.time()
  if not cvo_paths:
    num_cvo_records = 0
  else:
    num_cvo_records = postprocess_variants_lib.process_single_sites_tfrecords(
        contigs,
        cvo_paths,
        temp_file_name,
        [] if pre_routed else contiguous_range_set,
    )
    if pre_routed:
      for bucket_path in cvo_paths:
        _safe_remove(bucket_path)
  if contiguous_range_set:
    logging.info(
        'Processing region %s:%s-%s:%s',
        contiguous_range_set[0].reference_name,
        contiguous_range_set[0].start,
        contiguous_range_set[-1].reference_name,
        contiguous_range_set[-1].end,
    )
  logging.info('CVO sorting took %s minutes', (time.time() - start_time) / 60)
  if num_cvo_records == 0:
    return iter([])

  logging.info('Transforming call_variants_output to variants.')
  independent_variants = _transform_call_variants_output_to_variants(
      input_sorted_tfrecord_path=temp_file_name,
      sample_name=sample_name,
  )
  variant_generator = haplotypes.maybe_resolve_conflicting_variants(
      independent_variants, qual_filter=_QUAL_FILTER.value
  )
  logging.info('Processed %s variants.', num_cvo_records)
  return variant_generator


def _yield_variants_from_temp_files(
    temp_files: Sequence[tempfile._TemporaryFileWrapper],
) -> Iterable[variants_pb2.Variant]:
  """Yields variants from all the temp files in order.

  Args:
    temp_files: a list of NamedTemporaryFiles objects

  Yields:
    variants read in order from the given temp files.
  """
  for temp_file in temp_files:
    for variant in tfrecord.read_tfrecords(
        temp_file.name, proto=variants_pb2.Variant
    ):
      yield variant


def _decide_to_use_csi(contigs: Sequence[reference_pb2.ContigInfo]) -> bool:
  """Return True if CSI index is to be used over tabix index format.

  If the length of any reference chromosomes exceeds 512M
  (here we use 5e8 to keep a safety margin), we will choose csi
  as the index format. Otherwise we use tbi as default.

  Args:
    contigs: list of contigs.

  Returns:
    A boolean variable indicating if the csi format is to be used or not.
  """
  max_chrom_length = max([c.n_bases for c in contigs])
  return max_chrom_length > 5e8


def build_index(vcf_file: str, csi: bool = False) -> None:
  """A helper function for indexing VCF files.

  Args:
    vcf_file: string. Path to the VCF file to be indexed.
    csi: bool. If true, index using the CSI format.
  """

  if csi:
    tabix.build_csi_index(vcf_file, min_shift=14)
  else:
    tabix.build_index(vcf_file)


def get_cvo_paths(cvo_file_spec: str) -> list[str]:
  """Returns sharded filenames for the `cvo_file_spec` parameter."""
  if sharded_file_utils.is_sharded_file_spec(cvo_file_spec):
    # Input is already sharded, so dynamic sharding check is disabled.
    paths = sharded_file_utils.maybe_generate_sharded_filenames(cvo_file_spec)
  else:
    # Input is expected to be dynamically sharded.
    filename_resolver = cvo_file_spec.replace('.tfrecord.gz', '*')
    all_files = sharded_file_utils.glob_list_sharded_file_patterns(
        filename_resolver
    )
    filename_pattern = cvo_file_spec.replace(
        '.tfrecord.gz', '@' + str(len(all_files)) + '.tfrecord.gz'
    )
    paths = sharded_file_utils.maybe_generate_sharded_filenames(
        filename_pattern
    )
    # This check is to make sure all files we glob is exactly the same as the
    # paths we create, otherwise we have multiple file patterns.
    if sorted(all_files) != sorted(paths):
      raise ValueError(
          'Found multiple file patterns in input filename space: ',
          cvo_file_spec,
      )
  return paths


def get_first_cvo_record(
    paths: Sequence[str],
) -> deepvariant_pb2.CallVariantsOutput | None:
  """Returns the first record from the given paths."""
  return dv_utils.get_one_example_from_examples_path(
      ','.join(paths), proto=deepvariant_pb2.CallVariantsOutput
  )


def get_sample_name(cvo_paths: Sequence[str]) -> str:
  """Determines the sample name to be used for the output VCF and gVCF.

  We check the following sources to determine the sample name and use the first
  name available:
    1) CallVariantsOutput
    2) nonvariant site TFRecords
    3) --sample_name flag
    4) default sample name

  Args:
    cvo_paths: file paths to all CVO files.

  Returns:
    sample_name used when writing the output VCF and gVCF.
  """

  record = get_first_cvo_record(cvo_paths)
  gvcf_record = None
  if _NONVARIANT_SITE_TFRECORD_PATH.value:
    gvcf_record = dv_utils.get_one_example_from_examples_path(
        _NONVARIANT_SITE_TFRECORD_PATH.value, proto=variants_pb2.Variant
    )

  if record is not None:
    sample_name = _extract_single_sample_name(record)
    logging.info(
        'Using sample name from call_variants output. Sample name: %s',
        sample_name,
    )
    if _SAMPLE_NAME.value:
      logging.info('--sample_name is set but was not used.')

  elif (
      _NONVARIANT_SITE_TFRECORD_PATH.value and gvcf_record and gvcf_record.calls
  ):
    sample_name = gvcf_record.calls[0].call_set_name
    logging.info(
        (
            'call_variants output is empty, so using sample name from TFRecords'
            ' at --nonvariant_site_tfrecord_path. Sample name: %s'
        ),
        sample_name,
    )
    if _SAMPLE_NAME.value:
      logging.info('--sample_name is set but was not used.')

  elif _SAMPLE_NAME.value:
    sample_name = _SAMPLE_NAME.value
    logging.info(
        (
            'call_variants output and nonvariant TFRecords are empty. Using'
            ' sample name set with --sample_name. Sample name: %s'
        ),
        sample_name,
    )

  else:
    sample_name = dv_constants.DEFAULT_SAMPLE_NAME
    logging.info(
        (
            'Could not determine sample name and --sample_name is unset. Using'
            ' the default sample name. Sample name: %s'
        ),
        sample_name,
    )
  return sample_name


def _merge_phasing_blocks(
    input_path: str,
    switches_output_path: str,
    output_path: str,
) -> None:
  """Reads the phased reads TSV file and loads them into a dictionary.

  Args:
    input_path: path to the phased reads TSV file.
    switches_output_path: path to the switches output TSV file.
    output_path: path to the output TSV file.
  """

  merger = merge_phased_reads_lib.Merger()
  merger.load_from_files(input_path)
  merger.merge_reads(switches_output_path)
  merger.correct_and_print_read_stats(output_path)


def run_postprocess_variants_on_region(
    output_vcf: str,
    output_gvcf: str,
    partition: Sequence[range_struct.RangeStruct],
    contigs: Sequence[reference_pb2.ContigInfo],
    all_cvo_paths: Sequence[str],
    header: variants_pb2.VcfHeader,
    is_empty: bool,
    sample_name: str,
    emit_variants_as_tfrecords: bool,
    output_tfrecord_file: str,
    pre_routed_cvo: bool = False,
    pre_routed_nonvariant_paths: Sequence[str] | None = None,
) -> None:
  """Runs postprocess_variants on the given partition.

  If the partition is empty, we process all CVO records. If the partition is not
  empty, we process only the CVO records in the partition.

  Args:
    output_vcf: path to the output VCF file.
    output_gvcf: path to the output gVCF file.
    partition: a list of nucleus.RangeStruct objects.
    contigs: all contigs from ref
    all_cvo_paths: paths to all CVO files (or pre-routed bucket files for this
      partition when `pre_routed_cvo` is True).
    header: the VCF header
    is_empty: if the partition is empty.
    sample_name: the sample name to use for the output VCF and gVCF.
    emit_variants_as_tfrecords: if True, emit variants as TFRecords.
    output_tfrecord_file: path to the output TFRecord file.
    pre_routed_cvo: if True, `all_cvo_paths` are pre-bucketed for `partition`.
    pre_routed_nonvariant_paths: optional pre-bucketed non-variant gVCF TFRecord
      bucket files restricted to `partition`.

  Returns:
    None (the output is written to the output_vcf and output_gvcf files).
  """
  temp = tempfile.NamedTemporaryFile(dir=_get_temp_dir())
  start_time = time.time()
  if not is_empty:
    variant_generator = process_contiguous_partition(
        partition,
        contigs,
        all_cvo_paths,
        temp.name,
        sample_name,
        pre_routed=pre_routed_cvo,
    )
    pon_reader = (
        vcf.VcfReader(_PON_FILTERING.value) if _PON_FILTERING.value else None
    )
    if pon_reader is not None:
      variant_generator = add_pon_filter(
          variant_generator, pon_reader, pon_min_af=_PON_MIN_AF.value
      )
  else:
    logging.info('call_variants_output is empty. Writing out empty VCF.')
    variant_generator = iter([])
  logging.info(
      'Processing variants (and writing to temporary files) took %s minutes',
      (time.time() - start_time) / 60,
  )

  if emit_variants_as_tfrecords:
    tfrecord.write_tfrecords(
        variant_generator,
        output_tfrecord_file,
        compression_type='',
    )
  else:
    emit_variants_to_vcf(
        output_vcf,
        output_gvcf,
        header,
        partition,
        variant_generator,
        pre_routed_nonvariant_paths=pre_routed_nonvariant_paths,
        contigs=contigs,
    )
  temp.close()


def emit_variants_to_vcf(
    output_vcf: str,
    output_gvcf: str,
    header: variants_pb2.VcfHeader,
    partition: Sequence[range_struct.RangeStruct],
    variant_generator: Iterator[variants_pb2.Variant],
    variant_tfrecord_path: str = '',
    pre_routed_nonvariant_paths: Sequence[str] | None = None,
    contigs: Sequence[reference_pb2.ContigInfo] | None = None,
) -> None:
  """Writes variants either from an iterator or a TFRecord file to VCF/gVCF.

  Args:
    output_vcf: path to the output VCF file.
    output_gvcf: path to the output gVCF file.
    header: the VCF header
    partition: a list of nucleus.RangeStruct objects.
    variant_generator: an iterator of variants to write to the VCF file.
    variant_tfrecord_path: path to the variant TFRecord file.
    pre_routed_nonvariant_paths: optional pre-bucketed non-variant gVCF TFRecord
      bucket files restricted to `partition`. Passing `None` falls back to
      scanning all unrouted shards from `--nonvariant_site_tfrecord_path`;
      passing an empty sequence `[]` indicates pre-routing found zero
      non-variant records for `partition`.
    contigs: optional reference ContigInfo sequence used to sort
      `pre_routed_nonvariant_paths` into a single sorted TFRecord.
  """
  start_time = time.time()
  if not _NONVARIANT_SITE_TFRECORD_PATH.value:
    if _PROCESS_SOMATIC.value:
      logging.info('Writing variants to somatic VCF.')
    else:
      logging.info('Writing variants to VCF.')
    if variant_tfrecord_path:
      variant_generator = tfrecord.read_tfrecords(
          variant_tfrecord_path, variants_pb2.Variant
      )
    write_variants_to_vcf(
        variant_iterable=variant_generator,
        output_vcf_path=output_vcf,
        header=header,
    )
    logging.info(
        'VCF creation took %s minutes', (time.time() - start_time) / 60
    )
  else:
    with contextlib.ExitStack() as stack:
      if not variant_tfrecord_path:
        tmp_variant_file = stack.enter_context(
            dump_variants_to_temp_file(variant_generator)
        )
        variant_tfrecord_path = tmp_variant_file.name

      if pre_routed_nonvariant_paths is not None:
        if not pre_routed_nonvariant_paths:
          nonvariant_paths_for_merge = []
        else:
          if contigs is None:
            raise ValueError(
                'contigs must be provided when pre_routed_nonvariant_paths is'
                ' non-empty.'
            )
          # Keep the sorted file and the external-sort chunks inside the
          # bucket directory, so the parent's TemporaryDirectory removes them
          # even if this worker dies mid-sort.
          scratch_dir = os.path.dirname(pre_routed_nonvariant_paths[0])
          sorted_gvcf_path = os.path.join(
              scratch_dir,
              'sorted_' + os.path.basename(pre_routed_nonvariant_paths[0]),
          )
          stack.callback(_safe_remove, sorted_gvcf_path)
          postprocess_variants_lib.sort_variant_tfrecords(
              contigs,
              pre_routed_nonvariant_paths,
              sorted_gvcf_path,
              scratch_dir=scratch_dir,
          )
          for bucket_path in pre_routed_nonvariant_paths:
            _safe_remove(bucket_path)
          nonvariant_paths_for_merge = [sorted_gvcf_path]
      else:
        nonvariant_paths_for_merge = tfrecord.expanded_paths_if_sharded(
            _NONVARIANT_SITE_TFRECORD_PATH.value
        )

      merge_variants.merge_and_write_variants_and_nonvariants(
          _ONLY_KEEP_PASS.value,
          variant_tfrecord_path,
          nonvariant_paths_for_merge,
          _REF.value,
          output_vcf,
          output_gvcf,
          header,
          partition,
          _PROCESS_SOMATIC.value,
      )
    logging.info(
        'VCF and gVCF creation took %s minutes.',
        (time.time() - start_time) / 60,
    )


def _emit_stitched_partition_to_vcf(
    output_vcf: str,
    output_gvcf: str,
    header: variants_pb2.VcfHeader,
    partition: Sequence[range_struct.RangeStruct],
    variant_tfrecord_path: str,
    pre_routed_nonvariant_paths: Sequence[str] | None,
    contigs: Sequence[reference_pb2.ContigInfo],
) -> None:
  """Top-level ProcessPoolExecutor worker emitting a stitched partition VCF.

  Args:
    output_vcf: Destination path for the partition VCF shard.
    output_gvcf: Destination path for the partition gVCF shard.
    header: VCF header proto.
    partition: Genomic intervals belonging to this partition.
    variant_tfrecord_path: Path to the phase-stitched Variant TFRecord shard.
    pre_routed_nonvariant_paths: Pre-bucketed non-variant gVCF TFRecord paths
      for this partition, or None.
    contigs: Reference ContigInfo sequence for sorting gVCF buckets.
  """
  emit_variants_to_vcf(
      output_vcf,
      output_gvcf,
      header,
      partition,
      iter([]),
      variant_tfrecord_path=variant_tfrecord_path,
      pre_routed_nonvariant_paths=pre_routed_nonvariant_paths,
      contigs=contigs,
  )


def _get_mp_context() -> mp_context.BaseContext:
  """Returns a multiprocessing BaseContext for ProcessPoolExecutor.

  Returns:
    A `multiprocessing.context.BaseContext` supporting worker pool creation.
  """
  if isinstance(multiprocessing, types.ModuleType):
    return multiprocessing.get_context()
  return multiprocessing


def _snapshot_postprocess_flags() -> dict[str, object]:
  """Captures resolved postprocessing flag values for child worker processes.

  Ensures `ABSL_FORKSERVER` and `spawn` worker processes inherit in-memory flag
  overrides applied in `main()` (e.g. `apply_flags_for_postprocessing` from
  `--checkpoint_json`), imported postprocessing flags (`haplotypes` and
  `logging_level`), and `flagsaver` overrides in unit tests even after
  `g3_multiprocessing` mutates `sys.argv[0]`.

  Returns:
    Mapping from flag name to resolved flag value for postprocessing workers.
  """
  tracked_flags = [
      *[v for v in globals().values() if isinstance(v, flags.FlagHolder)],
      *flags.FLAGS.get_flags_for_module(haplotypes),
      *flags.FLAGS.get_flags_for_module(logging_level),
  ]
  return {
      f.name: flags.FLAGS[f.name].value
      for f in tracked_flags
      if f.name in flags.FLAGS
  }


def _init_worker_flags(flag_values: dict[str, object]) -> None:
  """Initializes worker process flags to match the parent process state.

  Args:
    flag_values: Mapping from flag name to resolved value captured in parent.
  """
  flags.FLAGS.mark_as_parsed()
  for name, value in flag_values.items():
    if name in flags.FLAGS:
      flags.FLAGS[name].value = value


def _compute_safe_router_threads(
    max_workers: int,
    num_inputs: int,
    num_partitions: int,
) -> int:
  """Computes a router thread count bounded by open file-descriptor limits.

  Raises the soft `RLIMIT_NOFILE` toward the hard limit (up to 65536) when
  permitted by the OS, then caps concurrent C++ router threads so `num_routers *
  (num_partitions + 2) + 256` never exceeds the active soft `RLIMIT_NOFILE`.

  Args:
    max_workers: Requested maximum worker count.
    num_inputs: Number of input TFRecord shards to route.
    num_partitions: Number of destination partition buckets per router thread.

  Returns:
    Safe router thread count in `[1, 16]`.
  """
  desired = min(max(1, max_workers), max(1, num_inputs), 16)
  try:
    soft_limit, hard_limit = resource.getrlimit(resource.RLIMIT_NOFILE)
    target_soft = (
        65536
        if hard_limit == resource.RLIM_INFINITY
        else min(max(soft_limit, 65536), hard_limit)
    )
    if soft_limit != resource.RLIM_INFINITY and soft_limit < target_soft:
      try:
        resource.setrlimit(resource.RLIMIT_NOFILE, (target_soft, hard_limit))
        soft_limit = target_soft
      except (OSError, ValueError):
        pass
    if soft_limit != resource.RLIM_INFINITY:
      usable_fds = max(1, soft_limit - 256)
      fds_per_router = max(1, num_partitions + 2)
      max_by_fds = max(1, usable_fds // fds_per_router)
      return min(desired, max_by_fds)
  except (OSError, ValueError):
    pass
  return desired


def _split_into_contiguous_chunks(
    items: Sequence[str], num_chunks: int
) -> list[list[str]]:
  """Splits `items` into `num_chunks` contiguous, near-equal, ordered chunks.

  Contiguous (rather than round-robin) assignment means concatenating the
  chunks in order reproduces `items` exactly. Routed buckets are concatenated
  in router order, so records keep the original shard order and stable-sort
  tie-breaking does not depend on the number of router threads.

  Args:
    items: Ordered items to split.
    num_chunks: Number of chunks to return; must be >= 1.

  Returns:
    List of `num_chunks` lists whose concatenation equals `items`. Chunk sizes
    differ by at most one; trailing chunks are empty when `num_chunks >
    len(items)`.
  """
  base, extra = divmod(len(items), num_chunks)
  chunks = []
  start = 0
  for chunk_idx in range(num_chunks):
    size = base + (1 if chunk_idx < extra else 0)
    chunks.append(list(items[start : start + size]))
    start += size
  return chunks


def _preroute_tfrecords_to_partitions(
    *,
    input_paths: Sequence[str],
    partitions: Sequence[Sequence[range_struct.RangeStruct]],
    bucket_dir: str,
    prefix: str,
    max_workers: int,
    route_fn: Callable[
        [
            Sequence[str],
            Sequence[Sequence[range_struct.RangeStruct]],
            Sequence[str],
        ],
        Sequence[int],
    ],
) -> list[list[str]]:
  """Routes input TFRecords into per-partition uncompressed buckets in 1 pass.

  Reads each input TFRecord file once across up to 16 parallel C++ router
  threads (with the Python GIL released), avoiding `O(num_partitions)` duplicate
  GZIP decompression and preventing multi-GB per-worker in-memory vectors.

  Input files are assigned to router threads in contiguous ranges, so each
  partition's buckets, read in the returned order, preserve the input order.

  Buckets are uncompressed: `bucket_dir` needs room for the full uncompressed
  size of all routed records (several times the GZIP-compressed input size).

  Args:
    input_paths: Input TFRecord shard paths to route.
    partitions: Partition range lists defining each target bucket.
    bucket_dir: Temporary directory where bucket TFRecords are written.
    prefix: Filename prefix (`'cvo'` or `'gvcf'`) for bucket files.
    max_workers: Maximum parallel router threads to use.
    route_fn: C++ pybind routing function (`route_single_site_tfrecords` or
      `route_variant_tfrecords`).

  Returns:
    List of length `len(partitions)`, where entry `p` is the ordered list of
    non-empty uncompressed bucket TFRecord paths belonging to partition `p`.
  """
  num_partitions = len(partitions)
  routed_by_partition: list[list[str]] = [[] for _ in range(num_partitions)]
  if not input_paths or num_partitions == 0:
    return routed_by_partition

  num_routers = _compute_safe_router_threads(
      max_workers=max_workers,
      num_inputs=len(input_paths),
      num_partitions=num_partitions,
  )
  chunks = _split_into_contiguous_chunks(input_paths, num_routers)

  chunk_bucket_paths: list[list[str]] = []
  for router_idx in range(num_routers):
    chunk_bucket_paths.append([
        os.path.join(
            bucket_dir, f'{prefix}_r{router_idx:02d}_p{part_idx:04d}.tfrecord'
        )
        for part_idx in range(num_partitions)
    ])

  start_time = time.time()
  with concurrent.futures.ThreadPoolExecutor(max_workers=num_routers) as pool:
    futures = [
        pool.submit(route_fn, chunks[r], partitions, chunk_bucket_paths[r])
        for r in range(num_routers)
    ]
    chunk_counts = [fut.result() for fut in futures]

  total_routed = 0
  for router_idx, counts in enumerate(chunk_counts):
    for part_idx, count in enumerate(counts):
      if count > 0:
        routed_by_partition[part_idx].append(
            chunk_bucket_paths[router_idx][part_idx]
        )
        total_routed += count

  logging.info(
      'Pre-routed %d %s records from %d files into %d partitions using %d'
      ' threads in %.2f minutes.',
      total_routed,
      prefix,
      len(input_paths),
      num_partitions,
      num_routers,
      (time.time() - start_time) / 60.0,
  )
  return routed_by_partition


def stitch_phase_sets(
    *,
    tfrecord_paths: Sequence[str],
    switches_output_path: str,
    output_tfrecord_paths: Sequence[str],
) -> None:
  """Stitches the phase sets of the variants in the tfrecord files."""
  postprocess_variants_lib.stitch_phase_sets(
      tfrecord_paths, switches_output_path, output_tfrecord_paths
  )


def _safe_remove(path: str) -> None:
  """Removes a file, ignoring errors if it doesn't exist."""
  try:
    os.remove(path)
  except FileNotFoundError:
    pass


def _wait_for_futures_or_cancel(
    executor: concurrent.futures.Executor,
    futures: Sequence[concurrent.futures.Future[object]],
) -> None:
  """Waits for `futures`, failing fast when any of them raises.

  Leaving a `with ProcessPoolExecutor` block on an exception calls
  `shutdown(wait=True)` without cancelling, so every queued partition would
  still run to completion before the error surfaced. This cancels all pending
  work first, then re-raises the first error.

  Args:
    executor: Executor that owns `futures`.
    futures: Futures to wait for.

  Raises:
    Exception: The first exception raised by any future.
  """
  try:
    for fut in concurrent.futures.as_completed(futures):
      fut.result()
  except BaseException:
    executor.shutdown(wait=False, cancel_futures=True)
    raise


def _process_partitions_in_parallel(
    *,
    contigs: Sequence[reference_pb2.ContigInfo],
    all_cvo_paths: Sequence[str],
    header: variants_pb2.VcfHeader,
    is_empty: bool,
    sample_name: str,
    emit_variants_as_tfrecords: bool,
    temp_vcf_paths: Sequence[str],
    temp_gvcf_paths: Sequence[str],
    temp_tfrecord_paths: Sequence[str],
    temp_tfrecord_output_paths: Sequence[str],
    partitions: Sequence[Sequence[range_struct.RangeStruct]],
    num_partitions: int,
    switches_output_path: str,
    routed_cvo_by_partition: Sequence[Sequence[str]] | None = None,
    routed_gvcf_by_partition: Sequence[Sequence[str]] | None = None,
) -> None:
  """Processes multiple partitions in parallel with crash-safe supervision.

  Uses `concurrent.futures.ProcessPoolExecutor` instead of
  `multiprocessing.Pool` so an unexpected child `SIGKILL` (e.g. OOM) raises
  `BrokenProcessPool` immediately rather than deadlocking
  `starmap_async().get()`.

  Args:
    contigs: Reference ContigInfo messages defining chromosomal sort order.
    all_cvo_paths: Fallback unrouted CallVariantsOutput shard paths.
    header: VCF header proto.
    is_empty: True when all CallVariantsOutput inputs contain zero records.
    sample_name: Sample name to use for the output VCF and gVCF.
    emit_variants_as_tfrecords: If True, write intermediate Variant TFRecords
      for cross-partition phase stitching before final VCF/gVCF emission.
    temp_vcf_paths: Per-partition destination VCF shard file paths.
    temp_gvcf_paths: Per-partition destination gVCF shard file paths.
    temp_tfrecord_paths: Per-partition intermediate Variant TFRecord file paths.
    temp_tfrecord_output_paths: Per-partition stitched Variant TFRecord paths.
    partitions: Genomic range lists defining each partition.
    num_partitions: Total number of partitions.
    switches_output_path: Path to phase switches TSV file written by
      `_merge_phasing_blocks` and consumed by `stitch_phase_sets`.
    routed_cvo_by_partition: Optional pre-bucketed CVO TFRecord path lists per
      partition. `None` falls back to scanning `all_cvo_paths`; an empty entry
      `[]` indicates pre-routing found zero CVO records for that partition.
    routed_gvcf_by_partition: Optional pre-bucketed non-variant gVCF TFRecord
      path lists per partition. `None` falls back to scanning unrouted gVCF
      shards; an empty entry `[]` indicates zero gVCF records in that partition.
  """
  logging.info(
      'Running postprocess_variants with parallelism using %s CPUs over'
      ' %s partitions.',
      _CPUS.value,
      num_partitions,
  )
  pre_routed_cvo = routed_cvo_by_partition is not None
  with concurrent.futures.ProcessPoolExecutor(
      max_workers=_CPUS.value,
      mp_context=_get_mp_context(),
      initializer=_init_worker_flags,
      initargs=(_snapshot_postprocess_flags(),),
  ) as executor:
    futures = []
    for task_id in range(num_partitions):
      task_cvo_paths = (
          routed_cvo_by_partition[task_id]
          if routed_cvo_by_partition is not None
          else all_cvo_paths
      )
      task_gvcf_paths = (
          None
          if emit_variants_as_tfrecords or routed_gvcf_by_partition is None
          else routed_gvcf_by_partition[task_id]
      )
      futures.append(
          executor.submit(
              run_postprocess_variants_on_region,
              temp_vcf_paths[task_id],
              temp_gvcf_paths[task_id],
              partitions[task_id],
              contigs,
              task_cvo_paths,
              header,
              is_empty,
              sample_name,
              emit_variants_as_tfrecords,
              temp_tfrecord_paths[task_id],
              pre_routed_cvo,
              task_gvcf_paths,
          )
      )
    _wait_for_futures_or_cancel(executor, futures)

    if emit_variants_as_tfrecords:
      stitch_phase_sets(
          tfrecord_paths=temp_tfrecord_paths,
          switches_output_path=switches_output_path,
          output_tfrecord_paths=temp_tfrecord_output_paths,
      )
      emit_futures = []
      for task_id in range(num_partitions):
        task_gvcf_paths = (
            routed_gvcf_by_partition[task_id]
            if routed_gvcf_by_partition is not None
            else None
        )
        emit_futures.append(
            executor.submit(
                _emit_stitched_partition_to_vcf,
                temp_vcf_paths[task_id],
                temp_gvcf_paths[task_id],
                header,
                partitions[task_id],
                temp_tfrecord_output_paths[task_id],
                task_gvcf_paths,
                contigs,
            )
        )
      _wait_for_futures_or_cancel(executor, emit_futures)


def _process_partitions_sequentially(
    *,
    contigs: Sequence[reference_pb2.ContigInfo],
    all_cvo_paths: Sequence[str],
    header: variants_pb2.VcfHeader,
    is_empty: bool,
    sample_name: str,
    emit_variants_as_tfrecords: bool,
    temp_vcf_paths: Sequence[str],
    temp_gvcf_paths: Sequence[str],
    temp_tfrecord_paths: Sequence[str],
    temp_tfrecord_output_paths: Sequence[str],
    partitions: Sequence[Sequence[range_struct.RangeStruct]],
    num_partitions: int,
    switches_output_path: str,
    routed_cvo_by_partition: Sequence[Sequence[str]] | None = None,
    routed_gvcf_by_partition: Sequence[Sequence[str]] | None = None,
) -> None:
  """Processes multiple partitions sequentially in a single process.

  Args:
    contigs: Reference ContigInfo messages defining chromosomal sort order.
    all_cvo_paths: Fallback unrouted CallVariantsOutput shard paths.
    header: VCF header proto.
    is_empty: True when all CallVariantsOutput inputs contain zero records.
    sample_name: Sample name to use for the output VCF and gVCF.
    emit_variants_as_tfrecords: If True, write intermediate Variant TFRecords
      for cross-partition phase stitching before final VCF/gVCF emission.
    temp_vcf_paths: Per-partition destination VCF shard file paths.
    temp_gvcf_paths: Per-partition destination gVCF shard file paths.
    temp_tfrecord_paths: Per-partition intermediate Variant TFRecord file paths.
    temp_tfrecord_output_paths: Per-partition stitched Variant TFRecord paths.
    partitions: Genomic range lists defining each partition.
    num_partitions: Total number of partitions.
    switches_output_path: Path to phase switches TSV file written by
      `_merge_phasing_blocks` and consumed by `stitch_phase_sets`.
    routed_cvo_by_partition: Optional pre-bucketed CVO TFRecord path lists per
      partition. `None` falls back to scanning `all_cvo_paths`; an empty entry
      `[]` indicates pre-routing found zero CVO records for that partition.
    routed_gvcf_by_partition: Optional pre-bucketed non-variant gVCF TFRecord
      path lists per partition. `None` falls back to scanning unrouted gVCF
      shards; an empty entry `[]` indicates zero gVCF records in that partition.
  """
  logging.info(
      'Running postprocess_variants sequentially over %s partitions.',
      num_partitions,
  )
  pre_routed_cvo = routed_cvo_by_partition is not None
  for task_id in range(num_partitions):
    task_cvo_paths = (
        routed_cvo_by_partition[task_id]
        if routed_cvo_by_partition is not None
        else all_cvo_paths
    )
    task_gvcf_paths = (
        None
        if emit_variants_as_tfrecords or routed_gvcf_by_partition is None
        else routed_gvcf_by_partition[task_id]
    )
    run_postprocess_variants_on_region(
        temp_vcf_paths[task_id],
        temp_gvcf_paths[task_id],
        partitions[task_id],
        contigs,
        task_cvo_paths,
        header,
        is_empty,
        sample_name,
        emit_variants_as_tfrecords,
        temp_tfrecord_paths[task_id],
        pre_routed_cvo=pre_routed_cvo,
        pre_routed_nonvariant_paths=task_gvcf_paths,
    )
  if emit_variants_as_tfrecords:
    stitch_phase_sets(
        tfrecord_paths=temp_tfrecord_paths,
        switches_output_path=switches_output_path,
        output_tfrecord_paths=temp_tfrecord_output_paths,
    )
    for task_id in range(num_partitions):
      task_gvcf_paths = (
          routed_gvcf_by_partition[task_id]
          if routed_gvcf_by_partition is not None
          else None
      )
      emit_variants_to_vcf(
          temp_vcf_paths[task_id],
          temp_gvcf_paths[task_id],
          header,
          partitions[task_id],
          iter([]),
          temp_tfrecord_output_paths[task_id],
          pre_routed_nonvariant_paths=task_gvcf_paths,
          contigs=contigs,
      )


def run_postprocessing_over_multiple_partitions(
    *,
    contigs: Sequence[reference_pb2.ContigInfo],
    all_cvo_paths: Sequence[str],
    header: variants_pb2.VcfHeader,
    is_empty: bool,
    sample_name: str,
    switches_output_path: str,
) -> None:
  """Runs postprocessing over multiple partitions with single-pass pre-routing.

  Args:
    contigs: all contigs from ref
    all_cvo_paths: paths to all CVO files
    header: the VCF header
    is_empty: if the partition is empty.
    sample_name: the sample name to use for the output VCF and gVCF.
    switches_output_path: path to phase switches file (written by
      merge_phasing_blocks, read by stitch_phase_sets).
  """
  calling_regions = calling_regions_utils.build_calling_regions(
      contigs=contigs,
      regions_to_include=calling_regions_utils.parse_regions_flag(
          _REGIONS.value
      ),
      regions_to_exclude=[],
      ref_n_regions=[],
  )
  target_partitions = max(
      1,
      _NUM_PARTITIONS.value,
      _CPUS.value * 2 if _CPUS.value > 1 else _CPUS.value,
  )
  total_bps = sum(max(0, r.end - r.start) for r in calling_regions)
  if total_bps > 0:
    target_partitions = max(1, min(target_partitions, total_bps))
  else:
    target_partitions = 1
  partitions = calling_regions_utils.partition_calling_regions(
      calling_regions, num_partitions=target_partitions
  )
  num_partitions = len(partitions)
  emit_variants_as_tfrecords = bool(_PHASED_READS_INPUT_PATH.value)

  temp_root = _get_temp_dir()
  with tempfile.TemporaryDirectory(
      prefix='postprocess_parts_', dir=temp_root
  ) as part_dir:
    temp_vcf_paths = [
        os.path.join(part_dir, f'part_{i:04d}.vcf.gz')
        for i in range(num_partitions)
    ]
    temp_gvcf_paths = [
        os.path.join(part_dir, f'part_{i:04d}.g.vcf.gz')
        for i in range(num_partitions)
    ]
    temp_tfrecord_paths = [
        os.path.join(part_dir, f'part_{i:04d}.tfrecord')
        for i in range(num_partitions)
    ]
    temp_tfrecord_output_paths = [
        os.path.join(part_dir, f'part_{i:04d}.stitched.tfrecord')
        for i in range(num_partitions)
    ]

    with tempfile.TemporaryDirectory(
        prefix='postprocess_buckets_', dir=temp_root
    ) as bucket_dir:
      router_workers = max(1, _CPUS.value)
      # With a single partition there is nothing to route: every record
      # belongs to it, so pre-routing would only copy all inputs to temporary
      # disk and force an external sort of the whole gVCF. Use the streaming
      # fallback (`None`) instead.
      use_prerouting = num_partitions > 1
      if use_prerouting:
        logging.info(
            'Pre-routing records into uncompressed per-partition buckets under'
            ' %s. This needs temporary disk space for the full uncompressed'
            ' size of the CallVariantsOutput and gVCF records; set --temp_dir'
            ' or TMPDIR to a disk-backed directory with enough space if'
            ' needed.',
            bucket_dir,
        )
      if not use_prerouting:
        routed_cvo_by_partition = None
      elif is_empty:
        routed_cvo_by_partition = [[] for _ in range(num_partitions)]
      else:
        routed_cvo_by_partition = _preroute_tfrecords_to_partitions(
            input_paths=all_cvo_paths,
            partitions=partitions,
            bucket_dir=bucket_dir,
            prefix='cvo',
            max_workers=router_workers,
            route_fn=postprocess_variants_lib.route_single_site_tfrecords,
        )
      routed_gvcf_by_partition = None
      if use_prerouting and _NONVARIANT_SITE_TFRECORD_PATH.value:
        nonvariant_paths = tfrecord.expanded_paths_if_sharded(
            _NONVARIANT_SITE_TFRECORD_PATH.value
        )
        routed_gvcf_by_partition = _preroute_tfrecords_to_partitions(
            input_paths=nonvariant_paths,
            partitions=partitions,
            bucket_dir=bucket_dir,
            prefix='gvcf',
            max_workers=router_workers,
            route_fn=postprocess_variants_lib.route_variant_tfrecords,
        )

      if _CPUS.value > 1:
        _process_partitions_in_parallel(
            contigs=contigs,
            all_cvo_paths=all_cvo_paths,
            header=header,
            is_empty=is_empty,
            sample_name=sample_name,
            emit_variants_as_tfrecords=emit_variants_as_tfrecords,
            temp_vcf_paths=temp_vcf_paths,
            temp_gvcf_paths=temp_gvcf_paths,
            temp_tfrecord_paths=temp_tfrecord_paths,
            temp_tfrecord_output_paths=temp_tfrecord_output_paths,
            partitions=partitions,
            num_partitions=num_partitions,
            switches_output_path=switches_output_path,
            routed_cvo_by_partition=routed_cvo_by_partition,
            routed_gvcf_by_partition=routed_gvcf_by_partition,
        )
      else:
        _process_partitions_sequentially(
            contigs=contigs,
            all_cvo_paths=all_cvo_paths,
            header=header,
            is_empty=is_empty,
            sample_name=sample_name,
            emit_variants_as_tfrecords=emit_variants_as_tfrecords,
            temp_vcf_paths=temp_vcf_paths,
            temp_gvcf_paths=temp_gvcf_paths,
            temp_tfrecord_paths=temp_tfrecord_paths,
            temp_tfrecord_output_paths=temp_tfrecord_output_paths,
            partitions=partitions,
            num_partitions=num_partitions,
            switches_output_path=switches_output_path,
            routed_cvo_by_partition=routed_cvo_by_partition,
            routed_gvcf_by_partition=routed_gvcf_by_partition,
        )

    _concat_vcf(_OUTFILE.value, temp_vcf_paths)  # pyrefly: ignore[bad-argument-type]
    if _NONVARIANT_SITE_TFRECORD_PATH.value:
      _concat_vcf(_GVCF_OUTFILE.value, temp_gvcf_paths)  # pyrefly: ignore[bad-argument-type]


def run_postprocessing_without_partitioning(
    *,
    contigs: Sequence[reference_pb2.ContigInfo],
    all_cvo_paths: Sequence[str],
    header: variants_pb2.VcfHeader,
    is_empty: bool,
    sample_name: str,
    switches_output_path: str,
) -> None:
  """Runs postprocessing without any partitioning.

  Args:
    contigs: all contigs from ref
    all_cvo_paths: paths to all CVO files
    header: the VCF header
    is_empty: if the partition is empty.
    sample_name: the sample name to use for the output VCF and gVCF.
    switches_output_path: path to phase switches file (written by
      merge_phasing_blocks, read by stitch_phase_sets).

  Returns:
    None (the output is written to the output_vcf and output_gvcf files).
  """
  logging.info(
      'Running postprocess_variants without parallelism or partitions.'
  )
  emit_variants_as_tfrecords = bool(_PHASED_READS_INPUT_PATH.value)
  temp_root = _get_temp_dir()
  tmp_tfrecord_file = None
  tmp_tfrecord_file_name = ''
  if emit_variants_as_tfrecords:
    tmp_tfrecord_file = tempfile.NamedTemporaryFile(
        suffix='.tfrecord', dir=temp_root
    )
    tmp_tfrecord_file_name = tmp_tfrecord_file.name
  run_postprocess_variants_on_region(
      _OUTFILE.value,  # pyrefly: ignore[bad-argument-type]
      _GVCF_OUTFILE.value,  # pyrefly: ignore[bad-argument-type]
      [],
      contigs,
      all_cvo_paths,
      header,
      is_empty,
      sample_name,
      emit_variants_as_tfrecords,
      tmp_tfrecord_file_name,
  )
  if emit_variants_as_tfrecords:
    output_tfrecord_file = tempfile.NamedTemporaryFile(
        suffix='.tfrecord', dir=temp_root
    )
    stitch_phase_sets(
        tfrecord_paths=[tmp_tfrecord_file_name],
        switches_output_path=switches_output_path,
        output_tfrecord_paths=[output_tfrecord_file.name],
    )
    emit_variants_to_vcf(
        _OUTFILE.value,  # pyrefly: ignore[bad-argument-type]
        _GVCF_OUTFILE.value,  # pyrefly: ignore[bad-argument-type]
        header,
        [],
        iter([]),
        output_tfrecord_file.name,
    )
    output_tfrecord_file.close()
    if tmp_tfrecord_file:
      tmp_tfrecord_file.close()


def apply_flags_for_postprocessing(flags_obj):
  """Read flags for postprocessing from the model.example_info.json file.

  Args:
    flags_obj: The flag values object.
  """
  if not flags_obj.checkpoint_json:
    return

  logging.info(
      'Reading flags_for_postprocessing from %s', flags_obj.checkpoint_json
  )
  with tf.io.gfile.GFile(flags_obj.checkpoint_json, 'r') as fin:
    flags_map = json.load(fin).get('flags_for_postprocessing', {})

  if flags_map:
    logging.info(
        'Flags for postprocessing:\n%s',
        '\n'.join([f'{k}: {v}' for k, v in flags_map.items()]),
    )

  for flag_name, flag_value in flags_map.items():
    if flag_name not in flags_obj:
      logging.warning(
          'Flag "%s" from json is not defined as an application flag.',
          flag_name,
      )
      continue

    flag = flags_obj[flag_name]
    if flag.present:
      if flag.value != flag_value:
        logging.warning(
            'Flag %s is specified in model.example_info.json [%s] but '
            'overridden by command line with value [%s]',
            flag_name,
            flag_value,
            flag.value,
        )
      continue

    flag.value = flag_value


def main(argv=()):
  with errors.clean_commandline_error_exit():
    apply_flags_for_postprocessing(flags.FLAGS)

    if len(argv) > 1:
      errors.log_and_raise(
          'Command line parsing failure: postprocess_variants does not accept '
          'positional arguments but some are present on the command line: '
          '"{}".'.format(str(argv)),
          errors.CommandLineError,
      )
    del argv  # Unused.

    if (not _NONVARIANT_SITE_TFRECORD_PATH.value) != (not _GVCF_OUTFILE.value):
      errors.log_and_raise(
          (
              'gVCF creation requires both nonvariant_site_tfrecord_path and '
              'gvcf_outfile flags to be set.'
          ),
          errors.CommandLineError,
      )

    if _CPUS.value > 1 and 0 < _NUM_PARTITIONS.value < 2 * _CPUS.value:
      logging.warning(
          '--num_partitions=%s is less than 2 * --cpus. Using 2 * --cpus=%s'
          ' partitions instead.',
          _NUM_PARTITIONS.value,
          2 * _CPUS.value,
      )

    proto_utils.uses_fast_cpp_protos_or_die()
    logging_level.set_from_flag()

    fasta_reader = pysam.FastaFile(
        filename=_pysam_resolve_file_path(_REF.value)  # pyrefly: ignore[bad-argument-type]
    )
    contigs = []
    for reference_index in range(fasta_reader.nreferences):
      contigs.append(
          reference_pb2.ContigInfo(
              name=fasta_reader.references[reference_index],
              n_bases=fasta_reader.lengths[reference_index],
              pos_in_fasta=reference_index,
          )
      )

    cvo_paths = get_cvo_paths(_INFILE.value)  # pyrefly: ignore[bad-argument-type]
    small_model_cvo_paths = []
    if _SMALL_MODEL_CVO_RECORDS.value:
      small_model_cvo_paths = get_cvo_paths(_SMALL_MODEL_CVO_RECORDS.value)
    all_cvo_paths = cvo_paths + small_model_cvo_paths

    sample_name = get_sample_name(all_cvo_paths)
    header = dv_vcf_constants.deepvariant_header(
        contigs=contigs,
        sample_names=[sample_name],
        add_info_candidates=_DEBUG_OUTPUT_ALL_CANDIDATES.value == 'INFO',
        include_model_id=_SMALL_MODEL_CVO_RECORDS.value is not None,
        include_somatic_fields=_PROCESS_SOMATIC.value,
    )
    if _PROCESS_SOMATIC.value:
      header.filters.append(
          variants_pb2.VcfFilterInfo(
              id=dv_vcf_constants.DEEP_VARIANT_GERMLINE,
              description='Non somatic variants',
          )
      )
    if _PON_FILTERING.value:
      if not _PROCESS_SOMATIC.value:
        raise ValueError(
            'PON filtering is only supported for somatic variant calling.'
        )
      header.filters.append(
          variants_pb2.VcfFilterInfo(
              id=dv_vcf_constants.DEEP_VARIANT_PON,
              description='Filtered by Panel of Normals (PON)',
          )
      )
      with vcf.VcfReader(_PON_FILTERING.value) as pon_reader:
        pon_contigs = get_vcf_contigs(pon_reader)
      if pon_contigs.isdisjoint(c.name for c in contigs):
        raise ValueError(
            'None of the contigs in --pon_filtering are in --ref. Check that'
            ' both use the same contig names (for example chr1 vs 1).'
        )

    switches_output_path = ''
    switches_is_temp = False

    try:
      if _PHASED_READS_INPUT_PATH.value:
        # Resolve default paths for switches output.
        # Use unique temp files to avoid collisions when multiple instances run
        # concurrently (see https://github.com/google/deepvariant/issues/1094).
        switches_output_path = _PHASED_READS_SWITCHES_OUTPUT_PATH.value
        switches_is_temp = switches_output_path is None
        if switches_is_temp:
          fd, switches_output_path = tempfile.mkstemp(
              prefix='phased_reads_switches_',
              suffix='.tsv',
              dir=_get_temp_dir(),
          )
          os.close(fd)
        # Corrected reads path is optional diagnostics; only write if
        # explicitly requested.
        corrected_output_path = _PHASED_READS_CORRECTED_OUTPUT_PATH.value or ''
        logging.info(
            'Attempting to merge phasing blocks from %s',
            _PHASED_READS_INPUT_PATH.value,
        )
        logging.info(
            'Writing switches to %s',
            switches_output_path,
        )
        if corrected_output_path:
          logging.info(
              'Writing corrected reads to %s',
              corrected_output_path,
          )
        _merge_phasing_blocks(
            _PHASED_READS_INPUT_PATH.value,
            switches_output_path,
            corrected_output_path,
        )

      is_empty = get_first_cvo_record(all_cvo_paths) is None
      # Run sequentially in the absence of multiple CPUs or partitions.
      if _CPUS.value < 1 and _NUM_PARTITIONS.value < 1:
        run_postprocessing_without_partitioning(
            contigs=contigs,
            all_cvo_paths=all_cvo_paths,
            header=header,
            is_empty=is_empty,
            sample_name=sample_name,
            switches_output_path=switches_output_path,
        )
      else:
        run_postprocessing_over_multiple_partitions(
            contigs=contigs,
            all_cvo_paths=all_cvo_paths,
            header=header,
            is_empty=is_empty,
            sample_name=sample_name,
            switches_output_path=switches_output_path,
        )
      start_time = time.time()
      use_csi = _decide_to_use_csi(contigs)
      if str(_OUTFILE.value).endswith('.gz'):
        build_index(_OUTFILE.value, use_csi)  # pyrefly: ignore[bad-argument-type]
      if _NONVARIANT_SITE_TFRECORD_PATH.value and str(
          _GVCF_OUTFILE.value
      ).endswith('.gz'):
        build_index(_GVCF_OUTFILE.value, use_csi)  # pyrefly: ignore[bad-argument-type]
      logging.info(
          'Indexing VCF and gVCF took %s minutes.',
          (time.time() - start_time) / 60,
      )
    finally:
      # Clean up auto-generated temp files.
      if switches_is_temp:
        _safe_remove(switches_output_path)


if __name__ == '__main__':
  flags.mark_flags_as_required(['infile', 'outfile', 'ref'])
  logging.set_verbosity(logging.INFO)
  logging.get_absl_logger().setLevel(logging.INFO)
  app.run(main)
