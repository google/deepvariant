# Copyright 2021 Google LLC.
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
"""Shared flags and option handling for DeepVariant and DeepTrio."""

import re
import textwrap
from typing import List

from absl import flags
from absl import logging

from deepvariant import calling_regions_utils
from deepvariant import dv_constants
from deepvariant import dv_utils
from deepvariant import exclude_contigs
from deepvariant import make_examples_core
from deepvariant import pileup_image
from deepvariant.protos import deepvariant_pb2
from deepvariant.realigner import realigner
from tensorflow.python.platform import gfile
from third_party.nucleus.io import sharded_file_utils
from third_party.nucleus.protos import reads_pb2
from third_party.nucleus.util import errors

# Sentinel command line flag value indicating no downsampling should occur.
NO_DOWNSAMPLING = 0.0

# Sentinel command line flag value indicating no random ref sites should be
# emitted.
NO_RANDOM_REF = 0.0

# The name used for a sample if one is not specified or present in the reads.
_UNKNOWN_SAMPLE = 'UNKNOWN'

# The extension we add to our examples path to write our MakeExamplesRunInfo
# protobuf.
_RUN_INFO_FILE_EXTENSION = '.run_info.pbtxt'

# Use a default hts_block_size value of 128 MB (see internal for details) to
# improve SAM/BAM reading throughput, particularly on remote filesystems. Do not
# modify this default parameter without a systematic evaluation of the impact
# across a variety of distributed filesystems!
_DEFAULT_HTS_BLOCK_SIZE = 128 * (1024 * 1024)

# Pileup channels that depend on base quality scores. These are automatically
# removed when --strip_base_quality_scores is set. The json file will also be
# saved without the removed channels.
_QUALITY_DEPENDENT_CHANNELS = frozenset({
    'base_quality',
    'avg_base_quality',
    'homopolymer_insertion_quality',
    'homopolymer_deletion_quality',
})

_REF = flags.DEFINE_string(
    'ref',
    None,
    (
        'Required. Genome reference to use. Must have an associated FAI index'
        ' as well. Supports text or gzipped references. Should match the'
        ' reference used to align the BAM file provided to --reads.'
    ),
)
_USE_REF_FOR_CRAM = flags.DEFINE_bool(
    'use_ref_for_cram',
    True,
    (
        'If true, use the --ref argument as the reference file for the CRAM'
        ' file passed to --reads.  In this case, it is required that the'
        ' reference file be located on a local POSIX filesystem. To disable,'
        ' specify --nouse_ref_for_cram.'
    ),
)
_EXAMPLES = flags.DEFINE_string(
    'examples',
    None,
    (
        'Path to write tf.Example protos in TFRecord format. '
        'Required unless --candidates_tsv is specified.'
    ),
)
_CHECKPOINT = flags.DEFINE_string(
    'checkpoint',
    None,
    'Path to the TensorFlow model checkpoint.',
)
_CHECKPOINT_JSON = flags.DEFINE_string(
    'checkpoint_json',
    None,
    (
        'Optional. File path to a model.example_info.json to pair with'
        ' --checkpoint. If not set, we will use the'
        ' model.example_info.json found in the checkpoint directory.'
    ),
)
_CANDIDATES = flags.DEFINE_string(
    'candidates',
    '',
    'Candidate DeepVariantCalls in tfrecord format. For DEBUGGING.',
)
_CANDIDATES_TSV = flags.DEFINE_string(
    'candidates_tsv',
    None,
    'Optional. Path to write candidate variants and labels as a TSV file. '
    'If set, candidate variants are written directly to this file.',
)
_MODE = flags.DEFINE_string(
    'mode',
    '',
    (
        'Mode to run. Must be one of calling, training or candidate_sweep.'
        ' calling - examples are prepared for inference only.'
        ' training - examples are prepared with labels for training.'
        ' candidate_sweep - (advanced pre-step) - candidate positions are '
        '   prepared for the subsequent run of make_examples with intervals '
        '   created with equal number of candidates.'
        '   NOTE: When this option is used, make_examples must be run again '
        '         with the mode set to calling.'
    ),
)
_REGIONS = flags.DEFINE_string(
    'regions',
    '',
    (
        'Optional. Space-separated list of regions we want to process. Elements'
        ' can be region literals (e.g., chr20:10-20) or paths to BED/BEDPE'
        ' files.'
    ),
)
_EXCLUDE_REGIONS = flags.DEFINE_string(
    'exclude_regions',
    '',
    (
        'Optional. Space-separated list of regions we want to exclude from'
        ' processing. Elements can be region literals (e.g., chr20:10-20) or'
        ' paths to BED/BEDPE files. Region exclusion happens after processing'
        ' the --regions argument, so --region 20 --exclude_regions 20:100 does'
        ' everything on chromosome 20 excluding base 100'
    ),
)
_VARIANT_CALLER = flags.DEFINE_string(
    'variant_caller',
    'very_sensitive_caller',
    (
        'The caller to use to make examples. Must be one of the VariantCaller'
        ' enum values in the MakeExamplesOptions proto.'
    ),
)
_GVCF = flags.DEFINE_string(
    'gvcf',
    '',
    (
        'Optional. Path where we should write gVCF records in TFRecord of'
        ' Variant proto format.'
    ),
)
_GVCF_GQ_BINSIZE = flags.DEFINE_integer(
    'gvcf_gq_binsize',
    5,
    (
        'Bin size in which to quantize gVCF genotype qualities. Larger bin size'
        ' reduces the number of gVCF records at a loss of quality granularity.'
        ' Must be a positive integer.'
    ),
)
_P_ERROR = flags.DEFINE_float(
    'p_error', 0.001, 'Basecalling error for reference confidence model.'
)
_INCLUDE_MED_DP = flags.DEFINE_bool(
    'include_med_dp',
    False,
    'If true, include MED_DP in the output gVCF records.',
)
_CONFIDENT_REGIONS = flags.DEFINE_string(
    'confident_regions',
    '',
    (
        'Regions that we are confident are hom-ref or a variant in BED format.'
        ' In BED or other equivalent format, sorted or unsorted. Contig names'
        ' must match those of the reference genome.'
    ),
)
_INTERSECT_CALLING_REGIONS_WITH_CONFIDENT_REGIONS = flags.DEFINE_bool(
    'intersect_calling_regions_with_confident_regions',
    None,
    (
        'If true, filter partition regions by confident regions. When unset'
        ' (None), defaults to True in training mode and False in calling mode.'
    ),
)
_TRUTH_VARIANTS = flags.DEFINE_string(
    'truth_variants',
    '',
    (
        'Tabix-indexed VCF file containing the truth variant calls for this'
        ' labels which we use to label our examples.'
    ),
)
_TASK = flags.DEFINE_integer('task', 0, 'Task ID of this task')
_PARTITION_SIZE = flags.DEFINE_integer(
    'partition_size',
    1000,
    (
        'The maximum number of basepairs we will allow in a region before'
        ' splitting it into multiple smaller subregions.'
    ),
)
_MAX_READS_PER_PARTITION = flags.DEFINE_integer(
    'max_reads_per_partition',
    1500,
    (
        'The maximum number of reads per partition that we consider before '
        'following processing such as sampling and realigner.'
    ),
)
_MAX_READS_FOR_DYNAMIC_BASES_PER_REGION = flags.DEFINE_integer(
    'max_reads_for_dynamic_bases_per_region',
    0,
    (
        'If > 0, set the max number of bases to '
        '(max_reads_for_dynamic_bases_per_region * region length).'
        'This is particularly important for very long reads.'
    ),
)
_MULTI_ALLELIC_MODE = flags.DEFINE_string(
    'multi_allelic_mode',
    '',
    'How to handle multi-allelic candidate variants. For DEBUGGING',
)
_REALIGN_READS = flags.DEFINE_bool(
    'realign_reads',
    True,
    (
        'If True, locally realign reads before calling variants. '
        'Reads longer than max_read_length_to_realign bp are never realigned.'
    ),
)
_MAX_READ_LENGTH_TO_REALIGN = flags.DEFINE_integer(
    'max_read_length_to_realign',
    500,
    (
        'The maximum length of a read to realign. Reads longer than this length'
        ' are never realigned.'
    ),
)
_TRIM_READS_FOR_PILEUP = flags.DEFINE_bool(
    'trim_reads_for_pileup',
    False,
    (
        'If True, trim reads that are used to build a pileup image. '
        'This flag will be set to True if --alt_aligned_pileup is not none.'
    ),
)
_WRITE_RUN_INFO = flags.DEFINE_bool(
    'write_run_info',
    False,
    (
        'If True, write out a MakeExamplesRunInfo proto besides our examples in'
        ' text_format.'
    ),
)
_ALT_ALIGNED_PILEUP = flags.DEFINE_enum(
    'alt_aligned_pileup',
    'none',
    ['none', 'base_channels', 'diff_channels', 'rows', 'single_row'],
    (
        'Include alignments of reads against each candidate alternate allele in'
        ' the pileup image. "none" turns this feature off. The default is'
        ' "none". Options: "none", "base_channels", "diff_channels", "rows",'
        ' and "single_row".'
    ),
)
_TYPES_TO_ALT_ALIGN = flags.DEFINE_enum(
    'types_to_alt_align',
    'indels',
    ['indels', 'all'],
    (
        'When --alt_aligned_pileup is not none, this flag determines whether to'
        ' align to the alt alleles only for indels or for all variant types'
        ' including SNPs. Ignored if --alt_aligned_pileup is "none". This flag'
        ' is experimental and is not compatible with the pre-trained release'
        ' models.'
    ),
)
_HTS_BLOCK_SIZE = flags.DEFINE_integer(
    'hts_block_size',
    _DEFAULT_HTS_BLOCK_SIZE,
    (
        'Sets the htslib block size. Zero or negative uses default htslib'
        ' setting; larger values (e.g. 1M) may be beneficial for using remote'
        ' files. Currently only applies to SAM/BAM reading.'
    ),
)
_MIN_BASE_QUALITY = flags.DEFINE_integer(
    'min_base_quality',
    10,
    (
        'Minimum base quality. This field indicates that we are enforcing a'
        ' minimum base quality score for alternate alleles. Alternate alleles'
        ' will only be considered if all bases in the allele have a quality'
        ' greater than min_base_quality.'
    ),
)
_MIN_MAPPING_QUALITY = flags.DEFINE_integer(
    'min_mapping_quality',
    5,
    (
        'Setting this field to a positive integer i will only keep reads that'
        'have a MAPQ >= i. Note this only applies to aligned reads.'
    ),
)
_VSC_MIN_COUNT_SNPS = flags.DEFINE_integer(
    'vsc_min_count_snps',
    2,
    (
        'SNP alleles occurring at least this many times in our '
        'AlleleCount will be advanced as candidates.'
    ),
)
_VSC_MIN_COUNT_INDELS = flags.DEFINE_integer(
    'vsc_min_count_indels',
    2,
    (
        'Indel alleles occurring at least this many times in '
        'our AlleleCount will be advanced as candidates.'
    ),
)
_VSC_MIN_FRACTION_SNPS = flags.DEFINE_float(
    'vsc_min_fraction_snps',
    0.12,
    (
        'SNP alleles occurring at least this fraction of all '
        'counts in our AlleleCount will be advanced as '
        'candidates.'
    ),
)
_VSC_MIN_FRACTION_INDELS = flags.DEFINE_float(
    'vsc_min_fraction_indels',
    0.06,
    (
        'Indel alleles occurring at least this fraction of all counts in our '
        'AlleleCount will be advanced as candidates.'
    ),
)
_VSC_MIN_FRACTION_MULTIPLIER = flags.DEFINE_float(
    'vsc_min_fraction_multiplier',
    1.0,
    (
        'In candidate generation, this multiplier is applied to the minimum'
        ' allele fraction thresholds (vsc_min_fraction_snps and'
        ' vsc_min_fraction_indels) to adapt thresholds for multi-sample'
        ' calling. This has to in the (0, 1] interval. It can also be set to'
        ' float("inf") programmatically to only use candidates from the target'
        ' sample in multi-sample calling.'
    ),
)
VSC_REQUIRE_NON_TARGET_ALLELE_FOR_MULTIPLIER = flags.DEFINE_bool(
    'vsc_require_non_target_allele_for_multiplier',
    False,
    (
        'If True, only apply vsc_min_fraction_multiplier candidate rescue when'
        ' at least one non-target sample (e.g., pangenome haplotype) also'
        ' carries the candidate allele.'
    ),
)
_VSC_MAX_FRACTION_INDELS_FOR_NON_TARGET_SAMPLE = flags.DEFINE_float(
    'vsc_max_fraction_indels_for_non_target_sample',
    0.0,
    (
        'In candidate generation, if any non-target sample has more Indels '
        'than this threshold, the candidate will be excluded.'
        'Default is 0.0 which means no max is set.'
    ),
)
_VSC_MAX_FRACTION_SNPS_FOR_NON_TARGET_SAMPLE = flags.DEFINE_float(
    'vsc_max_fraction_snps_for_non_target_sample',
    0.0,
    (
        'In candidate generation, if any non-target sample has more SNPs than '
        'this threshold, the candidate will be excluded.'
        'Default is 0.0 which means no max is set.'
    ),
)

_DOWNSAMPLE_CLASSES = flags.DEFINE_list(
    'downsample_classes',
    [],
    (
        'If set, downsample training examples for each specified class. '
        'For example, if set to 0.5,0.5,1.0 then class 0 and 1 will be '
        'downsampled to 50% of the original number of examples, and class 2 '
        'will be left unchanged. This flag is only used in training mode.'
    ),
)

# Default produced with 'od -vAn -N4 -tu4 < /dev/urandom'.
_RANDOM_SEED = flags.DEFINE_integer(
    'random_seed',
    609314161,
    'Seed for MakeExamplesOptions.random_seed (read downsampling, partition'
    ' reservoir sampling, and downsample_classes).',
    lower_bound=0,
    upper_bound=2**32 - 1,
)

_TRAINING_RANDOM_EMIT_REF_SITES = flags.DEFINE_float(
    'training_random_emit_ref_sites',
    NO_RANDOM_REF,
    'If > 0, emit extra random reference examples with this probability.',
)
_PILEUP_IMAGE_WIDTH = flags.DEFINE_integer(
    'pileup_image_width',
    0,
    'Width for the pileup image. If 0, uses the default width',
)
_LABELER_ALGORITHM = flags.DEFINE_string(
    'labeler_algorithm',
    'haplotype_labeler',
    (
        'Algorithm to use to label examples in training mode. Must be one of'
        ' the LabelerAlgorithm enum values in the MakeExamplesOptions proto.'
    ),
)
_CUSTOMIZED_CLASSES_LABELER_CLASSES_LIST = flags.DEFINE_string(
    'customized_classes_labeler_classes_list',
    '',
    (
        'A comma-separated list of strings that defines customized class labels'
        ' for variants. This is only set when labeler_algorithm is'
        ' customized_classes_labeler.'
    ),
)
_CUSTOMIZED_CLASSES_LABELER_INFO_FIELD_NAME = flags.DEFINE_string(
    'customized_classes_labeler_info_field_name',
    '',
    (
        'The name from the INFO field of VCF where we should get the customized'
        ' class labels from. This is only set when labeler_algorithm is'
        ' customized_classes_labeler.'
    ),
)
_CUSTOMIZED_CLASSES_LABELER_MAX_INSERTION_SIZE = flags.DEFINE_integer(
    'customized_classes_labeler_max_insertion_size',
    None,
    (
        'Maximum insertion size (in bp) for candidate variants to be labeled.'
        ' Candidate insertions exceeding this threshold that do not match a'
        ' truth variant will be marked unconfident (is_confident=False) to'
        ' avoid generating false negative REF examples when truth sets have an'
        ' indel size cap.'
    ),
)
_CUSTOMIZED_CLASSES_LABELER_MAX_DELETION_SIZE = flags.DEFINE_integer(
    'customized_classes_labeler_max_deletion_size',
    None,
    (
        'Maximum deletion size (in bp) for candidate variants to be labeled.'
        ' Candidate deletions exceeding this threshold that do not match a'
        ' truth variant will be marked unconfident (is_confident=False) to'
        ' avoid generating false negative REF examples when truth sets have an'
        ' indel size cap.'
    ),
)
_CUSTOMIZED_CLASSES_LABELER_FILTER_UNMATCHED_INDELS_ONLY = flags.DEFINE_bool(
    'customized_classes_labeler_filter_unmatched_indels_only',
    True,
    (
        'If True, only filter candidate indels exceeding max size that do not'
        ' match a truth variant. If False, filter all candidate indels'
        ' exceeding max size regardless of truth match.'
    ),
)
_HAPLOTYPE_LABELER_USE_PHASING = flags.DEFINE_bool(
    'haplotype_labeler_use_phasing',
    False,
    (
        'Only used with --labeler_algorithm=haplotype_labeler. If True, the'
        ' labeler builds truth haplotypes only in ways that agree with phased'
        ' truth genotypes, breaking ties between candidate labelings that spell'
        ' the same haplotypes in repeats.'
    ),
)
_LOGGING_EVERY_N_CANDIDATES = flags.DEFINE_integer(
    'logging_every_n_candidates',
    2000,
    (
        'Print out the log every n candidates. The smaller the number, the more'
        ' frequent the logging information emits.'
    ),
)
_KEEP_DUPLICATES = flags.DEFINE_bool(
    'keep_duplicates', False, 'If True, keep duplicate reads.'
)
_KEEP_SUPPLEMENTARY_ALIGNMENTS = flags.DEFINE_bool(
    'keep_supplementary_alignments',
    False,
    'If True, keep reads marked as supplementary alignments.',
)
_KEEP_SECONDARY_ALIGNMENTS = flags.DEFINE_bool(
    'keep_secondary_alignments',
    False,
    'If True, keep reads marked as secondary alignments.',
)

_AUX_FIELD_CHANNEL_DESCRIPTION = """
    HP is parsed if --phase_reads=False and --sort_by_haplotypes, --reverse_haplotypes, or --random_reverse_haplotypes are set.
    HP is parsed if --phase_reads=False and the 'haplotype' channel is requested.
    HP is parsed if --output_phasing_error_stats is set.
    OQ is parsed if --use_original_quality_scores is set.
    MM, ML, MN are parsed if the "base_methylation" channel is requested or
    if --enable_methylation_calling or if --enable_methylation_aware_phasing
    is set.
"""

_PARSE_SAM_AUX_FIELDS = flags.DEFINE_bool(
    'parse_sam_aux_fields',
    None,
    '(DEPRECATED); AUX field parsing is controlled based on other flags. '
    + _AUX_FIELD_CHANNEL_DESCRIPTION,
)

_AUX_FIELDS_TO_KEEP = flags.DEFINE_string(
    'aux_fields_to_keep',
    '',
    '(DEPRECATED); AUX field parsing is controlled based on other flags. '
    + _AUX_FIELD_CHANNEL_DESCRIPTION,
)
_USE_ORIGINAL_QUALITY_SCORES = flags.DEFINE_bool(
    'use_original_quality_scores',
    False,
    'If True, base quality scores are read from OQ tag.',
)
_STRIP_BASE_QUALITY_SCORES = flags.DEFINE_bool(
    'strip_base_quality_scores',
    False,
    'If True, base quality scores are replaced with zeros at read time,'
    ' simulating BAMs/CRAMs where QUAL is set to "*". All quality-based'
    ' filtering thresholds (min_base_quality, dbg_min_base_quality,'
    ' ws_min_base_quality, low_vaf_max_base_quality) are automatically set'
    ' to 0, and quality-dependent pileup channels (base_quality,'
    ' avg_base_quality, etc.) are removed. Cannot be used'
    ' together with --min_base_quality or --use_original_quality_scores.',
)
_SELECT_VARIANT_TYPES = flags.DEFINE_string(
    'select_variant_types',
    None,
    (
        'If provided, should be a whitespace-separated string of variant types'
        ' to keep when generating examples. Permitted values are "snps",'
        ' "indels", "multi-allelics", and "all", which select bi-allelic snps,'
        ' bi-allelic indels, multi-allelic variants of any type, and all'
        ' variants, respectively. Multiple selectors can be specified, so that'
        ' --select_variant_types="snps indels" would keep all bi-allelic SNPs'
        ' and indels'
    ),
)
_SEQUENCING_TYPE = flags.DEFINE_string(
    'sequencing_type',
    None,
    (
        'A string representing input bam file sequencing_type. Permitted values'
        ' are "WGS" and "WES", which represent whole genome sequencing and'
        ' whole exome sequencing, respectively. This flag is experimental and'
        ' is not currently being used.'
    ),
)
_SORT_BY_HAPLOTYPES = flags.DEFINE_bool(
    'sort_by_haplotypes',
    False,
    'If True, reads are sorted by haplotypes.',
)
_REVERSE_HAPLOTYPES = flags.DEFINE_bool(
    'reverse_haplotypes',
    False,
    'If True, reads are sorted by haplotypes in reverse order.',
)
_RANDOM_REVERSE_HAPLOTYPES = flags.DEFINE_bool(
    'random_reverse_haplotypes',
    False,
    'If True, reads have their haplotype phase (1 and 2) randomly reversed per '
    'region with 50% probability (deterministic based on --random_seed). '
    'Cannot be set together with --reverse_haplotypes.',
)
_SORT_BY_ALT_ALLELE_SUPPORT = flags.DEFINE_boolean(
    'sort_by_alt_allele_support',
    False,
    'If True, reads in the pileup image will be sorted primarily by the '
    'alternate allele they support (from the variant call), then by '
    'haplotype, then by position. Reads supporting reference or unlisted '
    'alts will appear after reads supporting listed alts.',
)
_PER_SAMPLE_OVERRIDES = flags.DEFINE_string(
    'per_sample_overrides',
    None,
    'Comma-separated list of per-sample flag overrides in the format '
    '"flag_name:sample_role". Each entry enables a boolean flag only for the '
    'sample with the specified role. For example, '
    '"sort_by_alt_allele_support:pangenome" enables sort_by_alt_allele_support '
    'only for the pangenome sample. Available roles depend on the binary '
    '(e.g., "reads"/"pangenome" for pangenome-aware DeepVariant, '
    '"tumor"/"normal" for DeepSomatic, "child"/"parent1"/"parent2" for '
    'DeepTrio). The global flag (e.g., --sort_by_alt_allele_support) still '
    'works and enables the feature for all samples.',
)
_ADD_HP_CHANNEL = flags.DEFINE_bool(
    'add_hp_channel',
    False,
    '(DEPRECATED) Use `channel_list` to add this channel. \n\n'
    'If true, add another channel to represent HP tags per read.',
)

_CHANNELS = flags.DEFINE_string(
    'channels',
    None,
    '(DEPRECATED) Use `channel_list` flag instead',
)

_CHANNEL_LIST = flags.DEFINE_string(
    'channel_list',
    None,
    'Comma or space-delimited list of channels to create examples for. '
    'Channels are created in the order specified by this flag. '
    'You can use BASE_CHANNELS which will be substituted for six commonly '
    'used channels:\n\n{}\n\nAll available '
    'channels:\n {}\n\n'.format(
        ','.join(dv_constants.PILEUP_DEFAULT_CHANNELS),
        textwrap.indent('\n'.join(dv_constants.USER_SET_CHANNELS), '- '),
    ),
)
_ADD_SUPPORTING_OTHER_ALT_COLOR = flags.DEFINE_bool(
    'add_supporting_other_alt_color',
    False,
    (
        'If True, reads supporting an alt not represented in the '
        'pileup image are colored differently for multiallelics.'
    ),
)
_POPULATION_VCFS = flags.DEFINE_string(
    'population_vcfs',
    None,
    (
        'Optional. Tabix-indexed VCF file (or list of VCFs broken by'
        ' chromosome), separated by comma or space, containing population'
        ' allele frequencies. Each of the item can be a file path, or a'
        ' wildcard pattern.'
    ),
)
_USE_ALLELE_FREQUENCY = flags.DEFINE_bool(
    'use_allele_frequency',
    False,
    (
        '(DEPRECATED) Use `channel_list` to add this channel. \n\n'
        'If True, add another channel for pileup images to represent allele '
        'frequency information gathered from population callsets.'
    ),
)
_MEAN_COVERAGE_PER_SAMPLE = flags.DEFINE_list(
    'mean_coverage_per_sample',
    [],
    'Optional. The mean number of reads aligned to any given position or base'
    ' in the regions of interest. Used in CH_MEAN_COVERAGE channel.'
    ' If this value is unset an approximation will be used using an online'
    ' streaming algorithm for the mean coverage channel.',
)
_SAMPLE_MEAN_COVERAGE_ON_CALLING_REGIONS = flags.DEFINE_bool(
    'sample_mean_coverage_on_calling_regions',
    False,
    'Optional. If True, the mean coverage is calculated on the calling regions,'
    ' rather than on the whole genome. This is useful in the case of WES where'
    ' the regions that have reads are 2 percent of the genome.',
)
_RUNTIME_BY_REGION = flags.DEFINE_string(
    'runtime_by_region',
    None,
    (
        '[optional] Output filename for a TSV file of runtimes and other stats'
        ' by region. If examples are sharded, this should be sharded into the'
        ' same number of shards as the examples.'
    ),
)
_TRACK_REF_READS = flags.DEFINE_bool(
    'track_ref_reads',
    False,
    (
        'If True, allele counter keeps track of ref supporting reads.'
        'By default allele counter keeps a simple count of number of reads '
        'supporting ref.'
    ),
)
_NORMALIZE_READS = flags.DEFINE_bool(
    'normalize_reads',
    False,
    'If True, allele counter left align INDELs for each read.',
)
_KEEP_LEGACY_ALLELE_COUNTER_BEHAVIOR = flags.DEFINE_bool(
    'keep_legacy_allele_counter_behavior',
    False,
    (
        'If True, the behavior in this commit is reverted: '
        'https://github.com/google/deepvariant/commit/'
        'fbde0674639a28cb9e8004c7a01bbe25240c7d46. '
        'We do not recommend setting this flag to True.'
    ),
)
_ENABLE_STRICT_INSERTION_FILTER = flags.DEFINE_bool(
    'enable_strict_insertion_filter',
    False,
    'If True, add stricter filter for insertion in window selector.'
    ' (experimental)',
)


_ENABLE_METHYLATION_CALLING = flags.DEFINE_bool(
    'enable_methylation_calling',
    False,
    (
        'If True, then methylation calling mode will be enabled. This mode uses'
        ' methylation calling threshold to determine if a base is methylated.'
    ),
)

_METHYLATION_CALLING_THRESHOLD = flags.DEFINE_float(
    'methylation_calling_threshold',
    0.5,
    (
        'Sets the minimum threshold for a base to be considered methylated.'
        'This is used in methylation calling mode.'
    ),
)

_ENABLE_METHYLATION_AWARE_PHASING = flags.DEFINE_bool(
    'enable_methylation_aware_phasing',
    False,
    (
        '[Experimental] If True, enables methylation-aware phasing. '
        'This mode uses methylation information to phase reads. '
        'With this option, the p-value for allele-specific methylation is '
        'output as format field MI.\n '
        'Note: This feature is experimental and may change in future versions.'
    ),
)


_EXCLUDE_CONTIGS_FOR_METHYLATION_PHASING = flags.DEFINE_string(
    'exclude_contigs_for_methylation_phasing',
    'chrX chrY',
    (
        'List of chromosomes to exclude from methylation-aware'
        ' phasing. For all listed chromosomes, methylation-aware phasing will'
        ' be skipped. The list can be either comma- or space-separated.'
    ),
)

_PHASE_READS = flags.DEFINE_bool(
    'phase_reads',
    False,
    'Calculate phases and add HP tag to all reads on a fly. --phase_reads'
    ' requires --track_ref_reads=True.',
)
_MIN_ALLELES_TO_PHASE = flags.DEFINE_integer(
    'min_alleles_to_phase',
    1,
    (
        'The minimum number of alleles on a read that must support a phase to'
        ' be assigned that phase.'
    ),
)
_PHASE_MAX_CANDIDATES = flags.DEFINE_integer(
    'phase_max_candidates',
    5000,
    (
        'Limits the number of candidates for phasing. If number of candidates '
        'exceeds the maximum then phasing is not performed for the window. '
        'This flag is used only when phase_reads is true.'
    ),
)
_ENABLE_JOINT_REALIGNMENT = flags.DEFINE_bool(
    'enable_joint_realignment',
    False,
    (
        'If True, realign reads from all samples together. By default this is '
        'False, which means reads from each sample are realigned per-sample.'
    ),
)
_OUTPUT_LOCAL_READ_PHASING = flags.DEFINE_string(
    'output_local_read_phasing',
    None,
    (
        '[optional] For debugging only. If filename ends in .tsv, output a'
        ' TSV containing read phases. Alternatively, if filename ends in .bam,'
        ' output a phased BAM. If examples are sharded, this should be sharded'
        ' into the same number of shards as the examples.'
    ),
)
_OUTPUT_PHASING_ERROR_STATS = flags.DEFINE_string(
    'output_phasing_error_stats',
    None,
    (
        '[optional] For debugging only. If filename ends in .tsv, output a'
        ' TSV containing phasing error stats. If examples are sharded, this'
        ' should be sharded into the same number of shards as the examples.'
    ),
)
_DISCARD_NON_DNA_REGIONS = flags.DEFINE_bool(
    'discard_non_dna_regions',
    False,
    (
        'Default is False. If set regions of Ns larger than 300,000bp are'
        'discarded.'
    ),
)


_DENOVO_REGIONS = flags.DEFINE_string(
    'denovo_regions',
    '',
    'Regions where variants are de novo. Used to label variants as de novo.',
)

_DETERMINISTIC_SERIALIZATION = flags.DEFINE_bool(
    'deterministic_serialization',
    False,
    'If True, the saved protos will be '
    'run with SerializeToString(deterministic=True). This is useful for '
    'creating deterministic testdata.',
)
_SHUFFLE_TRAINING_REGIONS = flags.DEFINE_bool(
    'shuffle_training_regions',
    False,
    'If True, in training mode with round-robin sampling (--examples name'
    ' contains "tfrecord"), process each task\'s regions in a random order'
    ' that is reproducible for the same inputs and flags (seeded by'
    ' --random_seed and --task) instead of genomic order. Per-region outputs'
    ' such as --gvcf and --candidates follow the same unsorted order.',
)
_WRITE_SMALL_MODEL_EXAMPLES = flags.DEFINE_bool(
    'write_small_model_examples',
    False,
    'If True, write small model training examples to .tfrecord files.',
)
_SKIP_PILEUP_IMAGE_GENERATION = flags.DEFINE_bool(
    'skip_pileup_image_generation',
    False,
    'If True, skips generating pile up images. Should be set only if'
    ' write_small_model_examples is true.',
)
_SKIP_IMAGE_DATA_FOR_ORACLE_ANALYSIS = flags.DEFINE_bool(
    'skip_image_data_for_oracle_analysis',
    False,
    'If True, write examples with an empty image, skipping pileup image'
    ' generation. Only variant/encoded and label will be populated.'
    ' This is specifically for oracle inference analysis with'
    ' labeled_examples_to_vcf. Not intended for standard variant calling'
    ' or model training.',
)
_CALL_SMALL_MODEL_EXAMPLES = flags.DEFINE_bool(
    'call_small_model_examples',
    False,
    'If True, use a smaller model to call SNPs.',
)
_SMALL_MODEL_SNP_GQ_THRESHOLD = flags.DEFINE_integer(
    'small_model_snp_gq_threshold',
    0,
    'Sets the minimum threshold for GQ scores for the small model for SNPs. Set'
    ' to -1 to disable calling SNPs with the small model.',
)
_SMALL_MODEL_INDEL_GQ_THRESHOLD = flags.DEFINE_integer(
    'small_model_indel_gq_threshold',
    0,
    'Sets the minimum threshold for GQ scores for the small model for INDELs.'
    ' Set to -1 to disable calling INDELs with the small model.',
)
_SMALL_MODEL_CALL_MULTIALLELICS = flags.DEFINE_bool(
    'small_model_call_multiallelics',
    True,
    'Allows the small model to call multiallelic candidate sites.',
)
_SMALL_MODEL_EMIT_ALL_CANDIDATES = flags.DEFINE_bool(
    'small_model_emit_all_candidates',
    False,
    '[Experimental] When this flag is set, the small model classifies all'
    ' candidates while also passing them along to the CNN for classification.'
    ' These are resolved during postprocess_variants into separate VCF files'
    ' per GQ threshold. The purpose is to explore the joint accuracy of the two'
    ' models as a function of GQ thresholds.',
)
_SMALL_MODEL_INFERENCE_BATCH_SIZE = flags.DEFINE_integer(
    'small_model_inference_batch_size',
    128,
    'Sets the batch size used by the small model during inference.',
)
_SMALL_MODEL_VAF_CONTEXT_WINDOW_SIZE = flags.DEFINE_integer(
    'small_model_vaf_context_window_size',
    51,
    'Sets the window size used by small model to produce context VAF allele'
    ' counts. ',
)

_EXCLUDE_VARIANTS_VCF_FILENAME = flags.DEFINE_string(
    'exclude_variants_vcf_filename',
    None,
    'Optional. Population VCF (with AF) to exclude variants from. In our use '
    'case, this is currently only used for DeepSomatic tumor-only training '
    'examples creation.',
)

_EXCLUDE_VARIANTS_AF_THRESHOLD = flags.DEFINE_float(
    'exclude_variants_af_threshold',
    0.05,
    'Only used when exclude_variants_vcf_filename is set. We exclude '
    'candidates with alts below this threshold.',
)

_OUTPUT_PHASE_INFO = flags.DEFINE_bool(
    'output_phase_info',
    False,
    'If True, output phase information to the candidates.',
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

_CREATE_COMPLEX_ALLELES = flags.DEFINE_bool(
    'create_complex_alleles',
    False,
    'If True, complex alleles are enabled.',
)

_USE_NON_UNIFORM_DOWNSAMPLING = flags.DEFINE_bool(
    'use_non_uniform_downsampling',
    False,
    'If True, reads are downsampled using a non-uniform distribution. This is '
    'useful for DeepSomatic, where we want to downsample the normal reads more '
    'aggressively than the tumor reads.',
)

_NON_UNIFORM_DOWNSAMPLING_THRESHOLD = flags.DEFINE_integer(
    'non_uniform_downsampling_threshold',
    3,
    'The threshold for the non-uniform downsampling. If the number of reads '
    'representing an allele is less than this threshold, the reads are not '
    'downsampled.',
)

# This flag should be default to true for internal use.
_OUTPUT_DEBUG_INFO = flags.DEFINE_bool(
    'output_debug_info',
    False,
    'If True, output debug info to the log.',
)

_ASSIGN_PHASE_FROM_NORMAL = flags.DEFINE_bool(
    'assign_phase_from_normal',
    False,
    'If True, in a DeepSomatic run, use phase information from the normal '
    'sample to assign phase to the tumor sample.',
)
_ASSIGN_PHASE_FROM_PANGENOME = flags.DEFINE_bool(
    'assign_phase_from_pangenome',
    False,
    'If True, in a Pangenome run, use phase information from the pangenome '
    'sample to assign phase to the reads.',
)
_VSC_MIN_INDEL_FRACTION_FOR_SMALL_INDELS = flags.DEFINE_float(
    'vsc_min_indel_fraction_for_small_indels',
    0.0,
    'If > 0, this flag along with vsc_min_indel_fraction_for_large_indels and '
    'vsc_small_indel_threshold determines allele fraction for indels.',
)
_VSC_MIN_INDEL_FRACTION_FOR_LARGE_INDELS = flags.DEFINE_float(
    'vsc_min_indel_fraction_for_large_indels',
    0.0,
    'If > 0, this flag along with vsc_min_indel_fraction_for_small_indels and '
    'vsc_small_indel_threshold determines allele fraction for indels.',
)
_VSC_SMALL_INDEL_THRESHOLD = flags.DEFINE_integer(
    'vsc_small_indel_threshold',
    0,
    'If > 0, this flag along with vsc_min_indel_fraction_for_small_indels and '
    'vsc_min_indel_fraction_for_large_indels determines allele fraction for '
    'indels.',
)

# Split insertion/deletion threshold flags.
_VSC_MIN_FRACTION_FOR_SMALL_INSERTIONS = flags.DEFINE_float(
    'vsc_min_fraction_for_small_insertions',
    0.0,
    'If > 0, along with vsc_min_fraction_for_large_insertions and '
    'vsc_small_insertion_threshold, determines allele fraction for insertions '
    'independently from deletions. Overrides the unified indel flags for '
    'insertions.',
)
_VSC_MIN_FRACTION_FOR_LARGE_INSERTIONS = flags.DEFINE_float(
    'vsc_min_fraction_for_large_insertions',
    0.0,
    'If > 0, along with vsc_min_fraction_for_small_insertions and '
    'vsc_small_insertion_threshold, determines allele fraction for large '
    'insertions.',
)
_VSC_SMALL_INSERTION_THRESHOLD = flags.DEFINE_integer(
    'vsc_small_insertion_threshold',
    0,
    'If > 0, along with vsc_min_fraction_for_small_insertions and '
    'vsc_min_fraction_for_large_insertions, determines size cutoff for '
    'insertion allele fraction.',
)
_VSC_MIN_FRACTION_FOR_SMALL_DELETIONS = flags.DEFINE_float(
    'vsc_min_fraction_for_small_deletions',
    0.0,
    'If > 0, along with vsc_min_fraction_for_large_deletions and '
    'vsc_small_deletion_threshold, determines allele fraction for deletions '
    'independently from insertions. Overrides the unified indel flags for '
    'deletions.',
)
_VSC_MIN_FRACTION_FOR_LARGE_DELETIONS = flags.DEFINE_float(
    'vsc_min_fraction_for_large_deletions',
    0.0,
    'If > 0, along with vsc_min_fraction_for_small_deletions and '
    'vsc_small_deletion_threshold, determines allele fraction for large '
    'deletions.',
)
_VSC_SMALL_DELETION_THRESHOLD = flags.DEFINE_integer(
    'vsc_small_deletion_threshold',
    0,
    'If > 0, along with vsc_min_fraction_for_small_deletions and '
    'vsc_min_fraction_for_large_deletions, determines size cutoff for '
    'deletion allele fraction.',
)

_USE_REJECTED_ALLELES = flags.DEFINE_bool(
    'use_rejected_alleles',
    False,
    'If True, use read support information from rejected alleles in pileup.'
    'This flag is only used when read_supports_variant_fuzzy channel is '
    'enabled.',
)
_FILTER_LOW_VAF_CANDIDATES = flags.DEFINE_bool(
    'filter_low_vaf_candidates',
    False,
    'If True, enables filtering of low VAF candidates based on quality '
    'metrics and strand support, provided they have zero support in '
    'non-target samples.',
)
_LOW_VAF_THRESHOLD = flags.DEFINE_float(
    'low_vaf_threshold',
    0.05,
    'VAF threshold below which the low-VAF filter may be applied (if other '
    'conditions are met).',
)
_LOW_VAF_MAX_BASE_QUALITY = flags.DEFINE_integer(
    'low_vaf_max_base_quality',
    30,
    'If filtering low VAF candidates, filter candidate if average base quality '
    'is less than this value.',
)
_LOW_VAF_MAX_MAPPING_QUALITY = flags.DEFINE_integer(
    'low_vaf_max_mapping_quality',
    30,
    'If filtering low VAF candidates, filter candidate if average mapping '
    'quality is less than this value.',
)


# Allowlist of flag names that can be used with --per_sample_overrides.
# This mechanism is for *user-tunable* runtime overrides -- options that a
# user may want to enable for specific samples via the CLI. This is distinct
# from *structural* per-sample defaults (e.g. skip_output_generation,
# skip_phasing, channels_enum_to_blank) that are hardcoded in each binary's
# sample setup function (e.g. reads_and_pangenome_samples_from_flags,
# tumor_normal_samples_from_flags) because they define invariant behavior
# for that binary mode and should not be user-configurable.
#
# Each flag in this set must have a corresponding field on SampleOptions
# AND C++ code wired to read the per-sample field. Adding a new entry
# requires: (1) a SampleOptions proto field, (2) C++ logic to check the
# per-sample field alongside the global one, (3) an entry here.
SUPPORTED_PER_SAMPLE_OVERRIDES = frozenset({
    'sort_by_alt_allele_support',
})


_UNIFORM_DOWNSAMPLE_PATTERN = re.compile(
    r'^[Uu]\(\s*([^,]+?)\s*,\s*([^)]+?)\s*\)$'
)


def parse_downsample_fraction(
    value: float | int | str | None,
) -> tuple[float, float, float]:
  """Parses a downsample fraction specification into proto field values.

  Accepts either a scalar float in [0.0, 1.0] (where 0.0 means no downsampling)
  or a uniform distribution string 'U(min, max)' with 0.0 < min <= max <= 1.0.
  Note: U(p, p) uses the per-region Python sampler, not C++ FractionalSampler.

  Args:
    value: A float, int, string (e.g. '0.5' or 'U(0.5, 1.0)'), or None.

  Returns:
    A tuple of (downsample_fraction, downsample_fraction_min,
    downsample_fraction_max).

  Raises:
    ValueError: If value cannot be parsed or bounds are outside valid ranges.
  """
  if value is None or (isinstance(value, str) and not value):
    return NO_DOWNSAMPLING, 0.0, 0.0
  if isinstance(value, bool):
    raise ValueError(f'Invalid downsample_fraction value: {value!r}')
  if isinstance(value, (int, float)):
    frac = float(value)
  elif isinstance(value, str):
    stripped = value.strip()
    match = _UNIFORM_DOWNSAMPLE_PATTERN.match(stripped)
    if match:
      try:
        min_val = float(match.group(1))
        max_val = float(match.group(2))
      except ValueError as e:
        raise ValueError(
            f'Invalid uniform distribution bounds in {value!r}; '
            'expected U(min, max) with numeric bounds.'
        ) from e
      if not 0.0 < min_val <= max_val <= 1.0:
        raise ValueError(
            f'Uniform downsample bounds in {value!r} must satisfy '
            f'0.0 < min <= max <= 1.0, got min={min_val}, max={max_val}.'
        )
      return NO_DOWNSAMPLING, min_val, max_val
    try:
      frac = float(stripped)
    except ValueError as e:
      raise ValueError(
          f'Invalid downsample_fraction {value!r}; expected a float in '
          '(0.0, 1.0] or U(min, max).'
      ) from e
  else:
    raise ValueError(f'Unsupported downsample_fraction type: {type(value)}')

  if frac == NO_DOWNSAMPLING:
    return NO_DOWNSAMPLING, 0.0, 0.0
  if not 0.0 < frac <= 1.0:
    raise ValueError(
        f'downsample_fraction must be in (0.0, 1.0], got {value!r}'
    )
  return frac, 0.0, 0.0


class DownsampleFractionParser(flags.ArgumentParser):  # pylint: disable=g-bare-generic
  """Parser for downsample_fraction flags accepting float or U(min, max)."""

  def parse(self, argument: float | int | str | None) -> float | str:
    """Parses flag argument into a float or normalized 'U(min, max)' string."""
    if argument is None or (isinstance(argument, str) and not argument):
      return NO_DOWNSAMPLING
    frac, min_val, max_val = parse_downsample_fraction(argument)
    if min_val > 0.0 and max_val > 0.0:
      return f'U({min_val:g}, {max_val:g})'
    return frac

  def flag_type(self) -> str:
    """Returns the flag type description."""
    return 'float or U(min, max)'


def define_downsample_fraction_flag(
    name: str,
    default: float | str,
    help_text: str,
) -> flags.FlagHolder:  # pylint: disable=g-bare-generic
  """Defines a flag accepting a float in (0.0, 1.0] or 'U(min, max)'."""
  return flags.DEFINE(
      parser=DownsampleFractionParser(),
      name=name,
      default=default,
      help=help_text,
      serializer=flags.ArgumentSerializer(),
  )


def apply_downsample_fraction_to_sample_options(
    sample_options: deepvariant_pb2.SampleOptions,
    value: float | int | str | None,
) -> None:
  """Populates downsample_fraction fields on SampleOptions from flag value."""
  try:
    frac, min_val, max_val = parse_downsample_fraction(value)
  except ValueError as e:
    errors.log_and_raise(str(e), errors.CommandLineError)
    return
  if min_val > 0.0 and max_val > 0.0:
    sample_options.downsample_fraction = NO_DOWNSAMPLING
    sample_options.downsample_fraction_min = min_val
    sample_options.downsample_fraction_max = max_val
  elif frac != NO_DOWNSAMPLING:
    sample_options.downsample_fraction = frac
    sample_options.downsample_fraction_min = 0.0
    sample_options.downsample_fraction_max = 0.0
  else:
    sample_options.downsample_fraction = NO_DOWNSAMPLING
    sample_options.downsample_fraction_min = 0.0
    sample_options.downsample_fraction_max = 0.0


def _apply_per_sample_overrides(
    options: deepvariant_pb2.MakeExamplesOptions,
    overrides_str: str | None,
) -> None:
  """Parses --per_sample_overrides and sets per-sample SampleOptions fields.

  Parses a comma-separated string of 'flag_name:role' entries and sets the
  corresponding boolean field on the SampleOptions proto for the sample
  with the matching role. This allows enabling flags (like
  sort_by_alt_allele_support) for specific samples only.

  Args:
    options: The MakeExamplesOptions proto with sample_options already
      populated.
    overrides_str: Comma-separated 'flag_name:role' entries, e.g.
      'sort_by_alt_allele_support:pangenome'. None or empty means no overrides.

  Raises:
    errors.CommandLineError: If a role doesn't match any sample, the flag
      name is not in SUPPORTED_PER_SAMPLE_OVERRIDES, or the format is
      invalid.
  """
  if not overrides_str:
    return

  role_to_sample = {s.role: s for s in options.sample_options}

  for entry in overrides_str.split(','):
    entry = entry.strip()
    if not entry:
      continue
    parts = entry.split(':')
    if len(parts) != 2 or not parts[0] or not parts[1]:
      errors.log_and_raise(
          f'Invalid per_sample_overrides format: {entry!r}. '
          'Expected "flag_name:sample_role".',
          errors.CommandLineError,
      )
    flag_name, role = parts

    if flag_name not in SUPPORTED_PER_SAMPLE_OVERRIDES:
      errors.log_and_raise(
          f'Unsupported per-sample override flag: {flag_name!r}. '
          f'Supported flags: {sorted(SUPPORTED_PER_SAMPLE_OVERRIDES)}',
          errors.CommandLineError,
      )

    if role not in role_to_sample:
      errors.log_and_raise(
          f'Unknown sample role in per_sample_overrides: {role!r}. '
          f'Available roles: {sorted(role_to_sample.keys())}',
          errors.CommandLineError,
      )

    sample = role_to_sample[role]
    setattr(sample, flag_name, True)
    logging.info(
        'Per-sample override: set %s=True for sample role %r',
        flag_name,
        role,
    )


def shared_flags_to_options(
    add_flags: bool,
    flags_obj: flags.FlagValues,
    samples_in_order: List[deepvariant_pb2.SampleOptions],
    sample_role_to_train: str,
    main_sample_index: int,
) -> deepvariant_pb2.MakeExamplesOptions:
  """Creates options from flags that are shared, along with given samples."""
  read_reqs = reads_pb2.ReadRequirements(
      keep_duplicates=_KEEP_DUPLICATES.value,
      keep_supplementary_alignments=_KEEP_SUPPLEMENTARY_ALIGNMENTS.value,
      keep_secondary_alignments=_KEEP_SECONDARY_ALIGNMENTS.value,
      min_base_quality=_MIN_BASE_QUALITY.value,
      min_mapping_quality=_MIN_MAPPING_QUALITY.value,
      min_base_quality_mode=reads_pb2.ReadRequirements.ENFORCED_BY_CLIENT,
  )

  logging.vlog(3, 'ReadRequirements are: %s', read_reqs)

  pic_options = pileup_image.default_options(read_requirements=read_reqs)

  allele_counter_options = deepvariant_pb2.AlleleCounterOptions(
      partition_size=_PARTITION_SIZE.value,
      read_requirements=read_reqs,
      track_ref_reads=_TRACK_REF_READS.value,
      normalize_reads=_NORMALIZE_READS.value,
      keep_legacy_behavior=_KEEP_LEGACY_ALLELE_COUNTER_BEHAVIOR.value,
  )

  options = deepvariant_pb2.MakeExamplesOptions(
      exclude_contigs=exclude_contigs.EXCLUDED_HUMAN_CONTIGS,
      random_seed=_RANDOM_SEED.value,
      calling_regions=None,  # This will be overridden later.
      read_requirements=read_reqs,
      allele_counter_options=allele_counter_options,
      pic_options=pic_options,
      n_cores=1,
      task_id=0,
      num_shards=0,
      min_shared_contigs_basepairs=0.9,
      sample_options=samples_in_order,
      main_sample_index=main_sample_index,
      sample_role_to_train=sample_role_to_train,
      deterministic_serialization=_DETERMINISTIC_SERIALIZATION.value,
      shuffle_training_regions=_SHUFFLE_TRAINING_REGIONS.value,
      write_small_model_examples=_WRITE_SMALL_MODEL_EXAMPLES.value,
      call_small_model_examples=_CALL_SMALL_MODEL_EXAMPLES.value,
      small_model_snp_gq_threshold=_SMALL_MODEL_SNP_GQ_THRESHOLD.value,
      small_model_indel_gq_threshold=_SMALL_MODEL_INDEL_GQ_THRESHOLD.value,
      small_model_call_multiallelics=_SMALL_MODEL_CALL_MULTIALLELICS.value,
      small_model_inference_batch_size=_SMALL_MODEL_INFERENCE_BATCH_SIZE.value,
      small_model_vaf_context_window_size=_SMALL_MODEL_VAF_CONTEXT_WINDOW_SIZE.value,
      small_model_emit_all_candidates=_SMALL_MODEL_EMIT_ALL_CANDIDATES.value,
      downsample_classes=list(map(float, _DOWNSAMPLE_CLASSES.value)),
      sample_mean_coverage_on_calling_regions=_SAMPLE_MEAN_COVERAGE_ON_CALLING_REGIONS.value,
      enable_methylation_calling=_ENABLE_METHYLATION_CALLING.value,
      methylation_calling_threshold=_METHYLATION_CALLING_THRESHOLD.value,
      enable_methylation_aware_phasing=_ENABLE_METHYLATION_AWARE_PHASING.value,
      assign_phase_from_normal=_ASSIGN_PHASE_FROM_NORMAL.value,
      assign_phase_from_pangenome=_ASSIGN_PHASE_FROM_PANGENOME.value,
      filter_low_vaf_candidates=_FILTER_LOW_VAF_CANDIDATES.value,
      low_vaf_threshold=_LOW_VAF_THRESHOLD.value,
      low_vaf_max_base_quality=_LOW_VAF_MAX_BASE_QUALITY.value,
      low_vaf_max_mapping_quality=_LOW_VAF_MAX_MAPPING_QUALITY.value,
  )

  if add_flags:
    if _USE_REJECTED_ALLELES.value:
      options.use_rejected_alleles = _USE_REJECTED_ALLELES.value

    options.mode = make_examples_core.parse_proto_enum_flag(
        deepvariant_pb2.MakeExamplesOptions.Mode, _MODE.value.upper()
    )

    if _INTERSECT_CALLING_REGIONS_WITH_CONFIDENT_REGIONS.value is not None:
      options.intersect_calling_regions_with_confident_regions = (
          _INTERSECT_CALLING_REGIONS_WITH_CONFIDENT_REGIONS.value
      )
    else:
      options.intersect_calling_regions_with_confident_regions = (
          options.mode == deepvariant_pb2.MakeExamplesOptions.Mode.TRAINING
      )

    options.labeler_algorithm = make_examples_core.parse_proto_enum_flag(
        deepvariant_pb2.MakeExamplesOptions.LabelerAlgorithm,
        _LABELER_ALGORITHM.value.upper(),
    )

    options.variant_caller = make_examples_core.parse_proto_enum_flag(
        deepvariant_pb2.MakeExamplesOptions.VariantCaller,
        _VARIANT_CALLER.value.upper(),
    )

    if _REF.value:
      options.reference_filename = _REF.value
    if _CONFIDENT_REGIONS.value:
      options.confident_regions_filename = _CONFIDENT_REGIONS.value
    if _DENOVO_REGIONS.value:
      options.denovo_regions_filename = _DENOVO_REGIONS.value
    if _TRUTH_VARIANTS.value:
      options.truth_variants_filename = _TRUTH_VARIANTS.value
    if _SEQUENCING_TYPE.value:
      options.pic_options.sequencing_type = (
          make_examples_core.parse_proto_enum_flag(
              deepvariant_pb2.PileupImageOptions.SequencingType,
              _SEQUENCING_TYPE.value,
          )
      )

    if _CHANNELS.value:
      errors.log_and_raise(
          '--channels is no longer supported. Use the'
          ' `--channel_list` flag instead. A good default value to use is'
          ' `--channel_list=read_base,base_quality,mapping_quality,strand,read_supports_variant,base_differs_from_ref`.',
          errors.CommandLineError,
      )

    channel_set = []
    channels_enum = None
    if make_examples_core.in_calling_mode(options) and flags_obj.checkpoint:
      model_example_info_json = (
          make_examples_core.get_model_example_info_json_path(
              _CHECKPOINT.value, _CHECKPOINT_JSON.value  # pyrefly: ignore[bad-argument-type]
          )
      )
      _, channels_enum, _ = dv_utils.get_shape_and_channels_from_json(
          f'{model_example_info_json}'
      )
    if channels_enum is not None:
      for c_enum in channels_enum:
        if c_enum not in dv_constants.CHANNEL_ENUM_TO_STRING:
          errors.log_and_raise(
              'Channel "{}" does not map to an available opt channel: {}'
              .format(
                  c_enum,
                  f'{list(dv_constants.CHANNEL_ENUM_TO_STRING.keys())}',
              ),
              errors.CommandLineError,
          )
        channel_set.append(dv_constants.CHANNEL_ENUM_TO_STRING[c_enum])
    elif _CHANNEL_LIST.value:
      if 'BASE_CHANNELS' in _CHANNEL_LIST.value:
        channel_list = _CHANNEL_LIST.value.replace(
            'BASE_CHANNELS', ','.join(dv_constants.PILEUP_DEFAULT_CHANNELS)
        )
      else:
        channel_list = _CHANNEL_LIST.value
      for channel in re.split('[, ]+', channel_list):
        if channel and channel not in dv_constants.CHANNELS:
          errors.log_and_raise(
              'Channel "{}" is not one of the available opt channels: {}'
              .format(channel, ', '.join(dv_constants.CHANNELS)),
              errors.CommandLineError,
          )
        channel_set.append(channel)
      # Alt aligned channels can only be added programmatically if
      # --alt_aligned_pileup is set to diff_channels or base_channels.
      # These channels must always be the last in channel_set.
      if _ALT_ALIGNED_PILEUP.value == 'diff_channels':
        channel_set.append('diff_channels_alternate_allele_1')
        channel_set.append('diff_channels_alternate_allele_2')
      if _ALT_ALIGNED_PILEUP.value == 'base_channels':
        channel_set.append('base_channels_alternate_allele_1')
        channel_set.append('base_channels_alternate_allele_2')

    elif not make_examples_core.in_candidate_sweep_mode(options):
      errors.log_and_raise(
          '--channel_list is required. A good default value to use is'
          ' `--channel_list=read_base,base_quality,mapping_quality,strand,read_supports_variant,base_differs_from_ref`.',
          errors.CommandLineError,
      )

    if _STRIP_BASE_QUALITY_SCORES.value and channel_set:
      quality_channels_present = [
          c for c in channel_set if c in _QUALITY_DEPENDENT_CHANNELS
      ]
      if quality_channels_present:
        if channels_enum is not None:
          # Calling mode: channels are dictated by the model, so we can't
          # remove them without breaking tensor shape. Warn instead.
          logging.warning(
              '--strip_base_quality_scores is set but the model requires'
              ' quality-dependent channels: %s. These channels will be'
              ' all-zeros.',
              quality_channels_present,
          )
        else:
          # Training / explicit --channel_list mode: remove quality channels.
          channel_set = [
              c for c in channel_set if c not in _QUALITY_DEPENDENT_CHANNELS
          ]
          logging.info(
              '--strip_base_quality_scores: automatically removed'
              ' quality-dependent channels: %s',
              quality_channels_present,
          )

    options.pic_options.channels[:] = channel_set
    options.pic_options.num_channels += len(channel_set)

    if _MULTI_ALLELIC_MODE.value:
      multi_allelic_enum = {
          'include_het_alt_images': (
              deepvariant_pb2.PileupImageOptions.ADD_HET_ALT_IMAGES
          ),
          'exclude_het_alt_images': (
              deepvariant_pb2.PileupImageOptions.NO_HET_ALT_IMAGES
          ),
      }[_MULTI_ALLELIC_MODE.value]
      options.pic_options.multi_allelic_mode = multi_allelic_enum

    if _PILEUP_IMAGE_WIDTH.value:
      options.pic_options.width = _PILEUP_IMAGE_WIDTH.value

    # Methylation related flags.
    if _ENABLE_METHYLATION_CALLING.value:
      options.enable_methylation_calling = _ENABLE_METHYLATION_CALLING.value
      if not _TRACK_REF_READS.value:
        errors.log_and_raise(
            '--track_ref_reads must be set to True when'
            ' --enable_methylation_calling is set.',
            errors.CommandLineError,
        )
    if _METHYLATION_CALLING_THRESHOLD.value:
      options.methylation_calling_threshold = (
          _METHYLATION_CALLING_THRESHOLD.value
      )
    if _ENABLE_METHYLATION_AWARE_PHASING.value:
      options.enable_methylation_aware_phasing = (
          _ENABLE_METHYLATION_AWARE_PHASING.value
      )
    if _EXCLUDE_CONTIGS_FOR_METHYLATION_PHASING.value:
      contigs = _EXCLUDE_CONTIGS_FOR_METHYLATION_PHASING.value.replace(
          ',', ' '
      ).split()
      options.exclude_contigs_for_methylation_phasing[:] = contigs

    # DirectPhasing related flags.
    if _PHASE_READS.value:
      if not _TRACK_REF_READS.value:
        errors.log_and_raise(
            '--track_ref_reads must be set to True when --phase_reads is set.',
            errors.CommandLineError,
        )
      options.phase_reads = _PHASE_READS.value
    phase_region_padding = dv_constants.PHASE_READS_REGION_PADDING_PCT
    if phase_region_padding:
      options.phase_reads_region_padding_pct = phase_region_padding
    if _PHASE_MAX_CANDIDATES.value:
      options.phase_max_candidates = _PHASE_MAX_CANDIDATES.value
    options.direct_phasing_options.min_alleles_to_phase = (
        _MIN_ALLELES_TO_PHASE.value
    )

    options.pic_options.alt_aligned_pileup = _ALT_ALIGNED_PILEUP.value
    options.pic_options.types_to_alt_align = _TYPES_TO_ALT_ALIGN.value

    if _ADD_SUPPORTING_OTHER_ALT_COLOR.value:
      options.pic_options.other_allele_supporting_read_alpha = 0.3

    if _SELECT_VARIANT_TYPES.value:
      options.select_variant_types[:] = _SELECT_VARIANT_TYPES.value.split()
      for svt in options.select_variant_types:
        if svt not in make_examples_core.VARIANT_TYPE_SELECTORS:
          errors.log_and_raise(
              'Select variant type {} not recognized. Allowed values are {}'
              .format(
                  svt, ', '.join(make_examples_core.VARIANT_TYPE_SELECTORS)
              ),
              errors.CommandLineError,
          )

    (
        num_shards,
        examples,
        candidates,
        candidates_tsv,
        gvcf,
        runtime_by_region,
        read_phases_output,
        phasing_error_stats_output,
    ) = sharded_file_utils.resolve_filespecs(
        _TASK.value,
        _EXAMPLES.value or '',
        _CANDIDATES.value or '',
        _CANDIDATES_TSV.value or '',
        _GVCF.value or '',
        _RUNTIME_BY_REGION.value or '',
        _OUTPUT_LOCAL_READ_PHASING.value or '',
        _OUTPUT_PHASING_ERROR_STATS.value or '',
    )
    options.examples_filename = examples
    options.candidates_filename = candidates
    options.candidates_tsv = candidates_tsv
    options.gvcf_filename = gvcf
    options.include_med_dp = _INCLUDE_MED_DP.value
    options.task_id = _TASK.value
    options.num_shards = num_shards
    options.runtime_by_region = runtime_by_region
    options.read_phases_output = read_phases_output
    options.phasing_error_stats_output = phasing_error_stats_output

    if _PARSE_SAM_AUX_FIELDS.value:
      logging.warning(
          '--parse_sam_aux_fields is deprecated. %s',
          _AUX_FIELD_CHANNEL_DESCRIPTION,
      )

    if _AUX_FIELDS_TO_KEEP.value:
      logging.warning(
          '--aux_fields_to_keep is deprecated. %s',
          _AUX_FIELD_CHANNEL_DESCRIPTION,
      )

    aux_fields_to_keep = make_examples_core.resolve_sam_aux_fields(
        flags_obj=flags_obj,
        provided_channels=channel_set,
    )
    options.parse_sam_aux_fields = bool(aux_fields_to_keep)
    options.aux_fields_to_keep[:] = aux_fields_to_keep
    logging.info('Parsing AUX Fields: %s', options.aux_fields_to_keep)
    options.use_original_quality_scores = _USE_ORIGINAL_QUALITY_SCORES.value
    options.strip_base_quality_scores = _STRIP_BASE_QUALITY_SCORES.value

    if _ADD_HP_CHANNEL.value:
      errors.log_and_raise(
          '--add_hp_channel is no longer supported. Add `haplotype` to the'
          ' `--channel_list` flag instead.',
          errors.CommandLineError,
      )

    if _REVERSE_HAPLOTYPES.value and _RANDOM_REVERSE_HAPLOTYPES.value:
      errors.log_and_raise(
          '--reverse_haplotypes and --random_reverse_haplotypes cannot both be'
          ' set to True.',
          errors.CommandLineError,
      )

    options.pic_options.sort_by_haplotypes = _SORT_BY_HAPLOTYPES.value
    options.pic_options.reverse_haplotypes = _REVERSE_HAPLOTYPES.value
    options.pic_options.random_reverse_haplotypes = (
        _RANDOM_REVERSE_HAPLOTYPES.value
    )

    options.pic_options.sort_by_alt_allele_support = (
        _SORT_BY_ALT_ALLELE_SUPPORT.value
    )

    _apply_per_sample_overrides(options, _PER_SAMPLE_OVERRIDES.value)

    if _WRITE_RUN_INFO.value and examples:
      options.run_info_filename = examples + _RUN_INFO_FILE_EXTENSION

    options.calling_regions.extend(
        calling_regions_utils.parse_regions_flag(_REGIONS.value)
    )
    options.exclude_calling_regions.extend(
        calling_regions_utils.parse_regions_flag(_EXCLUDE_REGIONS.value)
    )

    options.realigner_enabled = _REALIGN_READS.value
    options.max_read_length_to_realign = _MAX_READ_LENGTH_TO_REALIGN.value
    options.trim_reads_for_pileup = _TRIM_READS_FOR_PILEUP.value
    if (
        _ALT_ALIGNED_PILEUP.value != 'none'
        and not options.trim_reads_for_pileup
    ):
      logging.warning(
          'Automatically setting --trim_reads_for_pileup to True '
          'because --alt_aligned_pileup is set.'
      )
      options.trim_reads_for_pileup = True

    options.joint_realignment = _ENABLE_JOINT_REALIGNMENT.value
    options.realigner_options.CopyFrom(
        realigner.realigner_config(
            normalize_reads=_NORMALIZE_READS.value,
            keep_legacy_allele_counter_behavior=(
                _KEEP_LEGACY_ALLELE_COUNTER_BEHAVIOR.value
            ),
            enable_strict_insertion_filter=_ENABLE_STRICT_INSERTION_FILTER.value,
        )
    )

    # When strip_base_quality_scores is set, override all quality thresholds to
    # 0 so that zero-filled quality scores don't cause all reads to be filtered.
    if _STRIP_BASE_QUALITY_SCORES.value:
      if flags_obj['min_base_quality'].present:
        errors.log_and_raise(
            '--strip_base_quality_scores and --min_base_quality cannot both be'
            ' set. When quality scores are stripped, min_base_quality is'
            ' automatically set to 0.',
            errors.CommandLineError,
        )
      if _USE_ORIGINAL_QUALITY_SCORES.value:
        errors.log_and_raise(
            '--strip_base_quality_scores and --use_original_quality_scores'
            ' cannot both be set. Stripping replaces all quality scores with'
            ' zeros, making OQ tags meaningless.',
            errors.CommandLineError,
        )
      logging.info(
          '--strip_base_quality_scores: setting min_base_quality,'
          ' dbg_min_base_quality, ws_min_base_quality, and'
          ' low_vaf_max_base_quality to 0.'
      )
      options.read_requirements.min_base_quality = 0
      options.allele_counter_options.read_requirements.min_base_quality = 0
      options.pic_options.read_requirements.min_base_quality = 0
      options.realigner_options.dbg_config.min_base_quality = 0
      options.realigner_options.ws_config.min_base_quality = 0
      options.low_vaf_max_base_quality = 0

    if (
        options.mode == deepvariant_pb2.MakeExamplesOptions.TRAINING
        and _TRAINING_RANDOM_EMIT_REF_SITES.value != NO_RANDOM_REF
    ):
      options.sample_options[
          main_sample_index
      ].variant_caller_options.fraction_reference_sites_to_emit = (
          _TRAINING_RANDOM_EMIT_REF_SITES.value
      )

    if _USE_ALLELE_FREQUENCY.value:
      errors.log_and_raise(
          '--use_allele_frequency is no longer supported. Add'
          ' `allele_frequency` to the `--channel_list` flag instead.',
          errors.CommandLineError,
      )
    if 'allele_frequency' in channel_set and not _POPULATION_VCFS.value:
      errors.log_and_raise(
          (
              'If the allele_frequency channel is set then population_vcfs '
              'must be provided.'
          ),
          errors.CommandLineError,
      )
    if _POPULATION_VCFS.value:
      for path in re.split(',| ', _POPULATION_VCFS.value):
        options.population_vcf_filenames.extend(gfile.Glob(path))
    options.max_reads_per_partition = _MAX_READS_PER_PARTITION.value
    options.max_reads_for_dynamic_bases_per_region = (
        _MAX_READS_FOR_DYNAMIC_BASES_PER_REGION.value
    )
    options.use_ref_for_cram = _USE_REF_FOR_CRAM.value
    options.hts_block_size = _HTS_BLOCK_SIZE.value
    options.logging_every_n_candidates = _LOGGING_EVERY_N_CANDIDATES.value
    options.customized_classes_labeler_classes_list = (
        _CUSTOMIZED_CLASSES_LABELER_CLASSES_LIST.value
    )
    options.customized_classes_labeler_info_field_name = (
        _CUSTOMIZED_CLASSES_LABELER_INFO_FIELD_NAME.value
    )
    if _CUSTOMIZED_CLASSES_LABELER_MAX_INSERTION_SIZE.value is not None:
      options.customized_classes_labeler_max_insertion_size = (
          _CUSTOMIZED_CLASSES_LABELER_MAX_INSERTION_SIZE.value
      )
    if _CUSTOMIZED_CLASSES_LABELER_MAX_DELETION_SIZE.value is not None:
      options.customized_classes_labeler_max_deletion_size = (
          _CUSTOMIZED_CLASSES_LABELER_MAX_DELETION_SIZE.value
      )
    options.customized_classes_labeler_filter_unmatched_indels_only = (
        _CUSTOMIZED_CLASSES_LABELER_FILTER_UNMATCHED_INDELS_ONLY.value
    )
    options.haplotype_labeler_use_phasing = _HAPLOTYPE_LABELER_USE_PHASING.value
    options.output_phase_info = _OUTPUT_PHASE_INFO.value

  options.discard_non_dna_regions = _DISCARD_NON_DNA_REGIONS.value

  mean_coverage_per_sample = list(map(float, _MEAN_COVERAGE_PER_SAMPLE.value))
  if mean_coverage_per_sample:
    for sample_index, sample_options in enumerate(options.sample_options):
      if sample_index < len(mean_coverage_per_sample):
        sample_options.mean_coverage = mean_coverage_per_sample[sample_index]

  if _EXCLUDE_VARIANTS_VCF_FILENAME.value:
    options.exclude_variants_vcf_filename = _EXCLUDE_VARIANTS_VCF_FILENAME.value

  if _EXCLUDE_VARIANTS_AF_THRESHOLD.value:
    options.exclude_variants_af_threshold = _EXCLUDE_VARIANTS_AF_THRESHOLD.value

  if _SKIP_PILEUP_IMAGE_GENERATION.value:
    if not _WRITE_SMALL_MODEL_EXAMPLES.value:
      errors.log_and_raise(
          '--skip_pileup_image_generation can only be set when generating small'
          ' model examples.',
          errors.CommandLineError,
      )
    options.skip_pileup_image_generation = _SKIP_PILEUP_IMAGE_GENERATION.value

  if _SKIP_IMAGE_DATA_FOR_ORACLE_ANALYSIS.value:
    if _SKIP_PILEUP_IMAGE_GENERATION.value or _WRITE_SMALL_MODEL_EXAMPLES.value:
      errors.log_and_raise(
          '--skip_image_data_for_oracle_analysis is not compatible with'
          ' small model flags (--skip_pileup_image_generation,'
          ' --write_small_model_examples).',
          errors.CommandLineError,
      )
    options.skip_image_data_for_oracle_analysis = True

  if (
      _SMALL_MODEL_VAF_CONTEXT_WINDOW_SIZE.value > 0
      and _SMALL_MODEL_VAF_CONTEXT_WINDOW_SIZE.value % 2 == 0
  ):
    errors.log_and_raise(
        '--small_model_vaf_context_window_size must be an odd number.',
        errors.CommandLineError,
    )
  if _OUTPUT_DEBUG_INFO.value:
    options.output_debug_info = _OUTPUT_DEBUG_INFO.value

  return options


def check_options_are_valid(
    options: deepvariant_pb2.MakeExamplesOptions, main_sample_index: int
):
  """Checks that all the options chosen make sense together."""

  # Check arguments that apply to any mode.
  if not options.reference_filename:
    errors.log_and_raise('ref argument is required.', errors.CommandLineError)

  if not options.examples_filename and not options.candidates_tsv:
    errors.log_and_raise(
        'examples argument is required unless --candidates_tsv is specified.',
        errors.CommandLineError,
    )
  if options.n_cores != 1:
    errors.log_and_raise(
        'Currently only supports n_cores == 1 but got {}.'.format(
            options.n_cores
        ),
        errors.CommandLineError,
    )

  main_sample = options.sample_options[main_sample_index]
  if not main_sample.reads_filenames:
    errors.log_and_raise('reads argument is required.', errors.CommandLineError)

  if make_examples_core.in_candidate_sweep_mode(options):
    # In candidate_sweep mode there is nothing to check here.
    pass
  elif make_examples_core.in_training_mode(options):
    if not options.truth_variants_filename:
      errors.log_and_raise(
          'truth_variants is required when in training mode.',
          errors.CommandLineError,
      )
    if not options.confident_regions_filename:
      if (
          options.variant_caller
          == deepvariant_pb2.MakeExamplesOptions.VCF_CANDIDATE_IMPORTER
      ):
        logging.info(
            'Note: --confident_regions is optional with '
            'vcf_candidate_importer. '
            'You did not specify --confident_regions, which means '
            'examples will be generated for the whole region.'
        )
      else:
        errors.log_and_raise(
            'confident_regions is required when in training mode.',
            errors.CommandLineError,
        )
    if options.gvcf_filename:
      errors.log_and_raise(
          'gvcf is not allowed in training mode.', errors.CommandLineError
      )
    if (
        options.variant_caller
        == deepvariant_pb2.MakeExamplesOptions.VCF_CANDIDATE_IMPORTER
        and main_sample.proposed_variants_filename
    ):
      errors.log_and_raise(
          (
              '--proposed_variants* should not be used with '
              'vcf_candidate_importer in training mode. '
              'Use --truth_variants to pass in the candidates '
              'with correct labels for training.'
          ),
          errors.CommandLineError,
      )
  else:
    # Check for argument issues specific to calling mode.
    for sample in options.sample_options:
      # If there are reads, there must be a sample name too.
      if sample.reads_filenames:
        if sample.variant_caller_options.sample_name == _UNKNOWN_SAMPLE:
          errors.log_and_raise(
              'sample_name must be specified for all samples in calling mode.',
              errors.CommandLineError,
          )
    if main_sample.variant_caller_options.gq_resolution < 1:
      errors.log_and_raise(
          'gq_resolution must be a positive integer.', errors.CommandLineError
      )

    if options.truth_variants_filename:
      errors.log_and_raise(
          'Do not specify --truth_variants in calling mode.',
          errors.CommandLineError,
      )

    if (
        options.variant_caller
        == deepvariant_pb2.MakeExamplesOptions.VCF_CANDIDATE_IMPORTER
    ):
      if any(
          o.proposed_variants_filename is None for o in options.sample_options
      ):
        errors.log_and_raise(
            (
                '--proposed_variants* is required with vcf_candidate_importer'
                ' in calling mode.'
            ),
            errors.CommandLineError,
        )

  small_indels_frac = _VSC_MIN_INDEL_FRACTION_FOR_SMALL_INDELS.value
  large_indels_frac = _VSC_MIN_INDEL_FRACTION_FOR_LARGE_INDELS.value
  threshold = _VSC_SMALL_INDEL_THRESHOLD.value
  new_flags_present = [
      small_indels_frac > 0,
      large_indels_frac > 0,
      threshold > 0,
  ]
  if any(new_flags_present) and not all(new_flags_present):
    errors.log_and_raise(
        '--vsc_min_indel_fraction_for_small_indels, '
        '--vsc_min_indel_fraction_for_large_indels, and '
        '--vsc_small_indel_threshold must be specified together.'
    )
  if all(new_flags_present):
    if not 0 < small_indels_frac < 1.0:
      errors.log_and_raise(
          '--vsc_min_indel_fraction_for_small_indels must be between 0 and 1.'
      )
    if not 0 < large_indels_frac < 1.0:
      errors.log_and_raise(
          '--vsc_min_indel_fraction_for_large_indels must be between 0 and 1.'
      )
    if threshold < 1:
      errors.log_and_raise('--vsc_small_indel_threshold must be >= 1.')
  if _VSC_MIN_FRACTION_INDELS.present and threshold > 0:
    logging.warning(
        'vsc_min_fraction_indels is ignored when vsc_small_indel_threshold is'
        ' set.'
    )

  # Validate split insertion threshold flags.
  ins_small = _VSC_MIN_FRACTION_FOR_SMALL_INSERTIONS.value
  ins_large = _VSC_MIN_FRACTION_FOR_LARGE_INSERTIONS.value
  ins_thresh = _VSC_SMALL_INSERTION_THRESHOLD.value
  ins_flags_present = [ins_small > 0, ins_large > 0, ins_thresh > 0]
  if any(ins_flags_present) and not all(ins_flags_present):
    errors.log_and_raise(
        '--vsc_min_fraction_for_small_insertions, '
        '--vsc_min_fraction_for_large_insertions, and '
        '--vsc_small_insertion_threshold must be specified together.'
    )
  if all(ins_flags_present):
    if not 0 < ins_small < 1.0:
      errors.log_and_raise(
          '--vsc_min_fraction_for_small_insertions must be between 0 and 1.'
      )
    if not 0 < ins_large < 1.0:
      errors.log_and_raise(
          '--vsc_min_fraction_for_large_insertions must be between 0 and 1.'
      )
    if ins_thresh < 1:
      errors.log_and_raise('--vsc_small_insertion_threshold must be >= 1.')
    if all(new_flags_present):
      logging.warning(
          'Split insertion flags override unified indel flags for insertions.'
      )

  # Validate split deletion threshold flags.
  del_small = _VSC_MIN_FRACTION_FOR_SMALL_DELETIONS.value
  del_large = _VSC_MIN_FRACTION_FOR_LARGE_DELETIONS.value
  del_thresh = _VSC_SMALL_DELETION_THRESHOLD.value
  del_flags_present = [del_small > 0, del_large > 0, del_thresh > 0]
  if any(del_flags_present) and not all(del_flags_present):
    errors.log_and_raise(
        '--vsc_min_fraction_for_small_deletions, '
        '--vsc_min_fraction_for_large_deletions, and '
        '--vsc_small_deletion_threshold must be specified together.'
    )
  if all(del_flags_present):
    if not 0 < del_small < 1.0:
      errors.log_and_raise(
          '--vsc_min_fraction_for_small_deletions must be between 0 and 1.'
      )
    if not 0 < del_large < 1.0:
      errors.log_and_raise(
          '--vsc_min_fraction_for_large_deletions must be between 0 and 1.'
      )
    if del_thresh < 1:
      errors.log_and_raise('--vsc_small_deletion_threshold must be >= 1.')
    if all(new_flags_present):
      logging.warning(
          'Split deletion flags override unified indel flags for deletions.'
      )

  multiplier = _VSC_MIN_FRACTION_MULTIPLIER.value
  if (multiplier <= 0 or multiplier > 1.0) and multiplier != float('inf'):
    errors.log_and_raise(
        '--vsc_min_fraction_multiplier must be within (0-1] interval, or set '
        'inf to only use candidates from the target sample. '
        'Currently set to: {}'.format(multiplier),
        errors.CommandLineError,
    )

  total_pileup_height = sum(
      [sample.pileup_height for sample in options.sample_options]
  )
  # Height constraint for Slim InceptionV3 implementation.
  # For Keras,
  # https://www.tensorflow.org/api_docs/python/tf/keras/applications/inception_v3/InceptionV3
  # mentioned only "width and height should be no smaller than 75", so we might
  # want to update this later.
  if total_pileup_height < 75 or total_pileup_height > 362:
    errors.log_and_raise('Total pileup image heights must be between 75-362.')

  if (
      options.pic_options.random_reverse_haplotypes
      and options.mode == deepvariant_pb2.MakeExamplesOptions.CALLING
  ):
    errors.log_and_raise(
        '--random_reverse_haplotypes cannot be used in calling mode.',
        errors.CommandLineError,
    )

  for sample in options.sample_options:
    has_min = sample.downsample_fraction_min != 0.0
    has_max = sample.downsample_fraction_max != 0.0
    if has_min or has_max:
      if options.mode == deepvariant_pb2.MakeExamplesOptions.CALLING:
        errors.log_and_raise(
            'Uniform downsample_fraction U(min, max) cannot be used in '
            'calling mode.',
            errors.CommandLineError,
        )
      if not (
          0.0
          < sample.downsample_fraction_min
          <= sample.downsample_fraction_max
          <= 1.0
      ):
        errors.log_and_raise(
            'downsample_fraction_min and downsample_fraction_max must satisfy '
            '0.0 < min <= max <= 1.0.',
            errors.CommandLineError,
        )
      if sample.downsample_fraction != NO_DOWNSAMPLING:
        errors.log_and_raise(
            'Cannot set both scalar downsample_fraction and '
            'downsample_fraction_min/max on the same sample.',
            errors.CommandLineError,
        )


def register_examples_or_candidates_tsv_validator(
    flag_values: flags.FlagValues | None = None,
) -> None:
  """Ensures at least one of --examples or --candidates_tsv is specified."""
  flags.register_multi_flags_validator(
      ['examples', 'candidates_tsv'],
      lambda flags_dict: bool(
          flags_dict['examples'] or flags_dict['candidates_tsv']
      ),
      message=(
          'At least one of --examples or --candidates_tsv must be specified.'
      ),
      flag_values=flag_values,
  )
