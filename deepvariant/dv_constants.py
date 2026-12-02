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
"""Common constants shared across DeepVariant's codebase.

This file is for very general constants in the code that end up needing to be
accessed in a variety of places, often in live code as well as throughout the
code in tests.
"""

import enum
from deepvariant.protos import deepvariant_pb2

# Default width [in basepairs] for our DeepVariant data tensor.
PILEUP_DEFAULT_WIDTH = 221

# Default height [in rows] for our DeepVariant data tensor.
PILEUP_DEFAULT_HEIGHT = 100

# Default channels if none are provided
PILEUP_DEFAULT_CHANNELS = [
    'read_base',
    'base_quality',
    'mapping_quality',
    'strand',
    'read_supports_variant',
    'base_differs_from_ref',
]

# Channels that include insert size.
PILEUP_CHANNELS_WITH_INSERT_SIZE = [
    'read_base',
    'base_quality',
    'mapping_quality',
    'strand',
    'read_supports_variant',
    'base_differs_from_ref',
    'insert_size',
]

# Not a default because it's hard-coded into the code.
PILEUP_NUM_CHANNELS = len(PILEUP_DEFAULT_CHANNELS)

# The dimensions of a pileup image tensor as height x width x rank.
PILEUP_DEFAULT_DIMS = [
    PILEUP_DEFAULT_HEIGHT,
    PILEUP_DEFAULT_WIDTH,
    PILEUP_NUM_CHANNELS,
]

# Number of classes represented in the data set. The three classes are
# homozygous reference (0), heterozygous (1) and homozygous alternative (2).
NUM_CLASSES = 3
NUM_DENOVO_CLASSES = 2

# Default sample name if no sample name is found from the BAM header.
DEFAULT_SAMPLE_NAME = 'default'

# Define all available channels, configured using --channel_list
CHANNELS = [
    'read_base',
    'base_quality',
    'mapping_quality',
    'strand',
    'read_supports_variant',
    'base_differs_from_ref',
    'haplotype',
    'allele_frequency',
    'diff_channels_alternate_allele_1',
    'diff_channels_alternate_allele_2',
    'read_mapping_percent',
    'avg_base_quality',
    'identity',
    'gap_compressed_identity',
    'gc_content',
    'is_homopolymer',
    'homopolymer_weighted',
    'blank',
    'insert_size',
    'base_channels_alternate_allele_1',
    'base_channels_alternate_allele_2',
    'mean_coverage',
    'base_methylation',
    'base_6ma',
    'read_supports_variant_fuzzy',
    'supplementary_alignment',
    'allele_sample_probability',
    'homopolymer_insertion_quality',
    'homopolymer_deletion_quality',
    'inter_homopolymer_insertion_quality',
    'insertion_length_base_differs_from_ref',
]

ALT_ALIGNED_PILEUP_CHANNELS = [
    'base_channels_alternate_allele_1',
    'base_channels_alternate_allele_2',
    'diff_channels_alternate_allele_1',
    'diff_channels_alternate_allele_2',
]


class SampleAltAlignedPileupOption(enum.Enum):
  """Enum for sample-specific alt aligned pileup options.

  Note: Only row-alterting options can be configured per sample. Column-altering
  options (such as base_channels and diff_channels) will always be applied to
  all samples.
  """

  NONE = 'none'
  SINGLE_ROW = 'single_row'
  ROWS = 'rows'


# Create list of channels that can be used with --channel_list by removing
# channels specified using --alt_aligned_pileup.
USER_SET_CHANNELS = [
    x for x in CHANNELS if x not in ALT_ALIGNED_PILEUP_CHANNELS
]

CHANNEL_ENUM_TO_STRING = {
    deepvariant_pb2.CH_READ_BASE: 'read_base',
    deepvariant_pb2.CH_BASE_QUALITY: 'base_quality',
    deepvariant_pb2.CH_MAPPING_QUALITY: 'mapping_quality',
    deepvariant_pb2.CH_STRAND: 'strand',
    deepvariant_pb2.CH_READ_SUPPORTS_VARIANT: 'read_supports_variant',
    deepvariant_pb2.CH_BASE_DIFFERS_FROM_REF: 'base_differs_from_ref',
    deepvariant_pb2.CH_INSERTION_LENGTH_BASE_DIFFERS_FROM_REF: (
        'insertion_length_base_differs_from_ref'
    ),
    deepvariant_pb2.CH_HAPLOTYPE_TAG: 'haplotype',
    deepvariant_pb2.CH_ALLELE_FREQUENCY: 'allele_frequency',
    deepvariant_pb2.CH_DIFF_CHANNELS_ALTERNATE_ALLELE_1: (
        'diff_channels_alternate_allele_1'
    ),
    deepvariant_pb2.CH_DIFF_CHANNELS_ALTERNATE_ALLELE_2: (
        'diff_channels_alternate_allele_2'
    ),
    deepvariant_pb2.CH_READ_MAPPING_PERCENT: 'read_mapping_percent',
    deepvariant_pb2.CH_AVG_BASE_QUALITY: 'avg_base_quality',
    deepvariant_pb2.CH_IDENTITY: 'identity',
    deepvariant_pb2.CH_GAP_COMPRESSED_IDENTITY: 'gap_compressed_identity',
    deepvariant_pb2.CH_GC_CONTENT: 'gc_content',
    deepvariant_pb2.CH_IS_HOMOPOLYMER: 'is_homopolymer',
    deepvariant_pb2.CH_HOMOPOLYMER_WEIGHTED: 'homopolymer_weighted',
    deepvariant_pb2.CH_BLANK: 'blank',
    deepvariant_pb2.CH_INSERT_SIZE: 'insert_size',
    deepvariant_pb2.CH_BASE_CHANNELS_ALTERNATE_ALLELE_1: (
        'base_channels_alternate_allele_1'
    ),
    deepvariant_pb2.CH_BASE_CHANNELS_ALTERNATE_ALLELE_2: (
        'base_channels_alternate_allele_2'
    ),
    deepvariant_pb2.CH_MEAN_COVERAGE: 'mean_coverage',
    deepvariant_pb2.CH_BASE_METHYLATION: 'base_methylation',
    deepvariant_pb2.CH_BASE_6MA: 'base_6ma',
    deepvariant_pb2.CH_READ_SUPPORTS_VARIANT_FUZZY: (
        'read_supports_variant_fuzzy'
    ),
    deepvariant_pb2.CH_SUPPLEMENTARY_ALIGNMENT: 'supplementary_alignment',
    deepvariant_pb2.CH_ALLELE_SAMPLE_PROBABILITY: 'allele_sample_probability',
    deepvariant_pb2.CH_HOMOPOLYMER_INSERTION_QUALITY: (
        'homopolymer_insertion_quality'
    ),
    deepvariant_pb2.CH_HOMOPOLYMER_DELETION_QUALITY: (
        'homopolymer_deletion_quality'
    ),
    deepvariant_pb2.CH_INTER_HOMOPOLYMER_INSERTION_QUALITY: (
        'inter_homopolymer_insertion_quality'
    ),
}

# Create a reverse mapping
STRING_TO_CHANNEL_ENUM = {
    value: key for key, value in CHANNEL_ENUM_TO_STRING.items()
}

# Used only when phasing is on (phase_reads=true). It allows to set the
# region padding as a percantage over the region length. candidates are
# calculated over an extended region. Output examples are not affected by
# this value.
PHASE_READS_REGION_PADDING_PCT = 20
PHASED_GENOTYPE = 'ALT_PS'
VARIANT_PHASE_SET = 'PS_CONTIG'
FIRST_VARIANT_IN_PHASE_SET = 'FIRST_VARIANT_IN_BLOCK'
NULL_PHASE_SET_REGION_ID = -1
NULL_PHASE_SET_SHARD_ID = -1
NULL_PHASE_SET = (NULL_PHASE_SET_SHARD_ID, NULL_PHASE_SET_REGION_ID)

# Minimum insertion length (in bp) to be considered a tandem duplication.
# Insertions shorter than this are typically homopolymer or short tandem repeat
# (STR) expansions, not the structural tandem duplications we aim to rescue.
MIN_TANDEM_DUP_INSERT_LENGTH = 5

# Near-tandem duplication thresholds: insertions >10bp with >=70% match to the
# adjacent reference. These catch imperfect tandem dups with a few mutations.
MIN_NEAR_TANDEM_DUP_INSERT_LENGTH = 11
MIN_NEAR_TANDEM_DUP_MATCH_FRACTION = 0.7
