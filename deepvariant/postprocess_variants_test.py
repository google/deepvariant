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
import concurrent.futures
import copy
import errno
import gzip
import io
import itertools
import json
import os
import shutil
import sys
import threading
from unittest import mock

from absl import flags
from absl import logging
from absl.testing import absltest
from absl.testing import flagsaver
from absl.testing import parameterized
import numpy as np
import pysam
import tensorflow as tf

from deepvariant import dv_constants
from deepvariant import dv_utils
from deepvariant import dv_vcf_constants
from deepvariant import postprocess_variants
from deepvariant import testdata
from deepvariant.protos import deepvariant_pb2
from third_party.nucleus.io import fasta
from third_party.nucleus.io import tfrecord
from third_party.nucleus.io import vcf
from third_party.nucleus.io.python import range_struct
from third_party.nucleus.protos import variants_pb2
from third_party.nucleus.testing import test_utils
from third_party.nucleus.util import genomics_math
from third_party.nucleus.util import struct_utils
from third_party.nucleus.util import variant_utils
from third_party.nucleus.util import variantcall_utils
from third_party.nucleus.util import vcf_constants
from third_party.nucleus.util.struct_utils import get_string_field

FLAGS = flags.FLAGS

_DEFAULT_SAMPLE_NAME = 'NA12878'

_DEFAULT_PS_CONTIG = '1-81'

_GVCF_ALT_ALLELE_GL = -99

_FILTERED_ALT_PROB = postprocess_variants._FILTERED_ALT_PROB


def placeholder_reference_reader():
  return fasta.InMemoryFastaReader(
      chromosomes=[
          ('1', 0, 'AACCGGTTACGTTCGATTTTAAAACCCCGGGG'),
          ('2', 0, 'GCAGTGACGTAGCGATGACGTAGACGCTTACG'),
      ]
  )


def placeholder_reference_pysam_reader():
  # Start: 9995000, End: 63025519
  return pysam.FastaFile(testdata.CHR20_FASTA)


def setUpModule():
  testdata.init()


class MockVcfWriter(object):
  """A mock VcfWriter that records the variants written in a list."""

  def __init__(self):
    self.variants_written = []

  def write(self, proto):
    self.variants_written.append(copy.deepcopy(proto))


def _create_variant(
    ref_name,
    start,
    ref_base,
    alt_bases,
    qual,
    filter_field,
    genotype,
    gq,
    likelihoods,
    ad=None,
):
  """Creates a Variant record for testing.

  Args:
    ref_name: reference name for this variant
    start: start position on the contig
    ref_base: reference base(s)
    alt_bases: list(str). alternate base(s)
    qual: PHRED scaled detection probability
    filter_field: filter string for this variant
    genotype: list of integers corresponding to the called genotype
    gq: PHRED scaled genotype quality
    likelihoods: genotype likelihoods for this variant
    ad: list of integers corresponding to allelic depths.

  Returns:
    A Variant record created with the specified arguments.
  """
  return test_utils.make_variant(
      chrom=ref_name,
      start=start,
      alleles=[ref_base] + alt_bases,
      qual=qual,
      filters=filter_field,
      gt=genotype,
      gq=gq,
      gls=likelihoods,
      sample_name=_DEFAULT_SAMPLE_NAME,
      ad=ad,
  )


def _create_variant_with_alleles(ref=None, alts=None, start=0, model_id=None):
  """Creates a Variant record with specified alternate_bases."""
  variant_call = variants_pb2.VariantCall(call_set_name=_DEFAULT_SAMPLE_NAME)
  if model_id:
    variantcall_utils.set_model_id(variant_call, model_id)
  return variants_pb2.Variant(
      reference_bases=ref,
      alternate_bases=alts,
      start=start,
      calls=[variant_call],
  )


def _create_call_variants_output(
    indices, probabilities=None, ref=None, alts=None, variant=None
):
  if alts is None != variant is None:
    raise ValueError('Exactly one of either `alts` or `variant` should be set.')
  if not variant:
    variant = _create_variant_with_alleles(ref=ref, alts=alts)
  return deepvariant_pb2.CallVariantsOutput(
      genotype_probabilities=probabilities,
      alt_allele_indices=deepvariant_pb2.CallVariantsOutput.AltAlleleIndices(
          indices=indices
      ),
      variant=variant,
  )


def _read_contents(path, decompress=False):
  with tf.io.gfile.GFile(path, 'rb') as fin:
    contents = fin.read()
    if decompress:
      return gzip.GzipFile(path, fileobj=io.BytesIO(contents)).read()
    else:
      return contents


def _create_nonvariant(ref_name, start, end, ref_base):
  """Creates a non-variant Variant record for testing.

  Args:
    ref_name: str. Reference name for this variant.
    start: int. start position on the contig [0-based, half open).
    end: int. end position on the contig [0-based, half open).
    ref_base: str. reference base at the start position.

  Returns:
    A non-variant Variant record created with the specified arguments.
  """
  return test_utils.make_variant(
      chrom=ref_name,
      start=start,
      end=end,
      alleles=[ref_base, vcf_constants.GVCF_ALT_ALLELE],
      gt=[0, 0],
      gls=[-0.001, -5, -10],
  )


def _default_variant_phase_info():
  return postprocess_variants.VariantPhaseInformation(
      phase_set_shard_id=-1,
      phase_set_region_id=-1,
      phase_set_stitching_status=postprocess_variants.PhaseSetStitchingStatus.MATCH,
      is_first_variant_in_phase_set=False,
      first_variant_in_phase_set=None,
  )


def make_golden_dataset(compressed_inputs=False):
  if compressed_inputs:
    # Call variants now produce sharded outputs so the golden test has been
    # changed to have sharded input.
    source_path = test_utils.test_tmpfile(
        'golden.postprocess_single_site_input-00000-of-00001.tfrecord.gz'
    )
    tfrecord.write_tfrecords(
        tfrecord.read_tfrecords(
            testdata.GOLDEN_POSTPROCESS_INPUT_SHARDED,
            proto=deepvariant_pb2.CallVariantsOutput,
            compression_type='GZIP',
        ),
        source_path,
        compression_type='GZIP',
    )
    # However, the input filename should still not be in sharded pattern.
    # So replacing the shard pattern to input pattern.
    source_path = testdata.GOLDEN_POSTPROCESS_INPUT
  else:
    source_path = testdata.GOLDEN_POSTPROCESS_INPUT
  return source_path


def make_empty_dataset():
  return test_utils.test_tmpfile('empty.tfrecord.gz')


def create_outfile(file_name, compressed_outputs=False, only_keep_pass=False):
  if only_keep_pass:
    file_name += '.pass_only'
  if compressed_outputs:
    file_name += '.gz'
  return test_utils.test_tmpfile(file_name)


def _create_cvo_with_variant_info(info_map=None, start=0):
  """Helper to create a CallVariantsOutput with a variant having info fields."""
  variant = _create_variant_with_alleles(ref='A', alts=['C'], start=start)
  if info_map:
    for key, value in info_map.items():
      variant_utils.set_info(variant, key, value)
      # if isinstance(value, bool):
      #   if value:
      # else:
      #   variant_utils.set_info(variant, key, value)
  return [_create_call_variants_output(indices=[0], variant=variant)]


class AlleleRemapperTest(parameterized.TestCase):

  @parameterized.parameters(
      (list('C'), [], [True]),
      (list('C'), ['C'], [False]),
      (list('CT'), [], [True, True]),
      (list('CT'), ['C'], [False, True]),
      (list('CT'), ['T'], [True, False]),
      (list('CT'), ['C', 'T'], [False, False]),
      (list('CTG'), ['C'], [False, True, True]),
      (list('CTG'), ['T'], [True, False, True]),
      (list('CTG'), ['G'], [True, True, False]),
      (list('CTG'), ['C', 'G'], [False, True, False]),
  )
  def test_basic(self, alt_alleles, remove, keep_index_expected):
    remapper = dv_utils.AlleleRemapper(alt_alleles, remove)
    self.assertEqual(remapper.original_alts, alt_alleles)
    self.assertEqual(remapper.alleles_to_remove, set(remove))
    self.assertEqual(
        keep_index_expected,
        [remapper.keep_index(i) for i in range(len(alt_alleles))],
    )
    # When our i is 1 for the first alt allele, we expect that we will get back
    # our keep_index_expected but also that keep_index(i==0) is True for the
    # reference allele.
    self.assertEqual(
        [True] + keep_index_expected,
        [
            remapper.keep_index(i, ref_is_zero=True)
            for i in range(len(alt_alleles) + 1)
        ],
    )

  def test_makes_copy_of_inputs(self):
    alt_alleles = ['A', 'B']
    removes = {'B'}
    remapper = dv_utils.AlleleRemapper(alt_alleles, removes)
    del alt_alleles[0]
    removes -= {'B'}
    self.assertEqual(remapper.original_alts, ['A', 'B'])
    self.assertEqual(remapper.alleles_to_remove, {'B'})


class PostprocessVariantsTest(parameterized.TestCase):

  # pylint: disable=g-complex-comprehension
  @parameterized.parameters(
      (compressed_inputs_and_outputs, only_keep_pass)
      for compressed_inputs_and_outputs in [False, True]
      for only_keep_pass in [False, True]
  )
  # pylint: enable=g-complex-comprehension
  @flagsaver.flagsaver
  def test_call_end2end(self, compressed_inputs_and_outputs, only_keep_pass):
    FLAGS.infile = make_golden_dataset(compressed_inputs_and_outputs)
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.outfile = create_outfile(
        'calls.vcf', compressed_inputs_and_outputs, only_keep_pass
    )
    FLAGS.nonvariant_site_tfrecord_path = testdata.GOLDEN_POSTPROCESS_GVCF_INPUT
    FLAGS.gvcf_outfile = create_outfile(
        'gvcf_calls.vcf', compressed_inputs_and_outputs, only_keep_pass
    )
    FLAGS.small_model_cvo_records = None
    FLAGS.only_keep_pass = only_keep_pass
    FLAGS.cpus = 0
    postprocess_variants.main(['postprocess_variants.py'])

    if only_keep_pass:
      vcf_output = testdata.GOLDEN_POSTPROCESS_OUTPUT_PASS_ONLY
    else:
      vcf_output = testdata.GOLDEN_POSTPROCESS_OUTPUT
    self.assertEqual(
        _read_contents(FLAGS.outfile, compressed_inputs_and_outputs),
        _read_contents(vcf_output),
    )
    self.assertEqual(
        _read_contents(FLAGS.gvcf_outfile, compressed_inputs_and_outputs),
        _read_contents(testdata.GOLDEN_POSTPROCESS_GVCF_OUTPUT),
    )

    if compressed_inputs_and_outputs:
      self.assertTrue(tf.io.gfile.exists(FLAGS.outfile + '.tbi'))
      self.assertTrue(tf.io.gfile.exists(FLAGS.gvcf_outfile + '.tbi'))

  @flagsaver.flagsaver
  def test_call_end2end_multiprocess_prerouted_matches_golden(self):
    FLAGS.infile = make_golden_dataset(compressed_inputs=True)
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.outfile = create_outfile(
        'calls_mp_prerouted.vcf', compressed_outputs=True
    )
    FLAGS.nonvariant_site_tfrecord_path = testdata.GOLDEN_POSTPROCESS_GVCF_INPUT
    FLAGS.gvcf_outfile = create_outfile(
        'gvcf_mp_prerouted.vcf', compressed_outputs=True
    )
    FLAGS.small_model_cvo_records = None
    FLAGS.only_keep_pass = False
    FLAGS.cpus = 2
    FLAGS.num_partitions = 4
    postprocess_variants.main(['postprocess_variants.py'])

    self.assertEqual(
        _read_contents(FLAGS.outfile, decompress=True),
        _read_contents(testdata.GOLDEN_POSTPROCESS_OUTPUT),
    )
    self.assertEqual(
        _read_contents(FLAGS.gvcf_outfile, decompress=True),
        _read_contents(testdata.GOLDEN_POSTPROCESS_GVCF_OUTPUT),
    )
    self.assertTrue(tf.io.gfile.exists(FLAGS.outfile + '.tbi'))
    self.assertTrue(tf.io.gfile.exists(FLAGS.gvcf_outfile + '.tbi'))

  @parameterized.named_parameters(
      dict(testcase_name='unpartitioned', cpus=0, num_partitions=0),
      dict(testcase_name='partitioned_multiprocess', cpus=2, num_partitions=4),
  )
  @flagsaver.flagsaver
  def test_call_end2end_pacbio_phased(self, cpus: int, num_partitions: int):
    FLAGS.infile = testdata.GOLDEN_POSTPROCESS_INPUT_PACBIO
    FLAGS.ref = testdata.GRCH38_FASTA
    FLAGS.outfile = create_outfile(
        f'pacbio_phased_calls_cpus{cpus}_parts{num_partitions}.vcf',
        compressed_outputs=True,
    )
    FLAGS.nonvariant_site_tfrecord_path = (
        testdata.GOLDEN_POSTPROCESS_PACBIO_GVCF_INPUT
    )
    FLAGS.gvcf_outfile = create_outfile(
        f'pacbio_phased_gvcf_cpus{cpus}_parts{num_partitions}.g.vcf',
        compressed_outputs=True,
    )
    FLAGS.phased_reads_input_path = testdata.GOLDEN_PACBIO_READ_PHASING
    FLAGS.multiallelic_mode = 'product'
    FLAGS.small_model_cvo_records = None
    FLAGS.only_keep_pass = False
    FLAGS.cpus = cpus
    FLAGS.num_partitions = num_partitions
    if num_partitions > 0:
      FLAGS.regions = 'chr20:9,000,000-9,100,000'
    postprocess_variants.main(['postprocess_variants.py'])

    self.assertEqual(
        _read_contents(FLAGS.outfile, decompress=True),
        _read_contents(
            testdata.GOLDEN_POSTPROCESS_OUTPUT_PACBIO, decompress=True
        ),
    )
    self.assertEqual(
        _read_contents(FLAGS.gvcf_outfile, decompress=True),
        _read_contents(testdata.GOLDEN_POSTPROCESS_PACBIO_GVCF_OUTPUT),
    )
    self.assertTrue(tf.io.gfile.exists(FLAGS.outfile + '.tbi'))
    self.assertTrue(tf.io.gfile.exists(FLAGS.gvcf_outfile + '.tbi'))

    with vcf.VcfReader(FLAGS.outfile) as vcf_reader:
      phased_variants = [
          variant for variant in vcf_reader if variant.calls[0].is_phased
      ]
    self.assertNotEmpty(phased_variants)
    phase_sets = set()
    for variant in phased_variants:
      ps_value = variantcall_utils.get_format(variant.calls[0], 'PS')
      self.assertIsNotNone(ps_value)
      phase_sets.add(ps_value)
    self.assertNotEmpty(phase_sets)
    self.assertLess(len(phase_sets), len(phased_variants))

  @flagsaver.flagsaver
  def test_emit_variants_to_vcf_raises_without_contigs_for_prerouted_gvcf(self):
    FLAGS.nonvariant_site_tfrecord_path = testdata.GOLDEN_POSTPROCESS_GVCF_INPUT
    with self.assertRaisesRegex(
        ValueError,
        'contigs must be provided when pre_routed_nonvariant_paths is'
        ' non-empty',
    ):
      postprocess_variants.emit_variants_to_vcf(
          output_vcf=create_outfile('missing_contigs.vcf'),
          output_gvcf=create_outfile('missing_contigs.g.vcf'),
          header=dv_vcf_constants.deepvariant_header(
              contigs=[], sample_names=[_DEFAULT_SAMPLE_NAME]
          ),
          partition=[],
          variant_generator=iter([]),
          pre_routed_nonvariant_paths=['dummy_bucket.tfrecord'],
          contigs=None,
      )

  @flagsaver.flagsaver
  def test_call_end2end_multishard_multirouter_matches_golden(self):
    """Routes 3 CVO shards and 3 gVCF shards with 3 concurrent routers."""
    num_shards = 3
    cvo_records = list(
        tfrecord.read_tfrecords(
            testdata.GOLDEN_POSTPROCESS_INPUT_SHARDED,
            proto=deepvariant_pb2.CallVariantsOutput,
            compression_type='GZIP',
        )
    )
    gvcf_records = list(
        tfrecord.read_tfrecords(
            testdata.GOLDEN_POSTPROCESS_GVCF_INPUT,
            proto=variants_pb2.Variant,
            compression_type='GZIP',
        )
    )
    self.assertGreaterEqual(len(cvo_records), num_shards)
    self.assertGreaterEqual(len(gvcf_records), num_shards)
    for name, records in (('cvo', cvo_records), ('gvcf', gvcf_records)):
      for shard in range(num_shards):
        tfrecord.write_tfrecords(
            records[shard::num_shards],
            test_utils.test_tmpfile(
                f'multishard_{name}-{shard:05d}-of-{num_shards:05d}.tfrecord.gz'
            ),
            compression_type='GZIP',
        )
    FLAGS.infile = test_utils.test_tmpfile(
        f'multishard_cvo@{num_shards}.tfrecord.gz'
    )
    FLAGS.nonvariant_site_tfrecord_path = test_utils.test_tmpfile(
        f'multishard_gvcf@{num_shards}.tfrecord.gz'
    )
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.outfile = create_outfile(
        'calls_multishard.vcf', compressed_outputs=True
    )
    FLAGS.gvcf_outfile = create_outfile(
        'gvcf_multishard.vcf', compressed_outputs=True
    )
    FLAGS.small_model_cvo_records = None
    FLAGS.only_keep_pass = False
    FLAGS.cpus = 3
    FLAGS.num_partitions = 6
    with mock.patch.object(
        postprocess_variants,
        '_compute_safe_router_threads',
        wraps=postprocess_variants._compute_safe_router_threads,
    ) as mock_router_threads:
      postprocess_variants.main(['postprocess_variants.py'])

    # Both the CVO and the gVCF routing passes saw all 3 shards and 3 workers.
    self.assertEqual(mock_router_threads.call_count, 2)
    for call in mock_router_threads.call_args_list:
      self.assertEqual(call.kwargs['max_workers'], 3)
      self.assertEqual(call.kwargs['num_inputs'], num_shards)
    self.assertEqual(
        _read_contents(FLAGS.outfile, decompress=True),
        _read_contents(testdata.GOLDEN_POSTPROCESS_OUTPUT),
    )
    self.assertEqual(
        _read_contents(FLAGS.gvcf_outfile, decompress=True),
        _read_contents(testdata.GOLDEN_POSTPROCESS_GVCF_OUTPUT),
    )

  @flagsaver.flagsaver
  def test_single_partition_skips_prerouting(self):
    """With one partition nothing is routed; inputs are streamed directly."""
    FLAGS.infile = make_golden_dataset(compressed_inputs=True)
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.outfile = create_outfile(
        'calls_single_partition.vcf', compressed_outputs=True
    )
    FLAGS.nonvariant_site_tfrecord_path = testdata.GOLDEN_POSTPROCESS_GVCF_INPUT
    FLAGS.gvcf_outfile = create_outfile(
        'gvcf_single_partition.vcf', compressed_outputs=True
    )
    FLAGS.small_model_cvo_records = None
    FLAGS.only_keep_pass = False
    FLAGS.cpus = 1
    FLAGS.num_partitions = 1
    FLAGS.regions = 'chr20:10,000,000-10,010,000'
    fasta_reader = fasta.IndexedFastaReader(FLAGS.ref)
    contigs = fasta_reader.header.contigs
    cvo_paths = postprocess_variants.get_cvo_paths(FLAGS.infile)
    header = dv_vcf_constants.deepvariant_header(
        contigs=contigs, sample_names=[_DEFAULT_SAMPLE_NAME]
    )
    with mock.patch.object(
        postprocess_variants, '_preroute_tfrecords_to_partitions'
    ) as mock_preroute:
      postprocess_variants.run_postprocessing_over_multiple_partitions(
          contigs=contigs,
          all_cvo_paths=cvo_paths,
          header=header,
          is_empty=False,
          sample_name=_DEFAULT_SAMPLE_NAME,
          switches_output_path='',
      )
    mock_preroute.assert_not_called()
    self.assertEqual(
        _read_contents(FLAGS.outfile, decompress=True),
        _read_contents(testdata.GOLDEN_POSTPROCESS_OUTPUT),
    )
    self.assertEqual(
        _read_contents(FLAGS.gvcf_outfile, decompress=True),
        _read_contents(testdata.GOLDEN_POSTPROCESS_GVCF_OUTPUT),
    )

  @flagsaver.flagsaver
  def test_temp_dir_flag_places_scratch_directories_under_temp_dir(self):
    """When --temp_dir is set, scratch directories are created inside it."""
    custom_temp_dir = os.path.join(
        self.create_tempdir().full_path, 'custom_scratch'
    )
    FLAGS.infile = make_golden_dataset(compressed_inputs=True)
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.outfile = create_outfile(
        'calls_custom_temp_dir.vcf', compressed_outputs=True
    )
    FLAGS.nonvariant_site_tfrecord_path = testdata.GOLDEN_POSTPROCESS_GVCF_INPUT
    FLAGS.gvcf_outfile = create_outfile(
        'gvcf_custom_temp_dir.vcf', compressed_outputs=True
    )
    FLAGS.small_model_cvo_records = None
    FLAGS.only_keep_pass = False
    FLAGS.cpus = 1
    FLAGS.num_partitions = 2
    FLAGS.temp_dir = custom_temp_dir
    observed_bucket_dirs = []
    orig_preroute = postprocess_variants._preroute_tfrecords_to_partitions

    def _spy_preroute(**kwargs):
      observed_bucket_dirs.append(kwargs['bucket_dir'])
      return orig_preroute(**kwargs)

    with mock.patch.object(
        postprocess_variants,
        '_preroute_tfrecords_to_partitions',
        side_effect=_spy_preroute,
    ):
      postprocess_variants.main(['postprocess_variants.py'])

    self.assertTrue(os.path.isdir(custom_temp_dir))
    self.assertNotEmpty(observed_bucket_dirs)
    for bucket_dir in observed_bucket_dirs:
      self.assertEqual(os.path.dirname(bucket_dir), custom_temp_dir)
    # Temporary directories inside custom_temp_dir are cleaned up on exit.
    self.assertEmpty(os.listdir(custom_temp_dir))
    self.assertEqual(
        _read_contents(FLAGS.outfile, decompress=True),
        _read_contents(testdata.GOLDEN_POSTPROCESS_OUTPUT),
    )

  @parameterized.named_parameters(
      dict(
          testcase_name='even',
          items=['a', 'b', 'c', 'd'],
          num_chunks=2,
          expected=[['a', 'b'], ['c', 'd']],
      ),
      dict(
          testcase_name='uneven_front_loaded',
          items=['a', 'b', 'c', 'd', 'e'],
          num_chunks=3,
          expected=[['a', 'b'], ['c', 'd'], ['e']],
      ),
      dict(
          testcase_name='more_chunks_than_items',
          items=['a'],
          num_chunks=3,
          expected=[['a'], [], []],
      ),
      dict(testcase_name='empty', items=[], num_chunks=2, expected=[[], []]),
  )
  def test_split_into_contiguous_chunks(self, items, num_chunks, expected):
    chunks = postprocess_variants._split_into_contiguous_chunks(
        items, num_chunks
    )
    self.assertEqual(chunks, expected)
    self.assertEqual(list(itertools.chain.from_iterable(chunks)), items)

  @parameterized.named_parameters(
      dict(
          testcase_name='bounded_by_fd_limit',
          rlimit=(1024, 1024),
          max_workers=8,
          num_inputs=10,
          num_partitions=300,
          # (1024 - 256) // (300 + 2) == 2.
          expected=2,
      ),
      dict(
          testcase_name='bounded_by_inputs',
          rlimit=(65536, 65536),
          max_workers=8,
          num_inputs=3,
          num_partitions=4,
          expected=3,
      ),
      dict(
          testcase_name='capped_at_16',
          rlimit=(1 << 20, 1 << 20),
          max_workers=64,
          num_inputs=100,
          num_partitions=4,
          expected=16,
      ),
      dict(
          testcase_name='at_least_one',
          rlimit=(64, 64),
          max_workers=8,
          num_inputs=10,
          num_partitions=1000,
          expected=1,
      ),
  )
  def test_compute_safe_router_threads(
      self, rlimit, max_workers, num_inputs, num_partitions, expected
  ):
    with (
        mock.patch.object(
            postprocess_variants.resource, 'getrlimit', return_value=rlimit
        ),
        mock.patch.object(
            postprocess_variants.resource, 'setrlimit'
        ) as mock_setrlimit,
    ):
      self.assertEqual(
          postprocess_variants._compute_safe_router_threads(
              max_workers=max_workers,
              num_inputs=num_inputs,
              num_partitions=num_partitions,
          ),
          expected,
      )
      # Soft limit already equals the hard limit, so it is never raised.
      mock_setrlimit.assert_not_called()

  def test_compute_safe_router_threads_raises_soft_limit(self):
    with (
        mock.patch.object(
            postprocess_variants.resource,
            'getrlimit',
            return_value=(1024, 4096),
        ),
        mock.patch.object(
            postprocess_variants.resource, 'setrlimit'
        ) as mock_setrlimit,
    ):
      # (4096 - 256) // (300 + 2) == 12.
      self.assertEqual(
          postprocess_variants._compute_safe_router_threads(
              max_workers=16, num_inputs=16, num_partitions=300
          ),
          12,
      )
      mock_setrlimit.assert_called_once_with(
          postprocess_variants.resource.RLIMIT_NOFILE, (4096, 4096)
      )

  @flagsaver.flagsaver
  def test_snapshot_and_init_worker_flags_round_trip(self):
    FLAGS.only_keep_pass = True
    FLAGS.cpus = 7
    snapshot = postprocess_variants._snapshot_postprocess_flags()
    self.assertTrue(snapshot['only_keep_pass'])
    self.assertEqual(snapshot['cpus'], 7)

    # Simulate a fresh worker whose flags are at different values.
    FLAGS.only_keep_pass = False
    FLAGS.cpus = 1
    postprocess_variants._init_worker_flags(snapshot)
    self.assertTrue(FLAGS.only_keep_pass)
    self.assertEqual(FLAGS.cpus, 7)

  def test_preroute_tfrecords_multi_router_preserves_input_order(self):
    """Bucket order must equal shard order regardless of router count."""
    num_shards = 5
    input_paths = []
    for shard in range(num_shards):
      path = test_utils.test_tmpfile(f'preroute_order_{shard}.tfrecord.gz')
      tfrecord.write_tfrecords(
          [
              # Same position in every shard; quality records the input order.
              variants_pb2.Variant(
                  reference_name='chr20',
                  start=100,
                  end=101,
                  quality=2 * shard + i,
              )
              for i in range(2)
          ]
          + [
              variants_pb2.Variant(
                  reference_name='chr20', start=5000 + shard, end=5001 + shard
              )
          ],
          path,
          compression_type='GZIP',
      )
      input_paths.append(path)
    partitions = [
        [range_struct.RangeStruct(reference_name='chr20', start=0, end=1000)],
        [
            range_struct.RangeStruct(
                reference_name='chr20', start=1000, end=10000
            )
        ],
        [
            range_struct.RangeStruct(
                reference_name='chr20', start=10000, end=20000
            )
        ],
    ]
    bucket_dir = self.create_tempdir().full_path
    with mock.patch.object(
        postprocess_variants, '_compute_safe_router_threads', return_value=3
    ):
      routed = postprocess_variants._preroute_tfrecords_to_partitions(
          input_paths=input_paths,
          partitions=partitions,
          bucket_dir=bucket_dir,
          prefix='gvcf',
          max_workers=3,
          route_fn=postprocess_variants.postprocess_variants_lib.route_variant_tfrecords,
      )

    self.assertLen(routed, 3)
    # 5 shards over 3 routers -> every router wrote a bucket for partition 0.
    self.assertLen(routed[0], 3)
    self.assertEmpty(routed[2])
    qualities = [
        v.quality
        for bucket in routed[0]
        for v in tfrecord.read_tfrecords(bucket, proto=variants_pb2.Variant)
    ]
    self.assertEqual(qualities, list(range(2 * num_shards)))
    starts = [
        v.start
        for bucket in routed[1]
        for v in tfrecord.read_tfrecords(bucket, proto=variants_pb2.Variant)
    ]
    self.assertEqual(starts, [5000 + shard for shard in range(num_shards)])

  def test_wait_for_futures_or_cancel_fails_fast(self):
    """A failing task cancels queued tasks instead of running all of them."""
    release = threading.Event()

    def _fail():
      raise ValueError('partition failed')

    executor = concurrent.futures.ThreadPoolExecutor(max_workers=1)
    try:
      futures = [executor.submit(_fail)]
      # The single worker picks this one up next and blocks on it, so the
      # remaining tasks are guaranteed to still be queued.
      futures.append(executor.submit(release.wait))
      futures.extend(executor.submit(release.wait) for _ in range(3))
      with self.assertRaisesRegex(ValueError, 'partition failed'):
        postprocess_variants._wait_for_futures_or_cancel(executor, futures)
      for queued in futures[2:]:
        self.assertTrue(queued.cancelled())
    finally:
      release.set()
      executor.shutdown(wait=True)

  def test_wait_for_futures_or_cancel_returns_when_all_succeed(self):
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as executor:
      futures = [executor.submit(lambda x=x: x) for x in range(4)]
      postprocess_variants._wait_for_futures_or_cancel(executor, futures)
      self.assertEqual([f.result() for f in futures], [0, 1, 2, 3])

  @parameterized.parameters(1, 2)
  @flagsaver.flagsaver
  def test_partitioned_phase_stitching_with_gvcf_and_empty_partitions(
      self, cpus: int
  ):
    FLAGS.infile = make_golden_dataset(compressed_inputs=True)
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.outfile = create_outfile(
        f'calls_stitched_cpus{cpus}.vcf', compressed_outputs=True
    )
    FLAGS.nonvariant_site_tfrecord_path = testdata.GOLDEN_POSTPROCESS_GVCF_INPUT
    FLAGS.gvcf_outfile = create_outfile(
        f'gvcf_stitched_cpus{cpus}.vcf', compressed_outputs=True
    )
    phased_shard = self.create_tempfile(
        f'phased_reads_cpus{cpus}-00000-of-00001.tsv',
        content='fragment_name\tphase_set\thaplotype\n',
    ).full_path
    FLAGS.phased_reads_input_path = phased_shard.replace(
        '-00000-of-00001.tsv', '@1.tsv'
    )
    FLAGS.small_model_cvo_records = None
    FLAGS.only_keep_pass = False
    FLAGS.cpus = cpus
    FLAGS.num_partitions = 6
    FLAGS.regions = 'chr20:10,000,000-10,010,000'
    postprocess_variants.main(['postprocess_variants.py'])

    self.assertEqual(
        _read_contents(FLAGS.outfile, decompress=True),
        _read_contents(testdata.GOLDEN_POSTPROCESS_OUTPUT),
    )
    self.assertEqual(
        _read_contents(FLAGS.gvcf_outfile, decompress=True),
        _read_contents(testdata.GOLDEN_POSTPROCESS_GVCF_OUTPUT),
    )
    self.assertTrue(tf.io.gfile.exists(FLAGS.outfile + '.tbi'))
    self.assertTrue(tf.io.gfile.exists(FLAGS.gvcf_outfile + '.tbi'))

  @flagsaver.flagsaver
  @mock.patch('tempfile.mkstemp')
  @mock.patch('os.close')
  @mock.patch(
      'deepvariant.postprocess_variants._merge_phasing_blocks'
  )
  @mock.patch(
      'deepvariant.postprocess_variants.run_postprocessing_without_partitioning'
  )
  @mock.patch(
      'deepvariant.postprocess_variants._safe_remove'
  )
  @mock.patch(
      'deepvariant.postprocess_variants.get_first_cvo_record'
  )
  @mock.patch(
      'deepvariant.postprocess_variants.build_index'
  )
  @mock.patch(
      'deepvariant.postprocess_variants.pysam.FastaFile'
  )
  @mock.patch(
      'deepvariant.postprocess_variants.get_cvo_paths'
  )
  def test_temp_files_cleanup_success(
      self,
      mock_get_cvo_paths,
      mock_fasta_file,
      mock_build_index,
      mock_get_first_cvo,
      mock_safe_remove,
      mock_run_postprocessing,
      mock_merge_phasing,
      mock_os_close,
      mock_mkstemp,
  ):
    # Setup flags
    FLAGS.infile = 'mock_infile'
    FLAGS.ref = 'mock_ref'
    FLAGS.outfile = 'mock_outfile.gz'
    FLAGS.phased_reads_input_path = 'mock_phased_reads_input'
    FLAGS.phased_reads_switches_output_path = None
    FLAGS.phased_reads_corrected_output_path = None
    FLAGS.cpus = 0
    FLAGS.num_partitions = 0

    # Setup mocks
    mock_mkstemp.return_value = (11, '/tmp/mock_switches.tsv')
    mock_get_first_cvo.return_value = None
    mock_fasta = mock.Mock()
    mock_fasta.nreferences = 1
    mock_fasta.references = ['chr20']
    mock_fasta.lengths = [1000]
    mock_fasta_file.return_value = mock_fasta
    mock_get_cvo_paths.return_value = ['mock_infile']

    # Run
    postprocess_variants.main(['postprocess_variants.py'])

    # Verify mkstemp called for switches
    self.assertEqual(mock_mkstemp.call_count, 1)
    mock_mkstemp.assert_called_once_with(
        prefix='phased_reads_switches_', suffix='.tsv', dir=None
    )

    # Verify os.close called with fd
    mock_os_close.assert_called_once_with(11)

    # Verify merge called with temp switches path and empty corrected path
    mock_merge_phasing.assert_called_once_with(
        'mock_phased_reads_input',
        '/tmp/mock_switches.tsv',
        '',
    )

    # Verify postprocessing called with switches temp path
    mock_run_postprocessing.assert_called_once()
    _, kwargs = mock_run_postprocessing.call_args
    self.assertEqual(kwargs['switches_output_path'], '/tmp/mock_switches.tsv')

    # Verify cleanup called for switches temp file
    self.assertEqual(mock_safe_remove.call_count, 1)
    mock_safe_remove.assert_called_once_with('/tmp/mock_switches.tsv')

    # Verify build_index was called
    mock_build_index.assert_called_once_with('mock_outfile.gz', False)

  @flagsaver.flagsaver
  @mock.patch('tempfile.mkstemp')
  @mock.patch('os.close')
  @mock.patch(
      'deepvariant.postprocess_variants._merge_phasing_blocks'
  )
  @mock.patch(
      'deepvariant.postprocess_variants.run_postprocessing_without_partitioning'
  )
  @mock.patch(
      'deepvariant.postprocess_variants._safe_remove'
  )
  @mock.patch(
      'deepvariant.postprocess_variants.get_first_cvo_record'
  )
  @mock.patch(
      'deepvariant.postprocess_variants.build_index'
  )
  @mock.patch(
      'deepvariant.postprocess_variants.pysam.FastaFile'
  )
  @mock.patch(
      'deepvariant.postprocess_variants.get_cvo_paths'
  )
  def test_temp_files_cleanup_on_exception(
      self,
      mock_get_cvo_paths,
      mock_fasta_file,
      mock_build_index,
      mock_get_first_cvo,
      mock_safe_remove,
      mock_run_postprocessing,
      mock_merge_phasing,
      mock_os_close,
      mock_mkstemp,
  ):
    # Setup flags
    FLAGS.infile = 'mock_infile'
    FLAGS.ref = 'mock_ref'
    FLAGS.outfile = 'mock_outfile.gz'
    FLAGS.phased_reads_input_path = 'mock_phased_reads_input'
    FLAGS.phased_reads_switches_output_path = None
    FLAGS.phased_reads_corrected_output_path = None
    FLAGS.cpus = 0
    FLAGS.num_partitions = 0

    # Setup mocks
    mock_mkstemp.return_value = (11, '/tmp/mock_switches.tsv')
    mock_get_first_cvo.return_value = None
    mock_fasta = mock.Mock()
    mock_fasta.nreferences = 1
    mock_fasta.references = ['chr20']
    mock_fasta.lengths = [1000]
    mock_fasta_file.return_value = mock_fasta
    mock_get_cvo_paths.return_value = ['mock_infile']
    mock_run_postprocessing.side_effect = ValueError(
        'Mock postprocessing error'
    )

    # Run and assert exception is propagated
    with self.assertRaisesRegex(ValueError, 'Mock postprocessing error'):
      postprocess_variants.main(['postprocess_variants.py'])

    # Verify cleanup was STILL called for switches temp file
    self.assertEqual(mock_safe_remove.call_count, 1)
    mock_safe_remove.assert_called_once_with('/tmp/mock_switches.tsv')

    # Verify os.close called with fd
    mock_os_close.assert_called_once_with(11)

    # Verify merge called with temp switches path and empty corrected path
    mock_merge_phasing.assert_called_once_with(
        'mock_phased_reads_input',
        '/tmp/mock_switches.tsv',
        '',
    )

    # Verify build_index was NOT called because we crashed before it
    mock_build_index.assert_not_called()

  @flagsaver.flagsaver
  def test_output_header_contains_haplotype_format_fields(self):
    FLAGS.infile = make_golden_dataset(False)
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.outfile = create_outfile('header_check.vcf', False, False)
    FLAGS.nonvariant_site_tfrecord_path = testdata.GOLDEN_POSTPROCESS_GVCF_INPUT
    FLAGS.gvcf_outfile = create_outfile('header_check.g.vcf', False, False)
    FLAGS.cpus = 0
    postprocess_variants.main(['postprocess_variants.py'])

    with tf.io.gfile.GFile(FLAGS.outfile, 'rb') as f:
      contents = f.read()
      self.assertIn(b'ID=AD_HP1', contents)
      self.assertIn(b'ID=AD_HP2', contents)

  @flagsaver.flagsaver
  def test_haploid_contigs(self):
    FLAGS.infile = make_golden_dataset()
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.outfile = create_outfile('haploid_contigs.calls.vcf')
    FLAGS.nonvariant_site_tfrecord_path = testdata.GOLDEN_POSTPROCESS_GVCF_INPUT
    FLAGS.gvcf_outfile = create_outfile('haploid_contigs.gvcf_calls.vcf')
    FLAGS.haploid_contigs = 'chr20'
    FLAGS.cpus = 0
    postprocess_variants.main(['postprocess_variants.py'])
    vcf_output = testdata.GOLDEN_POSTPROCESS_OUTPUT_HAPLOID
    self.assertEqual(
        _read_contents(FLAGS.outfile),
        _read_contents(vcf_output),
    )
    self.assertEqual(
        _read_contents(FLAGS.gvcf_outfile),
        _read_contents(testdata.GOLDEN_POSTPROCESS_GVCF_OUTPUT_HAPLOID),
    )

  @parameterized.parameters(
      dict(call_variants_cvo_empty=True, small_model_cvo_empty=True),
      dict(call_variants_cvo_empty=False, small_model_cvo_empty=True),
      dict(call_variants_cvo_empty=True, small_model_cvo_empty=False),
  )
  @flagsaver.flagsaver
  def test_small_model_cvo_records(
      self, call_variants_cvo_empty, small_model_cvo_empty
  ):
    if call_variants_cvo_empty:
      FLAGS.infile = testdata.GOLDEN_POSTPROCESS_INPUT_EMPTY
    else:
      FLAGS.infile = testdata.GOLDEN_POSTPROCESS_INPUT
    if small_model_cvo_empty:
      FLAGS.small_model_cvo_records = testdata.GOLDEN_POSTPROCESS_INPUT_EMPTY
    else:
      FLAGS.small_model_cvo_records = testdata.GOLDEN_POSTPROCESS_INPUT
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.outfile = create_outfile('small_model_cvo_records.calls.vcf')
    FLAGS.cpus = 0
    postprocess_variants.main(['postprocess_variants.py'])
    vcf_output = testdata.GOLDEN_POSTPROCESS_OUTPUT_SMALL_MODEL
    if call_variants_cvo_empty and small_model_cvo_empty:
      vcf_output = testdata.GOLDEN_POSTPROCESS_OUTPUT_EMPTY
    self.assertEqual(
        _read_contents(FLAGS.outfile),
        _read_contents(vcf_output, decompress=True),
    )

  @flagsaver.flagsaver
  def test_sequential_processing_with_num_partitions_0(self):
    FLAGS.infile = testdata.GOLDEN_POSTPROCESS_INPUT
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.outfile = create_outfile('calls_no_partitions.vcf.gz')
    FLAGS.nonvariant_site_tfrecord_path = testdata.GOLDEN_POSTPROCESS_GVCF_INPUT
    FLAGS.gvcf_outfile = create_outfile('gvcf_calls_no_partitions.vcf.gz')
    FLAGS.small_model_cvo_records = None
    FLAGS.cpus = 0
    FLAGS.num_partitions = 0
    postprocess_variants.main(['postprocess_variants.py'])

    self.assertEqual(
        _read_contents(FLAGS.outfile, decompress=True),
        _read_contents(testdata.GOLDEN_POSTPROCESS_OUTPUT),
    )
    self.assertEqual(
        _read_contents(FLAGS.gvcf_outfile, decompress=True),
        _read_contents(testdata.GOLDEN_POSTPROCESS_GVCF_OUTPUT),
    )

  @flagsaver.flagsaver
  def test_sequential_processing_with_num_partitions_10(self):
    FLAGS.infile = testdata.GOLDEN_POSTPROCESS_INPUT
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.outfile = create_outfile('calls_10_partitions.vcf.gz')
    FLAGS.nonvariant_site_tfrecord_path = testdata.GOLDEN_POSTPROCESS_GVCF_INPUT
    FLAGS.gvcf_outfile = create_outfile('gvcf_calls_10_partitions.vcf.gz')
    FLAGS.small_model_cvo_records = None
    FLAGS.cpus = 1
    FLAGS.num_partitions = 10
    FLAGS.regions = 'chr20:10,000,000-10,010,000'
    postprocess_variants.main(['postprocess_variants.py'])

    self.assertEqual(
        _read_contents(FLAGS.outfile, decompress=True),
        _read_contents(testdata.GOLDEN_POSTPROCESS_OUTPUT),
    )
    self.assertEqual(
        _read_contents(FLAGS.gvcf_outfile, decompress=True),
        _read_contents(testdata.GOLDEN_POSTPROCESS_GVCF_OUTPUT),
    )

  @flagsaver.flagsaver
  def test_group_variants(self):
    FLAGS.infile = testdata.GOLDEN_VCF_CANDIDATE_IMPORTER_POSTPROCESS_INPUT
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.outfile = create_outfile('calls.vcf')
    FLAGS.cpus = 0

    FLAGS.group_variants = True
    with self.assertRaisesRegex(
        ValueError, '`call_variants_outputs` did not pass sanity check.'
    ):
      postprocess_variants.main(['postprocess_variants.py'])

    FLAGS.group_variants = False
    postprocess_variants.main(['postprocess_variants.py'])
    self.assertEqual(
        _read_contents(FLAGS.outfile),
        _read_contents(
            testdata.GOLDEN_VCF_CANDIDATE_IMPORTER_POSTPROCESS_OUTPUT
        ),
    )

  @parameterized.parameters(False, True)
  def test_build_index(self, use_csi):
    vcf_file_gz = os.path.join(
        absltest.get_default_test_tmpdir(), 'call_test_id_%s.vcf.gz' % use_csi
    )
    shutil.copy(testdata.GOLDEN_POSTPROCESS_OUTPUT_COMPRESSED, vcf_file_gz)
    postprocess_variants.build_index(vcf_file_gz, use_csi)

    if use_csi:
      self.assertFalse(tf.io.gfile.exists(vcf_file_gz + '.tbi'))
      self.assertTrue(tf.io.gfile.exists(vcf_file_gz + '.csi'))
    else:
      self.assertFalse(tf.io.gfile.exists(vcf_file_gz + '.csi'))
      self.assertTrue(tf.io.gfile.exists(vcf_file_gz + '.tbi'))

  @flagsaver.flagsaver
  def test_reading_sharded_input_with_empty_shards_does_not_crash(self):
    valid_variants = tfrecord.read_tfrecords(
        testdata.GOLDEN_POSTPROCESS_INPUT_SHARDED,
        proto=deepvariant_pb2.CallVariantsOutput,
        compression_type='GZIP',
    )
    empty_shard_one = test_utils.test_tmpfile(
        'reading_empty_shard-00000-of-00002.tfrecord.gz'
    )
    none_empty_shard_two = test_utils.test_tmpfile(
        'reading_empty_shard-00001-of-00002.tfrecord.gz'
    )
    tfrecord.write_tfrecords([], empty_shard_one, compression_type='GZIP')
    tfrecord.write_tfrecords(
        valid_variants, none_empty_shard_two, compression_type='GZIP'
    )
    FLAGS.infile = test_utils.test_tmpfile('reading_empty_shard.tfrecord.gz')
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.outfile = test_utils.test_tmpfile('calls_reading_empty_shard.vcf')
    FLAGS.cpus = 0

    postprocess_variants.main(['postprocess_variants.py'])

  @parameterized.parameters(
      (
          [
              test_utils.make_variant(
                  chrom='chr20',
                  start=3,
                  end=4,
                  alleles=['A', 'T'],
                  sample_name='vcf_sample_name',
                  gt=[0, 1],
                  gls=[-0.001, -5, -10],
                  ad=[0, 1, 2],
              )
          ],
          [],
          'flag_sample_name',
          'vcf_sample_name',
      ),
      (
          [],
          [
              test_utils.make_variant(
                  chrom='chr20',
                  start=0,
                  end=1,
                  alleles=['A', vcf_constants.GVCF_ALT_ALLELE],
                  sample_name='gvcf_sample_name',
                  gt=[0, 0],
                  gls=[-0.001, -5, -10],
                  ad=[0, 1, 2],
              )
          ],
          'flag_sample_name',
          'gvcf_sample_name',
      ),
      # flag_sample_name only used when no CVOs or nonvariant TFRecords present.
      ([], [], 'flag_sample_name', 'flag_sample_name'),
      ([], [], None, dv_constants.DEFAULT_SAMPLE_NAME),
  )
  @flagsaver.flagsaver
  def test_sample_name_set_correctly(
      self, variants, nonvariants, sample_name_flag, expected_sample_name
  ):
    shard = test_utils.test_tmpfile('records.cvo.tfrecord-00000-of-00001')
    cvos = [
        _create_call_variants_output(
            indices=[0], probabilities=[0.19, 0.75, 0.06], variant=variant
        )
        for variant in variants
    ]

    tfrecord.write_tfrecords(cvos, shard, compression_type='GZIP')
    FLAGS.infile = test_utils.test_tmpfile('records.cvo.tfrecord@1')
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.outfile = test_utils.test_tmpfile('records.vcf')
    FLAGS.sample_name = sample_name_flag
    FLAGS.cpus = 0

    FLAGS.nonvariant_site_tfrecord_path = test_utils.test_tmpfile(
        'records.postprocess_gvcf_input.tfrecord.gz'
    )
    tfrecord.write_tfrecords(
        nonvariants,
        FLAGS.nonvariant_site_tfrecord_path,
        compression_type='GZIP',
    )
    FLAGS.gvcf_outfile = test_utils.test_tmpfile('records.g.vcf')
    postprocess_variants.main(['postprocess_variants.py'])

    fasta_reader = fasta.IndexedFastaReader(FLAGS.ref)
    contigs = fasta_reader.header.contigs
    expected_vcf_header = dv_vcf_constants.deepvariant_header(
        contigs=contigs, sample_names=[expected_sample_name]
    )
    vcf_reader = vcf.VcfReader(FLAGS.outfile)
    self.assertEqual(vcf_reader.header, expected_vcf_header)
    self.assertLen(list(vcf_reader), len(variants))

    expected_gvcf = dv_vcf_constants.deepvariant_header(
        contigs=contigs, sample_names=[expected_sample_name]
    )
    gvcf_reader = vcf.VcfReader(FLAGS.gvcf_outfile)
    self.assertEqual(gvcf_reader.header, expected_gvcf)
    self.assertLen(list(gvcf_reader), len(nonvariants) + len(variants))

  def test_extract_single_variant_name(self):
    record = _create_call_variants_output(
        indices=[0], probabilities=[0.19, 0.75, 0.06], ref='A', alts=['C', 'T']
    )
    expected = _DEFAULT_SAMPLE_NAME
    actual = postprocess_variants._extract_single_sample_name(record)
    self.assertEqual(actual, expected)

  @parameterized.parameters(
      ([],),
      (['multiple', 'names'],),
  )
  def test_exception_extract_single_variant_name(self, names):
    variant_calls = [
        variants_pb2.VariantCall(call_set_name=name) for name in names
    ]
    variant = variants_pb2.Variant(calls=variant_calls)
    record = deepvariant_pb2.CallVariantsOutput(variant=variant)
    with self.assertRaisesRegex(ValueError, 'Expected exactly one VariantCal'):
      postprocess_variants._extract_single_sample_name(record)

  @parameterized.parameters(
      (
          [
              _create_call_variants_output(
                  indices=[0],
                  probabilities=[0.19, 0.75, 0.06],
                  ref='A',
                  alts=['C', 'T'],
              ),
              _create_call_variants_output(
                  indices=[1],
                  probabilities=[0.03, 0.93, 0.04],
                  ref='A',
                  alts=['C', 'T'],
              ),
              _create_call_variants_output(
                  indices=[0, 1],
                  probabilities=[0.03, 0.92, 0.05],
                  ref='A',
                  alts=['C', 'T'],
              ),
          ],
          set(),
          False,
          {
              ('A', 'A'): [0.19, 0.03, 0.03],
              ('A', 'C'): [0.75, 0.92],
              ('C', 'C'): [0.06, 0.05],
              ('A', 'T'): [0.93, 0.92],
              ('T', 'T'): [0.04, 0.05],
              ('C', 'T'): [0.05],
              ('T', 'C'): [0.05],
          },
      ),
      # Example where all alt alleles are below qual_filter, but we keep one
      # where the qual is highest among the ones filtered out ('T')
      (
          [
              _create_call_variants_output(
                  indices=[0],
                  probabilities=[0.19, 0.75, 0.06],
                  ref='A',
                  alts=['C', 'T'],
              ),
              _create_call_variants_output(
                  indices=[1],
                  probabilities=[0.03, 0.93, 0.04],
                  ref='A',
                  alts=['C', 'T'],
              ),
              _create_call_variants_output(
                  indices=[0, 1],
                  probabilities=[0.03, 0.92, 0.05],
                  ref='A',
                  alts=['C', 'T'],
              ),
          ],
          set(['C']),
          False,
          {
              ('A', 'A'): [0.03],
              ('A', 'T'): [0.93],
              ('T', 'T'): [0.04],
          },
      ),
      # Test debug_output_all_candidates=ALT
      (
          [
              _create_call_variants_output(
                  indices=[0],
                  probabilities=[0.03, 0.05, 0.85],
                  ref='A',
                  alts=['ACC', 'ACCC'],
              ),
              _create_call_variants_output(
                  indices=[1],
                  probabilities=[0.03, 0.04, 0.92],
                  ref='A',
                  alts=['ACC', 'ACCC'],
              ),
              _create_call_variants_output(
                  indices=[0, 1],
                  probabilities=[0.03, 0.05, 0.92],
                  ref='A',
                  alts=['ACC', 'ACCC'],
              ),
          ],
          set(['ACC']),
          'ALT',
          {
              ('A', 'A'): [_FILTERED_ALT_PROB, 0.03, _FILTERED_ALT_PROB],
              ('A', 'ACC'): [_FILTERED_ALT_PROB, _FILTERED_ALT_PROB],
              ('ACC', 'ACC'): [_FILTERED_ALT_PROB, _FILTERED_ALT_PROB],
              ('A', 'ACCC'): [0.04, _FILTERED_ALT_PROB],
              ('ACC', 'ACCC'): [_FILTERED_ALT_PROB],
              ('ACCC', 'ACC'): [_FILTERED_ALT_PROB],
              ('ACCC', 'ACCC'): [0.92, _FILTERED_ALT_PROB],
          },
      ),
      # Test debug_output_all_candidates=None
      (
          [
              _create_call_variants_output(
                  indices=[0],
                  probabilities=[0.03, 0.05, 0.85],
                  ref='A',
                  alts=['ACC', 'ACCC'],
              ),
              _create_call_variants_output(
                  indices=[1],
                  probabilities=[0.03, 0.04, 0.92],
                  ref='A',
                  alts=['ACC', 'ACCC'],
              ),
              _create_call_variants_output(
                  indices=[0, 1],
                  probabilities=[0.03, 0.05, 0.92],
                  ref='A',
                  alts=['ACC', 'ACCC'],
              ),
          ],
          set(['ACC']),
          None,
          {
              ('A', 'A'): [0.03],
              ('A', 'ACCC'): [0.04],
              ('ACCC', 'ACCC'): [0.92],
          },
      ),
  )
  def test_convert_call_variants_outputs_to_probs_dict(
      self,
      call_variants_outputs,
      alt_alleles_to_remove,
      debug_output_all_candidates,
      expected_probs_dict,
  ):
    # In the current code, all call_variants_outputs have the same variant
    # field.
    canonical_variant = call_variants_outputs[0].variant
    self.assertEqual(
        postprocess_variants.convert_call_variants_outputs_to_probs_dict(
            canonical_variant,
            call_variants_outputs,
            alt_alleles_to_remove,
            debug_output_all_candidates,
        ),
        expected_probs_dict,
    )

  @parameterized.parameters(
      # Example with 2 alternate_bases:
      # expected_unnormalized_probs is min of 0/0, 0/1, 1/1, 0/2, 1/2, 2/2
      (
          [
              _create_call_variants_output(
                  indices=[0], probabilities=[0.19, 0.75, 0.06], alts=['C', 'T']
              ),
              _create_call_variants_output(
                  indices=[1], probabilities=[0.03, 0.93, 0.04], alts=['C', 'T']
              ),
              _create_call_variants_output(
                  indices=[0, 1],
                  probabilities=[0.03, 0.92, 0.05],
                  alts=['C', 'T'],
              ),
          ],
          [0.03, 0.75, 0.05, 0.92, 0.05, 0.04],
      ),
      # One more example with 2 alternate_bases:
      # expected_unnormalized_probs is min of 0/0, 0/1, 1/1, 0/2, 1/2, 2/2
      (
          [
              _create_call_variants_output(
                  indices=[1],
                  probabilities=[0.978, 0.03, 0.002],
                  alts=['C', 'T'],
              ),
              _create_call_variants_output(
                  indices=[0, 1],
                  probabilities=[0.992, 0.007, 0.001],
                  alts=['C', 'T'],
              ),
              _create_call_variants_output(
                  indices=[0],
                  probabilities=[0.99997, 0.00002, 0.00001],
                  alts=['C', 'T'],
              ),
          ],
          [0.978, 0.00002, 0.00001, 0.007, 0.001, 0.001],
      ),
      # An extreme case where our logic could result in ZeroDivisionError if
      # we don't handle this special case.
      (
          [
              _create_call_variants_output(
                  indices=[0], probabilities=[0.0, 1.0, 0.0], alts=['C', 'T']
              ),
              _create_call_variants_output(
                  indices=[1], probabilities=[0.00, 1.0, 0.0], alts=['C', 'T']
              ),
              _create_call_variants_output(
                  indices=[0, 1], probabilities=[1.0, 0.0, 0.0], alts=['C', 'T']
              ),
          ],
          [1.0 / 6] * 6,
      ),
      # expected_unnormalized_probs is min of 0/0, 0/1, 1/1.
      (
          [
              _create_call_variants_output(
                  indices=[0], probabilities=[0.19, 0.75, 0.06], alts=['A']
              ),
          ],
          [0.19, 0.75, 0.06],
      ),
      # expected_unnormalized_probs is min of
      # 0/0, 0/1, 1/1, 0/2, 1/2, 2/2, 0/3, 1/3, 2/3, 3/3.
      (
          [
              _create_call_variants_output(
                  indices=[0],
                  probabilities=[0.999, 0.001, 0],
                  alts=['C', 'G', 'T'],
              ),
              _create_call_variants_output(
                  indices=[0, 1], probabilities=[0, 1, 0], alts=['C', 'G', 'T']
              ),
              _create_call_variants_output(
                  indices=[0, 2],
                  probabilities=[0.0001, 0.9996, 0.0003],
                  alts=['C', 'G', 'T'],
              ),
              _create_call_variants_output(
                  indices=[1], probabilities=[0, 1, 0], alts=['C', 'G', 'T']
              ),
              _create_call_variants_output(
                  indices=[1, 2],
                  probabilities=[0.0001, 0.0002, 0.9997],
                  alts=['C', 'G', 'T'],
              ),
              _create_call_variants_output(
                  indices=[2],
                  probabilities=[0.00004, 0.9999, 0.00006],
                  alts=['C', 'G', 'T'],
              ),
          ],
          [0, 0.001, 0, 0.0002, 0, 0, 0.0002, 0.0003, 0.9997, 0.00006],
      ),
  )
  def test_merge_predictions_probs(self, inputs, expected_unnormalized_probs):
    with flagsaver.flagsaver(multiallelic_mode='min'):
      denominator = sum(expected_unnormalized_probs)
      for permuted_inputs in itertools.permutations(inputs):
        _, predictions = postprocess_variants.merge_predictions(permuted_inputs)
        np.testing.assert_almost_equal(
            predictions, [x / denominator for x in expected_unnormalized_probs]
        )

  @parameterized.parameters(
      (
          [
              _create_call_variants_output(
                  indices=[0],
                  probabilities=[0.999, 0.001, 0],
                  alts=['C', 'G', 'T'],
              ),
              _create_call_variants_output(
                  indices=[0, 1], probabilities=[0, 1, 0], alts=['C', 'G', 'T']
              ),
              _create_call_variants_output(
                  indices=[0, 2],
                  probabilities=[0.0001, 0.9996, 0.0003],
                  alts=['C', 'G', 'T'],
              ),
              _create_call_variants_output(
                  indices=[1], probabilities=[0, 1, 0], alts=['C', 'G', 'T']
              ),
              _create_call_variants_output(
                  indices=[1, 2],
                  probabilities=[0.0001, 0.0002, 0.9997],
                  alts=['C', 'G', 'T'],
              ),
              _create_call_variants_output(
                  indices=[2],
                  probabilities=[0.00004, 0.9999, 0.00006],
                  alts=['C', 'G', 'T'],
              ),
          ],
          ['C', 'G', 'T'],
      ),
  )
  def test_candidate_info_field(self, inputs, expected_candidates):
    merge_pred = postprocess_variants.merge_predictions
    variant, _ = merge_pred(inputs, debug_output_all_candidates='INFO')
    obs_candidates = get_string_field(variant.info, 'CANDIDATES')[0].split('|')
    self.assertSameElements(obs_candidates, expected_candidates)

  @parameterized.parameters((
      [0.001, 0.017, 0.30, _FILTERED_ALT_PROB, 0.327],
      [0.0015504, 0.0263566, 0.4651163, 0.0, 0.5069767],
  ))
  def test_normalize_predictions(self, predictions, expected_predictions):
    norm_predictions = postprocess_variants.normalize_predictions(predictions)
    np.testing.assert_almost_equal(norm_predictions, expected_predictions)

  @parameterized.parameters(
      (
          # 3 different candidates from single_locus_example.
          # (np.array([0.03, 0.97, 0.0 ]), [1]),
          # (np.array([0.23, 0.77, 0.0 ]), [2]),
          # (np.array([0.03, 0.97, 0.0 ]), [3]),
          # (np.array([0.01, 0.29, 0.70]), [1, 2]),
          # (np.array([0.01, 0.36, 0.63]), [1, 3]),
          # (np.array([0.0, 1.00, 0.00]), [2, 3]),
          [
              _create_call_variants_output(
                  indices=[0],
                  probabilities=[0.03, 0.97, 0.0],
                  alts=['A', 'B', 'C'],
              ),
              _create_call_variants_output(
                  indices=[1],
                  probabilities=[0.23, 0.77, 0.0],
                  alts=['A', 'B', 'C'],
              ),
              _create_call_variants_output(
                  indices=[2],
                  probabilities=[0.03, 0.97, 0.0],
                  alts=['A', 'B', 'C'],
              ),
              _create_call_variants_output(
                  indices=[0, 1],
                  probabilities=[0.01, 0.29, 0.70],
                  alts=['A', 'B', 'C'],
              ),
              _create_call_variants_output(
                  indices=[0, 2],
                  probabilities=[0.01, 0.36, 0.63],
                  alts=['A', 'B', 'C'],
              ),
              _create_call_variants_output(
                  indices=[1, 2],
                  probabilities=[0.0, 1.00, 0.00],
                  alts=['A', 'B', 'C'],
              ),
          ],
          # Genotype map:
          # {(0, 0): [0.03, 0.23, 0.03, 0.01, 0.01, 0.0],
          # (0, 1): [0.97, 0.23, 0.03, 0.29, 0.36, 0.0],
          # (0, 2): [0.03, 0.77, 0.03, 0.29, 0.01, 1.0],
          # (0, 3): [0.03, 0.23, 0.97, 0.01, 0.36, 1.0],
          # (1, 1): [0.0, 0.23, 0.03, 0.7, 0.63, 0.0],
          # (1, 2): [0.97, 0.77, 0.03, 0.7, 0.36, 1.0],
          # (1, 3): [0.97, 0.23, 0.97, 0.29, 0.63, 1.0],
          # (2, 2): [0.03, 0.0, 0.03, 0.7, 0.01, 0.0],
          # (2, 3): [0.03, 0.77, 0.97, 0.29, 0.36, 0.0],
          # (3, 3): [0.03, 0.23, 0.0, 0.01, 0.63, 0.0]}
          [
              0.0,  # 0/0
              0.0,  # 0/1
              0.0,  # 1/1
              4.44523e-05,  # 0/2
              1.24896e-01,  # 1/2
              0.0,  # 2/2
              5.32950e-04,  # 0/3
              8.74527e-01,  # 1/3
              0.0,  # 2/3
              0.0,  # 3/3
          ],
      ),
      # Example where all alt alleles are below qual_filter, but we keep one
      # where the qual is highest among the ones filtered out. 'T' is pruned,
      # leaving the single CVO for 'C'.
      (
          [
              _create_call_variants_output(
                  indices=[0, 1], probabilities=[1, 0, 0], alts=['C', 'T']
              ),
              _create_call_variants_output(
                  indices=[0], probabilities=[0.99, 0.01, 0], alts=['C', 'T']
              ),
              _create_call_variants_output(
                  indices=[1], probabilities=[1, 0, 0], alts=['C', 'T']
              ),
          ],
          [0.99, 0.01, 0.0],
          6,
      ),
      # Example with 2 alternate_bases called by 2 separate models. Product
      # fusion over 0/0, 0/1, 1/1, 0/2, 1/2, 2/2; e.g. 0/2 is
      # 0.19 * 0.93 * 0.92 = 0.162564.
      (
          [
              _create_call_variants_output(
                  indices=[0],
                  probabilities=[0.19, 0.75, 0.06],
                  variant=_create_variant_with_alleles(
                      alts=['C', 'T'], model_id='small_model'
                  ),
              ),
              _create_call_variants_output(
                  indices=[1],
                  probabilities=[0.03, 0.93, 0.04],
                  variant=_create_variant_with_alleles(
                      alts=['C', 'T'], model_id='deepvariant'
                  ),
              ),
              _create_call_variants_output(
                  indices=[0, 1],
                  probabilities=[0.03, 0.92, 0.05],
                  variant=_create_variant_with_alleles(
                      alts=['C', 'T'], model_id='deepvariant'
                  ),
              ),
          ],
          [0.000171, 0.0207, 0.00009, 0.162564, 0.034875, 0.00038],
      ),
  )
  @flagsaver.flagsaver
  def test_merge_predictions_multiallelics_probs_product(
      self, inputs, expected_unnormalized_probs, qual_filter=None
  ):
    FLAGS.multiallelic_mode = 'product'
    denominator = sum(expected_unnormalized_probs)
    for permuted_inputs in itertools.permutations(inputs):
      _, predictions = postprocess_variants.merge_predictions(
          permuted_inputs,
          qual_filter=qual_filter,
      )
      np.testing.assert_almost_equal(
          predictions,
          [x / denominator for x in expected_unnormalized_probs],
          decimal=5,
      )

  @parameterized.parameters(
      # With 1 alt allele, we expect to see 1 alt_allele_indices: [0].
      (
          [
              _create_call_variants_output(
                  indices=[1], probabilities=[0.19, 0.75, 0.06], alts=['A']
              ),
          ],
          '`call_variants_outputs` did not pass sanity check.',
      ),
      # With 2 alt alleles, we expect to see 3 alt_allele_indices.
      (
          [
              _create_call_variants_output(
                  indices=[0], probabilities=[0.19, 0.75, 0.06], alts=['G', 'T']
              ),
              _create_call_variants_output(
                  indices=[1], probabilities=[0.03, 0.93, 0.04], alts=['G', 'T']
              ),
          ],
          '`call_variants_outputs` did not pass sanity check.',
      ),
      # With 2 alt alleles, we expect to see 3 alt_allele_indices:
      # [0], [1], [0, 1].
      (
          [
              _create_call_variants_output(
                  indices=[0], probabilities=[0.19, 0.75, 0.06], alts=['G', 'T']
              ),
              _create_call_variants_output(
                  indices=[0], probabilities=[0.03, 0.93, 0.04], alts=['G', 'T']
              ),
              _create_call_variants_output(
                  indices=[0, 1],
                  probabilities=[0.03, 0.93, 0.04],
                  alts=['G', 'T'],
              ),
          ],
          '`call_variants_outputs` did not pass sanity check.',
      ),
      (
          [
              _create_call_variants_output(
                  indices=[0], probabilities=[0.19, 0.75, 0.06], alts=['G', 'T']
              ),
          ],
          '`call_variants_outputs` did not pass sanity check.',
      ),
      ([], 'Expected 1 or more call_variants_outputs.'),
      # With 3 alt alleles, we expect to see 6 alt_allele_indices.
      (
          [
              _create_call_variants_output(
                  indices=[0],
                  probabilities=[0.999, 0.001, 0],
                  alts=['AA', 'T', 'AAA'],
              ),
              _create_call_variants_output(
                  indices=[0, 1],
                  probabilities=[0, 1, 0],
                  alts=['AA', 'T', 'AAA'],
              ),
              _create_call_variants_output(
                  indices=[0, 2],
                  probabilities=[0.0001, 0.9996, 0.0003],
                  alts=['AA', 'T', 'AAA'],
              ),
          ],
          '`call_variants_outputs` did not pass sanity check.',
      ),
      # reference_bases have to be exactly the same.
      (
          [
              _create_call_variants_output(
                  indices=[0],
                  probabilities=[0.999, 0.001, 0],
                  variant=_create_variant_with_alleles(
                      ref='A', alts=['T', 'C']
                  ),
              ),
              _create_call_variants_output(
                  indices=[1],
                  probabilities=[0.2, 0.8, 0],
                  variant=_create_variant_with_alleles(
                      ref='A', alts=['T', 'C']
                  ),
              ),
              _create_call_variants_output(
                  indices=[0, 1],
                  probabilities=[0.2, 0.8, 0],
                  variant=_create_variant_with_alleles(
                      ref='G', alts=['T', 'C']
                  ),
              ),
          ],
          '`call_variants_outputs` did not pass sanity check.',
      ),
      # alternate_bases have to be exactly the same. Different orders are
      # not acceptable either.
      (
          [
              _create_call_variants_output(
                  indices=[0],
                  probabilities=[0.999, 0.001, 0],
                  variant=_create_variant_with_alleles(alts=['T', 'C']),
              ),
              _create_call_variants_output(
                  indices=[1],
                  probabilities=[0.2, 0.8, 0],
                  variant=_create_variant_with_alleles(alts=['T', 'C']),
              ),
              _create_call_variants_output(
                  indices=[0, 1],
                  probabilities=[0.2, 0.8, 0],
                  variant=_create_variant_with_alleles(alts=['C', 'T']),
              ),
          ],
          '`call_variants_outputs` did not pass sanity check.',
      ),
  )
  def test_exception_merge_predictions(self, inputs, text):
    with self.assertRaisesRegex(ValueError, text):
      postprocess_variants.merge_predictions(inputs)

  @parameterized.named_parameters(
      dict(
          testcase_name='biallelic_case',
          call_variants_outputs=[
              _create_call_variants_output(
                  indices=[0],
                  probabilities=[0.999, 0.001, 0],
                  variant=_create_variant_with_alleles(
                      alts=['T'], model_id='small_model'
                  ),
              ),
              _create_call_variants_output(
                  indices=[0],
                  probabilities=[0.2, 0.8, 0],
                  variant=_create_variant_with_alleles(
                      alts=['T'], model_id='deepvariant'
                  ),
              ),
          ],
          gq_threshold=20,
          expected_indices=[0],
      ),
      dict(
          testcase_name='multiallelic_case',
          call_variants_outputs=[
              _create_call_variants_output(
                  indices=[0],
                  probabilities=[0.999, 0.001, 0],  # above threshold
                  variant=_create_variant_with_alleles(
                      alts=['T', 'C'], model_id='small_model'
                  ),
              ),
              _create_call_variants_output(
                  indices=[0],
                  probabilities=[0.2, 0.8, 0],
                  variant=_create_variant_with_alleles(
                      alts=['T', 'C'], model_id='deepvariant'
                  ),
              ),
              _create_call_variants_output(
                  indices=[1],
                  probabilities=[0.2, 0.8, 0],  # below threshold
                  variant=_create_variant_with_alleles(
                      alts=['T', 'C'], model_id='small_model'
                  ),
              ),
              _create_call_variants_output(
                  indices=[1],
                  probabilities=[0.999, 0.001, 0],
                  variant=_create_variant_with_alleles(
                      alts=['T', 'C'], model_id='deepvariant'
                  ),
              ),
              _create_call_variants_output(
                  indices=[0, 1],
                  probabilities=[0.999, 0.001, 0],  # above threshold
                  variant=_create_variant_with_alleles(
                      alts=['T', 'C'], model_id='small_model'
                  ),
              ),
              _create_call_variants_output(
                  indices=[0, 1],
                  probabilities=[0.2, 0.8, 0],
                  variant=_create_variant_with_alleles(
                      alts=['T', 'C'], model_id='deepvariant'
                  ),
              ),
          ],
          gq_threshold=20,
          expected_indices=[0, 3, 4],
      ),
  )
  def test_resolve_call_variant_output_by_model(
      self, call_variants_outputs, gq_threshold, expected_indices
  ):
    output = postprocess_variants.resolve_call_variant_outputs_by_model(
        call_variants_outputs, gq_threshold
    )
    expected_output = [call_variants_outputs[i] for i in expected_indices]
    self.assertEqual(output, expected_output)

  @parameterized.named_parameters(
      dict(
          testcase_name='variants_match_same_model',
          variant_1=_create_variant_with_alleles(
              alts=['T'], model_id='deepvariant'
          ),
          variant_2=_create_variant_with_alleles(
              alts=['T'], model_id='deepvariant'
          ),
          variants_are_equal=True,
      ),
      dict(
          testcase_name='variants_match_different_model',
          variant_1=_create_variant_with_alleles(
              alts=['T'], model_id='small_model'
          ),
          variant_2=_create_variant_with_alleles(
              alts=['T'], model_id='deepvariant'
          ),
          variants_are_equal=True,
      ),
      dict(
          testcase_name='variants_do_not_match',
          variant_1=_create_variant_with_alleles(alts=['T']),
          variant_2=_create_variant_with_alleles(alts=['C']),
          variants_are_equal=False,
      ),
      dict(
          testcase_name='variants_do_not_match_same_model',
          variant_1=_create_variant_with_alleles(
              alts=['T'], model_id='deepvariant'
          ),
          variant_2=_create_variant_with_alleles(
              alts=['C'], model_id='deepvariant'
          ),
          variants_are_equal=False,
      ),
  )
  def test_variants_are_equal(self, variant_1, variant_2, variants_are_equal):
    self.assertEqual(
        postprocess_variants.variants_are_equal(variant_1, variant_2),
        variants_are_equal,
    )

  @parameterized.parameters(
      (
          _create_variant(
              '1',
              1,
              'A',
              ['C'],
              20.0,
              dv_vcf_constants.DEEP_VARIANT_PASS,
              [1, 1],
              15,
              [-2.0, -9.90308995105826, -0.0043648054],
              [10, 10],
          ),
          [1, 1],
      ),
      (
          _create_variant(
              'GL000220.1',
              10000210,
              'C',
              ['T'],
              50.0,
              dv_vcf_constants.DEEP_VARIANT_NO_CALL,
              [1, 1],
              25,
              [-2.0, -9.90308995105826, -0.0043648054],
              [0, 0],
          ),
          [-1, -1],
      ),
      (
          _create_variant(
              'GL000220.1',
              10000210,
              'C',
              ['T'],
              5.0,
              dv_vcf_constants.DEEP_VARIANT_NO_CALL,
              [1, 1],
              25,
              [-2.0, -9.90308995105826, -0.0043648054],
              [0, 0],
          ),
          [-1, -1],
      ),
  )
  def test_uncall_gt_if_no_ad(self, variant, expected_gt):
    postprocess_variants.uncall_gt_if_no_ad(variant)
    self.assertEqual(variant.calls[0].genotype, expected_gt)

  @parameterized.parameters(
      (
          _create_variant(
              'X',
              10000210,
              'CACA',
              ['C'],
              0.04364805402,
              dv_vcf_constants.DEEP_VARIANT_REF_FILTER,
              [0, 0],
              19,
              [-0.0043648054, -2.30102999566, -2.30102999566],
              [1, 0],
          ),
          [-1, -1],
      ),
      (
          _create_variant(
              'chrY',
              10000210,
              'C',
              ['T'],
              0.00043431619,
              dv_vcf_constants.DEEP_VARIANT_REF_FILTER,
              [0, 0],
              20,
              [-0.00004343161, -4.0, -9.90308995105826],
              [0, 1],
          ),
          [0, 0],
      ),
      (
          _create_variant(
              'X',
              10000210,
              'CACA',
              ['C', 'A'],
              0.0217691925,
              dv_vcf_constants.DEEP_VARIANT_REF_FILTER,
              [0, 0],
              13,
              [-0.00217691925, -3, -3, -3, -3, -3],
              [1, 1, 1],
          ),
          [-1, -1],
      ),
  )
  def test_uncall_homref_gt_if_lowqual(self, variant, expected_gt):
    postprocess_variants.uncall_homref_gt_if_lowqual(variant, 20)
    self.assertEqual(variant.calls[0].genotype, expected_gt)

  @parameterized.parameters(
      (
          [0.01, 0.0, 0.99],
          _create_variant(
              'GL000220.1',
              1,
              'A',
              ['.'],
              20.0,
              dv_vcf_constants.DEEP_VARIANT_PASS,
              [1, 1],
              20,
              [-2.0, -9.90308995105826, -0.0043648054],
              [1, 0],
          ),
      ),
      (
          [0.01, 0.0, 0.99],
          _create_variant(
              'GL000220.1',
              10000210,
              'C',
              ['T'],
              20.0,
              dv_vcf_constants.DEEP_VARIANT_PASS,
              [1, 1],
              20,
              [-2.0, -9.90308995105826, -0.0043648054],
              [0, 2],
          ),
      ),
      (
          [0.001, 0.999, 0.0],
          _create_variant(
              '20',
              10000210,
              'C',
              ['CT'],
              30.0,
              dv_vcf_constants.DEEP_VARIANT_PASS,
              [0, 1],
              30,
              [-3.0, -0.00043451177, -9.90308995105826],
          ),
      ),
      (
          [0.0001, 0.0, 0.9999],
          _create_variant(
              '1',
              1,
              'C',
              ['T'],
              40.0,
              dv_vcf_constants.DEEP_VARIANT_PASS,
              [1, 1],
              40,
              [-4.0, -9.90308995105826, -0.00004343161],
          ),
      ),
      (
          [0.1, 0.90, 0.0],
          _create_variant(
              '20',
              10000210,
              'A',
              ['T'],
              10.0,
              dv_vcf_constants.DEEP_VARIANT_PASS,
              [0, 1],
              10,
              [-1.0, -0.04575749056, -9.90308995105826],
          ),
      ),
      (
          [0.99, 0.005, 0.005],
          _create_variant(
              'X',
              10000210,
              'CACA',
              ['C'],
              0.04364805402,
              dv_vcf_constants.DEEP_VARIANT_REF_FILTER,
              [0, 0],
              20,
              [-0.0043648054, -2.30102999566, -2.30102999566],
          ),
      ),
      (
          [0.9999, 0.0001, 0.0],
          _create_variant(
              'chrY',
              10000210,
              'C',
              ['T'],
              0.00043431619,
              dv_vcf_constants.DEEP_VARIANT_REF_FILTER,
              [0, 0],
              40,
              [-0.00004343161, -4.0, -9.90308995105826],
          ),
      ),
      # Multi-allelic test examples.
      (
          [0.995, 0.001, 0.001, 0.001, 0.001, 0.001],
          _create_variant(
              'X',
              10000210,
              'CACA',
              ['C', 'A'],
              0.0217691925,
              dv_vcf_constants.DEEP_VARIANT_REF_FILTER,
              [0, 0],
              23,
              [-0.00217691925, -3, -3, -3, -3, -3],
          ),
      ),
      (
          [0.001, 0.001, 0.001, 0.995, 0.001, 0.001],
          _create_variant(
              'X',
              10000210,
              'CACA',
              ['C', 'A'],
              30,
              dv_vcf_constants.DEEP_VARIANT_PASS,
              [0, 2],
              23,
              [-3, -3, -3, -0.00217691925, -3, -3],
          ),
      ),
  )
  def test_add_call_to_variant(self, probs, expected):
    raw_variant = variants_pb2.Variant(
        reference_name=expected.reference_name,
        reference_bases=expected.reference_bases,
        alternate_bases=expected.alternate_bases,
        start=expected.start,
        end=expected.end,
        calls=[variants_pb2.VariantCall(call_set_name=_DEFAULT_SAMPLE_NAME)],
    )
    variantcall_utils.set_ad(raw_variant.calls[0], [1, 1])
    variant = postprocess_variants.add_call_to_variant(
        variant=raw_variant,
        predictions=probs,
        qual_filter=0.0,
        sample_name=_DEFAULT_SAMPLE_NAME,
    )
    self.assertEqual(variant.reference_bases, expected.reference_bases)
    self.assertEqual(variant.alternate_bases, expected.alternate_bases)
    self.assertEqual(variant.reference_name, expected.reference_name)
    self.assertEqual(variant.start, expected.start)
    self.assertEqual(variant.end, expected.end)
    self.assertAlmostEqual(variant.quality, expected.quality, places=6)
    self.assertEqual(variant.filter, expected.filter)
    self.assertLen(variant.calls, 1)
    self.assertLen(expected.calls, 1)
    self.assertEqual(variant.calls[0].genotype, expected.calls[0].genotype)
    self.assertEqual(variant.calls[0].info['GQ'], expected.calls[0].info['GQ'])
    for gl, expected_gl in zip(
        variant.calls[0].genotype_likelihood,
        expected.calls[0].genotype_likelihood,
    ):
      self.assertAlmostEqual(gl, expected_gl, places=6)

  @parameterized.named_parameters(
      dict(
          testcase_name='disabled_keeps_germline',
          probs=[0.1, 0.5, 0.4],
          ratio=None,
          expected_gt=[0, 1],
      ),
      dict(
          testcase_name='ratio_above_threshold_promotes',
          probs=[0.1, 0.5, 0.4],
          ratio=0.4,
          expected_gt=[1, 1],
      ),
      dict(
          testcase_name='ratio_below_threshold_keeps_germline',
          probs=[0.1, 0.6, 0.3],
          ratio=0.4,
          expected_gt=[0, 1],
      ),
      dict(
          testcase_name='ref_argmax_untouched',
          probs=[0.998, 0.001, 0.001],
          ratio=0.1,
          expected_gt=[0, 0],
      ),
      dict(
          testcase_name='somatic_argmax_untouched',
          probs=[0.1, 0.2, 0.7],
          ratio=0.9,
          expected_gt=[1, 1],
      ),
  )
  def test_add_call_to_variant_somatic_min_prob_ratio(
      self, probs, ratio, expected_gt
  ):
    raw_variant = variants_pb2.Variant(
        reference_name='chr1',
        reference_bases='A',
        alternate_bases=['C'],
        start=100,
        end=101,
        calls=[variants_pb2.VariantCall(call_set_name=_DEFAULT_SAMPLE_NAME)],
    )
    variantcall_utils.set_ad(raw_variant.calls[0], [5, 5])
    variant = postprocess_variants.add_call_to_variant(
        variant=raw_variant,
        predictions=probs,
        qual_filter=0.0,
        sample_name=_DEFAULT_SAMPLE_NAME,
        somatic_min_prob_ratio=ratio,
    )
    self.assertEqual(list(variant.calls[0].genotype), expected_gt)
    # QUAL is P(non-ref) and must not change with the somatic decision.
    expected_qual = genomics_math.ptrue_to_bounded_phred(sum(probs[1:]))
    self.assertAlmostEqual(variant.quality, expected_qual, places=5)
    if expected_gt == [1, 1]:
      expected_gq = round(genomics_math.ptrue_to_bounded_phred(probs[2]))
      self.assertEqual(
          variant.calls[0].info['GQ'].values[0].int_value, expected_gq
      )

  def test_somatic_min_prob_ratio_ignores_multiallelic(self):
    index, genotype = postprocess_variants.maybe_promote_germline_to_somatic(
        predictions=[0.1, 0.5, 0.4, 0.0, 0.0, 0.0],
        index=1,
        genotype=[0, 1],
        n_alleles=3,
        somatic_min_prob_ratio=0.1,
    )
    self.assertEqual(index, 1)
    self.assertEqual(genotype, [0, 1])

  @parameterized.named_parameters(
      dict(
          testcase_name='het_call_with_two_phased_alleles',
          genotype=[0, 1],
          phasing_info=[1, 2],
          expected_is_phased=True,
          expected_genotype=[0, 1],
      ),
      dict(
          testcase_name='het_call_with_one_unphased_allele',
          genotype=[0, 1],
          phasing_info=[1, 0],
          expected_is_phased=False,
          expected_genotype=[0, 1],
      ),
      dict(
          testcase_name='het_call_with_two_phased_alleles_reverse_order',
          genotype=[0, 1],
          phasing_info=[2, 1],
          expected_is_phased=True,
          expected_genotype=[1, 0],
      ),
      dict(
          testcase_name='multi_allelic_het_different_phases',
          genotype=[0, 2],
          phasing_info=[2, 2, 1, 1],
          expected_is_phased=True,
          expected_genotype=[2, 0],
      ),
      dict(
          testcase_name='het_call_ref_and_alt_same_phase',
          genotype=[0, 1],
          phasing_info=[2, 2, 1, 1],
          expected_is_phased=False,
          expected_genotype=[0, 1],
      ),
  )
  def test_maybe_phase_genotype(
      self,
      genotype,
      phasing_info,
      expected_is_phased,
      expected_genotype,
  ):
    variant = variants_pb2.Variant()
    variant_utils.set_info(
        variant, dv_constants.VARIANT_PHASE_SET, _DEFAULT_PS_CONTIG
    )
    variant_utils.set_info(variant, dv_constants.PHASED_GENOTYPE, phasing_info)

    is_phased, genotype = postprocess_variants.maybe_phase_genotype(
        variant, genotype
    )

    self.assertEqual(genotype, expected_genotype)
    self.assertEqual(is_phased, expected_is_phased)

  @parameterized.parameters(
      (
          0,
          [0, 0],
      ),
      (
          1,
          [0, 1],
      ),
      (
          2,
          [1, 1],
      ),
      (
          3,
          [0, 2],
      ),
      (
          4,
          [1, 2],
      ),
      (
          5,
          [2, 2],
      ),
  )
  def test_triallelic_genotype_in_add_call_to_variant(
      self, highest_prob_position, expected_best_genotype
  ):
    """Ensures the order of GLs are interpreted correctly for triallelics."""
    raw_variant = _create_variant_with_alleles(ref='CACA', alts=['C', 'A'])
    # Create a probability with 6 elements, one of them 0.995 (best genotype),
    # and the rest 0.001.
    probs = [0.001] * 6
    assert 0 <= highest_prob_position <= len(probs)
    probs[highest_prob_position] = 0.995
    variantcall_utils.set_ad(raw_variant.calls[0], [1, 1, 1])
    variant = postprocess_variants.add_call_to_variant(
        variant=raw_variant,
        predictions=probs,
        qual_filter=0.0,
        sample_name=_DEFAULT_SAMPLE_NAME,
    )
    self.assertEqual(variant.calls[0].genotype, expected_best_genotype)

  @parameterized.parameters(
      # Q20 tests
      ([0.01, 0.0, 0.99], 0, 0, 20.0),
      ([0.01, 0.0, 0.99], 1, 0, 20.0),
      ([0.01, 0.0, 0.99], 2, 20, 20.0),
      # Q30 tests
      ([0.001, 0.0, 0.999], 0, 0, 30.0),
      ([0.001, 0.0, 0.999], 1, 0, 30.0),
      ([0.001, 0.0, 0.999], 2, 30, 30.0),
      # Q40 tests
      ([0.0001, 0.0, 0.9999], 0, 0, 40.0),
      ([0.0001, 0.0, 0.9999], 1, 0, 40.0),
      ([0.0001, 0.0, 0.9999], 2, 40, 40.0),
      # Test that this works with any sized genotype vector.
      ([0.0001, 0.0, 0.0, 0.9999], 0, 0, 40.0),
      ([0.0001, 0.0, 0.0, 0.0, 0.9999], 0, 0, 40.0),
      ([0.0001, 0.0, 0.0, 0.0, 0.0, 0.9999], 0, 0, 40.0),
      ([0.0001, 0.0, 0.0, 0.0, 0.0, 0.9999], 5, 40, 40.0),
      ([0.0001, 0.0, 0.0, 0.0, 0.0, 0.0, 0.9999], 0, 0, 40.0),
      # Test that probabilities more extreme than genomics_math._MAX_CONFIDENCE
      # are appropriately rounded.
      ([1e-11, 1 - 1e-11, 0.0], 0, 0, 99.03089987),
      ([1e-11, 1 - 1e-11, 0.0], 1, 99, 99.03089987),
      ([1e-11, 1 - 1e-11, 0.0], 2, 0, 99.03089987),
      ([1e-15, 1 - 1e-15, 0.0], 0, 0, 99.03089987),
      ([1e-15, 1 - 1e-15, 0.0], 1, 99, 99.03089987),
      ([1e-15, 1 - 1e-15, 0.0], 2, 0, 99.03089987),
  )
  def test_compute_quals(self, probs, call, expected_gq, expected_qual):
    gq, qual = postprocess_variants.compute_quals(probs, call)
    self.assertEqual(gq, expected_gq)
    self.assertAlmostEqual(qual, expected_qual, places=6)

  @parameterized.parameters(
      # Make sure code is robust to minor numerical issues where the sum of
      # the vector isn't exactly 1.0.
      # This vector sums to ~1.0, minus any parsing uncertainty, and will
      # return a GQ of 40 but a qual of MAX_QUAL.
      ([0.0, 0.0001, 0.9999], 2, 40),
      # This vector sums to >1.0, but we should get back a max qual value
      # instead of throwing an exception.
      ([0.0, 0.00011, 0.9999], 2, 40),
  )
  def test_compute_quals_numerical_stability(self, probs, call, expected_gq):
    max_qual = round(
        genomics_math.ptrue_to_bounded_phred(1.0),
        postprocess_variants._QUAL_PRECISION,
    )
    gq, qual = postprocess_variants.compute_quals(probs, call)
    self.assertEqual(expected_gq, gq)
    self.assertEqual(max_qual, qual)

  @parameterized.parameters(
      # Standard diploid case with 1 alt allele.
      ([1, 0, 0], 1, (0, [0, 0])),
      ([0, 1, 0], 1, (1, [0, 1])),
      ([0, 0, 1], 1, (2, [1, 1])),
      # Diploid case with 2 alt alleles.
      ([1, 0, 0, 0, 0, 0], 2, (0, [0, 0])),
      ([0, 1, 0, 0, 0, 0], 2, (1, [0, 1])),
      ([0, 0, 1, 0, 0, 0], 2, (2, [1, 1])),
      ([0, 0, 0, 1, 0, 0], 2, (3, [0, 2])),
      ([0, 0, 0, 0, 1, 0], 2, (4, [1, 2])),
      ([0, 0, 0, 0, 0, 1], 2, (5, [2, 2])),
  )
  def test_most_likely_genotype(self, probs, n_alts, expected):
    del n_alts
    self.assertEqual(expected, postprocess_variants.most_likely_genotype(probs))

  @parameterized.parameters(1, 3, 4)
  def test_most_likely_genotype_raises_with_non2_ploidy(self, bad_ploidy):
    with self.assertRaises(NotImplementedError):
      postprocess_variants.most_likely_genotype([1, 0, 0], ploidy=bad_ploidy)

  @parameterized.parameters(
      (
          [
              _create_call_variants_output(
                  indices=[0],
                  probabilities=[0.01, 0.98, 0.01],
                  variant=_create_variant_with_alleles(alts=['C', 'T', 'TT']),
              ),
              _create_call_variants_output(
                  indices=[1],
                  probabilities=[1, 0, 0],
                  variant=_create_variant_with_alleles(alts=['C', 'T', 'TT']),
              ),
              _create_call_variants_output(
                  indices=[2],
                  probabilities=[0.01, 0.97, 0.02],
                  variant=_create_variant_with_alleles(alts=['C', 'T', 'TT']),
              ),
              _create_call_variants_output(
                  indices=[0, 1],
                  probabilities=[0.01, 0.98, 0.01],
                  variant=_create_variant_with_alleles(alts=['C', 'T', 'TT']),
              ),
              _create_call_variants_output(
                  indices=[0, 2],
                  probabilities=[0.04, 0.95, 0.01],
                  variant=_create_variant_with_alleles(alts=['C', 'T', 'TT']),
              ),
              _create_call_variants_output(
                  indices=[1, 2],
                  probabilities=[0.01, 0.98, 0.01],
                  variant=_create_variant_with_alleles(alts=['C', 'T', 'TT']),
              ),
          ],
          6,
          set(['T']),
      ),
      # Example where all alt alleles are below qual_filter, but we keep one
      # where the qual is highest among the ones filtered out.
      (
          [
              _create_call_variants_output(
                  indices=[0, 1],
                  probabilities=[1, 0, 0],
                  variant=_create_variant_with_alleles(alts=['C', 'T']),
              ),
              _create_call_variants_output(
                  indices=[0],
                  probabilities=[0.99, 0.01, 0],
                  variant=_create_variant_with_alleles(alts=['C', 'T']),
              ),
              _create_call_variants_output(
                  indices=[1],
                  probabilities=[1, 0, 0],
                  variant=_create_variant_with_alleles(alts=['C', 'T']),
              ),
          ],
          6,
          set(['T']),
      ),
  )
  def test_get_alt_alleles_to_remove(
      self, call_variants_outputs, qual_filter, expected_output
  ):
    self.assertEqual(
        postprocess_variants.get_alt_alleles_to_remove(
            call_variants_outputs, qual_filter
        ),
        expected_output,
    )

  @parameterized.parameters(
      (
          _create_variant_with_alleles(alts=['C', 'T', 'TT']),
          set([]),
          _create_variant_with_alleles(alts=['C', 'T', 'TT']),
      ),
      (
          _create_variant_with_alleles(alts=['C', 'T', 'TT']),
          set(['C']),
          _create_variant_with_alleles(alts=['T', 'TT']),
      ),
      (
          _create_variant_with_alleles(alts=['C', 'T', 'TT']),
          set(['T']),
          _create_variant_with_alleles(alts=['C', 'TT']),
      ),
      (
          _create_variant_with_alleles(alts=['C', 'T', 'TT']),
          set(['TT']),
          _create_variant_with_alleles(alts=['C', 'T']),
      ),
      (
          _create_variant_with_alleles(alts=['C', 'T', 'TT']),
          set(['C', 'TT']),
          _create_variant_with_alleles(alts=['T']),
      ),
      (
          _create_variant_with_alleles(alts=['C', 'T', 'TT']),
          set(['C', 'T', 'TT']),
          _create_variant_with_alleles(alts=[]),
      ),
  )
  def test_prune_alleles(
      self, canonical_variant, alt_alleles_to_remove, expected_variant
  ):
    self.assertEqual(
        dv_utils.prune_alleles(canonical_variant, alt_alleles_to_remove),
        expected_variant,
    )

  @parameterized.parameters(
      # Check that we are simplifying alleles and that the simplification deps
      # on the alleles we've removed.
      dict(
          alleles=['CAA', 'CA', 'C'],
          start=5,
          alt_alleles_to_remove=[],
          expected_alleles=['CAA', 'CA', 'C'],
          expected_end=8,
      ),
      # Removing the C allele allows us to simplify CAA + CA => CA + C.
      dict(
          alleles=['CAA', 'CA', 'C'],
          start=4,
          alt_alleles_to_remove=['C'],
          expected_alleles=['CA', 'C'],
          expected_end=6,
      ),
      # Removing the CA allele doesn't allow any simplification.
      dict(
          alleles=['CAA', 'CA', 'C'],
          start=3,
          alt_alleles_to_remove=['CA'],
          expected_alleles=['CAA', 'C'],
          expected_end=6,
      ),
      # Make sure we keep at least one anchor base when pruning.
      dict(
          alleles=['CCA', 'CA', 'T'],
          start=2,
          alt_alleles_to_remove=['T'],
          expected_alleles=['CC', 'C'],
          expected_end=4,
      ),
  )
  def test_prune_and_simplify_alleles(
      self,
      alleles,
      start,
      alt_alleles_to_remove,
      expected_alleles,
      expected_end,
  ):
    """Test that prune_alleles + simplify_variant_alleles works as expected."""
    variant = _create_variant_with_alleles(
        ref=alleles[0], alts=alleles[1:], start=start
    )
    pruned = dv_utils.prune_alleles(variant, alt_alleles_to_remove)
    simplified = variant_utils.simplify_variant_alleles(pruned)
    self.assertEqual(simplified.reference_bases, expected_alleles[0])
    self.assertEqual(simplified.alternate_bases, expected_alleles[1:])
    self.assertEqual(simplified.start, start)
    self.assertEqual(simplified.end, expected_end)

  def test_merge_predictions_simplifies_alleles(self):
    """Checks that merge_predictions simplifies alleles."""
    ref, alts = 'CCA', ['CA', 'C']
    inputs = [
        _create_call_variants_output(
            ref=ref, indices=[0], probabilities=[0.0, 1.0, 0.0], alts=alts
        ),
        _create_call_variants_output(
            ref=ref, indices=[1], probabilities=[1.0, 0.0, 0.0], alts=alts
        ),
        _create_call_variants_output(
            ref=ref, indices=[0, 1], probabilities=[0.0, 1.0, 0.0], alts=alts
        ),
    ]

    for permuted_inputs in itertools.permutations(inputs):
      # qual_filter=2 is needed so we remove our middle 'C' allele.
      variant, probs = postprocess_variants.merge_predictions(
          permuted_inputs, qual_filter=2
      )
      np.testing.assert_almost_equal(probs, [0.0, 1.0, 0.0])
      self.assertEqual(variant.reference_bases, 'CC')
      self.assertEqual(variant.alternate_bases, ['C'])

  @parameterized.parameters(
      (['A'], {}, [1, 2], [1, 2]),
      (['A'], {'A'}, [1, 2], [1]),
      (['A', 'C'], {}, [1, 2, 3], [1, 2, 3]),
      (['A', 'C'], {'A'}, [1, 2, 3], [1, 3]),
      (['A', 'C'], {'C'}, [1, 2, 3], [1, 2]),
      (['A', 'C'], {'A', 'C'}, [1, 2, 3], [1]),
  )
  def test_prune_alleles_handles_format_fields(
      self, alts, to_remove, orig_ad, expected_ad
  ):
    variant = _create_variant_with_alleles(alts=alts)
    test_utils.set_list_values(variant.calls[0].info['AD'], orig_ad)
    actual = dv_utils.prune_alleles(variant, to_remove)
    self.assertEqual(
        [v.int_value for v in actual.calls[0].info['AD'].values], expected_ad
    )

  @parameterized.parameters(
      (['A'], {}, [1, 2], [1, 2]),
      (['A'], {'A'}, [1, 2], [1]),
      (['A', 'C'], {}, [1, 2, 3], [1, 2, 3]),
      (['A', 'C'], {'A'}, [1, 2, 3], [1, 3]),
      (['A', 'C'], {'C'}, [1, 2, 3], [1, 2]),
      (['A', 'C'], {'A', 'C'}, [1, 2, 3], [1]),
  )
  def test_prune_alleles_handles_haplotype_format_fields(
      self, alts, to_remove, orig_ad, expected_ad
  ):
    variant = _create_variant_with_alleles(alts=alts)
    test_utils.set_list_values(
        variant.calls[0].info[dv_vcf_constants.DEEP_VARIANT_AD_HP1_FORMAT],
        orig_ad,
    )
    test_utils.set_list_values(
        variant.calls[0].info[dv_vcf_constants.DEEP_VARIANT_AD_HP2_FORMAT],
        orig_ad,
    )
    actual = dv_utils.prune_alleles(variant, to_remove)
    self.assertEqual(
        [
            v.int_value
            for v in (
                actual.calls[0]
                .info[dv_vcf_constants.DEEP_VARIANT_AD_HP1_FORMAT]
                .values
            )
        ],
        expected_ad,
    )
    self.assertEqual(
        [
            v.int_value
            for v in (
                actual.calls[0]
                .info[dv_vcf_constants.DEEP_VARIANT_AD_HP2_FORMAT]
                .values
            )
        ],
        expected_ad,
    )

  @parameterized.parameters(
      (1, [[0]]),
      (2, [[0], [0, 1], [1]]),
      (3, [[0], [0, 1], [0, 2], [1], [1, 2], [2]]),
      (4, [[0], [0, 1], [0, 2], [0, 3], [1], [1, 2], [1, 3], [2], [2, 3], [3]]),
      (
          8,
          [
              [0],
              [0, 1],
              [0, 2],
              [0, 3],
              [0, 4],
              [0, 5],
              [0, 6],
              [0, 7],
              [1],
              [1, 2],
              [1, 3],
              [1, 4],
              [1, 5],
              [1, 6],
              [1, 7],
              [2],
              [2, 3],
              [2, 4],
              [2, 5],
              [2, 6],
              [2, 7],
              [3],
              [3, 4],
              [3, 5],
              [3, 6],
              [3, 7],
              [4],
              [4, 5],
              [4, 6],
              [4, 7],
              [5],
              [5, 6],
              [5, 7],
              [6],
              [6, 7],
              [7],
          ],
      ),
  )
  def test_expected_alt_allele_indices(
      self, num_alternate_bases, expected_indices
  ):
    self.assertEqual(
        postprocess_variants.expected_alt_allele_indices(num_alternate_bases),
        expected_indices,
    )

  @flagsaver.flagsaver
  def test_catches_bad_argv(self):
    # Define valid flags to ensure raise occurs due to argv issues.
    FLAGS.infile = make_golden_dataset(False)
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.outfile = test_utils.test_tmpfile('nonempty_outfile.vcf')
    with (
        mock.patch.object(logging, 'error') as mock_logging,
        mock.patch.object(sys, 'exit') as mock_exit,
    ):
      postprocess_variants.main(['postprocess_variants.py', 'extra_arg'])
    mock_logging.assert_called_once_with(
        'Command line parsing failure: postprocess_variants does not accept '
        'positional arguments but some are present on the command line: '
        "\"['postprocess_variants.py', 'extra_arg']\"."
    )
    mock_exit.assert_called_once_with(errno.ENOENT)

  @flagsaver.flagsaver
  def test_catches_bad_flags(self):
    FLAGS.infile = make_golden_dataset(False)
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.outfile = 'nonempty_outfile.vcf'
    FLAGS.nonvariant_site_tfrecord_path = testdata.GOLDEN_POSTPROCESS_GVCF_INPUT
    # This is the bad flag.
    FLAGS.gvcf_outfile = ''
    with (
        mock.patch.object(logging, 'error') as mock_logging,
        mock.patch.object(sys, 'exit') as mock_exit,
    ):
      postprocess_variants.main(['postprocess_variants.py'])
    mock_logging.assert_called_once_with(
        'gVCF creation requires both nonvariant_site_tfrecord_path and '
        'gvcf_outfile flags to be set.'
    )
    mock_exit.assert_called_once_with(errno.ENOENT)

  @parameterized.parameters(
      dict(
          call=_create_call_variants_output(
              indices=[0],
              probabilities=[0.02, 0.98, 0],
              variant=_create_variant_with_alleles(ref='CA', alts=['C']),
          ),
          expected_probabilities=[1.0, 0, 0],
      ),
      dict(
          call=_create_call_variants_output(
              indices=[0],
              probabilities=[0.98, 0.02, 0],
              variant=_create_variant_with_alleles(ref='CA', alts=['C']),
          ),
          expected_probabilities=[1.0, 0, 0],
      ),
      dict(
          call=_create_call_variants_output(
              indices=[0],
              probabilities=[0.2, 0.5, 0.3],
              variant=_create_variant_with_alleles(ref='CA', alts=['C']),
          ),
          expected_probabilities=[0.4, 0, 0.6],
      ),
      dict(
          call=_create_call_variants_output(
              indices=[0],
              probabilities=[0.0, 1.0, 0.0],
              variant=_create_variant_with_alleles(ref='CA', alts=['C']),
          ),
          expected_probabilities=[0, 0, 0],
      ),
      dict(
          call=_create_call_variants_output(
              indices=[0, 1],
              probabilities=[0.02, 0.03, 0.45, 0.07, 0.3, 0.13],
              variant=_create_variant_with_alleles(ref='CA', alts=['C', 'CAA']),
          ),
          expected_probabilities=[0.033, 0, 0.75, 0, 0, 0.216],
      ),
  )
  def test_correct_nonautosome_probabilities(
      self, call, expected_probabilities
  ):
    self.assertSequenceAlmostEqual(
        expected_probabilities,
        postprocess_variants.correct_nonautosome_probabilities(
            call.genotype_probabilities, call.variant
        ),
        places=2,
    )

  def test_stitch_phase_sets(self):
    v1 = test_utils.make_variant(
        chrom='chr1', start=100, end=101, alleles=['C', 'T'], gt=[0, 1]
    )
    v1.calls[0].is_phased = True
    struct_utils.set_string_field(v1.info, 'PS_CONTIG', '0-0')
    struct_utils.set_bool_field(v1.info, 'FIRST_VARIANT_IN_BLOCK', True)
    struct_utils.set_number_field(v1.info, 'ALT_PS', [1, 2])

    v2 = test_utils.make_variant(
        chrom='chr1', start=200, end=201, alleles=['C', 'T'], gt=[0, 1]
    )
    v2.calls[0].is_phased = True
    struct_utils.set_string_field(v2.info, 'PS_CONTIG', '0-1')
    struct_utils.set_number_field(v2.info, 'ALT_PS', [1, 2])

    input_tfrecord = self.create_tempfile('stitch.in.tfrecord').full_path
    output_tfrecord = self.create_tempfile('stitch.out.tfrecord').full_path
    switches_file = self.create_tempfile(
        'switches.tsv', content='0\t0\t0\n0\t1\t1\n'
    ).full_path

    tfrecord.write_tfrecords([v1, v2], input_tfrecord, compression_type='NONE')
    postprocess_variants.stitch_phase_sets(
        tfrecord_paths=[input_tfrecord],
        switches_output_path=switches_file,
        output_tfrecord_paths=[output_tfrecord],
    )

    stitched = list(
        tfrecord.read_tfrecords(
            output_tfrecord,
            proto=variants_pb2.Variant,
            compression_type='NONE',
        )
    )
    self.assertLen(stitched, 2)
    self.assertEqual(list(stitched[0].calls[0].genotype), [0, 1])
    self.assertEqual(list(stitched[1].calls[0].genotype), [1, 0])


class MergeVcfAndGvcfTest(parameterized.TestCase):

  # TODO use itertools.permutations to improve the test.
  def test_sort_grouped_variants(self):
    group = [
        _create_call_variants_output(
            indices=[0, 1],
            probabilities=[0.98, 0.02, 0],
            variant=_create_variant_with_alleles(ref='CA', alts=['C', 'CAA']),
        ),
        _create_call_variants_output(
            indices=[1],
            probabilities=[0.995, 0.005, 0],
            variant=_create_variant_with_alleles(ref='CA', alts=['C', 'CAA']),
        ),
        _create_call_variants_output(
            indices=[0],
            probabilities=[0.95, 0.05, 0],
            variant=_create_variant_with_alleles(ref='CA', alts=['C', 'CAA']),
        ),
    ]
    output = postprocess_variants._sort_grouped_variants(group)
    # In sorted output, 1st has indices=[0].
    self.assertEqual(output[0], group[2])
    self.assertEqual(output[0].alt_allele_indices.indices, [0])
    # In sorted output, 2nd has indices=[0, 1].
    self.assertEqual(output[1], group[0])
    self.assertEqual(output[1].alt_allele_indices.indices, [0, 1])
    # In sorted output, 3rd has indices=[1].
    self.assertEqual(output[2], group[1])
    self.assertEqual(output[2].alt_allele_indices.indices, [1])

  @flagsaver.flagsaver
  def test_apply_flags_for_postprocessing(self):
    # Prepare a dummy checkpoint_json file
    checkpoint_json_path = test_utils.test_tmpfile('model.example_info.json')
    with tf.io.gfile.GFile(checkpoint_json_path, 'w') as f:
      json.dump({'flags_for_postprocessing': {'multiallelic_mode': 'min'}}, f)

    FLAGS.checkpoint_json = checkpoint_json_path
    # Set a default value for multiallelic_mode to be different from JSON
    FLAGS.multiallelic_mode = 'product'

    # Create a mock for FLAGS to simulate application
    # We use the actual FLAGS object but verify it changes
    postprocess_variants.apply_flags_for_postprocessing(FLAGS)

    self.assertEqual(FLAGS.multiallelic_mode, 'min')

  @flagsaver.flagsaver
  def test_apply_flags_for_postprocessing_overridden(self):
    # Prepare a dummy checkpoint_json file
    checkpoint_json_path = test_utils.test_tmpfile('model.example_info.json')
    with tf.io.gfile.GFile(checkpoint_json_path, 'w') as f:
      json.dump({'flags_for_postprocessing': {'multiallelic_mode': 'min'}}, f)

    FLAGS.checkpoint_json = checkpoint_json_path
    # Explicitly set the flag on command line (simulated by marking as present)
    FLAGS.multiallelic_mode = 'product'

    # We need to simulate that the flag was present on command line.
    # absl flags doesn't make it easy to forcefully set 'present'
    # without parsing argv.
    # So we will verify the logic by checking if it logs a warning,
    # but since we can't easily mock 'present' status of a real Flag object
    # without deeper hacking, we might rely on the fact that if we set it
    # via FLAGS.flag = value it might not count as 'present' in some versions,
    # OR we just test that it DOES NOT update if we can simulate presence.

    # Actually, apply_flags_for_postprocessing checks `flag.present`.
    # Let's try to manually set it for this test if possible, or skip this
    # specific override check if too complex for integration test.
    # However, strict behavior verification is important.

    # Let's use a fresh FlagValues object for more control if possible,
    # OR just trust the logic we verified in the isolated test (which we are
    # deleting). Replicating the isolated test logic:

    flag_values = flags.FlagValues()
    flags.DEFINE_string(
        'multiallelic_mode', 'product', 'help', flag_values=flag_values
    )
    flags.DEFINE_string(
        'checkpoint_json', checkpoint_json_path, 'help', flag_values=flag_values
    )

    # Simulate command line presence
    flag_values['multiallelic_mode'].present = 1
    flag_values.mark_as_parsed()

    postprocess_variants.apply_flags_for_postprocessing(flag_values)

    # parameters should NOT change because it was present
    self.assertEqual(flag_values.multiallelic_mode, 'product')


class RescueFilterTest(parameterized.TestCase):
  """Tests for the RESCUED filter logic in postprocess_variants."""

  def _make_variant_with_somatic_info(
      self,
      ref='A',
      alts=None,
      filter_field=None,
      vaf=None,
      nad=None,
      is_tandem_dup=False,
      is_near_tandem_dup=False,
      genotype=None,
  ):
    """Creates a Variant with somatic FORMAT fields set.

    Args:
      ref: str. Reference bases.
      alts: list of str. Alternate bases.
      filter_field: str or list of str. Filter field value(s).
      vaf: list of float. Tumor VAF values (one per alt allele).
      nad: list of int. Normal allelic depths (ref + alts).
      is_tandem_dup: bool. If True, set IS_TANDEM_DUP info field.
      is_near_tandem_dup: bool. If True, set IS_NEAR_TANDEM_DUP info field.
      genotype: list of int. Genotype values (e.g. [0, 1] for het).

    Returns:
      A Variant proto with the specified fields set.
    """
    if alts is None:
      alts = ['AT']
    if filter_field is None:
      filter_field = dv_vcf_constants.DEEP_VARIANT_REF_FILTER
    if isinstance(filter_field, str):
      filter_field = [filter_field]

    variant = variants_pb2.Variant(
        reference_name='chr1',
        start=100,
        end=100 + len(ref),
        reference_bases=ref,
        alternate_bases=alts,
        filter=filter_field,
        calls=[variants_pb2.VariantCall(call_set_name='TUMOR')],
    )
    call = variant.calls[0]
    if genotype is not None:
      call.genotype[:] = genotype
    if vaf is not None:
      struct_utils.set_number_field(call.info, 'VAF', vaf)
    if nad is not None:
      variantcall_utils.set_nad(call, nad)
    if is_tandem_dup:
      struct_utils.set_bool_field(variant.info, 'IS_TANDEM_DUP', True)
    if is_near_tandem_dup:
      struct_utils.set_bool_field(variant.info, 'IS_NEAR_TANDEM_DUP', True)
    return variant

  def test_rescue_tandem_dup_insertion(self):
    """RefCall + IS_TANDEM_DUP + high VAF + NAD=0 -> RESCUED."""
    variant = self._make_variant_with_somatic_info(
        ref='A',
        alts=['ATCGATCG'],
        filter_field=dv_vcf_constants.DEEP_VARIANT_REF_FILTER,
        vaf=[0.3],
        nad=[20, 0],
        is_tandem_dup=True,
    )
    postprocess_variants.maybe_rescue_missed_calls(variant, min_vaf=0.1)
    self.assertEqual(variant.filter, [dv_vcf_constants.DEEP_VARIANT_RESCUED])

  def test_rescue_germline_tandem_dup(self):
    """GERMLINE + IS_TANDEM_DUP + high VAF + NAD=0 -> GERMLINE;RESCUED."""
    variant = self._make_variant_with_somatic_info(
        ref='A',
        alts=['ATCGATCG'],
        filter_field=dv_vcf_constants.DEEP_VARIANT_GERMLINE,
        vaf=[0.3],
        nad=[20, 0],
        is_tandem_dup=True,
    )
    postprocess_variants.maybe_rescue_missed_calls(variant, min_vaf=0.1)
    self.assertEqual(
        variant.filter,
        [
            dv_vcf_constants.DEEP_VARIANT_GERMLINE,
            dv_vcf_constants.DEEP_VARIANT_RESCUED,
        ],
    )

  def test_no_rescue_insertion_without_tandem_dup_label(self):
    """RefCall insertion without IS_TANDEM_DUP -> stays RefCall."""
    variant = self._make_variant_with_somatic_info(
        ref='A',
        alts=['ATCGATCG'],
        filter_field=dv_vcf_constants.DEEP_VARIANT_REF_FILTER,
        vaf=[0.3],
        nad=[20, 0],
        is_tandem_dup=False,
    )
    postprocess_variants.maybe_rescue_missed_calls(variant, min_vaf=0.1)
    self.assertEqual(variant.filter, [dv_vcf_constants.DEEP_VARIANT_REF_FILTER])

  def test_no_rescue_germline_with_nad(self):
    """GERMLINE + IS_TANDEM_DUP + NAD>0 -> stays GERMLINE (true germline)."""
    variant = self._make_variant_with_somatic_info(
        ref='A',
        alts=['ATCGATCG'],
        filter_field=dv_vcf_constants.DEEP_VARIANT_GERMLINE,
        vaf=[0.3],
        nad=[20, 5],
        is_tandem_dup=True,
    )
    postprocess_variants.maybe_rescue_missed_calls(variant, min_vaf=0.1)
    self.assertEqual(variant.filter, [dv_vcf_constants.DEEP_VARIANT_GERMLINE])

  def test_no_rescue_low_vaf(self):
    """RefCall + IS_TANDEM_DUP + low tumor VAF -> stays RefCall."""
    variant = self._make_variant_with_somatic_info(
        ref='A',
        alts=['ATCGATCG'],
        filter_field=dv_vcf_constants.DEEP_VARIANT_REF_FILTER,
        vaf=[0.05],
        nad=[20, 0],
        is_tandem_dup=True,
    )
    postprocess_variants.maybe_rescue_missed_calls(variant, min_vaf=0.1)
    self.assertEqual(variant.filter, [dv_vcf_constants.DEEP_VARIANT_REF_FILTER])

  def test_rescue_pass_tandem_dup(self):
    """PASS + IS_TANDEM_DUP + high VAF + NAD=0 -> RESCUED.

    A variant may initially be called PASS by the model but still benefit
    from rescue labeling because WriteSomatic in vcf_writer.cc can
    overwrite heterozygous PASS variants to GERMLINE. Rescuing them
    ensures they survive that downstream override.
    """
    variant = self._make_variant_with_somatic_info(
        ref='A',
        alts=['ATCGATCG'],
        filter_field=dv_vcf_constants.DEEP_VARIANT_PASS,
        vaf=[0.3],
        nad=[20, 0],
        is_tandem_dup=True,
    )
    postprocess_variants.maybe_rescue_missed_calls(variant, min_vaf=0.1)
    self.assertEqual(variant.filter, [dv_vcf_constants.DEEP_VARIANT_RESCUED])

  def test_rescue_lowqual_tandem_dup(self):
    """LowQual + IS_TANDEM_DUP + high VAF + NAD=0 -> RESCUED."""
    variant = self._make_variant_with_somatic_info(
        ref='A',
        alts=['ATCGATCG'],
        filter_field=dv_vcf_constants.DEEP_VARIANT_QUAL_FILTER,
        vaf=[0.3],
        nad=[20, 0],
        is_tandem_dup=True,
    )
    postprocess_variants.maybe_rescue_missed_calls(variant, min_vaf=0.1)
    self.assertEqual(variant.filter, [dv_vcf_constants.DEEP_VARIANT_RESCUED])

  def test_rescue_nocall_tandem_dup(self):
    """NoCall + IS_TANDEM_DUP + high VAF + NAD=0 -> RESCUED."""
    variant = self._make_variant_with_somatic_info(
        ref='A',
        alts=['ATCGATCG'],
        filter_field=dv_vcf_constants.DEEP_VARIANT_NO_CALL,
        vaf=[0.3],
        nad=[20, 0],
        is_tandem_dup=True,
    )
    postprocess_variants.maybe_rescue_missed_calls(variant, min_vaf=0.1)
    self.assertEqual(variant.filter, [dv_vcf_constants.DEEP_VARIANT_RESCUED])

  def test_rescue_near_tandem_dup_insertion(self):
    """NoCall + IS_NEAR_TANDEM_DUP + high VAF + NAD=0 -> RESCUED."""
    # A 12bp insertion (> 10bp) labeled as a near-tandem dup.
    variant = self._make_variant_with_somatic_info(
        ref='A',
        alts=['ATCGATCGATCGA'],
        filter_field=dv_vcf_constants.DEEP_VARIANT_NO_CALL,
        vaf=[0.3],
        nad=[20, 0],
        is_near_tandem_dup=True,
    )
    postprocess_variants.maybe_rescue_missed_calls(variant, min_vaf=0.1)
    self.assertEqual(variant.filter, [dv_vcf_constants.DEEP_VARIANT_RESCUED])

  def test_no_rescue_near_tandem_dup_short_insertion(self):
    """IS_NEAR_TANDEM_DUP but insertion <= 10bp -> no rescue."""
    # A 7bp insertion is too short for near-tandem dup rescue (needs > 10bp).
    variant = self._make_variant_with_somatic_info(
        ref='A',
        alts=['ATCGATCG'],
        filter_field=dv_vcf_constants.DEEP_VARIANT_REF_FILTER,
        vaf=[0.3],
        nad=[20, 0],
        is_near_tandem_dup=True,
    )
    postprocess_variants.maybe_rescue_missed_calls(variant, min_vaf=0.1)
    self.assertEqual(variant.filter, [dv_vcf_constants.DEEP_VARIANT_REF_FILTER])

  def test_rescue_het_pass_tandem_dup_gets_germline_rescued(self):
    """Heterozygous PASS + IS_TANDEM_DUP -> GERMLINE;RESCUED.

    WriteSomatic in vcf_writer.cc overrides heterozygous PASS to GERMLINE.
    Since rescue runs before WriteSomatic, we must proactively detect these
    would-be-GERMLINE variants and tag them as GERMLINE;RESCUED.
    """
    variant = self._make_variant_with_somatic_info(
        ref='A',
        alts=['ATCGATCG'],
        filter_field=dv_vcf_constants.DEEP_VARIANT_PASS,
        vaf=[0.3],
        nad=[20, 0],
        is_tandem_dup=True,
        genotype=[0, 1],
    )
    postprocess_variants.maybe_rescue_missed_calls(variant, min_vaf=0.1)
    self.assertEqual(
        variant.filter,
        [
            dv_vcf_constants.DEEP_VARIANT_GERMLINE,
            dv_vcf_constants.DEEP_VARIANT_RESCUED,
        ],
    )

  def test_no_rescue_snp_even_with_tandem_dup_label(self):
    """SNP with IS_TANDEM_DUP=True -> no rescue (multi-allelic guard)."""
    # In practice, make_examples labels IS_TANDEM_DUP per-variant, so a
    # multi-allelic candidate with a tandem dup insertion alt can leak the
    # label to a sibling SNP alt. The insertion length check in
    # maybe_rescue_missed_calls correctly blocks rescue for non-insertion alts.
    variant = self._make_variant_with_somatic_info(
        ref='A',
        alts=['T'],
        filter_field=dv_vcf_constants.DEEP_VARIANT_REF_FILTER,
        vaf=[0.3],
        nad=[20, 0],
        is_tandem_dup=True,
    )
    postprocess_variants.maybe_rescue_missed_calls(variant, min_vaf=0.1)
    # SNP is not an insertion >= 5bp, so it's not rescued despite the label.
    self.assertEqual(variant.filter, [dv_vcf_constants.DEEP_VARIANT_REF_FILTER])

  def test_no_rescue_deletion_with_tandem_dup_label(self):
    """Deletion with IS_TANDEM_DUP=True -> no rescue (multi-allelic guard).

    This tests the case where a multi-allelic candidate had a tandem dup
    insertion alt that caused IS_TANDEM_DUP to be set, but postprocess_variants
    resolved to the deletion alt. The insertion length check blocks rescue.
    """
    variant = self._make_variant_with_somatic_info(
        ref='AACACACACACACAC',
        alts=['A'],
        filter_field=dv_vcf_constants.DEEP_VARIANT_REF_FILTER,
        vaf=[0.4],
        nad=[15, 0],
        is_tandem_dup=True,
    )
    postprocess_variants.maybe_rescue_missed_calls(variant, min_vaf=0.1)
    self.assertEqual(variant.filter, [dv_vcf_constants.DEEP_VARIANT_REF_FILTER])

  def test_no_rescue_short_insertion_with_tandem_dup_label(self):
    """Short insertion (< 5bp) with IS_TANDEM_DUP=True -> no rescue.

    Guards against multi-allelic candidates where a sibling >= 5bp alt was
    the actual tandem dup but this 3bp insertion is the resolved alt.
    """
    variant = self._make_variant_with_somatic_info(
        ref='A',
        alts=['ATCG'],
        filter_field=dv_vcf_constants.DEEP_VARIANT_REF_FILTER,
        vaf=[0.3],
        nad=[20, 0],
        is_tandem_dup=True,
    )
    postprocess_variants.maybe_rescue_missed_calls(variant, min_vaf=0.1)
    self.assertEqual(variant.filter, [dv_vcf_constants.DEEP_VARIANT_REF_FILTER])

  def test_no_rescue_disabled(self):
    """rescued_min_vaf=0 -> no rescue even with IS_TANDEM_DUP."""
    variant = self._make_variant_with_somatic_info(
        ref='A',
        alts=['ATCGATCG'],
        filter_field=dv_vcf_constants.DEEP_VARIANT_REF_FILTER,
        vaf=[0.3],
        nad=[20, 0],
        is_tandem_dup=True,
    )
    postprocess_variants.maybe_rescue_missed_calls(variant, min_vaf=0.0)
    self.assertEqual(variant.filter, [dv_vcf_constants.DEEP_VARIANT_REF_FILTER])

  def test_rescue_no_nad_field(self):
    """RefCall + IS_TANDEM_DUP + high VAF + no NAD field -> RESCUED.

    When NAD is not populated (e.g., tumor-only mode), we should still
    rescue since there's no evidence of normal alt support.
    """
    variant = self._make_variant_with_somatic_info(
        ref='A',
        alts=['ATCGATCG'],
        filter_field=dv_vcf_constants.DEEP_VARIANT_REF_FILTER,
        vaf=[0.3],
        nad=None,
        is_tandem_dup=True,
    )
    postprocess_variants.maybe_rescue_missed_calls(variant, min_vaf=0.1)
    self.assertEqual(variant.filter, [dv_vcf_constants.DEEP_VARIANT_RESCUED])

  def test_rescue_with_higher_threshold(self):
    """Test with rescued_min_vaf=0.3 (more conservative)."""
    # VAF=0.25 is below 0.3 threshold, should NOT rescue.
    variant_low = self._make_variant_with_somatic_info(
        ref='A',
        alts=['ATCGATCG'],
        filter_field=dv_vcf_constants.DEEP_VARIANT_REF_FILTER,
        vaf=[0.25],
        nad=[20, 0],
        is_tandem_dup=True,
    )
    postprocess_variants.maybe_rescue_missed_calls(variant_low, min_vaf=0.3)
    self.assertEqual(
        variant_low.filter, [dv_vcf_constants.DEEP_VARIANT_REF_FILTER]
    )

    # VAF=0.35 is above 0.3 threshold, should rescue.
    variant_high = self._make_variant_with_somatic_info(
        ref='A',
        alts=['ATCGATCG'],
        filter_field=dv_vcf_constants.DEEP_VARIANT_REF_FILTER,
        vaf=[0.35],
        nad=[20, 0],
        is_tandem_dup=True,
    )
    postprocess_variants.maybe_rescue_missed_calls(variant_high, min_vaf=0.3)
    self.assertEqual(
        variant_high.filter, [dv_vcf_constants.DEEP_VARIANT_RESCUED]
    )

  def test_add_rescue_filter_generator(self):
    """Test that add_rescue_filter works as a generator wrapper."""
    # First variant: insertion >= 5bp with IS_TANDEM_DUP -> should be rescued.
    v1 = self._make_variant_with_somatic_info(
        ref='A',
        alts=['ATCGATCG'],
        filter_field=dv_vcf_constants.DEEP_VARIANT_REF_FILTER,
        vaf=[0.5],
        nad=[20, 0],
        is_tandem_dup=True,
    )
    # Second variant: SNP PASS -> unchanged (fails insertion length check).
    v2 = self._make_variant_with_somatic_info(
        ref='A',
        alts=['T'],
        filter_field=dv_vcf_constants.DEEP_VARIANT_PASS,
        vaf=[0.5],
        nad=[20, 0],
    )
    # Third variant: insertion RefCall but no IS_TANDEM_DUP -> not rescued.
    v3 = self._make_variant_with_somatic_info(
        ref='A',
        alts=['ATCG'],
        filter_field=dv_vcf_constants.DEEP_VARIANT_REF_FILTER,
        vaf=[0.5],
        nad=[20, 0],
        is_tandem_dup=False,
    )
    results = list(
        postprocess_variants.add_rescue_filter(iter([v1, v2, v3]), 0.1)
    )
    self.assertLen(results, 3)
    # First variant (tandem dup insertion RefCall) should be rescued.
    self.assertEqual(results[0].filter, [dv_vcf_constants.DEEP_VARIANT_RESCUED])
    # Second variant (SNP PASS) should be unchanged.
    self.assertEqual(results[1].filter, [dv_vcf_constants.DEEP_VARIANT_PASS])
    # Third variant (insertion without tandem dup label) stays RefCall.
    self.assertEqual(
        results[2].filter, [dv_vcf_constants.DEEP_VARIANT_REF_FILTER]
    )


class PonFilterTest(parameterized.TestCase):

  def setUp(self):
    super().setUp()
    self.pon_reader = vcf.VcfReader(
        testdata.deepvariant_testdata('input/cohort-chr20_100k.vcf.gz')
    )

  @parameterized.named_parameters(
      dict(
          testcase_name='variant_in_pon',
          chrom='chr20',
          start=60069,
          alleles=['G', 'A'],
          expected=True,
      ),
      dict(
          testcase_name='different_alt_at_pon_site',
          chrom='chr20',
          start=60069,
          alleles=['G', 'T'],
          expected=False,
      ),
      dict(
          testcase_name='site_not_in_pon',
          chrom='chr20',
          start=60000,
          alleles=['A', 'C'],
          expected=False,
      ),
  )
  def test_should_filter(self, chrom, start, alleles, expected):
    variant = test_utils.make_variant(chrom=chrom, start=start, alleles=alleles)
    self.assertEqual(
        postprocess_variants.should_filter(variant, self.pon_reader), expected
    )

  def test_get_vcf_contigs(self):
    contigs = postprocess_variants.get_vcf_contigs(self.pon_reader)
    self.assertIn('chr20', contigs)
    self.assertNotIn('decoy_contig_not_in_pon', contigs)

  def test_get_vcf_contigs_raises_on_empty_header(self):
    empty_reader = vcf.InMemoryVcfReader([], header=variants_pb2.VcfHeader())
    with self.assertRaisesRegex(ValueError, 'no ##contig lines'):
      postprocess_variants.get_vcf_contigs(empty_reader)

  def test_should_filter_without_pon(self):
    variant = test_utils.make_variant(chrom='chr20', start=60069)
    self.assertFalse(postprocess_variants.should_filter(variant, None))

  def test_add_pon_filter_keeps_calls_on_contigs_missing_from_pon(self):
    in_pon = test_utils.make_variant(
        chrom='chr20',
        start=60069,
        alleles=['G', 'A'],
        filters=[dv_vcf_constants.DEEP_VARIANT_PASS],
    )
    on_decoy_1 = test_utils.make_variant(
        chrom='decoy_contig_not_in_pon',
        start=100,
        alleles=['A', 'C'],
        filters=[dv_vcf_constants.DEEP_VARIANT_PASS],
    )
    on_decoy_2 = test_utils.make_variant(
        chrom='decoy_contig_not_in_pon',
        start=200,
        alleles=['G', 'T'],
        filters=[dv_vcf_constants.DEEP_VARIANT_PASS],
    )
    with mock.patch.object(
        postprocess_variants.logging, 'warning'
    ) as mock_warning:
      filtered = list(
          postprocess_variants.add_pon_filter(
              iter([in_pon, on_decoy_1, on_decoy_2]), self.pon_reader
          )
      )
    self.assertEqual(
        [list(v.filter) for v in filtered],
        [
            [dv_vcf_constants.DEEP_VARIANT_PON],
            [dv_vcf_constants.DEEP_VARIANT_PASS],
            [dv_vcf_constants.DEEP_VARIANT_PASS],
        ],
    )
    mock_warning.assert_called_once_with(
        'Contig %s is not in the PON VCF; calls on it are not PON filtered.',
        'decoy_contig_not_in_pon',
    )

  @flagsaver.flagsaver
  def test_main_raises_when_pon_and_ref_share_no_contigs(self):
    raw_vcf = test_utils.test_tmpfile('disjoint_pon.vcf')
    gz_vcf = raw_vcf + '.gz'
    with open(raw_vcf, 'w', encoding='utf-8') as f:
      f.write(
          '##fileformat=VCFv4.2\n'
          '##contig=<ID=chr1,length=100000>\n'
          '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
          'chr1\t100\t.\tA\tG\t.\t.\t.\n'
      )
    pysam.tabix_compress(raw_vcf, gz_vcf, force=True)
    pysam.tabix_index(gz_vcf, preset='vcf', force=True)

    FLAGS.infile = testdata.GOLDEN_POSTPROCESS_INPUT
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.outfile = test_utils.test_tmpfile('disjoint_out.vcf.gz')
    FLAGS.process_somatic = True
    FLAGS.pon_filtering = gz_vcf
    FLAGS.cpus = 0
    with self.assertRaisesRegex(
        ValueError, 'None of the contigs in --pon_filtering are in --ref'
    ):
      postprocess_variants.main(['postprocess_variants.py'])

  def test_should_filter_respects_pon_min_af_on_cohort_vcf(self):
    # In cohort-chr20_100k.vcf.gz:
    #   chr20:60070 G>A (start=60069) has AF=0.0002
    #   chr20:60149 C>T (start=60148) has AF=0.000599
    low_af_var = test_utils.make_variant(
        chrom='chr20', start=60069, alleles=['G', 'A']
    )
    high_af_var = test_utils.make_variant(
        chrom='chr20', start=60148, alleles=['C', 'T']
    )
    self.assertTrue(
        postprocess_variants.should_filter(
            low_af_var, self.pon_reader, pon_min_af=1e-4
        )
    )
    self.assertFalse(
        postprocess_variants.should_filter(
            low_af_var, self.pon_reader, pon_min_af=5e-4
        )
    )
    self.assertTrue(
        postprocess_variants.should_filter(
            high_af_var, self.pon_reader, pon_min_af=5e-4
        )
    )

  def test_pon_min_af_handles_sites_only_and_float32_boundary(self):
    raw_vcf = test_utils.test_tmpfile('custom_pon.vcf')
    gz_vcf = raw_vcf + '.gz'
    with open(raw_vcf, 'w', encoding='utf-8') as f:
      f.write(
          '##fileformat=VCFv4.2\n'
          '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">\n'
          '##contig=<ID=chr1,length=100000>\n'
          '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
          'chr1\t100\t.\tA\tG\t.\t.\t.\n'
          'chr1\t200\t.\tC\tT\t.\t.\tAF=0.0001\n'
          'chr1\t300\t.\tG\tA\t.\t.\tAF=9.9e-05\n'
          'chr1\t400\t.\tT\tC\t.\t.\tAF=1e-05\n'
      )
    pysam.tabix_compress(raw_vcf, gz_vcf, force=True)
    pysam.tabix_index(gz_vcf, preset='vcf', force=True)
    reader = vcf.VcfReader(gz_vcf)

    sites_only_var = test_utils.make_variant(
        chrom='chr1',
        start=99,
        alleles=['A', 'G'],
        filters=[dv_vcf_constants.DEEP_VARIANT_PASS],
    )
    exact_1e4_var = test_utils.make_variant(
        chrom='chr1',
        start=199,
        alleles=['C', 'T'],
        filters=[dv_vcf_constants.DEEP_VARIANT_PASS],
    )
    below_1e4_var = test_utils.make_variant(
        chrom='chr1',
        start=299,
        alleles=['G', 'A'],
        filters=[dv_vcf_constants.DEEP_VARIANT_PASS],
    )
    exact_1e5_var = test_utils.make_variant(
        chrom='chr1',
        start=399,
        alleles=['T', 'C'],
        filters=[dv_vcf_constants.DEEP_VARIANT_PASS],
    )

    # At default pon_min_af=1e-4: sites-only and exact 1e-4 are filtered;
    # 9.9e-5 and 1e-5 stay PASS.
    filtered_1e4 = list(
        postprocess_variants.add_pon_filter(
            iter([
                copy.deepcopy(sites_only_var),
                copy.deepcopy(exact_1e4_var),
                copy.deepcopy(below_1e4_var),
                copy.deepcopy(exact_1e5_var),
            ]),
            reader,
            pon_min_af=1e-4,
        )
    )
    self.assertEqual(
        [list(v.filter) for v in filtered_1e4],
        [
            [dv_vcf_constants.DEEP_VARIANT_PON],
            [dv_vcf_constants.DEEP_VARIANT_PON],
            [dv_vcf_constants.DEEP_VARIANT_PASS],
            [dv_vcf_constants.DEEP_VARIANT_PASS],
        ],
    )

    # At pon_min_af=1e-5: all four (including exact float32 1e-5) are filtered.
    filtered_1e5 = list(
        postprocess_variants.add_pon_filter(
            iter([
                copy.deepcopy(sites_only_var),
                copy.deepcopy(exact_1e4_var),
                copy.deepcopy(below_1e4_var),
                copy.deepcopy(exact_1e5_var),
            ]),
            reader,
            pon_min_af=1e-5,
        )
    )
    self.assertEqual(
        [list(v.filter) for v in filtered_1e5],
        [[dv_vcf_constants.DEEP_VARIANT_PON]] * 4,
    )

    # Sites-only records are filtered even at pon_min_af=0.05.
    self.assertTrue(
        postprocess_variants.should_filter(
            sites_only_var, reader, pon_min_af=0.05
        )
    )


if __name__ == '__main__':
  absltest.main()
