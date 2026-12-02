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
import gzip
import json
import os
import struct
import tempfile
from unittest import mock

from absl import flags
from absl.testing import absltest
from absl.testing import flagsaver
from absl.testing import parameterized
import numpy as np

from deepvariant import dv_constants
from deepvariant import dv_vcf_constants
from deepvariant import make_examples
from deepvariant import make_examples_core
from deepvariant import testdata
from deepvariant.gbz_base import gbz_base_reader
from deepvariant.labeler import haplotype_labeler_v2
from deepvariant.protos import deepvariant_pb2
from deepvariant.protos import realigner_pb2
from deepvariant.python import deep_variant_call_struct
from deepvariant.small_model import make_small_model_examples
from deepvariant.small_model import small_model_json
from third_party.nucleus.io import fasta
from third_party.nucleus.io.python import range_struct
from third_party.nucleus.io.python import read_struct
from third_party.nucleus.io.python import variant_struct
from third_party.nucleus.protos import reads_pb2
from third_party.nucleus.protos import reference_pb2
from third_party.nucleus.testing import test_utils
from third_party.nucleus.util import errors
from third_party.nucleus.util import ranges

_old_make_read = test_utils.make_read


class MakeReadWrapper:

  def __call__(self, *args, **kwargs):
    return read_struct.ReadStructFromProto(_old_make_read(*args, **kwargs))

  @property
  def counter(self):
    return _old_make_read.counter

  @counter.setter
  def counter(self, value):
    _old_make_read.counter = value


test_utils.make_read = MakeReadWrapper()


FLAGS = flags.FLAGS


def setUpModule():
  testdata.init()


def _make_contigs(specs):
  """Makes ContigInfo protos from specs.

  Args:
    specs: A list of 2- or 3-tuples. All tuples should be of the same length. If
      2-element, these should be the name and length in basepairs of each
      contig, and their pos_in_fasta will be set to their index in the list. If
      the 3-element, the tuple should contain name, length, and pos_in_fasta.

  Returns:
    A list of ContigInfo protos, one for each spec in specs.
  """
  if specs and len(specs[0]) == 3:
    return [
        reference_pb2.ContigInfo(name=name, n_bases=length, pos_in_fasta=i)
        for name, length, i in specs
    ]
  else:
    return [
        reference_pb2.ContigInfo(name=name, n_bases=length, pos_in_fasta=i)
        for i, (name, length) in enumerate(specs)
    ]


def _from_literals_list(literals, contig_map=None):
  """Makes a list of Range objects from literals."""
  return ranges.parse_literals(literals, contig_map)


def _from_literals(literals, contig_map=None):
  """Makes a RangeSet of intervals from literals."""
  return ranges.RangeSet.from_regions(literals, contig_map)


class MakeExamplesCoreUnitTest(parameterized.TestCase):

  def test_accumulate_make_examples_stats(self):
    target = deepvariant_pb2.MakeExamplesStats(
        num_examples=1,
        num_snps=2,
        num_indels=3,
        num_class_0=4,
        num_class_1=5,
        num_class_2=6,
        num_denovo=7,
        num_nondenovo=8,
    )
    source = deepvariant_pb2.MakeExamplesStats(
        num_examples=10,
        num_snps=20,
        num_indels=30,
        num_class_0=40,
        num_class_1=50,
        num_class_2=60,
        num_denovo=70,
        num_nondenovo=80,
    )
    make_examples_core._accumulate_make_examples_stats(target, source)
    self.assertEqual(target.num_examples, 11)
    self.assertEqual(target.num_snps, 22)
    self.assertEqual(target.num_indels, 33)
    self.assertEqual(target.num_class_0, 44)
    self.assertEqual(target.num_class_1, 55)
    self.assertEqual(target.num_class_2, 66)
    self.assertEqual(target.num_denovo, 77)
    self.assertEqual(target.num_nondenovo, 88)

  def test_reservoir_sample_reads_skips_intron_only_reads(self):
    """Reads that cross the region only through an intron are not sampled."""
    region = ranges.parse_literal('chr1:101-200')
    exonic_read_1 = test_utils.make_read(
        'A' * 100, start=100, cigar='100M', quals=[30] * 100, name='exonic_1'
    )
    exonic_read_2 = test_utils.make_read(
        'A' * 100,
        start=50,
        cigar='50M50N50M',
        quals=[30] * 100,
        name='exonic_2',
    )
    intron_only_read = test_utils.make_read(
        'A' * 20,
        start=50,
        cigar='10M200N10M',
        quals=[30] * 20,
        name='intron_only',
    )
    # exonic_2 has 50 bases in the region (its 50N does not count), so with
    # max_bases_to_cover=80 there is still room for exonic_1.
    reads = [intron_only_read] * 10 + [exonic_read_2, exonic_read_1]
    for max_bases_to_cover in (0, 80):
      sampled = make_examples_core.reservoir_sample_reads(
          iter(reads),
          k=2,
          region=region,
          max_bases_to_cover=max_bases_to_cover,
          random_generator=np.random.RandomState(42),
      )
      self.assertEqual(
          [r.fragment_name for r in sampled], ['exonic_2', 'exonic_1']
      )

  def test_reservoir_sample_reads_intron_only_reads_do_not_change_sampling(
      self,
  ):
    """Skipped intron-only reads do not change which exonic reads are sampled."""
    region = ranges.parse_literal('chr1:101-200')
    exonic = [
        test_utils.make_read(
            'A' * 100,
            start=100,
            cigar='100M',
            quals=[30] * 100,
            name=f'exonic_{i}',
        )
        for i in range(10)
    ]
    intron_only = test_utils.make_read(
        'A' * 20,
        start=50,
        cigar='10M200N10M',
        quals=[30] * 20,
        name='intron_only',
    )
    mixed = []
    for e in exonic:
      mixed.extend([intron_only, e])
    for max_bases_to_cover in (0, 300):
      expected = make_examples_core.reservoir_sample_reads(
          iter(exonic),
          k=3,
          region=region,
          max_bases_to_cover=max_bases_to_cover,
          random_generator=np.random.RandomState(42),
      )
      actual = make_examples_core.reservoir_sample_reads(
          iter(mixed),
          k=3,
          region=region,
          max_bases_to_cover=max_bases_to_cover,
          random_generator=np.random.RandomState(42),
      )
      self.assertEqual(
          [r.fragment_name for r in actual],
          [r.fragment_name for r in expected],
      )

  @parameterized.parameters(
      # Test default options (no extra stats printed)
      dict(
          options_dict=dict(
              output_phase_info=False,
              skip_pileup_image_generation=True,
              write_small_model_examples=False,
              call_small_model_examples=False,
              filter_low_vaf_candidates=False,
          ),
          expected_substrings=[
              'Summary stats:',
              '10 candidate variants found',
          ],
          unexpected_substrings=[
              'variants phased',
              'CNN examples written',
              'small model examples written',
              'small model examples called',
              'candidates filtered due to low VAF',
          ],
      ),
      # Test output_phase_info
      dict(
          options_dict=dict(
              output_phase_info=True,
              skip_pileup_image_generation=True,
              write_small_model_examples=False,
              call_small_model_examples=False,
              filter_low_vaf_candidates=False,
          ),
          expected_substrings=[
              '10 candidate variants found',
              '5 candidate variants phased',
          ],
          unexpected_substrings=[
              'CNN examples written',
          ],
      ),
      # Test skip_pileup_image_generation=False
      dict(
          options_dict=dict(
              output_phase_info=False,
              skip_pileup_image_generation=False,
              write_small_model_examples=False,
              call_small_model_examples=False,
              filter_low_vaf_candidates=False,
          ),
          expected_substrings=[
              '10 candidate variants found',
              '20 CNN examples written',
          ],
          unexpected_substrings=[
              'variants phased',
          ],
      ),
      # Test write_small_model_examples
      dict(
          options_dict=dict(
              output_phase_info=False,
              skip_pileup_image_generation=True,
              write_small_model_examples=True,
              call_small_model_examples=False,
              filter_low_vaf_candidates=False,
          ),
          expected_substrings=[
              '10 candidate variants found',
              '30 small model examples written',
          ],
          unexpected_substrings=[],
      ),
      # Test call_small_model_examples
      dict(
          options_dict=dict(
              output_phase_info=False,
              skip_pileup_image_generation=True,
              write_small_model_examples=False,
              call_small_model_examples=True,
              filter_low_vaf_candidates=False,
          ),
          expected_substrings=[
              '10 candidate variants found',
              '40 small model examples called',
          ],
          unexpected_substrings=[],
      ),
      # Test filter_low_vaf_candidates
      dict(
          options_dict=dict(
              output_phase_info=False,
              skip_pileup_image_generation=True,
              write_small_model_examples=False,
              call_small_model_examples=False,
              filter_low_vaf_candidates=True,
          ),
          expected_substrings=[
              '10 candidate variants found',
              '2 candidates filtered due to low VAF',
          ],
          unexpected_substrings=[],
      ),
  )
  @mock.patch(
      'deepvariant.make_examples_core.logging.info'
  )
  def test_log_summary_stats(
      self,
      mock_logging_info,
      options_dict,
      expected_substrings,
      unexpected_substrings,
  ):
    options = deepvariant_pb2.MakeExamplesOptions(**options_dict)
    candidate_metrics = deepvariant_pb2.CandidateMetrics(
        n_candidates=10,
        n_phased_candidates=5,
        n_filtered_low_vaf=2,
    )
    cnn_stats = deepvariant_pb2.MakeExamplesStats(num_examples=20)
    small_model_stats = deepvariant_pb2.MakeExamplesStats(
        num_examples=30, num_small_model_calls=40
    )

    make_examples_core.log_summary_stats(
        options,
        candidate_metrics,
        cnn_stats,
        small_model_stats,
    )

    mock_logging_info.assert_called_once()
    logged_message = mock_logging_info.call_args[0][2]

    for substring in expected_substrings:
      self.assertIn(substring, logged_message)
    for substring in unexpected_substrings:
      self.assertNotIn(substring, logged_message)

  def test_read_write_run_info(self):
    def _read_lines(path):
      with open(path) as fin:
        return list(fin.readlines())

    golden_actual = make_examples_core.read_make_examples_run_info(
        testdata.GOLDEN_MAKE_EXAMPLES_RUN_INFO
    )
    # We don't really want to inject too much knowledge about the golden right
    # here, so we only use a minimal test that (a) the run_info_filename is
    # a non-empty string and (b) the number of candidates sites in the labeling
    # metrics field is greater than 0. Any reasonable golden output will have at
    # least one candidate variant, and the reader should have filled in the
    # value.
    self.assertNotEmpty(golden_actual.options.run_info_filename)
    self.assertEqual(
        golden_actual.labeling_metrics.n_candidate_variant_sites,
        testdata.N_GOLDEN_TRAINING_EXAMPLES,
    )

    # Check that reading + writing the data produces the same lines:
    tmp_output = test_utils.test_tmpfile('written_run_info.pbtxt')
    make_examples_core.write_make_examples_run_info(golden_actual, tmp_output)
    self.assertEqual(
        _read_lines(testdata.GOLDEN_MAKE_EXAMPLES_RUN_INFO),
        _read_lines(tmp_output),
    )

  @parameterized.parameters(
      dict(
          flag_value='CALLING',
          expected=deepvariant_pb2.MakeExamplesOptions.CALLING,
      ),
      dict(
          flag_value='TRAINING',
          expected=deepvariant_pb2.MakeExamplesOptions.TRAINING,
      ),
      dict(
          flag_value='CANDIDATE_SWEEP',
          expected=deepvariant_pb2.MakeExamplesOptions.CANDIDATE_SWEEP,
      ),
  )
  def test_parse_proto_enum_flag(self, flag_value, expected):
    enum_pb2 = deepvariant_pb2.MakeExamplesOptions.Mode
    self.assertEqual(
        make_examples_core.parse_proto_enum_flag(enum_pb2, flag_value), expected
    )

  def test_parse_proto_enum_flag_error_handling(self):
    with self.assertRaisesRegex(
        ValueError,
        (
            'Unknown enum option "foo". Allowed options are'
            ' CALLING,CANDIDATE_SWEEP,TRAINING'
        ),
    ):
      make_examples_core.parse_proto_enum_flag(
          deepvariant_pb2.MakeExamplesOptions.Mode, 'foo'
      )

  @flagsaver.flagsaver
  def test_apply_flags_for_calling_with_empty_example_info_file(self):
    example_info_file = self.create_tempfile(
        file_path='model.example_info.json', content='{}'
    )
    FLAGS.mode = 'calling'
    FLAGS.checkpoint = example_info_file.full_path

    with self.assertLogs() as logs:
      make_examples_core.apply_flags_for_calling(FLAGS)

    self.assertEqual(
        logs.records[0].message,
        'model.example_info filename: %s' % example_info_file.full_path,
    )

  @flagsaver.flagsaver
  def test_apply_flags_for_calling_with_examples_info_flag(self):
    example_info_file = self.create_tempfile(
        file_path='model.example_info.json',
        content='{"flags_for_calling": {"pileup_image_height": 100}}',
    )
    FLAGS.mode = 'calling'
    FLAGS.checkpoint = example_info_file.full_path

    make_examples_core.apply_flags_for_calling(FLAGS)

    self.assertEqual(FLAGS.pileup_image_height, 100)

  @flagsaver.flagsaver
  def test_apply_flags_for_calling_with_non_existing_flag(self):
    example_info_file = self.create_tempfile(
        file_path='model.example_info.json',
        content='{"flags_for_calling": {"foo": "bar"}}',
    )
    FLAGS.mode = 'calling'
    FLAGS.checkpoint = example_info_file.full_path

    with self.assertRaises(SystemExit) as se:
      make_examples_core.apply_flags_for_calling(FLAGS)

    self.assertEqual(se.exception.code, 1)

  @flagsaver.flagsaver
  def test_apply_flags_for_calling_with_command_line_flag(self):
    example_info_file = self.create_tempfile(
        file_path='model.example_info.json',
        content='{"flags_for_calling": {"pileup_image_height": "100"}}',
    )
    FLAGS.mode = 'calling'
    FLAGS.checkpoint = example_info_file.full_path
    FLAGS.pileup_image_height = 200
    FLAGS['pileup_image_height'].present = True

    make_examples_core.apply_flags_for_calling(FLAGS)

    self.assertEqual(FLAGS.pileup_image_height, 200)

  @flagsaver.flagsaver
  def test_apply_flags_for_calling_partition_flags_both_set(self):
    FLAGS.mode = 'calling'
    FLAGS.partition_size = 1000
    FLAGS['partition_size'].present = True
    FLAGS.max_reads_per_partition = 200
    FLAGS['max_reads_per_partition'].present = True
    # This should not raise an error.
    make_examples_core.apply_flags_for_calling(FLAGS)

  @flagsaver.flagsaver
  def test_apply_flags_for_calling_partition_flags_neither_set(self):
    FLAGS.mode = 'calling'
    # This should not raise an error.
    make_examples_core.apply_flags_for_calling(FLAGS)

  @flagsaver.flagsaver
  def test_apply_flags_for_calling_partition_flags_only_partition_size(self):
    FLAGS.mode = 'calling'
    FLAGS.partition_size = 1000
    FLAGS['partition_size'].present = True
    with self.assertRaisesRegex(
        ValueError,
        'Both --partition_size and --max_reads_per_partition must be set '
        'together, or not at all.',
    ):
      make_examples_core.apply_flags_for_calling(FLAGS)

  @flagsaver.flagsaver
  def test_apply_flags_for_calling_partition_flags_only_max_reads(self):
    FLAGS.mode = 'calling'
    FLAGS.max_reads_per_partition = 200
    FLAGS['max_reads_per_partition'].present = True
    with self.assertRaisesRegex(
        ValueError,
        'Both --partition_size and --max_reads_per_partition must be set '
        'together, or not at all.',
    ):
      make_examples_core.apply_flags_for_calling(FLAGS)

  @flagsaver.flagsaver
  def test_apply_flags_for_calling_checkpoint_json_without_checkpoint(self):
    """Tests that --checkpoint_json works standalone without --checkpoint."""
    example_info_file = self.create_tempfile(
        file_path='model.example_info.json',
        content='{"flags_for_calling": {"pileup_image_height": 100}}',
    )
    FLAGS.mode = 'calling'
    FLAGS.checkpoint_json = example_info_file.full_path
    # checkpoint is not set.

    make_examples_core.apply_flags_for_calling(FLAGS)

    self.assertEqual(FLAGS.pileup_image_height, 100)

  @flagsaver.flagsaver
  def test_apply_flags_for_calling_checkpoint_json_file_not_found(self):
    """Tests error when --checkpoint_json points to a non-existent file."""
    FLAGS.mode = 'calling'
    FLAGS.checkpoint_json = '/tmp/nonexistent/model.example_info.json'
    # checkpoint is not set.

    with self.assertRaisesRegex(ValueError, 'does not exist'):
      make_examples_core.apply_flags_for_calling(FLAGS)

  def test_no_example_info_json_path_with_saved_model(self):
    with self.assertRaises(ValueError):
      make_examples_core.get_model_example_info_json_path('')

  def test_example_info_json_path_with_json_arg(self):
    model_example_info_json_path = (
        make_examples_core.get_model_example_info_json_path(
            'ignored', 'expected_json_file'
        )
    )
    self.assertEqual(model_example_info_json_path, 'expected_json_file')

  def test_old_example_info_json_path_with_saved_model(self):
    example_info_file = self.create_tempfile(file_path='example_info.json')
    checkpoint = example_info_file.full_path
    with self.assertLogs() as logs:
      model_example_info_json_path = (
          make_examples_core.get_model_example_info_json_path(checkpoint)
      )
    self.assertEqual(model_example_info_json_path, example_info_file.full_path)
    self.assertEqual(
        logs.records[0].message,
        'model.example_info.json not found in %s. Fallback to an'
        ' example_info.json file in the same directory.' % checkpoint,
    )

  def test_model_example_info_json_path_with_saved_model(self):
    example_info_file = self.create_tempfile(
        file_path='model.example_info.json'
    )
    checkpoint = example_info_file.full_path
    model_example_info_json_path = (
        make_examples_core.get_model_example_info_json_path(checkpoint)
    )
    self.assertEqual(model_example_info_json_path, example_info_file.full_path)

  def test_extract_sample_name_from_reads_single_sample(self):
    test_header = reads_pb2.SamHeader(
        read_groups=[reads_pb2.ReadGroup(sample_id='sample_name')]
    )
    self.assertEqual(
        make_examples_core.extract_sample_name_from_sam_header(test_header),
        'sample_name',
    )

  @parameterized.parameters(
      # No samples could be found in the reads.
      dict(samples=[], expected_sample_name=dv_constants.DEFAULT_SAMPLE_NAME),
      # Check that we detect an empty sample name and use default instead.
      dict(samples=[''], expected_sample_name=dv_constants.DEFAULT_SAMPLE_NAME),
      # We have more than one sample in the reads.
      dict(samples=['sample1', 'sample2'], expected_sample_name='sample1'),
  )
  def test_extract_sample_name_from_reads_uses_default_when_necessary(
      self, samples, expected_sample_name
  ):
    test_header = reads_pb2.SamHeader(
        read_groups=[
            reads_pb2.ReadGroup(sample_id=sample) for sample in samples
        ]
    )
    self.assertEqual(
        expected_sample_name,
        make_examples_core.extract_sample_name_from_sam_header(test_header),
    )

  def test_assign_sample_name_with_flag(self):
    self.assertEqual(
        make_examples_core.assign_sample_name(
            sample_name_flag='custom_name',
            reads_filenames=testdata.CHR20_BAM,
        ),
        'custom_name',
    )

  def test_assign_sample_name_from_reads_filename(self):
    self.assertEqual(
        make_examples_core.assign_sample_name(
            sample_name_flag='',
            reads_filenames=testdata.CHR20_BAM,
        ),
        'NA12878',
    )

  def test_assign_sample_name_empty(self):
    self.assertEqual(
        make_examples_core.assign_sample_name(
            sample_name_flag='',
            reads_filenames='',
        ),
        make_examples_core._UNKNOWN_SAMPLE,
    )

  @flagsaver.flagsaver
  def test_confident_regions(self):
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.reads = testdata.CHR20_BAM
    FLAGS.truth_variants = testdata.TRUTH_VARIANTS_VCF
    FLAGS.confident_regions = testdata.CONFIDENT_REGIONS_BED
    FLAGS.mode = 'training'
    FLAGS.examples = ''
    FLAGS.channel_list = ','.join(dv_constants.PILEUP_DEFAULT_CHANNELS)

    options = make_examples.default_options(add_flags=True)
    confident_regions = make_examples_core.read_confident_regions(options)

    # Our expected intervals, inlined from CONFIDENT_REGIONS_BED.
    expected = _from_literals_list([
        'chr20:10000847-10002407',
        'chr20:10002521-10004171',
        'chr20:10004274-10004964',
        'chr20:10004995-10006386',
        'chr20:10006410-10007800',
        'chr20:10007825-10008018',
        'chr20:10008044-10008079',
        'chr20:10008101-10008707',
        'chr20:10008809-10008897',
        'chr20:10009003-10009791',
        'chr20:10009934-10010531',
    ])
    # Our confident regions should be exactly those found in the BED file.
    self.assertCountEqual(expected, list(confident_regions))

  @flagsaver.flagsaver
  def test_invalid_examples_filename_extension(self):
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.reads = testdata.CHR20_BAM
    FLAGS.truth_variants = testdata.TRUTH_VARIANTS_VCF
    FLAGS.confident_regions = testdata.CONFIDENT_REGIONS_BED
    FLAGS.mode = 'training'
    FLAGS.examples = 'out.invalid_extension'
    FLAGS.channel_list = ','.join(dv_constants.PILEUP_DEFAULT_CHANNELS)

    options = make_examples.default_options(add_flags=True)
    with self.assertRaisesRegex(
        ValueError, 'Unsupported file extension: out.invalid_extension'
    ):
      make_examples_core.OutputsWriter(options)

  @flagsaver.flagsaver
  def test_gvcf_output_enabled_is_false_without_gvcf_flag(self):
    FLAGS.mode = 'training'
    FLAGS.gvcf = ''
    FLAGS.reads = ''
    FLAGS.ref = ''
    FLAGS.examples = ''
    FLAGS.channel_list = ','.join(dv_constants.PILEUP_DEFAULT_CHANNELS)
    options = make_examples.default_options(add_flags=True)
    self.assertFalse(make_examples_core.gvcf_output_enabled(options))

  @flagsaver.flagsaver
  def test_gvcf_output_enabled_is_true_with_gvcf_flag(self):
    FLAGS.mode = 'training'
    FLAGS.gvcf = '/tmp/foo.vcf'
    FLAGS.reads = ''
    FLAGS.ref = ''
    FLAGS.examples = ''
    FLAGS.channel_list = ','.join(dv_constants.PILEUP_DEFAULT_CHANNELS)
    options = make_examples.default_options(add_flags=True)
    self.assertTrue(make_examples_core.gvcf_output_enabled(options))

  @flagsaver.flagsaver
  def test_phase_reads_without_track_ref_reads_error(self):
    FLAGS.mode = 'training'
    FLAGS.gvcf = '/tmp/foo.vcf'
    FLAGS.reads = ''
    FLAGS.ref = ''
    FLAGS.examples = ''
    FLAGS.channel_list = ','.join(dv_constants.PILEUP_DEFAULT_CHANNELS)
    FLAGS.track_ref_reads = False
    FLAGS.phase_reads = True
    with self.assertRaisesRegex(
        errors.CommandLineError,
        '--track_ref_reads must be set to True when --phase_reads is set.',
    ):
      make_examples.default_options(add_flags=True)

  def test_validate_ref_contig_coverage(self):
    ref_contigs = _make_contigs([('1', 100), ('2', 100)])

    # Fully covered reference contigs don't trigger an error.
    for threshold in [0.5, 0.9, 1.0]:
      self.assertIsNone(
          make_examples_core.validate_reference_contig_coverage(
              ref_contigs, ref_contigs, threshold
          )
      )

    # No common contigs always blows up.
    for threshold in [0.0, 0.1, 0.5, 0.9, 1.0]:
      with self.assertRaisesRegex(ValueError, 'span 200'):
        make_examples_core.validate_reference_contig_coverage(
            ref_contigs, [], threshold
        )

    # Dropping either contig brings up below our 0.9 threshold.
    with self.assertRaisesRegex(ValueError, 'span 200'):
      make_examples_core.validate_reference_contig_coverage(
          ref_contigs, _make_contigs([('1', 100)]), 0.9
      )

    with self.assertRaisesRegex(ValueError, 'span 200'):
      make_examples_core.validate_reference_contig_coverage(
          ref_contigs, _make_contigs([('2', 100)]), 0.9
      )

    # Our actual overlap is 50%, so check that we raise when appropriate.
    with self.assertRaisesRegex(ValueError, 'span 200'):
      make_examples_core.validate_reference_contig_coverage(
          ref_contigs, _make_contigs([('2', 100)]), 0.6
      )
    self.assertIsNone(
        make_examples_core.validate_reference_contig_coverage(
            ref_contigs, _make_contigs([('2', 100)]), 0.4
        )
    )

  @parameterized.parameters(
      # all intervals are shared.
      ([[('chrM', 10)], [('chrM', 10)]], [('chrM', 10)]),
      # No common intervals.
      ([[('chrM', 10)], [('chr1', 10)]], []),
      # The names are the same but sizes are different, so not common.
      ([[('chrM', 10)], [('chrM', 20)]], []),
      # One common interval and one not.
      (
          [[('chrM', 10), ('chr1', 20)], [('chrM', 10), ('chr2', 30)]],
          [('chrM', 10)],
      ),
      # Check that the order doesn't matter.
      (
          [[('chr1', 20), ('chrM', 10)], [('chrM', 10), ('chr2', 30)]],
          [('chrM', 10, 1)],
      ),
      # Three-way merges.
      (
          [
              [('chr1', 20), ('chrM', 10)],
              [('chrM', 10), ('chr2', 30)],
              [('chr2', 30), ('chr3', 30)],
          ],
          [],
      ),
  )
  def test_common_contigs(self, contigs_list, expected):
    self.assertEqual(
        _make_contigs(expected),
        make_examples_core.common_contigs(
            [_make_contigs(contigs) for contigs in contigs_list]
        ),
    )

  @parameterized.named_parameters(
      # calling_regions = contigs & calling_regions.
      # Note that _from_literals() decreases start coordinate of an interval
      # by 1. But, candidate positions are given in real coordinates.
      dict(
          testcase_name='one_interval',
          regions=['1:1-10'],
          candidate_positions=[2, 4, 5, make_examples_core.END_OF_REGION],
          max_size=2,
          expected=['1:1-5', '1:6-10'],
      ),  # One interval 2 partitions.
      dict(
          testcase_name='two_intervals',
          regions=['1:1-10', '1:15-20'],
          candidate_positions=[
              2,
              4,
              5,
              make_examples_core.END_OF_REGION,
              16,
              19,
              make_examples_core.END_OF_REGION,
          ],
          max_size=2,
          expected=['1:1-5', '1:6-10', '1:15-20'],
      ),  # 2 intervals.
      dict(
          testcase_name='two_intervals_different_contigs',
          regions=['1:1-10', '2:1-20'],
          candidate_positions=[
              2,
              4,
              5,
              make_examples_core.END_OF_REGION,
              2,
              3,
              12,
              make_examples_core.END_OF_REGION,
          ],
          max_size=2,
          expected=['1:1-5', '1:6-10', '2:1-4', '2:5-20'],
      ),  # 2 intervals, different contigs.
      dict(
          testcase_name='candidate_far_apart',
          regions=['1:1-1000200'],
          candidate_positions=[3, 5, 7, make_examples_core.END_OF_REGION],
          max_size=2,
          expected=['1:1-6', '1:7-1000006', '1:1000007-1000200'],
      ),
  )  # Distance between candidates > max partition
  def test_partition_by_candidates(
      self, regions, candidate_positions, max_size, expected
  ):
    partitioned = make_examples_core.partition_by_candidates(
        regions=_from_literals(regions),
        candidate_positions=candidate_positions,
        max_size=max_size,
    )
    expected = _from_literals_list(expected)
    print(partitioned)
    self.assertCountEqual(expected, partitioned)

  @parameterized.named_parameters(
      dict(
          testcase_name='simple',
          position_arrays=[
              np.array([
                  1,
                  2,
                  3,
                  make_examples_core.END_OF_PARTITION,
                  7,
                  8,
                  9,
                  make_examples_core.END_OF_PARTITION,
                  make_examples_core.END_OF_REGION,
              ]),
              np.array([4, 5, 6, make_examples_core.END_OF_PARTITION]),
          ],
          expected=[
              1,
              2,
              3,
              4,
              5,
              6,
              7,
              8,
              9,
              make_examples_core.END_OF_REGION,
          ],
          check_failure=False,
      ),
      dict(
          testcase_name='one_partition_in_each_shard',
          position_arrays=[
              np.array([1, 3, 7, make_examples_core.END_OF_PARTITION]),
              np.array([
                  9,
                  11,
                  make_examples_core.END_OF_PARTITION,
                  make_examples_core.END_OF_REGION,
              ]),
          ],
          expected=[1, 3, 7, 9, 11, make_examples_core.END_OF_REGION],
          check_failure=False,
      ),
      dict(
          testcase_name='one_shard',
          position_arrays=[
              np.array([
                  1,
                  2,
                  3,
                  4,
                  7,
                  make_examples_core.END_OF_PARTITION,
                  make_examples_core.END_OF_REGION,
              ])
          ],
          expected=[1, 2, 3, 4, 7, make_examples_core.END_OF_REGION],
          check_failure=False,
      ),
      dict(
          testcase_name='empty_shard',
          position_arrays=[
              np.array([
                  1,
                  2,
                  3,
                  4,
                  7,
                  make_examples_core.END_OF_PARTITION,
                  make_examples_core.END_OF_REGION,
              ]),
              np.array([]),
          ],
          expected=[1, 2, 3, 4, 7, make_examples_core.END_OF_REGION],
          check_failure=False,
      ),
      dict(
          testcase_name='unordered_input',
          position_arrays=[
              np.array([1, 7, 3, make_examples_core.END_OF_PARTITION]),
              np.array([
                  4,
                  5,
                  make_examples_core.END_OF_PARTITION,
                  make_examples_core.END_OF_REGION,
              ]),
          ],
          expected=None,
          check_failure=True,
      ),
      dict(
          testcase_name='unordered_input_2',
          position_arrays=[
              np.array([1, 3, 7, make_examples_core.END_OF_PARTITION]),
              np.array([
                  4,
                  5,
                  make_examples_core.END_OF_PARTITION,
                  make_examples_core.END_OF_REGION,
              ]),
          ],
          expected=None,
          check_failure=True,
      ),
  )
  def test_merge_ranges_from_files_sequential(
      self, position_arrays, expected, check_failure
  ):
    if check_failure:
      with self.assertRaises(AssertionError):
        make_examples_core.merge_ranges_from_files_sequential(position_arrays)
    else:
      self.assertSequenceEqual(
          list(expected),
          make_examples_core.merge_ranges_from_files_sequential(
              position_arrays
          ),
      )

  @parameterized.parameters(
      # Note that these tests aren't so comprehensive as we are trusting that
      # the intersection code logic itself is good and well-tested elsewhere.
      # Here we are focusing on some basic tests and handling of missing
      # calling_region and confident_region data.
      (['1:1-10'], ['1:1-10']),
      (['1:1-100'], ['1:1-100']),
      (['1:50-150'], ['1:50-100']),
      (None, ['1:1-100', '2:1-200']),
      (['1:20-50'], ['1:20-50']),
      # Chr3 isn't part of our contigs; make sure we tolerate it.
      (['1:20-30', '1:40-60', '3:10-50'], ['1:20-30', '1:40-60']),
      # Check that we handle overlapping calling or confident regions.
      (['1:25-30', '1:20-40'], ['1:20-40']),
  )
  def test_regions_to_process(self, calling_regions, expected):
    contigs = _make_contigs([('1', 100), ('2', 200)])
    self.assertCountEqual(
        _from_literals_list(expected),
        make_examples_core.regions_to_process(
            contigs, 1000, calling_regions=_from_literals(calling_regions)
        ),
    )

  @parameterized.parameters(
      (
          50,
          None,
          [
              '1:1-50',
              '1:51-100',
              '2:1-50',
              '2:51-76',
              '3:1-50',
              '3:51-100',
              '3:101-121',
          ],
      ),
      (120, None, ['1:1-100', '2:1-76', '3:1-120', '3:121']),
      (500, None, ['1:1-100', '2:1-76', '3:1-121']),
      (10, ['1:1-20', '1:30-35'], ['1:1-10', '1:11-20', '1:30-35']),
      (8, ['1:1-20', '1:30-35'], ['1:1-8', '1:9-16', '1:17-20', '1:30-35']),
  )
  def test_regions_to_process_partition(
      self, max_size, calling_regions, expected
  ):
    contigs = _make_contigs([('1', 100), ('2', 76), ('3', 121)])
    self.assertCountEqual(
        _from_literals_list(expected),
        make_examples_core.regions_to_process(
            contigs, max_size, calling_regions=_from_literals(calling_regions)
        ),
    )

  @parameterized.parameters(
      dict(
          ref_reader=fasta.InMemoryFastaReader([('chr1', 0, 'GATACA')]),
          expected=[],
          min_region_len=3,
      ),
      dict(
          ref_reader=fasta.InMemoryFastaReader([('chr1', 0, 'NNNGATACA')]),
          expected=[ranges.make_range('chr1', 0, 3)],
          min_region_len=3,
      ),
      dict(
          ref_reader=fasta.InMemoryFastaReader([('chr1', 0, 'GATACANNN')]),
          expected=[ranges.make_range('chr1', 6, 9)],
          min_region_len=3,
      ),
      dict(
          ref_reader=fasta.InMemoryFastaReader([('chr1', 0, 'GATACANNNTTT')]),
          expected=[ranges.make_range('chr1', 6, 9)],
          min_region_len=3,
      ),
      dict(
          ref_reader=fasta.InMemoryFastaReader(
              [('chr1', 0, 'GATACANNNAAAAANNN')]
          ),
          expected=[
              ranges.make_range('chr1', 6, 9),
              ranges.make_range('chr1', 14, 17),
          ],
          min_region_len=3,
      ),
  )
  def test_find_ref_n_regions(self, ref_reader, expected, min_region_len):
    self.assertCountEqual(
        expected,
        make_examples_core.find_ref_n_regions(ref_reader, min_region_len),
    )

  def test_regions_to_process_sorted_within_contig(self):
    # These regions are out of order but within a single contig.
    contigs = _make_contigs([('z', 100)])
    in_regions = _from_literals(['z:15', 'z:20', 'z:6', 'z:25-30', 'z:3-4'])
    sorted_regions = _from_literals_list(
        ['z:3-4', 'z:6', 'z:15', 'z:20', 'z:25-30']
    )
    actual_regions = list(
        make_examples_core.regions_to_process(
            contigs, 100, calling_regions=in_regions
        )
    )
    # The assertEqual here is checking the order is exactly what we expect.
    self.assertEqual(sorted_regions, actual_regions)

  def test_regions_to_process_sorted_contigs(self):
    # These contig names are out of order lexicographically.
    contigs = _make_contigs([('z', 100), ('a', 100), ('n', 100)])
    in_regions = _from_literals(['a:10', 'n:1', 'z:20', 'z:5'])
    sorted_regions = _from_literals_list(['z:5', 'z:20', 'a:10', 'n:1'])
    actual_regions = list(
        make_examples_core.regions_to_process(
            contigs, 100, calling_regions=in_regions
        )
    )
    # The assertEqual here is checking the order is exactly what we expect.
    self.assertEqual(sorted_regions, actual_regions)

  @parameterized.parameters([2, 3, 4, 5, 50])
  def test_regions_to_process_sharding(self, num_shards):
    """Makes sure we deterministically split up regions."""

    def get_regions(task_id, num_shards):
      return make_examples_core.regions_to_process(
          contigs=_make_contigs([('z', 100), ('a', 100), ('n', 100)]),
          partition_size=5,
          task_id=task_id,
          num_shards=num_shards,
      )

    # Check that the regions are the same unsharded vs. sharded.
    unsharded_regions = get_regions(0, 0)
    sharded_regions = []
    for task_id in range(num_shards):
      task_regions = get_regions(task_id, num_shards)
      sharded_regions.extend(task_regions)
    self.assertCountEqual(unsharded_regions, sharded_regions)

  @parameterized.parameters(
      # Providing one of task id and num_shards but not the other is bad.
      (None, 0),
      (None, 2),
      (2, None),
      (0, None),
      # Negative values are illegal.
      (-1, 2),
      (0, -2),
      # task_id >= num_shards is bad.
      (2, 2),
      (3, 2),
  )
  def test_regions_to_process_fails_with_bad_shard_args(self, task, num_shards):
    with self.assertRaises(ValueError):
      make_examples_core.regions_to_process(
          contigs=_make_contigs([('z', 100), ('a', 100), ('n', 100)]),
          partition_size=10,
          task_id=task,
          num_shards=num_shards,
      )

  @parameterized.parameters(
      # Fetch all positions
      (['chr20:1-20000000'], 221),
      # Fetch subset of positions
      (['chr20:1-10003021'], 20),
  )
  def test_fetch_vcf_positions(self, calling_regions, expected_count):
    contigs = _make_contigs([('chr20', 20000000)])
    calling_regions = _from_literals(calling_regions)
    variant_positions = make_examples_core.fetch_vcf_positions(
        [testdata.TRUTH_VARIANTS_VCF], contigs, calling_regions
    )
    self.assertLen(variant_positions, expected_count)

  @parameterized.parameters(
      # One variant in region.
      (['x:100-200'], ['x:150-151'], [0]),
      # Different chromosomes.
      (['x:100-200'], ['y:150-151'], []),
      # A variant at the beginning of a region.
      (['x:100-200', 'x:201-300'], ['x:100-101'], [0]),
      (['x:1-10', 'x:11-20', 'x:21-30'], ['x:11-12'], [1]),
      # A variant before all the regions.
      (['x:11-20', 'x:20-30'], ['x:1-2'], []),
      # A variant after all the regions.
      (['x:1-10', 'x:11-20', 'x:21-30'], ['x:40-50'], []),
      # Multiple variants in the same region.
      (
          ['x:11-20', 'x:21-30'],
          ['x:1-2', 'x:25-26', 'x:25-26', 'x:26-27', 'x:40-50'],
          [1],
      ),
      # A variant spanning multiple regions belongs where it starts.
      (
          ['x:1-10', 'x:11-20', 'x:21-30', 'x:31-40', 'x:41-50', 'x:51-60'],
          ['x:15-66'],
          [1],
      ),
  )
  def test_filter_regions_by_vcf(
      self, region_literals, variant_literals, regions_to_keep
  ):
    regions = [ranges.parse_literal(l) for l in region_literals]
    variant_positions = [ranges.parse_literal(l) for l in variant_literals]
    output = make_examples_core.filter_regions_by_vcf(
        regions, variant_positions
    )
    list_output = list(output)
    list_expected = [regions[i] for i in regions_to_keep]
    self.assertEqual(list_output, list_expected)

  @parameterized.parameters(
      dict(
          ref_names=['1', '2', '3'],
          sam_names=['1', '2', '3'],
          vcf_names=None,
          names_to_exclude=[],
          min_coverage_fraction=1.0,
          expected_names=['1', '2', '3'],
      ),
      dict(
          ref_names=['1', '2', '3'],
          sam_names=['1', '2'],
          vcf_names=None,
          names_to_exclude=[],
          min_coverage_fraction=0.66,
          expected_names=['1', '2'],
      ),
      dict(
          ref_names=['1', '2', '3'],
          sam_names=['1', '2'],
          vcf_names=['1', '3'],
          names_to_exclude=[],
          min_coverage_fraction=0.33,
          expected_names=['1'],
      ),
      dict(
          ref_names=['1', '2', '3', '4', '5'],
          sam_names=['1', '2', '3'],
          vcf_names=None,
          names_to_exclude=['4', '5'],
          min_coverage_fraction=1.0,
          expected_names=['1', '2', '3'],
      ),
  )
  def test_ensure_consistent_contigs(
      self,
      ref_names,
      sam_names,
      vcf_names,
      names_to_exclude,
      min_coverage_fraction,
      expected_names,
  ):
    ref_contigs = _make_contigs([(name, 100) for name in ref_names])
    sam_contigs = _make_contigs([(name, 100) for name in sam_names])
    if vcf_names is not None:
      vcf_contigs = _make_contigs([(name, 100) for name in vcf_names])
    else:
      vcf_contigs = None
    actual = make_examples_core._ensure_consistent_contigs(
        ref_contigs,
        sam_contigs,
        vcf_contigs,
        names_to_exclude,
        min_coverage_fraction,
    )
    self.assertEqual([a.name for a in actual], expected_names)

  @parameterized.parameters(
      dict(
          ref_names=['1', '2', '3'],
          sam_names=['1', '2'],
          vcf_names=None,
          names_to_exclude=[],
          min_coverage_fraction=0.67,
      ),
      dict(
          ref_names=['1', '2', '3'],
          sam_names=['1', '2'],
          vcf_names=['1', '3'],
          names_to_exclude=[],
          min_coverage_fraction=0.34,
      ),
  )
  def test_ensure_inconsistent_contigs(
      self,
      ref_names,
      sam_names,
      vcf_names,
      names_to_exclude,
      min_coverage_fraction,
  ):
    ref_contigs = _make_contigs([(name, 100) for name in ref_names])
    sam_contigs = _make_contigs([(name, 100) for name in sam_names])
    if vcf_names is not None:
      vcf_contigs = _make_contigs([(name, 100) for name in vcf_names])
    else:
      vcf_contigs = None
    with self.assertRaisesRegex(ValueError, 'Reference contigs span'):
      make_examples_core._ensure_consistent_contigs(
          ref_contigs,
          sam_contigs,
          vcf_contigs,
          names_to_exclude,
          min_coverage_fraction,
      )

  @flagsaver.flagsaver
  def test_regions_and_exclude_regions_flags(self):
    FLAGS.mode = 'calling'
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.reads = testdata.CHR20_BAM
    FLAGS.regions = 'chr20:10,000,000-11,000,000'
    FLAGS.examples = 'examples.tfrecord'
    FLAGS.channel_list = ','.join(dv_constants.PILEUP_DEFAULT_CHANNELS)
    FLAGS.exclude_regions = 'chr20:10,010,000-10,100,000'

    options = make_examples.default_options(add_flags=True)
    _, regions_from_options = (
        make_examples_core.processing_regions_from_options(options)
    )
    self.assertCountEqual(
        list(ranges.RangeSet(regions_from_options)),
        _from_literals_list(
            ['chr20:10,000,000-10,009,999', 'chr20:10,100,001-11,000,000']
        ),
    )

  @flagsaver.flagsaver
  def test_mixed_exclude_regions_flags(self):
    FLAGS.mode = 'calling'
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.reads = testdata.CHR20_BAM
    FLAGS.examples = 'examples.tfrecord'
    FLAGS.channel_list = ','.join(dv_constants.PILEUP_DEFAULT_CHANNELS)
    # NOTE: This is equivalent as when we write "chr20:10,010,001-10,100,000"
    bed_path = test_utils.test_tmpfile(
        'test_mixed_exclude_regions_flags.bed',
        contents='\t'.join(['chr20', '20010000', '20100000']) + '\n',
    )
    FLAGS.exclude_regions = (
        # The following is equivalent as:
        # 'chr20:10,010,001-10,100,000 chr20:20,010,001-20,100,000'
        'chr20:10,010,001-10,100,000 '
        + bed_path
    )
    options = make_examples.default_options(add_flags=True)
    _, regions_from_options = (
        make_examples_core.processing_regions_from_options(options)
    )
    self.assertCountEqual(
        list(ranges.RangeSet(regions_from_options)),
        _from_literals_list([
            'chr20:1-10010000',
            'chr20:10100001-20010000',
            'chr20:20100001-63025520',
        ]),
    )

  @flagsaver.flagsaver
  def test_regions_exclude_n_reference(self):
    FLAGS.mode = 'calling'
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.reads = testdata.CHR20_BAM
    FLAGS.examples = 'examples.tfrecord'
    FLAGS.channel_list = ','.join(dv_constants.PILEUP_DEFAULT_CHANNELS)
    FLAGS.discard_non_dna_regions = True

    options = make_examples.default_options(add_flags=True)
    _, regions_from_options = (
        make_examples_core.processing_regions_from_options(options)
    )
    self.assertCountEqual(
        list(ranges.RangeSet(regions_from_options)),
        _from_literals_list(
            ['chr20:9,995,001-11,095,000', 'chr20:59,776,001-60,001,000']
        ),
    )

  @flagsaver.flagsaver
  def test_incorrect_empty_regions(self):
    FLAGS.mode = 'calling'
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.reads = testdata.CHR20_BAM
    # Deliberately incorrect contig name.
    FLAGS.regions = '20:10,000,000-11,000,000'
    FLAGS.examples = 'examples.tfrecord'
    FLAGS.channel_list = ','.join(dv_constants.PILEUP_DEFAULT_CHANNELS)

    options = make_examples.default_options(add_flags=True)
    with self.assertRaisesRegex(ValueError, 'The regions to call is empty.'):
      make_examples_core.processing_regions_from_options(options)

  @flagsaver.flagsaver
  def test_training_mode_intersects_calling_regions_with_confident_regions(
      self,
  ):
    """In training mode, unconfident partitions are excluded from processing."""
    FLAGS.mode = 'training'
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.reads = testdata.CHR20_BAM
    FLAGS.truth_variants = testdata.TRUTH_VARIANTS_VCF
    FLAGS.confident_regions = testdata.CONFIDENT_REGIONS_BED
    FLAGS.regions = 'chr20:9,999,000-10,003,000'
    FLAGS.examples = 'examples.tfrecord'
    FLAGS.channel_list = ','.join(dv_constants.PILEUP_DEFAULT_CHANNELS)
    FLAGS.partition_size = 1000

    options = make_examples.default_options(add_flags=True)
    regions_from_options, _ = (
        make_examples_core.processing_regions_from_options(options)
    )
    # 9,999,000-10,000,000 has zero overlap with confident regions (starts at
    # 10,000,847), so only partitions overlapping confident regions are
    # retained.
    expected = [
        range_struct.RangeStruct('chr20', 9999999, 10000999),
        range_struct.RangeStruct('chr20', 10000999, 10001999),
        range_struct.RangeStruct('chr20', 10001999, 10002999),
        range_struct.RangeStruct('chr20', 10002999, 10003000),
    ]
    self.assertCountEqual(regions_from_options, expected)

  @flagsaver.flagsaver
  def test_training_mode_with_intersection_disabled(self):
    """When disabled, all partitions in calling regions are retained."""
    FLAGS.mode = 'training'
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.reads = testdata.CHR20_BAM
    FLAGS.truth_variants = testdata.TRUTH_VARIANTS_VCF
    FLAGS.confident_regions = testdata.CONFIDENT_REGIONS_BED
    FLAGS.regions = 'chr20:9,999,000-10,003,000'
    FLAGS.examples = 'examples.tfrecord'
    FLAGS.channel_list = ','.join(dv_constants.PILEUP_DEFAULT_CHANNELS)
    FLAGS.partition_size = 1000
    FLAGS.intersect_calling_regions_with_confident_regions = False

    options = make_examples.default_options(add_flags=True)
    regions_from_options, _ = (
        make_examples_core.processing_regions_from_options(options)
    )
    expected = [
        range_struct.RangeStruct('chr20', 9998999, 9999999),
        range_struct.RangeStruct('chr20', 9999999, 10000999),
        range_struct.RangeStruct('chr20', 10000999, 10001999),
        range_struct.RangeStruct('chr20', 10001999, 10002999),
        range_struct.RangeStruct('chr20', 10002999, 10003000),
    ]
    self.assertCountEqual(regions_from_options, expected)

  @flagsaver.flagsaver
  def test_shuffle_training_regions(self):
    """The flag shuffles training regions reproducibly; calling keeps order."""
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.reads = testdata.CHR20_BAM
    FLAGS.truth_variants = testdata.TRUTH_VARIANTS_VCF
    FLAGS.confident_regions = testdata.CONFIDENT_REGIONS_BED
    FLAGS.regions = 'chr20:10,000,000-10,100,000'
    FLAGS.examples = 'examples.tfrecord'
    FLAGS.channel_list = ','.join(dv_constants.PILEUP_DEFAULT_CHANNELS)
    FLAGS.partition_size = 1000
    FLAGS.intersect_calling_regions_with_confident_regions = False

    def regions(mode, shuffle):
      FLAGS.mode = mode
      FLAGS.shuffle_training_regions = shuffle
      options = make_examples.default_options(add_flags=True)
      return make_examples_core.processing_regions_from_options(options)[0]

    in_order = regions('training', False)
    self.assertLen(in_order, 101)
    self.assertEqual(
        in_order, sorted(in_order, key=lambda r: (r.reference_name, r.start))
    )
    self.assertEqual(regions('calling', True), in_order)
    shuffled = regions('training', True)
    self.assertCountEqual(shuffled, in_order)
    self.assertNotEqual(shuffled, in_order)
    self.assertEqual(shuffled, regions('training', True))

  @flagsaver.flagsaver
  def test_training_mode_empty_intersection_raises_value_error(self):
    """If intersection with confident regions is empty, raise ValueError."""
    FLAGS.mode = 'training'
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.reads = testdata.CHR20_BAM
    FLAGS.truth_variants = testdata.TRUTH_VARIANTS_VCF
    FLAGS.confident_regions = testdata.CONFIDENT_REGIONS_BED
    FLAGS.regions = 'chr20:1-1000'
    FLAGS.examples = 'examples.tfrecord'
    FLAGS.channel_list = ','.join(dv_constants.PILEUP_DEFAULT_CHANNELS)

    options = make_examples.default_options(add_flags=True)
    with self.assertRaisesRegex(
        ValueError,
        'The intersection between calling regions and confident regions is'
        ' empty',
    ):
      make_examples_core.processing_regions_from_options(options)

  def test_raw_fd3_writer(self):
    r_fd, w_fd = os.pipe()
    try:
      old_fd3 = os.dup(3)
    except OSError:
      old_fd3 = None
    os.dup2(w_fd, 3)
    os.close(w_fd)

    try:
      writer = make_examples_core.RawFd3Writer()
      writer.write(b'hello')
      writer.close()
    finally:
      if old_fd3 is not None:
        os.dup2(old_fd3, 3)
        os.close(old_fd3)
      else:
        os.close(3)

    len_buf = os.read(r_fd, 4)
    length = struct.unpack('<I', len_buf)[0]
    data = os.read(r_fd, length)
    os.close(r_fd)
    self.assertLen(len_buf, 4)
    self.assertEqual(length, 5)
    self.assertEqual(data, b'hello')

  @flagsaver.flagsaver
  def test_outputs_writer_fd3(self):
    FLAGS.mode = 'training'
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.reads = testdata.CHR20_BAM
    FLAGS.examples = self.create_tempfile(file_path='examples.fd3').full_path
    FLAGS.write_small_model_examples = True
    FLAGS.channel_list = ','.join(dv_constants.PILEUP_DEFAULT_CHANNELS)

    options = make_examples.default_options(add_flags=True)

    r_fd, w_fd = os.pipe()
    try:
      old_fd3 = os.dup(3)
    except OSError:
      old_fd3 = None
    os.dup2(w_fd, 3)
    os.close(w_fd)

    try:
      writer = make_examples_core.OutputsWriter(options)
      self.assertIsInstance(
          writer._writers['small_model_examples'],
          make_examples_core.RawFd3Writer,
      )
      writer.close_all()
    finally:
      if old_fd3 is not None:
        os.dup2(old_fd3, 3)
        os.close(old_fd3)
      else:
        os.close(3)
      os.close(r_fd)


class ShouldFilterLowVafTest(parameterized.TestCase):

  def setUp(self):
    super().setUp()
    self.options = deepvariant_pb2.MakeExamplesOptions(
        reference_filename=testdata.CHR20_FASTA,
        filter_low_vaf_candidates=True,
        low_vaf_threshold=0.1,
        low_vaf_max_base_quality=20,
        low_vaf_max_mapping_quality=30,
    )
    self.processor = make_examples_core.RegionProcessor(self.options)
    self.target_sample_name = 'test_sample'

  def _create_candidate(
      self,
      ref_reads,
      alt_reads_list,  # list of lists, one for each alt allele
      alt_alleles=None,
  ):
    if alt_alleles is None:
      alt_alleles = ['T']
    return deep_variant_call_struct.DeepVariantCallStruct(
        variant=variant_struct.VariantStruct(
            alternate_bases=list(alt_alleles),
        ),
        ref_support_ext=[
            deep_variant_call_struct.ReadSupportStruct(**read_info)
            for read_info in ref_reads
        ],
        allele_support_ext={
            alt_allele: [
                deep_variant_call_struct.ReadSupportStruct(**read_info)
                for read_info in alt_reads_list[i]
            ]
            for i, alt_allele in enumerate(alt_alleles)
        },
    )

  def test_filter_disabled(self):
    self.options.filter_low_vaf_candidates = False
    candidate = self._create_candidate(
        ref_reads=[],
        alt_reads_list=[[]],
    )
    self.assertFalse(
        self.processor._should_filter_low_vaf(
            candidate, self.target_sample_name
        )
    )

  def test_no_target_alt_reads_filtered(self):
    candidate = self._create_candidate(
        ref_reads=[{'sample_name': self.target_sample_name}],
        alt_reads_list=[[]],
    )
    self.assertTrue(
        self.processor._should_filter_low_vaf(
            candidate, self.target_sample_name
        )
    )

  def test_dp_zero_filtered(self):
    candidate = self._create_candidate(
        ref_reads=[],
        alt_reads_list=[[{'sample_name': 'other_sample'}]],
    )
    # Target alt reads and ref reads are empty, so DP=0 for target.
    # But first check is for empty target_alt_reads, which is True here.
    self.assertTrue(
        self.processor._should_filter_low_vaf(
            candidate, self.target_sample_name
        )
    )

    candidate2 = self._create_candidate(
        ref_reads=[],
        alt_reads_list=[[{'sample_name': 'other'}]],
    )
    self.assertTrue(
        self.processor._should_filter_low_vaf(
            candidate2, self.target_sample_name
        )
    )

  def test_vaf_above_threshold_not_filtered(self):
    # 1 alt, 1 ref => vaf = 0.5 > 0.1, not filtered.
    candidate = self._create_candidate(
        ref_reads=[{'sample_name': self.target_sample_name}],
        alt_reads_list=[[{
            'sample_name': self.target_sample_name,
            'average_base_quality': 30,
            'mapping_quality': 40,
        }]],
    )
    self.options.low_vaf_threshold = 0.1
    self.assertFalse(
        self.processor._should_filter_low_vaf(
            candidate, self.target_sample_name
        )
    )

  def test_vaf_below_threshold_low_bq_filtered(self):
    # 1 alt / (9 ref + 1 alt) = 0.1. vaf <= 0.1.
    # avg_bq = 10 < 20, so filter.
    candidate = self._create_candidate(
        ref_reads=[{'sample_name': self.target_sample_name}] * 9,
        alt_reads_list=[[{
            'sample_name': self.target_sample_name,
            'average_base_quality': 10,
            'mapping_quality': 40,
        }]],
    )
    self.options.low_vaf_threshold = 0.1
    self.options.low_vaf_max_base_quality = 20
    self.assertTrue(
        self.processor._should_filter_low_vaf(
            candidate, self.target_sample_name
        )
    )

  def test_vaf_below_threshold_low_mapq_filtered(self):
    # 1 alt / (9 ref + 1 alt) = 0.1. vaf <= 0.1.
    # avg_bq = 30 >= 20.
    # avg_mapq = 10 < 30, so filter.
    candidate = self._create_candidate(
        ref_reads=[{'sample_name': self.target_sample_name}] * 9,
        alt_reads_list=[[{
            'sample_name': self.target_sample_name,
            'average_base_quality': 30,
            'mapping_quality': 10,
        }]],
    )
    self.options.low_vaf_threshold = 0.1
    self.options.low_vaf_max_base_quality = 20
    self.options.low_vaf_max_mapping_quality = 30
    self.assertTrue(
        self.processor._should_filter_low_vaf(
            candidate, self.target_sample_name
        )
    )

  def test_vaf_below_threshold_not_filtered(self):
    # 2 alt / (8 ref + 2 alt) = 0.2. vaf > 0.1
    # Expect not filtered.
    candidate = self._create_candidate(
        ref_reads=[{'sample_name': self.target_sample_name}] * 8,
        alt_reads_list=[
            [
                {
                    'sample_name': self.target_sample_name,
                    'average_base_quality': 30,
                    'mapping_quality': 40,
                },
                {
                    'sample_name': self.target_sample_name,
                    'average_base_quality': 30,
                    'mapping_quality': 40,
                },
            ],
        ],
    )
    self.options.low_vaf_threshold = 0.1
    self.options.low_vaf_max_base_quality = 20
    self.options.low_vaf_max_mapping_quality = 30
    self.assertFalse(
        self.processor._should_filter_low_vaf(
            candidate, self.target_sample_name
        )
    )

  def test_vaf_below_threshold_low_signal_not_filtered(self):
    # 2 target alt / (18 ref + 2 target alt) = 0.1 <= 0.1.
    # avg_bq = 25 >= 20.
    # avg_mapq = 35 >= 30.
    # fwd_support=1, rev_support=1. min_reads_per_strand=1.
    # => not filtered.
    candidate = self._create_candidate(
        ref_reads=[{'sample_name': self.target_sample_name}] * 18,
        alt_reads_list=[
            [
                {
                    'sample_name': self.target_sample_name,
                    'average_base_quality': 25,
                    'mapping_quality': 35,
                },
                {
                    'sample_name': self.target_sample_name,
                    'average_base_quality': 25,
                    'mapping_quality': 35,
                },
            ],
        ],
    )
    self.options.low_vaf_threshold = 0.1
    self.options.low_vaf_max_base_quality = 20
    self.options.low_vaf_max_mapping_quality = 30
    self.assertFalse(
        self.processor._should_filter_low_vaf(
            candidate, self.target_sample_name
        )
    )

  def test_multiallelic_one_allele_high_vaf_not_filtered(self):
    # Allele 1: 2 reads, VAF = 2/(2+8)=0.2 > 0.1, valid.
    # Allele 2: 1 read, VAF = 1/(1+8)=0.11 > 0.1, valid.
    # If any allele has vaf > threshold, we don't filter.
    candidate = self._create_candidate(
        ref_reads=[{'sample_name': self.target_sample_name}] * 8,
        alt_alleles=['A', 'C'],
        alt_reads_list=[
            [
                {
                    'sample_name': self.target_sample_name,
                    'average_base_quality': 30,
                    'mapping_quality': 40,
                },
                {
                    'sample_name': self.target_sample_name,
                    'average_base_quality': 30,
                    'mapping_quality': 40,
                },
            ],
            [{
                'sample_name': self.target_sample_name,
                'average_base_quality': 10,
                'mapping_quality': 10,
            }],
        ],
    )
    self.options.low_vaf_threshold = 0.1
    self.options.low_vaf_max_base_quality = 20
    self.options.low_vaf_max_mapping_quality = 30
    self.assertFalse(
        self.processor._should_filter_low_vaf(
            candidate, self.target_sample_name
        )
    )

  def test_multiallelic_one_allele_good_quality_not_filtered(self):
    # Allele 1: 2 reads, VAF=2/(2+18)=0.1<=0.1. BQ=25>=20, MAPQ=35>=30. Valid.
    # Allele 2: 1 read, VAF=1/(1+18)=0.05<=0.1. BQ=10<20. Invalid.
    # Allele 1 is valid by quality, so we should not filter.
    candidate = self._create_candidate(
        ref_reads=[{'sample_name': self.target_sample_name}] * 18,
        alt_alleles=['A', 'C'],
        alt_reads_list=[
            [
                {
                    'sample_name': self.target_sample_name,
                    'average_base_quality': 25,
                    'mapping_quality': 35,
                },
                {
                    'sample_name': self.target_sample_name,
                    'average_base_quality': 25,
                    'mapping_quality': 35,
                },
            ],
            [{
                'sample_name': self.target_sample_name,
                'average_base_quality': 10,
                'mapping_quality': 10,
            }],
        ],
    )
    self.options.low_vaf_threshold = 0.1
    self.options.low_vaf_max_base_quality = 20
    self.options.low_vaf_max_mapping_quality = 30
    self.assertFalse(
        self.processor._should_filter_low_vaf(
            candidate, self.target_sample_name
        )
    )

  def test_multiallelic_all_alleles_fail_filtered(self):
    # Allele 1: 1 read, VAF=1/(1+9)=0.1<=0.1. BQ=10<20. Invalid.
    # Allele 2: 1 read, VAF=1/(1+9)=0.1<=0.1. MAPQ=10<30. Invalid.
    # All alleles are invalid, we should filter.
    candidate = self._create_candidate(
        ref_reads=[{'sample_name': self.target_sample_name}] * 9,
        alt_alleles=['A', 'C'],
        alt_reads_list=[
            [{
                'sample_name': self.target_sample_name,
                'average_base_quality': 10,
                'mapping_quality': 40,
            }],
            [{
                'sample_name': self.target_sample_name,
                'average_base_quality': 30,
                'mapping_quality': 10,
            }],
        ],
    )
    self.options.low_vaf_threshold = 0.1
    self.options.low_vaf_max_base_quality = 20
    self.options.low_vaf_max_mapping_quality = 30
    self.assertTrue(
        self.processor._should_filter_low_vaf(
            candidate, self.target_sample_name
        )
    )


class RegionProcessorTest(parameterized.TestCase):

  def setUp(self):
    super(RegionProcessorTest, self).setUp()
    self._saved_flags = flagsaver.save_flag_values()
    self.region = ranges.parse_literal('chr20:10,000,000-10,000,100')

    FLAGS.reads = ''
    self.options = make_examples.default_options(add_flags=False)
    self.options.reference_filename = testdata.CHR20_FASTA
    main_sample = self.options.sample_options[0]
    if not main_sample.reads_filenames:
      main_sample.reads_filenames.append(testdata.CHR20_BAM)
    main_sample.variant_caller_options.sample_name = 'sample_id'
    main_sample.name = 'sample_id'
    self.options.truth_variants_filename = testdata.TRUTH_VARIANTS_VCF
    self.options.mode = deepvariant_pb2.MakeExamplesOptions.TRAINING
    self.processor = make_examples_core.RegionProcessor(self.options)
    self.ref_reader = fasta.IndexedFastaReader(self.options.reference_filename)
    self.mock_init = self.add_mock('initialize')
    for sample in self.processor.samples:
      sample.in_memory_sam_reader = mock.Mock()
      sample.small_model_variant_caller = mock.Mock()
    self.default_shape = [5, 5, 7]

  def tearDown(self):
    super(RegionProcessorTest, self).tearDown()
    flagsaver.restore_flag_values(self._saved_flags)

  def add_mock(self, name, retval='dontadd', side_effect='dontadd'):
    patcher = mock.patch.object(self.processor, name, autospec=True)
    self.addCleanup(patcher.stop)
    mocked = patcher.start()
    if retval != 'dontadd':
      mocked.return_value = retval
    if side_effect != 'dontadd':
      mocked.side_effect = side_effect
    return mocked

  def test_on_demand_initialization_called_if_not_initialized(self):
    candidates = ['Candidates']
    self.assertFalse(self.processor.initialized)
    main_sample = self.processor.samples[0]

    mock_rrna = self.add_mock('region_reads_norealign', retval=[])
    mock_rr = self.add_mock('realign_reads', retval=[])
    mock_cir = self.add_mock(
        'candidates_in_region',
        retval=(
            {'main_sample': candidates},
            {'main_sample': []},
            {'main_sample': {}},
            0,
        ),
    )
    self.processor.process(self.region, n_stats={'n_filtered_low_vaf': 0})
    test_utils.assert_called_once_workaround(self.mock_init)
    mock_rrna.assert_called_once_with(
        region=self.region,
        sam_readers=None,
        reads_filenames=main_sample.options.reads_filenames,
        sample_options=main_sample.options,
    )
    mock_rr.assert_called_once_with(
        reads=[], region=self.region, sample_role='main_sample'
    )
    mock_cir.assert_called_once_with(
        self.region, region_n=None, padded_region=None, include_gvcfs=True
    )

  def test_on_demand_initialization_not_called_if_initialized(self):
    self.processor.initialized = True
    self.assertTrue(self.processor.initialized)
    main_sample = self.processor.samples[0]
    mock_rrna = self.add_mock('region_reads_norealign', retval=[])
    mock_rr = self.add_mock('realign_reads', retval=[])
    mock_cir = self.add_mock(
        'candidates_in_region',
        retval=(
            {'main_sample': []},
            {'main_sample': []},
            {'main_sample': {}},
            0,
        ),
    )
    self.processor.process(self.region, n_stats={'n_filtered_low_vaf': 0})
    test_utils.assert_not_called_workaround(self.mock_init)
    mock_rrna.assert_called_once_with(
        region=self.region,
        sam_readers=None,
        reads_filenames=main_sample.options.reads_filenames,
        sample_options=main_sample.options,
    )
    mock_rr.assert_called_once_with(
        reads=[], region=self.region, sample_role='main_sample'
    )
    mock_cir.assert_called_once_with(
        self.region, region_n=None, padded_region=None, include_gvcfs=True
    )

  def test_process_calls_no_candidates(self):
    main_sample = self.processor.samples[0]
    mock_rrna = self.add_mock('region_reads_norealign', retval=[])
    mock_rr = self.add_mock('realign_reads', retval=[])
    mock_cir = self.add_mock(
        'candidates_in_region',
        retval=(
            {'main_sample': []},
            {'main_sample': []},
            {'main_sample': {}},
            0,
        ),
    )
    n_stats = {'n_filtered_low_vaf': 0}
    candidates, gvcfs, runtimes, read_phases, phased_reads_count = (
        self.processor.process(self.region, n_stats=n_stats)
    )
    self.assertEmpty(candidates['main_sample'])
    self.assertEmpty(gvcfs['main_sample'])
    self.assertEmpty(read_phases['main_sample'])
    self.assertIsInstance(runtimes, dict)
    self.assertEqual(phased_reads_count, 0)
    mock_rrna.assert_called_once_with(
        region=self.region,
        sam_readers=None,
        reads_filenames=main_sample.options.reads_filenames,
        sample_options=main_sample.options,
    )
    mock_rr.assert_called_once_with(
        reads=[], region=self.region, sample_role='main_sample'
    )
    mock_cir.assert_called_once_with(
        self.region, region_n=None, padded_region=None, include_gvcfs=True
    )

  @parameterized.parameters([
      deepvariant_pb2.MakeExamplesOptions.TRAINING,
      deepvariant_pb2.MakeExamplesOptions.CALLING,
  ])
  def test_process_calls_with_candidates(self, mode):
    self.processor.options.mode = mode

    main_sample = self.processor.samples[0]
    mock_read = mock.MagicMock()
    mock_candidate = mock.MagicMock()
    mock_rrna = self.add_mock('region_reads_norealign', retval=[mock_read])
    mock_rr = self.add_mock('realign_reads', retval=[mock_read])
    mock_cir = self.add_mock(
        'candidates_in_region',
        retval=(
            {'main_sample': [mock_candidate]},
            {'main_sample': []},
            {'main_sample': {}},
            0,
        ),
    )
    n_stats = {'n_filtered_low_vaf': 0}
    candidates, gvcfs, runtimes, read_phases, phased_reads_count = (
        self.processor.process(self.region, n_stats=n_stats)
    )
    self.assertEqual(candidates['main_sample'], [mock_candidate])
    self.assertEmpty(gvcfs['main_sample'])
    self.assertEmpty(read_phases['main_sample'])
    self.assertIsInstance(runtimes, dict)
    self.assertEqual(phased_reads_count, 0)
    mock_rrna.assert_called_once_with(
        region=self.region,
        sam_readers=None,
        reads_filenames=main_sample.options.reads_filenames,
        sample_options=main_sample.options,
    )
    mock_rr.assert_called_once_with(
        reads=[mock_read], region=self.region, sample_role='main_sample'
    )
    mock_cir.assert_called_once_with(
        self.region, region_n=None, padded_region=None, include_gvcfs=True
    )

  @parameterized.parameters([
      deepvariant_pb2.MakeExamplesOptions.TRAINING,
      deepvariant_pb2.MakeExamplesOptions.CALLING,
  ])
  def test_process_keeps_ordering_of_candidates_and_examples(self, mode):
    self.processor.options.mode = mode

    r1, r2 = mock.Mock(), mock.Mock()
    c1, c2 = mock.Mock(), mock.Mock()
    main_sample = self.processor.samples[0]
    self.add_mock('region_reads_norealign', retval=[r1, r2])
    self.add_mock('realign_reads', retval=[r1, r2])
    self.add_mock(
        'candidates_in_region',
        retval=(
            {'main_sample': [c1, c2]},
            {'main_sample': []},
            {'main_sample': {}},
            0,
        ),
    )
    n_stats = {'n_filtered_low_vaf': 0}
    candidates, gvcfs, runtimes, read_phases, phased_reads_count = (
        self.processor.process(self.region, n_stats=n_stats)
    )
    self.assertEqual(candidates['main_sample'], [c1, c2])
    self.assertEmpty(gvcfs['main_sample'])
    self.assertEmpty(read_phases['main_sample'])
    self.assertEqual(phased_reads_count, 0)
    self.assertIsInstance(runtimes, dict)
    main_sample.in_memory_sam_reader.replace_reads.assert_called_once_with(
        [r1, r2]
    )

  def test_process_with_realigner(self):
    self.processor.options.mode = deepvariant_pb2.MakeExamplesOptions.CALLING
    self.processor.options.realigner_enabled = True
    self.processor.options.realigner_options.CopyFrom(
        realigner_pb2.RealignerOptions()
    )
    self.processor.realigner = mock.Mock()
    self.processor.realigner.realign_reads.return_value = [], []

    main_sample = self.processor.samples[0]
    main_sample.sam_readers = [mock.Mock()]
    main_sample.sam_readers[0].query.return_value = []

    c1, c2 = mock.Mock(), mock.Mock()
    self.add_mock(
        'candidates_in_region',
        retval=(
            {'main_sample': [c1, c2]},
            {'main_sample': []},
            {'main_sample': {}},
            2,
        ),
    )
    n_stats = {'n_filtered_low_vaf': 0}
    candidates, gvcfs, runtimes, read_phases, phased_reads_count = (
        self.processor.process(self.region, n_stats=n_stats)
    )
    self.assertEqual(candidates['main_sample'], [c1, c2])
    self.assertEmpty(gvcfs['main_sample'])
    self.assertEmpty(read_phases['main_sample'])
    self.assertIsInstance(runtimes, dict)
    self.assertEqual(phased_reads_count, 2)
    main_sample.sam_readers[0].query.assert_called_once_with(self.region)
    self.processor.realigner.realign_reads.assert_called_once_with(
        [], self.region, 'main_sample', None
    )

  def test_call_small_model_examples(self):
    self.processor.options.mode = deepvariant_pb2.MakeExamplesOptions.CALLING
    self.processor.options.call_small_model_examples = True
    candidate1, candidate2 = mock.Mock(), mock.Mock()
    n_stats = deepvariant_pb2.MakeExamplesStats()
    mock_writer = mock.Mock()
    main_sample = self.processor.samples[0]
    main_sample.small_model_example_factory = mock.Mock()
    fake_inference_example_set = make_small_model_examples.InferenceExampleSet(
        skipped_candidates=[],
        candidates_with_alt_allele_indices=[
            (candidate1, (0,)),
            (candidate2, (0,)),
        ],
        inference_examples=[[], []],
    )
    main_sample.small_model_example_factory.encode_inference_examples.return_value = (
        fake_inference_example_set
    )
    cvo_candidate1, cvo_candidate2 = mock.Mock(), mock.Mock()
    main_sample.small_model_variant_caller.call_variants.return_value = (
        [cvo_candidate1, cvo_candidate2],
        [],
    )

    candidates = [candidate1, candidate2]
    _, num_calls = self.processor.call_small_model_examples_in_region(
        candidates=candidates,
        read_phases={},
        sample=main_sample,
        writer=mock_writer,
        n_stats=n_stats,
        runtimes={},
    )

    main_sample.small_model_example_factory.encode_inference_examples.assert_called_once_with(
        candidates, {}, [0]
    )
    main_sample.small_model_variant_caller.call_variants.assert_called_once_with(
        fake_inference_example_set.candidates_with_alt_allele_indices,
        fake_inference_example_set.inference_examples,
    )
    mock_writer.write_call_variant_outputs.assert_called_once_with(
        cvo_candidate1, cvo_candidate2
    )
    self.assertEqual(num_calls, 2)

  @parameterized.parameters(True, False)
  def test_candidates_in_region(self, include_gvcfs):
    self.options.gvcf_filename = 'foo.vcf' if include_gvcfs else ''
    main_sample = self.processor.samples[0]
    reads = ['read1', 'read2']
    main_sample.in_memory_sam_reader.query.return_value = reads

    # Setup our make_allele_counter and other mocks.
    mock_ac = mock.Mock()
    mock_make_ac = self.add_mock(
        '_make_allele_counter_for_region', retval=mock_ac
    )
    # Setup our make_variant_caller and downstream mocks.
    mock_vc = mock.Mock()
    mock_vc.calls_and_gvcfs.return_value = (
        ['variant'],
        ['gvcf'] if include_gvcfs else [],
    )
    main_sample.variant_caller = mock_vc

    actual = self.processor.candidates_in_region(self.region)

    # Make sure we're getting our reads for the region.
    main_sample.in_memory_sam_reader.query.assert_called_once_with(self.region)

    # Make sure we're creating an AlleleCounter once and adding each of our
    # reads to it.
    mock_make_ac.assert_called_once_with(self.region, [])
    self.assertEqual(
        [mock.call(r, 'sample_id') for r in reads], mock_ac.add.call_args_list
    )

    # Make sure we call CallVariant for each of the counts returned by the
    # allele counter.
    include_med_dp = False
    mock_vc.calls_and_gvcfs.assert_called_once_with(
        allele_counters={'sample_id': mock_ac},
        target_sample='sample_id',
        target_role='main_sample',
        include_gvcfs=include_gvcfs,
        include_med_dp=include_med_dp,
        left_padding=0,
        right_padding=0,
    )

    # Finally, our actual result should be the single 'variant' and potentially
    # the gvcf records, each organized by sample.
    expected_output = (
        {'main_sample': ['variant']},
        {'main_sample': ['gvcf'] if include_gvcfs else []},
        {'main_sample': {}},
        0,
    )
    self.assertEqual(expected_output, actual)

  def test_candidates_in_region_normalize_reads(self):
    self.processor._ref_reader = self.ref_reader
    self.options.allele_counter_options.normalize_reads = True
    main_sample = self.processor.samples[0]
    read = test_utils.make_read(
        'ACGTACGTAC',
        start=100,
        cigar='10M',
        quals=[30] * 10,
        name='read1',
    )
    main_sample.in_memory_sam_reader.query.return_value = [read]

    # Setup mock AlleleCounter returning updated cigar and shift.
    mock_ac = mock.Mock()
    new_cigar = [
        read_struct.CigarOp(read_struct.CigarOpType.ALIGNMENT_MATCH, 8),
        read_struct.CigarOp(read_struct.CigarOpType.INSERT, 2),
    ]
    mock_ac.normalize_and_add.return_value = (new_cigar, 5)
    self.add_mock(
        '_make_allele_counter_for_read_overlap_region', retval=mock_ac
    )

    mock_vc = mock.Mock()
    mock_vc.calls_and_gvcfs.return_value = (['variant'], [])
    main_sample.variant_caller = mock_vc

    self.processor.candidates_in_region(self.region)

    mock_ac.normalize_and_add.assert_called_once_with(read, 'sample_id')
    self.assertEqual(read.alignment.position.position, 105)
    self.assertLen(read.alignment.cigar, 2)
    self.assertEqual(
        read.alignment.cigar[0].operation,
        read_struct.CigarOpType.ALIGNMENT_MATCH,
    )
    self.assertEqual(read.alignment.cigar[0].operation_length, 8)
    self.assertEqual(
        read.alignment.cigar[1].operation, read_struct.CigarOpType.INSERT
    )
    self.assertEqual(read.alignment.cigar[1].operation_length, 2)

  def test_candidates_in_region_normalize_reads_no_cigar_change(self):
    self.processor._ref_reader = self.ref_reader
    self.options.allele_counter_options.normalize_reads = True
    main_sample = self.processor.samples[0]
    read = test_utils.make_read(
        'ACGTACGTAC',
        start=100,
        cigar='10M',
        quals=[30] * 10,
        name='read1',
    )
    main_sample.in_memory_sam_reader.query.return_value = [read]

    mock_ac = mock.Mock()
    mock_ac.normalize_and_add.return_value = ([], 0)
    self.add_mock(
        '_make_allele_counter_for_read_overlap_region', retval=mock_ac
    )

    mock_vc = mock.Mock()
    mock_vc.calls_and_gvcfs.return_value = (['variant'], [])
    main_sample.variant_caller = mock_vc

    self.processor.candidates_in_region(self.region)

    mock_ac.normalize_and_add.assert_called_once_with(read, 'sample_id')
    # Position and cigar remain unchanged.
    self.assertEqual(read.alignment.position.position, 100)
    self.assertLen(read.alignment.cigar, 1)
    self.assertEqual(
        read.alignment.cigar[0].operation,
        read_struct.CigarOpType.ALIGNMENT_MATCH,
    )
    self.assertEqual(read.alignment.cigar[0].operation_length, 10)

  def test_writes_examples_in_region_skips_when_empty_calling(self):
    """Verifies writes_examples_in_region returns None early when candidates is empty.

    When candidates is empty in calling mode, writes_examples_in_region should
    return None immediately without iterating reads via in_memory_sam_reader
    or invoking the C++ native example generator.
    """
    self.options.mode = deepvariant_pb2.MakeExamplesOptions.CALLING
    processor = make_examples_core.RegionProcessor(self.options)
    for sample in processor.samples:
      sample.in_memory_sam_reader = mock.Mock()

    result = processor.writes_examples_in_region(
        candidates=[],
        sample_order=[0],
        n_stats=mock.Mock(),
        runtimes={},
        role='sample_id',
        labeled_candidates=[],
    )
    self.assertIsNone(result)
    for sample in processor.samples:
      sample.in_memory_sam_reader.iterate.assert_not_called()

  def test_writes_examples_in_region_skips_when_empty_numpy_array(self):
    """Verifies writes_examples_in_region handles empty numpy arrays safely.

    NumPy arrays raise ValueError on truthiness checks (if arr:). This test
    verifies that an empty np.ndarray of candidates safely returns None
    without iterating reads or calling C++.
    """
    self.options.mode = deepvariant_pb2.MakeExamplesOptions.CALLING
    processor = make_examples_core.RegionProcessor(self.options)
    for sample in processor.samples:
      sample.in_memory_sam_reader = mock.Mock()

    result = processor.writes_examples_in_region(
        candidates=np.array([]),
        sample_order=[0],
        n_stats=mock.Mock(),
        runtimes={},
        role='sample_id',
        labeled_candidates=[],
    )
    self.assertIsNone(result)
    for sample in processor.samples:
      sample.in_memory_sam_reader.iterate.assert_not_called()

  def test_writes_examples_in_region_skips_when_empty_training(self):
    """Verifies writes_examples_in_region returns None when labeled_candidates is empty.

    In training mode, writes_examples_in_region checks labeled_candidates.
    When labeled_candidates is empty, it should return None immediately
    without iterating reads.
    """
    self.options.mode = deepvariant_pb2.MakeExamplesOptions.TRAINING
    processor = make_examples_core.RegionProcessor(self.options)
    for sample in processor.samples:
      sample.in_memory_sam_reader = mock.Mock()

    result = processor.writes_examples_in_region(
        candidates=[],
        sample_order=[0],
        n_stats=mock.Mock(),
        runtimes={},
        role='sample_id',
        labeled_candidates=[],
    )
    self.assertIsNone(result)
    for sample in processor.samples:
      sample.in_memory_sam_reader.iterate.assert_not_called()

  @parameterized.parameters(
      (
          {
              'sort_by_haplotypes': True,
              'phase_reads': False,
          },
          r'Parsing HP AUX tag because [^\n]+ --sort_by_haplotypes',
      ),
      (
          {
              'reverse_haplotypes': True,
              'phase_reads': False,
          },
          r'Parsing HP AUX tag because [^\n]+ --reverse_haplotypes',
      ),
      (
          {
              'random_reverse_haplotypes': True,
              'phase_reads': False,
          },
          r'Parsing HP AUX tag because [^\n]+ --random_reverse_haplotypes',
      ),
      (
          {
              'channel_list': 'BASE_CHANNELS,haplotype',
              'phase_reads': False,
          },
          r'Parsing HP AUX tag because [^\n]+ haplotype channel is present',
      ),
      (
          # When phase_reads=True, we don't need to parse HP.
          {
              'channel_list': 'BASE_CHANNELS,haplotype',
              'phase_reads': True,
              'track_ref_reads': True,
          },
          r'Parsing AUX Fields: \[\]',
      ),
      (
          {
              'use_original_quality_scores': True,
          },
          'Parsing OQ AUX tag because --use_original_quality_scores is set.',
      ),
      (
          {
              'channel_list': 'BASE_CHANNELS,base_methylation',
          },
          (
              'Parsing MM, ML, and MN AUX tags because of base modification'
              ' channel.'
          ),
      ),
  )
  def test_aux_field_handling(
      self,
      test_flags,
      expected_log_message,
  ):
    flags_to_set = {
        'mode': 'calling',
        'ref': testdata.CHR20_FASTA,
        'reads': testdata.CHR20_BAM,
        'examples': 'examples.tfrecord',
        'channel_list': ','.join(dv_constants.PILEUP_DEFAULT_CHANNELS),
    }
    flags_to_set.update(test_flags)
    with flagsaver.flagsaver(**flags_to_set):
      with self.assertLogs() as logs:
        make_examples.default_options(add_flags=True)

    self.assertRegex(
        '\n'.join(logs.output),
        expected_log_message,
    )

  @parameterized.parameters(
      dict(output_format='tsv'),
      dict(output_format='bam'),
  )
  @flagsaver.flagsaver
  def test_output_local_read_phasing(self, output_format):
    FLAGS.mode = 'calling'
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.reads = testdata.CHR20_BAM
    FLAGS.regions = 'chr20:10006000-10007612'
    FLAGS.examples = self.create_tempfile('examples.tfrecord.gz').full_path
    FLAGS.channel_list = ','.join(dv_constants.PILEUP_DEFAULT_CHANNELS)
    FLAGS.output_local_read_phasing = self.create_tempfile(
        'read_phasing.{}'.format(output_format)
    ).full_path
    options = make_examples.default_options(add_flags=True)
    make_examples_core.make_examples_runner(options)

    if output_format == 'tsv':
      # Check that tsv file exists
      with open(FLAGS.output_local_read_phasing, 'r') as f:
        read_phasing = f.readlines()
      self.assertNotEmpty(read_phasing)
    elif output_format == 'bam':
      # Check that bam file exists
      with open(FLAGS.output_local_read_phasing, 'rb') as f:
        read_phasing = f.read()
      self.assertNotEmpty(read_phasing)

  @mock.patch(
      'deepvariant.small_model.inference.SmallModelVariantCaller.from_model_path'
  )
  @flagsaver.flagsaver
  def test_make_examples_runner_with_small_model(self, mock_from_model_path):
    mock_caller = mock.Mock()
    mock_caller.call_variants.return_value = ([], [])
    mock_from_model_path.return_value = mock_caller

    FLAGS.mode = 'calling'
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.reads = testdata.CHR20_BAM
    FLAGS.regions = 'chr20:10006000-10007612'
    FLAGS.examples = self.create_tempfile('examples.tfrecord.gz').full_path
    FLAGS.channel_list = ','.join(dv_constants.PILEUP_DEFAULT_CHANNELS)
    FLAGS.call_small_model_examples = True
    FLAGS.trained_small_model_path = 'fake_model_path'

    options = make_examples.default_options(add_flags=True)
    make_examples_core.make_examples_runner(options)

    mock_from_model_path.assert_called_once_with(
        model_path='fake_model_path',
        snp_gq_threshold=options.small_model_snp_gq_threshold,
        indel_gq_threshold=options.small_model_indel_gq_threshold,
        batch_size=options.small_model_inference_batch_size,
        emit_all_candidates=options.small_model_emit_all_candidates,
    )
    mock_caller.call_variants.assert_called()

  @mock.patch(
      'deepvariant.small_model.inference.SmallModelVariantCaller.from_model_path'
  )
  @flagsaver.flagsaver
  def test_make_examples_runner_with_small_model_haplotype_features(
      self, mock_from_model_path
  ):
    mock_caller = mock.Mock()
    mock_caller.call_variants.return_value = ([], [])
    mock_from_model_path.return_value = mock_caller

    model_dir = self.create_tempdir().full_path
    model_path = os.path.join(model_dir, 'model.keras')
    small_model_json.write_model_info_json(
        os.path.join(model_dir, small_model_json.MODEL_INFO_FILENAME),
        model_features=[
            'num_reads_supports_ref',
            '0_num_reads_supports_ref_hp_0',
        ],
    )

    FLAGS.mode = 'calling'
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.reads = testdata.CHR20_BAM
    FLAGS.regions = 'chr20:10006000-10007612'
    FLAGS.examples = self.create_tempfile('examples.tfrecord.gz').full_path
    FLAGS.channel_list = ','.join(dv_constants.PILEUP_DEFAULT_CHANNELS)
    FLAGS.phase_reads = True
    FLAGS.track_ref_reads = True
    FLAGS.call_small_model_examples = True
    FLAGS.trained_small_model_path = model_path

    options = make_examples.default_options(add_flags=True)
    make_examples_core.make_examples_runner(options)

    mock_caller.call_variants.assert_called()

  @flagsaver.flagsaver
  def test_make_examples_runner_write_small_model_examples(self):
    FLAGS.mode = 'training'
    FLAGS.ref = testdata.CHR20_FASTA
    FLAGS.reads = testdata.CHR20_BAM
    FLAGS.regions = 'chr20:10006000-10007612'
    FLAGS.truth_variants = testdata.TRUTH_VARIANTS_VCF
    FLAGS.confident_regions = testdata.CONFIDENT_REGIONS_BED
    FLAGS.channel_list = ','.join(dv_constants.PILEUP_DEFAULT_CHANNELS)

    temp_dir = self.create_tempdir().full_path
    examples_file = os.path.join(temp_dir, 'examples.tfrecord.gz')
    FLAGS.examples = examples_file
    FLAGS.write_small_model_examples = True

    options = make_examples.default_options(add_flags=True)
    make_examples_core.make_examples_runner(options)

    # Expected small model examples file:
    expected_small_model_examples_file = os.path.join(
        temp_dir, 'examples_small_model.tfrecord.gz'
    )
    self.assertTrue(os.path.exists(expected_small_model_examples_file))

    # Expected JSON info file:
    expected_json_file = (
        expected_small_model_examples_file + '.small_model_info.json'
    )
    self.assertTrue(os.path.exists(expected_json_file))

    # Verify JSON content
    with open(expected_json_file, 'r') as f:
      data = json.load(f)
    self.assertIn('model_features', data)
    self.assertNotEmpty(data['model_features'])
    self.assertIn('num_reads_supports_ref', data['model_features'])

  def test_assign_phase_from_normal(self):
    processor = make_examples_core.RegionProcessor(self.options)
    processor.direct_phasing_cpp = mock.Mock()

    # Mock phased variants from the "normal" sample
    processor.direct_phasing_cpp.get_phased_variants.return_value = []
    for i in range(0, 4):
      mock_phased_variant = mock.Mock()
      mock_phased_variant.position = i * 100
      mock_phased_variant.phase_1_bases = 'A'
      mock_phased_variant.phase_2_bases = 'C'
      mock_phased_variant.is_first_in_block = False
      processor.direct_phasing_cpp.get_phased_variants.return_value.append(
          mock_phased_variant
      )

    # Mock tumor candidates
    tumor_candidates = []
    for i in range(0, 4):
      mock_candidate = mock.Mock()
      mock_candidate.variant.start = i * 100
      mock_candidate.ref_support = ['read8/1']
      mock_candidate.allele_support = {
          'A': [
              'read1/1',
              'read2/1',
              'read3/1',
              'read4/1',
              'read5/1',
              'read6/1',
          ],
          'C': ['read7/1'],
      }
      tumor_candidates.append(mock_candidate)

    # Mock tumor reads
    tumor_reads_to_phase = []
    for i in range(1, 9):
      read = mock.Mock()
      read.fragment_name = f'read{i}'
      read.read_number = 1
      tumor_reads_to_phase.append(read)

    read_phases = processor.assign_phase_from_normal(
        tumor_candidates, tumor_reads_to_phase
    )

    expected_phases = [1, 1, 1, 1, 1, 1, 2, 0]
    self.assertEqual(read_phases, expected_phases)

  def test_phasing_helpers_deduplicate_shared_read_names_in_ext(self):
    processor = make_examples_core.RegionProcessor(self.options)
    shared_ref = [
        deep_variant_call_struct.ReadSupportStruct(
            read_name='r1/1', sample_name='tumor', is_low_quality=False
        ),
        deep_variant_call_struct.ReadSupportStruct(
            read_name='r1/1', sample_name='normal', is_low_quality=False
        ),
        deep_variant_call_struct.ReadSupportStruct(
            read_name='r2/1', sample_name='tumor', is_low_quality=False
        ),
    ]
    candidate = deep_variant_call_struct.DeepVariantCallStruct(
        variant=variant_struct.VariantStruct(
            reference_name='chr1',
            start=100,
            end=101,
            reference_bases='A',
            alternate_bases=['C'],
        ),
        allele_support={'C': ['r3/1']},
        ref_support=['r1/1', 'r2/1'],
        allele_support_ext={
            'C': [
                deep_variant_call_struct.ReadSupportStruct(
                    read_name='r3/1', sample_name='tumor', is_low_quality=False
                ),
                deep_variant_call_struct.ReadSupportStruct(
                    read_name='r3/1', sample_name='normal', is_low_quality=False
                ),
            ]
        },
        ref_support_ext=shared_ref,
    )
    read_id_to_phase = {'r1/1': 1, 'r2/1': 2, 'r3/1': 2}

    ad_hp1, ad_hp2 = processor._count_haplotypes(candidate, read_id_to_phase)
    self.assertEqual(ad_hp1, [1, 0])
    self.assertEqual(ad_hp2, [1, 1])

    # With 1 HP1 ref read (r1/1 duplicated across samples) and 1 HP2 ref read
    # (r2/1), infer_allele_phase must see 1 vs 1 (unphased=0), not 2 vs 1.
    phased_gt = processor.infer_allele_phase(
        ['C'], shared_ref, candidate.allele_support, read_id_to_phase
    )
    self.assertEqual(phased_gt[0], 0)

    # assign_phase_from_normal must not double-vote when a read appears twice
    # in normal_candidate.allele_support_ext / ref_support_ext.
    processor.direct_phasing_cpp = mock.Mock()
    pv1 = mock.Mock(
        position=100,
        phase_1_bases='REF',
        phase_2_bases='C',
        is_first_in_block=True,
    )
    pv2 = mock.Mock(
        position=200,
        phase_1_bases='REF',
        phase_2_bases='G',
        is_first_in_block=False,
    )
    processor.direct_phasing_cpp.get_phased_variants.return_value = [pv1, pv2]
    cand2 = deep_variant_call_struct.DeepVariantCallStruct(
        variant=variant_struct.VariantStruct(
            reference_name='chr1',
            start=200,
            end=201,
            reference_bases='A',
            alternate_bases=['G'],
        ),
        allele_support={'G': ['r1/1']},
        ref_support=[],
        allele_support_ext={
            'G': [
                deep_variant_call_struct.ReadSupportStruct(
                    read_name='r1/1', sample_name='tumor', is_low_quality=False
                ),
            ]
        },
        ref_support_ext=[],
    )
    read1 = mock.Mock(fragment_name='r1', read_number=1)
    # r1/1 has 1 vote for HP1 at pos 100 (despite appearing in both tumor and
    # normal ref_support_ext) and 1 vote for HP2 at pos 200 -> tied -> unphased.
    phases = processor.assign_phase_from_normal([candidate, cand2], [read1])
    self.assertEqual(phases, [0])

  def _make_pangenome_read(self, fragment_name):
    """Creates a minimal mock ReadStruct for use as a pangenome haplotype."""
    r = mock.Mock()
    r.fragment_name = fragment_name
    return r

  def _make_candidate(
      self, chrom, pos, alt_allele_read_names, ref_read_names=None
  ):
    """Creates a DeepVariantCallStruct with the given allele support."""
    return deep_variant_call_struct.DeepVariantCallStruct(
        variant=variant_struct.VariantStruct(
            reference_name=chrom,
            start=pos,
        ),
        allele_support={
            alt_allele: list(read_names)
            for alt_allele, read_names in alt_allele_read_names.items()
        },
        ref_support=list(ref_read_names) if ref_read_names else [],
    )

  @parameterized.parameters(
      dict(
          testcase_name='clear_phase1_winner',
          reads_candidates_spec=[
              # locus 0: read_a supports alt 'T'
              ('chr1', 100, {'T': ['read_a/0']}, []),
              # locus 1: read_a supports alt 'G'
              ('chr1', 200, {'G': ['read_a/0']}, []),
          ],
          pangenome_candidates_spec=[
              # hap1 carries 'T' at locus 0
              ('chr1', 100, {'T': ['hap1/0']}, []),
              # hap1 carries 'G' at locus 1; hap2 carries 'C'
              ('chr1', 200, {'G': ['hap1/0'], 'C': ['hap2/0']}, []),
          ],
          hap_fragment_names=['hap1', 'hap2'],
          hap_phases=[1, 2],
          read_fragment_names=['read_a'],
          expected_phases=[1],
      ),
      dict(
          testcase_name='clear_phase2_winner',
          reads_candidates_spec=[
              ('chr1', 100, {'C': ['read_b/1']}, []),
          ],
          pangenome_candidates_spec=[
              ('chr1', 100, {'T': ['hap1/0'], 'C': ['hap2/0']}, []),
          ],
          hap_fragment_names=['hap1', 'hap2'],
          hap_phases=[1, 2],
          read_fragment_names=['read_b'],
          expected_phases=[2],
      ),
      dict(
          testcase_name='paired_reads_merged_by_fragment_name',
          # read_a/0 supports 'T' at locus 0; read_a/1 supports 'G' at locus 1.
          # Together they match hap1 (carries both 'T' and 'G').
          reads_candidates_spec=[
              ('chr1', 100, {'T': ['read_a/0']}, []),
              ('chr1', 200, {'G': ['read_a/1']}, []),
          ],
          pangenome_candidates_spec=[
              ('chr1', 100, {'T': ['hap1/0']}, []),
              ('chr1', 200, {'G': ['hap1/0'], 'C': ['hap2/0']}, []),
          ],
          hap_fragment_names=['hap1', 'hap2'],
          hap_phases=[1, 2],
          # Two ReadStruct objects with same fragment_name simulate a pair.
          read_fragment_names=['read_a', 'read_a'],
          expected_phases=[1, 1],
      ),
      dict(
          testcase_name='ref_allele_matching',
          # read_a supports REF at locus 0. hap1 also carries REF, so it
          # appears in ref_support of the pangenome candidate. hap2 carries
          # alt 'T'. read_a should be assigned phase 1.
          reads_candidates_spec=[
              ('chr1', 100, {}, ['read_a/0']),  # read_a supports REF
          ],
          pangenome_candidates_spec=[
              # hap2 carries alt 'T'; hap1 carries REF (appears in ref_support)
              ('chr1', 100, {'T': ['hap2/0']}, ['hap1/0']),
          ],
          hap_fragment_names=['hap1', 'hap2'],
          hap_phases=[1, 2],
          read_fragment_names=['read_a'],
          expected_phases=[1],
      ),
      dict(
          testcase_name='tie_gives_phase_0',
          # read_a supports 'T' at locus 0. hap1 carries 'T'; hap2 also carries
          # 'T'. Both phases have equal score → phase 0.
          reads_candidates_spec=[
              ('chr1', 100, {'T': ['read_a/0']}, []),
          ],
          pangenome_candidates_spec=[
              ('chr1', 100, {'T': ['hap1/0', 'hap2/0']}, []),
          ],
          hap_fragment_names=['hap1', 'hap2'],
          hap_phases=[1, 2],
          read_fragment_names=['read_a'],
          expected_phases=[0],
      ),
      dict(
          testcase_name='no_overlapping_loci_gives_phase_0',
          reads_candidates_spec=[
              ('chr1', 999, {'T': ['read_a/0']}, []),
          ],
          pangenome_candidates_spec=[
              # Candidates at a completely different locus — no overlap.
              ('chr1', 1000, {'T': ['hap1/0']}, []),
          ],
          hap_fragment_names=['hap1', 'hap2'],
          hap_phases=[1, 2],
          read_fragment_names=['read_a'],
          expected_phases=[0],
      ),
      dict(
          testcase_name='unphased_haplotype_is_ignored',
          reads_candidates_spec=[
              ('chr1', 100, {'T': ['read_a/0']}, []),
          ],
          pangenome_candidates_spec=[
              ('chr1', 100, {'T': ['hap_unphased/0']}, []),
          ],
          # hap_unphased has phase 0 → should be skipped entirely.
          hap_fragment_names=['hap_unphased'],
          hap_phases=[0],
          read_fragment_names=['read_a'],
          expected_phases=[0],
      ),
      dict(
          testcase_name='paired_reads_conflicting_alleles_deterministic',
          reads_candidates_spec=[
              ('chr1', 100, {'G': ['read_a/2'], 'A': ['read_a/1']}, []),
          ],
          pangenome_candidates_spec=[
              ('chr1', 100, {'G': ['hap2/0'], 'A': ['hap1/0']}, []),
          ],
          hap_fragment_names=['hap1', 'hap2'],
          hap_phases=[1, 2],
          read_fragment_names=['read_a'],
          expected_phases=[2],
      ),
      dict(
          # 'UNCALLED_ALLELE' sorts after 'A' but must not override a called
          # alt from the mate.
          testcase_name='called_alt_takes_precedence_over_uncalled_allele',
          reads_candidates_spec=[
              (
                  'chr1',
                  100,
                  {'A': ['read_a/1'], 'UNCALLED_ALLELE': ['read_a/2']},
                  [],
              ),
          ],
          pangenome_candidates_spec=[
              (
                  'chr1',
                  100,
                  {'A': ['hap1/0'], 'UNCALLED_ALLELE': ['hap2/0']},
                  [],
              ),
          ],
          hap_fragment_names=['hap1', 'hap2'],
          hap_phases=[1, 2],
          read_fragment_names=['read_a'],
          expected_phases=[1],
      ),
  )
  def test_assign_phase_from_pangenome_reads(
      self,
      testcase_name,  # pylint: disable=unused-argument
      reads_candidates_spec,
      pangenome_candidates_spec,
      hap_fragment_names,
      hap_phases,
      read_fragment_names,
      expected_phases,
  ):
    processor = make_examples_core.RegionProcessor(self.options)

    # Build reads_candidates from spec.
    reads_candidates = [
        self._make_candidate(chrom, pos, alt_map, ref_reads)
        for chrom, pos, alt_map, ref_reads in reads_candidates_spec
    ]

    # Build pangenome_candidates from spec.
    pangenome_candidates = [
        self._make_candidate(chrom, pos, alt_map, ref_reads)
        for chrom, pos, alt_map, ref_reads in pangenome_candidates_spec
    ]

    # Build pangenome_reads (haplotype ReadStructs).
    pangenome_reads = [
        self._make_pangenome_read(fn) for fn in hap_fragment_names
    ]

    # Build reads_to_phase (short-read ReadStructs).
    reads_to_phase = [
        self._make_pangenome_read(fn) for fn in read_fragment_names
    ]

    read_phases = processor.assign_phase_from_pangenome_reads(
        reads_to_phase,
        pangenome_reads,
        hap_phases,
        reads_candidates,
        pangenome_candidates,
    )

    self.assertEqual(read_phases, expected_phases)

  def test_assign_phase_from_normal_loh_ref_support(self):
    processor = make_examples_core.RegionProcessor(self.options)
    processor.direct_phasing_cpp = mock.Mock()

    # Normal sample is heterozygous REF/C at 4 positions (phase 1 = 'REF',
    # phase 2 = 'C'). In an LOH region where the tumor lost the 'C' allele,
    # tumor reads carry only 'REF' (stored in normal_candidate.ref_support) and
    # the tumor has no candidate of its own at these positions.
    processor.direct_phasing_cpp.get_phased_variants.return_value = [
        mock.Mock(
            position=pos,
            phase_1_bases='REF',
            phase_2_bases='C',
            is_first_in_block=False,
        )
        for pos in (100, 110, 120, 130)
    ]

    normal_candidates = [
        self._make_candidate(
            'chr1',
            pos,
            alt_allele_read_names={'C': ['normal_c/1', 'read2/1']},
            ref_read_names=['normal_ref/1', 'read1/1'],
        )
        for pos in (100, 110, 120, 130)
    ]

    read1 = mock.Mock(fragment_name='read1', read_number=1)
    read2 = mock.Mock(fragment_name='read2', read_number=1)

    read_phases = processor.assign_phase_from_normal(
        normal_candidates, [read1, read2]
    )
    self.assertEqual(read_phases, [1, 2])

  def test_assign_phase_from_normal_single_and_multi_snp_reads(self):
    processor = make_examples_core.RegionProcessor(self.options)
    processor.direct_phasing_cpp = mock.Mock()
    processor.direct_phasing_cpp.get_phased_variants.return_value = [
        mock.Mock(
            position=100,
            phase_1_bases='A',
            phase_2_bases='C',
            is_first_in_block=False,
        ),
        mock.Mock(
            position=110,
            phase_1_bases='A',
            phase_2_bases='C',
            is_first_in_block=False,
        ),
        mock.Mock(
            position=120,
            phase_1_bases='A',
            phase_2_bases='C',
            is_first_in_block=False,
        ),
    ]
    normal_candidates = [
        self._make_candidate(
            'chr1',
            100,
            alt_allele_read_names={'A': ['r1/1', 'r3/1'], 'C': ['r2/1']},
        ),
        self._make_candidate(
            'chr1',
            110,
            alt_allele_read_names={'A': ['r3/1'], 'C': ['r2/1']},
        ),
        self._make_candidate(
            'chr1',
            120,
            alt_allele_read_names={'A': ['r3/1'], 'C': []},
        ),
    ]
    read_1snp = mock.Mock(fragment_name='r1', read_number=1)
    read_2snp = mock.Mock(fragment_name='r2', read_number=1)
    read_3snp = mock.Mock(fragment_name='r3', read_number=1)

    reads = [read_1snp, read_2snp, read_3snp]
    phases = processor.assign_phase_from_normal(normal_candidates, reads)
    self.assertEqual(phases, [1, 2, 1])

  def test_assign_phase_from_normal_cross_block_boundary(self):
    processor = make_examples_core.RegionProcessor(self.options)
    processor.direct_phasing_cpp = mock.Mock()
    # Normal Block 0 (pos 100, 110, 120, 130) has p1='A', p2='C'.
    # Normal Block 1 (pos 140, 150, 160, first_in_block=True) has inverted
    # orientation p1='C', p2='A'.
    # A single long read spanning both blocks (4 votes in Block 0 for phase 1,
    # 3 votes in Block 1 for phase 2) should use Block 0 (4 votes) and resolve
    # to phase 1 instead of summing across blocks (4 vs 3 -> tie/0).
    normal_vars = [
        mock.Mock(
            position=100,
            phase_1_bases='A',
            phase_2_bases='C',
            is_first_in_block=True,
        ),
        mock.Mock(
            position=110,
            phase_1_bases='A',
            phase_2_bases='C',
            is_first_in_block=False,
        ),
        mock.Mock(
            position=120,
            phase_1_bases='A',
            phase_2_bases='C',
            is_first_in_block=False,
        ),
        mock.Mock(
            position=130,
            phase_1_bases='A',
            phase_2_bases='C',
            is_first_in_block=False,
        ),
        mock.Mock(
            position=140,
            phase_1_bases='C',
            phase_2_bases='A',
            is_first_in_block=True,
        ),
        mock.Mock(
            position=150,
            phase_1_bases='C',
            phase_2_bases='A',
            is_first_in_block=False,
        ),
        mock.Mock(
            position=160,
            phase_1_bases='C',
            phase_2_bases='A',
            is_first_in_block=False,
        ),
    ]
    processor.direct_phasing_cpp.get_phased_variants.return_value = normal_vars

    normal_candidates = [
        self._make_candidate('chr1', pos, {'A': ['long_read/1'], 'C': []})
        for pos in (100, 110, 120, 130, 140, 150, 160)
    ]
    read = mock.Mock(fragment_name='long_read', read_number=1)

    read_phases = processor.assign_phase_from_normal(normal_candidates, [read])
    self.assertEqual(read_phases, [1])

  def test_candidates_in_region_loh_projection_auxiliary_allele_counter(self):
    """End-to-end LOH projection via isolated auxiliary AlleleCounter."""
    ref_seq = 'A' * 300
    ref_reader = fasta.InMemoryFastaReader([('chr1', 0, ref_seq)])
    het_offsets = (50, 70, 90, 110)  # Genomic positions 150, 170, 190, 210
    somatic_offset = 72  # Genomic position 172 (within 5bp of het at 170)

    def _build_seq(substitutions):
      bases = list('A' * 150)
      for offset, base in substitutions.items():
        bases[offset] = base
      return ''.join(bases)

    normal_hap1_seq = _build_seq({})
    normal_hap2_seq = _build_seq({off: 'C' for off in het_offsets})
    tumor_loh_seq = _build_seq({somatic_offset: 'G'})
    tumor_ref_seq = _build_seq({})

    def _make_sample_reads():
      normal_reads = [
          test_utils.make_read(
              normal_hap1_seq,
              chrom='chr1',
              start=100,
              cigar='150M',
              quals=[30] * 150,
              name=f'norm_ref_{i}',
          )
          for i in range(5)
      ] + [
          test_utils.make_read(
              normal_hap2_seq,
              chrom='chr1',
              start=100,
              cigar='150M',
              quals=[30] * 150,
              name=f'norm_alt_{i}',
          )
          for i in range(5)
      ]
      tumor_reads = [
          test_utils.make_read(
              tumor_loh_seq,
              chrom='chr1',
              start=100,
              cigar='150M',
              quals=[30] * 150,
              name=f'tum_som_{i}',
          )
          for i in range(4)
      ] + [
          test_utils.make_read(
              tumor_ref_seq,
              chrom='chr1',
              start=100,
              cigar='150M',
              quals=[30] * 150,
              name=f'tum_ref_{i}',
          )
          for i in range(4)
      ]
      return normal_reads, tumor_reads

    def _run_region(assign_from_normal: bool):
      options = deepvariant_pb2.MakeExamplesOptions()
      options.CopyFrom(self.options)
      options.phase_reads = True
      options.assign_phase_from_normal = assign_from_normal
      options.output_phase_info = True
      options.allele_counter_options.track_ref_reads = True
      options.allele_counter_options.normalize_reads = True
      options.main_sample_index = 1
      base_vc_opts = self.options.sample_options[0].variant_caller_options
      del options.sample_options[:]
      for role, sname in (('normal', 'normal'), ('tumor', 'tumor')):
        vc_opts = deepvariant_pb2.VariantCallerOptions()
        vc_opts.CopyFrom(base_vc_opts)
        vc_opts.min_count_snps = 2
        vc_opts.min_count_indels = 2
        vc_opts.min_fraction_snps = 0.1
        vc_opts.min_fraction_indels = 0.1
        vc_opts.min_fraction_multiplier = float('inf')
        vc_opts.ploidy = 2
        vc_opts.sample_name = sname
        vc_opts.track_ref_reads = True
        options.sample_options.append(
            deepvariant_pb2.SampleOptions(
                role=role,
                name=sname,
                reads_filenames=[f'{sname}.bam'],
                variant_caller_options=vc_opts,
                skip_output_generation=(role == 'normal'),
            )
        )
      processor = make_examples_core.RegionProcessor(options)
      processor._ref_reader = ref_reader
      processor.direct_phasing_cpp = processor._make_direct_phasing_obj()
      for sample, sample_reads in zip(processor.samples, _make_sample_reads()):
        sample.in_memory_sam_reader = make_examples_core.sam.InMemorySamReader(
            sample_reads
        )
        sample.variant_caller = (
            make_examples_core.very_sensitive_caller.VerySensitiveCaller(
                sample.options.variant_caller_options
            )
        )
      region = ranges.make_range('chr1', 100, 250)
      return processor.candidates_in_region(region, region_n=1)

    cands_on, _, phases_on, phased_count_on = _run_region(
        assign_from_normal=True
    )
    cands_off, _, _, _ = _run_region(assign_from_normal=False)

    # All 8 tumor reads carry 'REF' at all 4 phased normal het SNPs and are
    # projected onto the surviving REF haplotype (HP=1 or HP=2).
    tumor_phases = list(phases_on['tumor'].values())
    self.assertLen(tumor_phases, 8)
    self.assertEqual(set(tumor_phases), {tumor_phases[0]})
    self.assertIn(tumor_phases[0], (1, 2))
    # 4 phased normal SNPs + 1 inferred phased somatic tumor candidate at 172.
    self.assertEqual(phased_count_on, 5)
    self.assertEqual(
        cands_on['tumor'][0].variant.get_info(dv_constants.PHASED_GENOTYPE, []),
        [tumor_phases[0], tumor_phases[0]],
    )

    # Normal candidates' ref_support must not contain tumor REF reads at
    # normal-only het sites, and tumor's allele_frequency_at_position at
    # adjacent normal-only pos 170 must match assign_phase_from_normal=False.
    for norm_cand in cands_on['normal']:
      self.assertTrue(all(r.startswith('norm_') for r in norm_cand.ref_support))
    self.assertLen(cands_on['tumor'], 1)
    self.assertEqual(cands_on['tumor'][0].variant.start, 172)
    self.assertEqual(cands_on['tumor'][0].allele_frequency_at_position[170], 0)
    self.assertEqual(
        dict(cands_on['tumor'][0].allele_frequency_at_position),
        dict(cands_off['tumor'][0].allele_frequency_at_position),
    )

  def test_assign_phase_from_normal_conflicts_consensus_and_gap_blocks(self):
    """Tests conflict resolution, 80% consensus, and >10kb gap block splits."""
    processor = make_examples_core.RegionProcessor(self.options)
    processor.direct_phasing_cpp = mock.Mock()
    # Block 0: positions 100, 110, 120, 130, 140, 150 (all is_first_in_block=0).
    # Block 1: positions 20000, 20010 (gap > 10000 splits block even with
    # is_first_in_block=False; inverted orientation p1='C', p2='A').
    block0_positions = (100, 110, 120, 130, 140, 150)
    block1_positions = (20000, 20010)
    processor.direct_phasing_cpp.get_phased_variants.return_value = [
        mock.Mock(
            position=pos,
            phase_1_bases='A',
            phase_2_bases='C',
            is_first_in_block=False,
        )
        for pos in block0_positions
    ] + [
        mock.Mock(
            position=pos,
            phase_1_bases='C',
            phase_2_bases='A',
            is_first_in_block=False,
        )
        for pos in block1_positions
    ]

    # Build vote patterns per read:
    # - r_tie_1v1: 1 A, 1 C in Block 0 -> conflict -> 0
    # - r_reject_3v1: 3 A, 1 C in Block 0 (diff=2 <= 3, total=4 < 5) -> 0
    # - r_reject_4v2: 4 A, 2 C in Block 0 (diff=2 <= 3, 4/6 < 0.80) -> 0
    # - r_cons_p1_4v1: 4 A, 1 C in Block 0 (total=5, 4/5 == 0.80) -> 1
    # - r_cons_p2_1v4: 1 A, 4 C in Block 0 (total=5, 4/5 == 0.80) -> 2
    # - r_margin_5v1: 5 A, 1 C in Block 0 (diff=4 > 3, opp=1 <= 2) -> 1
    # - r_cross_block: 2 A + 2 C in Block 0 (total=4, conflicted -> 0) AND
    #   2 'A' (phase 2) in Block 1 (total=2, clean -> 2). Block 1 must win
    #   because resolved_phase != 0 takes priority over raw SNP count!
    alt_a_by_pos = {pos: [] for pos in block0_positions + block1_positions}
    alt_c_by_pos = {pos: [] for pos in block0_positions + block1_positions}

    alt_a_by_pos[100].append('r_tie_1v1/1')
    alt_c_by_pos[110].append('r_tie_1v1/1')

    for pos in (100, 110, 120):
      alt_a_by_pos[pos].append('r_reject_3v1/1')
    alt_c_by_pos[130].append('r_reject_3v1/1')

    for pos in (100, 110, 120, 130):
      alt_a_by_pos[pos].append('r_reject_4v2/1')
    for pos in (140, 150):
      alt_c_by_pos[pos].append('r_reject_4v2/1')

    for pos in (100, 110, 120, 130):
      alt_a_by_pos[pos].append('r_cons_p1_4v1/1')
    alt_c_by_pos[140].append('r_cons_p1_4v1/1')

    alt_a_by_pos[100].append('r_cons_p2_1v4/1')
    for pos in (110, 120, 130, 140):
      alt_c_by_pos[pos].append('r_cons_p2_1v4/1')

    for pos in (100, 110, 120, 130, 140):
      alt_a_by_pos[pos].append('r_margin_5v1/1')
    alt_c_by_pos[150].append('r_margin_5v1/1')

    for pos in (100, 110):
      alt_a_by_pos[pos].append('r_cross_block/1')
    for pos in (120, 130):
      alt_c_by_pos[pos].append('r_cross_block/1')
    for pos in (20000, 20010):
      alt_a_by_pos[pos].append('r_cross_block/1')

    normal_candidates = [
        self._make_candidate(
            'chr1',
            pos,
            alt_allele_read_names={
                'A': alt_a_by_pos[pos],
                'C': alt_c_by_pos[pos],
            },
        )
        for pos in block0_positions + block1_positions
    ]
    read_names = [
        'r_tie_1v1',
        'r_reject_3v1',
        'r_reject_4v2',
        'r_cons_p1_4v1',
        'r_cons_p2_1v4',
        'r_margin_5v1',
        'r_cross_block',
    ]
    reads = [
        mock.Mock(fragment_name=name, read_number=1) for name in read_names
    ]
    phases = processor.assign_phase_from_normal(normal_candidates, reads)
    self.assertEqual(phases, [0, 0, 0, 1, 2, 1, 2])

  def test_assign_phase_from_normal_filters_low_quality_bases(self):
    """Tests that is_low_quality bases are excluded from projection votes."""
    options = deepvariant_pb2.MakeExamplesOptions()
    options.CopyFrom(self.options)
    options.allele_counter_options.track_ref_reads = True
    options.allele_counter_options.read_requirements.min_base_quality = 10
    processor = make_examples_core.RegionProcessor(options)
    processor._ref_reader = fasta.InMemoryFastaReader([('chr1', 0, 'A' * 200)])
    processor.direct_phasing_cpp = mock.Mock()
    processor.direct_phasing_cpp.get_phased_variants.return_value = [
        mock.Mock(
            position=100,
            phase_1_bases='REF',
            phase_2_bases='C',
            is_first_in_block=False,
        ),
        mock.Mock(
            position=110,
            phase_1_bases='REF',
            phase_2_bases='C',
            is_first_in_block=False,
        ),
    ]

    # Position 100 is tracked in normal_candidate (with allele_support_ext and
    # ref_support_ext); position 110 is untracked in tumor so its REF reads come
    # from _get_tumor_ref_reads_at_positions.
    cand_100 = deep_variant_call_struct.DeepVariantCallStruct(
        variant=variant_struct.VariantStruct(reference_name='chr1', start=100),
        allele_support={
            'C': ['norm_c/1', 'r_lowq_alt/1', 'r_hiq_with_lowq_err/1']
        },
        ref_support=['norm_ref/1', 'r_lowq_ref/1'],
        allele_support_ext={
            'C': [
                deep_variant_call_struct.ReadSupportStruct(
                    read_name='norm_c/1', is_low_quality=False
                ),
                deep_variant_call_struct.ReadSupportStruct(
                    read_name='r_lowq_alt/1', is_low_quality=True
                ),
                deep_variant_call_struct.ReadSupportStruct(
                    read_name='r_hiq_with_lowq_err/1', is_low_quality=True
                ),
            ]
        },
        ref_support_ext=[
            deep_variant_call_struct.ReadSupportStruct(
                read_name='norm_ref/1', is_low_quality=False
            ),
            deep_variant_call_struct.ReadSupportStruct(
                read_name='r_lowq_ref/1', is_low_quality=True
            ),
        ],
    )
    cand_110 = deep_variant_call_struct.DeepVariantCallStruct(
        variant=variant_struct.VariantStruct(reference_name='chr1', start=110),
        allele_support={'C': ['norm_c/1']},
        ref_support=['norm_ref/1'],
        allele_support_ext={
            'C': [
                deep_variant_call_struct.ReadSupportStruct(
                    read_name='norm_c/1', is_low_quality=False
                )
            ]
        },
        ref_support_ext=[
            deep_variant_call_struct.ReadSupportStruct(
                read_name='norm_ref/1', is_low_quality=False
            )
        ],
    )

    # Tumor reads:
    # - r_lowq_alt: Q5 'C' at 100, Q5 'A' (REF) at 110 -> both low-Q -> HP=0
    # - r_lowq_ref: Q5 'A' (REF) at 100, Q5 'A' (REF) at 110 -> HP=0
    # - r_hiq_with_lowq_err: Q5 'C' error at 100 (ignored) + Q30 'A' (REF) at
    #   110 (via _get_tumor_ref_reads_at_positions) -> clean HP=1!
    r_lowq_alt = test_utils.make_read(
        'C' + 'A' * 19,
        chrom='chr1',
        start=100,
        cigar='20M',
        quals=[5] * 20,
        name='r_lowq_alt',
    )
    r_lowq_ref = test_utils.make_read(
        'A' * 20,
        chrom='chr1',
        start=100,
        cigar='20M',
        quals=[5] * 20,
        name='r_lowq_ref',
    )
    r_hiq_with_lowq_err = test_utils.make_read(
        'C' + 'A' * 19,
        chrom='chr1',
        start=100,
        cigar='20M',
        quals=[5] + [30] * 19,
        name='r_hiq_with_lowq_err',
    )
    region = ranges.make_range('chr1', 90, 130)
    phases = processor.assign_phase_from_normal(
        [cand_100, cand_110],
        [r_lowq_alt, r_lowq_ref, r_hiq_with_lowq_err],
        effective_region=region,
        tumor_tracked_positions={100},
    )
    self.assertEqual(phases, [0, 0, 1])

  def test_candidates_in_region_padded_projection_and_reverse_haplotypes(self):
    """Tests padded_region normal SNP projection and reverse_haplotypes."""
    ref_seq = 'A' * 300
    ref_reader = fasta.InMemoryFastaReader([('chr1', 0, ref_seq)])
    # Normal het SNPs sit ONLY in the left (110, 130) and right (220, 240)
    # padding outside region=[150, 200), while somatic SNV sits at 175 inside
    # region=[150, 200).
    het_offsets = (10, 30, 120, 140)  # Genomic positions 110, 130, 220, 240
    somatic_offset = 75  # Genomic position 175

    def _build_seq(substitutions):
      bases = list('A' * 150)
      for offset, base in substitutions.items():
        bases[offset] = base
      return ''.join(bases)

    normal_hap1_seq = _build_seq({})
    normal_hap2_seq = _build_seq({off: 'C' for off in het_offsets})
    tumor_hap2_som_seq = _build_seq(
        {**{off: 'C' for off in het_offsets}, somatic_offset: 'G'}
    )
    tumor_hap1_ref_seq = _build_seq({})

    def _run_padded(reverse_haplotypes: bool):
      options = deepvariant_pb2.MakeExamplesOptions()
      options.CopyFrom(self.options)
      options.phase_reads = True
      options.assign_phase_from_normal = True
      options.output_phase_info = True
      options.pic_options.reverse_haplotypes = reverse_haplotypes
      options.allele_counter_options.track_ref_reads = True
      options.allele_counter_options.normalize_reads = True
      options.main_sample_index = 1
      base_vc_opts = self.options.sample_options[0].variant_caller_options
      del options.sample_options[:]
      for role, sname in (('normal', 'normal'), ('tumor', 'tumor')):
        vc_opts = deepvariant_pb2.VariantCallerOptions()
        vc_opts.CopyFrom(base_vc_opts)
        vc_opts.min_count_snps = 2
        vc_opts.min_fraction_snps = 0.1
        vc_opts.min_fraction_multiplier = float('inf')
        vc_opts.ploidy = 2
        vc_opts.sample_name = sname
        vc_opts.track_ref_reads = True
        options.sample_options.append(
            deepvariant_pb2.SampleOptions(
                role=role,
                name=sname,
                reads_filenames=[f'{sname}.bam'],
                variant_caller_options=vc_opts,
                skip_output_generation=(role == 'normal'),
            )
        )
      processor = make_examples_core.RegionProcessor(options)
      processor._ref_reader = ref_reader
      processor.direct_phasing_cpp = processor._make_direct_phasing_obj()
      normal_reads = [
          test_utils.make_read(
              normal_hap1_seq,
              chrom='chr1',
              start=100,
              cigar='150M',
              quals=[30] * 150,
              name=f'nr1_{i}',
          )
          for i in range(5)
      ] + [
          test_utils.make_read(
              normal_hap2_seq,
              chrom='chr1',
              start=100,
              cigar='150M',
              quals=[30] * 150,
              name=f'nr2_{i}',
          )
          for i in range(5)
      ]
      tumor_reads = [
          test_utils.make_read(
              tumor_hap1_ref_seq,
              chrom='chr1',
              start=100,
              cigar='150M',
              quals=[30] * 150,
              name=f'tr_ref_{i}',
          )
          for i in range(5)
      ] + [
          test_utils.make_read(
              tumor_hap2_som_seq,
              chrom='chr1',
              start=100,
              cigar='150M',
              quals=[30] * 150,
              name=f'tr_som_{i}',
          )
          for i in range(5)
      ]
      for sample, sample_reads in zip(
          processor.samples, (normal_reads, tumor_reads)
      ):
        sample.in_memory_sam_reader = make_examples_core.sam.InMemorySamReader(
            sample_reads
        )
        sample.variant_caller = (
            make_examples_core.very_sensitive_caller.VerySensitiveCaller(
                sample.options.variant_caller_options
            )
        )
      region = ranges.make_range('chr1', 150, 200)
      padded_region = ranges.make_range('chr1', 100, 250)
      return processor.candidates_in_region(
          region, region_n=1, padded_region=padded_region
      )

    cands_fwd, _, phases_fwd, _ = _run_padded(reverse_haplotypes=False)
    cands_rev, _, phases_rev, _ = _run_padded(reverse_haplotypes=True)

    # Normal candidates were filtered to region=[150, 200) (0 candidates), yet
    # padded normal het SNPs at 110, 130, 220, 240 projected cleanly onto tumor!
    self.assertEmpty(cands_fwd['normal'])
    self.assertLen(cands_fwd['tumor'], 1)
    ref_hp_fwd = phases_fwd['tumor']['tr_ref_0/1']
    som_hp_fwd = phases_fwd['tumor']['tr_som_0/1']
    self.assertCountEqual([ref_hp_fwd, som_hp_fwd], [1, 2])

    # Under reverse_haplotypes=True, read phases and candidate ALT_PS/AD_HP1/2
    # flip cleanly between 1 and 2.
    self.assertEqual(phases_rev['tumor']['tr_ref_0/1'], 3 - ref_hp_fwd)
    self.assertEqual(phases_rev['tumor']['tr_som_0/1'], 3 - som_hp_fwd)
    self.assertEqual(
        cands_fwd['tumor'][0].variant.get_info(dv_constants.PHASED_GENOTYPE),
        [ref_hp_fwd, som_hp_fwd],
    )
    self.assertEqual(
        cands_rev['tumor'][0].variant.get_info(dv_constants.PHASED_GENOTYPE),
        [3 - ref_hp_fwd, 3 - som_hp_fwd],
    )

  def test_add_phasing_to_candidate_projection_and_reverse_haplotypes(self):
    """Tests use_projection_phasing count/ALT_PS and reverse_haplotypes swap."""
    processor = make_examples_core.RegionProcessor(self.options)
    processor.direct_phasing_cpp = mock.Mock()
    processor.direct_phasing_cpp.get_phased_variants.return_value = [
        mock.Mock(
            position=100,
            phase_1_bases='REF',
            phase_2_bases='G',
            is_first_in_block=True,
        )
    ]

    def _make_snp_and_indel():
      snp = deep_variant_call_struct.DeepVariantCallStruct(
          variant=variant_struct.VariantStruct(
              start=100,
              alternate_bases=['G'],
              calls=[variant_struct.VariantCallStruct()],
          ),
          ref_support_ext=[
              deep_variant_call_struct.ReadSupportStruct(read_name=f'r_ref_{i}')
              for i in range(5)
          ],
          allele_support={'G': [f'r_alt_{i}' for i in range(5)]},
      )
      indel = deep_variant_call_struct.DeepVariantCallStruct(
          variant=variant_struct.VariantStruct(
              start=120,
              alternate_bases=['AC'],
              calls=[variant_struct.VariantCallStruct()],
          ),
          ref_support_ext=[
              deep_variant_call_struct.ReadSupportStruct(read_name=f'r_ref_{i}')
              for i in range(5)
          ],
          allele_support={'AC': [f'r_alt_{i}' for i in range(5)]},
      )
      return snp, indel

    # 1. DirectPhasing mode with reverse_haplotypes=True: r_ref_* were flipped
    # to HP=2 and r_alt_* were flipped to HP=1. Directly phased SNP at 100 MUST
    # swap ALT_PS to [2, 1] so it agrees with AD_HP1=['0', '5'],
    # AD_HP2=['5', '0'], and inferred indel ALT_PS=[2, 1].
    reversed_read_phases = {
        **{f'r_ref_{i}': 2 for i in range(5)},
        **{f'r_alt_{i}': 1 for i in range(5)},
    }
    snp_rev, indel_rev = _make_snp_and_indel()
    direct_count = processor.add_phasing_to_candidate(
        [snp_rev, indel_rev],
        reversed_read_phases,
        use_projection_phasing=False,
        reverse_haplotypes=True,
    )
    self.assertEqual(direct_count, 1)
    self.assertEqual(
        snp_rev.variant.get_info(dv_constants.PHASED_GENOTYPE), [2, 1]
    )
    self.assertEqual(
        indel_rev.variant.get_info(dv_constants.PHASED_GENOTYPE), [2, 1]
    )
    self.assertEqual(
        snp_rev.variant.calls[0].info[
            dv_vcf_constants.DEEP_VARIANT_AD_HP1_FORMAT
        ],
        ['0', '5'],
    )
    self.assertEqual(
        snp_rev.variant.calls[0].info[
            dv_vcf_constants.DEEP_VARIANT_AD_HP2_FORMAT
        ],
        ['5', '0'],
    )

    # 2. Projection phasing mode (use_projection_phasing=True): ignores
    # direct_phasing_cpp.get_phased_variants(), infers phase for both candidates
    # from read_id_to_phase, and returns num_inferred_phased (2 phased + 0 for
    # unphased candidate).
    snp_proj, indel_proj = _make_snp_and_indel()
    unphased_cand = deep_variant_call_struct.DeepVariantCallStruct(
        variant=variant_struct.VariantStruct(
            start=140,
            alternate_bases=['T'],
            calls=[variant_struct.VariantCallStruct()],
        ),
        ref_support_ext=[],
        allele_support={'T': ['r_alt_0']},
    )
    proj_count = processor.add_phasing_to_candidate(
        [snp_proj, indel_proj, unphased_cand],
        reversed_read_phases,
        use_projection_phasing=True,
        reverse_haplotypes=True,
    )
    self.assertEqual(proj_count, 2)
    self.assertEqual(
        snp_proj.variant.get_info(dv_constants.PHASED_GENOTYPE), [2, 1]
    )
    self.assertEqual(
        unphased_cand.variant.get_info(dv_constants.PHASED_GENOTYPE), [0, 0]
    )

  def test_candidates_in_region_assign_phase_from_normal_phase_max_candidates(
      self,
  ):
    """Tests phase_max_candidates gating with assign_phase_from_normal."""
    options = deepvariant_pb2.MakeExamplesOptions()
    options.CopyFrom(self.options)
    options.phase_reads = True
    options.assign_phase_from_normal = True
    options.phase_max_candidates = 2
    options.allele_counter_options.track_ref_reads = True
    options.allele_counter_options.normalize_reads = False
    options.main_sample_index = 1
    del options.sample_options[:]
    for role, sname in (('normal', 'normal'), ('tumor', 'tumor')):
      options.sample_options.append(
          deepvariant_pb2.SampleOptions(
              role=role,
              name=sname,
              reads_filenames=[f'{sname}.bam'],
              skip_output_generation=(role == 'normal'),
          )
      )

    processor = make_examples_core.RegionProcessor(options)
    processor._make_allele_counter_for_region = mock.Mock(
        return_value=mock.Mock()
    )
    processor.direct_phasing_cpp = mock.Mock()
    # Simulate stale phased_variants left in direct_phasing_cpp from a prior
    # region; tumor must NOT read these if normal skipped phasing!
    processor.direct_phasing_cpp.get_phased_variants.return_value = [
        mock.Mock(
            position=pos,
            phase_1_bases='REF',
            phase_2_bases='C',
            is_first_in_block=False,
        )
        for pos in (110, 120)
    ]
    processor.direct_phasing_cpp.phase.return_value = [1, 2]

    norm_r1 = test_utils.make_read(
        'ACGTACGTAC', start=100, cigar='10M', quals=[30] * 10, name='nr1'
    )
    norm_r2 = test_utils.make_read(
        'ACGTACGTAC', start=100, cigar='10M', quals=[30] * 10, name='nr2'
    )
    tum_r1 = test_utils.make_read(
        'ACGTACGTAC', start=100, cigar='10M', quals=[30] * 10, name='tr1'
    )
    processor.samples[0].in_memory_sam_reader = mock.Mock()
    processor.samples[0].in_memory_sam_reader.query.return_value = [
        norm_r1,
        norm_r2,
    ]
    processor.samples[1].in_memory_sam_reader = mock.Mock()
    processor.samples[1].in_memory_sam_reader.query.return_value = [tum_r1]

    norm_cands_3 = [
        self._make_candidate(
            'chr20',
            pos,
            alt_allele_read_names={'C': ['nr2/1', 'tr1/1']},
            ref_read_names=['nr1/1'],
        )
        for pos in (110, 120, 130)
    ]
    tum_cands_1 = [
        self._make_candidate(
            'chr20', 115, alt_allele_read_names={'G': ['tr1/1']}
        )
    ]
    processor.samples[0].variant_caller = mock.Mock()
    processor.samples[0].variant_caller.get_candidate_positions.return_value = [
        110,
        120,
        130,
    ]
    processor.samples[0].variant_caller.calls_and_gvcfs.return_value = (
        norm_cands_3,
        [],
    )
    processor.samples[1].variant_caller = mock.Mock()
    processor.samples[1].variant_caller.get_candidate_positions.return_value = [
        115
    ]
    processor.samples[1].variant_caller.calls_and_gvcfs.return_value = (
        tum_cands_1,
        [],
    )

    # Case 1: len(normal)=3 > phase_max_candidates=2, len(tumor)=1 <= 2.
    # Normal skips direct_phasing_cpp.phase(), so tumor MUST skip projection
    # instead of reading stale phased_variants from direct_phasing_cpp.
    region = ranges.make_range('chr20', 100, 200)
    _, _, phases_case1, _ = processor.candidates_in_region(region, region_n=1)
    processor.direct_phasing_cpp.phase.assert_not_called()
    self.assertEqual(phases_case1['tumor']['tr1/1'], 0)

    # Case 2: len(normal)=2 <= phase_max_candidates=2, len(tumor)=3 > 2.
    # Normal is phased cleanly, so O(N) projection onto hypermutated tumor
    # still runs even though len(tumor) > phase_max_candidates.
    processor.samples[0].variant_caller.calls_and_gvcfs.return_value = (
        norm_cands_3[:2],
        [],
    )
    tum_cands_3 = [
        self._make_candidate(
            'chr20', pos, alt_allele_read_names={'G': ['tr1/1']}
        )
        for pos in (115, 125, 135)
    ]
    processor.samples[1].variant_caller.calls_and_gvcfs.return_value = (
        tum_cands_3,
        [],
    )
    _, _, phases_case2, _ = processor.candidates_in_region(region, region_n=2)
    processor.direct_phasing_cpp.phase.assert_called_once()
    self.assertEqual(phases_case2['tumor']['tr1/1'], 2)

  def test_add_phasing_to_candidate_populates_ad_hp(self):
    processor = make_examples_core.RegionProcessor(self.options)
    processor.direct_phasing_cpp = mock.Mock()
    processor.direct_phasing_cpp.get_phased_variants.return_value = []

    candidate = deep_variant_call_struct.DeepVariantCallStruct(
        variant=variant_struct.VariantStruct(
            alternate_bases=['A', 'C'],
            calls=[variant_struct.VariantCallStruct()],
        ),
        ref_support_ext=[
            deep_variant_call_struct.ReadSupportStruct(read_name='read1'),
            deep_variant_call_struct.ReadSupportStruct(read_name='read2'),
            deep_variant_call_struct.ReadSupportStruct(read_name='read3'),
        ],
        allele_support={
            'A': ['read4', 'read5'],
            'C': ['read6', 'read7'],
        },
    )

    read_id_to_phase = {
        'read1': 1,
        'read2': 2,
        'read3': 0,
        'read4': 1,
        'read5': 0,
        'read6': 2,
        'read7': 2,
    }

    processor.add_phasing_to_candidate([candidate], read_id_to_phase)

    # Check that AD_HP1 and AD_HP2 were set correctly
    # REF: read1 (HP1), read2 (HP2), read3 (HP0) -> HP1=1, HP2=1
    # ALT A: read4 (HP1), read5 (HP0) -> HP1=1, HP2=0
    # ALT C: read6 (HP2), read7 (HP2) -> HP1=0, HP2=2
    # Expect AD_HP1 = [1, 1, 0]
    # Expect AD_HP2 = [1, 0, 2]

    self.assertEqual(
        candidate.variant.calls[0].info[
            dv_vcf_constants.DEEP_VARIANT_AD_HP1_FORMAT
        ],
        ['1', '1', '0'],
    )
    self.assertEqual(
        candidate.variant.calls[0].info[
            dv_vcf_constants.DEEP_VARIANT_AD_HP2_FORMAT
        ],
        ['1', '0', '2'],
    )

  def test_add_phasing_to_candidate_methylation_ref_site(self):
    processor = make_examples_core.RegionProcessor(self.options)
    processor.direct_phasing_cpp = mock.Mock()
    processor.direct_phasing_cpp.get_phased_variants.return_value = []

    candidate = deep_variant_call_struct.DeepVariantCallStruct(
        variant=variant_struct.VariantStruct(
            alternate_bases=['.'],
            calls=[variant_struct.VariantCallStruct()],
        ),
        ref_support_ext=[
            deep_variant_call_struct.ReadSupportStruct(read_name='read1'),
            deep_variant_call_struct.ReadSupportStruct(read_name='read2'),
        ],
        allele_support={},
    )
    read_id_to_phase = {'read1': 1, 'read2': 1}

    processor.add_phasing_to_candidate([candidate], read_id_to_phase)

    self.assertEqual(
        candidate.variant.calls[0].info[
            dv_vcf_constants.DEEP_VARIANT_AD_HP1_FORMAT
        ],
        ['2', '0'],
    )
    self.assertEqual(
        candidate.variant.calls[0].info[
            dv_vcf_constants.DEEP_VARIANT_AD_HP2_FORMAT
        ],
        ['0', '0'],
    )

  def test_can_realign_with_pangenome_sample(self):
    sample = mock.Mock()
    sample.in_memory_sam_reader = mock.Mock()
    sample.options.role = 'pangenome'

    # DeBruijnGraph mode skips pangenome reads
    self.assertFalse(self.processor.can_realign(sample, allow_pangenome=False))
    self.assertTrue(self.processor.can_realign(sample, allow_pangenome=True))

  @parameterized.parameters(
      ('/no_dir/graph.gbz', '', 'graph.gbz.db', True, False, 0, 32, False),
      (
          '/no_dir/graph.gbz',
          '/no_dir/custom.db',
          'custom.db',
          True,
          False,
          32,
          32,
          False,
      ),
      (
          '/no_dir/graph.gbz',
          '/no_dir/custom_no_ext',
          'custom_no_ext.db',
          True,
          False,
          0,
          465,
          False,
      ),
      (
          '/no_dir/graph.gbz.db',
          '',
          '/no_dir/graph.gbz.db',
          False,
          False,
          32,
          32,
          False,
      ),
      ('/no_dir/graph.db', '', '/no_dir/graph.db', False, False, 32, 33, True),
      ('graph.gbz', '', 'graph.gbz.db', False, True, 32, 89, True),
  )
  def test_make_sam_readers_gbz_base(
      self,
      reads_filename,
      gbz_base_db,
      expected_db_name,
      expect_construct,
      create_existing_db,
      max_pangenome_haplotypes,
      actual_haplotypes,
      expect_haplotype_error,
  ):
    """Verifies _make_sam_readers routes .gbz and .db inputs to GbzBaseReader.

    Checks `reads_filename` and `gbz_base_db` resolve to `expected_db_name`,
    constructing iff `expect_construct` (skipped when `create_existing_db`),
    and enforces `max_pangenome_haplotypes` when > 0.
    """
    if create_existing_db:
      tmp_dir = self.create_tempdir()
      reads_filename = os.path.join(tmp_dir.full_path, reads_filename)
      expected_db = tmp_dir.create_file(expected_db_name).full_path
    elif expect_construct:
      expected_db = os.path.join(tempfile.gettempdir(), expected_db_name)
    else:
      expected_db = expected_db_name

    self.processor.options.gbz_base_db = gbz_base_db
    self.processor.options.ref_name_pangenome = 'GRCh38'
    self.processor.options.ref_chrom_prefix = 'chr'
    self.processor.options.allele_counter_options.partition_size = 1000
    self.processor.options.max_pangenome_haplotypes = max_pangenome_haplotypes

    expected_tmp_db = f'{expected_db}.tmp.{os.getpid()}'
    with (
        mock.patch.object(
            gbz_base_reader, 'construct_db', autospec=True
        ) as mock_construct_db,
        mock.patch.object(
            gbz_base_reader, 'GbzBaseReader', autospec=True
        ) as mock_gbz_reader,
        mock.patch.object(os, 'replace', autospec=True) as mock_replace,
    ):
      mock_gbz_reader.return_value.num_haplotypes.return_value = (
          actual_haplotypes
      )
      if expect_haplotype_error:
        with self.assertRaisesRegex(
            ValueError,
            rf'contains {actual_haplotypes} non-reference haplotypes, which'
            rf' exceeds --max_pangenome_haplotypes={max_pangenome_haplotypes}\.'
            r' Use a subsampled graph, or pass --max_pangenome_haplotypes=0',
        ):
          self.processor._make_sam_readers(
              [reads_filename], downsample_fraction=1.0
          )
        mock_gbz_reader.return_value.close.assert_called_once()
        return

      readers = self.processor._make_sam_readers(
          [reads_filename], downsample_fraction=1.0
      )
      self.assertIsNotNone(readers)
      self.assertLen(readers, 1)
      if expect_construct:
        mock_construct_db.assert_called_once_with(
            reads_filename, expected_tmp_db
        )
        mock_replace.assert_called_once_with(expected_tmp_db, expected_db)
      else:
        mock_construct_db.assert_not_called()
        mock_replace.assert_not_called()
      mock_gbz_reader.assert_called_once_with(
          db_path=expected_db,
          sample_name='GRCh38',
          context=1000,
          chrom_prefix='chr',
      )

  def test_candidates_in_region_without_include_gvcfs_skips_gvcfs(self):
    self.options.gvcf_filename = 'foo.vcf'
    main_sample = self.processor.samples[0]
    main_sample.in_memory_sam_reader.query.return_value = ['read1']
    self.add_mock('_make_allele_counter_for_region', retval=mock.Mock())
    main_sample.variant_caller = mock.Mock()
    main_sample.variant_caller.calls_and_gvcfs.return_value = (['variant'], [])

    self.processor.candidates_in_region(self.region, include_gvcfs=False)

    call = main_sample.variant_caller.calls_and_gvcfs.call_args
    self.assertFalse(call.kwargs['include_gvcfs'])

  def test_label_candidates_downsample_classes_uses_random_seed(self):
    candidates = []
    labels = []
    for i in range(50):
      candidate = deep_variant_call_struct.DeepVariantCallStruct(
          variant=variant_struct.VariantStruct(
              reference_name='chr20',
              start=10000000 + i,
              end=10000001 + i,
              reference_bases='A',
              alternate_bases=['T'],
          )
      )
      candidates.append(candidate)

      label = mock.MagicMock()
      label.is_confident = True
      label.get_class.return_value = 0 if i < 40 else 2
      labels.append(label)

    def _run_with_context(
        seed: int,
        region=None,
        downsample_fraction: float = 1.0,
        bam_fname: str = 'sample.bam',
        reads_filenames: list[str] | None = None,
        run_prior_region: bool = False,
    ) -> list[int]:
      options = deepvariant_pb2.MakeExamplesOptions()
      options.CopyFrom(self.options)
      options.mode = deepvariant_pb2.MakeExamplesOptions.TRAINING
      options.random_seed = seed
      options.bam_fname = bam_fname
      options.sample_options[0].downsample_fraction = downsample_fraction
      if reads_filenames is not None:
        options.sample_options[0].reads_filenames[:] = reads_filenames
      options.downsample_classes[:] = [0.5, 1.0, 1.0]
      processor = make_examples_core.RegionProcessor(options)
      mock_labeler = mock.MagicMock()
      mock_labeler.label_variants.return_value = labels
      processor._labeler = mock_labeler
      target_region = region if region is not None else self.region
      if run_prior_region:
        prior_region = ranges.parse_literal('chr20:9,000,000-9,000,100')
        list(processor.label_candidates(candidates, prior_region, None))
      kept = list(processor.label_candidates(candidates, target_region, None))
      return [c.variant.start for c, _ in kept]

    kept_seed_42_a = _run_with_context(42)
    kept_seed_42_b = _run_with_context(42, run_prior_region=True)
    kept_seed_99 = _run_with_context(99)
    kept_ds_06 = _run_with_context(42, downsample_fraction=0.6)
    kept_other_bam = _run_with_context(42, bam_fname='purity_0.20.bam')
    kept_other_region = _run_with_context(
        42, region=ranges.parse_literal('chr20:10,001,000-10,001,100')
    )
    kept_prefixed_path = _run_with_context(
        42, reads_filenames=['/some/dir/HG002.bam']
    )
    kept_staged_path = _run_with_context(42, reads_filenames=['HG002.bam'])

    # Reproducible and invariant to prior regions processed on the same shard.
    self.assertEqual(kept_seed_42_a, kept_seed_42_b)
    # Invariant to directory prefix of reads_filenames (uses basename).
    self.assertEqual(kept_prefixed_path, kept_staged_path)
    # Different seeds, read-downsample tiers, BAMs, and regions draw distinct
    # random subsets.
    self.assertNotEqual(kept_seed_42_a, kept_seed_99)
    self.assertNotEqual(kept_seed_42_a, kept_ds_06)
    self.assertNotEqual(kept_seed_42_a, kept_other_bam)
    self.assertNotEqual(kept_seed_42_a, kept_other_region)
    # Class 2 candidates (indices 40..49) have downsample rate 1.0 and are
    # always retained regardless of seed or context.
    for i in range(40, 50):
      self.assertIn(10000000 + i, kept_seed_42_a)
      self.assertIn(10000000 + i, kept_seed_99)
      self.assertIn(10000000 + i, kept_ds_06)

  def test_candidates_in_region_random_reverse_haplotypes_deterministic(self):
    """Tests deterministic per-region haplotype reversal with random_seed."""
    self.options.phase_reads = True
    self.options.pic_options.random_reverse_haplotypes = True
    self.options.pic_options.reverse_haplotypes = False

    main_sample = self.processor.samples[0]
    mock_ac = mock.Mock()
    self.add_mock('_make_allele_counter_for_region', retval=mock_ac)
    mock_vc = mock.Mock()
    mock_vc.calls_and_gvcfs.return_value = ([], [])
    main_sample.variant_caller = mock_vc

    self.processor.direct_phasing_cpp = mock.Mock()
    self.processor.direct_phasing_cpp.phase.return_value = [1, 2, 0]

    def _run_regions(seed: int) -> list[tuple[int, int, int]]:
      self.options.random_seed = seed
      results = []
      for i in range(40):
        region = ranges.parse_literal(
            f'chr20:{10_000_000 + i * 1000}-{10_000_000 + (i + 1) * 1000}'
        )
        r1 = test_utils.make_read(
            'ACGTACGTAC', start=100, cigar='10M', quals=[30] * 10, name='r1'
        )
        r2 = test_utils.make_read(
            'ACGTACGTAC', start=100, cigar='10M', quals=[30] * 10, name='r2'
        )
        r0 = test_utils.make_read(
            'ACGTACGTAC', start=100, cigar='10M', quals=[30] * 10, name='r0'
        )
        main_sample.in_memory_sam_reader.query.return_value = [r1, r2, r0]
        _, _, read_phases_by_sample, _ = self.processor.candidates_in_region(
            region
        )
        phases = read_phases_by_sample['main_sample']
        results.append((
            phases[f'{r1.fragment_name}/{r1.read_number}'],
            phases[f'{r2.fragment_name}/{r2.read_number}'],
            phases[f'{r0.fragment_name}/{r0.read_number}'],
        ))
      return results

    run1_seed42 = _run_regions(42)
    run2_seed42 = _run_regions(42)
    run_seed99 = _run_regions(99)

    # Same seed is 100% deterministic.
    self.assertEqual(run1_seed42, run2_seed42)
    # Different seed produces a different regional flip sequence.
    self.assertNotEqual(run1_seed42, run_seed99)
    # Unphased reads (HP=0) remain 0, while phased reads are either (1, 2, 0)
    # or flipped (2, 1, 0), and both states occur across the 40 regions.
    self.assertTrue(all(p in [(1, 2, 0), (2, 1, 0)] for p in run1_seed42))
    num_flipped = sum(1 for p in run1_seed42 if p == (2, 1, 0))
    self.assertBetween(num_flipped, 8, 32)

  def test_candidates_in_region_random_reverse_haplotypes_without_phase_reads(
      self,
  ):
    """Tests per-region HP tag reversal when phase_reads=False (pre-phased BAM)."""
    self.options.phase_reads = False
    self.options.pic_options.random_reverse_haplotypes = True
    self.options.pic_options.reverse_haplotypes = False

    main_sample = self.processor.samples[0]
    mock_ac = mock.Mock()
    self.add_mock('_make_allele_counter_for_region', retval=mock_ac)
    mock_vc = mock.Mock()
    mock_vc.calls_and_gvcfs.return_value = ([], [])
    main_sample.variant_caller = mock_vc

    self.options.random_seed = 42
    results = []
    for i in range(40):
      region = ranges.parse_literal(
          f'chr20:{10_000_000 + i * 1000}-{10_000_000 + (i + 1) * 1000}'
      )
      r1 = test_utils.make_read(
          'ACGTACGTAC', start=100, cigar='10M', quals=[30] * 10, name='r1'
      )
      make_examples_core.read_info_utils.add_info_int(r1, 'HP', 1)
      r2 = test_utils.make_read(
          'ACGTACGTAC', start=100, cigar='10M', quals=[30] * 10, name='r2'
      )
      make_examples_core.read_info_utils.add_info_int(r2, 'HP', 2)
      r0 = test_utils.make_read(
          'ACGTACGTAC', start=100, cigar='10M', quals=[30] * 10, name='r0'
      )
      make_examples_core.read_info_utils.add_info_int(r0, 'HP', 0)
      main_sample.in_memory_sam_reader.query.return_value = [r1, r2, r0]
      self.processor.candidates_in_region(region)
      pass1_tuple = (
          make_examples_core.read_info_utils.get_info_int(r1, 'HP', index=0),
          make_examples_core.read_info_utils.get_info_int(r2, 'HP', index=0),
          make_examples_core.read_info_utils.get_info_int(r0, 'HP', index=0),
      )
      results.append(pass1_tuple)

    self.assertTrue(all(p in [(1, 2, 0), (2, 1, 0)] for p in results))
    num_flipped = sum(1 for p in results if p == (2, 1, 0))
    self.assertBetween(num_flipped, 8, 32)

  def test_make_labeler_from_options_haplotype_labeler_v2(self):
    options = deepvariant_pb2.MakeExamplesOptions()
    options.CopyFrom(self.options)
    options.mode = deepvariant_pb2.MakeExamplesOptions.TRAINING
    options.labeler_algorithm = (
        deepvariant_pb2.MakeExamplesOptions.HAPLOTYPE_LABELER_V2
    )
    options.confident_regions_filename = testdata.CONFIDENT_REGIONS_BED

    processor = make_examples_core.RegionProcessor(options)
    processor._ref_reader = self.ref_reader
    processor.calling_regions = ranges.RangeSet([self.region])
    labeler = processor._make_labeler_from_options()
    self.assertIsInstance(labeler, haplotype_labeler_v2.HaplotypeLabeler)


class AnnotateTandemDuplicationsTest(parameterized.TestCase):
  """Tests for annotate_tandem_duplications in make_examples_core."""

  def _make_candidate(self, chrom, start, ref, alts):
    """Creates a DeepVariantCallStruct with the given variant."""
    return deep_variant_call_struct.DeepVariantCallStruct(
        variant=variant_struct.VariantStruct(
            reference_name=chrom,
            start=start,
            end=start + len(ref),
            reference_bases=ref,
            alternate_bases=list(alts),
        )
    )

  def _make_ref_reader(self, chrom, start, bases):
    """Creates an InMemoryFastaReader with given bases."""
    return fasta.InMemoryFastaReader([(chrom, start, bases)])

  def test_tandem_dup_insertion_labeled(self):
    """5bp insertion matching reference after variant -> IS_TANDEM_DUP=True."""
    # Reference: chr1 pos 100: A ACGTG ACGTG ZZZZZ
    # Variant: pos 100, REF=A, ALT=AACGTG (5bp inserted = 'ACGTG')
    # ref after pos 101 = 'ACGTG' -> tandem dup!
    ref_reader = self._make_ref_reader('chr1', 99, 'XAACGTGACGTGZZZZZ')
    candidate = self._make_candidate('chr1', 100, 'A', ['AACGTG'])
    make_examples_core.annotate_tandem_duplications([candidate], ref_reader)
    self.assertTrue(candidate.variant.get_info('IS_TANDEM_DUP'))

  def test_non_tandem_insertion_not_labeled(self):
    """5bp insertion NOT matching reference -> no label."""
    # Inserted seq = 'XYZWV', ref after pos 101 = 'GGGGG' -> NOT a tandem dup.
    ref_reader = self._make_ref_reader('chr1', 99, 'XAGGGGGGGGGZZZZZ')
    candidate = self._make_candidate('chr1', 100, 'A', ['AXYZWV'])
    make_examples_core.annotate_tandem_duplications([candidate], ref_reader)
    self.assertNotIn('IS_TANDEM_DUP', candidate.variant.info)

  def test_short_tandem_dup_not_labeled(self):
    """Insertions < 5bp are excluded even if they match adjacent reference."""
    # 1bp insertion: A -> AA (homopolymer expansion)
    ref_reader_1bp = self._make_ref_reader('chr1', 99, 'XAAZZZZZ')
    c1 = self._make_candidate('chr1', 100, 'A', ['AA'])

    # 4bp insertion: A -> AACGT, ref after = 'ACGT' (matches, but too short)
    ref_reader_4bp = self._make_ref_reader('chr1', 99, 'XAACGTZZZZZ')
    c4 = self._make_candidate('chr1', 100, 'A', ['AACGT'])

    make_examples_core.annotate_tandem_duplications([c1], ref_reader_1bp)
    make_examples_core.annotate_tandem_duplications([c4], ref_reader_4bp)

    self.assertNotIn('IS_TANDEM_DUP', c1.variant.info)
    self.assertNotIn('IS_TANDEM_DUP', c4.variant.info)

  def test_snp_not_labeled(self):
    """SNP -> never labeled as tandem dup."""
    ref_reader = self._make_ref_reader('chr1', 99, 'XAACGTGZZZZZ')
    candidate = self._make_candidate('chr1', 100, 'A', ['T'])
    make_examples_core.annotate_tandem_duplications([candidate], ref_reader)
    self.assertNotIn('IS_TANDEM_DUP', candidate.variant.info)

  def test_deletion_not_labeled(self):
    """Deletion -> never labeled as tandem dup."""
    ref_reader = self._make_ref_reader('chr1', 99, 'XATCGWVZZZZZ')
    candidate = self._make_candidate('chr1', 100, 'ATCGWV', ['A'])
    make_examples_core.annotate_tandem_duplications([candidate], ref_reader)
    self.assertNotIn('IS_TANDEM_DUP', candidate.variant.info)

  def test_multiple_candidates_mixed(self):
    """Multiple candidates: only the >= 5bp tandem dup gets labeled."""
    # Reference has enough bases for all candidates.
    ref_reader = self._make_ref_reader(
        'chr1', 99, 'XAACGTGACGTGZZZZZZZZZZZZZZZZZZZ'
    )
    # 5bp tandem dup insertion at pos 100 (ACGTG matches ref after)
    c1 = self._make_candidate('chr1', 100, 'A', ['AACGTG'])
    # 5bp non-tandem insertion at pos 106
    c2 = self._make_candidate('chr1', 106, 'A', ['AXYZWV'])
    # SNP at pos 112
    c3 = self._make_candidate('chr1', 112, 'Z', ['A'])

    make_examples_core.annotate_tandem_duplications([c1, c2, c3], ref_reader)

    self.assertTrue(c1.variant.get_info('IS_TANDEM_DUP'))
    self.assertNotIn('IS_TANDEM_DUP', c2.variant.info)
    self.assertNotIn('IS_TANDEM_DUP', c3.variant.info)

  def test_case_insensitive_matching(self):
    """Tandem dup matching is case-insensitive."""
    ref_reader = self._make_ref_reader('chr1', 99, 'XAacgtgZZZZZZZ')
    candidate = self._make_candidate('chr1', 100, 'A', ['AACGTG'])
    make_examples_core.annotate_tandem_duplications([candidate], ref_reader)
    self.assertTrue(candidate.variant.get_info('IS_TANDEM_DUP'))

  def test_near_tandem_dup_labeled(self):
    """12bp insertion with ~75% match -> IS_NEAR_TANDEM_DUP=True."""
    # Reference after pos 101: 'ACGTACGTACGT' (12bp)
    # Inserted seq:             'ACGTACGTAXXX' (9/12 = 75% match)
    ref_reader = self._make_ref_reader(
        'chr1', 99, 'XAACGTACGTACGTZZZZZZZZZZZZZ'
    )
    candidate = self._make_candidate('chr1', 100, 'A', ['AACGTACGTAXXX'])
    make_examples_core.annotate_tandem_duplications([candidate], ref_reader)
    # Should NOT be labeled as exact tandem dup.
    self.assertNotIn('IS_TANDEM_DUP', candidate.variant.info)
    # Should be labeled as near-tandem dup.
    self.assertTrue(candidate.variant.get_info('IS_NEAR_TANDEM_DUP'))

  def test_exact_tandem_dup_not_also_near_tandem(self):
    """Exact tandem dup -> IS_TANDEM_DUP only, not IS_NEAR_TANDEM_DUP."""
    # 12bp exact match insertion.
    ref_reader = self._make_ref_reader(
        'chr1', 99, 'XAACGTACGTACGTACGTACGTACGTZZZZZZZZZZZZZ'
    )
    candidate = self._make_candidate('chr1', 100, 'A', ['AACGTACGTACGT'])
    make_examples_core.annotate_tandem_duplications([candidate], ref_reader)
    self.assertTrue(candidate.variant.get_info('IS_TANDEM_DUP'))
    self.assertNotIn('IS_NEAR_TANDEM_DUP', candidate.variant.info)

  def test_near_tandem_dup_short_insertion_not_labeled(self):
    """10bp insertion (not > 10bp) -> not labeled as near-tandem dup."""
    # 10bp insertion with ~80% match, but too short (needs > 10bp = 11bp).
    ref_reader = self._make_ref_reader('chr1', 99, 'XAACGTACGTACZZZZZZZZZZZZZ')
    candidate = self._make_candidate(
        'chr1', 100, 'A', ['AACGTACGTXX']  # 10bp ins, 8/10 = 80% match
    )
    make_examples_core.annotate_tandem_duplications([candidate], ref_reader)
    self.assertNotIn('IS_TANDEM_DUP', candidate.variant.info)
    self.assertNotIn('IS_NEAR_TANDEM_DUP', candidate.variant.info)

  def test_candidates_tsv_single_sample(self):
    """Tests writing candidate variants to TSV for single-sample (DeepVariant)."""
    tsv_path = test_utils.test_tmpfile('candidates_single.tsv')
    options = deepvariant_pb2.MakeExamplesOptions(
        candidates_tsv=tsv_path,
        deterministic_serialization=True,
        sample_options=[deepvariant_pb2.SampleOptions(role='reads')],
    )
    candidate = self._make_candidate('chr1', 100, 'A', ['T'])
    call = variant_struct.VariantCallStruct(
        info={
            'DP': ['50'],
            'AD': ['35', '15'],
            'VAF': ['0.3000'],
        }
    )
    candidate.variant.add_call(call)

    label = mock.MagicMock()
    label.is_confident = True
    label.label_for_alt_alleles.return_value = 2

    writer = make_examples_core.OutputsWriter(options)
    writer.write_candidate_tsv(candidate, label)
    writer.close_all()

    with open(tsv_path, 'r') as f:
      lines = f.readlines()
    self.assertLen(lines, 2)
    self.assertEqual(
        lines[0].strip(),
        'chrom\tstart\tend\tref\talt\tvar_type\tlabel\tis_confident\tdp\tad\tvaf',
    )
    self.assertEqual(
        lines[1].strip(),
        'chr1\t100\t101\tA\tT\tSNP\t2\t1\t50\t15\t0.3000',
    )

  def test_candidates_tsv(self):
    """Tests writing candidate variants to TSV via OutputsWriter for somatic."""
    tsv_path = test_utils.test_tmpfile('candidates.tsv')
    options = deepvariant_pb2.MakeExamplesOptions(
        candidates_tsv=tsv_path,
        deterministic_serialization=True,
        sample_options=[
            deepvariant_pb2.SampleOptions(role='normal'),
            deepvariant_pb2.SampleOptions(role='tumor'),
        ],
    )
    candidate = self._make_candidate('chr1', 100, 'A', ['T'])
    call = variant_struct.VariantCallStruct(
        info={
            'DP': ['50'],
            'AD': ['35', '15'],
            'VAF': ['0.3000'],
            'NDP': ['40'],
            'NAD': ['39', '1'],
            'NAF': ['0.0250'],
        }
    )
    candidate.variant.add_call(call)

    label = mock.MagicMock()
    label.is_confident = True
    label.label_for_alt_alleles.return_value = 2

    # Test zero depths and frequencies (e.g. dp=0, ndp=0)
    candidate_zero = self._make_candidate('chr1', 200, 'G', ['C'])
    call_zero = variant_struct.VariantCallStruct(
        info={
            'DP': ['0'],
            'AD': ['0', '0'],
            'VAF': ['0.0000'],
            'NDP': ['0'],
            'NAD': ['0', '0'],
            'NAF': ['0.0000'],
        }
    )
    candidate_zero.variant.add_call(call_zero)

    label_zero = mock.MagicMock()
    label_zero.is_confident = False
    label_zero.label_for_alt_alleles.return_value = 0

    writer = make_examples_core.OutputsWriter(options)
    writer.write_candidate_tsv(candidate, label)
    writer.write_candidate_tsv(candidate_zero, label_zero)
    writer.close_all()

    with open(tsv_path, 'r') as f:
      lines = f.readlines()
    self.assertLen(lines, 3)
    self.assertEqual(
        lines[0].strip(),
        'chrom\tstart\tend\tref\talt\tvar_type\tlabel\tis_confident\tdp\tad\tvaf\tndp\tnad\tnaf',
    )
    self.assertEqual(
        lines[1].strip(),
        'chr1\t100\t101\tA\tT\tSNP\t2\t1\t50\t15\t0.3000\t40\t1\t0.0250',
    )
    self.assertEqual(
        lines[2].strip(),
        'chr1\t200\t201\tG\tC\tSNP\t0\t0\t0\t0\t0.0000\t0\t0\t0.0000',
    )

  def test_candidates_tsv_gzip(self):
    """Tests writing candidate variants to gzipped TSV via OutputsWriter."""
    tsv_gz_path = test_utils.test_tmpfile('candidates.tsv.gz')
    options = deepvariant_pb2.MakeExamplesOptions(
        candidates_tsv=tsv_gz_path,
        deterministic_serialization=True,
        sample_options=[
            deepvariant_pb2.SampleOptions(role='normal'),
            deepvariant_pb2.SampleOptions(role='tumor'),
        ],
    )
    candidate = self._make_candidate('chr2', 500, 'C', ['G'])
    call = variant_struct.VariantCallStruct(
        info={
            'DP': ['30'],
            'AD': ['20', '10'],
            'VAF': ['0.3333'],
            'NDP': ['25'],
            'NAD': ['25', '0'],
            'NAF': ['0.0000'],
        }
    )
    candidate.variant.add_call(call)

    label = mock.MagicMock()
    label.is_confident = True
    label.label_for_alt_alleles.return_value = 1

    writer = make_examples_core.OutputsWriter(options)
    writer.write_candidate_tsv(candidate, label)
    writer.close_all()

    with gzip.open(tsv_gz_path, 'rt') as f:
      lines = f.readlines()
    self.assertLen(lines, 2)
    self.assertEqual(
        lines[0].strip(),
        'chrom\tstart\tend\tref\talt\tvar_type\tlabel\tis_confident\tdp\tad\tvaf\tndp\tnad\tnaf',
    )
    self.assertEqual(
        lines[1].strip(),
        'chr2\t500\t501\tC\tG\tSNP\t1\t1\t30\t10\t0.3333\t25\t0\t0.0000',
    )


class UniformDownsampleReadsPerRegionTest(parameterized.TestCase):
  """Tests for per-region uniform read downsampling U(min, max)."""

  def _make_processor_for_uniform_downsampling(
      self,
      random_seed: int = 42,
      min_frac: float = 0.2,
      max_frac: float = 0.8,
  ) -> make_examples_core.RegionProcessor:
    options = make_examples.default_options(add_flags=False)
    options.reference_filename = testdata.CHR20_FASTA
    options.random_seed = random_seed
    options.max_reads_per_partition = 0
    options.sample_options[0].role = 'tumor'
    options.sample_options[0].reads_filenames[:] = ['tumor.bam']
    options.sample_options[0].downsample_fraction = 0.0
    options.sample_options[0].downsample_fraction_min = min_frac
    options.sample_options[0].downsample_fraction_max = max_frac
    return make_examples_core.RegionProcessor(options)

  def test_uniform_downsampling_is_deterministic_and_varies_by_region(self):
    reads = [
        test_utils.make_read(
            'ACGTACGT', start=10, cigar='8M', quals=[30] * 8, name=f'r_{i}'
        )
        for i in range(200)
    ]
    fake_reader = mock.Mock()
    fake_reader.query.side_effect = lambda region: list(reads)

    processor1 = self._make_processor_for_uniform_downsampling(
        random_seed=12345, min_frac=0.1, max_frac=0.9
    )
    processor2 = self._make_processor_for_uniform_downsampling(
        random_seed=12345, min_frac=0.1, max_frac=0.9
    )
    processor_diff_seed = self._make_processor_for_uniform_downsampling(
        random_seed=99999, min_frac=0.1, max_frac=0.9
    )

    sample_opts = processor1.options.sample_options[0]
    counts_p1 = []
    counts_p2 = []
    counts_diff = []
    names_p1 = []
    names_p2 = []
    names_diff = []
    for i in range(15):
      region = ranges.parse_literal(f'chr20:{1000 + i * 100}-{1100 + i * 100}')
      res1 = processor1.region_reads_norealign(
          region=region,
          sam_readers=[fake_reader],
          reads_filenames=['tumor.bam'],
          sample_options=sample_opts,
      )
      res2 = processor2.region_reads_norealign(
          region=region,
          sam_readers=[fake_reader],
          reads_filenames=['tumor.bam'],
          sample_options=sample_opts,
      )
      res_diff = processor_diff_seed.region_reads_norealign(
          region=region,
          sam_readers=[fake_reader],
          reads_filenames=['tumor.bam'],
          sample_options=processor_diff_seed.options.sample_options[0],
      )
      names1 = [r.fragment_name for r in res1]
      names2 = [r.fragment_name for r in res2]
      names_d = [r.fragment_name for r in res_diff]
      self.assertEqual(names1, names2)
      names_p1.append(names1)
      names_p2.append(names2)
      names_diff.append(names_d)
      counts_p1.append(len(res1))
      counts_p2.append(len(res2))
      counts_diff.append(len(res_diff))

    self.assertEqual(names_p1, names_p2)
    self.assertNotEqual(names_p1, names_diff)
    self.assertEqual(counts_p1, counts_p2)
    self.assertNotEqual(counts_p1, counts_diff)
    # Different regions draw different keep probabilities from U(0.1, 0.9).
    self.assertGreater(len(set(counts_p1)), 3)
    for c in counts_p1:
      self.assertGreater(c, 0)
      self.assertLess(c, 200)

  def test_perform_read_realignment_uniform_downsampling(
      self,
  ):
    reads = [
        test_utils.make_read(
            'ACGTACGT',
            chrom='chr20',
            start=1000,
            cigar='8M',
            quals=[30] * 8,
            name=f'r_{i}',
        )
        for i in range(100)
    ]
    fake_reader = mock.Mock()
    fake_reader.query.side_effect = lambda region: list(reads)

    processor = self._make_processor_for_uniform_downsampling(
        random_seed=42, min_frac=0.3, max_frac=0.7
    )
    processor.options.realigner_enabled = False
    sample = processor.samples[0]
    sample.sam_readers = [fake_reader]
    sample.in_memory_sam_reader = make_examples_core.sam.InMemorySamReader([])

    region = ranges.parse_literal('chr20:1000-1100')
    num_reads_pass1, has_realigned_pass1 = processor.perform_read_realignment(
        region
    )
    self.assertTrue(has_realigned_pass1)
    self.assertGreater(num_reads_pass1, 0)
    self.assertLess(num_reads_pass1, 100)
    in_mem_after_pass1 = list(sample.in_memory_sam_reader.query(region))
    self.assertLen(in_mem_after_pass1, num_reads_pass1)

  def test_perform_read_realignment_clears_in_memory_reader_on_empty_region(
      self,
  ):
    reads = [
        test_utils.make_read(
            'ACGTACGT',
            chrom='chr20',
            start=1000,
            cigar='8M',
            quals=[30] * 8,
            name='r_0',
        )
    ]
    fake_reader = mock.Mock()
    processor = self._make_processor_for_uniform_downsampling(
        random_seed=42, min_frac=0.5, max_frac=0.9
    )
    processor.options.realigner_enabled = False
    sample = processor.samples[0]
    sample.sam_readers = [fake_reader]
    sample.in_memory_sam_reader = make_examples_core.sam.InMemorySamReader(
        reads
    )

    region = ranges.parse_literal('chr20:1000-1100')
    fake_reader.query.return_value = []

    # Case 1: per-sample realignment on an empty region clears
    # in_memory_sam_reader.
    num_reads, has_realigned = processor.perform_read_realignment(region)
    self.assertEqual(num_reads, 0)
    self.assertTrue(has_realigned)
    self.assertEmpty(list(sample.in_memory_sam_reader.iterate()))

    # Case 2: joint realignment returning has_realigned=False clears
    # in_memory_sam_reader.
    sample.in_memory_sam_reader.replace_reads(reads)
    processor.options.joint_realignment = True
    processor.options.realigner_enabled = True
    with mock.patch.object(processor, 'realign_reads', return_value=[]):
      num_reads, has_realigned = processor.perform_read_realignment(region)
    self.assertEqual(num_reads, 0)
    self.assertFalse(has_realigned)
    self.assertEmpty(list(sample.in_memory_sam_reader.iterate()))

  def test_label_candidates_uses_uniform_downsample_seed(self):
    processor = self._make_processor_for_uniform_downsampling(
        random_seed=42, min_frac=0.4, max_frac=0.8
    )
    processor.options.mode = deepvariant_pb2.MakeExamplesOptions.TRAINING
    processor.options.bam_fname = 'tumor.bam'
    processor.options.downsample_classes[:] = [0.5, 1.0, 1.0]

    candidates = []
    labels = []
    for i in range(40):
      candidates.append(
          deep_variant_call_struct.DeepVariantCallStruct(
              variant=variant_struct.VariantStruct(
                  reference_name='chr20',
                  start=1000 + i,
                  end=1001 + i,
                  reference_bases='A',
                  alternate_bases=['C'],
              )
          )
      )
      label = mock.MagicMock()
      label.is_confident = True
      label.get_class.return_value = 0
      labels.append(label)

    mock_labeler = mock.MagicMock()
    mock_labeler.label_variants.return_value = labels
    processor._labeler = mock_labeler

    region = ranges.parse_literal('chr20:1000-1100')
    labeled = list(processor.label_candidates(candidates, region, None))
    self.assertNotEmpty(labeled)
    self.assertLess(len(labeled), 40)


if __name__ == '__main__':
  absltest.main()
