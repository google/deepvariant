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
"""Tests for per-sample overrides in make_examples_options."""

from absl import flags
from absl.testing import absltest
from absl.testing import flagsaver
from absl.testing import parameterized

from deepvariant import make_examples_options
from deepvariant.protos import deepvariant_pb2
from third_party.nucleus.util import errors


def _make_options_with_samples(*roles):
  """Creates a MakeExamplesOptions proto with samples having given roles.

  Args:
    *roles: Variable number of role strings for the samples.

  Returns:
    A MakeExamplesOptions proto with sample_options populated.
  """
  options = deepvariant_pb2.MakeExamplesOptions()
  for role in roles:
    options.sample_options.add(role=role, name=f'sample_{role}')
  return options


class ApplyPerSampleOverridesTest(parameterized.TestCase):
  """Tests for _apply_per_sample_overrides."""

  def test_none_overrides_is_noop(self):
    """No overrides string means nothing changes."""
    options = _make_options_with_samples('reads', 'pangenome')
    make_examples_options._apply_per_sample_overrides(options, None)
    self.assertFalse(options.sample_options[0].sort_by_alt_allele_support)
    self.assertFalse(options.sample_options[1].sort_by_alt_allele_support)

  def test_empty_string_is_noop(self):
    """Empty override string means nothing changes."""
    options = _make_options_with_samples('reads', 'pangenome')
    make_examples_options._apply_per_sample_overrides(options, '')
    self.assertFalse(options.sample_options[0].sort_by_alt_allele_support)
    self.assertFalse(options.sample_options[1].sort_by_alt_allele_support)

  def test_single_override_sets_correct_sample(self):
    """A single override sets the flag on the matching sample only."""
    options = _make_options_with_samples('reads', 'pangenome')
    make_examples_options._apply_per_sample_overrides(
        options, 'sort_by_alt_allele_support:pangenome'
    )
    self.assertFalse(options.sample_options[0].sort_by_alt_allele_support)
    self.assertTrue(options.sample_options[1].sort_by_alt_allele_support)

  def test_override_on_first_sample(self):
    """Override can target the first sample."""
    options = _make_options_with_samples('reads', 'pangenome')
    make_examples_options._apply_per_sample_overrides(
        options, 'sort_by_alt_allele_support:reads'
    )
    self.assertTrue(options.sample_options[0].sort_by_alt_allele_support)
    self.assertFalse(options.sample_options[1].sort_by_alt_allele_support)

  def test_multiple_overrides_same_flag_different_samples(self):
    """Multiple overrides can set the same flag on different samples."""
    options = _make_options_with_samples('reads', 'pangenome')
    make_examples_options._apply_per_sample_overrides(
        options,
        'sort_by_alt_allele_support:reads,sort_by_alt_allele_support:pangenome',
    )
    self.assertTrue(options.sample_options[0].sort_by_alt_allele_support)
    self.assertTrue(options.sample_options[1].sort_by_alt_allele_support)

  def test_deeptrio_roles(self):
    """Override works with DeepTrio sample roles."""
    options = _make_options_with_samples('child', 'parent1', 'parent2')
    make_examples_options._apply_per_sample_overrides(
        options, 'sort_by_alt_allele_support:child'
    )
    self.assertTrue(options.sample_options[0].sort_by_alt_allele_support)
    self.assertFalse(options.sample_options[1].sort_by_alt_allele_support)
    self.assertFalse(options.sample_options[2].sort_by_alt_allele_support)

  def test_deepsomatic_roles(self):
    """Override works with DeepSomatic sample roles."""
    options = _make_options_with_samples('tumor', 'normal')
    make_examples_options._apply_per_sample_overrides(
        options, 'sort_by_alt_allele_support:tumor'
    )
    self.assertTrue(options.sample_options[0].sort_by_alt_allele_support)
    self.assertFalse(options.sample_options[1].sort_by_alt_allele_support)

  def test_whitespace_is_trimmed(self):
    """Whitespace around entries is handled gracefully."""
    options = _make_options_with_samples('reads', 'pangenome')
    make_examples_options._apply_per_sample_overrides(
        options, ' sort_by_alt_allele_support:pangenome '
    )
    self.assertTrue(options.sample_options[1].sort_by_alt_allele_support)

  def test_trailing_comma_is_handled(self):
    """Trailing comma produces an empty entry that is skipped."""
    options = _make_options_with_samples('reads', 'pangenome')
    make_examples_options._apply_per_sample_overrides(
        options, 'sort_by_alt_allele_support:pangenome,'
    )
    self.assertTrue(options.sample_options[1].sort_by_alt_allele_support)

  def test_unknown_role_raises_error(self):
    """An unknown role name raises an error."""
    options = _make_options_with_samples('reads', 'pangenome')
    with self.assertRaises(errors.CommandLineError):
      make_examples_options._apply_per_sample_overrides(
          options, 'sort_by_alt_allele_support:typo_role'
      )

  def test_unsupported_flag_raises_error(self):
    """An unsupported flag name raises an error."""
    options = _make_options_with_samples('reads', 'pangenome')
    with self.assertRaises(errors.CommandLineError):
      make_examples_options._apply_per_sample_overrides(
          options, 'nonexistent_flag:pangenome'
      )

  def test_invalid_format_no_colon_raises_error(self):
    """Missing colon separator raises an error."""
    options = _make_options_with_samples('reads', 'pangenome')
    with self.assertRaises(errors.CommandLineError):
      make_examples_options._apply_per_sample_overrides(
          options, 'sort_by_alt_allele_support_pangenome'
      )

  def test_invalid_format_extra_colon_raises_error(self):
    """Extra colon raises an error."""
    options = _make_options_with_samples('reads', 'pangenome')
    with self.assertRaises(errors.CommandLineError):
      make_examples_options._apply_per_sample_overrides(
          options, 'sort_by_alt_allele_support:pangenome:extra'
      )

  def test_invalid_format_empty_flag_name_raises_error(self):
    """Empty flag name before colon raises an error."""
    options = _make_options_with_samples('reads', 'pangenome')
    with self.assertRaises(errors.CommandLineError):
      make_examples_options._apply_per_sample_overrides(options, ':pangenome')

  def test_invalid_format_empty_role_raises_error(self):
    """Empty role name after colon raises an error."""
    options = _make_options_with_samples('reads', 'pangenome')
    with self.assertRaises(errors.CommandLineError):
      make_examples_options._apply_per_sample_overrides(
          options, 'sort_by_alt_allele_support:'
      )


class SupportedPerSampleOverridesTest(absltest.TestCase):
  """Tests for the SUPPORTED_PER_SAMPLE_OVERRIDES whitelist."""

  def test_all_supported_flags_exist_on_sample_options(self):
    """Every flag in the whitelist must be a valid SampleOptions field."""
    sample_options = deepvariant_pb2.SampleOptions()
    for flag_name in make_examples_options.SUPPORTED_PER_SAMPLE_OVERRIDES:
      self.assertTrue(
          hasattr(sample_options, flag_name),
          f'{flag_name} is in SUPPORTED_PER_SAMPLE_OVERRIDES but is not a '
          'field on SampleOptions proto.',
      )

  def test_sort_by_alt_allele_support_is_supported(self):
    """sort_by_alt_allele_support is in the supported set."""
    self.assertIn(
        'sort_by_alt_allele_support',
        make_examples_options.SUPPORTED_PER_SAMPLE_OVERRIDES,
    )


class IntersectCallingRegionsWithConfidentRegionsFlagTest(
    parameterized.TestCase
):
  """Tests for intersect_calling_regions_with_confident_regions flag."""

  def setUp(self):
    super().setUp()
    flags.FLAGS.channel_list = (
        'read_base,base_quality,mapping_quality,strand,'
        'read_supports_variant,base_differs_from_ref'
    )

  @flagsaver.flagsaver
  def test_defaults_to_true_in_training_mode(self):
    flags.FLAGS.mode = 'training'
    flags.FLAGS.intersect_calling_regions_with_confident_regions = None
    options = make_examples_options.shared_flags_to_options(
        add_flags=True,
        flags_obj=flags.FLAGS,
        samples_in_order=[deepvariant_pb2.SampleOptions(role='reads')],
        sample_role_to_train='reads',
        main_sample_index=0,
    )
    self.assertTrue(options.intersect_calling_regions_with_confident_regions)

  @flagsaver.flagsaver
  def test_defaults_to_false_in_calling_mode(self):
    flags.FLAGS.mode = 'calling'
    flags.FLAGS.intersect_calling_regions_with_confident_regions = None
    options = make_examples_options.shared_flags_to_options(
        add_flags=True,
        flags_obj=flags.FLAGS,
        samples_in_order=[deepvariant_pb2.SampleOptions(role='reads')],
        sample_role_to_train='reads',
        main_sample_index=0,
    )
    self.assertFalse(options.intersect_calling_regions_with_confident_regions)

  @flagsaver.flagsaver
  def test_explicit_false_in_training_mode(self):
    flags.FLAGS.mode = 'training'
    flags.FLAGS.intersect_calling_regions_with_confident_regions = False
    options = make_examples_options.shared_flags_to_options(
        add_flags=True,
        flags_obj=flags.FLAGS,
        samples_in_order=[deepvariant_pb2.SampleOptions(role='reads')],
        sample_role_to_train='reads',
        main_sample_index=0,
    )
    self.assertFalse(options.intersect_calling_regions_with_confident_regions)

  @flagsaver.flagsaver
  def test_explicit_true_in_calling_mode(self):
    flags.FLAGS.mode = 'calling'
    flags.FLAGS.intersect_calling_regions_with_confident_regions = True
    options = make_examples_options.shared_flags_to_options(
        add_flags=True,
        flags_obj=flags.FLAGS,
        samples_in_order=[deepvariant_pb2.SampleOptions(role='reads')],
        sample_role_to_train='reads',
        main_sample_index=0,
    )
    self.assertTrue(options.intersect_calling_regions_with_confident_regions)

  @flagsaver.flagsaver
  def test_candidates_tsv_sharding_without_examples(self):
    flags.FLAGS.mode = 'training'
    flags.FLAGS.examples = None
    flags.FLAGS.candidates_tsv = '/tmp/candidates@4.tsv.gz'
    flags.FLAGS.task = 2
    flags.FLAGS.ref = '/tmp/ref.fa'
    options = make_examples_options.shared_flags_to_options(
        add_flags=True,
        flags_obj=flags.FLAGS,
        samples_in_order=[deepvariant_pb2.SampleOptions(role='reads')],
        sample_role_to_train='reads',
        main_sample_index=0,
    )
    self.assertEqual(options.num_shards, 4)
    self.assertEqual(options.task_id, 2)
    self.assertEmpty(options.examples_filename)
    self.assertEqual(
        options.candidates_tsv, '/tmp/candidates-00002-of-00004.tsv.gz'
    )

  @flagsaver.flagsaver
  def test_check_options_are_valid_requires_examples_or_candidates_tsv(self):
    options = deepvariant_pb2.MakeExamplesOptions(
        reference_filename='/tmp/ref.fa',
        n_cores=1,
        sample_options=[
            deepvariant_pb2.SampleOptions(
                reads_filenames=['/tmp/reads.bam'],
                pileup_height=100,
                variant_caller_options=deepvariant_pb2.VariantCallerOptions(
                    sample_name='SAMPLE',
                    gq_resolution=1,
                ),
            )
        ],
    )
    with self.assertRaises(errors.CommandLineError):
      make_examples_options.check_options_are_valid(
          options, main_sample_index=0
      )

    options.examples_filename = '/tmp/examples.tfrecord.gz'
    make_examples_options.check_options_are_valid(options, main_sample_index=0)

    options.ClearField('examples_filename')
    options.candidates_tsv = '/tmp/candidates.tsv.gz'
    make_examples_options.check_options_are_valid(options, main_sample_index=0)

  def test_register_examples_or_candidates_tsv_validator(self):
    fv = flags.FlagValues()
    flags.DEFINE_string('examples', None, 'examples', flag_values=fv)
    flags.DEFINE_string(
        'candidates_tsv', None, 'candidates_tsv', flag_values=fv
    )
    make_examples_options.register_examples_or_candidates_tsv_validator(fv)

    # Neither specified -> validation fails.
    with self.assertRaises(flags.IllegalFlagValueError):
      fv.validate_all_flags()

    # --examples only -> passes.
    fv.examples = '/tmp/examples.tfrecord.gz'
    fv.validate_all_flags()

    # --candidates_tsv only -> passes.
    fv.candidates_tsv = '/tmp/candidates.tsv'
    fv.examples = None
    fv.validate_all_flags()

    # Both specified -> passes.
    fv.examples = '/tmp/examples.tfrecord.gz'
    fv.candidates_tsv = '/tmp/candidates.tsv'
    fv.validate_all_flags()

  @flagsaver.flagsaver
  def test_random_seed_default(self):
    flags.FLAGS.mode = 'training'
    options = make_examples_options.shared_flags_to_options(
        add_flags=True,
        flags_obj=flags.FLAGS,
        samples_in_order=[deepvariant_pb2.SampleOptions(role='reads')],
        sample_role_to_train='reads',
        main_sample_index=0,
    )
    self.assertEqual(options.random_seed, 609314161)

  @flagsaver.flagsaver
  def test_random_seed_override(self):
    flags.FLAGS.mode = 'training'
    flags.FLAGS.random_seed = 42
    options = make_examples_options.shared_flags_to_options(
        add_flags=True,
        flags_obj=flags.FLAGS,
        samples_in_order=[deepvariant_pb2.SampleOptions(role='reads')],
        sample_role_to_train='reads',
        main_sample_index=0,
    )
    self.assertEqual(options.random_seed, 42)

  @flagsaver.flagsaver
  def test_random_seed_bounds(self):
    with self.assertRaises(flags.IllegalFlagValueError):
      flags.FLAGS['random_seed'].parse('-1')
    with self.assertRaises(flags.IllegalFlagValueError):
      flags.FLAGS['random_seed'].parse(str(2**32))

  @flagsaver.flagsaver
  def test_random_reverse_haplotypes_sets_pic_option(self):
    flags.FLAGS.mode = 'training'
    flags.FLAGS.random_reverse_haplotypes = True
    options = make_examples_options.shared_flags_to_options(
        add_flags=True,
        flags_obj=flags.FLAGS,
        samples_in_order=[deepvariant_pb2.SampleOptions(role='reads')],
        sample_role_to_train='reads',
        main_sample_index=0,
    )
    self.assertTrue(options.pic_options.random_reverse_haplotypes)
    self.assertFalse(options.pic_options.reverse_haplotypes)

  @flagsaver.flagsaver
  def test_random_reverse_haplotypes_and_reverse_haplotypes_mutual_exclusion(
      self,
  ):
    flags.FLAGS.mode = 'training'
    flags.FLAGS.reverse_haplotypes = True
    flags.FLAGS.random_reverse_haplotypes = True
    with self.assertRaisesRegex(
        errors.CommandLineError,
        '--reverse_haplotypes and --random_reverse_haplotypes cannot both be'
        ' set to True',
    ):
      make_examples_options.shared_flags_to_options(
          add_flags=True,
          flags_obj=flags.FLAGS,
          samples_in_order=[deepvariant_pb2.SampleOptions(role='reads')],
          sample_role_to_train='reads',
          main_sample_index=0,
      )

  @flagsaver.flagsaver
  def test_random_reverse_haplotypes_rejected_in_calling_mode(self):
    options = deepvariant_pb2.MakeExamplesOptions(
        reference_filename='ref.fa',
        examples_filename='examples.tfrecord',
        n_cores=1,
        mode=deepvariant_pb2.MakeExamplesOptions.CALLING,
        main_sample_index=0,
        pic_options=deepvariant_pb2.PileupImageOptions(
            random_reverse_haplotypes=True
        ),
        sample_options=[
            deepvariant_pb2.SampleOptions(
                role='reads',
                name='HG002',
                reads_filenames=['reads.bam'],
                pileup_height=100,
                variant_caller_options=deepvariant_pb2.VariantCallerOptions(
                    sample_name='HG002',
                    ploidy=2,
                    gq_resolution=1,
                ),
            )
        ],
    )
    with self.assertRaisesRegex(
        errors.CommandLineError,
        '--random_reverse_haplotypes cannot be used in calling mode',
    ):
      make_examples_options.check_options_are_valid(
          options, main_sample_index=0
      )


class DownsampleFractionParserTest(parameterized.TestCase):
  """Tests for uniform and scalar downsample_fraction parsing."""

  @parameterized.parameters(
      (None, (0.0, 0.0, 0.0)),
      ('', (0.0, 0.0, 0.0)),
      (0.0, (0.0, 0.0, 0.0)),
      ('0.0', (0.0, 0.0, 0.0)),
      (0.5, (0.5, 0.0, 0.0)),
      ('0.75', (0.75, 0.0, 0.0)),
      (1.0, (1.0, 0.0, 0.0)),
      ('U(0.5, 1.0)', (0.0, 0.5, 1.0)),
      ('u(0.25,0.8)', (0.0, 0.25, 0.8)),
      ('  U( 0.6 , 0.6 ) ', (0.0, 0.6, 0.6)),
  )
  def test_parse_downsample_fraction_valid(self, value, expected):
    frac, min_val, max_val = make_examples_options.parse_downsample_fraction(
        value
    )
    self.assertAlmostEqual(frac, expected[0])
    self.assertAlmostEqual(min_val, expected[1])
    self.assertAlmostEqual(max_val, expected[2])

  @parameterized.parameters(
      (-0.1,),
      (1.5,),
      ('-0.1',),
      ('1.2',),
      ('U(0.0, 1.0)',),
      ('U(-0.5, 1.0)',),
      ('U(0.8, 0.5)',),
      ('U(0.5, 1.2)',),
      ('U(0.5)',),
      ('U(a, b)',),
      ('0.5,1.0',),
      (True,),
  )
  def test_parse_downsample_fraction_invalid(self, invalid_value):
    with self.assertRaises(ValueError):
      make_examples_options.parse_downsample_fraction(invalid_value)

  def test_apply_downsample_fraction_to_sample_options_scalar(self):
    sample_options = deepvariant_pb2.SampleOptions(role='tumor')
    make_examples_options.apply_downsample_fraction_to_sample_options(
        sample_options, 0.6
    )
    self.assertAlmostEqual(sample_options.downsample_fraction, 0.6)
    self.assertEqual(sample_options.downsample_fraction_min, 0.0)
    self.assertEqual(sample_options.downsample_fraction_max, 0.0)

  def test_apply_downsample_fraction_to_sample_options_uniform(self):
    sample_options = deepvariant_pb2.SampleOptions(role='tumor')
    make_examples_options.apply_downsample_fraction_to_sample_options(
        sample_options, 'U(0.5, 1.0)'
    )
    self.assertEqual(sample_options.downsample_fraction, 0.0)
    self.assertAlmostEqual(sample_options.downsample_fraction_min, 0.5)
    self.assertAlmostEqual(sample_options.downsample_fraction_max, 1.0)

  def test_apply_downsample_fraction_to_sample_options_invalid_raises(self):
    sample_options = deepvariant_pb2.SampleOptions(role='tumor')
    with self.assertRaises(errors.CommandLineError):
      make_examples_options.apply_downsample_fraction_to_sample_options(
          sample_options, 'U(0.9, 0.4)'
      )

  @parameterized.parameters(
      (0.0,),
      ('0.0',),
      ('',),
      (None,),
  )
  def test_apply_downsample_fraction_to_sample_options_resets_to_zero(
      self, reset_value
  ):
    sample_options = deepvariant_pb2.SampleOptions(role='tumor')
    make_examples_options.apply_downsample_fraction_to_sample_options(
        sample_options, 'U(0.5, 1.0)'
    )
    self.assertAlmostEqual(sample_options.downsample_fraction_min, 0.5)
    self.assertAlmostEqual(sample_options.downsample_fraction_max, 1.0)

    make_examples_options.apply_downsample_fraction_to_sample_options(
        sample_options, reset_value
    )
    self.assertEqual(sample_options.downsample_fraction, 0.0)
    self.assertEqual(sample_options.downsample_fraction_min, 0.0)
    self.assertEqual(sample_options.downsample_fraction_max, 0.0)

  @parameterized.parameters(
      (None, 0.0),
      ('', 0.0),
      ('0.0', 0.0),
      (0.5, 0.5),
      ('0.75', 0.75),
      ('U(0.5, 1.0)', 'U(0.5, 1)'),
      ('u(0.25, 0.80)', 'U(0.25, 0.8)'),
  )
  def test_downsample_fraction_parser(self, argument, expected):
    parser = make_examples_options.DownsampleFractionParser()
    self.assertEqual(parser.flag_type(), 'float or U(min, max)')
    parsed = parser.parse(argument)
    if isinstance(expected, float):
      self.assertIsInstance(parsed, float)
      self.assertAlmostEqual(parsed, expected)
    else:
      self.assertEqual(parsed, expected)

  def test_parse_downsample_fraction_unsupported_type_raises(self):
    with self.assertRaisesRegex(
        ValueError, 'Unsupported downsample_fraction type'
    ):
      make_examples_options.parse_downsample_fraction(
          [0.5, 1.0]  # pyrefly: ignore[bad-argument-type]
      )

  @parameterized.parameters(
      dict(
          mode=deepvariant_pb2.MakeExamplesOptions.CALLING,
          downsample_fraction=0.0,
          downsample_fraction_min=0.4,
          downsample_fraction_max=0.8,
          expected_msg=(
              r'Uniform downsample_fraction U\(min, max\) cannot be used in '
              r'calling mode'
          ),
      ),
      dict(
          mode=deepvariant_pb2.MakeExamplesOptions.TRAINING,
          downsample_fraction=0.0,
          downsample_fraction_min=0.8,
          downsample_fraction_max=0.4,
          expected_msg='0.0 < min <= max <= 1.0',
      ),
      dict(
          mode=deepvariant_pb2.MakeExamplesOptions.TRAINING,
          downsample_fraction=0.0,
          downsample_fraction_min=-0.2,
          downsample_fraction_max=0.8,
          expected_msg='0.0 < min <= max <= 1.0',
      ),
      dict(
          mode=deepvariant_pb2.MakeExamplesOptions.TRAINING,
          downsample_fraction=0.0,
          downsample_fraction_min=0.5,
          downsample_fraction_max=0.0,
          expected_msg='0.0 < min <= max <= 1.0',
      ),
      dict(
          mode=deepvariant_pb2.MakeExamplesOptions.TRAINING,
          downsample_fraction=0.5,
          downsample_fraction_min=0.4,
          downsample_fraction_max=0.9,
          expected_msg='Cannot set both scalar downsample_fraction',
      ),
  )
  @flagsaver.flagsaver
  def test_check_options_are_valid_rejects_invalid_uniform_downsampling(
      self,
      mode,
      downsample_fraction,
      downsample_fraction_min,
      downsample_fraction_max,
      expected_msg,
  ):
    options = deepvariant_pb2.MakeExamplesOptions(
        reference_filename='ref.fa',
        examples_filename='examples.tfrecord',
        truth_variants_filename=(
            'truth.vcf'
            if mode == deepvariant_pb2.MakeExamplesOptions.TRAINING
            else ''
        ),
        confident_regions_filename=(
            'confident.bed'
            if mode == deepvariant_pb2.MakeExamplesOptions.TRAINING
            else ''
        ),
        n_cores=1,
        mode=mode,
        main_sample_index=0,
        sample_options=[
            deepvariant_pb2.SampleOptions(
                role='reads',
                name='HG002',
                reads_filenames=['reads.bam'],
                pileup_height=100,
                downsample_fraction=downsample_fraction,
                downsample_fraction_min=downsample_fraction_min,
                downsample_fraction_max=downsample_fraction_max,
                variant_caller_options=deepvariant_pb2.VariantCallerOptions(
                    sample_name='HG002',
                    ploidy=2,
                    gq_resolution=1,
                ),
            )
        ],
    )
    with self.assertRaisesRegex(errors.CommandLineError, expected_msg):
      make_examples_options.check_options_are_valid(
          options, main_sample_index=0
      )


class HaplotypeLabelerV2OptionsTest(parameterized.TestCase):
  """Tests for HaplotypeLabeler v2 options."""

  def setUp(self):
    super().setUp()
    flags.FLAGS.channel_list = (
        'read_base,base_quality,mapping_quality,strand,'
        'read_supports_variant,base_differs_from_ref'
    )

  @flagsaver.flagsaver
  def test_labeler_algorithm_v2(self):
    flags.FLAGS.mode = 'training'
    flags.FLAGS.labeler_algorithm = 'haplotype_labeler_v2'
    options = make_examples_options.shared_flags_to_options(
        add_flags=True,
        flags_obj=flags.FLAGS,
        samples_in_order=[deepvariant_pb2.SampleOptions(role='reads')],
        sample_role_to_train='reads',
        main_sample_index=0,
    )
    self.assertEqual(
        options.labeler_algorithm,
        deepvariant_pb2.MakeExamplesOptions.HAPLOTYPE_LABELER_V2,
    )


if __name__ == '__main__':
  absltest.main()
