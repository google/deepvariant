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
"""Tests for make_examples_pangenome_aware_dv option handling and validation."""

import json

from absl import flags
from absl.testing import absltest
from absl.testing import flagsaver
from absl.testing import parameterized

from deepvariant import dv_constants
from deepvariant import make_examples_pangenome_aware_dv
from third_party.nucleus.util import errors

FLAGS = flags.FLAGS


def _set_base_calling_flags() -> None:
  """Populates required FLAGS for calling mode in unit tests."""
  FLAGS.mode = 'calling'
  FLAGS.ref = '/tmp/ref.fa'
  FLAGS.reads = '/tmp/reads.bam'
  FLAGS.pangenome = '/tmp/pangenome.gbz'
  FLAGS.sample_name_reads = 'HG002'
  FLAGS.sample_name_pangenome = 'hprc_v1.1'
  FLAGS.examples = '/tmp/examples.tfrecord.gz'
  FLAGS.channel_list = ','.join(dv_constants.PILEUP_DEFAULT_CHANNELS)


class MakeExamplesPangenomeAwareDvTest(parameterized.TestCase):
  """Tests for pangenome option handling and validation."""

  @parameterized.named_parameters(
      dict(
          testcase_name='bam_file',
          pangenome='/tmp/pangenome.bam',
      ),
      dict(
          testcase_name='cram_file',
          pangenome='/tmp/pangenome.cram',
      ),
      dict(
          testcase_name='comma_separated_with_bam',
          pangenome='/tmp/pangenome.gbz,/tmp/pangenome.bam',
      ),
      dict(
          testcase_name='comma_separated_gbz',
          pangenome='/tmp/pangenome1.gbz,/tmp/pangenome2.gbz',
      ),
      dict(
          testcase_name='comma_separated_gbz_and_db',
          pangenome='/tmp/pangenome1.gbz,/tmp/pangenome2.gbz.db',
      ),
  )
  @flagsaver.flagsaver
  def test_check_options_are_valid_rejects_non_gbz_or_multi_pangenome(
      self,
      pangenome: str,
  ):
    """Verifies check_options_are_valid rejects non-.gbz/.db or multi-file flags.

    Args:
      pangenome: Value to set on FLAGS.pangenome.
    """
    _set_base_calling_flags()
    FLAGS.pangenome = pangenome
    options = make_examples_pangenome_aware_dv.default_options(
        add_flags=True, flags_obj=FLAGS
    )
    with self.assertRaisesRegex(
        errors.CommandLineError,
        r'Unsupported --pangenome file .* Expected a \.gbz or \.gbz\.db'
        r' \(or \.db\) file\.',
    ):
      make_examples_pangenome_aware_dv.check_options_are_valid(options)

  @flagsaver.flagsaver
  def test_check_options_are_valid_rejects_comma_in_single_proto_filename(self):
    """Verifies check_options_are_valid rejects a comma in a single proto entry."""
    _set_base_calling_flags()
    options = make_examples_pangenome_aware_dv.default_options(
        add_flags=True, flags_obj=FLAGS
    )
    options.sample_options[
        make_examples_pangenome_aware_dv.PANGENOME_SAMPLE_INDEX
    ].reads_filenames[:] = ['/tmp/pangenome1.gbz,/tmp/pangenome2.gbz']
    with self.assertRaisesRegex(
        errors.CommandLineError,
        r'Unsupported --pangenome file .* Expected a \.gbz or \.gbz\.db'
        r' \(or \.db\) file\.',
    ):
      make_examples_pangenome_aware_dv.check_options_are_valid(options)

  @parameterized.parameters(
      ('/tmp/pangenome.gbz', True, '', 0),
      ('/tmp/pangenome.gbz', False, '/tmp/custom_pangenome.gbz.db', 32),
      ('/tmp/pangenome.gbz.db', True, '', 32),
      ('/tmp/pangenome.db', True, '', 0),
  )
  @flagsaver.flagsaver
  def test_check_options_are_valid_accepts_gbz_and_db_pangenome(
      self,
      pangenome: str,
      use_gbz_base: bool,
      gbz_base_db: str,
      max_pangenome_haplotypes: int,
  ):
    """Verifies valid pangenome, gbz_base_db, and max_pangenome_haplotypes options."""
    _set_base_calling_flags()
    FLAGS.pangenome = pangenome
    FLAGS.use_gbz_base = use_gbz_base
    FLAGS.gbz_base_db = gbz_base_db
    FLAGS.max_pangenome_haplotypes = max_pangenome_haplotypes
    options = make_examples_pangenome_aware_dv.default_options(
        add_flags=True, flags_obj=FLAGS
    )
    make_examples_pangenome_aware_dv.check_options_are_valid(options)
    self.assertTrue(options.use_gbz_base)
    self.assertEqual(options.gbz_base_db, gbz_base_db)
    self.assertEqual(options.max_pangenome_haplotypes, max_pangenome_haplotypes)
    self.assertEqual(
        list(
            options.sample_options[
                make_examples_pangenome_aware_dv.PANGENOME_SAMPLE_INDEX
            ].reads_filenames
        ),
        [pangenome],
    )

  @flagsaver.flagsaver
  def test_check_options_are_valid_rejects_negative_max_pangenome_haplotypes(
      self,
  ):
    """Verifies check_options_are_valid rejects negative --max_pangenome_haplotypes."""
    _set_base_calling_flags()
    FLAGS.max_pangenome_haplotypes = -1
    options = make_examples_pangenome_aware_dv.default_options(
        add_flags=True, flags_obj=FLAGS
    )
    with self.assertRaisesRegex(
        errors.CommandLineError,
        r'--max_pangenome_haplotypes must be >= 0\.',
    ):
      make_examples_pangenome_aware_dv.check_options_are_valid(options)

  @flagsaver.flagsaver
  def test_max_pangenome_haplotypes_loaded_from_example_info_json(self):
    """Verifies max_pangenome_haplotypes is loaded from model.example_info.json."""
    _set_base_calling_flags()
    info_file = self.create_tempfile(
        'model.example_info.json',
        content=json.dumps({
            'flags_for_calling': {'max_pangenome_haplotypes': 32},
        }),
    )
    FLAGS.checkpoint_json = info_file.full_path
    options = make_examples_pangenome_aware_dv.default_options(
        add_flags=True, flags_obj=FLAGS
    )
    self.assertEqual(options.max_pangenome_haplotypes, 32)

    # An explicit command-line flag takes priority over model.example_info.json,
    # including when set to 0 to disable the limit.
    FLAGS['max_pangenome_haplotypes'].parse(64)
    overridden_options = make_examples_pangenome_aware_dv.default_options(
        add_flags=True, flags_obj=FLAGS
    )
    self.assertEqual(overridden_options.max_pangenome_haplotypes, 64)

    FLAGS['max_pangenome_haplotypes'].parse(0)
    disabled_options = make_examples_pangenome_aware_dv.default_options(
        add_flags=True, flags_obj=FLAGS
    )
    self.assertEqual(disabled_options.max_pangenome_haplotypes, 0)

  @parameterized.parameters('/tmp/pangenome.gbz.db', '/tmp/pangenome.db')
  @flagsaver.flagsaver
  def test_check_options_are_valid_rejects_gbz_base_db_with_db_pangenome(
      self,
      pangenome: str,
  ):
    """Verifies --gbz_base_db is rejected when `pangenome` ends with .db."""
    _set_base_calling_flags()
    FLAGS.pangenome = pangenome
    FLAGS.gbz_base_db = '/tmp/custom_pangenome.gbz.db'
    options = make_examples_pangenome_aware_dv.default_options(
        add_flags=True, flags_obj=FLAGS
    )
    with self.assertRaisesRegex(
        errors.CommandLineError,
        r'--gbz_base_db cannot be set when --pangenome already ends with \.db',
    ):
      make_examples_pangenome_aware_dv.check_options_are_valid(options)

  @flagsaver.flagsaver
  def test_check_options_are_valid_rejects_empty_pangenome(self):
    """Verifies check_options_are_valid rejects an empty --pangenome flag."""
    _set_base_calling_flags()
    FLAGS.pangenome = ''
    options = make_examples_pangenome_aware_dv.default_options(
        add_flags=True, flags_obj=FLAGS
    )
    with self.assertRaisesRegex(
        errors.CommandLineError,
        r'pangenome argument is required\.',
    ):
      make_examples_pangenome_aware_dv.check_options_are_valid(options)

  @flagsaver.flagsaver
  def test_empty_sample_name_pangenome_defaults_to_pangenome(self):
    """Verifies empty --sample_name_pangenome falls back to 'pangenome'."""
    _set_base_calling_flags()
    FLAGS.sample_name_pangenome = ''
    options = make_examples_pangenome_aware_dv.default_options(
        add_flags=True, flags_obj=FLAGS
    )
    make_examples_pangenome_aware_dv.check_options_are_valid(options)
    pangenome_sample = options.sample_options[
        make_examples_pangenome_aware_dv.PANGENOME_SAMPLE_INDEX
    ]
    self.assertEqual(pangenome_sample.name, 'pangenome')
    self.assertEqual(
        pangenome_sample.variant_caller_options.sample_name, 'pangenome'
    )

  @flagsaver.flagsaver
  def test_vsc_require_non_target_allele_for_multiplier_defaults_and_overrides(
      self,
  ):
    """Verifies pangenome mode enables non-target allele multiplier gating."""
    _set_base_calling_flags()
    options = make_examples_pangenome_aware_dv.default_options(
        add_flags=True, flags_obj=FLAGS
    )
    reads_sample = options.sample_options[
        make_examples_pangenome_aware_dv.MAIN_SAMPLE_INDEX
    ]
    self.assertTrue(
        reads_sample.variant_caller_options.require_non_target_allele_for_multiplier
    )

    FLAGS.vsc_require_non_target_allele_for_multiplier = False
    overridden = make_examples_pangenome_aware_dv.default_options(
        add_flags=True, flags_obj=FLAGS
    )
    self.assertFalse(
        overridden.sample_options[
            make_examples_pangenome_aware_dv.MAIN_SAMPLE_INDEX
        ].variant_caller_options.require_non_target_allele_for_multiplier
    )


if __name__ == '__main__':
  absltest.main()
