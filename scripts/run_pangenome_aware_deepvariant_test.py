# Copyright 2023 Google LLC.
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
import contextlib
import json
import os
from typing import Any
from unittest import mock

from absl import flags
from absl.testing import absltest
from absl.testing import flagsaver
from absl.testing import parameterized

from deepvariant.opensource_only.scripts import run_pangenome_aware_deepvariant

FLAGS = flags.FLAGS

# The flags_for_calling that release staging adds to the WGS
# model.example_info.json to enable the small model by default.
_SMALL_MODEL_FLAGS_FOR_CALLING = {
    'call_small_model_examples': True,
    'trained_small_model_path': (
        '/opt/smallmodels/pangenome_aware_deepvariant/wgs/model.keras'
    ),
    'track_ref_reads': True,
    'small_model_snp_gq_threshold': 25,
    'small_model_indel_gq_threshold': 30,
    'small_model_vaf_context_window_size': 51,
}

# The postprocess_variants arg to read the small model calls.
_SMALL_MODEL_CVO_RECORDS_ARG = (
    '--small_model_cvo_records'
    ' "/tmp/pangenome_aware_deepvariant_tmp_output/'
    'make_examples_pangenome_aware_dv_call_variant_outputs.tfrecord@64.gz"'
)


class RunPangenomeAwareDeepVariantTest(parameterized.TestCase):

  def setUp(self):
    super().setUp()
    self.enter_context(mock.patch.dict(os.environ, {}, clear=False))
    for var in ('DV_BIN_PATH', 'DV_MODELS_PATH', 'DV_SMALLMODELS_PATH'):
      os.environ.pop(var, None)

  @parameterized.parameters(('WGS',))
  @flagsaver.flagsaver
  def test_basic_commands(self, model_type):
    FLAGS.model_type = model_type
    FLAGS.ref = 'your_ref'
    FLAGS.reads = 'your_bam'
    FLAGS.pangenome = 'your_pangenome.gbz.db'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.output_gvcf = 'your_gvcf'
    FLAGS.num_shards = 64
    FLAGS.customized_model = '/opt/models/wgs/model.ckpt'
    commands = run_pangenome_aware_deepvariant.create_all_commands_and_logfiles(
        '/tmp/pangenome_aware_deepvariant_tmp_output', used_in_test=True
    )

    extra_args_plus_gvcf = (
        '--gvcf'
        ' "/tmp/pangenome_aware_deepvariant_tmp_output/gvcf.tfrecord@64.gz"'
    )

    # pyformat: disable
    self.assertEqual(
        commands[0][0],
        'time seq 0 63 | parallel -q --halt 2 --line-buffer'
        ' /opt/deepvariant/bin/make_examples_pangenome_aware_dv --mode calling'
        ' --ref "your_ref" --reads "your_bam" --pangenome "your_pangenome.gbz.db"'
        ' --examples'
        ' "/tmp/pangenome_aware_deepvariant_tmp_output/make_examples_pangenome_aware_dv.tfrecord@64.gz"'
        ' --checkpoint "/opt/models/wgs/model.ckpt"'
        ' --nocall_small_model_examples'
        ' %s'
        ' --ref_name_pangenome "GRCh38"'
        ' --sample_name_pangenome "hprc_v1.1"'
        ' --use_gbz_base'
        ' --task {}'
        % (extra_args_plus_gvcf),
    )
    # pyformat: enable
    call_variants_bin = 'call_variants'
    self.assertEqual(
        commands[1][0],
        'time /opt/deepvariant/bin/{} --outfile'
        ' "/tmp/pangenome_aware_deepvariant_tmp_output/call_variants_output.tfrecord.gz"'
        ' --examples'
        ' "/tmp/pangenome_aware_deepvariant_tmp_output/make_examples_pangenome_aware_dv.tfrecord@64.gz"'
        ' --checkpoint "/opt/models/{}/model.ckpt"'.format(
            call_variants_bin, model_type.lower()
        ),
    )
    # pyformat: disable
    self.assertEqual(
        commands[2][0],
        (
            'time /opt/deepvariant/bin/postprocess_variants --ref "your_ref"'
            ' --infile'
            ' "/tmp/pangenome_aware_deepvariant_tmp_output/call_variants_output.tfrecord.gz"'
            ' --outfile "your_vcf"'
            ' --cpus "64"'
            ' --gvcf_outfile "your_gvcf"'
            ' --nonvariant_site_tfrecord_path'
            ' "/tmp/pangenome_aware_deepvariant_tmp_output/gvcf.tfrecord@64.gz"'
        ),
    )
    # pyformat: enable

  @parameterized.parameters(
      # If I set pangenome_sample_name to None, I get:
      # `absl.flags._exceptions.IllegalFlagValueError: Unexpected None value for
      #  flag sample_name_pangenome`
      # which I couldn't figured why yet.
      # So, setting it to '' for now.
      (None, ''),
      (None, 'your_pangenome_sample_name'),
      ('your_sample_name', 'your_pangenome_sample_name'),
      ('your_sample_name', ''),
  )
  @flagsaver.flagsaver
  def test_sample_name_command(self, sample_name_reads, sample_name_pangenome):
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.reads = 'your_bam'
    FLAGS.pangenome = 'your_pangenome.gbz.db'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.output_gvcf = None
    FLAGS.num_shards = 64
    FLAGS.regions = None
    FLAGS.sample_name_reads = sample_name_reads
    FLAGS.sample_name_pangenome = sample_name_pangenome
    FLAGS.customized_model = '/opt/models/wgs/model.ckpt'
    commands = run_pangenome_aware_deepvariant.create_all_commands_and_logfiles(
        '/tmp/pangenome_aware_deepvariant_tmp_output', used_in_test=True
    )

    extra_sample_name_flag = ''
    if sample_name_pangenome is not None:
      extra_sample_name_flag += (
          f' --sample_name_pangenome "{sample_name_pangenome}"'
      )
    if sample_name_reads is not None:
      extra_sample_name_flag += f' --sample_name_reads "{sample_name_reads}"'

    # pyformat: disable
    self.assertEqual(
        commands[0][0],
        'time seq 0 63 | parallel -q --halt 2 --line-buffer'
        ' /opt/deepvariant/bin/make_examples_pangenome_aware_dv --mode calling'
        ' --ref "your_ref" --reads "your_bam" --pangenome "your_pangenome.gbz.db"'
        ' --examples'
        ' "/tmp/pangenome_aware_deepvariant_tmp_output/make_examples_pangenome_aware_dv.tfrecord@64.gz"'
        ' --checkpoint "/opt/models/wgs/model.ckpt"'
        ' --nocall_small_model_examples'
        ' --ref_name_pangenome "GRCh38"'
        '%s'
        ' --use_gbz_base'
        ' --task {}' % extra_sample_name_flag,
    )
    self.assertEqual(
        commands[1][0],
        (
            'time /opt/deepvariant/bin/call_variants --outfile'
            ' "/tmp/pangenome_aware_deepvariant_tmp_output/call_variants_output.tfrecord.gz"'
            ' --examples'
            ' "/tmp/pangenome_aware_deepvariant_tmp_output/make_examples_pangenome_aware_dv.tfrecord@64.gz"'
            ' --checkpoint "/opt/models/wgs/model.ckpt"'
        ),
    )
    self.assertEqual(
        commands[2][0],
        'time /opt/deepvariant/bin/postprocess_variants --ref "your_ref"'
        ' --infile'
        ' "/tmp/pangenome_aware_deepvariant_tmp_output/call_variants_output.tfrecord.gz"'
        ' --outfile "your_vcf"'
        ' --cpus "64"',
    )
    # pyformat: enable

  @parameterized.parameters(
      # pyformat: disable
      (
          'keep_secondary_alignments=true',
          (
              ' --keep_secondary_alignments'
              ' --ref_name_pangenome "GRCh38"'
              ' --sample_name_pangenome "hprc_v1.1"'
              ' --use_gbz_base'
          ),
      ),
      (
          'keep_secondary_alignments=false',
          (
              ' --nokeep_secondary_alignments'
              ' --ref_name_pangenome "GRCh38"'
              ' --sample_name_pangenome "hprc_v1.1"'
              ' --use_gbz_base'
          ),
      ),
      (
          'keep_secondary_alignments=true,keep_supplementary_alignments=true',
          (
              ' --keep_secondary_alignments'
              ' --keep_supplementary_alignments'
              ' --ref_name_pangenome "GRCh38"'
              ' --sample_name_pangenome "hprc_v1.1"'
              ' --use_gbz_base'
          ),
      ),
      (
          'use_ref_for_cram=true,keep_secondary_alignments=true,'
          + 'keep_supplementary_alignments=false',
          (
              ' --keep_secondary_alignments'
              ' --nokeep_supplementary_alignments'
              ' --ref_name_pangenome "GRCh38"'
              ' --sample_name_pangenome "hprc_v1.1"'
              ' --use_gbz_base'
              ' --use_ref_for_cram'
          ),
      ),
      # pyformat: enable
  )
  @flagsaver.flagsaver
  def test_make_examples_extra_args_boolean(
      self, make_examples_extra_args, expected_extra_args_str
  ):
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.reads = 'your_bam'
    FLAGS.pangenome = 'your_pangenome.gbz.db'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.output_gvcf = 'your_gvcf'
    FLAGS.num_shards = 64
    FLAGS.make_examples_extra_args = make_examples_extra_args
    FLAGS.customized_model = '/opt/models/wgs/model.ckpt'
    commands = run_pangenome_aware_deepvariant.create_all_commands_and_logfiles(
        '/tmp/pangenome_aware_deepvariant_tmp_output', used_in_test=True
    )
    # pyformat: disable
    self.assertEqual(
        commands[0][0],
        'time seq 0 63 | parallel -q --halt 2 --line-buffer'
        ' /opt/deepvariant/bin/make_examples_pangenome_aware_dv --mode calling'
        ' --ref "your_ref" --reads "your_bam" --pangenome "your_pangenome.gbz.db"'
        ' --examples'
        ' "/tmp/pangenome_aware_deepvariant_tmp_output/make_examples_pangenome_aware_dv.tfrecord@64.gz"'
        ' --checkpoint "/opt/models/wgs/model.ckpt"'
        ' --nocall_small_model_examples'
        ' --gvcf'
        ' "/tmp/pangenome_aware_deepvariant_tmp_output/gvcf.tfrecord@64.gz"'
        '%s'
        ' --task {}' % expected_extra_args_str,
    )
    # pyformat: enable

  @flagsaver.flagsaver
  def test_logging_dir(self):
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.reads = 'your_bam'
    FLAGS.pangenome = 'your_pangenome.gbz.db'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.output_gvcf = 'your_gvcf'
    FLAGS.num_shards = 64
    FLAGS.logging_dir = '/tmp/pangenome_aware_deepvariant_tmp_output/LOGDIR'
    FLAGS.customized_model = '/opt/models/wgs/model.ckpt'
    commands = run_pangenome_aware_deepvariant.create_all_commands_and_logfiles(
        '/tmp/pangenome_aware_deepvariant_tmp_output', used_in_test=True
    )

    # pyformat: disable
    self.assertEqual(
        commands[0][0],
        (
            'time seq 0 63 | parallel -q --halt 2 --line-buffer'
            ' /opt/deepvariant/bin/make_examples_pangenome_aware_dv --mode'
            ' calling --ref "your_ref" --reads "your_bam" --pangenome'
            ' "your_pangenome.gbz.db" --examples'
            ' "/tmp/pangenome_aware_deepvariant_tmp_output/make_examples_pangenome_aware_dv.tfrecord@64.gz"'
            ' --checkpoint "/opt/models/wgs/model.ckpt"'
            ' --nocall_small_model_examples'
            ' --gvcf'
            ' "/tmp/pangenome_aware_deepvariant_tmp_output/gvcf.tfrecord@64.gz"'
            ' --ref_name_pangenome "GRCh38"'
            ' --sample_name_pangenome "hprc_v1.1"'
            ' --use_gbz_base'
            ' --task {}'
        ),
    )
    # pyformat: enable

  @parameterized.parameters(
      ('your_pangenome.gbz', None, None, None, 'your_pangenome.gbz.db'),
      ('your_pangenome.gbz', 'custom.db', '/tmp/logs', None, 'custom.db'),
      ('your_pangenome.gbz', 'custom_no_ext', None, None, 'custom_no_ext.db'),
      ('your_pangenome.gbz', None, None, 'existing', None),
      ('your_pangenome.gbz', 'custom.db', None, 'existing', None),
      ('your_pangenome.gbz', None, None, 'read_only', None),
      ('your_pangenome.db', None, None, None, None),
  )
  @flagsaver.flagsaver
  def test_gbz_base_db_commands(
      self,
      pangenome,
      gbz_base_db,
      logging_dir,
      db_dir_state,
      expected_construct_db,
  ):
    """Verifies construct_gbz_base_db and --gbz_base_db handling.

    Checks `pangenome`, `gbz_base_db`, `logging_dir`, and `db_dir_state`
    produce `expected_construct_db` and the expected make_examples flags.
    """
    tmp_dir = self.create_tempdir()
    pangenome = os.path.join(tmp_dir.full_path, pangenome)
    if gbz_base_db:
      gbz_base_db = os.path.join(tmp_dir.full_path, gbz_base_db)
    if expected_construct_db:
      expected_construct_db = os.path.join(
          tmp_dir.full_path, expected_construct_db
      )
    if db_dir_state == 'existing':
      tmp_dir.create_file(gbz_base_db or f'{pangenome}.db')
    elif db_dir_state == 'read_only':
      os.chmod(tmp_dir.full_path, 0o555)
      self.addCleanup(os.chmod, tmp_dir.full_path, 0o755)

    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.reads = 'your_bam'
    FLAGS.pangenome = pangenome
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.num_shards = 64
    FLAGS.gbz_base_db = gbz_base_db
    FLAGS.logging_dir = logging_dir
    FLAGS.ref_name_pangenome = 'CHM13'
    commands = run_pangenome_aware_deepvariant.create_all_commands_and_logfiles(
        '/tmp/pangenome_aware_deepvariant_tmp_output', used_in_test=True
    )
    if expected_construct_db:
      self.assertLen(commands, 4)
      expected_logfile = (
          f'{logging_dir}/construct_gbz_base_db.log' if logging_dir else None
      )
      self.assertEqual(
          commands[0],
          (
              (
                  'time /opt/deepvariant/bin/construct_gbz_base_db'
                  f' --gbz_path "{pangenome}"'
                  f' --db_path "{expected_construct_db}"'
              ),
              expected_logfile,
          ),
      )
      make_examples_cmd = commands[1][0]
    else:
      self.assertLen(commands, 3)
      make_examples_cmd = commands[0][0]

    expected_gbz_base_db_arg = (
        f' --gbz_base_db "{gbz_base_db}"' if gbz_base_db else ''
    )
    # pyformat: disable
    self.assertEqual(
        make_examples_cmd,
        (
            'time seq 0 63 | parallel -q --halt 2 --line-buffer'
            ' /opt/deepvariant/bin/make_examples_pangenome_aware_dv --mode'
            f' calling --ref "your_ref" --reads "your_bam" --pangenome'
            f' "{pangenome}" --examples'
            ' "/tmp/pangenome_aware_deepvariant_tmp_output/make_examples_pangenome_aware_dv.tfrecord@64.gz"'
            ' --checkpoint "/opt/models/pangenome_aware_deepvariant/wgs"'
            ' --nocall_small_model_examples'
            f'{expected_gbz_base_db_arg}'
            ' --ref_name_pangenome "CHM13"'
            ' --sample_name_pangenome "hprc_v1.1"'
            ' --use_gbz_base'
            ' --task {}'
        ),
    )
    # pyformat: enable

  @parameterized.parameters(
      ('chr1:20-30', '--regions "chr1:20-30"'),
      ('chr1:20-30 chr2:100-200', '--regions "chr1:20-30 chr2:100-200"'),
      ("'chr1:20-30 chr2:100-200'", "--regions 'chr1:20-30 chr2:100-200'"),
  )
  @flagsaver.flagsaver
  def test_make_examples_regions(self, regions, expected_args):
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.reads = 'your_bam'
    FLAGS.pangenome = 'your_pangenome.gbz.db'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.output_gvcf = 'your_gvcf'
    FLAGS.num_shards = 64
    FLAGS.regions = regions
    FLAGS.customized_model = '/opt/models/wgs/model.ckpt'
    commands = run_pangenome_aware_deepvariant.create_all_commands_and_logfiles(
        '/tmp/pangenome_aware_deepvariant_tmp_output', used_in_test=True
    )

    # pyformat: disable
    self.assertEqual(
        commands[0][0],
        'time seq 0 63 | parallel -q --halt 2 --line-buffer'
        ' /opt/deepvariant/bin/make_examples_pangenome_aware_dv --mode calling'
        ' --ref "your_ref" --reads "your_bam" --pangenome "your_pangenome.gbz.db"'
        ' --examples'
        ' "/tmp/pangenome_aware_deepvariant_tmp_output/make_examples_pangenome_aware_dv.tfrecord@64.gz"'
        ' --checkpoint "/opt/models/wgs/model.ckpt"'
        ' --nocall_small_model_examples'
        ' --gvcf'
        ' "/tmp/pangenome_aware_deepvariant_tmp_output/gvcf.tfrecord@64.gz"'
        ' --ref_name_pangenome "GRCh38"'
        ' %s'
        ' --sample_name_pangenome "hprc_v1.1"'
        ' --use_gbz_base'
        ' --task {}'
        % expected_args,
    )
    # pyformat: enable

  @flagsaver.flagsaver
  def test_make_examples_extra_args_invalid(self):
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.reads = 'your_bam'
    FLAGS.pangenome = 'your_pangenome.gbz.db'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.output_gvcf = 'your_gvcf'
    FLAGS.num_shards = 64
    FLAGS.make_examples_extra_args = 'keep_secondary_alignments'
    FLAGS.customized_model = '/opt/models/wgs/model.ckpt'
    with self.assertRaisesRegex(ValueError, 'not enough values to unpack'):
      _ = run_pangenome_aware_deepvariant.create_all_commands_and_logfiles(
          '/tmp/pangenome_aware_deepvariant_tmp_output', used_in_test=True
      )

  @parameterized.parameters(
      'your_pangenome.bam',
      'your_pangenome_bam',
      'your_pangenome.gbz,your_pangenome.bam',
      'your_pangenome1.gbz,your_pangenome2.gbz',
      'your_pangenome.gbz.db,your_pangenome.gbz',
      '',
  )
  @flagsaver.flagsaver
  def test_invalid_pangenome_extension_raises(self, invalid_pangenome):
    """Verifies that a non-.gbz/.db or multi-file --pangenome raises ValueError."""
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.reads = 'your_bam'
    FLAGS.pangenome = invalid_pangenome
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.num_shards = 64
    FLAGS.customized_model = '/opt/models/wgs/model.ckpt'
    with self.assertRaisesRegex(
        ValueError,
        r'Unsupported --pangenome file .* Expected a \.gbz or \.gbz\.db'
        r' \(or \.db\) file\.',
    ):
      run_pangenome_aware_deepvariant.check_flags()

  @parameterized.parameters('your_pangenome.gbz.db', 'your_pangenome.db')
  @flagsaver.flagsaver
  def test_gbz_base_db_with_db_pangenome_raises(self, pangenome_path):
    """Verifies setting --gbz_base_db with .db `pangenome_path` raises."""
    FLAGS.pangenome = pangenome_path
    FLAGS.gbz_base_db = 'other_pangenome.db'
    with self.assertRaisesRegex(
        ValueError,
        r'--gbz_base_db cannot be set when --pangenome already ends with \.db',
    ):
      run_pangenome_aware_deepvariant.check_flags()

  @parameterized.parameters(
      ('batch_size=1024', '--batch_size "1024"'),
      (
          (
              'batch_size=4096,config_string="gpu_options:'
              ' {per_process_gpu_memory_fraction: 0.5}"'
          ),
          (
              '--batch_size "4096" --config_string "gpu_options:'
              ' {per_process_gpu_memory_fraction: 0.5}"'
          ),
      ),
  )
  @flagsaver.flagsaver
  def test_call_variants_extra_args(
      self, call_variants_extra_args, expected_args
  ):
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.reads = 'your_bam'
    FLAGS.pangenome = 'your_pangenome.gbz.db'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.output_gvcf = 'your_gvcf'
    FLAGS.num_shards = 64
    FLAGS.call_variants_extra_args = call_variants_extra_args
    FLAGS.customized_model = '/opt/models/wgs/model.ckpt'
    commands = run_pangenome_aware_deepvariant.create_all_commands_and_logfiles(
        '/tmp/pangenome_aware_deepvariant_tmp_output', used_in_test=True
    )

    self.assertEqual(
        commands[1][0],
        'time /opt/deepvariant/bin/call_variants --outfile'
        ' "/tmp/pangenome_aware_deepvariant_tmp_output/call_variants_output.tfrecord.gz"'
        ' --examples'
        ' "/tmp/pangenome_aware_deepvariant_tmp_output/make_examples_pangenome_aware_dv.tfrecord@64.gz"'
        ' --checkpoint "/opt/models/wgs/model.ckpt" %s' % expected_args,
    )

  @parameterized.parameters(
      ('qual_filter=3.0', '--qual_filter "3.0"'),
  )
  @flagsaver.flagsaver
  def test_postprocess_variants_extra_args(
      self, postprocess_variants_extra_args, expected_args
  ):
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.reads = 'your_bam'
    FLAGS.pangenome = 'your_pangenome.gbz.db'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.output_gvcf = 'your_gvcf'
    FLAGS.num_shards = 64
    FLAGS.postprocess_variants_extra_args = postprocess_variants_extra_args
    FLAGS.customized_model = '/opt/models/wgs/model.ckpt'
    commands = run_pangenome_aware_deepvariant.create_all_commands_and_logfiles(
        '/tmp/pangenome_aware_deepvariant_tmp_output', used_in_test=True
    )

    # pyformat: disable
    self.assertEqual(
        commands[2][0],
        'time /opt/deepvariant/bin/postprocess_variants --ref "your_ref"'
        ' --infile'
        ' "/tmp/pangenome_aware_deepvariant_tmp_output/call_variants_output.tfrecord.gz"'
        ' --outfile "your_vcf"'
        ' --cpus "64"'
        ' --gvcf_outfile "your_gvcf"'
        ' --nonvariant_site_tfrecord_path'
        ' "/tmp/pangenome_aware_deepvariant_tmp_output/gvcf.tfrecord@64.gz" %s'
        % expected_args,
    )
    # pyformat: enable

  @parameterized.parameters('WGS', 'WES', 'PACBIO')
  @flagsaver.flagsaver
  def test_phase_vcf_flag(self, model_type):
    FLAGS.model_type = model_type
    FLAGS.ref = 'your_ref'
    FLAGS.reads = 'your_bam'
    FLAGS.pangenome = 'your_pangenome.gbz.db'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.output_gvcf = 'your_gvcf'
    FLAGS.num_shards = 64
    FLAGS.regions = None
    FLAGS.phase_vcf = True
    FLAGS.customized_model = f'/opt/models/{model_type.lower()}/model.ckpt'
    commands = run_pangenome_aware_deepvariant.create_all_commands_and_logfiles(
        '/tmp/pangenome_aware_deepvariant_tmp_output', used_in_test=True
    )

    self.assertIn(
        '--output_local_read_phasing'
        ' "/tmp/pangenome_aware_deepvariant_tmp_output/read-phasing_debug@64.tsv"',
        commands[0][0],
    )
    self.assertIn('--output_phase_info', commands[0][0])
    self.assertIn(
        '--phased_reads_input_path'
        ' "/tmp/pangenome_aware_deepvariant_tmp_output/read-phasing_debug@64.tsv"',
        commands[2][0],
    )

  def _create_model_dir(self, flags_for_calling: dict[str, Any] | None) -> str:
    """Creates a model directory and returns a checkpoint prefix in it.

    Args:
      flags_for_calling: If not None, a model.example_info.json with this
        `flags_for_calling` is written in the model directory. If None, no
        model.example_info.json is written.

    Returns:
      Path to a checkpoint prefix in the model directory, to be used as
      --customized_model. The checkpoint files themselves are not created.
    """
    model_dir = self.create_tempdir()
    if flags_for_calling is not None:
      model_dir.create_file(
          'model.example_info.json',
          json.dumps({
              'version': '1.11.0',
              'shape': [140, 221, 7],
              'channels': [1, 2, 3, 4, 5, 6, 19],
              'flags_for_calling': flags_for_calling,
          }),
      )
    return os.path.join(model_dir.full_path, 'model.ckpt')

  def _create_wgs_commands(self, customized_model: str) -> list[str]:
    """Sets the required flags for a WGS run and returns the commands.

    Callers must be decorated with @flagsaver.flagsaver, because this sets
    FLAGS.

    Args:
      customized_model: Value for --customized_model.

    Returns:
      The command strings, starting with make_examples_pangenome_aware_dv,
      call_variants, and postprocess_variants, in this order.
    """
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.reads = 'your_bam'
    FLAGS.pangenome = 'your_pangenome.gbz.db'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.num_shards = 64
    FLAGS.customized_model = customized_model
    commands = run_pangenome_aware_deepvariant.create_all_commands_and_logfiles(
        '/tmp/pangenome_aware_deepvariant_tmp_output', used_in_test=True
    )
    return [command for command, _ in commands]

  @flagsaver.flagsaver
  def test_small_model_enabled_by_model_json(self):
    commands = self._create_wgs_commands(
        self._create_model_dir(_SMALL_MODEL_FLAGS_FOR_CALLING)
    )

    self.assertIn(' --call_small_model_examples ', commands[0])
    # The small model path, GQ thresholds and track_ref_reads are read by
    # make_examples from the model.example_info.json, so the runner does not
    # set them.
    self.assertNotIn('trained_small_model_path', commands[0])
    self.assertNotIn('track_ref_reads', commands[0])
    self.assertNotIn('small_model_snp_gq_threshold', commands[0])
    self.assertIn(_SMALL_MODEL_CVO_RECORDS_ARG, commands[2])

  @flagsaver.flagsaver
  def test_disable_small_model_overrides_model_json(self):
    FLAGS.disable_small_model = True
    commands = self._create_wgs_commands(
        self._create_model_dir(_SMALL_MODEL_FLAGS_FOR_CALLING)
    )

    # --nocall_small_model_examples overrides the model.example_info.json.
    self.assertIn(' --nocall_small_model_examples ', commands[0])
    self.assertNotIn('--small_model_cvo_records', commands[2])

  @parameterized.named_parameters(
      dict(
          testcase_name='no_small_model_flags',
          flags_for_calling={'dbg_disable_graph_pruning': True},
      ),
      dict(
          testcase_name='empty_small_model_path',
          flags_for_calling={'trained_small_model_path': ''},
      ),
      dict(testcase_name='no_model_json', flags_for_calling=None),
  )
  @flagsaver.flagsaver
  def test_small_model_not_enabled_by_model_json(self, flags_for_calling):
    commands = self._create_wgs_commands(
        self._create_model_dir(flags_for_calling)
    )

    self.assertIn(' --nocall_small_model_examples ', commands[0])
    self.assertNotIn('--small_model_cvo_records', commands[2])

  @flagsaver.flagsaver
  def test_customized_small_model(self):
    FLAGS.customized_small_model = '/path/to/small/model.keras'
    # The model.example_info.json does not enable the small model.
    commands = self._create_wgs_commands(
        self._create_model_dir({'dbg_disable_graph_pruning': True})
    )

    self.assertIn(' --call_small_model_examples ', commands[0])
    self.assertIn(' --track_ref_reads ', commands[0])
    self.assertIn(
        ' --trained_small_model_path "/path/to/small/model.keras" ',
        commands[0],
    )
    self.assertIn(_SMALL_MODEL_CVO_RECORDS_ARG, commands[2])

  @flagsaver.flagsaver
  def test_disable_small_model_overrides_customized_small_model(self):
    FLAGS.customized_small_model = '/path/to/small/model.keras'
    FLAGS.disable_small_model = True
    commands = self._create_wgs_commands(
        self._create_model_dir(_SMALL_MODEL_FLAGS_FOR_CALLING)
    )

    self.assertIn(' --nocall_small_model_examples ', commands[0])
    self.assertNotIn('trained_small_model_path', commands[0])
    self.assertNotIn('track_ref_reads', commands[0])
    self.assertNotIn('--small_model_cvo_records', commands[2])

  @parameterized.named_parameters(
      dict(testcase_name='checkpoint_prefix', use_saved_model_dir=False),
      dict(testcase_name='saved_model_dir', use_saved_model_dir=True),
  )
  @flagsaver.flagsaver
  def test_postprocess_checkpoint_json(self, use_saved_model_dir):
    """postprocess_variants gets --checkpoint_json when the model has one.

    Args:
      use_saved_model_dir: If True, --customized_model is the model directory
        (like a SavedModel). Otherwise it is a checkpoint prefix inside it.
    """
    tmp_dir = self.create_tempdir()
    model_dir = tmp_dir.full_path
    model_ckpt_json = tmp_dir.create_file(
        'model.example_info.json', content='{}'
    ).full_path
    FLAGS.model_type = 'WES'
    FLAGS.ref = 'your_ref'
    FLAGS.reads = 'your_bam'
    FLAGS.pangenome = 'your_pangenome.gbz.db'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.num_shards = 64
    FLAGS.customized_model = (
        model_dir if use_saved_model_dir else f'{model_dir}/model.ckpt'
    )
    commands = run_pangenome_aware_deepvariant.create_all_commands_and_logfiles(
        '/tmp/pangenome_aware_deepvariant_tmp_output', used_in_test=True
    )

    self.assertIn(f'--checkpoint_json "{model_ckpt_json}"', commands[2][0])

  @flagsaver.flagsaver
  def test_postprocess_no_checkpoint_json(self):
    """postprocess_variants gets no --checkpoint_json if the file is missing."""
    model_dir = self.create_tempdir().full_path
    FLAGS.model_type = 'WES'
    FLAGS.ref = 'your_ref'
    FLAGS.reads = 'your_bam'
    FLAGS.pangenome = 'your_pangenome.gbz.db'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.num_shards = 64
    FLAGS.customized_model = f'{model_dir}/model.ckpt'
    commands = run_pangenome_aware_deepvariant.create_all_commands_and_logfiles(
        '/tmp/pangenome_aware_deepvariant_tmp_output', used_in_test=True
    )

    self.assertNotIn('--checkpoint_json', commands[2][0])

  def test_get_model_ckpt_json(self):
    tmp_dir = self.create_tempdir()
    model_dir = tmp_dir.full_path
    self.assertIsNone(
        run_pangenome_aware_deepvariant.get_model_ckpt_json(
            f'{model_dir}/model.ckpt'
        )
    )
    model_ckpt_json = tmp_dir.create_file(
        'model.example_info.json', content='{}'
    ).full_path
    self.assertEqual(
        run_pangenome_aware_deepvariant.get_model_ckpt_json(
            f'{model_dir}/model.ckpt'
        ),
        model_ckpt_json,
    )
    self.assertEqual(
        run_pangenome_aware_deepvariant.get_model_ckpt_json(model_dir),
        model_ckpt_json,
    )

  @flagsaver.flagsaver
  def test_check_flags_missing_model_json(self):
    """check_flags raises if the customized model has no JSON next to it."""
    model_dir = self.create_tempdir().full_path
    FLAGS.model_type = 'WGS'
    FLAGS.customized_model = f'{model_dir}/model.ckpt'
    with self.assertRaisesRegex(RuntimeError, 'model.example_info.json'):
      run_pangenome_aware_deepvariant.check_flags()

  @flagsaver.flagsaver
  def test_check_flags_bare_checkpoint_filename(self):
    """check_flags finds the JSON in the current directory for a bare prefix."""
    tmp_dir = self.create_tempdir()
    tmp_dir.create_file('model.example_info.json', content='{}')
    self.enter_context(_chdir(tmp_dir.full_path))
    FLAGS.model_type = 'WGS'
    FLAGS.customized_model = 'model.ckpt'
    run_pangenome_aware_deepvariant.check_flags()

  @flagsaver.flagsaver
  def test_call_variants_sharded_commands(self):
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.reads = 'your_bam'
    FLAGS.pangenome = 'your_pangenome.gbz.db'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.output_gvcf = 'your_gvcf'
    FLAGS.num_shards = 64
    FLAGS.num_call_variants_shards = 4
    commands = run_pangenome_aware_deepvariant.create_all_commands_and_logfiles(
        '/tmp/deepvariant_tmp_output', used_in_test=True
    )
    call_variants_cmd = commands[1][0]
    self.assertIn(
        'seq 0 3 | parallel -q --halt 2 --line-buffer', call_variants_cmd
    )
    self.assertIn('--num_tasks "4"', call_variants_cmd)
    self.assertIn('--task_id {}', call_variants_cmd)
    self.assertIn(
        '--outfile'
        ' "/tmp/deepvariant_tmp_output/call_variants_output@4.tfrecord.gz"',
        call_variants_cmd,
    )
    self.assertIn(
        '--infile'
        ' "/tmp/deepvariant_tmp_output/call_variants_output@4.tfrecord.gz"',
        commands[2][0],
    )

  @flagsaver.flagsaver
  def test_env_path_overrides(self):
    models_root = self.create_tempdir().full_path
    model_dir = os.path.join(models_root, 'pangenome_aware_deepvariant', 'wgs')
    os.makedirs(model_dir)
    with open(os.path.join(model_dir, 'model.example_info.json'), 'w') as f:
      json.dump({'flags_for_calling': _SMALL_MODEL_FLAGS_FOR_CALLING}, f)
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.reads = 'your_bam'
    FLAGS.pangenome = os.path.join(models_root, 'panel.gbz')
    FLAGS.output_vcf = 'your_vcf.vcf.gz'
    FLAGS.vcf_stats_report = True
    FLAGS.logging_dir = self.create_tempdir().full_path
    FLAGS.runtime_report = True
    with mock.patch.dict(
        os.environ,
        {
            'DV_BIN_PATH': '/custom/bin/',
            'DV_MODELS_PATH': f'{models_root}/',
            'DV_SMALLMODELS_PATH': '/custom/smallmodels/',
        },
        clear=True,
    ):
      commands = (
          run_pangenome_aware_deepvariant.create_all_commands_and_logfiles(
              '/tmp/pangenome_aware_deepvariant_tmp_output', used_in_test=True
          )
      )
    self.assertLen(commands, 6)
    for idx, binary in enumerate((
        'construct_gbz_base_db',
        'make_examples_pangenome_aware_dv',
        'call_variants',
        'postprocess_variants',
        'vcf_stats_report',
        'runtime_by_region_vis',
    )):
      self.assertIn(f'/custom/bin/{binary}', commands[idx][0])
    self.assertIn(f'--checkpoint "{model_dir}"', commands[1][0])
    self.assertIn(
        '--trained_small_model_path'
        ' "/custom/smallmodels/pangenome_aware_deepvariant/wgs/model.keras"',
        commands[1][0],
    )
    self.assertIn(f'--checkpoint "{model_dir}"', commands[2][0])
    self.assertIn(
        f'--checkpoint_json "{model_dir}/model.example_info.json"',
        commands[3][0],
    )

  @flagsaver.flagsaver
  def test_env_bin_path_bazel_bin_layout(self):
    dv_bin = self.create_tempdir()
    gbz_bin = dv_bin.create_file('gbz_base/construct_gbz_base_db')
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.reads = 'your_bam'
    FLAGS.pangenome = os.path.join(dv_bin.full_path, 'panel.gbz')
    FLAGS.output_vcf = 'your_vcf.vcf.gz'
    with mock.patch.dict(
        os.environ, {'DV_BIN_PATH': dv_bin.full_path}, clear=True
    ):
      commands = (
          run_pangenome_aware_deepvariant.create_all_commands_and_logfiles(
              '/tmp/pangenome_aware_deepvariant_tmp_output', used_in_test=True
          )
      )
    self.assertIn(gbz_bin.full_path, commands[0][0])
    self.assertIn(
        f'{dv_bin.full_path}/make_examples_pangenome_aware_dv', commands[1][0]
    )


@contextlib.contextmanager
def _chdir(path):
  """Changes the working directory to `path` and restores it on exit.

  Args:
    path: Directory to change into.

  Yields:
    None.
  """
  old_cwd = os.getcwd()
  os.chdir(path)
  try:
    yield
  finally:
    os.chdir(old_cwd)


if __name__ == '__main__':
  absltest.main()
