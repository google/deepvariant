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
import json
import os
from unittest import mock

from absl import flags
from absl.testing import absltest
from absl.testing import flagsaver
from absl.testing import parameterized

from deepvariant.opensource_only.scripts import run_deepsomatic

FLAGS = flags.FLAGS


class RunDeepSomaticTest(parameterized.TestCase):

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
    FLAGS.reads_tumor = 'your_tumor_bam'
    FLAGS.reads_normal = 'your_normal_bam'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.output_gvcf = 'your_gvcf'
    FLAGS.num_shards = 64
    FLAGS.customized_model = '/opt/models/wgs/model.ckpt'
    commands = run_deepsomatic.create_all_commands_and_logfiles(
        '/tmp/deepsomatic_tmp_output', used_in_test=True
    )

    extra_args_plus_gvcf = (
        '--gvcf "/tmp/deepsomatic_tmp_output/gvcf.tfrecord@64.gz"'
    )

    self.assertEqual(
        commands[0][0],
        'time seq 0 63 | parallel -q --halt 2 --line-buffer'
        ' /opt/deepvariant/bin/make_examples_somatic --mode calling --ref'
        ' "your_ref" --reads_tumor "your_tumor_bam" --reads_normal'
        ' "your_normal_bam" --examples'
        ' "/tmp/deepsomatic_tmp_output/make_examples_somatic.tfrecord@64.gz"'
        ' --checkpoint "/opt/models/wgs/model.ckpt"'
        ' --nocall_small_model_examples'
        ' %s'
        ' --task {}' % (extra_args_plus_gvcf),
    )
    call_variants_bin = 'call_variants'
    self.assertEqual(
        commands[1][0],
        'time /opt/deepvariant/bin/{} --outfile'
        ' "/tmp/deepsomatic_tmp_output/call_variants_output.tfrecord.gz"'
        ' --examples'
        ' "/tmp/deepsomatic_tmp_output/make_examples_somatic.tfrecord@64.gz"'
        ' --checkpoint "/opt/models/{}/model.ckpt"'.format(
            call_variants_bin, model_type.lower()
        ),
    )
    self.assertEqual(
        commands[2][0],
        (
            'time /opt/deepvariant/bin/postprocess_variants '
            '--ref "your_ref" '
            '--infile '
            '"/tmp/deepsomatic_tmp_output/call_variants_output.tfrecord.gz" '
            '--outfile "your_vcf" '
            '--process_somatic=true '
            '--gvcf_outfile "your_gvcf" '
            '--nonvariant_site_tfrecord_path '
            '"/tmp/deepsomatic_tmp_output/gvcf.tfrecord@64.gz"'
        ),
    )

  @flagsaver.flagsaver
  def test_customized_model_json(self):
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.reads_tumor = 'your_tumor_bam'
    FLAGS.reads_normal = 'your_normal_bam'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.output_gvcf = 'your_gvcf'
    FLAGS.num_shards = 64
    FLAGS.customized_model = '/opt/models/wgs/model.ckpt'
    FLAGS.customized_model_json = '/opt/models/wgs/model.json'
    commands = run_deepsomatic.create_all_commands_and_logfiles(
        '/tmp/deepsomatic_tmp_output', used_in_test=True
    )

    extra_args_plus_gvcf = (
        '--gvcf "/tmp/deepsomatic_tmp_output/gvcf.tfrecord@64.gz"'
    )

    self.assertEqual(
        commands[0][0],
        'time seq 0 63 | parallel -q --halt 2 --line-buffer'
        ' /opt/deepvariant/bin/make_examples_somatic --mode calling --ref'
        ' "your_ref" --reads_tumor "your_tumor_bam" --reads_normal'
        ' "your_normal_bam" --examples'
        ' "/tmp/deepsomatic_tmp_output/make_examples_somatic.tfrecord@64.gz"'
        ' --checkpoint "/opt/models/wgs/model.ckpt"'
        ' --checkpoint_json "/opt/models/wgs/model.json"'
        ' --nocall_small_model_examples'
        ' %s'
        ' --task {}' % (extra_args_plus_gvcf),
    )

  @flagsaver.flagsaver
  def test_small_model_enabled_via_json(self):
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.reads_tumor = 'your_tumor_bam'
    FLAGS.reads_normal = 'your_normal_bam'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.output_gvcf = 'your_gvcf'
    FLAGS.num_shards = 64
    FLAGS.customized_model = '/opt/models/wgs/model.ckpt'
    json_path = '/opt/models/wgs/model.json'
    FLAGS.customized_model_json = json_path

    # Content that enables small model
    json_content = {
        'flags_for_calling': {
            'trained_small_model_path': '/path/to/small_model'
        }
    }

    with absltest.mock.patch.object(
        run_deepsomatic.tf.io.gfile, 'exists'
    ) as mock_exists:
      with absltest.mock.patch.object(
          run_deepsomatic.tf.io.gfile, 'GFile'
      ) as mock_gfile:
        mock_exists.side_effect = lambda p: p == json_path
        mock_gfile.side_effect = absltest.mock.mock_open(
            read_data=json.dumps(json_content)
        )

        commands = run_deepsomatic.create_all_commands_and_logfiles(
            '/tmp/deepsomatic_tmp_output', used_in_test=True
        )

    # Check make_examples_somatic command
    self.assertIn('--call_small_model_examples', commands[0][0])
    mock_gfile.assert_called_once_with(json_path)

    # Check postprocess_variants command
    self.assertIn(
        '--checkpoint_json "/opt/models/wgs/model.json"', commands[2][0]
    )
    self.assertIn('--small_model_cvo_records', commands[2][0])

  @flagsaver.flagsaver
  def test_disable_small_model_overrides_model_json(self):
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.reads_tumor = 'your_tumor_bam'
    FLAGS.reads_normal = 'your_normal_bam'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.num_shards = 64
    FLAGS.customized_model = '/opt/models/wgs/model.ckpt'
    FLAGS.customized_model_json = self.create_tempfile(
        'model.example_info.json',
        content=json.dumps({
            'flags_for_calling': {
                'call_small_model_examples': True,
                'trained_small_model_path': '/path/to/small_model',
            }
        }),
    ).full_path
    FLAGS.disable_small_model = True

    commands = run_deepsomatic.create_all_commands_and_logfiles(
        '/tmp/deepsomatic_tmp_output', used_in_test=True
    )

    self.assertIn(' --nocall_small_model_examples ', commands[0][0])
    self.assertNotIn('--small_model_cvo_records', commands[2][0])

  @parameterized.parameters(
      ('WGS', True),
      ('WGS', False),
  )
  @flagsaver.flagsaver
  def test_process_somatic(self, model_type, process_somatic):
    FLAGS.model_type = model_type
    FLAGS.ref = 'your_ref'
    FLAGS.reads_tumor = 'your_tumor_bam'
    FLAGS.reads_normal = 'your_normal_bam'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.output_gvcf = 'your_gvcf'
    FLAGS.num_shards = 64
    FLAGS.customized_model = '/opt/models/wgs/model.ckpt'
    FLAGS.process_somatic = process_somatic
    commands = run_deepsomatic.create_all_commands_and_logfiles(
        '/tmp/deepsomatic_tmp_output', used_in_test=True
    )

    extra_args_plus_gvcf = (
        '--gvcf "/tmp/deepsomatic_tmp_output/gvcf.tfrecord@64.gz"'
    )

    self.assertEqual(
        commands[0][0],
        'time seq 0 63 | parallel -q --halt 2 --line-buffer'
        ' /opt/deepvariant/bin/make_examples_somatic --mode calling --ref'
        ' "your_ref" --reads_tumor "your_tumor_bam" --reads_normal'
        ' "your_normal_bam" --examples'
        ' "/tmp/deepsomatic_tmp_output/make_examples_somatic.tfrecord@64.gz"'
        ' --checkpoint "/opt/models/wgs/model.ckpt"'
        ' --nocall_small_model_examples'
        ' %s'
        ' --task {}' % (extra_args_plus_gvcf),
    )
    call_variants_bin = 'call_variants'
    self.assertEqual(
        commands[1][0],
        'time /opt/deepvariant/bin/{} --outfile'
        ' "/tmp/deepsomatic_tmp_output/call_variants_output.tfrecord.gz"'
        ' --examples'
        ' "/tmp/deepsomatic_tmp_output/make_examples_somatic.tfrecord@64.gz"'
        ' --checkpoint "/opt/models/{}/model.ckpt"'.format(
            call_variants_bin, model_type.lower()
        ),
    )
    if process_somatic:
      self.assertEqual(
          commands[2][0],
          (
              'time /opt/deepvariant/bin/postprocess_variants '
              '--ref "your_ref" '
              '--infile '
              '"/tmp/deepsomatic_tmp_output/call_variants_output.tfrecord.gz" '
              '--outfile "your_vcf" '
              '--process_somatic=true '
              '--gvcf_outfile "your_gvcf" '
              '--nonvariant_site_tfrecord_path '
              '"/tmp/deepsomatic_tmp_output/gvcf.tfrecord@64.gz"'
          ),
      )
    else:
      self.assertEqual(
          commands[2][0],
          (
              'time /opt/deepvariant/bin/postprocess_variants '
              '--ref "your_ref" '
              '--infile '
              '"/tmp/deepsomatic_tmp_output/call_variants_output.tfrecord.gz" '
              '--outfile "your_vcf" '
              '--noprocess_somatic '
              '--gvcf_outfile "your_gvcf" '
              '--nonvariant_site_tfrecord_path '
              '"/tmp/deepsomatic_tmp_output/gvcf.tfrecord@64.gz"'
          ),
      )

  @parameterized.parameters(
      (None, None),
      ('your_tumor_sample_name', 'your_normal_sample_name'),
      ('just_tumor_sample_name', None),
  )
  @flagsaver.flagsaver
  def test_sample_name_command(self, sample_name_tumor, sample_name_normal):
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.reads_tumor = 'your_tumor_bam'
    FLAGS.reads_normal = 'your_normal_bam'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.output_gvcf = None
    FLAGS.num_shards = 64
    FLAGS.regions = None
    FLAGS.sample_name_tumor = sample_name_tumor
    FLAGS.sample_name_normal = sample_name_normal
    FLAGS.customized_model = '/opt/models/wgs/model.ckpt'
    commands = run_deepsomatic.create_all_commands_and_logfiles(
        '/tmp/deepsomatic_tmp_output', used_in_test=True
    )

    extra_sample_name_flag = ''
    if sample_name_normal is not None:
      extra_sample_name_flag += f' --sample_name_normal "{sample_name_normal}"'
    if sample_name_tumor is not None:
      extra_sample_name_flag += f' --sample_name_tumor "{sample_name_tumor}"'

    self.assertEqual(
        commands[0][0],
        'time seq 0 63 | parallel -q --halt 2 --line-buffer'
        ' /opt/deepvariant/bin/make_examples_somatic --mode calling --ref'
        ' "your_ref" --reads_tumor "your_tumor_bam" --reads_normal'
        ' "your_normal_bam" --examples'
        ' "/tmp/deepsomatic_tmp_output/make_examples_somatic.tfrecord@64.gz"'
        ' --checkpoint "/opt/models/wgs/model.ckpt"'
        ' --nocall_small_model_examples'
        '%s'
        ' --task {}' % extra_sample_name_flag,
    )
    self.assertEqual(
        commands[1][0],
        (
            'time /opt/deepvariant/bin/call_variants --outfile'
            ' "/tmp/deepsomatic_tmp_output/call_variants_output.tfrecord.gz"'
            ' --examples'
            ' "/tmp/deepsomatic_tmp_output/make_examples_somatic.tfrecord@64.gz"'
            ' --checkpoint "/opt/models/wgs/model.ckpt"'
        ),
    )
    self.assertEqual(
        commands[2][0],
        'time /opt/deepvariant/bin/postprocess_variants '
        '--ref "your_ref" '
        '--infile '
        '"/tmp/deepsomatic_tmp_output/call_variants_output.tfrecord.gz" '
        '--outfile "your_vcf" '
        '--process_somatic=true',
    )

  @parameterized.parameters(
      (
          'keep_secondary_alignments=true',
          '--keep_secondary_alignments',
      ),
      (
          'keep_secondary_alignments=false',
          '--nokeep_secondary_alignments',
      ),
      (
          'keep_secondary_alignments=true,keep_supplementary_alignments=true',
          '--keep_secondary_alignments --keep_supplementary_alignments',
      ),
      (
          'use_ref_for_cram=true,keep_secondary_alignments=true,'
          + 'keep_supplementary_alignments=false',
          '--keep_secondary_alignments --nokeep_supplementary_alignments '
          + '--use_ref_for_cram',
      ),
  )
  @flagsaver.flagsaver
  def test_make_examples_extra_args_boolean(
      self, make_examples_extra_args, expected_args
  ):
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.reads_tumor = 'your_tumor_bam'
    FLAGS.reads_normal = 'your_normal_bam'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.output_gvcf = 'your_gvcf'
    FLAGS.num_shards = 64
    FLAGS.make_examples_extra_args = make_examples_extra_args
    FLAGS.customized_model = '/opt/models/wgs/model.ckpt'
    commands = run_deepsomatic.create_all_commands_and_logfiles(
        '/tmp/deepsomatic_tmp_output', used_in_test=True
    )
    self.assertEqual(
        commands[0][0],
        'time seq 0 63 | parallel -q --halt 2 --line-buffer'
        ' /opt/deepvariant/bin/make_examples_somatic --mode calling --ref'
        ' "your_ref" --reads_tumor "your_tumor_bam" --reads_normal'
        ' "your_normal_bam" --examples'
        ' "/tmp/deepsomatic_tmp_output/make_examples_somatic.tfrecord@64.gz"'
        ' --checkpoint "/opt/models/wgs/model.ckpt"'
        ' --nocall_small_model_examples --gvcf'
        ' "/tmp/deepsomatic_tmp_output/gvcf.tfrecord@64.gz" %s'
        ' --task {}' % expected_args,
    )

  @flagsaver.flagsaver
  def test_logging_dir(self):
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.reads_tumor = 'your_tumor_bam'
    FLAGS.reads_normal = 'your_normal_bam'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.output_gvcf = 'your_gvcf'
    FLAGS.num_shards = 64
    FLAGS.logging_dir = '/tmp/deepsomatic_tmp_output/LOGDIR'
    FLAGS.customized_model = '/opt/models/wgs/model.ckpt'
    commands = run_deepsomatic.create_all_commands_and_logfiles(
        '/tmp/deepsomatic_tmp_output', used_in_test=True
    )

    self.assertEqual(
        commands[0][0],
        (
            'time seq 0 63 | parallel -q --halt 2 --line-buffer'
            ' /opt/deepvariant/bin/make_examples_somatic --mode calling --ref'
            ' "your_ref" --reads_tumor "your_tumor_bam" --reads_normal'
            ' "your_normal_bam" --examples'
            ' "/tmp/deepsomatic_tmp_output/make_examples_somatic.tfrecord@64.gz"'
            ' --checkpoint "/opt/models/wgs/model.ckpt"'
            ' --nocall_small_model_examples --gvcf'
            ' "/tmp/deepsomatic_tmp_output/gvcf.tfrecord@64.gz" --task {}'
        ),
    )

  @parameterized.parameters(
      ('chr1:20-30', '--regions "chr1:20-30"'),
      ('chr1:20-30 chr2:100-200', '--regions "chr1:20-30 chr2:100-200"'),
      ("'chr1:20-30 chr2:100-200'", "--regions 'chr1:20-30 chr2:100-200'"),
  )
  @flagsaver.flagsaver
  def test_make_examples_regions(self, regions, expected_args):
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.reads_tumor = 'your_tumor_bam'
    FLAGS.reads_normal = 'your_normal_bam'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.output_gvcf = 'your_gvcf'
    FLAGS.num_shards = 64
    FLAGS.regions = regions
    FLAGS.customized_model = '/opt/models/wgs/model.ckpt'
    commands = run_deepsomatic.create_all_commands_and_logfiles(
        '/tmp/deepsomatic_tmp_output', used_in_test=True
    )

    self.assertEqual(
        commands[0][0],
        'time seq 0 63 | parallel -q --halt 2 --line-buffer'
        ' /opt/deepvariant/bin/make_examples_somatic --mode calling --ref'
        ' "your_ref" --reads_tumor "your_tumor_bam" --reads_normal'
        ' "your_normal_bam" --examples'
        ' "/tmp/deepsomatic_tmp_output/make_examples_somatic.tfrecord@64.gz"'
        ' --checkpoint "/opt/models/wgs/model.ckpt"'
        ' --nocall_small_model_examples --gvcf'
        ' "/tmp/deepsomatic_tmp_output/gvcf.tfrecord@64.gz" %s'
        ' --task {}' % expected_args,
    )

  @flagsaver.flagsaver
  def test_make_examples_extra_args_invalid(self):
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.reads_tumor = 'your_tumor_bam'
    FLAGS.reads_normal = 'your_normal_bam'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.output_gvcf = 'your_gvcf'
    FLAGS.num_shards = 64
    FLAGS.make_examples_extra_args = 'keep_secondary_alignments'
    FLAGS.customized_model = '/opt/models/wgs/model.ckpt'
    with self.assertRaisesRegex(ValueError, 'not enough values to unpack'):
      _ = run_deepsomatic.create_all_commands_and_logfiles(
          '/tmp/deepsomatic_tmp_output', used_in_test=True
      )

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
      (
          'activation_layers="foo,bar,baz",include_debug_info=true',
          '--activation_layers "foo,bar,baz" --include_debug_info',
      ),
  )
  @flagsaver.flagsaver
  def test_call_variants_extra_args(
      self, call_variants_extra_args, expected_args
  ):
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.reads_tumor = 'your_tumor_bam'
    FLAGS.reads_normal = 'your_normal_bam'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.output_gvcf = 'your_gvcf'
    FLAGS.num_shards = 64
    FLAGS.call_variants_extra_args = call_variants_extra_args
    FLAGS.customized_model = '/opt/models/wgs/model.ckpt'
    commands = run_deepsomatic.create_all_commands_and_logfiles(
        '/tmp/deepsomatic_tmp_output', used_in_test=True
    )

    self.assertEqual(
        commands[1][0],
        'time /opt/deepvariant/bin/call_variants --outfile'
        ' "/tmp/deepsomatic_tmp_output/call_variants_output.tfrecord.gz"'
        ' --examples'
        ' "/tmp/deepsomatic_tmp_output/make_examples_somatic.tfrecord@64.gz"'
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
    FLAGS.reads_tumor = 'your_tumor_bam'
    FLAGS.reads_normal = 'your_normal_bam'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.output_gvcf = 'your_gvcf'
    FLAGS.num_shards = 64
    FLAGS.postprocess_variants_extra_args = postprocess_variants_extra_args
    FLAGS.customized_model = '/opt/models/wgs/model.ckpt'
    commands = run_deepsomatic.create_all_commands_and_logfiles(
        '/tmp/deepsomatic_tmp_output', used_in_test=True
    )

    self.assertEqual(
        commands[2][0],
        'time /opt/deepvariant/bin/postprocess_variants '
        '--ref "your_ref" '
        '--infile '
        '"/tmp/deepsomatic_tmp_output/call_variants_output.tfrecord.gz" '
        '--outfile "your_vcf" '
        '--process_somatic=true '
        '--gvcf_outfile "your_gvcf" '
        '--nonvariant_site_tfrecord_path '
        '"/tmp/deepsomatic_tmp_output/gvcf.tfrecord@64.gz" '
        '%s' % expected_args,
    )

  @flagsaver.flagsaver
  def test_somatic_min_prob_ratio(self):
    FLAGS.model_type = 'WGS_TUMOR_ONLY'
    FLAGS.ref = 'your_ref'
    FLAGS.reads_tumor = 'your_tumor_bam'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.num_shards = 64
    FLAGS.somatic_min_prob_ratio = 0.2
    FLAGS.customized_model = '/opt/models/wgs_tumor_only/model.ckpt'
    commands = run_deepsomatic.create_all_commands_and_logfiles(
        '/tmp/deepsomatic_tmp_output', used_in_test=True
    )

    self.assertEqual(
        commands[2][0],
        'time /opt/deepvariant/bin/postprocess_variants '
        '--ref "your_ref" '
        '--infile '
        '"/tmp/deepsomatic_tmp_output/call_variants_output.tfrecord.gz" '
        '--outfile "your_vcf" '
        '--process_somatic=true '
        '--somatic_min_prob_ratio "0.2"',
    )

  @flagsaver.flagsaver
  def test_pon_min_af(self):
    FLAGS.model_type = 'WGS_TUMOR_ONLY'
    FLAGS.ref = 'your_ref'
    FLAGS.reads_tumor = 'your_tumor_bam'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.num_shards = 64
    FLAGS.use_default_pon_filtering = True
    FLAGS.pon_min_af = 1e-5
    FLAGS.customized_model = '/opt/models/wgs_tumor_only/model.ckpt'
    commands = run_deepsomatic.create_all_commands_and_logfiles(
        '/tmp/deepsomatic_tmp_output', used_in_test=True
    )

    self.assertEqual(
        commands[2][0],
        'time /opt/deepvariant/bin/postprocess_variants '
        '--ref "your_ref" '
        '--infile '
        '"/tmp/deepsomatic_tmp_output/call_variants_output.tfrecord.gz" '
        '--outfile "your_vcf" '
        '--process_somatic=true '
        '--pon_filtering '
        '"/opt/models/deepsomatic/pons/'
        'PON_gnomad_1000g_CoLoRSdb.GRCh38.vcf.gz" '
        '--pon_min_af "1e-05"',
    )

  @parameterized.parameters(
      ('WGS_TUMOR_ONLY',),
      ('WES_TUMOR_ONLY',),
      ('FFPE_WGS_TUMOR_ONLY',),
      ('FFPE_WES_TUMOR_ONLY',),
      ('PACBIO_TUMOR_ONLY',),
      ('ONT_TUMOR_ONLY',),
  )
  @flagsaver.flagsaver
  def test_use_default_pon_filtering(self, model_type):
    FLAGS.model_type = model_type
    FLAGS.ref = 'your_ref'
    FLAGS.reads_tumor = 'your_tumor_bam'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.num_shards = 64
    FLAGS.use_default_pon_filtering = True
    FLAGS.customized_model = '/opt/models/wgs_tumor_only/model.ckpt'
    commands = run_deepsomatic.create_all_commands_and_logfiles(
        '/tmp/deepsomatic_tmp_output', used_in_test=True
    )

    self.assertEqual(
        commands[2][0],
        'time /opt/deepvariant/bin/postprocess_variants '
        '--ref "your_ref" '
        '--infile '
        '"/tmp/deepsomatic_tmp_output/call_variants_output.tfrecord.gz" '
        '--outfile "your_vcf" '
        '--process_somatic=true '
        '--pon_filtering '
        '"/opt/models/deepsomatic/pons/'
        'PON_gnomad_1000g_CoLoRSdb.GRCh38.vcf.gz"',
    )

  @parameterized.named_parameters(
      dict(
          testcase_name='comma separated, double quotes',
          input_str='some_flag=true,channel_list="foo,bar,baz"',
          expected_list=[
              'some_flag=true',
              'channel_list="foo,bar,baz"',
          ],
      ),
      dict(
          testcase_name='comma separated, single quotes',
          input_str="some_flag=true,channel_list='foo,bar'",
          expected_list=[
              'some_flag=true',
              "channel_list='foo,bar'",
          ],
      ),
      dict(
          testcase_name='quotes with no comma',
          input_str='channel_list="foo"',
          expected_list=['channel_list="foo"'],
      ),
  )
  def test_split_extra_args(self, input_str, expected_list):
    self.assertEqual(run_deepsomatic.split_extra_args(input_str), expected_list)

  @flagsaver.flagsaver
  def test_steps_make_examples_only(self):
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.reads_tumor = 'your_tumor_bam'
    FLAGS.reads_normal = 'your_normal_bam'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.num_shards = 64
    FLAGS.customized_model = '/opt/models/wgs/model.ckpt'
    FLAGS.steps = 'make_examples'
    commands = run_deepsomatic.create_all_commands_and_logfiles(
        '/tmp/deepsomatic_tmp_output', used_in_test=True
    )
    self.assertLen(commands, 1)
    self.assertIn('/opt/deepvariant/bin/make_examples_somatic', commands[0][0])

  @flagsaver.flagsaver
  def test_steps_call_variants_only(self):
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.reads_tumor = 'your_tumor_bam'
    FLAGS.reads_normal = 'your_normal_bam'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.num_shards = 64
    FLAGS.customized_model = '/opt/models/wgs/model.ckpt'
    FLAGS.steps = 'call_variants'
    commands = run_deepsomatic.create_all_commands_and_logfiles(
        '/tmp/deepsomatic_tmp_output', used_in_test=True
    )
    self.assertLen(commands, 1)
    self.assertIn('/opt/deepvariant/bin/call_variants', commands[0][0])

  @flagsaver.flagsaver
  def test_steps_postprocess_variants_only(self):
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.reads_tumor = 'your_tumor_bam'
    FLAGS.reads_normal = 'your_normal_bam'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.num_shards = 64
    FLAGS.customized_model = '/opt/models/wgs/model.ckpt'
    FLAGS.steps = 'postprocess_variants'
    commands = run_deepsomatic.create_all_commands_and_logfiles(
        '/tmp/deepsomatic_tmp_output', used_in_test=True
    )
    self.assertLen(commands, 1)
    self.assertIn('/opt/deepvariant/bin/postprocess_variants', commands[0][0])

  @flagsaver.flagsaver
  def test_make_examples_shards_offset_and_count(self):
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.reads_tumor = 'your_tumor_bam'
    FLAGS.reads_normal = 'your_normal_bam'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.num_shards = 64
    FLAGS.customized_model = '/opt/models/wgs/model.ckpt'
    FLAGS.steps = 'make_examples'
    FLAGS.make_examples_shards_offset = 16
    FLAGS.make_examples_shards_count = 16
    commands = run_deepsomatic.create_all_commands_and_logfiles(
        '/tmp/deepsomatic_tmp_output', used_in_test=True
    )
    self.assertIn('seq 16 31 |', commands[0][0])

  @flagsaver.flagsaver
  def test_check_flags_multishard_checkpoint(self):
    temp_dir = self.create_tempdir().full_path
    prefix = os.path.join(temp_dir, 'model.ckpt-1000')
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'ref.fasta'
    FLAGS.reads_tumor = 'tumor.bam'
    FLAGS.reads_normal = 'normal.bam'
    FLAGS.output_vcf = 'output.vcf.gz'
    FLAGS.customized_model = prefix

    with open(f'{prefix}.data-00000-of-00002', 'w') as f:
      f.write('')
    with open(f'{prefix}.data-00001-of-00002', 'w') as f:
      f.write('')
    with open(f'{prefix}.index', 'w') as f:
      f.write('')
    with open(os.path.join(temp_dir, 'model.example_info.json'), 'w') as f:
      f.write('{}')

    # Should not raise:
    run_deepsomatic.check_flags()

  @flagsaver.flagsaver
  def test_check_flags_missing_checkpoint_raises(self):
    temp_dir = self.create_tempdir().full_path
    prefix = os.path.join(temp_dir, 'model.ckpt-1000')
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'ref.fasta'
    FLAGS.reads_tumor = 'tumor.bam'
    FLAGS.reads_normal = 'normal.bam'
    FLAGS.output_vcf = 'output.vcf.gz'
    FLAGS.customized_model = prefix

    with self.assertRaises(RuntimeError):
      run_deepsomatic.check_flags()

  @flagsaver.flagsaver
  def test_env_path_overrides(self):
    models_root = self.create_tempdir().full_path
    model_dir = os.path.join(models_root, 'deepsomatic', 'wgs_tumor_only')
    os.makedirs(model_dir)
    with open(os.path.join(model_dir, 'model.example_info.json'), 'w') as f:
      json.dump(
          {
              'flags_for_calling': {
                  'population_vcfs': (
                      '/opt/models/deepsomatic/pons/'
                      'AF_ilmn_PON_DeepVariant.GRCh38.AF0.05.vcf.gz'
                  ),
                  'trained_small_model_path': (
                      '/opt/smallmodels/deepsomatic/wgs_tumor_only/model.keras'
                  ),
              }
          },
          f,
      )
    FLAGS.model_type = 'WGS_TUMOR_ONLY'
    FLAGS.ref = 'your_ref'
    FLAGS.reads_tumor = 'your_tumor_bam'
    FLAGS.output_vcf = 'your_vcf.vcf.gz'
    FLAGS.use_default_pon_filtering = True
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
      commands = run_deepsomatic.create_all_commands_and_logfiles(
          '/tmp/deepsomatic_tmp_output', used_in_test=True
      )
    self.assertLen(commands, 5)
    for idx, binary in enumerate((
        'make_examples_somatic',
        'call_variants',
        'postprocess_variants',
        'vcf_stats_report',
        'runtime_by_region_vis',
    )):
      self.assertIn(f'/custom/bin/{binary}', commands[idx][0])
    self.assertIn(f'--checkpoint "{model_dir}"', commands[0][0])
    self.assertIn(
        f'--population_vcfs "{models_root}/deepsomatic/pons/'
        'AF_ilmn_PON_DeepVariant.GRCh38.AF0.05.vcf.gz"',
        commands[0][0],
    )
    self.assertIn(
        '--trained_small_model_path'
        ' "/custom/smallmodels/deepsomatic/wgs_tumor_only/model.keras"',
        commands[0][0],
    )
    self.assertIn(f'--checkpoint "{model_dir}"', commands[1][0])
    self.assertIn(
        f'--pon_filtering "{models_root}/deepsomatic/pons/'
        'PON_gnomad_1000g_CoLoRSdb.GRCh38.vcf.gz"',
        commands[2][0],
    )


if __name__ == '__main__':
  absltest.main()
