# Copyright 2025 Google LLC.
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
import os
from unittest import mock

from absl import flags
from absl.testing import absltest
from absl.testing import flagsaver
from absl.testing import parameterized

from deepvariant.opensource_only.scripts import run_oracle_inference

FLAGS = flags.FLAGS


class RunOracleInferenceTest(parameterized.TestCase):

  def setUp(self):
    super().setUp()
    self.enter_context(mock.patch.dict(os.environ, {}, clear=False))
    os.environ.pop('DV_BIN_PATH', None)

  @flagsaver.flagsaver
  def test_basic_commands_wgs(self):
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.reads = 'your_bam'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.num_shards = 64
    FLAGS.truth_variants = 'your_truth.vcf'
    FLAGS.confident_regions = 'your_conf.bed'
    FLAGS.labeler_algorithm = 'HAPLOTYPE_LABELER'
    commands = run_oracle_inference.create_all_commands_and_logfiles(
        '/tmp/deepvariant_tmp_output'
    )

    self.assertEqual(
        first=commands[0][0],
        second=(
            'time seq 0 63 | parallel -q --halt 2 --line-buffer'
            ' /opt/deepvariant/bin/make_examples --mode training --ref'
            ' "your_ref" --reads "your_bam" --labeler_algorithm'
            ' "HAPLOTYPE_LABELER" --examples'
            ' "/tmp/deepvariant_tmp_output/make_examples.tfrecord@64.gz"'
            ' --channel_list "BASE_CHANNELS" --max_reads_per_partition 1500'
            ' --partition_size "1000" --confident_regions "your_conf.bed"'
            ' --truth_variants "your_truth.vcf" --task {}'
        ),
    )
    self.assertEqual(
        commands[1][0],
        'time /opt/deepvariant/bin/labeled_examples_to_vcf '
        '--ref "your_ref" --examples'
        ' "/tmp/deepvariant_tmp_output/make_examples.tfrecord@64.gz" '
        '--output_vcf "your_vcf"',
    )
    FLAGS.pangenome = ''
    self.assertEqual(
        run_oracle_inference.create_all_commands_and_logfiles(
            '/tmp/deepvariant_tmp_output'
        ),
        commands,
    )

  # pylint: disable=g-complex-comprehension
  @parameterized.parameters(model_type for model_type in ['PACBIO', 'ONT_R104'])
  # pylint: enable=g-complex-comprehension
  @flagsaver.flagsaver
  def test_basic_commands_long_reads(self, model_type):
    FLAGS.model_type = model_type
    FLAGS.ref = 'your_ref'
    FLAGS.reads = 'your_bam'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.num_shards = 64
    FLAGS.truth_variants = 'your_truth.vcf'
    FLAGS.confident_regions = 'your_conf.bed'
    FLAGS.labeler_algorithm = 'HAPLOTYPE_LABELER'
    commands = run_oracle_inference.create_all_commands_and_logfiles(
        '/tmp/deepvariant_tmp_output'
    )

    self.assertEqual(
        first=commands[0][0],
        second=(
            'time seq 0 63 | parallel -q --halt 2 --line-buffer'
            ' /opt/deepvariant/bin/make_examples --mode training --ref'
            ' "your_ref" --reads "your_bam" --labeler_algorithm'
            ' "HAPLOTYPE_LABELER" --examples'
            ' "/tmp/deepvariant_tmp_output/make_examples.tfrecord@64.gz"'
            ' --channel_list "BASE_CHANNELS" --max_reads_per_partition 1500'
            ' --partition_size "25000" --confident_regions "your_conf.bed"'
            ' --truth_variants "your_truth.vcf" --task {}'
        ),
    )
    self.assertEqual(
        commands[1][0],
        'time /opt/deepvariant/bin/labeled_examples_to_vcf '
        '--ref "your_ref" --examples'
        ' "/tmp/deepvariant_tmp_output/make_examples.tfrecord@64.gz" '
        '--output_vcf "your_vcf"',
    )

  @parameterized.parameters(
      ('your_pangenome.gbz', None, None, None, 'your_pangenome.gbz.db'),
      ('your_pangenome.gbz', 'custom.db', '/tmp/logs', None, 'custom.db'),
      ('your_pangenome.gbz', 'custom_no_ext', None, None, 'custom_no_ext.db'),
      ('your_pangenome.gbz', None, None, 'existing', None),
      ('your_pangenome.gbz', 'custom.db', None, 'existing', None),
      ('your_pangenome.gbz', None, None, 'read_only', None),
      ('your_pangenome.gbz.db', None, None, None, None),
      ('your_pangenome.db', None, None, None, None),
  )
  @flagsaver.flagsaver
  def test_basic_commands_pangenome(
      self,
      pangenome,
      gbz_base_db,
      logging_dir,
      db_dir_state,
      expected_construct_db,
  ):
    """Verifies pangenome commands and construct_gbz_base_db handling.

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
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.num_shards = 64
    FLAGS.truth_variants = 'your_truth.vcf'
    FLAGS.confident_regions = 'your_conf.bed'
    FLAGS.labeler_algorithm = 'HAPLOTYPE_LABELER'
    FLAGS.pangenome = pangenome
    FLAGS.gbz_base_db = gbz_base_db
    FLAGS.logging_dir = logging_dir
    FLAGS.channel_list = 'read_base,base_quality,mapping_quality'
    commands = run_oracle_inference.create_all_commands_and_logfiles(
        '/tmp/deepvariant_tmp_output'
    )

    if expected_construct_db:
      self.assertLen(commands, 3)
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
      self.assertLen(commands, 2)
      make_examples_cmd = commands[0][0]

    self.assertIn(
        '/opt/deepvariant/bin/make_examples_pangenome_aware_dv',
        make_examples_cmd,
    )
    self.assertIn('--mode training', make_examples_cmd)
    self.assertIn(f'--pangenome "{pangenome}"', make_examples_cmd)
    self.assertIn('--use_gbz_base', make_examples_cmd)
    self.assertNotIn('--use_loaded_gbz_shared_memory', make_examples_cmd)
    if gbz_base_db:
      self.assertIn(f'--gbz_base_db "{gbz_base_db}"', make_examples_cmd)
    else:
      self.assertNotIn('--gbz_base_db', make_examples_cmd)
    self.assertIn('make_examples_pangenome.tfrecord@64.gz', make_examples_cmd)
    self.assertIn(
        '--channel_list "read_base,base_quality,mapping_quality"',
        make_examples_cmd,
    )
    self.assertEqual(
        commands[-1][0],
        'time /opt/deepvariant/bin/labeled_examples_to_vcf '
        '--ref "your_ref" --examples'
        ' "/tmp/deepvariant_tmp_output/make_examples_pangenome.tfrecord@64.gz" '
        '--output_vcf "your_vcf"',
    )

  @parameterized.parameters(
      'your_pangenome.bam',
      'your_pangenome_bam',
      'your_pangenome1.gbz,your_pangenome2.gbz',
      'your_pangenome.gbz.db,your_pangenome.gbz',
  )
  @flagsaver.flagsaver
  def test_invalid_pangenome_raises(self, invalid_pangenome):
    """Verifies that a non-.gbz/.db or multi-file --pangenome raises ValueError."""
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.reads = 'your_bam'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.num_shards = 64
    FLAGS.truth_variants = 'your_truth.vcf'
    FLAGS.confident_regions = 'your_conf.bed'
    FLAGS.labeler_algorithm = 'HAPLOTYPE_LABELER'
    FLAGS.pangenome = invalid_pangenome
    with self.assertRaisesRegex(
        ValueError,
        r'Unsupported --pangenome file .* Expected a \.gbz or \.gbz\.db'
        r' \(or \.db\) file\.',
    ):
      run_oracle_inference.check_flags()

  @parameterized.parameters('your_pangenome.gbz.db', 'your_pangenome.db')
  @flagsaver.flagsaver
  def test_gbz_base_db_with_db_pangenome_raises(self, pangenome_path):
    """Verifies setting --gbz_base_db with .db `pangenome_path` raises."""
    FLAGS.reads = 'your_bam'
    FLAGS.pangenome = pangenome_path
    FLAGS.gbz_base_db = 'other_pangenome.db'
    with self.assertRaisesRegex(
        ValueError,
        r'--gbz_base_db cannot be set when --pangenome already ends with \.db',
    ):
      run_oracle_inference.check_flags()

  @flagsaver.flagsaver
  def test_basic_commands_somatic(self):
    FLAGS.model_type = 'WES'
    FLAGS.ref = 'your_ref'
    FLAGS.reads_tumor = 'tumor_bam'
    FLAGS.reads_normal = 'normal_bam'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.num_shards = 64
    FLAGS.truth_variants = 'your_truth.vcf'
    FLAGS.confident_regions = 'your_conf.bed'
    FLAGS.labeler_algorithm = 'HAPLOTYPE_LABELER'
    commands = run_oracle_inference.create_all_commands_and_logfiles(
        '/tmp/deepvariant_tmp_output'
    )

    self.assertEqual(
        first=commands[0][0],
        second=(
            'time seq 0 63 | parallel -q --halt 2 --line-buffer'
            ' /opt/deepvariant/bin/make_examples_somatic --mode training --ref'
            ' "your_ref" --reads_tumor "tumor_bam" --reads_normal "normal_bam"'
            ' --labeler_algorithm "HAPLOTYPE_LABELER" --examples'
            ' "/tmp/deepvariant_tmp_output/make_examples_somatic.tfrecord@64.gz"'
            ' --channel_list "BASE_CHANNELS" --max_reads_per_partition 1500'
            ' --partition_size "1000" --confident_regions "your_conf.bed"'
            ' --truth_variants "your_truth.vcf" --task {}'
        ),
    )
    self.assertEqual(
        commands[1][0],
        'time /opt/deepvariant/bin/labeled_examples_to_vcf '
        '--ref "your_ref" --examples'
        ' "/tmp/deepvariant_tmp_output/make_examples_somatic.tfrecord@64.gz" '
        '--output_vcf "your_vcf"',
    )

  @flagsaver.flagsaver
  def test_basic_commands_somatic_with_sample_name(self):
    FLAGS.model_type = 'WES'
    FLAGS.ref = 'your_ref'
    FLAGS.reads_tumor = 'tumor_bam'
    FLAGS.reads_normal = 'normal_bam'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.num_shards = 64
    FLAGS.truth_variants = 'your_truth.vcf'
    FLAGS.confident_regions = 'your_conf.bed'
    FLAGS.labeler_algorithm = 'HAPLOTYPE_LABELER'
    FLAGS.sample_name_tumor = 'tumor_sample'
    FLAGS.sample_name_normal = 'normal_sample'
    commands = run_oracle_inference.create_all_commands_and_logfiles(
        '/tmp/deepvariant_tmp_output'
    )

    self.assertEqual(
        first=commands[0][0],
        second=(
            'time seq 0 63 | parallel -q --halt 2 --line-buffer'
            ' /opt/deepvariant/bin/make_examples_somatic --mode training --ref'
            ' "your_ref" --reads_tumor "tumor_bam" --reads_normal "normal_bam"'
            ' --labeler_algorithm "HAPLOTYPE_LABELER" --examples'
            ' "/tmp/deepvariant_tmp_output/make_examples_somatic.tfrecord@64.gz"'
            ' --channel_list "BASE_CHANNELS" --max_reads_per_partition 1500'
            ' --partition_size "1000" --confident_regions "your_conf.bed"'
            ' --sample_name_normal "normal_sample" --sample_name_tumor'
            ' "tumor_sample" --truth_variants "your_truth.vcf" --task {}'
        ),
    )
    self.assertEqual(
        commands[1][0],
        'time /opt/deepvariant/bin/labeled_examples_to_vcf '
        '--ref "your_ref" --examples'
        ' "/tmp/deepvariant_tmp_output/make_examples_somatic.tfrecord@64.gz" '
        '--output_vcf "your_vcf" --sample_name "tumor_sample"',
    )

  @parameterized.named_parameters(
      dict(
          testcase_name='germline',
          somatic=False,
          expected_bin='/custom/bin/make_examples',
      ),
      dict(
          testcase_name='somatic',
          somatic=True,
          expected_bin='/custom/bin/make_examples_somatic',
      ),
  )
  @flagsaver.flagsaver
  def test_env_bin_path_override(self, somatic, expected_bin):
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.truth_variants = 'your_truth.vcf'
    FLAGS.confident_regions = 'your_conf.bed'
    FLAGS.labeler_algorithm = 'HAPLOTYPE_LABELER'
    if somatic:
      FLAGS.reads_tumor = 'tumor_bam'
      FLAGS.reads_normal = 'normal_bam'
    else:
      FLAGS.reads = 'your_bam'
    with mock.patch.dict(
        os.environ, {'DV_BIN_PATH': '/custom/bin/'}, clear=True
    ):
      commands = run_oracle_inference.create_all_commands_and_logfiles(
          '/tmp/deepvariant_tmp_output'
      )
    self.assertLen(commands, 2)
    self.assertIn(expected_bin, commands[0][0])
    self.assertIn('/custom/bin/labeled_examples_to_vcf', commands[1][0])

  @flagsaver.flagsaver
  def test_env_bin_path_bazel_bin_layout(self):
    dv_bin = self.create_tempdir()
    gbz_bin = dv_bin.create_file('gbz_base/construct_gbz_base_db')
    vcf_bin = dv_bin.create_file('labeler/labeled_examples_to_vcf')
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.reads = 'your_bam'
    FLAGS.output_vcf = 'your_vcf'
    FLAGS.truth_variants = 'your_truth.vcf'
    FLAGS.confident_regions = 'your_conf.bed'
    FLAGS.labeler_algorithm = 'HAPLOTYPE_LABELER'
    FLAGS.pangenome = os.path.join(dv_bin.full_path, 'panel.gbz')
    with mock.patch.dict(
        os.environ, {'DV_BIN_PATH': dv_bin.full_path}, clear=True
    ):
      commands = run_oracle_inference.create_all_commands_and_logfiles(
          '/tmp/deepvariant_tmp_output'
      )
    self.assertLen(commands, 3)
    self.assertIn(gbz_bin.full_path, commands[0][0])
    self.assertIn(
        f'{dv_bin.full_path}/make_examples_pangenome_aware_dv', commands[1][0]
    )
    self.assertIn(vcf_bin.full_path, commands[2][0])


if __name__ == '__main__':
  absltest.main()
