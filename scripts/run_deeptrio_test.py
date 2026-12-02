# Copyright 2019 Google LLC.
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
import io
import os
from unittest import mock
from absl import flags
from absl.testing import absltest
from absl.testing import flagsaver
from absl.testing import parameterized
from deepvariant.opensource_only.scripts import run_deeptrio

FLAGS = flags.FLAGS


# pylint: disable=line-too-long
class RunDeeptrioTest(parameterized.TestCase):

  def setUp(self):
    super().setUp()
    self._saved_flags = flagsaver.save_flag_values()
    self.enter_context(mock.patch.dict(os.environ, {}, clear=False))
    for var in ('DV_BIN_PATH', 'DV_MODELS_PATH', 'DV_SMALLMODELS_PATH'):
      os.environ.pop(var, None)

  def tearDown(self):
    super().tearDown()
    flagsaver.restore_flag_values(self._saved_flags)

  def _create_all_commands_and_check_stdout(self, expected_stdout=None):
    with mock.patch('sys.stdout', new_callable=io.StringIO) as mock_stdout:
      commands, postprocess_cmds, report_commands = (
          run_deeptrio.create_all_commands('/tmp/deeptrio_tmp_output')
      )
      # Confirm that these basic commands don't have extra messages printed out
      # to stdout.
      if expected_stdout is None:
        self.assertEmpty(mock_stdout.getvalue())
      else:
        self.assertEqual(mock_stdout.getvalue(), expected_stdout)
    return commands, postprocess_cmds, report_commands

  def _get_small_model_cvo_records_path(self, model_type, sample):
    if model_type == 'WES':
      return ''
    return (
        ' --small_model_cvo_records'
        ' "/tmp/deeptrio_tmp_output/make_examples_{}_call_variant_outputs.tfrecord@64.gz"'
        .format(sample)
    )

  @parameterized.parameters('WGS', 'WES', 'PACBIO')
  @flagsaver.flagsaver
  def test_call_variants_postprocess_variants_commands(self, model_type):
    FLAGS.model_type = model_type
    FLAGS.ref = 'your_ref'
    FLAGS.reads_child = 'your_bam_child'
    FLAGS.reads_parent1 = 'your_bam_parent1'
    FLAGS.reads_parent2 = 'your_bam_parent2'
    FLAGS.sample_name_child = 'your_sample_child'
    FLAGS.sample_name_parent1 = 'your_sample_parent1'
    FLAGS.sample_name_parent2 = 'your_sample_parent2'
    FLAGS.output_vcf_child = 'your_vcf_child'
    FLAGS.output_vcf_parent1 = 'your_vcf_parent1'
    FLAGS.output_vcf_parent2 = 'your_vcf_parent2'
    FLAGS.output_gvcf_child = 'your_gvcf_child'
    FLAGS.output_gvcf_parent1 = 'your_gvcf_parent1'
    FLAGS.output_gvcf_parent2 = 'your_gvcf_parent2'
    FLAGS.num_shards = 64
    FLAGS.vcf_stats_report = True
    commands, postprocess_cmds, report_commands = (
        self._create_all_commands_and_check_stdout()
    )
    # Because PACBIO model will always have use_candidate_partition on,
    # so there will be one extra make_examples command.
    call_variants_commands_start_index = 1
    if model_type == 'PACBIO':
      call_variants_commands_start_index = 2
    self.assertEqual(
        commands[call_variants_commands_start_index],
        'time /opt/deepvariant/bin/call_variants --outfile'
        ' "/tmp/deeptrio_tmp_output/call_variants_output_child.tfrecord.gz"'
        ' --examples'
        ' "/tmp/deeptrio_tmp_output/make_examples_child.tfrecord@64.gz"'
        ' --checkpoint "/opt/models/deeptrio/{}/child"'.format(
            model_type.lower()
        ),
    )
    self.assertEqual(
        commands[call_variants_commands_start_index + 1],
        'time /opt/deepvariant/bin/call_variants --outfile'
        ' "/tmp/deeptrio_tmp_output/call_variants_output_parent1.tfrecord.gz"'
        ' --examples'
        ' "/tmp/deeptrio_tmp_output/make_examples_parent1.tfrecord@64.gz"'
        ' --checkpoint "/opt/models/deeptrio/{}/parent"'.format(
            model_type.lower()
        ),
    )
    self.assertEqual(
        commands[call_variants_commands_start_index + 2],
        'time /opt/deepvariant/bin/call_variants --outfile'
        ' "/tmp/deeptrio_tmp_output/call_variants_output_parent2.tfrecord.gz"'
        ' --examples'
        ' "/tmp/deeptrio_tmp_output/make_examples_parent2.tfrecord@64.gz"'
        ' --checkpoint "/opt/models/deeptrio/{}/parent"'.format(
            model_type.lower()
        ),
    )
    multiallelic_mode_arg = ''
    if model_type == 'WES':
      multiallelic_mode_arg = ' --multiallelic_mode "min"'
    self.assertEqual(
        postprocess_cmds[0],
        (
            'time /opt/deepvariant/bin/postprocess_variants --ref "your_ref"'
            ' --infile'
            ' "/tmp/deeptrio_tmp_output/call_variants_output_child.tfrecord.gz"'
            ' --outfile "your_vcf_child" --cpus 21'
            + self._get_small_model_cvo_records_path(model_type, 'child')
            + ' --nonvariant_site_tfrecord_path'
            ' "/tmp/deeptrio_tmp_output/gvcf_child.tfrecord@64.gz"'
            + ' --gvcf_outfile "your_gvcf_child"'
            + multiallelic_mode_arg
        ),
    )
    self.assertEqual(
        postprocess_cmds[1],
        (
            'time /opt/deepvariant/bin/postprocess_variants --ref "your_ref"'
            ' --infile'
            ' "/tmp/deeptrio_tmp_output/call_variants_output_parent1.tfrecord.gz"'
            ' --outfile "your_vcf_parent1" --cpus 21'
            + self._get_small_model_cvo_records_path(model_type, 'parent1')
            + ' --nonvariant_site_tfrecord_path'
            ' "/tmp/deeptrio_tmp_output/gvcf_parent1.tfrecord@64.gz"'
            ' --gvcf_outfile "your_gvcf_parent1"'
            + multiallelic_mode_arg
        ),
    )
    self.assertEqual(
        postprocess_cmds[2],
        (
            'time /opt/deepvariant/bin/postprocess_variants --ref "your_ref"'
            ' --infile'
            ' "/tmp/deeptrio_tmp_output/call_variants_output_parent2.tfrecord.gz"'
            ' --outfile "your_vcf_parent2" --cpus 21'
            + self._get_small_model_cvo_records_path(model_type, 'parent2')
            + ' --nonvariant_site_tfrecord_path'
            ' "/tmp/deeptrio_tmp_output/gvcf_parent2.tfrecord@64.gz"'
            ' --gvcf_outfile "your_gvcf_parent2"'
            + multiallelic_mode_arg
        ),
    )
    # Because PACBIO model will always have use_candidate_partition on,
    # so there will be one extra make_examples command.
    if model_type == 'PACBIO':
      self.assertLen(commands, 5)
    else:
      self.assertLen(commands, 4)
    self.assertLen(postprocess_cmds, 3)
    self.assertLen(report_commands, 3)

  # pylint: disable=g-complex-comprehension
  @parameterized.parameters(
      model_type for model_type in ['WGS', 'WES', 'PACBIO']
  )
  # pylint: enable=g-complex-comprehension
  @flagsaver.flagsaver
  def test_duo_call_variants_postprocess_variants_commands(self, model_type):
    FLAGS.model_type = model_type
    FLAGS.ref = 'your_ref'
    FLAGS.reads_child = 'your_bam_child'
    FLAGS.reads_parent1 = 'your_bam_parent1'
    FLAGS.sample_name_child = 'your_sample_child'
    FLAGS.sample_name_parent1 = 'your_sample_parent1'
    FLAGS.output_vcf_child = 'your_vcf_child'
    FLAGS.output_vcf_parent1 = 'your_vcf_parent1'
    FLAGS.output_gvcf_child = 'your_gvcf_child'
    FLAGS.output_gvcf_parent1 = 'your_gvcf_parent1'
    FLAGS.num_shards = 64
    FLAGS.vcf_stats_report = True
    commands, postprocess_cmds, report_commands = (
        self._create_all_commands_and_check_stdout()
    )

    call_variants_bin = 'call_variants'
    # Because PACBIO model will always have use_candidate_partition on,
    # so there will be one extra make_examples command.
    call_variants_commands_start_index = 1
    if model_type == 'PACBIO':
      call_variants_commands_start_index = 2
    self.assertEqual(
        commands[call_variants_commands_start_index],
        f'time /opt/deepvariant/bin/{call_variants_bin} --outfile'
        ' "/tmp/deeptrio_tmp_output/call_variants_output_child.tfrecord.gz"'
        ' --examples'
        ' "/tmp/deeptrio_tmp_output/make_examples_child.tfrecord@64.gz"'
        ' --checkpoint "/opt/models/deeptrio/{}/child"'.format(
            model_type.lower()
        ),
    )
    self.assertEqual(
        commands[call_variants_commands_start_index + 1],
        f'time /opt/deepvariant/bin/{call_variants_bin} --outfile'
        ' "/tmp/deeptrio_tmp_output/call_variants_output_parent1.tfrecord.gz"'
        ' --examples'
        ' "/tmp/deeptrio_tmp_output/make_examples_parent1.tfrecord@64.gz"'
        ' --checkpoint "/opt/models/deeptrio/{}/parent"'.format(
            model_type.lower()
        ),
    )
    multiallelic_mode_arg = ''
    if model_type == 'WES':
      multiallelic_mode_arg = ' --multiallelic_mode "min"'
    self.assertEqual(
        postprocess_cmds[0],
        (
            'time /opt/deepvariant/bin/postprocess_variants '
            '--ref "your_ref" '
            '--infile '
            '"/tmp/deeptrio_tmp_output/call_variants_output_child.tfrecord.gz" '
            '--outfile "your_vcf_child" '
            '--cpus 21'
            + self._get_small_model_cvo_records_path(model_type, 'child')
            + ' --nonvariant_site_tfrecord_path '
            '"/tmp/deeptrio_tmp_output/gvcf_child.tfrecord@64.gz" '
            '--gvcf_outfile "your_gvcf_child"'
            + multiallelic_mode_arg
        ),
    )
    self.assertEqual(
        postprocess_cmds[1],
        (
            'time /opt/deepvariant/bin/postprocess_variants --ref "your_ref"'
            ' --infile'
            ' "/tmp/deeptrio_tmp_output/call_variants_output_parent1.tfrecord.gz"'
            ' --outfile "your_vcf_parent1" --cpus 21'
            + self._get_small_model_cvo_records_path(model_type, 'parent1')
            + ' --nonvariant_site_tfrecord_path'
            ' "/tmp/deeptrio_tmp_output/gvcf_parent1.tfrecord@64.gz"'
            ' --gvcf_outfile "your_gvcf_parent1"'
            + multiallelic_mode_arg
        ),
    )
    # pylint: disable=g-generic-assert
    # Because PACBIO model will always have use_candidate_partition on,
    # so there will be one extra make_examples command.
    if model_type == 'PACBIO':
      self.assertLen(commands, 4)
    else:
      self.assertLen(commands, 3)
    self.assertLen(postprocess_cmds, 2)
    self.assertLen(report_commands, 2)

  @parameterized.parameters(
      (
          'WGS',
          False,
          '--gvcf "/tmp/deeptrio_tmp_output/gvcf.tfrecord@64.gz" '
          + '--pileup_image_height_child "60" '
          + '--pileup_image_height_parent "40" '
          + '--small_model_indel_gq_threshold "29" --small_model_path_child'
          ' "/opt/smallmodels/deeptrio/wgs/child/model.keras"'
          ' --small_model_path_parent'
          ' "/opt/smallmodels/deeptrio/wgs/parent/model.keras"'
          ' --small_model_snp_gq_threshold "15" --track_ref_reads ',
      ),
      (
          'WES',
          False,
          '--gvcf "/tmp/deeptrio_tmp_output/gvcf.tfrecord@64.gz" '
          + '--pileup_image_height_child "100" '
          + '--pileup_image_height_parent "100" ',
      ),
      (
          # For pacbio candidate paritionning is turned on by default.
          # Currently, there is no way to disable it.
          'PACBIO',
          True,
          '--alt_aligned_pileup "diff_channels" --call_small_model_examples '
          + '--candidate_positions '
          + '"/tmp/deeptrio_tmp_output/candidate_positions@64" '
          + '--discard_non_dna_regions '
          + '--gvcf "/tmp/deeptrio_tmp_output/gvcf.tfrecord@64.gz" '
          + '--max_reads_for_dynamic_bases_per_region "200" '
          + '--min_mapping_quality "1" '
          + '--parse_sam_aux_fields --partition_size "25000" --phase_reads '
          + '--pileup_image_height_child "60" '
          + '--pileup_image_height_parent "40" --pileup_image_width "199" '
          + '--norealign_reads '
          + '--small_model_indel_gq_threshold "25" --small_model_path_child'
          ' "/opt/smallmodels/deeptrio/pacbio/child/model.keras"'
          ' --small_model_path_parent'
          ' "/opt/smallmodels/deeptrio/pacbio/parent/model.keras"'
          ' --small_model_snp_gq_threshold "20"'
          + ' --sort_by_haplotypes '
          + '--track_ref_reads --trim_reads_for_pileup '
          + '--vsc_min_fraction_indels "0.12" ',
      ),
      (
          'WGS',
          True,
          '--candidate_positions '
          + '"/tmp/deeptrio_tmp_output/candidate_positions@64" '
          + '--gvcf "/tmp/deeptrio_tmp_output/gvcf.tfrecord@64.gz" '
          + '--pileup_image_height_child "60" --pileup_image_height_parent'
          ' "40" '
          + '--small_model_indel_gq_threshold "29" --small_model_path_child'
          ' "/opt/smallmodels/deeptrio/wgs/child/model.keras"'
          ' --small_model_path_parent'
          ' "/opt/smallmodels/deeptrio/wgs/parent/model.keras"'
          ' --small_model_snp_gq_threshold "15" --track_ref_reads ',
      ),
      (
          'WES',
          True,
          '--candidate_positions '
          + '"/tmp/deeptrio_tmp_output/candidate_positions@64" '
          + '--gvcf "/tmp/deeptrio_tmp_output/gvcf.tfrecord@64.gz" '
          + '--pileup_image_height_child "100" --pileup_image_height_parent'
          ' "100" ',
      ),
  )
  @flagsaver.flagsaver
  def test_make_examples_commands_with_types(
      self, model_type, use_candidate_partition, extra_args_plus_gvcf
  ):
    FLAGS.model_type = model_type
    FLAGS.use_candidate_partition = use_candidate_partition
    FLAGS.ref = 'your_ref'
    FLAGS.reads_child = 'your_bam_child'
    FLAGS.reads_parent1 = 'your_bam_parent1'
    FLAGS.reads_parent2 = 'your_bam_parent2'
    FLAGS.sample_name_child = 'your_sample_child'
    FLAGS.sample_name_parent1 = 'your_sample_parent1'
    FLAGS.sample_name_parent2 = 'your_sample_parent2'
    FLAGS.output_vcf_child = 'your_vcf_child'
    FLAGS.output_vcf_parent1 = 'your_vcf_parent1'
    FLAGS.output_vcf_parent2 = 'your_vcf_parent2'
    FLAGS.output_gvcf_child = 'your_gvcf_child'
    FLAGS.output_gvcf_parent1 = 'your_gvcf_parent1'
    FLAGS.output_gvcf_parent2 = 'your_gvcf_parent2'
    FLAGS.num_shards = 64
    if model_type == 'PACBIO':
      use_candidate_partition = True
    make_examples_command_index = 1 if use_candidate_partition else 0
    commands, _, _ = self._create_all_commands_and_check_stdout()
    call_small_model_examples = (
        '--call_small_model_examples ' if model_type == 'WGS' else ''
    )
    self.assertEqual(
        commands[make_examples_command_index],
        'time seq 0 63 | parallel -q --halt 2 --line-buffer'
        ' /opt/deepvariant/bin/deeptrio/make_examples --mode calling --ref'
        ' "your_ref" --reads_parent1 "your_bam_parent1" --reads_parent2'
        ' "your_bam_parent2" --reads "your_bam_child" --examples'
        ' "/tmp/deeptrio_tmp_output/make_examples.tfrecord@64.gz" --checkpoint'
        ' "/opt/models/deeptrio/%s/child" --sample_name "your_sample_child"'
        ' --sample_name_parent1 "your_sample_parent1" --sample_name_parent2'
        ' "your_sample_parent2" %s%s--task {}'
        % (model_type.lower(), call_small_model_examples, extra_args_plus_gvcf),
    )

  @parameterized.parameters((
      'PACBIO',
      # make_examples command with candidat_sweep mode
      'time seq 0 63 '
      + '| parallel -q --halt 2 --line-buffer '
      + '/opt/deepvariant/bin/deeptrio/make_examples '
      + '--mode candidate_sweep '
      + '--ref "your_ref" '
      + '--reads_parent1 "your_bam_parent1" '
      + '--reads_parent2 "your_bam_parent2" '
      + '--reads "your_bam_child" '
      + '--examples "/tmp/deeptrio_tmp_output/make_examples.tfrecord@64.gz" '
      + '--checkpoint "/opt/models/deeptrio/pacbio/child" '
      + '--sample_name "your_sample_child" '
      + '--sample_name_parent1 "your_sample_parent1" '
      + '--sample_name_parent2 "your_sample_parent2" '
      + '--alt_aligned_pileup "diff_channels" '
      + '--call_small_model_examples '
      + '--candidate_positions '
      + '"/tmp/deeptrio_tmp_output/candidate_positions@64" '
      + '--discard_non_dna_regions '
      + '--gvcf "/tmp/deeptrio_tmp_output/gvcf.tfrecord@64.gz" '
      + '--max_reads_for_dynamic_bases_per_region "200" '
      + '--min_mapping_quality "1" '
      + '--parse_sam_aux_fields --partition_size "10000" --phase_reads '
      + '--pileup_image_height_child "60" '
      + '--pileup_image_height_parent "40" '
      + '--pileup_image_width "199" '
      + '--norealign_reads '
      + '--small_model_indel_gq_threshold "25" '
      + '--small_model_path_child'
      ' "/opt/smallmodels/deeptrio/pacbio/child/model.keras" '
      + '--small_model_path_parent'
      ' "/opt/smallmodels/deeptrio/pacbio/parent/model.keras" '
      + '--small_model_snp_gq_threshold "20" '
      + '--sort_by_haplotypes '
      + '--track_ref_reads --trim_reads_for_pileup '
      + '--vsc_min_fraction_indels "0.12" '
      + '--task {}',
      # # make_examples command with call mode
      'time seq 0 63 '
      + '| parallel -q --halt 2 --line-buffer '
      + '/opt/deepvariant/bin/deeptrio/make_examples '
      + '--mode calling '
      + '--ref "your_ref" '
      + '--reads_parent1 "your_bam_parent1" '
      + '--reads_parent2 "your_bam_parent2" '
      + '--reads "your_bam_child" '
      + '--examples "/tmp/deeptrio_tmp_output/make_examples.tfrecord@64.gz" '
      + '--checkpoint "/opt/models/deeptrio/pacbio/child" '
      + '--sample_name "your_sample_child" '
      + '--sample_name_parent1 "your_sample_parent1" '
      + '--sample_name_parent2 "your_sample_parent2" '
      + '--alt_aligned_pileup "diff_channels" '
      + '--call_small_model_examples '
      + '--candidate_positions '
      + '"/tmp/deeptrio_tmp_output/candidate_positions@64" '
      + '--discard_non_dna_regions '
      + '--gvcf "/tmp/deeptrio_tmp_output/gvcf.tfrecord@64.gz" '
      + '--max_reads_for_dynamic_bases_per_region "200" '
      + '--min_mapping_quality "1" '
      + '--parse_sam_aux_fields --partition_size "25000" --phase_reads '
      + '--pileup_image_height_child "60" '
      + '--pileup_image_height_parent "40" --pileup_image_width "199" '
      + '--norealign_reads '
      + '--small_model_indel_gq_threshold "25" '
      + '--small_model_path_child'
      ' "/opt/smallmodels/deeptrio/pacbio/child/model.keras" '
      + '--small_model_path_parent'
      ' "/opt/smallmodels/deeptrio/pacbio/parent/model.keras" '
      + '--small_model_snp_gq_threshold "20" '
      + '--sort_by_haplotypes '
      + '--track_ref_reads --trim_reads_for_pileup '
      + '--vsc_min_fraction_indels "0.12" '
      + '--task {}',
  ))
  @flagsaver.flagsaver
  def test_make_examples_commands_with_candidate_partition(
      self, model_type, extra_args_1, extra_args_2
  ):
    FLAGS.model_type = model_type
    FLAGS.use_candidate_partition = True
    FLAGS.ref = 'your_ref'
    FLAGS.reads_child = 'your_bam_child'
    FLAGS.reads_parent1 = 'your_bam_parent1'
    FLAGS.reads_parent2 = 'your_bam_parent2'
    FLAGS.sample_name_child = 'your_sample_child'
    FLAGS.sample_name_parent1 = 'your_sample_parent1'
    FLAGS.sample_name_parent2 = 'your_sample_parent2'
    FLAGS.output_vcf_child = 'your_vcf_child'
    FLAGS.output_vcf_parent1 = 'your_vcf_parent1'
    FLAGS.output_vcf_parent2 = 'your_vcf_parent2'
    FLAGS.output_gvcf_child = 'your_gvcf_child'
    FLAGS.output_gvcf_parent1 = 'your_gvcf_parent1'
    FLAGS.output_gvcf_parent2 = 'your_gvcf_parent2'
    FLAGS.num_shards = 64
    commands, _, _ = self._create_all_commands_and_check_stdout()
    self.assertEqual(commands[0], extra_args_1)
    self.assertEqual(commands[1], extra_args_2)

  @parameterized.parameters(
      (
          'WGS',
          '--gvcf "/tmp/deeptrio_tmp_output/gvcf.tfrecord@64.gz" '
          + '--pileup_image_height_child "60" '
          + '--pileup_image_height_parent "40" '
          + '--small_model_indel_gq_threshold "29" --small_model_path_child'
          ' "/opt/smallmodels/deeptrio/wgs/child/model.keras"'
          ' --small_model_path_parent'
          ' "/opt/smallmodels/deeptrio/wgs/parent/model.keras"'
          ' --small_model_snp_gq_threshold "15" --track_ref_reads ',
      ),
      (
          'WES',
          '--gvcf "/tmp/deeptrio_tmp_output/gvcf.tfrecord@64.gz" '
          + '--pileup_image_height_child "100" '
          + '--pileup_image_height_parent "100" ',
      ),
      (
          'PACBIO',
          '--alt_aligned_pileup "diff_channels" '
          + '--call_small_model_examples '
          + '--candidate_positions '
          + '"/tmp/deeptrio_tmp_output/candidate_positions@64" '
          + '--discard_non_dna_regions '
          + '--gvcf "/tmp/deeptrio_tmp_output/gvcf.tfrecord@64.gz" '
          + '--max_reads_for_dynamic_bases_per_region "200" '
          + '--min_mapping_quality "1" '
          + '--parse_sam_aux_fields --partition_size "25000" --phase_reads '
          + '--pileup_image_height_child "60" '
          + '--pileup_image_height_parent "40" --pileup_image_width "199"'
          ' --norealign_reads '
          + '--small_model_indel_gq_threshold "25" --small_model_path_child'
          ' "/opt/smallmodels/deeptrio/pacbio/child/model.keras"'
          ' --small_model_path_parent'
          ' "/opt/smallmodels/deeptrio/pacbio/parent/model.keras"'
          ' --small_model_snp_gq_threshold "20" '
          + '--sort_by_haplotypes '
          + '--track_ref_reads --trim_reads_for_pileup '
          + '--vsc_min_fraction_indels "0.12" ',
      ),
  )
  @flagsaver.flagsaver
  def test_duo_make_examples_commands_with_types(
      self, model_type, extra_args_plus_gvcf
  ):
    FLAGS.model_type = model_type
    FLAGS.ref = 'your_ref'
    FLAGS.reads_child = 'your_bam_child'
    FLAGS.reads_parent1 = 'your_bam_parent1'
    FLAGS.sample_name_child = 'your_sample_child'
    FLAGS.sample_name_parent1 = 'your_sample_parent1'
    FLAGS.output_vcf_child = 'your_vcf_child'
    FLAGS.output_vcf_parent1 = 'your_vcf_parent1'
    FLAGS.output_gvcf_child = 'your_gvcf_child'
    FLAGS.output_gvcf_parent1 = 'your_gvcf_parent1'
    FLAGS.num_shards = 64
    commands, _, _ = self._create_all_commands_and_check_stdout()
    use_candidate_partition = False
    if model_type == 'PACBIO':
      use_candidate_partition = True
    make_examples_command_index = 1 if use_candidate_partition else 0
    call_small_model_examples = (
        '--call_small_model_examples ' if model_type == 'WGS' else ''
    )
    self.assertEqual(
        commands[make_examples_command_index],
        'time seq 0 63 | parallel -q --halt 2 --line-buffer'
        ' /opt/deepvariant/bin/deeptrio/make_examples --mode calling --ref'
        ' "your_ref" --reads_parent1 "your_bam_parent1" --reads'
        ' "your_bam_child" --examples'
        ' "/tmp/deeptrio_tmp_output/make_examples.tfrecord@64.gz"'
        ' --checkpoint "/opt/models/deeptrio/%s/child"'
        ' --sample_name "your_sample_child" --sample_name_parent1'
        ' "your_sample_parent1" %s%s--task {}'
        % (model_type.lower(), call_small_model_examples, extra_args_plus_gvcf),
    )

  @parameterized.parameters(
      (
          None,
          (
              '--alt_aligned_pileup "diff_channels" --call_small_model_examples'
              ' --candidate_positions'
              ' "/tmp/deeptrio_tmp_output/candidate_positions@64"'
              ' --discard_non_dna_regions --gvcf'
              ' "/tmp/deeptrio_tmp_output/gvcf.tfrecord@64.gz"'
              ' --max_reads_for_dynamic_bases_per_region "200"'
              ' --min_mapping_quality "1" --parse_sam_aux_fields'
              ' --partition_size "10000" --phase_reads'
              ' --pileup_image_height_child "60" --pileup_image_height_parent'
              ' "40" --pileup_image_width "199" --norealign_reads'
              ' --small_model_indel_gq_threshold "25" --small_model_path_child'
              ' "/opt/smallmodels/deeptrio/pacbio/child/model.keras"'
              ' --small_model_path_parent'
              ' "/opt/smallmodels/deeptrio/pacbio/parent/model.keras"'
              ' --small_model_snp_gq_threshold "20" --sort_by_haplotypes'
              ' --track_ref_reads --trim_reads_for_pileup'
              ' --vsc_min_fraction_indels "0.12" '
          ),
          None,
      ),
      (
          'alt_aligned_pileup="rows",vsc_min_fraction_indels=0.03',
          (
              '--alt_aligned_pileup "rows" --call_small_model_examples'
              ' --candidate_positions'
              ' "/tmp/deeptrio_tmp_output/candidate_positions@64"'
              ' --discard_non_dna_regions --gvcf'
              ' "/tmp/deeptrio_tmp_output/gvcf.tfrecord@64.gz"'
              ' --max_reads_for_dynamic_bases_per_region "200"'
              ' --min_mapping_quality "1" --parse_sam_aux_fields'
              ' --partition_size "10000" --phase_reads'
              ' --pileup_image_height_child "60" --pileup_image_height_parent'
              ' "40" --pileup_image_width "199" --norealign_reads'
              ' --small_model_indel_gq_threshold "25" --small_model_path_child'
              ' "/opt/smallmodels/deeptrio/pacbio/child/model.keras"'
              ' --small_model_path_parent'
              ' "/opt/smallmodels/deeptrio/pacbio/parent/model.keras"'
              ' --small_model_snp_gq_threshold "20" --sort_by_haplotypes'
              ' --track_ref_reads --trim_reads_for_pileup'
              ' --vsc_min_fraction_indels "0.03" '
          ),
          # Because PacBio uses candidate_sweep, make_examples got run twice.
          (
              '\nWarning: --alt_aligned_pileup is previously set to'
              ' diff_channels, now to "rows".\n\nWarning:'
              ' --vsc_min_fraction_indels is previously set to 0.12, now to'
              ' 0.03.\n'
              '\nWarning: --alt_aligned_pileup is previously set to'
              ' diff_channels, now to "rows".\n\nWarning:'
              ' --vsc_min_fraction_indels is previously set to 0.12, now to'
              ' 0.03.\n'
          ),
      ),
  )
  @flagsaver.flagsaver
  def test_pacbio_args_overwrite(
      self, make_examples_extra_args, expected_args, expected_stdout
  ):
    """Confirms that adding extra flags can overwrite the default from mode."""
    FLAGS.model_type = 'PACBIO'
    FLAGS.ref = 'your_ref'
    FLAGS.sample_name_child = 'your_sample_child'
    FLAGS.sample_name_parent1 = 'your_sample_parent1'
    FLAGS.sample_name_parent2 = 'your_sample_parent2'
    FLAGS.reads_child = 'your_bam_child'
    FLAGS.reads_parent1 = 'your_bam_parent1'
    FLAGS.reads_parent2 = 'your_bam_parent2'
    FLAGS.output_vcf_child = 'your_vcf_child'
    FLAGS.output_vcf_parent1 = 'your_vcf_parent1'
    FLAGS.output_vcf_parent2 = 'your_vcf_parent2'
    FLAGS.output_gvcf_child = 'your_gvcf_child'
    FLAGS.output_gvcf_parent1 = 'your_gvcf_parent1'
    FLAGS.output_gvcf_parent2 = 'your_gvcf_parent2'
    FLAGS.num_shards = 64
    FLAGS.regions = None
    FLAGS.make_examples_extra_args = make_examples_extra_args
    commands, _, _ = self._create_all_commands_and_check_stdout(expected_stdout)
    self.assertEqual(
        commands[0],
        'time seq 0 63 | parallel -q --halt 2 --line-buffer '
        '/opt/deepvariant/bin/deeptrio/make_examples --mode candidate_sweep '
        '--ref "your_ref" --reads_parent1 "your_bam_parent1" '
        '--reads_parent2 "your_bam_parent2" '
        '--reads "your_bam_child" '
        '--examples "/tmp/deeptrio_tmp_output/make_examples.tfrecord@64.gz" '
        '--checkpoint "/opt/models/deeptrio/pacbio/child" '
        '--sample_name "your_sample_child" '
        '--sample_name_parent1 "your_sample_parent1" '
        '--sample_name_parent2 "your_sample_parent2" '
        '%s'
        '--task {}' % expected_args,
    )

  @parameterized.parameters(
      (
          'chr1:20-30',
          '--pileup_image_height_child "60" '
          + '--pileup_image_height_parent "40" '
          + '--regions "chr1:20-30"',
      ),
      (
          'chr1:20-30 chr2:100-200',
          '--pileup_image_height_child "60" --pileup_image_height_parent "40" '
          + '--regions "chr1:20-30 chr2:100-200"',
      ),
      (
          "'chr1:20-30 chr2:100-200'",
          '--pileup_image_height_child "60" --pileup_image_height_parent "40" '
          + "--regions 'chr1:20-30 chr2:100-200'",
      ),
  )
  def test_make_examples_regions(self, regions, expected_args):
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.sample_name_child = 'your_sample_child'
    FLAGS.sample_name_parent1 = 'your_sample_parent1'
    FLAGS.sample_name_parent2 = 'your_sample_parent2'
    FLAGS.reads_child = 'your_bam_child'
    FLAGS.reads_parent1 = 'your_bam_parent1'
    FLAGS.reads_parent2 = 'your_bam_parent2'
    FLAGS.output_vcf_child = 'your_vcf_child'
    FLAGS.output_vcf_parent1 = 'your_vcf_parent1'
    FLAGS.output_vcf_parent2 = 'your_vcf_parent2'
    FLAGS.num_shards = 64
    FLAGS.regions = regions
    commands, _, _ = self._create_all_commands_and_check_stdout()

    self.assertEqual(
        commands[0],
        'time seq 0 63 | parallel -q --halt 2 --line-buffer'
        ' /opt/deepvariant/bin/deeptrio/make_examples --mode calling --ref'
        ' "your_ref" --reads_parent1 "your_bam_parent1" --reads_parent2'
        ' "your_bam_parent2" --reads "your_bam_child" --examples'
        ' "/tmp/deeptrio_tmp_output/make_examples.tfrecord@64.gz" --checkpoint'
        ' "/opt/models/deeptrio/wgs/child" --sample_name "your_sample_child"'
        ' --sample_name_parent1 "your_sample_parent1" --sample_name_parent2'
        ' "your_sample_parent2" --call_small_model_examples %s'
        ' --small_model_indel_gq_threshold "29" --small_model_path_child'
        ' "/opt/smallmodels/deeptrio/wgs/child/model.keras"'
        ' --small_model_path_parent'
        ' "/opt/smallmodels/deeptrio/wgs/parent/model.keras"'
        ' --small_model_snp_gq_threshold "15" --track_ref_reads --task {}'
        % expected_args,
    )

  @flagsaver.flagsaver
  def test_make_examples_extra_args_invalid(self):
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.sample_name_child = 'your_sample_child'
    FLAGS.sample_name_parent1 = 'your_sample_parent1'
    FLAGS.sample_name_parent2 = 'your_sample_parent2'
    FLAGS.reads_child = 'your_bam_child'
    FLAGS.reads_parent1 = 'your_bam_parent1'
    FLAGS.reads_parent2 = 'your_bam_parent2'
    FLAGS.output_vcf_child = 'your_vcf_child'
    FLAGS.output_vcf_parent1 = 'your_vcf_parent1'
    FLAGS.output_vcf_parent2 = 'your_vcf_parent2'
    FLAGS.output_gvcf_child = 'your_gvcf_child'
    FLAGS.output_gvcf_parent1 = 'your_gvcf_parent1'
    FLAGS.output_gvcf_parent2 = 'your_gvcf_parent2'
    FLAGS.num_shards = 64
    FLAGS.make_examples_extra_args = 'keep_secondary_alignments'
    with self.assertRaisesRegex(ValueError, 'not enough values to unpack'):
      _, _, _ = run_deeptrio.create_all_commands('/tmp/deeptrio_tmp_output')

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
    FLAGS.sample_name_child = 'your_sample_child'
    FLAGS.sample_name_parent1 = 'your_sample_parent1'
    FLAGS.sample_name_parent2 = 'your_sample_parent2'
    FLAGS.reads_child = 'your_bam_child'
    FLAGS.reads_parent1 = 'your_bam_parent1'
    FLAGS.reads_parent2 = 'your_bam_parent2'
    FLAGS.output_vcf_child = 'your_vcf_child'
    FLAGS.output_vcf_parent1 = 'your_vcf_parent1'
    FLAGS.output_vcf_parent2 = 'your_vcf_parent2'
    FLAGS.output_gvcf_child = 'your_gvcf_child'
    FLAGS.output_gvcf_parent1 = 'your_gvcf_parent1'
    FLAGS.output_gvcf_parent2 = 'your_gvcf_parent2'
    FLAGS.num_shards = 64
    FLAGS.call_variants_extra_args = call_variants_extra_args
    commands, _, _ = self._create_all_commands_and_check_stdout()

    self.assertEqual(
        commands[1],
        'time /opt/deepvariant/bin/call_variants --outfile'
        ' "/tmp/deeptrio_tmp_output/call_variants_output_child.tfrecord.gz"'
        ' --examples'
        ' "/tmp/deeptrio_tmp_output/make_examples_child.tfrecord@64.gz"'
        ' --checkpoint "/opt/models/deeptrio/wgs/child" %s' % expected_args,
    )

  @parameterized.parameters(
      ('qual_filter=3.0', '--qual_filter "3.0"'),
  )
  @flagsaver.flagsaver
  def test_postprocess_variants_child_extra_args(
      self, postprocess_variants_child_extra_args, expected_args
  ):
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.sample_name_child = 'your_sample_child'
    FLAGS.sample_name_parent1 = 'your_sample_parent1'
    FLAGS.sample_name_parent2 = 'your_sample_parent2'
    FLAGS.reads_child = 'your_bam_child'
    FLAGS.reads_parent1 = 'your_bam_parent1'
    FLAGS.reads_parent2 = 'your_bam_parent2'
    FLAGS.output_vcf_child = 'your_vcf_child'
    FLAGS.output_vcf_parent1 = 'your_vcf_parent1'
    FLAGS.output_vcf_parent2 = 'your_vcf_parent2'
    FLAGS.output_gvcf_child = 'your_gvcf_child'
    FLAGS.output_gvcf_parent1 = 'your_gvcf_parent1'
    FLAGS.output_gvcf_parent2 = 'your_gvcf_parent2'
    FLAGS.num_shards = 64
    FLAGS.postprocess_variants_child_extra_args = (
        postprocess_variants_child_extra_args
    )
    _, commands_post_process, _ = self._create_all_commands_and_check_stdout()

    self.assertEqual(
        commands_post_process[0],
        'time /opt/deepvariant/bin/postprocess_variants --ref "your_ref"'
        ' --infile'
        ' "/tmp/deeptrio_tmp_output/call_variants_output_child.tfrecord.gz"'
        ' --outfile "your_vcf_child" --cpus 21 --small_model_cvo_records'
        ' "/tmp/deeptrio_tmp_output/make_examples_child_call_variant_outputs.tfrecord@64.gz"'
        ' --nonvariant_site_tfrecord_path'
        ' "/tmp/deeptrio_tmp_output/gvcf_child.tfrecord@64.gz" --gvcf_outfile'
        ' "your_gvcf_child" %s' % expected_args,
    )
    self.assertEqual(
        commands_post_process[1],
        'time /opt/deepvariant/bin/postprocess_variants --ref "your_ref"'
        ' --infile'
        ' "/tmp/deeptrio_tmp_output/call_variants_output_parent1.tfrecord.gz"'
        ' --outfile "your_vcf_parent1" --cpus 21 --small_model_cvo_records'
        ' "/tmp/deeptrio_tmp_output/make_examples_parent1_call_variant_outputs.tfrecord@64.gz"'
        ' --nonvariant_site_tfrecord_path'
        ' "/tmp/deeptrio_tmp_output/gvcf_parent1.tfrecord@64.gz" --gvcf_outfile'
        ' "your_gvcf_parent1"',
    )

  def test_all_report_commands(self):
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.sample_name_child = 'your_sample_child'
    FLAGS.sample_name_parent1 = 'your_sample_parent1'
    FLAGS.sample_name_parent2 = 'your_sample_parent2'
    FLAGS.reads_child = 'your_bam_child'
    FLAGS.reads_parent1 = 'your_bam_parent1'
    FLAGS.reads_parent2 = 'your_bam_parent2'
    FLAGS.output_vcf_child = 'your_vcf_child'
    FLAGS.output_vcf_parent1 = 'your_vcf_parent1'
    FLAGS.output_vcf_parent2 = 'your_vcf_parent2'
    FLAGS.output_gvcf_child = 'your_gvcf_child'
    FLAGS.output_gvcf_parent1 = 'your_gvcf_parent1'
    FLAGS.output_gvcf_parent2 = 'your_gvcf_parent2'
    FLAGS.num_shards = 64
    FLAGS.logging_dir = '/tmp/deeptrio_tmp_output/LOGDIR'
    FLAGS.runtime_report = True
    FLAGS.vcf_stats_report = True

    _, _, report_commands = self._create_all_commands_and_check_stdout()

    self.assertEqual(
        report_commands[0],
        (
            'time /opt/deepvariant/bin/vcf_stats_report --input_vcf'
            ' "your_vcf_child" --outfile_base "your_vcf_child"'
        ),
    )
    self.assertEqual(
        report_commands[1],
        (
            'time /opt/deepvariant/bin/vcf_stats_report --input_vcf'
            ' "your_vcf_parent1" --outfile_base "your_vcf_parent1"'
        ),
    )
    self.assertEqual(
        report_commands[2],
        (
            'time /opt/deepvariant/bin/vcf_stats_report --input_vcf'
            ' "your_vcf_parent2" --outfile_base "your_vcf_parent2"'
        ),
    )
    self.assertEqual(
        report_commands[3],
        (
            'time /opt/deepvariant/bin/runtime_by_region_vis --input'
            ' "/tmp/deeptrio_tmp_output/LOGDIR/make_examples_runtime_by_region/make_examples_runtime@64.tsv"'
            ' --title "DeepTrio" --output'
            ' "/tmp/deeptrio_tmp_output/LOGDIR/make_examples_runtime_by_region_report.html"'
        ),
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
    self.assertEqual(run_deeptrio.split_extra_args(input_str), expected_list)

  def test_small_model_args(self):
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.sample_name_child = 'your_sample_child'
    FLAGS.sample_name_parent1 = 'your_sample_parent1'
    FLAGS.sample_name_parent2 = 'your_sample_parent2'
    FLAGS.reads_child = 'your_bam_child'
    FLAGS.reads_parent1 = 'your_bam_parent1'
    FLAGS.reads_parent2 = 'your_bam_parent2'
    FLAGS.output_vcf_child = 'your_vcf_child'
    FLAGS.output_vcf_parent1 = 'your_vcf_parent1'
    FLAGS.output_vcf_parent2 = 'your_vcf_parent2'
    FLAGS.output_gvcf_child = 'your_gvcf_child'
    FLAGS.output_gvcf_parent1 = 'your_gvcf_parent1'
    FLAGS.output_gvcf_parent2 = 'your_gvcf_parent2'
    FLAGS.num_shards = 64
    FLAGS.customized_small_model = 'path/to/smallmodel/child'
    FLAGS.customized_small_model_parent = 'path/to/smallmodel/parent'
    commands, postprocess_commands, _ = (
        self._create_all_commands_and_check_stdout()
    )
    make_examples_command = commands[0]
    self.assertEqual(
        make_examples_command,
        'time seq 0 63 | parallel -q --halt 2 --line-buffer'
        ' /opt/deepvariant/bin/deeptrio/make_examples --mode calling --ref'
        ' "your_ref" --reads_parent1 "your_bam_parent1" --reads_parent2'
        ' "your_bam_parent2" --reads "your_bam_child" --examples'
        ' "/tmp/deeptrio_tmp_output/make_examples.tfrecord@64.gz" --checkpoint'
        ' "/opt/models/deeptrio/wgs/child" --sample_name "your_sample_child"'
        ' --sample_name_parent1 "your_sample_parent1" --sample_name_parent2'
        ' "your_sample_parent2" --call_small_model_examples --gvcf'
        ' "/tmp/deeptrio_tmp_output/gvcf.tfrecord@64.gz"'
        ' --pileup_image_height_child "60" --pileup_image_height_parent "40"'
        ' --small_model_path_child "path/to/smallmodel/child"'
        ' --small_model_path_parent "path/to/smallmodel/parent"'
        ' --track_ref_reads --task {}',
    )
    self.assertEqual(
        postprocess_commands[0],
        'time /opt/deepvariant/bin/postprocess_variants --ref "your_ref"'
        ' --infile'
        ' "/tmp/deeptrio_tmp_output/call_variants_output_child.tfrecord.gz"'
        ' --outfile "your_vcf_child" --cpus 21 --small_model_cvo_records'
        ' "/tmp/deeptrio_tmp_output/make_examples_child_call_variant_outputs.tfrecord@64.gz"'
        ' --nonvariant_site_tfrecord_path'
        ' "/tmp/deeptrio_tmp_output/gvcf_child.tfrecord@64.gz" --gvcf_outfile'
        ' "your_gvcf_child"',
    )
    self.assertEqual(
        postprocess_commands[1],
        'time /opt/deepvariant/bin/postprocess_variants --ref "your_ref"'
        ' --infile'
        ' "/tmp/deeptrio_tmp_output/call_variants_output_parent1.tfrecord.gz"'
        ' --outfile "your_vcf_parent1" --cpus 21 --small_model_cvo_records'
        ' "/tmp/deeptrio_tmp_output/make_examples_parent1_call_variant_outputs.tfrecord@64.gz"'
        ' --nonvariant_site_tfrecord_path'
        ' "/tmp/deeptrio_tmp_output/gvcf_parent1.tfrecord@64.gz" --gvcf_outfile'
        ' "your_gvcf_parent1"',
    )
    self.assertEqual(
        postprocess_commands[2],
        'time /opt/deepvariant/bin/postprocess_variants --ref "your_ref"'
        ' --infile'
        ' "/tmp/deeptrio_tmp_output/call_variants_output_parent2.tfrecord.gz"'
        ' --outfile "your_vcf_parent2" --cpus 21 --small_model_cvo_records'
        ' "/tmp/deeptrio_tmp_output/make_examples_parent2_call_variant_outputs.tfrecord@64.gz"'
        ' --nonvariant_site_tfrecord_path'
        ' "/tmp/deeptrio_tmp_output/gvcf_parent2.tfrecord@64.gz" --gvcf_outfile'
        ' "your_gvcf_parent2"',
    )

  def test_debug_small_model_args(self):
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.sample_name_child = 'your_sample_child'
    FLAGS.sample_name_parent1 = 'your_sample_parent1'
    FLAGS.sample_name_parent2 = 'your_sample_parent2'
    FLAGS.reads_child = 'your_bam_child'
    FLAGS.reads_parent1 = 'your_bam_parent1'
    FLAGS.reads_parent2 = 'your_bam_parent2'
    FLAGS.output_vcf_child = 'your_vcf_child'
    FLAGS.output_vcf_parent1 = 'your_vcf_parent1'
    FLAGS.output_vcf_parent2 = 'your_vcf_parent2'
    FLAGS.output_gvcf_child = 'your_gvcf_child'
    FLAGS.output_gvcf_parent1 = 'your_gvcf_parent1'
    FLAGS.output_gvcf_parent2 = 'your_gvcf_parent2'
    FLAGS.num_shards = 64
    FLAGS.customized_small_model = 'path/to/smallmodel/child'
    FLAGS.customized_small_model_parent = 'path/to/smallmodel/parent'
    FLAGS.emit_vcf_by_small_model_gq_values = [10, 20, 30]
    commands, postprocess_commands, _ = (
        self._create_all_commands_and_check_stdout()
    )
    make_examples_command = commands[0]
    self.assertEqual(
        make_examples_command,
        'time seq 0 63 | parallel -q --halt 2 --line-buffer'
        ' /opt/deepvariant/bin/deeptrio/make_examples --mode calling --ref'
        ' "your_ref" --reads_parent1 "your_bam_parent1" --reads_parent2'
        ' "your_bam_parent2" --reads "your_bam_child" --examples'
        ' "/tmp/deeptrio_tmp_output/make_examples.tfrecord@64.gz" --checkpoint'
        ' "/opt/models/deeptrio/wgs/child" --sample_name "your_sample_child"'
        ' --sample_name_parent1 "your_sample_parent1" --sample_name_parent2'
        ' "your_sample_parent2" --call_small_model_examples --gvcf'
        ' "/tmp/deeptrio_tmp_output/gvcf.tfrecord@64.gz"'
        ' --pileup_image_height_child "60" --pileup_image_height_parent "40"'
        ' --small_model_emit_all_candidates'
        ' --small_model_path_child "path/to/smallmodel/child"'
        ' --small_model_path_parent "path/to/smallmodel/parent"'
        ' --track_ref_reads --task {}',
    )
    for postprocess_command_index, gq in enumerate([10, 20, 30], start=0):
      self.assertEqual(
          postprocess_commands[postprocess_command_index],
          'time /opt/deepvariant/bin/postprocess_variants --ref "your_ref"'
          ' --infile'
          ' "/tmp/deeptrio_tmp_output/call_variants_output_child.tfrecord.gz"'
          f' --outfile "your_vcf_child_gq_{gq}.vcf.gz" --cpus 21'
          ' --small_model_cvo_records'
          ' "/tmp/deeptrio_tmp_output/make_examples_child_call_variant_outputs.tfrecord@64.gz"'
          ' --resolve_call_variants_outputs_by_model'
          f' --small_model_gq_threshold "{gq}"',
      )
    for postprocess_command_index, gq in enumerate([10, 20, 30], start=3):
      self.assertEqual(
          postprocess_commands[postprocess_command_index],
          'time /opt/deepvariant/bin/postprocess_variants --ref "your_ref"'
          ' --infile'
          ' "/tmp/deeptrio_tmp_output/call_variants_output_parent1.tfrecord.gz"'
          f' --outfile "your_vcf_parent1_gq_{gq}.vcf.gz" --cpus 21'
          ' --small_model_cvo_records'
          ' "/tmp/deeptrio_tmp_output/make_examples_parent1_call_variant_outputs.tfrecord@64.gz"'
          ' --resolve_call_variants_outputs_by_model'
          f' --small_model_gq_threshold "{gq}"',
      )
    for postprocess_command_index, gq in enumerate([10, 20, 30], start=6):
      self.assertEqual(
          postprocess_commands[postprocess_command_index],
          'time /opt/deepvariant/bin/postprocess_variants --ref "your_ref"'
          ' --infile'
          ' "/tmp/deeptrio_tmp_output/call_variants_output_parent2.tfrecord.gz"'
          f' --outfile "your_vcf_parent2_gq_{gq}.vcf.gz" --cpus 21'
          ' --small_model_cvo_records'
          ' "/tmp/deeptrio_tmp_output/make_examples_parent2_call_variant_outputs.tfrecord@64.gz"'
          ' --resolve_call_variants_outputs_by_model'
          f' --small_model_gq_threshold "{gq}"',
      )

  def test_model_exists_multishard(self):
    temp_dir = self.create_tempdir().full_path
    prefix = os.path.join(temp_dir, 'model.ckpt-1000')
    self.assertFalse(run_deeptrio.model_exists(prefix))
    with open(f'{prefix}.data-00000-of-00002', 'w') as f:
      f.write('')
    with open(f'{prefix}.data-00001-of-00002', 'w') as f:
      f.write('')
    with open(f'{prefix}.index', 'w') as f:
      f.write('')
    self.assertTrue(run_deeptrio.model_exists(prefix))

  @flagsaver.flagsaver
  def test_env_path_overrides(self):
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.reads_child = 'your_bam_child'
    FLAGS.reads_parent1 = 'your_bam_parent1'
    FLAGS.reads_parent2 = 'your_bam_parent2'
    FLAGS.output_vcf_child = 'your_vcf_child.vcf.gz'
    FLAGS.output_vcf_parent1 = 'your_vcf_parent1.vcf.gz'
    FLAGS.output_vcf_parent2 = 'your_vcf_parent2.vcf.gz'
    FLAGS.vcf_stats_report = True
    FLAGS.logging_dir = self.create_tempdir().full_path
    FLAGS.runtime_report = True
    with mock.patch.dict(
        os.environ,
        {
            'DV_BIN_PATH': '/custom/bin/',
            'DV_MODELS_PATH': '/custom/models/',
            'DV_SMALLMODELS_PATH': '/custom/smallmodels/',
        },
        clear=True,
    ):
      commands, postprocess_cmds, report_commands = (
          self._create_all_commands_and_check_stdout()
      )
    self.assertLen(commands, 4)
    self.assertIn('/custom/bin/deeptrio/make_examples', commands[0])
    self.assertIn(
        '--checkpoint "/custom/models/deeptrio/wgs/child"', commands[0]
    )
    self.assertIn(
        '--small_model_path_child'
        ' "/custom/smallmodels/deeptrio/wgs/child/model.keras"',
        commands[0],
    )
    self.assertIn(
        '--small_model_path_parent'
        ' "/custom/smallmodels/deeptrio/wgs/parent/model.keras"',
        commands[0],
    )
    for cmd in commands[1:]:
      self.assertIn('/custom/bin/call_variants', cmd)
    self.assertIn(
        '--checkpoint "/custom/models/deeptrio/wgs/child"', commands[1]
    )
    self.assertIn(
        '--checkpoint "/custom/models/deeptrio/wgs/parent"', commands[2]
    )
    self.assertIn(
        '--checkpoint "/custom/models/deeptrio/wgs/parent"', commands[3]
    )
    self.assertLen(postprocess_cmds, 3)
    for cmd in postprocess_cmds:
      self.assertIn('/custom/bin/postprocess_variants', cmd)
    self.assertLen(report_commands, 4)
    for cmd in report_commands[:3]:
      self.assertIn('/custom/bin/vcf_stats_report', cmd)
    self.assertIn('/custom/bin/runtime_by_region_vis', report_commands[3])

  @flagsaver.flagsaver
  def test_env_bin_path_bazel_bin_layout(self):
    bazel_bin = self.create_tempdir()
    dv_bin = os.path.join(bazel_bin.full_path, 'deepvariant')
    os.makedirs(dv_bin)
    dt_make_examples = bazel_bin.create_file('deeptrio/make_examples')
    FLAGS.model_type = 'WGS'
    FLAGS.ref = 'your_ref'
    FLAGS.reads_child = 'your_bam_child'
    FLAGS.output_vcf_child = 'your_vcf_child.vcf.gz'
    with mock.patch.dict(os.environ, {'DV_BIN_PATH': dv_bin}, clear=True):
      commands, _, _ = self._create_all_commands_and_check_stdout()
    self.assertIn(dt_make_examples.full_path, commands[0])
    self.assertIn(f'{dv_bin}/call_variants', commands[1])


if __name__ == '__main__':
  absltest.main()
