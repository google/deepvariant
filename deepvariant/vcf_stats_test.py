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
import json
import os

from absl.testing import absltest
from absl.testing import parameterized
import numpy as np
import tensorflow as tf

from deepvariant import testdata
from deepvariant import vcf_stats
from third_party.nucleus.io import vcf
from third_party.nucleus.testing import test_utils
from third_party.nucleus.util import variant_utils
from third_party.nucleus.util import variantcall_utils


def setUpModule():
  testdata.init()


def _make_variant_with_fields(
    alleles,
    gt=(0, 1),
    gq=None,
    dp=None,
    qual=0.0,
    vaf=None,
    vcf_reader=None,
    filters=None,
):
  """Creates a test Variant proto with optional GQ, DP, QUAL, and VAF fields."""
  kwargs = {'chrom': 'chr1', 'start': 10, 'alleles': alleles, 'gt': list(gt)}
  if gq is not None:
    kwargs['gq'] = gq
  if filters is not None:
    kwargs['filters'] = filters
  variant = test_utils.make_variant(**kwargs)
  variant.quality = qual
  call = variant_utils.only_call(variant)
  if dp is not None:
    variantcall_utils.set_format(call, 'DP', dp)
  if vaf is not None:
    variantcall_utils.set_format(call, 'VAF', [vaf], vcf_reader)
  return variant


class VcfStatsTest(parameterized.TestCase):

  @parameterized.parameters(
      (test_utils.make_variant(alleles=['A', 'C']), vcf_stats.BIALLELIC_SNP),
      (
          test_utils.make_variant(alleles=['A', 'C', '<*>']),
          vcf_stats.BIALLELIC_SNP,
      ),
      (
          test_utils.make_variant(alleles=['A', 'AG']),
          vcf_stats.BIALLELIC_INSERTION,
      ),
      (
          test_utils.make_variant(alleles=['A', 'AG', '<*>']),
          vcf_stats.BIALLELIC_INSERTION,
      ),
      (
          test_utils.make_variant(alleles=['AG', 'A']),
          vcf_stats.BIALLELIC_DELETION,
      ),
      (
          test_utils.make_variant(alleles=['AG', 'A', '<*>']),
          vcf_stats.BIALLELIC_DELETION,
      ),
      (
          test_utils.make_variant(alleles=['A', 'C', 'G']),
          vcf_stats.MULTIALLELIC_SNP,
      ),
      (
          test_utils.make_variant(alleles=['A', 'C', 'G', '<*>']),
          vcf_stats.MULTIALLELIC_SNP,
      ),
      (
          test_utils.make_variant(alleles=['A', 'AC', 'AG']),
          vcf_stats.MULTIALLELIC_INSERTION,
      ),
      (
          test_utils.make_variant(alleles=['A', 'AC', 'AG', '<*>']),
          vcf_stats.MULTIALLELIC_INSERTION,
      ),
      (
          test_utils.make_variant(alleles=['AGC', 'AC', 'A', 'AG']),
          vcf_stats.MULTIALLELIC_DELETION,
      ),
      (
          test_utils.make_variant(alleles=['AGC', 'AC', 'A', 'AG', '<*>']),
          vcf_stats.MULTIALLELIC_DELETION,
      ),
      (
          test_utils.make_variant(alleles=['AG', 'AC', 'A']),
          vcf_stats.MULTIALLELIC_COMPLEX,
      ),
      (
          test_utils.make_variant(alleles=['AG', 'AC', 'A', '<*>']),
          vcf_stats.MULTIALLELIC_COMPLEX,
      ),
      (
          test_utils.make_variant(alleles=['A', 'G', 'AT']),
          vcf_stats.MULTIALLELIC_COMPLEX,
      ),
      (
          test_utils.make_variant(alleles=['A', 'G', 'AT', '<*>']),
          vcf_stats.MULTIALLELIC_COMPLEX,
      ),
      (test_utils.make_variant(alleles=['AG', 'TC']), vcf_stats.BIALLELIC_MNP),
      (
          test_utils.make_variant(alleles=['AG', 'TC', '<*>']),
          vcf_stats.BIALLELIC_MNP,
      ),
      (test_utils.make_variant(alleles=['A']), vcf_stats.REFCALL),
      (test_utils.make_variant(alleles=['A', '<*>']), vcf_stats.REFCALL),
      (
          test_utils.make_variant(alleles=['A', 'G'], filters='FAIL'),
          vcf_stats.REFCALL,
      ),
      (
          test_utils.make_variant(alleles=['A', 'G', '<*>'], filters='FAIL'),
          vcf_stats.REFCALL,
      ),
      (
          test_utils.make_variant(alleles=['A', 'G'], filters=['FAIL']),
          vcf_stats.REFCALL,
      ),
      (
          test_utils.make_variant(alleles=['A', '<*>'], filters='.'),
          vcf_stats.REFCALL,
      ),
  )
  def test_get_variant_type(self, variant, expected_type):
    self.assertEqual(vcf_stats._get_variant_type(variant), expected_type)

  def test_format_histogram_for_vega(self):
    # s = bin_start, e = bin_end, c = count
    self.assertEqual(
        vcf_stats._format_histogram_for_vega(counts=[2, 2], bins=[1, 2.5, 4]),
        [{'s': 1, 'e': 2.5, 'c': 2}, {'s': 2.5, 'e': 4, 'c': 2}],
    )

  def test_compute_variant_stats_for_charts_streaming(self):
    variants = [
        _make_variant_with_fields(['A', 'G'], gt=(0, 1), gq=59, dp=20, qual=49),
        _make_variant_with_fields(
            ['A', 'C'], gt=(1, 1), gq=100, dp=30, qual=100.4
        ),
        _make_variant_with_fields(
            ['A', 'AGGG'], gt=(0, 1), gq=100, dp=30, qual=100.0
        ),
        _make_variant_with_fields(['AT', 'A'], gt=(0, 1), gq=None, dp=None),
        _make_variant_with_fields(
            ['A', 'G'], gt=(0, 0), gq=49, dp=100, qual=49.99999
        ),
        _make_variant_with_fields(
            ['A', 'G', 'T'], gt=(1, 2), gq=59, dp=20, qual=float('nan')
        ),
    ]
    # Pass a single-use generator to verify streaming consumption.
    vis_data = vcf_stats._compute_variant_stats_for_charts(iter(variants))

    self.assertEqual(
        vis_data['titv_counts'], {'Transition': 1, 'Transversion': 1}
    )
    self.assertEqual(
        vis_data['variant_type_counts'],
        {
            vcf_stats.BIALLELIC_SNP: 2,
            vcf_stats.BIALLELIC_INSERTION: 1,
            vcf_stats.BIALLELIC_DELETION: 1,
            vcf_stats.REFCALL: 1,
            vcf_stats.MULTIALLELIC_SNP: 1,
        },
    )
    self.assertEqual(vis_data['base_changes'], [['A', 'G', 1], ['A', 'C', 1]])
    self.assertEqual(vis_data['indel_sizes'], [[3, 1], [-1, 1]])
    self.assertEqual(
        vis_data['qual_histogram'],
        [
            {'s': 0.0, 'e': 1.0, 'c': 1},
            {'s': 49.0, 'e': 50.0, 'c': 1},
            {'s': 50.0, 'e': 51.0, 'c': 1},
            {'s': 100.0, 'e': 101.0, 'c': 2},
        ],
    )
    self.assertEqual(vis_data['gq_histogram'], [[49, 1], [59, 2], [100, 2]])
    self.assertEqual(vis_data['depth_histogram'], [[20, 2], [30, 2], [100, 1]])
    # Observed genotypes get full bins (even without VAF); unobserved required
    # genotypes keep 2-bin placeholders.
    self.assertLen(vis_data['vaf_histograms_by_genotype']['[0, 1]'], 50)
    self.assertLen(vis_data['vaf_histograms_by_genotype']['[-1, -1]'], 2)

  def test_non_standard_genotypes_sorted_lexicographically(self):
    variants = [
        _make_variant_with_fields(['A', 'G', 'T'], gt=(2, 2)),
        _make_variant_with_fields(['A', 'G', 'T'], gt=(0, 2)),
    ]
    vis_data = vcf_stats._compute_variant_stats_for_charts(iter(variants))
    self.assertEqual(
        list(vis_data['vaf_histograms_by_genotype'].keys())[-2:],
        ['[0, 2]', '[2, 2]'],
    )

  def test_compute_variant_stats_empty(self):
    vis_data = vcf_stats._compute_variant_stats_for_charts(iter([]))
    self.assertEqual(
        vis_data['titv_counts'], {'Transition': 0, 'Transversion': 0}
    )
    self.assertEqual(vis_data['variant_type_counts'], {})
    self.assertEqual(vis_data['base_changes'], [])
    self.assertEqual(vis_data['indel_sizes'], [])
    self.assertEqual(vis_data['qual_histogram'], [])
    self.assertEqual(vis_data['gq_histogram'], [])
    self.assertEqual(vis_data['depth_histogram'], [])
    self.assertCountEqual(
        vis_data['vaf_histograms_by_genotype'].keys(),
        ['[0, 0]', '[0, 1]', '[1, 1]', '[-1, -1]', '[1, 2]'],
    )

  def test_vaf_histograms_by_genotype(self):
    vaf_samples = [
        ((0, 0), 0.0),
        ((1, 1), 1.0),
        ((0, 1), 0.5),
        ((0, 1), 0.5),
        ((0, 0), 0.08),
        ((0, 0), 0.19),
        ((0, 1), 0.45),
        ((0, 1), 0.65),
    ]
    with vcf.VcfReader(testdata.GOLDEN_POSTPROCESS_OUTPUT) as reader:
      variants = (
          _make_variant_with_fields(
              ['A', 'G'], gt=gt, vaf=vaf, vcf_reader=reader
          )
          for gt, vaf in vaf_samples
      )
      vis_data = vcf_stats._compute_variant_stats_for_charts(
          variants, vcf_reader=reader, vaf_num_bins=10
      )

    # s = bin_start, e = bin_end, c = count
    truth_histograms = """
    {
      "[0, 1]": [{"c": 0, "e": 0.1, "s": 0.0}, {"c": 0, "e": 0.2, "s": 0.1}, {"c": 0, "e": 0.3, "s": 0.2}, {"c": 0, "e": 0.4, "s": 0.3}, {"c": 1, "e": 0.5, "s": 0.4}, {"c": 2, "e": 0.6, "s": 0.5}, {"c": 1, "e": 0.7, "s": 0.6}, {"c": 0, "e": 0.8, "s": 0.7}, {"c": 0, "e": 0.9, "s": 0.8}, {"c": 0, "e": 1.0, "s": 0.9}],
      "[1, 1]": [{"c": 0, "e": 0.1, "s": 0.0}, {"c": 0, "e": 0.2, "s": 0.1}, {"c": 0, "e": 0.3, "s": 0.2}, {"c": 0, "e": 0.4, "s": 0.3}, {"c": 0, "e": 0.5, "s": 0.4}, {"c": 0, "e": 0.6, "s": 0.5}, {"c": 0, "e": 0.7, "s": 0.6}, {"c": 0, "e": 0.8, "s": 0.7}, {"c": 0, "e": 0.9, "s": 0.8}, {"c": 1, "e": 1.0, "s": 0.9}],
      "[0, 0]": [{"c": 2, "e": 0.1, "s": 0.0}, {"c": 1, "e": 0.2, "s": 0.1}, {"c": 0, "e": 0.3, "s": 0.2}, {"c": 0, "e": 0.4, "s": 0.3}, {"c": 0, "e": 0.5, "s": 0.4}, {"c": 0, "e": 0.6, "s": 0.5}, {"c": 0, "e": 0.7, "s": 0.6}, {"c": 0, "e": 0.8, "s": 0.7}, {"c": 0, "e": 0.9, "s": 0.8}, {"c": 0, "e": 1.0, "s": 0.9}],
      "[-1, -1]": [{"c": 0, "e": 0.5, "s": 0.0}, {"c": 0, "e": 1.0, "s": 0.5}],
      "[1, 2]": [{"c": 0, "e": 0.5, "s": 0.0}, {"c": 0, "e": 1.0, "s": 0.5}]
    }
    """
    self.assertEqual(
        vis_data['vaf_histograms_by_genotype'],
        json.loads(truth_histograms),
    )

  @parameterized.parameters(10, 50)
  def test_add_value_to_unit_histogram_matches_numpy(self, num_bins):
    values = [
        -0.5,
        0.0,
        0.02,
        0.06,
        0.14,
        0.28,
        0.5,
        0.56,
        0.58,
        0.6,
        0.9999999999999999,
        1.0,
        1.2,
        float('nan'),
    ]
    bin_edges = np.linspace(0.0, 1.0, num_bins + 1).tolist()
    counts = [0] * num_bins
    for value in values:
      vcf_stats._add_value_to_unit_histogram(value, counts, bin_edges)
    vcf_stats._add_value_to_unit_histogram(None, counts, bin_edges)

    expected_counts, expected_edges = np.histogram(
        values, bins=num_bins, range=(0, 1)
    )
    self.assertEqual(
        vcf_stats._format_histogram_for_vega(counts, bin_edges),
        vcf_stats._format_histogram_for_vega(expected_counts, expected_edges),
    )

  @parameterized.named_parameters(
      dict(testcase_name='golden_vcf', vcf_attr='GOLDEN_POSTPROCESS_OUTPUT'),
      dict(
          testcase_name='empty_vcf', vcf_attr='GOLDEN_POSTPROCESS_OUTPUT_EMPTY'
      ),
  )
  def test_create_vcf_report(self, vcf_attr):
    base_dir = self.create_tempdir().full_path
    outfile_base = os.path.join(base_dir, 'stats_test')
    with vcf.VcfReader(getattr(testdata, vcf_attr)) as reader:
      vcf_stats.create_vcf_report(
          variants=reader.iterate(),
          output_basename=outfile_base,
          title='test_title',
          vcf_reader=reader,
      )
    self.assertTrue(tf.io.gfile.exists(outfile_base + '.visual_report.html'))


if __name__ == '__main__':
  absltest.main()
