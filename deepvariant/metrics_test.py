# Copyright 2024 Google LLC.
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
"""Tests for deepvariant metrics."""

from absl.testing import absltest
from absl.testing import parameterized
import ml_collections
import tensorflow as tf

from deepvariant import dv_config
from deepvariant import metrics


class MetricsTest(parameterized.TestCase):

  def test_f1_score_per_class(self):
    metric = metrics.F1ScorePerClass(target_class=2, name='f1_homalt')
    # True labels: class 2, class 1, class 2
    y_true = tf.constant(
        [[0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], dtype=tf.float32
    )
    # Preds: class 2, class 2 (FP), class 2
    y_pred = tf.constant(
        [[0.1, 0.1, 0.8], [0.1, 0.2, 0.7], [0.0, 0.2, 0.8]], dtype=tf.float32
    )
    metric.update_state(y_true, y_pred)
    # Target class 2 has 2 TP, 1 FP, 0 FN -> Precision=2/3, Recall=1.0, F1=0.8
    result = float(metric.result().numpy())
    self.assertAlmostEqual(result, 0.8, places=4)

  def test_create_limited_metrics_somatic(self):
    limited_somatic = metrics.create_limited_metrics(
        metrics.MetricSubset.SNP, is_somatic=True
    )
    names = [m.name for m in limited_somatic]
    self.assertIn('categorical_accuracy_snp', names)
    self.assertIn('f1_weighted_snp', names)
    self.assertIn('f1_homalt_snp', names)

  def test_create_limited_metrics_non_somatic(self):
    limited_non_somatic = metrics.create_limited_metrics(
        metrics.MetricSubset.SNP, is_somatic=False
    )
    names = [m.name for m in limited_non_somatic]
    self.assertIn('categorical_accuracy_snp', names)
    self.assertIn('f1_weighted_snp', names)
    self.assertNotIn('f1_homalt_snp', names)

  @parameterized.parameters(
      (True, True, True),
      (False, True, False),
      (True, False, False),
  )
  def test_create_metrics_somatic_homalt_split(
      self,
      is_somatic,
      include_snp_indel_metrics,
      expected_has_somatic_split,
  ):
    config = ml_collections.ConfigDict()
    config.is_somatic = is_somatic
    config.include_snp_indel_metrics = include_snp_indel_metrics
    all_metrics = metrics.create_metrics(config)
    names = [m.name for m in all_metrics]

    self.assertIn('f1_homalt', names)
    if include_snp_indel_metrics:
      self.assertIn('categorical_accuracy_snp', names)
      self.assertIn('f1_weighted_snp', names)
      self.assertIn('categorical_accuracy_indel', names)
      self.assertIn('f1_weighted_indel', names)
    else:
      self.assertNotIn('categorical_accuracy_snp', names)
      self.assertNotIn('f1_weighted_snp', names)
    if expected_has_somatic_split:
      self.assertIn('f1_homalt_snp', names)
      self.assertIn('f1_homalt_indel', names)
    else:
      self.assertNotIn('f1_homalt_snp', names)
      self.assertNotIn('f1_homalt_indel', names)

  @parameterized.parameters(
      ('deepsomatic_wgs', True),
      ('deepsomatic_pacbio_tumor_normal', True),
      ('wgs', False),
      ('pacbio', False),
  )
  def test_dv_config_is_somatic(self, config_name, expected_is_somatic):
    config = dv_config.get_config(config_name)
    self.assertEqual(config.is_somatic, expected_is_somatic)
    self.assertTrue(config.include_snp_indel_metrics)

  def test_dv_config_none_config_name_raises_value_error(self):
    # None config_name should raise ValueError, not TypeError on is_somatic
    # check.
    with self.assertRaisesRegex(ValueError, 'Unknown config_name: None'):
      dv_config.get_config(None)

  @parameterized.parameters(
      (
          {'tune/f1_homalt_snp': 0.9, 'tune/f1_homalt_indel': 0.7},
          'tune',
          True,
          0.8,
      ),
      (
          {'train/f1_homalt_snp': 0.8, 'train/f1_homalt_indel': 0.4},
          'train',
          True,
          0.6,
      ),
      (
          {'tune/f1_homalt_snp': 0.9, 'tune/f1_homalt_indel': 0.7},
          'tune',
          False,
          None,
      ),
      (
          {'tune/f1_homalt_snp': 0.9},
          'tune',
          True,
          None,
      ),
  )
  def test_add_somatic_metrics(
      self, metrics_dict, prefix, is_somatic, expected_macro
  ):
    updated = metrics.add_somatic_metrics(
        dict(metrics_dict), prefix=prefix, is_somatic=is_somatic
    )
    macro_key = f'{prefix}/f1_homalt_snp_indel_macro'
    if expected_macro is None:
      self.assertNotIn(macro_key, updated)
    else:
      self.assertIn(macro_key, updated)
      self.assertAlmostEqual(updated[macro_key], expected_macro)


if __name__ == '__main__':
  absltest.main()
