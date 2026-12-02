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

from absl.testing import flagsaver
from absl.testing import parameterized
from google.protobuf import text_format
import tensorflow as tf

from deepvariant import dv_config
from deepvariant import keras_modeling
from deepvariant import testdata
from deepvariant import train
from deepvariant.protos import deepvariant_pb2


def setUpModule():
  testdata.init()


class TrainTest(parameterized.TestCase):
  """Test cases training deepvariant."""

  @parameterized.named_parameters(
      dict(
          testcase_name="deepvariant_base_train_test",
          config_name="base+test",
          testdata_tfrecord_filename="golden.training_examples.tfrecord.gz",
          num_examples=49,
      ),
      dict(
          testcase_name="deepvariant_exome_train_test",
          config_name="exome+test",
          testdata_tfrecord_filename="golden.training_examples.tfrecord.gz",
          num_examples=49,
      ),
      dict(
          testcase_name="deepvariant_pacbio_train_test",
          config_name="pacbio+test",
          testdata_tfrecord_filename="golden.training_examples.tfrecord.gz",
          num_examples=49,
      ),
  )
  def test_train_and_evaluate(
      self, config_name, testdata_tfrecord_filename, num_examples
  ):
    config = dv_config.get_config(config_name)

    # Create deepvariant dataset config for training
    # Filepath names need to be resolved at runtime during tests o ensure they
    # can be opened and used for tests. Creating a temporary directory with the
    # dataset config defined below at runtime allows the test logic to be
    # contained here and allows us to use testdata training data.
    dataset_config = deepvariant_pb2.DeepVariantDatasetConfig(
        name=config_name,
        num_examples=num_examples,
        tfrecord_path=testdata.deepvariant_testdata(testdata_tfrecord_filename),
    )
    dataset_config_dir = os.path.join(
        self.create_tempdir("input"), "testdata.dataset_config.pbtxt"
    )
    with tf.io.gfile.GFile(dataset_config_dir, "w") as f:
      f.write(text_format.MessageToString(dataset_config))
    with config.unlocked() as config:
      config.train_dataset_pbtxt = dataset_config_dir
      config.tune_dataset_pbtxt = dataset_config_dir

    # Create temporary output path to contain output files from traiing
    # including model checkpoints.
    experiment_dir = self.create_tempdir().full_path

    # Run the model using specified config and flags
    with flagsaver.as_parsed(xm_runlocal="True", experiment_dir=experiment_dir):
      train.train(config)

    # Asset checkpoints and example_info are present as expected in the output
    # directory.
    test_output_directory = os.path.join(experiment_dir, "wu_-1")
    self.assertNotEmpty(
        tf.io.gfile.listdir(os.path.join(test_output_directory, "checkpoints"))
    )
    example_info_path = os.path.join(
        test_output_directory, "checkpoints", "example_info.json"
    )
    self.assertTrue(tf.io.gfile.exists(example_info_path))

  def test_reset_metrics_clears_f1_between_evaluations(self):
    # F1Score builds its variables lazily on the first update_state().
    y_true = tf.constant([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    y_pred_wrong = tf.constant([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0]])
    metric = tf.keras.metrics.F1Score(average="weighted", name="f1_weighted")
    metric.update_state(y_true, y_pred_wrong)
    self.assertAlmostEqual(float(metric.result()), 0.0)

    train._reset_metrics([metric])
    metric.update_state(y_true, y_true)
    self.assertAlmostEqual(float(metric.result()), 1.0)

  def _create_state(self, model_dir):
    config = dv_config.get_config("base+test")
    model = tf.keras.Sequential(
        [tf.keras.Input(shape=(4,)), tf.keras.layers.Dense(3)]
    )
    return keras_modeling.create_state(
        config,
        model_dir,
        model,
        tf.keras.optimizers.SGD(),
        tf.distribute.get_strategy(),
    )

  def test_create_state_restores_legacy_checkpoint_with_metrics(self):
    # Checkpoints written before metrics were dropped from the state still
    # restore; the stale metric values are ignored.
    model_dir = self.create_tempdir().full_path
    legacy_state = self._create_state(model_dir).checkpoint
    legacy_state.global_step.assign(42)
    f1 = tf.keras.metrics.F1Score(average="weighted", name="f1_weighted")
    f1.update_state(
        tf.constant([[1.0, 0.0, 0.0]]), tf.constant([[0.0, 1.0, 0.0]])
    )
    legacy_state.tune_metrics = [f1]
    tf.train.CheckpointManager(legacy_state, model_dir, max_to_keep=None).save(
        42
    )

    restored_state = self._create_state(model_dir).checkpoint
    self.assertEqual(int(restored_state.global_step.numpy()), 42)
    self.assertFalse(hasattr(restored_state, "tune_metrics"))

  @parameterized.named_parameters(
      dict(
          testcase_name="new_best_resets_counter",
          counter=3,
          is_new_best=True,
          patience=4,
          expected=(0, False),
      ),
      dict(
          testcase_name="below_patience_continues",
          counter=2,
          is_new_best=False,
          patience=4,
          expected=(3, False),
      ),
      dict(
          testcase_name="reaching_patience_stops",
          counter=3,
          is_new_best=False,
          patience=4,
          expected=(4, True),
      ),
      dict(
          testcase_name="zero_patience_never_stops",
          counter=100,
          is_new_best=False,
          patience=0,
          expected=(101, False),
      ),
      dict(
          testcase_name="negative_patience_never_stops",
          counter=100,
          is_new_best=False,
          patience=-1,
          expected=(101, False),
      ),
  )
  def test_update_early_stopping(
      self, counter, is_new_best, patience, expected
  ):
    self.assertEqual(
        train._update_early_stopping(counter, is_new_best, patience), expected
    )

  @parameterized.named_parameters(
      dict(
          testcase_name="below_patience", counter=2, patience=3, expected=False
      ),
      dict(testcase_name="at_patience", counter=3, patience=3, expected=True),
      dict(
          testcase_name="above_patience", counter=5, patience=3, expected=True
      ),
      dict(
          testcase_name="zero_disables", counter=5, patience=0, expected=False
      ),
      dict(
          testcase_name="negative_disables",
          counter=5,
          patience=-1,
          expected=False,
      ),
  )
  def test_early_stopping_reached(self, counter, patience, expected):
    # Also used to skip training when resuming from the checkpoint saved when
    # early stopping triggered.
    self.assertEqual(train._early_stopping_reached(counter, patience), expected)

  def test_update_early_stopping_stops_after_exactly_patience_evals(self):
    counter, should_stop = 0, False
    num_evals = 0
    while not should_stop:
      num_evals += 1
      counter, should_stop = train._update_early_stopping(
          counter, is_new_best=False, patience=3
      )
    self.assertEqual(num_evals, 3)

  def test_compute_loss_applies_sample_weight_linearly(self):
    loss_function = tf.keras.losses.CategoricalCrossentropy(
        label_smoothing=0.0,
        reduction=tf.keras.losses.Reduction.NONE,
    )
    probabilities = tf.constant([[0.2, 0.3, 0.5], [0.2, 0.3, 0.5]])
    labels = tf.constant([[0.0, 0.0, 1.0], [0.0, 0.0, 1.0]])
    unweighted_loss = train.compute_loss(
        loss_function=loss_function,
        probabilities=probabilities,
        labels=labels,
        sample_weight=tf.constant([1.0, 1.0]),
        model_losses=[],
    )
    weighted_loss = train.compute_loss(
        loss_function=loss_function,
        probabilities=probabilities,
        labels=labels,
        sample_weight=tf.constant([3.0, 3.0]),
        model_losses=[],
    )
    self.assertAlmostEqual(
        float(weighted_loss.numpy()),
        3.0 * float(unweighted_loss.numpy()),
        places=5,
    )

  def test_train_with_macro_snp_indel_and_indel_class_weights(self):
    config = dv_config.get_config("pacbio+test")
    dataset_config = deepvariant_pb2.DeepVariantDatasetConfig(
        name="pacbio+test",
        num_examples=49,
        tfrecord_path=testdata.deepvariant_testdata(
            "golden.training_examples.tfrecord.gz"
        ),
    )
    dataset_config_dir = os.path.join(
        self.create_tempdir("input_macro"), "testdata.dataset_config.pbtxt"
    )
    with tf.io.gfile.GFile(dataset_config_dir, "w") as f:
      f.write(text_format.MessageToString(dataset_config))
    with config.unlocked() as config:
      config.train_dataset_pbtxt = dataset_config_dir
      config.tune_dataset_pbtxt = dataset_config_dir
      config.is_somatic = True
      config.include_snp_indel_metrics = True
      config.best_checkpoint_metric = "tune/f1_homalt_snp_indel_macro"
      config.class_weights = "1,1,2"
      config.indel_class_weights = "1,1,6"

    experiment_dir = self.create_tempdir().full_path
    with flagsaver.as_parsed(xm_runlocal="True", experiment_dir=experiment_dir):
      train.train(config)

    test_output_directory = os.path.join(experiment_dir, "wu_-1")
    self.assertTrue(
        tf.io.gfile.exists(
            os.path.join(
                test_output_directory, "checkpoints", "best", "checkpoint"
            )
        )
    )

  def test_train_warmstart_saves_best_checkpoint(self):
    config = dv_config.get_config("pacbio+test")
    dataset_config = deepvariant_pb2.DeepVariantDatasetConfig(
        name="pacbio+test",
        num_examples=49,
        tfrecord_path=testdata.deepvariant_testdata(
            "golden.training_examples.tfrecord.gz"
        ),
    )
    dataset_config_dir = os.path.join(
        self.create_tempdir("input_warmstart"), "testdata.dataset_config.pbtxt"
    )
    with tf.io.gfile.GFile(dataset_config_dir, "w") as f:
      f.write(text_format.MessageToString(dataset_config))
    with config.unlocked() as config:
      config.train_dataset_pbtxt = dataset_config_dir
      config.tune_dataset_pbtxt = dataset_config_dir
      config.num_epochs = 1

    first_dir = self.create_tempdir("first_run").full_path
    with flagsaver.as_parsed(xm_runlocal="True", experiment_dir=first_dir):
      train.train(config)

    initial_checkpoint = tf.train.latest_checkpoint(
        os.path.join(first_dir, "wu_-1", "checkpoints", "last")
    )
    self.assertIsNotNone(initial_checkpoint)

    with config.unlocked() as config:
      config.init_checkpoint = initial_checkpoint

    second_dir = self.create_tempdir("second_run").full_path
    with flagsaver.as_parsed(xm_runlocal="True", experiment_dir=second_dir):
      train.train(config)

    best_checkpoint = os.path.join(
        second_dir, "wu_-1", "checkpoints", "best", "checkpoint"
    )
    self.assertTrue(tf.io.gfile.exists(best_checkpoint))


if __name__ == "__main__":
  tf.test.main()
