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
from absl.testing import flagsaver
from absl.testing import parameterized
import ml_collections
import tensorflow as tf

from deepvariant import call_variants
from deepvariant import dv_utils
from deepvariant import keras_modeling
from deepvariant import testdata
from deepvariant.protos import deepvariant_pb2
from absl import absltest
from third_party.nucleus.io import sharded_file_utils
from third_party.nucleus.io import tfrecord


FLAGS = flags.FLAGS


def setUpModule():
  testdata.init()
  # Create virtual devices
  physical_devices = tf.config.list_physical_devices("CPU")
  if physical_devices:
    tf.config.set_logical_device_configuration(
        physical_devices[0],
        [
            tf.config.LogicalDeviceConfiguration(),
            tf.config.LogicalDeviceConfiguration(),
        ],
    )


class CallVariantsTest(parameterized.TestCase):
  """Test cases for call variants."""

  @parameterized.named_parameters(
      dict(
          testcase_name="end2end_default",
          model="inception_v3",
          shard_input=False,
      ),
      dict(
          testcase_name="end2end_shard_input",
          model="inception_v3",
          shard_input=True,
      ),
      dict(
          testcase_name="end2end_no_debug_info_no_shard",
          model="inception_v3",
          shard_input=False,
      ),
      dict(
          testcase_name="end2end_shard_input_with_debug",
          model="inception_v3",
          shard_input=True,
          include_debug_info=True,
      ),
  )
  @flagsaver.flagsaver
  def test_call_variants_end2end(
      self,
      model,
      shard_input,
      include_debug_info=False,
  ):
    # Load in test data and get input shape
    calling_testdata_path = testdata.GOLDEN_CALLING_EXAMPLES
    example_info_json_path = dv_utils.get_example_info_json_filename(
        calling_testdata_path, None
    )
    if shard_input:
      # Input a sharded version of our golden examples
      calling_testdata_path = testdata.GOLDEN_CALLING_EXAMPLES_SHARDED
      example_info_json_path = dv_utils.get_example_info_json_filename(
          calling_testdata_path, 0
      )

    # Load and save a model with random weights
    input_checkpoint_dir = os.path.join(
        self.create_tempdir("input"), "saved_model"
    )
    tf.io.gfile.makedirs(input_checkpoint_dir)
    tf.io.gfile.copy(
        example_info_json_path,
        os.path.join(input_checkpoint_dir, "model.example_info.json"),
        overwrite=True,
    )
    input_shape = dv_utils.get_shape_from_examples_path(calling_testdata_path)

    config = ml_collections.ConfigDict()
    with config.unlocked() as config:
      config.model_type = model
    model = keras_modeling.get_model(config)(
        input_shape, weights=None, init_backbone_with_imagenet=False
    )
    model.save(input_checkpoint_dir)

    # set up output directory
    output_dir = self.create_tempdir()
    output_tfrecord = os.path.join(output_dir, "output.tfrecord.gz")

    # Run end to end variant calling
    FLAGS.batch_size = 4
    FLAGS.include_debug_info = include_debug_info
    FLAGS.outfile = output_tfrecord
    FLAGS.examples = calling_testdata_path
    FLAGS.checkpoint = input_checkpoint_dir
    call_variants.main()

    # Assert
    sharded_output_files = tf.io.gfile.listdir(output_dir)
    self.assertLen(sharded_output_files, 1)

    only_sharded_output_filepath = os.path.join(
        output_dir, sharded_output_files[0]
    )
    call_variants_outputs = list(
        tfrecord.read_tfrecords(
            only_sharded_output_filepath,
            proto=deepvariant_pb2.CallVariantsOutput,
            compression_type="GZIP",
        )
    )

    # Check that we have the right number of output protos
    if shard_input:
      num_examples = len(
          list(
              tf.data.Dataset.list_files(
                  sharded_file_utils.normalize_to_sharded_file_pattern(
                      calling_testdata_path
                  ),
                  shuffle=False,
              ).interleave(
                  lambda file: tf.data.TFRecordDataset(
                      file, compression_type="GZIP"
                  ),
                  num_parallel_calls=tf.data.AUTOTUNE,
              )
          )
      )
    else:
      num_examples = len(
          list(
              tfrecord.read_tfrecords(
                  calling_testdata_path, compression_type="GZIP"
              )
          )
      )
    self.assertLen(call_variants_outputs, num_examples)
    if include_debug_info:
      # Let's just check the first record.
      one_cvo = call_variants_outputs[0]
      self.assertNotEmpty(one_cvo.debug_info.image_encoded)
      # Make sure all the pileup_curation_* fields are filled.
      # Because all the meaningful values are > 0, we'll check that they are >0.
      for (
          field
      ) in (
          deepvariant_pb2.CallVariantsOutput.DebugInfo.PileupCuration.DESCRIPTOR.fields
      ):
        self.assertTrue(hasattr(one_cvo.debug_info.pileup_curation, field.name))
        self.assertGreater(
            getattr(one_cvo.debug_info.pileup_curation, field.name), 0
        )

  @parameterized.named_parameters(
      dict(testcase_name="ckpt", saved_model=False),
      dict(testcase_name="saved_model", saved_model=True),
  )
  @flagsaver.flagsaver
  def test_call_variants_with_activation_layers_end2end(self, saved_model):
    # Load in test data and get input shape
    training_testdata_path = testdata.GOLDEN_TRAINING_EXAMPLES
    example_info_json_path = dv_utils.get_example_info_json_filename(
        training_testdata_path, None
    )

    # Load and save a model with random weights
    if saved_model:
      input_checkpoint_dir = os.path.join(
          self.create_tempdir("input"), "saved_model"
      )
    else:
      input_checkpoint_dir = os.path.join(self.create_tempdir("input"), "ckpt")
    tf.io.gfile.makedirs(input_checkpoint_dir)
    tf.io.gfile.copy(
        example_info_json_path,
        os.path.join(input_checkpoint_dir, "model.example_info.json"),
        overwrite=True,
    )
    input_shape = dv_utils.get_shape_from_examples_path(training_testdata_path)

    config = ml_collections.ConfigDict()
    with config.unlocked() as config:
      config.model_type = "inception_v3"
    model = keras_modeling.get_model(config)(
        input_shape, weights=None, init_backbone_with_imagenet=False
    )
    if saved_model:
      model.save(input_checkpoint_dir)
    else:
      model.save_weights(input_checkpoint_dir)

    # set up output directory
    output_dir = self.create_tempdir()
    output_tfrecord = os.path.join(output_dir, "output.tfrecord.gz")

    # Run end to end variant calling
    FLAGS.batch_size = 4
    FLAGS.include_debug_info = True
    FLAGS.debugging_true_label_mode = True
    FLAGS.outfile = output_tfrecord
    FLAGS.examples = training_testdata_path
    FLAGS.checkpoint = input_checkpoint_dir
    FLAGS.activation_layers = ["mixed5"]
    call_variants.main()

    # Assert
    sharded_output_files = tf.io.gfile.listdir(output_dir)
    self.assertLen(sharded_output_files, 1)

    only_sharded_output_filepath = os.path.join(
        output_dir, sharded_output_files[0]
    )
    call_variants_outputs = list(
        tfrecord.read_tfrecords(
            only_sharded_output_filepath,
            proto=deepvariant_pb2.CallVariantsOutput,
            compression_type="GZIP",
        )
    )
    # Let's just check the first record.
    one_cvo = call_variants_outputs[0]
    self.assertNotEmpty(one_cvo.debug_info.image_encoded)
    if not saved_model:
      self.assertNotEmpty(one_cvo.debug_info.layer_output_encoded["mixed5"])

  @flagsaver.flagsaver
  def test_call_variants_multi_gpu_end2end(self):
    # Load in test data and get input shape
    calling_testdata_path = testdata.GOLDEN_CALLING_EXAMPLES
    example_info_json_path = dv_utils.get_example_info_json_filename(
        calling_testdata_path, None
    )

    # Load and save a model with random weights
    input_checkpoint_dir = os.path.join(
        self.create_tempdir("input"), "saved_model"
    )
    tf.io.gfile.makedirs(input_checkpoint_dir)
    tf.io.gfile.copy(
        example_info_json_path,
        os.path.join(input_checkpoint_dir, "model.example_info.json"),
        overwrite=True,
    )
    input_shape = dv_utils.get_shape_from_examples_path(calling_testdata_path)

    config = ml_collections.ConfigDict()
    with config.unlocked() as config:
      config.model_type = "inception_v3"
    model = keras_modeling.get_model(config)(
        input_shape, weights=None, init_backbone_with_imagenet=False
    )
    model.save(input_checkpoint_dir)

    # set up output directory
    output_dir = self.create_tempdir()
    output_tfrecord = os.path.join(output_dir, "output.tfrecord.gz")

    # Run end to end variant calling
    FLAGS.batch_size = 4
    FLAGS.include_debug_info = False
    FLAGS.outfile = output_tfrecord
    FLAGS.examples = calling_testdata_path
    FLAGS.checkpoint = input_checkpoint_dir
    call_variants.main()

    # Assert
    sharded_output_files = tf.io.gfile.listdir(output_dir)
    self.assertLen(sharded_output_files, 1)

    only_sharded_output_filepath = os.path.join(
        output_dir, sharded_output_files[0]
    )
    call_variants_outputs = list(
        tfrecord.read_tfrecords(
            only_sharded_output_filepath,
            proto=deepvariant_pb2.CallVariantsOutput,
            compression_type="GZIP",
        )
    )

    # Check that we have the right number of output protos
    num_examples = len(
        list(
            tfrecord.read_tfrecords(
                calling_testdata_path, compression_type="GZIP"
            )
        )
    )
    self.assertLen(call_variants_outputs, num_examples)

  @parameterized.named_parameters(
      dict(
          testcase_name="round_gls (precision=None)",
          precision=None,
          expected_value=[0.2102311329, 0.099768768, 0.6899999991],
      ),
      dict(
          testcase_name="round_gls (precision=1)",
          precision=1,
          expected_value=[0.2, 0.1, 0.7],
      ),
      dict(
          testcase_name="round_gl (precision=2)",
          precision=2,
          expected_value=[0.21, 0.10, 0.69],
      ),
  )
  def test_round_gls_with_precision(self, precision, expected_value):
    input_value = [0.2102311329, 0.099768768, 0.6899999991]

    actual_value = call_variants.round_gls(input_value, precision)

    self.assertEqual(actual_value, expected_value)

  @flagsaver.flagsaver
  def test_call_variants_empty_examples(
      self,
  ):
    # Load in test data and get input shape
    calling_testdata_path = testdata.GOLDEN_CALLING_EMPTY_EXAMPLES

    # set up output directory
    output_dir = self.create_tempdir()
    output_tfrecord = os.path.join(output_dir, "output.tfrecord.gz")
    input_checkpoint_dir = os.path.join(self.create_tempdir("input"), "ckpt")

    # Run end to end variant calling
    FLAGS.batch_size = 4
    FLAGS.include_debug_info = False
    FLAGS.outfile = output_tfrecord
    FLAGS.examples = calling_testdata_path
    FLAGS.checkpoint = input_checkpoint_dir
    FLAGS.allow_empty_examples = True
    call_variants.main()

    # Assert
    sharded_output_files = tf.io.gfile.listdir(output_dir)
    self.assertLen(sharded_output_files, 1)

    only_sharded_output_filepath = os.path.join(
        output_dir, sharded_output_files[0]
    )
    call_variants_outputs = list(
        tfrecord.read_tfrecords(
            only_sharded_output_filepath,
            proto=deepvariant_pb2.CallVariantsOutput,
            compression_type="GZIP",
        )
    )
    # Check that we have written an empty output file.
    self.assertEmpty(call_variants_outputs)

  @flagsaver.flagsaver
  def test_call_variants_empty_examples_raises_when_not_allowed(self):
    """Verifies that call_variants raises ValueError when empty examples are not allowed.

    Variables:
      calling_testdata_path: Path to golden empty TFRecord examples.
      output_dir: Temporary directory created for test outputs.
      output_tfrecord: Output sharded TFRecord file path.
      input_checkpoint_dir: Path to directory for checkpoint inputs.
    """
    calling_testdata_path = testdata.GOLDEN_CALLING_EMPTY_EXAMPLES
    output_dir = self.create_tempdir()
    output_tfrecord = os.path.join(output_dir, "output.tfrecord.gz")
    input_checkpoint_dir = os.path.join(self.create_tempdir("input"), "ckpt")

    FLAGS.batch_size = 4
    FLAGS.include_debug_info = False
    FLAGS.outfile = output_tfrecord
    FLAGS.examples = calling_testdata_path
    FLAGS.checkpoint = input_checkpoint_dir
    FLAGS.allow_empty_examples = False
    with self.assertRaisesRegex(ValueError, "Examples file is empty"):
      call_variants.main()

  @flagsaver.flagsaver
  def test_get_dataset_with_limit(self):
    """Verifies that get_dataset correctly applies the --limit flag to dataset.

    Variables:
      calling_testdata_path: Path to golden calling TFRecord examples.
      example_shape: Dimensions of example images extracted from testdata.
      ds: TensorFlow Dataset instance created by get_dataset.
      elements: Materialized dataset elements confirming non-empty parsing.
    """
    calling_testdata_path = testdata.GOLDEN_CALLING_EXAMPLES
    example_shape = dv_utils.get_shape_from_examples_path(calling_testdata_path)
    FLAGS.limit = 2
    ds = call_variants.get_dataset(
        path=calling_testdata_path,
        example_shape=example_shape,
        channel_indices=[0, 1, 2, 3, 4, 5],
        global_batch_size=2,
        include_debug_info=False,
        debugging_true_label_mode=False,
    )
    elements = list(ds.as_numpy_iterator())
    self.assertNotEmpty(elements)

  def test_load_model_and_check_shape_fallback_and_warnings(self):
    """Verifies load_model_and_check_shape shape fallbacks, error handling, and warnings.

    Variables:
      calling_testdata_path: Path to golden calling TFRecord examples.
      first_example: First serialized Example proto read from testdata.
      expected_shape: Expected 3D image shape tuple.
      input_checkpoint_dir: Temporary directory holding saved Keras model.
      model: InceptionV3 Keras model instance.
      mismatched_shape: Image shape deliberately modified to trigger warnings.
      missing_sample_examples: Synthetic path for nonexistent sample file.
      log: Captured log output context verifying warning emission.
    """
    calling_testdata_path = testdata.GOLDEN_CALLING_EXAMPLES
    first_example = dv_utils.get_one_example_from_examples_path(
        calling_testdata_path
    )
    expected_shape = dv_utils.example_image_shape(first_example)

    # 1. Fallback when example_shape cannot be extracted from example_info.json.
    input_checkpoint_dir = self.create_tempdir("saved_model")
    model = keras_modeling.inceptionv3(
        expected_shape, init_backbone_with_imagenet=False
    )
    model.save(input_checkpoint_dir)
    example_info_json_path = dv_utils.get_example_info_json_filename(
        calling_testdata_path, None
    )
    tf.io.gfile.copy(
        example_info_json_path,
        os.path.join(input_checkpoint_dir, "model.example_info.json"),
        overwrite=True,
    )
    with mock.patch.object(
        dv_utils,
        "get_shape_and_channels_from_json",
        side_effect=[
            (None, None, None),
            (expected_shape, None, []),
        ],
    ):
      shape, _ = call_variants.load_model_and_check_shape(
          checkpoint_path=input_checkpoint_dir,
          examples_filename=calling_testdata_path,
          first_example=first_example,
          use_saved_model=True,
      )
      self.assertEqual(shape, expected_shape)

    # 1b. Missing model.example_info.json when use_saved_model=False raises
    # ValueError.
    isolated_dir = self.create_tempdir("isolated_empty")
    missing_ckpt_path = os.path.join(isolated_dir, "missing.ckpt")
    with self.assertRaisesRegex(
        ValueError, "Could not infer example shape from examples"
    ):
      call_variants.load_model_and_check_shape(
          checkpoint_path=missing_ckpt_path,
          examples_filename=calling_testdata_path,
          first_example=first_example,
          use_saved_model=False,
      )
    with mock.patch.object(
        dv_utils,
        "get_shape_and_channels_from_json",
        side_effect=[
            (expected_shape, None, None),
            (expected_shape, None, [0, 1]),
        ],
    ):
      with self.assertRaisesRegex(
          ValueError, "Channel ablation is not supported"
      ):
        call_variants.load_model_and_check_shape(
            checkpoint_path=input_checkpoint_dir,
            examples_filename=calling_testdata_path,
            first_example=first_example,
            use_saved_model=True,
        )

    # 3. Mismatched shapes and channels log warnings.
    mismatched_shape = [
        expected_shape[0] + 10,
        expected_shape[1] + 1,
        expected_shape[2],
    ]
    with mock.patch.object(
        dv_utils,
        "get_shape_and_channels_from_json",
        side_effect=[
            (expected_shape, None, None),
            (mismatched_shape, None, []),
        ],
    ):
      with self.assertLogs(level="WARNING") as log:
        call_variants.load_model_and_check_shape(
            checkpoint_path=input_checkpoint_dir,
            examples_filename=calling_testdata_path,
            first_example=first_example,
            use_saved_model=True,
        )
      self.assertTrue(any("does not match" in msg for msg in log.output))

    # 4. Missing example_info.json and missing sample name prefix raises
    # ValueError.
    missing_sample_examples = os.path.join(
        self.create_tempdir("missing"), "nonexistent_sample.tfrecord.gz"
    )
    with mock.patch.object(
        dv_utils,
        "get_shape_and_channels_from_json",
        return_value=(expected_shape, None, []),
    ):
      with self.assertRaisesRegex(ValueError, "not found"):
        call_variants.load_model_and_check_shape(
            checkpoint_path=input_checkpoint_dir,
            examples_filename=missing_sample_examples,
            first_example=first_example,
            use_saved_model=True,
        )

  def test_call_variants_preprocessing_and_missing_shape_branches(self):
    """Verifies branches for model_performs_preprocessing and missing example_shape.

    Variables:
      calling_testdata_path: Path to golden calling TFRecord examples.
      output_dir: Temporary directory for output files.
      output_tfrecord: Output sharded TFRecord file path.
      mock_model: Mock model simulating model_performs_preprocessing attribute.
      example_shape: Dimensions of example images extracted from testdata.
    """
    calling_testdata_path = testdata.GOLDEN_CALLING_EXAMPLES
    output_dir = self.create_tempdir("out")
    output_tfrecord = os.path.join(output_dir, "output.tfrecord.gz")

    saved_model_dir = self.create_tempdir("saved_model_dir").full_path
    with tf.io.gfile.GFile(
        os.path.join(saved_model_dir, "saved_model.pb"), "w"
    ) as f:
      f.write("")
    example_info_json_path = dv_utils.get_example_info_json_filename(
        calling_testdata_path, None
    )
    tf.io.gfile.copy(
        example_info_json_path,
        os.path.join(saved_model_dir, "model.example_info.json"),
        overwrite=True,
    )

    # 1. Missing example_shape raises ValueError.
    mock_model = mock.MagicMock()
    with mock.patch.object(
        call_variants,
        "load_model_and_check_shape",
        return_value=([], mock_model),
    ):
      with self.assertRaisesRegex(ValueError, "Could not infer example shape"):
        call_variants.call_variants(
            examples_filename=calling_testdata_path,
            checkpoint_path=saved_model_dir,
            output_file=output_tfrecord,
            writer_threads=1,
            kmp_blocktime="0",
            batch_size=4,
            include_debug_info=False,
            debugging_true_label_mode=False,
            activation_layers=[],
            allow_empty_examples=True,
        )

    # 2. model_performs_preprocessing attribute sets skip_preprocessing to True.
    mock_model.model_performs_preprocessing.numpy.return_value = True
    example_shape = dv_utils.get_shape_from_examples_path(calling_testdata_path)
    with mock.patch.object(
        call_variants,
        "load_model_and_check_shape",
        return_value=(example_shape, mock_model),
    ):
      with mock.patch.object(call_variants, "get_dataset") as mock_get_ds:
        with mock.patch.object(
            tf.distribute.MirroredStrategy,
            "experimental_distribute_dataset",
            return_value=[],
        ):
          call_variants.call_variants(
              examples_filename=calling_testdata_path,
              checkpoint_path=saved_model_dir,
              output_file=output_tfrecord,
              writer_threads=1,
              kmp_blocktime="0",
              batch_size=4,
              include_debug_info=False,
              debugging_true_label_mode=False,
              activation_layers=[],
              allow_empty_examples=True,
          )
          mock_get_ds.assert_called_once()
          _, kwargs = mock_get_ds.call_args
          self.assertTrue(kwargs.get("skip_preprocessing"))

  def test_get_dataset_empty_task_preserves_structure(self):
    """Verifies get_dataset returns matching 5-tuple spec when task has no files."""
    calling_testdata_path = testdata.GOLDEN_CALLING_EXAMPLES
    example_shape = dv_utils.get_shape_from_examples_path(calling_testdata_path)
    with flagsaver.flagsaver(num_tasks=2, task_id=0):
      non_empty_ds = call_variants.get_dataset(
          path=calling_testdata_path,
          example_shape=example_shape,
          channel_indices=[],
          global_batch_size=4,
          include_debug_info=False,
          debugging_true_label_mode=False,
      )
    with flagsaver.flagsaver(num_tasks=2, task_id=1):
      empty_ds = call_variants.get_dataset(
          path=calling_testdata_path,
          example_shape=example_shape,
          channel_indices=[],
          global_batch_size=4,
          include_debug_info=False,
          debugging_true_label_mode=False,
      )
    self.assertIsInstance(empty_ds.element_spec, tuple)
    self.assertLen(empty_ds.element_spec, 5)
    self.assertEqual(empty_ds.element_spec, non_empty_ds.element_spec)
    self.assertEmpty(list(empty_ds))

  def test_call_variants_num_tasks_unsharded_output_raises(self):
    """Verifies num_tasks > 1 rejects unsharded output_file paths."""
    with flagsaver.flagsaver(num_tasks=2, task_id=0):
      with self.assertRaisesRegex(
          ValueError, "When num_tasks > 1, output_file must be a sharded"
      ):
        call_variants.call_variants(
            examples_filename=testdata.GOLDEN_CALLING_EXAMPLES,
            checkpoint_path="/unused/checkpoint",
            output_file=os.path.join(
                self.create_tempdir().full_path, "output.tfrecord.gz"
            ),
            writer_threads=1,
            kmp_blocktime="0",
            batch_size=4,
            include_debug_info=False,
            debugging_true_label_mode=False,
            activation_layers=[],
            allow_empty_examples=True,
        )

  def test_call_variants_sharded_empty_examples(self):
    """Verifies empty examples with num_tasks > 1 writes the task shard."""
    output_dir = self.create_tempdir().full_path
    output_spec = os.path.join(output_dir, "output@4.tfrecord.gz")
    with flagsaver.flagsaver(
        examples=testdata.GOLDEN_CALLING_EMPTY_EXAMPLES,
        checkpoint=os.path.join(self.create_tempdir("ckpt").full_path, "ckpt"),
        outfile=output_spec,
        allow_empty_examples=True,
        num_tasks=4,
        task_id=1,
    ):
      call_variants.main()

    output_files = tf.io.gfile.listdir(output_dir)
    self.assertEqual(output_files, ["output-00001-of-00004.tfrecord.gz"])
    records = list(
        tfrecord.read_tfrecords(
            os.path.join(output_dir, output_files[0]),
            proto=deepvariant_pb2.CallVariantsOutput,
            compression_type="GZIP",
        )
    )
    self.assertEmpty(records)

  def test_call_variants_sharded_tasks_end2end(self):
    """Verifies parallel task sharding across multiple shards and empty tasks."""
    sharded_testdata_path = testdata.GOLDEN_CALLING_EXAMPLES_SHARDED
    example_info_json_path = dv_utils.get_example_info_json_filename(
        sharded_testdata_path, 0
    )
    input_checkpoint_dir = os.path.join(
        self.create_tempdir("input").full_path, "saved_model"
    )
    tf.io.gfile.makedirs(input_checkpoint_dir)
    tf.io.gfile.copy(
        example_info_json_path,
        os.path.join(input_checkpoint_dir, "model.example_info.json"),
        overwrite=True,
    )
    input_shape = dv_utils.get_shape_from_examples_path(sharded_testdata_path)
    config = ml_collections.ConfigDict({"model_type": "inception_v3"})
    model = keras_modeling.get_model(config)(
        input_shape, weights=None, init_backbone_with_imagenet=False
    )
    model.save(input_checkpoint_dir)

    output_dir = self.create_tempdir("sharded_out").full_path
    output_spec = os.path.join(output_dir, "output@2.tfrecord.gz")
    for task_id in (0, 1):
      with flagsaver.flagsaver(
          batch_size=4,
          include_debug_info=False,
          outfile=output_spec,
          examples=sharded_testdata_path,
          checkpoint=input_checkpoint_dir,
          num_tasks=2,
          task_id=task_id,
      ):
        call_variants.main()

    output_files = sorted(tf.io.gfile.listdir(output_dir))
    self.assertEqual(
        output_files,
        [
            "output-00000-of-00002.tfrecord.gz",
            "output-00001-of-00002.tfrecord.gz",
        ],
    )
    total_outputs = []
    for filename in output_files:
      shard_outputs = list(
          tfrecord.read_tfrecords(
              os.path.join(output_dir, filename),
              proto=deepvariant_pb2.CallVariantsOutput,
              compression_type="GZIP",
          )
      )
      self.assertNotEmpty(shard_outputs)
      total_outputs.extend(shard_outputs)

    expected_num_examples = len(
        list(
            tf.data.Dataset.list_files(
                sharded_file_utils.normalize_to_sharded_file_pattern(
                    sharded_testdata_path
                ),
                shuffle=False,
            ).interleave(
                lambda f: tf.data.TFRecordDataset(f, compression_type="GZIP"),
                num_parallel_calls=tf.data.AUTOTUNE,
            )
        )
    )
    self.assertLen(total_outputs, expected_num_examples)

    # Also verify a task assigned zero files when num_tasks > len(all_files).
    sparse_output_dir = self.create_tempdir("sparse_out").full_path
    sparse_output_spec = os.path.join(sparse_output_dir, "output@2.tfrecord.gz")
    with flagsaver.flagsaver(
        batch_size=4,
        include_debug_info=False,
        outfile=sparse_output_spec,
        examples=testdata.GOLDEN_CALLING_EXAMPLES,
        checkpoint=input_checkpoint_dir,
        num_tasks=2,
        task_id=1,
    ):
      call_variants.main()

    sparse_files = tf.io.gfile.listdir(sparse_output_dir)
    self.assertEqual(sparse_files, ["output-00001-of-00002.tfrecord.gz"])
    self.assertEmpty(
        list(
            tfrecord.read_tfrecords(
                os.path.join(sparse_output_dir, sparse_files[0]),
                proto=deepvariant_pb2.CallVariantsOutput,
                compression_type="GZIP",
            )
        )
    )

  @parameterized.named_parameters(
      dict(
          testcase_name="ckpt_multi_replica",
          saved_model=False,
          single_replica=False,
      ),
      dict(
          testcase_name="saved_model_single_replica",
          saved_model=True,
          single_replica=True,
      ),
      dict(
          testcase_name="saved_model_multi_replica",
          saved_model=True,
          single_replica=False,
      ),
  )
  @flagsaver.flagsaver
  def test_call_variants_active_row_skipping_parity(
      self, saved_model, single_replica
  ):
    """Verifies end-to-end parity between active-row skipping and full inference."""
    calling_testdata_path = testdata.GOLDEN_CALLING_EXAMPLES
    example_info_json_path = dv_utils.get_example_info_json_filename(
        calling_testdata_path, None
    )
    input_ckpt_dir = os.path.join(self.create_tempdir("input"), "ckpt")
    tf.io.gfile.makedirs(input_ckpt_dir)
    input_shape = dv_utils.get_shape_from_examples_path(calling_testdata_path)
    model = keras_modeling.inceptionv3(
        input_shape, weights=None, init_backbone_with_imagenet=False
    )
    if saved_model:
      ckpt_prefix = input_ckpt_dir
      model.save(ckpt_prefix)
    else:
      ckpt_prefix = os.path.join(input_ckpt_dir, "model.ckpt")
      model.save_weights(ckpt_prefix)
    tf.io.gfile.copy(
        example_info_json_path,
        os.path.join(input_ckpt_dir, "model.example_info.json"),
        overwrite=True,
    )

    def _run_calling(enable_skip):
      out_dir = self.create_tempdir()
      out_tfrecord = os.path.join(out_dir, "output.tfrecord.gz")
      FLAGS.batch_size = 4
      FLAGS.include_debug_info = False
      FLAGS.debugging_true_label_mode = False
      FLAGS.enable_active_row_skipping = enable_skip
      FLAGS.outfile = out_tfrecord
      FLAGS.examples = calling_testdata_path
      FLAGS.checkpoint = ckpt_prefix
      FLAGS.writer_threads = 1
      orig_mirrored_strategy = tf.distribute.MirroredStrategy
      devices = ["/CPU:0"] if single_replica else ["/CPU:0", "/CPU:1"]
      with (
          # call_variants only uses MirroredStrategy when a GPU is found.
          mock.patch.object(
              tf.config, "list_physical_devices", return_value=["fake_gpu"]
          ),
          mock.patch.object(
              tf.distribute,
              "MirroredStrategy",
              autospec=True,
              side_effect=lambda: orig_mirrored_strategy(devices=devices),
          ),
          self.assertLogs(level="INFO") as log,
      ):
        call_variants.main()
      logged_skip = any(
          "Enabling 3-stage active-row skipping" in msg for msg in log.output
      )
      self.assertEqual(logged_skip, enable_skip)
      sharded_files = tf.io.gfile.listdir(out_dir)
      self.assertLen(sharded_files, 1)
      records = list(
          tfrecord.read_tfrecords(
              os.path.join(out_dir, sharded_files[0]),
              proto=deepvariant_pb2.CallVariantsOutput,
              compression_type="GZIP",
          )
      )
      by_key = {}
      for r in records:
        key = (
            r.variant.reference_name,
            r.variant.start,
            r.variant.end,
            tuple(r.variant.alternate_bases),
            tuple(r.alt_allele_indices.indices),
        )
        by_key[key] = list(r.genotype_probabilities)
      return by_key

    baseline_gls = _run_calling(enable_skip=False)
    skipped_gls = _run_calling(enable_skip=True)
    self.assertNotEmpty(baseline_gls)
    self.assertEqual(set(baseline_gls.keys()), set(skipped_gls.keys()))
    for key, expected_probs in baseline_gls.items():
      self.assertSequenceAlmostEqual(skipped_gls[key], expected_probs, places=5)

  @flagsaver.flagsaver
  def test_active_row_skipping_fallbacks_and_tail_buckets(self):
    """Covers SavedModel/skip warning fallbacks and tail-batch padding/eager paths."""
    self.addCleanup(tf.keras.backend.clear_session)
    calling_testdata_path = testdata.GOLDEN_CALLING_EXAMPLES
    example_info_json_path = dv_utils.get_example_info_json_filename(
        calling_testdata_path, None
    )
    input_shape = dv_utils.get_shape_from_examples_path(calling_testdata_path)
    saved_dir = os.path.join(self.create_tempdir("saved"), "ckpt")
    tf.io.gfile.makedirs(saved_dir)
    model = keras_modeling.inceptionv3(
        input_shape, weights=None, init_backbone_with_imagenet=False
    )
    model.save(saved_dir)
    tf.io.gfile.copy(
        example_info_json_path,
        os.path.join(saved_dir, "model.example_info.json"),
        overwrite=True,
    )

    # 1. SavedModel parity check failure logs warning and falls back cleanly.
    FLAGS.enable_active_row_skipping = True
    FLAGS.examples = calling_testdata_path
    FLAGS.checkpoint = saved_dir
    FLAGS.batch_size = 4
    FLAGS.outfile = os.path.join(
        self.create_tempdir(), "out_parity.tfrecord.gz"
    )
    with (
        mock.patch.object(call_variants.np, "allclose", return_value=False),
        self.assertLogs(level="WARNING") as warn_logs,
    ):
      call_variants.main()
    self.assertTrue(
        any("SavedModel parity check failed" in m for m in warn_logs.output)
    )
    self.assertTrue(
        any(
            "Disabling active-row skipping: model or input shape" in m
            for m in warn_logs.output
        )
    )

    # 2. Exception during SavedModel inspection logs warning and falls back.
    with (
        mock.patch.object(
            tf.train, "load_checkpoint", side_effect=RuntimeError("bad ckpt")
        ),
        self.assertLogs(level="WARNING") as warn_logs,
    ):
      loaded, _ = call_variants.load_model_and_check_shape(
          checkpoint_path=saved_dir,
          examples_filename=calling_testdata_path,
          first_example=None,
          use_saved_model=True,
      )
    self.assertIsNotNone(loaded)
    self.assertTrue(
        any(
            "Falling back to tf.saved_model.load" in m for m in warn_logs.output
        )
    )

    # 3. Exception during build_active_row_skip_fns logs warning and falls back,
    #    and 5-example synthetic TFRecords exercise tail-batch paths.
    ckpt_dir = self.create_tempdir("ckpt_weights")
    ckpt_prefix = os.path.join(ckpt_dir, "model.ckpt")
    model.save_weights(ckpt_prefix)
    tf.io.gfile.copy(
        example_info_json_path,
        os.path.join(ckpt_dir, "model.example_info.json"),
        overwrite=True,
    )
    FLAGS.checkpoint = ckpt_prefix
    FLAGS.outfile = os.path.join(self.create_tempdir(), "out_err.tfrecord.gz")
    with (
        mock.patch.object(
            keras_modeling,
            "build_active_row_skip_fns",
            side_effect=ValueError("broken skip"),
        ),
        self.assertLogs(level="WARNING") as warn_logs,
    ):
      call_variants.main()
    self.assertTrue(
        any(
            "Disabling active-row skipping: broken skip" in m
            for m in warn_logs.output
        )
    )

    # Build two 5-example TFRecords with active rows [70, 70, 70, 70, 10]
    # (pads tail 49 -> 81) and [10, 10, 10, 10, 70] (runs eager tail on 81).
    template_ex = next(
        tfrecord.read_tfrecords(calling_testdata_path, proto=tf.train.Example)
    )
    h, w, c = input_shape
    FLAGS.batch_size = 2  # global_batch_size=4 across 2 virtual CPU replicas
    FLAGS.writer_threads = 1
    for active_rows_seq in ([70, 70, 70, 70, 10], [10, 10, 10, 10, 70]):
      ex_dir = self.create_tempdir()
      out_dir = self.create_tempdir()
      ex_path = os.path.join(ex_dir, "examples.tfrecord.gz")
      tf.io.gfile.copy(
          example_info_json_path,
          ex_path + ".example_info.json",
          overwrite=True,
      )
      examples = []
      for idx, r_act in enumerate(active_rows_seq):
        ex = tf.train.Example()
        ex.CopyFrom(template_ex)
        raw_bytes = bytes([idx + 1]) * (r_act * w * c) + bytes(
            (h - r_act) * w * c
        )
        ex.features.feature["image/encoded"].bytes_list.value[:] = [raw_bytes]
        examples.append(ex)
      tfrecord.write_tfrecords(examples, ex_path, compression_type="GZIP")
      FLAGS.examples = ex_path
      FLAGS.outfile = os.path.join(out_dir, "out.tfrecord.gz")
      with mock.patch.object(
          tf.config, "list_physical_devices", return_value=["fake_gpu"]
      ):
        call_variants.main()
      sharded_files = tf.io.gfile.listdir(out_dir)
      self.assertLen(sharded_files, 1)
      records = list(
          tfrecord.read_tfrecords(
              os.path.join(out_dir, sharded_files[0]),
              proto=deepvariant_pb2.CallVariantsOutput,
              compression_type="GZIP",
          )
      )
      self.assertLen(records, 5)


if __name__ == "__main__":
  absltest.main()
