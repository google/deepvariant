# Copyright 2017 Google LLC.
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

from absl.testing import absltest
from absl.testing import parameterized
import tensorflow as tf

from deepvariant import data_providers
from deepvariant import dv_config
from deepvariant import dv_constants
from deepvariant import dv_utils
from deepvariant import testdata
from deepvariant.protos import deepvariant_pb2
from third_party.nucleus.io import tfrecord


def setUpModule():
  testdata.init()


# Return a DeepVariantInput attached to the golden training data.
def get_golden_dataset(
    config=dv_config.get_config('exome+test'),
    mode='train',
):
  return iter(
      data_providers.input_fn(
          path=testdata.GOLDEN_TRAINING_EXAMPLES,
          config=config,
          mode=mode,
      )
  )


class ParseExampleTest(parameterized.TestCase):

  @parameterized.parameters(
      dict(
          mode='train',
      ),
      dict(
          mode='tune',
      ),
      dict(
          mode='predict',
          expected_keys={
              'image',
              'sample_weight',
              'variant/encoded',
              'alt_allele_indices/encoded',
          },
      ),
      dict(
          mode='debug',
          expected_keys={
              'image',
              'label',
              'locus',
              'variant_type',
              'sample_weight',
              'variant/encoded',
              'alt_allele_indices/encoded',
              'sequencing_type',
          },
      ),
  )
  def test_parse_example(self, mode, expected_keys=None):
    path = testdata.GOLDEN_TRAINING_EXAMPLES
    ds = tf.data.TFRecordDataset(path, compression_type='GZIP')
    item = ds.take(1).get_single_element()
    input_shape = dv_utils.get_shape_from_examples_path(path)
    config = dv_config.get_config('exome')
    parse_example = data_providers.create_parse_example_fn(
        config,
        mode,
        input_shape,
    )
    output = parse_example(item)
    self.assertIsInstance(output, dict if expected_keys else tuple)
    if expected_keys:
      self.assertSetEqual(set(output.keys()), expected_keys)

  def test_parse_example_batch(self):
    path = testdata.GOLDEN_TRAINING_EXAMPLES
    ds = tf.data.TFRecordDataset(path, compression_type='GZIP')
    items = list(ds.take(4).as_numpy_iterator())
    input_shape = dv_utils.get_shape_from_examples_path(path)
    config = dv_config.get_config('exome')

    parse_batch = data_providers.create_parse_example_fn(
        config,
        mode='train',
        input_shape=input_shape,
    )

    batch_tensor = tf.constant(items)
    batch_outputs = parse_batch(batch_tensor)

    # batch_outputs is tuple: (image, label, sample_weight, variant_type)
    self.assertEqual(batch_outputs[0].shape[0], 4)
    self.assertEqual(batch_outputs[1].shape[0], 4)
    self.assertEqual(batch_outputs[2].shape[0], 4)
    self.assertEqual(batch_outputs[3].shape[0], 4)
    self.assertEqual(batch_outputs[0].shape[1:], input_shape)

  def test_parse_example_batch_flattened_int32(self):
    config = dv_config.get_config('exome+test')
    ds = tf.data.TFRecordDataset(
        testdata.GOLDEN_TRAINING_EXAMPLES, compression_type='GZIP'
    )
    items = [item.numpy() for item in ds.take(4)]
    ex = tf.train.Example()
    ex.ParseFromString(items[0])
    raw_bytes = ex.features.feature['image/encoded'].bytes_list.value[0]
    self.assertEqual(len(raw_bytes) % 4, 0)
    input_shape = (100, len(raw_bytes) // (100 * 7), 7)

    parse_flat = data_providers.create_parse_example_fn(
        config=config,
        mode='train',
        input_shape=input_shape,
        flatten_images=True,
    )
    parse_4d = data_providers.create_parse_example_fn(
        config=config,
        mode='train',
        input_shape=input_shape,
        flatten_images=False,
    )

    batch_tensor = tf.constant(items)
    flat_img, flat_lbl, flat_sw, flat_vt = parse_flat(batch_tensor)
    img_4d, lbl_4d, sw_4d, vt_4d = parse_4d(batch_tensor)

    self.assertEqual(flat_img.dtype, tf.int32)
    self.assertEqual(flat_img.shape, (4 * (len(raw_bytes) // 4),))
    shifts = tf.constant([0, 8, 16, 24], dtype=tf.int32)
    unpacked = tf.bitwise.bitwise_and(
        tf.bitwise.right_shift(tf.expand_dims(flat_img, -1), shifts),
        0xFF,
    )
    unpacked_u8 = tf.cast(tf.reshape(unpacked, (4, *input_shape)), tf.uint8)
    self.assertTrue(tf.reduce_all(tf.equal(unpacked_u8, img_4d)).numpy())
    self.assertTrue(tf.reduce_all(tf.equal(flat_lbl, lbl_4d)).numpy())
    self.assertTrue(tf.reduce_all(tf.equal(flat_sw, sw_4d)).numpy())
    self.assertTrue(tf.reduce_all(tf.equal(flat_vt, vt_4d)).numpy())

  def test_input_fn_tfrecord_flatten_images_on_tpu_strategy(self):
    config = dv_config.get_config('exome+test')
    config.batch_size = 4
    config.flatten_images = True
    config.shuffle_buffer_elements = 0

    class FakeTPUStrategy(tf.distribute.TPUStrategy):

      def __init__(self):
        pass

      def distribute_datasets_from_function(self, dataset_fn, options=None):
        ctx = tf.distribute.InputContext(
            num_input_pipelines=1,
            input_pipeline_id=0,
            num_replicas_in_sync=1,
        )
        return dataset_fn(ctx)

    ds_flat = data_providers.input_fn(
        path=testdata.GOLDEN_TRAINING_EXAMPLES,
        config=config,
        mode='train',
        strategy=FakeTPUStrategy(),
    )
    flat_img, flat_lbl, flat_sw, flat_vt = next(iter(ds_flat))
    self.assertEqual(flat_img.dtype, tf.int32)
    self.assertEqual(flat_img.shape, (4 * ((100 * 221 * 7) // 4),))
    self.assertEqual(flat_lbl.shape, (4, 1))
    self.assertEqual(flat_sw.shape, (4,))
    self.assertEqual(flat_vt.shape, (4,))

  @parameterized.parameters(
      dict(mode='train', expect_shuffle=True),
      dict(mode='tune', expect_shuffle=False),
  )
  def test_input_fn_shuffles_only_train(self, mode, expect_shuffle):
    config = dv_config.get_config('exome+test')
    config.shuffle_buffer_elements = 10
    with mock.patch.object(
        tf.data.Dataset,
        'shuffle',
        autospec=True,
        side_effect=tf.data.Dataset.shuffle,
    ) as mock_shuffle:
      data_providers.input_fn(
          path=testdata.GOLDEN_TRAINING_EXAMPLES, config=config, mode=mode
      )
    self.assertEqual(mock_shuffle.called, expect_shuffle)


class ClassWeightsTest(absltest.TestCase):

  def test_parse_example(self):
    config = dv_config.get_config('exome+test')
    config.batch_size = 128
    config.class_weights = '1,1,10'
    batch = next(get_golden_dataset(config=config, mode='train'))
    _, _, sample_weights, _ = batch
    # Test for sample weights greater than 1
    self.assertGreater(
        tf.reduce_sum(tf.cast(sample_weights > 1, tf.float32)), 0
    )

  def test_indel_class_weights(self):
    config = dv_config.get_config('exome+test')
    config.batch_size = 128
    config.class_weights = '1,1,2'
    config.indel_class_weights = '1,5,20'
    batch = next(get_golden_dataset(config=config, mode='train'))
    _, labels, sample_weights, variant_types = batch
    labels_np = tf.squeeze(labels).numpy()
    weights_np = sample_weights.numpy()
    vtypes_np = variant_types.numpy()
    snp_weights = [1.0, 1.0, 2.0]
    indel_weights = [1.0, 5.0, 20.0]
    vtype_indel = deepvariant_pb2.SampleOptions.VARIANT_TYPE_INDEL
    vtype_snp = deepvariant_pb2.SampleOptions.VARIANT_TYPE_SNP
    self.assertIn(vtype_indel, vtypes_np)
    self.assertIn(vtype_snp, vtypes_np)
    for label, weight, vtype in zip(labels_np, weights_np, vtypes_np):
      expected = (
          indel_weights[label] if vtype == vtype_indel else snp_weights[label]
      )
      self.assertAlmostEqual(float(weight), expected, places=3)


class CreateExamplesTest(absltest.TestCase):

  def setUp(self):
    super().setUp()
    self.config = dv_config.get_config('exome+test')

  def test_invalid_mode(self):
    with self.assertRaisesRegex(ValueError, 'Mode must be set to'):
      _ = data_providers.input_fn(
          path=testdata.GOLDEN_TRAINING_EXAMPLES,
          config=self.config,
          mode='invalid_mode',
      )

  def test_create_input_dataset(self):
    ds = data_providers.input_fn(
        path=testdata.GOLDEN_TRAINING_EXAMPLES,
        config=self.config,
        mode='train',
    )
    item = ds.take(1).get_single_element()
    self.assertIsInstance(item, tuple)

  def test_create_input_dataset_batch_parsing(self):
    config = dv_config.get_config('exome+test')
    config.batch_size = 4
    config.parse_batch_size = 4
    config.block_length = 4
    ds = data_providers.input_fn(
        path=testdata.GOLDEN_TRAINING_EXAMPLES,
        config=config,
        mode='train',
    )
    item = ds.take(1).get_single_element()
    self.assertIsInstance(item, tuple)
    self.assertEqual(item[0].shape[0], 4)


class DataProviderTest(parameterized.TestCase):

  def test_expected_number_of_loci(self):
    batch = get_golden_dataset(
        config=dv_config.get_config('exome'),
        mode='debug',
    ).get_next()
    loci = set(batch['locus'].numpy())

    expected_loci = {
        example.features.feature['locus'].bytes_list.value[0]
        for example in tfrecord.read_tfrecords(
            testdata.GOLDEN_TRAINING_EXAMPLES, compression_type='GZIP'
        )
    }
    self.assertSetEqual(loci, expected_loci)

  @parameterized.parameters(['train', 'tune', 'predict', 'debug'])
  def test_mode_and_dims(self, mode):
    config = dv_config.get_config('exome+test')
    ds = get_golden_dataset(mode=mode)

    # Check that the batch size matches our config
    if mode in ['train', 'tune']:
      images, labels, sample_weights, _ = ds.get_next()
    else:
      examples = ds.get_next()
      images, labels, sample_weights = (
          examples['image'],
          examples.get('label', None),
          examples['sample_weight'],
      )
    self.assertEqual(config.batch_size, images.shape[0])
    self.assertEqual(config.batch_size, sample_weights.shape[0])

    if labels is not None:
      self.assertEqual(config.batch_size, labels.shape[0])
      # Check that our labels don't exceed num classes
      self.assertLess(tf.reduce_max(labels), dv_constants.NUM_CLASSES)


class ReadDatasetConfigTest(parameterized.TestCase):

  def setUp(self):
    super().setUp()
    self.test_dir = self.create_tempdir().full_path

  def test_read_dataset_config_with_json(self):

    counts_json = os.path.join(self.test_dir, 'example_counts.json')
    with tf.io.gfile.GFile(counts_json, 'w') as f:
      f.write('{"train": 100, "eval": 50}')

    train_config, tune_config = data_providers.read_nf_dataset_config(
        self.test_dir
    )
    self.assertEqual(train_config.num_examples, 100)
    self.assertEqual(tune_config.num_examples, 50)

  def test_read_dataset_config_with_multiple_jsons(self):
    dir1 = os.path.join(self.test_dir, 'dir1')
    dir2 = os.path.join(self.test_dir, 'dir2')
    tf.io.gfile.makedirs(dir1)
    tf.io.gfile.makedirs(dir2)
    with tf.io.gfile.GFile(os.path.join(dir1, 'example_counts.json'), 'w') as f:
      f.write('{"train": 100, "eval": 50}')
    with tf.io.gfile.GFile(os.path.join(dir2, 'example_counts.json'), 'w') as f:
      f.write('{"train": 200, "eval": 75}')

    train_config, tune_config = data_providers.read_nf_dataset_config(
        f'{dir1},{dir2}'
    )
    self.assertEqual(train_config.num_examples, 300)
    self.assertEqual(tune_config.num_examples, 125)
    self.assertIn(
        os.path.join(dir1, 'train', '*.tfrecord.gz'), train_config.tfrecord_path
    )
    self.assertIn(
        os.path.join(dir2, 'train', '*.tfrecord.gz'), train_config.tfrecord_path
    )

  def test_read_dataset_config_with_dict_schema_json(self):
    dir1 = os.path.join(self.test_dir, 'dict_dir1')
    dir2 = os.path.join(self.test_dir, 'dict_dir2')
    tf.io.gfile.makedirs(dir1)
    tf.io.gfile.makedirs(dir2)
    with tf.io.gfile.GFile(os.path.join(dir1, 'example_counts.json'), 'w') as f:
      f.write(
          '{"train": {"count": 100, "label_0": 90}, "eval": {"count": 50,'
          ' "label_0": 45}, "total": {"count": 150}}'
      )
    with tf.io.gfile.GFile(os.path.join(dir2, 'example_counts.json'), 'w') as f:
      f.write(
          '{"train": 200, "eval": 75, "total": 275, "samples": {"s1":'
          ' {"train": 200}}}'
      )

    train_config, tune_config = data_providers.read_nf_dataset_config(
        f'{dir1},{dir2}'
    )
    self.assertEqual(train_config.num_examples, 300)
    self.assertEqual(tune_config.num_examples, 125)

  def test_read_dataset_config_backward_compatibility(self):
    config_pbtxt = os.path.join(self.test_dir, 'dataset_config.pbtxt')
    with tf.io.gfile.GFile(config_pbtxt, 'w') as f:
      f.write("""
name: "test_dataset"
tfrecord_path: "/path/to/tfrecord"
num_examples: 200
""")

    config = data_providers.read_dataset_config(config_pbtxt)
    self.assertEqual(config.num_examples, 200)

  def test_read_dataset_config_missing_num_examples_and_json_raises(self):
    config_pbtxt = os.path.join(self.test_dir, 'dataset_config.pbtxt')
    with tf.io.gfile.GFile(config_pbtxt, 'w') as f:
      f.write("""
name: "test_dataset"
tfrecord_path: "/path/to/tfrecord"
""")

    with self.assertRaisesRegex(ValueError, 'does not have a num_examples'):
      data_providers.read_dataset_config(config_pbtxt)


if __name__ == '__main__':
  absltest.main()
