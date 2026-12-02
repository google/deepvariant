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
"""Data providers for deepvariant images.

tf.data.Dataset and data providers for standard DeepVariant datasets for
training and evaluating germline calling accuracy.
"""

import itertools
import json
import math
import os
from typing import Any, Callable, Dict, List, Optional, Tuple, Union

from absl import logging
from google.protobuf import text_format
import ml_collections
import tensorflow as tf

from deepvariant import dv_utils
from deepvariant.protos import deepvariant_pb2
from third_party.nucleus.io import sharded_file_utils


_PROTO_FEATURES = {
    'locus': tf.io.FixedLenFeature((), tf.string),
    'variant/encoded': tf.io.FixedLenFeature((), tf.string),
    'variant_type': tf.io.FixedLenFeature((), tf.int64),
    'alt_allele_indices/encoded': tf.io.FixedLenFeature((), tf.string),
    'image/encoded': tf.io.FixedLenFeature((), tf.string),
    'sequencing_type': tf.io.FixedLenFeature((), tf.int64, default_value=0),
    'label': tf.io.FixedLenFeature((1), tf.int64),
}


def _select_features(proto_features, features):
  return {x: y for x, y in proto_features.items() if x in features}


def create_parse_example_fn(
    config: ml_collections.ConfigDict,
    mode: str,
    input_shape: Tuple[int, int, int],
    flatten_images: bool = False,
) -> Callable[
    [tf.Tensor],
    Union[
        Dict[str, tf.Tensor],
        Tuple[
            Union[tf.Tensor, Dict[str, tf.Tensor]],
            tf.Tensor,
            tf.Tensor,
            tf.Tensor,
        ],
        Tuple[
            Union[tf.Tensor, Dict[str, tf.Tensor]],
            tf.Tensor,
            tf.Tensor,
            tf.Tensor,
            tf.Tensor,
        ],
    ],
]:
  """Generates a function for parsing tf.train.Examples with parse_example.

  If mode=debug, all fields are returned including the label.

  Args:
    config: A DeepVariant configuration.
    mode: One of 'train', 'tune', 'predict' or 'debug'.
    input_shape: The shape of the input image.
    flatten_images: Whether to flatten images into 1D int32 tensors (when
      flat_image_size is divisible by 4 and static_batch_size is known) or 2D
      (batch, H * W * C) uint8 tensors to avoid host-side XLA channel padding
      and transposition before TPU H2D transfers.

  Returns:
    Callable that returns dicts or tuples of DeepVariant tf.Examples.
  """
  if mode == 'debug':
    # Load all features in debug mode.
    proto_features = dict(_PROTO_FEATURES)
  elif mode == 'predict':
    proto_features = _select_features(
        _PROTO_FEATURES,
        ['image/encoded', 'variant/encoded', 'alt_allele_indices/encoded'],
    )
  elif mode in ['train', 'tune']:
    features_to_select = [
        'image/encoded',
        'label',
        'variant_type',
    ]
    if config.exclude_fallback_labeled:
      features_to_select.append('variant/encoded')
    proto_features = _select_features(
        _PROTO_FEATURES,
        features_to_select,
    )
  else:
    raise ValueError(
        'Mode must be set to one of train, tune, predict, or debug'
    )

  if config.denovo_enabled:
    proto_features['denovo_label'] = tf.io.FixedLenFeature((1), tf.int64)

  # class_weights is a comma-delimited string of weights for each class.
  # e.g. 1,1,10 or 1,1,1
  class_weights = None
  if config.class_weights:
    class_weights = tf.constant(
        list(map(float, config.class_weights.split(','))), dtype=tf.float16
    )
  # indel_class_weights is specified the same way as class_weights and, if
  # specified, overrides class_weights for indel examples
  # (variant_type == VARIANT_TYPE_INDEL).
  indel_class_weights = None
  if config.indel_class_weights:
    indel_class_weights = tf.constant(
        list(map(float, config.indel_class_weights.split(','))),
        dtype=tf.float16,
    )

  def parse_example(
      example: tf.Tensor,
  ) -> Union[
      Dict[str, tf.Tensor],
      Tuple[
          Union[tf.Tensor, Dict[str, tf.Tensor]],
          tf.Tensor,
          tf.Tensor,
          tf.Tensor,
      ],
      Tuple[
          Union[tf.Tensor, Dict[str, tf.Tensor]],
          tf.Tensor,
          tf.Tensor,
          tf.Tensor,
          tf.Tensor,
      ],
  ]:
    """Parses a batch of serialized tf.Examples using tf.io.parse_example."""
    if example.shape.rank == 0:
      example = tf.expand_dims(example, 0)
    result = tf.io.parse_example(serialized=example, features=proto_features)

    static_batch_size = example.shape[0]
    batch_dim = -1 if static_batch_size is None else static_batch_size
    flat_image_size = math.prod(input_shape)
    if (
        flatten_images
        and flat_image_size % 4 == 0
        and static_batch_size is not None
    ):
      image = tf.io.decode_raw(result['image/encoded'], tf.int32)
      result['image'] = tf.reshape(
          image, (static_batch_size * (flat_image_size // 4),)
      )
    elif flatten_images:
      image = tf.io.decode_raw(result['image/encoded'], tf.uint8)
      result['image'] = tf.reshape(image, (batch_dim, flat_image_size))
    else:
      image = tf.io.decode_raw(result['image/encoded'], tf.uint8)
      result['image'] = tf.reshape(image, (batch_dim, *input_shape))
    batch_size = (
        static_batch_size
        if static_batch_size is not None
        else tf.shape(result['image'])[0]
    )

    # Image preprocessing and one-hot labeling takes place on accelerators to
    # reduce memory usage and speed up training. Do not move those ops here.

    if 'label' in result and (
        class_weights is not None or indel_class_weights is not None
    ):
      if class_weights is not None:
        standard_weights = tf.squeeze(
            tf.gather(class_weights, result['label']), axis=-1
        )
      else:
        standard_weights = tf.fill(
            [batch_size], tf.constant(1, dtype=tf.float16)
        )
      if indel_class_weights is not None and 'variant_type' in result:
        indel_weights = tf.squeeze(
            tf.gather(indel_class_weights, result['label']), axis=-1
        )
        is_indel = tf.equal(
            result['variant_type'],
            deepvariant_pb2.SampleOptions.VARIANT_TYPE_INDEL,
        )
        standard_weights = tf.where(is_indel, indel_weights, standard_weights)
      if config.denovo_enabled:
        denovo_weights = tf.fill(
            [batch_size], tf.constant(config.denovo_weight, dtype=tf.float16)
        )
        is_denovo = tf.equal(result['denovo_label'][:, 0], 1)
        result['sample_weight'] = tf.where(
            is_denovo, denovo_weights, standard_weights
        )
      else:
        result['sample_weight'] = standard_weights
    elif config.denovo_enabled:
      denovo_weights = tf.fill(
          [batch_size], tf.constant(config.denovo_weight, dtype=tf.float16)
      )
      standard_weights = tf.fill([batch_size], tf.constant(1, dtype=tf.float16))
      is_denovo = tf.equal(result['denovo_label'][:, 0], 1)
      result['sample_weight'] = tf.where(
          is_denovo, denovo_weights, standard_weights
      )
    else:
      result['sample_weight'] = tf.fill(
          [batch_size], tf.constant(1, dtype=tf.int8)
      )

    if 'label' in result:
      result['label'] = tf.cast(result['label'], dtype=tf.int8)
    image_or_inputs = result['image']

    if mode in ['train', 'tune']:
      result['variant_type'] = tf.cast(result['variant_type'], dtype=tf.int8)
      if config.exclude_fallback_labeled:
        # Detect FALLBACK_LABELED by checking if the literal string appears
        # in the serialized Variant proto bytes. This is a pure TF op.
        variant_encoded = result['variant/encoded']
        original_len = tf.strings.length(variant_encoded)
        replaced_len = tf.strings.length(
            tf.strings.regex_replace(variant_encoded, 'FALLBACK_LABELED', '')
        )
        is_fallback = tf.not_equal(original_len, replaced_len)
        return (
            image_or_inputs,
            result['label'],
            result['sample_weight'],
            result['variant_type'],
            is_fallback,
        )
      return (
          image_or_inputs,
          result['label'],
          result['sample_weight'],
          result['variant_type'],
      )
    else:
      del result['image/encoded']
      return result

  return parse_example


def input_fn(
    path: str,
    config: ml_collections.ConfigDict,
    mode: str = 'train',
    strategy: tf.distribute.Strategy = tf.distribute.get_strategy(),
) -> tf.data.Dataset:
  """tf.data.Dataset loading function.

  If mode == 'train' or 'tune', the output will be a tuple of
  (image, labels, weights).

  If mode == 'predict' or mode == 'debug', output will be a dictionary
  containing additional variant information.

  Args:
    path: the input filename for a tfrecord[.gz] file containing examples. Can
      contain sharding designators.
    config: A configuration file.
    mode: One of ['train', 'tune', 'predict', 'debug']. If in train/tune, a
      tuple is returned. If predict is used, fields required for inference are
      returned. If debug is used, all proto fields including label are returned.
    strategy: A tf.distribute.Strategy.

  Returns:
    tf.data.Dataset
  """

  if mode not in ['train', 'tune', 'predict', 'debug']:
    raise ValueError(
        'Mode must be set to one of train, tune, predict, or debug'
    )
  is_train_or_tune = mode in ['train', 'tune']
  # Shuffle examples only for training. Tune metrics are sums over the tune
  # set, so order does not matter, and train.py makes a new tune iterator for
  # every tune, each with its own shuffle buffer in host memory.
  shuffle_examples = mode == 'train' and config.shuffle_buffer_elements

  # Get input shape from input path.
  # First, try finding example_info.json in the same directory as the input
  # path.
  config_dir = os.path.dirname(path.split(',')[0])
  example_info_json = os.path.join(config_dir, 'example_info.json')
  if tf.io.gfile.exists(example_info_json):
    logging.info('Reading example_info.json: %s', example_info_json)
    input_shape, _, _ = dv_utils.get_shape_and_channels_from_json(
        example_info_json
    )
  else:
    logging.info(
        'example_info.json does not exist in the directory of %s. Reading the'
        ' shape from the examples',
        path,
    )
    input_shape = dv_utils.get_shape_from_examples_path(path)

  file_list = [
      tf.io.gfile.glob(sharded_file_utils.normalize_to_sharded_file_pattern(x))
      for x in path.split(',')
  ]
  file_list = list(itertools.chain(*file_list))

  def load_dataset(filename: str) -> tf.data.Dataset:
    return tf.data.TFRecordDataset(
        filename,
        buffer_size=config.prefetch_buffer_bytes,
        compression_type='GZIP',
    )

  prefetch_size = (
      config.get('tune_prefetch_buffer_size', 8)
      if mode == 'tune'
      else config.get('prefetch_buffer_size', 16)
  )

  is_tpu_strategy = isinstance(strategy, tf.distribute.TPUStrategy)
  flatten_images = (
      is_tpu_strategy
      and config.get('flatten_images', False)
      and is_train_or_tune
      and not (is_train_or_tune and config.exclude_fallback_labeled)
  )
  if flatten_images:
    parse_example = create_parse_example_fn(
        config,
        mode,
        input_shape,
        flatten_images=True,
    )
    input_options = tf.distribute.InputOptions(
        experimental_fetch_to_device=True,
        experimental_per_replica_buffer_size=config.get(
            'per_replica_buffer_size', 8
        ),
    )

    def _tfrecord_dataset_fn(
        ctx: tf.distribute.InputContext,
    ) -> tf.data.Dataset:
      per_replica_bs = ctx.get_per_replica_batch_size(config.batch_size)
      if (
          ctx.num_input_pipelines > 1
          and len(file_list) >= ctx.num_input_pipelines
      ):
        worker_files = file_list[
            ctx.input_pipeline_id :: ctx.num_input_pipelines
        ]
      else:
        worker_files = list(file_list)
      if is_train_or_tune:
        worker_files = tf.random.shuffle(worker_files)
      worker_ds = tf.data.Dataset.from_tensor_slices(worker_files)
      worker_ds = worker_ds.interleave(
          load_dataset,
          cycle_length=config.input_read_threads,
          block_length=config.get('block_length', 64),
          num_parallel_calls=tf.data.AUTOTUNE,
          deterministic=False,
      )
      if mode != 'tune' or ctx.num_input_pipelines > 1:
        worker_ds = worker_ds.repeat()
      if shuffle_examples:
        worker_ds = worker_ds.shuffle(
            config.shuffle_buffer_elements, reshuffle_each_iteration=True
        )
      worker_ds = worker_ds.batch(
          batch_size=per_replica_bs,
          deterministic=False,
          drop_remainder=True,
          num_parallel_calls=tf.data.AUTOTUNE,
      )
      worker_ds = worker_ds.map(
          map_func=parse_example,
          num_parallel_calls=tf.data.AUTOTUNE,
          deterministic=False,
      )
      worker_ds = worker_ds.prefetch(prefetch_size)
      worker_options = tf.data.Options()
      return worker_ds.with_options(worker_options)

    return strategy.distribute_datasets_from_function(
        _tfrecord_dataset_fn, input_options
    )

  if is_train_or_tune:
    file_list = tf.random.shuffle(file_list)

  ds = tf.data.Dataset.from_tensor_slices(file_list)

  ds = ds.interleave(
      load_dataset,
      cycle_length=config.input_read_threads,
      block_length=config.get('block_length', 64),
      num_parallel_calls=tf.data.AUTOTUNE,
      deterministic=False,
  )

  if mode != 'tune':
    ds = ds.repeat()

  # Retrieve preprocess function
  parse_batch_size = config.get('parse_batch_size', 64)
  parse_example = create_parse_example_fn(
      config,
      mode,
      input_shape,
  )
  ds = ds.batch(parse_batch_size)
  ds = ds.map(
      map_func=parse_example,
      num_parallel_calls=tf.data.AUTOTUNE,
      deterministic=False,
  )
  ds = ds.unbatch()

  if is_train_or_tune and config.exclude_fallback_labeled:
    # Filter out examples where FALLBACK_LABELED is set.
    ds = ds.filter(
        lambda image, label, weight, vtype, is_fb: tf.logical_not(is_fb)
    )
    # Strip the is_fallback flag so downstream sees the original 4-tuple.
    ds = ds.map(
        lambda image, label, weight, vtype, is_fb: (
            image,
            label,
            weight,
            vtype,
        ),
    )

  if shuffle_examples:
    ds = ds.shuffle(
        config.shuffle_buffer_elements, reshuffle_each_iteration=True
    )

  ds = ds.batch(
      batch_size=config.batch_size,
      deterministic=False,
      drop_remainder=True,
  )

  ds = ds.prefetch(prefetch_size)

  options = tf.data.Options()
  options.experimental_slack = True
  ds = ds.with_options(options)

  # Distribute the dataset
  ds = strategy.experimental_distribute_dataset(ds)

  return ds


def _get_num_examples(counts: Dict[str, Any], dataset_name: str) -> int:
  """Extracts example count for dataset_name from counts dictionary."""
  if dataset_name not in counts:
    raise ValueError(
        f'Number of examples not found for {dataset_name} in'
        ' example_counts.json'
    )
  val = counts[dataset_name]
  if isinstance(val, dict):
    if 'count' not in val:
      raise ValueError(
          f'Expected "count" field in {dataset_name} dict in'
          ' example_counts.json'
      )
    return int(val['count'])
  return int(val)


def _create_nf_dataset_config(
    dataset_dirs: Union[str, List[str]],
    dataset_name: str,
    counts: Dict[str, Any],
) -> deepvariant_pb2.DeepVariantDatasetConfig:
  """Creates a DeepVariantDatasetConfig proto for config.dataset_dir."""
  # This is used for make_examples_nf.
  if isinstance(dataset_dirs, str):
    dataset_dirs = [dataset_dirs]

  config = deepvariant_pb2.DeepVariantDatasetConfig()
  config.name = dataset_name
  config.tfrecord_path = ','.join(
      os.path.join(d, dataset_name, '*.tfrecord.gz') for d in dataset_dirs
  )
  config.num_examples = _get_num_examples(counts, dataset_name)
  return config


def read_nf_dataset_config(
    dataset_dir: str,
) -> Tuple[
    deepvariant_pb2.DeepVariantDatasetConfig,
    deepvariant_pb2.DeepVariantDatasetConfig,
]:
  """Returns the dataset config for the given dataset directory or directories.

  Args:
    dataset_dir: A directory path or a comma-separated list of directory paths
      containing DeepVariant training datasets generated by make_examples_nf.
    train_regions: Optional regions or .bed file path for training subset when
    tune_regions: Optional regions or .bed file path for tuning subset when
  """
  dirs = [d.strip() for d in dataset_dir.split(',') if d.strip()]
  if not dirs:
    raise ValueError('dataset_dir must contain at least one directory path.')

  combined_counts = {}
  for d in dirs:
    json_path = os.path.join(d, 'example_counts.json')
    if not tf.io.gfile.exists(json_path):
      raise ValueError(f'example_counts.json not found in {d}')

    try:
      with tf.io.gfile.GFile(json_path) as f:
        counts = json.load(f)
    except Exception as e:
      raise ValueError(
          f'Failed to load example_counts.json from {json_path}: {e}'
      ) from e

    for dataset_name in ('train', 'eval'):
      combined_counts[dataset_name] = combined_counts.get(
          dataset_name, 0
      ) + _get_num_examples(counts, dataset_name)

  train_dataset_config = _create_nf_dataset_config(
      dirs, 'train', combined_counts
  )
  eval_dataset_config = _create_nf_dataset_config(dirs, 'eval', combined_counts)
  # The 'eval' dataset is named 'tune' for historical reasons.
  eval_dataset_config.name = 'tune'

  return train_dataset_config, eval_dataset_config


def read_dataset_config(dataset_config_filename):
  """Returns a DeepVariantDatasetConfig proto read from the dataset config file.

  Args:
    dataset_config_filename: String. Path to the dataset config pbtxt file.

  Returns:
    A DeepVariantDatasetConfig proto from the dataset_config file.

  Raises:
    ValueError: if the dataset config doesn't have the necessary information.
  """
  with tf.io.gfile.GFile(dataset_config_filename) as f:
    dataset_config = text_format.Parse(
        f.read(), deepvariant_pb2.DeepVariantDatasetConfig()
    )

  if not dataset_config.name:
    raise ValueError('dataset_config needs to have a name')

  if not dataset_config.tfrecord_path:
    raise ValueError(
        'The dataset in the config {} does not have a tfrecord_path.'.format(
            dataset_config_filename
        )
    )

  if not dataset_config.num_examples:
    raise ValueError(
        'The dataset in the config {} does not have a num_examples.'.format(
            dataset_config_filename
        )
    )

  return dataset_config


def write_dataset_config_to_pbtxt(dataset_config, dataset_config_filename):
  """Writes the dataset_config to a human-readable text format.

  Args:
    dataset_config: DeepVariantDatasetConfig. The config to be written out.
    dataset_config_filename: String. Path to the output pbtxt file.
  """
  with tf.io.gfile.GFile(dataset_config_filename, mode='w') as writer:
    writer.write(text_format.MessageToString(dataset_config))
