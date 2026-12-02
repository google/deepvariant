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
"""Calling variants with a trained DeepVariant TF2/Keras model."""

import copy
import itertools
import json
import multiprocessing  # pylint: disable=unused-import
import os
import time
from typing import Any, Sequence

from absl import flags
from absl import logging
import ml_collections
import numpy as np
import tensorflow as tf

from deepvariant import dv_utils
from deepvariant import keras_modeling as modeling
from deepvariant import logging_level
from deepvariant.protos import deepvariant_pb2
from tensorflow.python.platform import gfile
from absl import app
import multiprocessing
from third_party.nucleus.io import sharded_file_utils
from third_party.nucleus.io import tfrecord
from third_party.nucleus.protos import variants_pb2
from third_party.nucleus.util import errors
from third_party.nucleus.util import proto_utils
from third_party.nucleus.util import variant_utils
from third_party.nucleus.util import variantcall_utils
from third_party.nucleus.util import vis


_ALLOW_EXECUTION_HARDWARE = [
    'auto',  # Default, no validation.
    'cpu',  # Don't use accelerators, even if available.
    'accelerator',  # Must be hardware acceleration or an error will be raised.
]

# The number of digits past the decimal point that genotype likelihoods are
# rounded to, for numerical stability.
_GL_PRECISION = 10

_MAX_WRITER_THREADS = 16

_LOG_EVERY_N_BATCHES = 50

_DEFAULT_INPUT_READ_THREADS = 32
_DEFAULT_PREFETCH_BUFFER_BYTES = 16 * 1000 * 1000

DEEP_VARIANT_MODEL_ID = 'deepvariant'

FLAGS = flags.FLAGS

_EXAMPLES = flags.DEFINE_string(
    'examples',
    None,
    (
        'Required. tf.Example protos containing DeepVariant candidate variants'
        ' in TFRecord format, as emitted by make_examples. Can be a'
        ' comma-separated list of files, and the file names can contain'
        ' wildcard characters.'
    ),
)
_OUTFILE = flags.DEFINE_string(
    'outfile',
    None,
    (
        'Required. Destination path where we will write output candidate'
        ' variants with additional likelihood information in TFRecord format of'
        ' CallVariantsOutput protos.'
    ),
)
_CHECKPOINT = flags.DEFINE_string(
    'checkpoint',
    None,
    (
        'Required. Path to the TensorFlow model checkpoint to use to evaluate '
        'candidate variant calls.'
    ),
)
_BATCH_SIZE = flags.DEFINE_integer(
    'batch_size',
    1024,
    (
        'Number of candidate variant tensors to batch together during'
        ' inference. Larger batches use more memory but are more computational'
        ' efficient.'
    ),
)
_MAX_BATCHES = flags.DEFINE_integer(
    'max_batches', None, 'Max. batches to evaluate. Defaults to all.'
)
_TASK_ID = flags.DEFINE_integer(
    'task_id', 0, 'The index of the current task (0 to num_tasks - 1).'
)
_NUM_TASKS = flags.DEFINE_integer(
    'num_tasks', 1, 'The total number of parallel tasks/processes running.'
)
_NUM_READERS = flags.DEFINE_integer(
    'num_readers', 8, 'Number of parallel readers to create for examples.'
)
_INCLUDE_DEBUG_INFO = flags.DEFINE_boolean(
    'include_debug_info',
    False,
    'If true, include extra debug info in the output, including the original '
    'image_encoded.',
)
_ACTIVATION_LAYERS = flags.DEFINE_list(
    'activation_layers',
    [],
    'A list of activation layer names which we add to the debug info output.'
    ' Needs include_debug_info flag to be True.',
)
_DEBUGGING_TRUE_LABEL_MODE = flags.DEFINE_boolean(
    'debugging_true_label_mode',
    False,
    (
        'If true, read the true labels from examples and add to '
        'output. Note that the program will crash if the input '
        'examples do not have the label field. '
        'When true, this will also fill everything when '
        '--include_debug_info is set to true.'
    ),
)
_EXECUTION_HARDWARE = flags.DEFINE_string(
    'execution_hardware',
    'auto',
    (
        'When in cpu mode, call_variants will not place any ops on the GPU,'
        ' even if one is available. In accelerator mode call_variants validates'
        ' that at least some hardware accelerator (GPU/TPU) was available for'
        ' us. This option is primarily for QA purposes to allow users to'
        ' validate their accelerator environment is correctly configured. In'
        ' auto mode, the default, op placement is entirely left up to'
        ' TensorFlow.  In tpu mode, use and require TPU.'
    ),
)
_CONFIG_STRING = flags.DEFINE_string(
    'config_string',
    None,
    (
        'String representation of a tf.ConfigProto message, with'
        ' comma-separated key: value pairs, such as "allow_soft_placement:'
        ' True". The value can itself be another message, such as "gpu_options:'
        ' {per_process_gpu_memory_fraction: 0.5}".'
    ),
)
_KMP_BLOCKTIME = flags.DEFINE_string(
    'kmp_blocktime',
    '0',
    (
        'Value to set the KMP_BLOCKTIME environment variable to for efficient'
        ' MKL inference. See'
        ' https://www.tensorflow.org/performance/performance_guide for more'
        ' information. The default value is 0, which provides the best'
        ' performance in our tests. Set this flag to "" to not set the'
        ' variable.'
    ),
)
_WRITER_THREADS = flags.DEFINE_integer(
    'writer_threads',
    0,
    (
        'Number of threads to use for writing. Set 0 to autodetect.'
        ' In autodetect mode, 1 thread is used in CPU inference and'
        ' all cpus are used when GPU is available. If set to a specific value'
        ' other than 0 then autodetect is disabled. Maximum 16 processes'
        ' can be used for writing. Default: 0'
    ),
)
_LIMIT = flags.DEFINE_integer(
    'limit', 0, 'If set to > 0, limit processing to <= limit examples.'
)
_ALLOW_EMPTY_EXAMPLES = flags.DEFINE_boolean(
    'allow_empty_examples',
    True,
    'If true, call_variants will not crash if the examples are empty. This may'
    ' reasonably happen when the small model is used, or when processing a'
    ' small region.',
)
_ENABLE_ACTIVE_ROW_SKIPPING = flags.DEFINE_boolean(
    'enable_active_row_skipping',
    False,
    'If true, skip unoccupied bottom pileup rows during InceptionV3 inference'
    ' using exact receptive-field bounds and precomputed empty-row templates.',
)


class ExecutionHardwareError(Exception):
  pass


class CustomCallback(tf.keras.callbacks.Callback):
  """Custom callbacks for `predict`."""

  def on_predict_batch_begin(self, batch, logs=None):
    logging.log_every_n(
        logging.INFO,
        'Begin `predict` on batch %d.',
        _LOG_EVERY_N_BATCHES,
        batch,
    )

  def on_predict_batch_end(self, batch, logs=None):
    logging.log_every_n(
        logging.INFO, 'End `predict` on batch %d.', _LOG_EVERY_N_BATCHES, batch
    )


def round_gls(gls, precision=None):
  """Returns genotype likelihoods rounded to the desired precision level.

  Args:
    gls: A list of floats. The input genotype likelihoods at any precision.
    precision: Positive int. The number of places past the decimal point to
      round to. If None, no rounding is performed.

  Returns:
    A list of floats rounded to the desired precision.

  Raises:
    ValueError: The input gls do not sum to nearly 1.
  """
  if abs(sum(gls) - 1) > 1e-6:
    raise ValueError(
        'Invalid genotype likelihoods do not sum to one: sum({}) = {}'.format(
            gls, sum(gls)
        )
    )
  if precision is None:
    return gls

  min_ix = 0
  min_gl = gls[0]
  for ix, gl in enumerate(gls):
    if gl < min_gl:
      min_gl = gl
      min_ix = ix

  rounded_gls = [round(gl, precision) for gl in gls]
  rounded_gls[min_ix] = max(
      0.0,
      round(
          1 - sum(rounded_gls[:min_ix] + rounded_gls[min_ix + 1 :]), precision
      ),
  )
  return rounded_gls


def write_variant_call(
    writer, prediction, include_debug_info, debugging_true_label_mode
):
  """Write the variant call based on prediction.

  Args:
    writer: A object with a write() function that will be called for each
      encoded_variant and genotype likelihoods.
    prediction: A [3] tensor of floats. These are the predicted genotype
      likelihoods (p00, p0x, pxx) for some alt allele x, in the same order as
      encoded_variants.
    include_debug_info: If true, include debug information.
    debugging_true_label_mode: If true, include true label from the example.

  Returns:
    The return status from writer.
  """
  encoded_variant = prediction['variant']
  encoded_alt_allele_indices = prediction['alt_allele_indices']
  rounded_gls = round_gls(prediction['probabilities'], precision=_GL_PRECISION)

  # Write it out.
  true_labels = None
  if debugging_true_label_mode:
    if 'label' not in prediction:
      logging.warning('No label is available for debugging_true_label_mode.')
    else:
      true_labels = prediction['label']
  image_encoded = prediction['image_encoded'] if include_debug_info else None
  layer_outputs_encoded = (
      prediction['layer_outputs_encoded'] if include_debug_info else None
  )
  cvo = _create_cvo_proto(
      encoded_variant,
      rounded_gls,
      encoded_alt_allele_indices,
      true_labels,
      logits=prediction.get('logits'),
      prelogits=prediction.get('prelogits'),
      image_encoded=image_encoded,
      include_debug_info=include_debug_info,
      debugging_true_label_mode=debugging_true_label_mode,
      layer_outputs_encoded=layer_outputs_encoded,
      pileup_curation=prediction.get('pileup_curation'),
  )
  return writer.write(cvo)


def add_pileup_curation_to_debug_info(
    debug_info: deepvariant_pb2.CallVariantsOutput.DebugInfo,
    pileup_curation: vis.PileupCuration,
) -> deepvariant_pb2.CallVariantsOutput.DebugInfo:
  """Adds pileup curation to debug_info."""
  if pileup_curation is None:
    return debug_info
  debug_info.pileup_curation.diff_category = pileup_curation.diff_category.value
  debug_info.pileup_curation.base_quality = pileup_curation.base_quality.value
  debug_info.pileup_curation.mapping_quality = (
      pileup_curation.mapping_quality.value
  )
  debug_info.pileup_curation.strand_bias = pileup_curation.strand_bias.value
  debug_info.pileup_curation.read_support = pileup_curation.read_support.value
  return debug_info


def _create_cvo_proto(
    encoded_variant,
    gls,
    encoded_alt_allele_indices,
    true_labels=None,
    logits=None,
    prelogits=None,
    image_encoded=None,
    include_debug_info=False,
    debugging_true_label_mode=False,
    layer_outputs_encoded=None,
    pileup_curation=None,
):
  """Returns a CallVariantsOutput proto from the relevant input information."""
  variant = variants_pb2.Variant.FromString(encoded_variant)
  alt_allele_indices = (
      deepvariant_pb2.CallVariantsOutput.AltAlleleIndices.FromString(
          encoded_alt_allele_indices
      )
  )
  debug_info = None
  if include_debug_info or debugging_true_label_mode:
    if prelogits is not None:
      assert prelogits.shape == (1, 1, 2048)
      prelogits = prelogits[0][0]
    debug_info = deepvariant_pb2.CallVariantsOutput.DebugInfo(
        has_insertion=variant_utils.has_insertion(variant),
        has_deletion=variant_utils.has_deletion(variant),
        is_snp=variant_utils.is_snp(variant),
        predicted_label=np.argmax(gls),  # pyrefly: ignore[bad-argument-type]
        true_label=true_labels,
        logits=logits,
        prelogits=prelogits,
        image_encoded=image_encoded,
        layer_output_encoded=layer_outputs_encoded,
    )
    debug_info = add_pileup_curation_to_debug_info(debug_info, pileup_curation)  # pyrefly: ignore[bad-argument-type]

  call_variants_output = deepvariant_pb2.CallVariantsOutput(
      variant=variant,
      alt_allele_indices=alt_allele_indices,
      genotype_probabilities=gls,
      debug_info=debug_info,
  )
  variant_call = call_variants_output.variant.calls[0]
  variantcall_utils.set_model_id(variant_call, DEEP_VARIANT_MODEL_ID)
  return call_variants_output


# TODO: Consider creating one data loading function to re-use simliar
#                code with training in train_inceptionv3.py.
def get_dataset(
    path,
    example_shape,
    channel_indices,
    global_batch_size,
    include_debug_info,
    debugging_true_label_mode,
    skip_preprocessing=False,
    enable_active_row_skipping=False,
):
  """Parse TFRecords, do image preprocessing, and return the image dataset for inference and the variant/alt-allele dataset for writing the variant calls."""

  proto_features = {
      'image/encoded': tf.io.FixedLenFeature((), tf.string),
      'variant/encoded': tf.io.FixedLenFeature((), tf.string),
      'alt_allele_indices/encoded': tf.io.FixedLenFeature((), tf.string),
  }
  if debugging_true_label_mode:
    proto_features['label'] = tf.io.FixedLenFeature((1), tf.int64)

  def _parse_example(example):
    """Parses a serialized tf.Example."""
    parsed_features = tf.io.parse_single_example(
        serialized=example, features=proto_features
    )
    image_encoded = (
        parsed_features['image/encoded'] if include_debug_info else b''
    )
    image = tf.io.decode_raw(parsed_features['image/encoded'], tf.uint8)
    image = tf.reshape(image, example_shape)
    bucket_id = tf.constant(0, dtype=tf.int64)
    if enable_active_row_skipping:
      active_check_image = (
          tf.gather(image, channel_indices, axis=2)
          if channel_indices and len(channel_indices) < example_shape[2]
          else image
      )
      bucket_id, h1 = modeling.get_active_row_bucket_and_height(
          active_check_image
      )
      image = image[:h1, :, :]
    image = tf.cast(image, tf.float32)
    if not skip_preprocessing:
      image = dv_utils.preprocess_images(image, channel_indices)
    variant = parsed_features['variant/encoded']
    alt_allele_indices = parsed_features['alt_allele_indices/encoded']
    optional_label = tf.constant([-1], dtype=tf.int64)
    if debugging_true_label_mode:
      optional_label = parsed_features['label']
    if enable_active_row_skipping:
      return (
          image_encoded,
          image,
          variant,
          alt_allele_indices,
          optional_label,
          bucket_id,
      )
    return image_encoded, image, variant, alt_allele_indices, optional_label

  if sharded_file_utils.is_sharded_file_spec(path):
    all_files = sharded_file_utils.generate_sharded_filenames(path)
  else:
    normalized_pattern = sharded_file_utils.normalize_to_sharded_file_pattern(
        path
    )
    all_files = sorted(tf.io.gfile.glob(normalized_pattern)) or [path]

  files_for_this_task = [
      f
      for i, f in enumerate(all_files)
      if i % _NUM_TASKS.value == _TASK_ID.value
  ]
  if not files_for_this_task:
    logging.warning(
        'No input files assigned to task %d of %d (total files: %d).',
        _TASK_ID.value,
        _NUM_TASKS.value,
        len(all_files),
    )

  ds = tf.data.Dataset.from_tensor_slices(
      tf.constant(files_for_this_task, dtype=tf.string)
  )

  def load_dataset(filename):
    dataset = tf.data.TFRecordDataset(
        filename,
        buffer_size=_DEFAULT_PREFETCH_BUFFER_BYTES,
        compression_type='GZIP',
    )
    return dataset

  ds = ds.interleave(
      load_dataset,
      cycle_length=_DEFAULT_INPUT_READ_THREADS,
      num_parallel_calls=tf.data.AUTOTUNE,
  )
  if _LIMIT.value > 0:
    ds = ds.take(_LIMIT.value)

  enc_image_variant_alt_allele_ds = ds.map(
      map_func=_parse_example, num_parallel_calls=tf.data.AUTOTUNE
  )

  if enable_active_row_skipping:
    enc_image_variant_alt_allele_ds = (
        enc_image_variant_alt_allele_ds.group_by_window(
            key_func=lambda _enc, _img, _var, _alt, _lbl, b_id: b_id,
            reduce_func=lambda _b_id, window: window.batch(global_batch_size),
            window_size=global_batch_size,
        )
        .map(lambda enc, img, var, alt, lbl, _b: (enc, img, var, alt, lbl))
        .prefetch(tf.data.AUTOTUNE)
    )
  else:
    enc_image_variant_alt_allele_ds = enc_image_variant_alt_allele_ds.batch(
        batch_size=global_batch_size
    ).prefetch(tf.data.AUTOTUNE)
  return enc_image_variant_alt_allele_ds


def post_processing(
    output_file: str,
    output_queue: Any,
    include_debug_info: bool,
    debugging_true_label_mode: bool,
) -> None:
  """Post processing of called variants.

  Args:
    output_file: Path to output file where outputs will be written.
    output_queue: Multiprocessing queue to fetch predictions from.
    include_debug_info: If true, include debug information.
    debugging_true_label_mode: If true, include true label from the example.
  """
  writer = tfrecord.Writer(output_file, compression_type='GZIP')
  n_examples = 0
  n_batches = 0
  while True:
    try:
      # If no records found in 5 minutes, then break.
      item = output_queue.get(timeout=300)
      if item is None:
        break
      (
          predictions,
          image_encodes,
          variants,
          alt_allele_indices_list,
          optional_label_list,
          layer_outputs,
          optional_pileup_curation_list,
      ) = item
      for i, probabilities in enumerate(predictions):
        pred = {
            'probabilities': probabilities,
            'variant': variants[i],
            'image_encoded': image_encodes[i],
            'alt_allele_indices': alt_allele_indices_list[i],
            'layer_outputs_encoded': {
                layer_name: output[i].tobytes()
                for layer_name, output in layer_outputs.items()
            },
        }
        if include_debug_info:
          if optional_pileup_curation_list is not None:
            pred['pileup_curation'] = optional_pileup_curation_list[i]
          if debugging_true_label_mode and optional_label_list is not None:
            pred['label'] = optional_label_list[i][0]
        write_variant_call(
            writer, pred, include_debug_info, debugging_true_label_mode
        )
        n_examples += 1
      n_batches += 1
    except TimeoutError as error:
      logging.warning('Writer timeout occurred %s.', str(error))
      break
  logging.info(
      'Wrote %d examples over %d batches. Closing writer.',
      n_examples,
      n_batches,
  )
  writer.close()


def write_empty_output_file(examples_filename: str, output_file: str) -> None:
  """Writes an empty output file."""
  logging.warning(
      'Unable to read any records from %s. Output shards will contain zero'
      ' records.',
      examples_filename,
  )
  # Write empty shards
  if not sharded_file_utils.is_sharded_filename(
      output_file
  ) and not sharded_file_utils.is_sharded_file_spec(output_file):
    total_writer_process = 1
    output_file = output_file.replace(
        '.tfrecord.gz', '@' + str(total_writer_process) + '.tfrecord.gz'
    )
  paths = sharded_file_utils.maybe_generate_sharded_filenames(output_file)
  for path in paths:
    tfrecord.write_tfrecords([], path, compression_type='GZIP')


def get_model_example_info_json(model_example_info_json_dir: str) -> str:
  """Returns the model example info json file."""
  model_example_info_json = os.path.join(
      model_example_info_json_dir, 'model.example_info.json'
  )
  if tf.io.gfile.exists(model_example_info_json):
    return model_example_info_json

  # Try for example_info.json next for backwards compatibility. Eventually, we
  # should remove this.
  logging.info(
      'model.example_info.json file not found in %s. '
      'Try for example_info.json next.',
      model_example_info_json_dir,
  )
  model_example_info_json = os.path.join(
      model_example_info_json_dir, 'example_info.json'
  )
  if tf.io.gfile.exists(model_example_info_json):
    return model_example_info_json
  raise ValueError(
      'model.example_info.json and example_info.json both do not exist in'
      f' {model_example_info_json_dir}.'
  )


def load_model_and_check_shape(
    checkpoint_path: str,
    examples_filename: str,
    first_example: Any,
    use_saved_model: bool,
    include_debug_info: bool = False,
    debugging_true_label_mode: bool = False,
) -> tuple[Any, Any]:
  """Ensure that the example shape matches the model shape."""

  example_info_json = dv_utils.get_example_info_json_filename(
      examples_filename, 0
  )
  example_shape, _, _ = dv_utils.get_shape_and_channels_from_json(
      example_info_json
  )

  if example_shape is None and first_example is not None:
    logging.info(
        (
            'Unable to read shape information from %s. Directly read from '
            'examples instead.'
        ),
        example_info_json,
    )
    example_shape = dv_utils.example_image_shape(first_example)

  if use_saved_model:
    model_example_info_json = get_model_example_info_json(checkpoint_path)
    with tf.io.gfile.GFile(model_example_info_json) as f:
      model_info = json.load(f)
    model_example_shape, _, channel_indices = (
        dv_utils.get_shape_and_channels_from_json(model_example_info_json)
    )
    if channel_indices:
      raise ValueError('Channel ablation is not supported for saved model.')
    if not tf.io.gfile.exists(example_info_json):
      # Find the sample name by finding file prefix and then the last bit
      # would be the sample name.
      filename_prefix = os.path.basename(example_info_json).split('.')[0]
      sample_name = filename_prefix.split('_')[-1]
      expected_filename = example_info_json.replace('_' + sample_name, '')
      if not tf.io.gfile.exists(expected_filename):
        raise ValueError(
            f'File {example_info_json} or {expected_filename} not found.'
            'Please check make_examples output.'
        )

    # These checks make sure we are using the right model with right input.
    if model_example_shape[0] != example_shape[0]:
      # The following has been changed from ValueError to Warning because of
      # internal
      logging.warning(
          'Input shape %s and model shape %s does not match.',
          str(example_shape[0]),
          str(model_example_shape[0]),
      )
    if model_example_shape[1] != example_shape[1]:
      # The following has been changed from ValueError to Warning because of
      # internal
      logging.warning(
          'Input channels %s and model channels %s do not match.',
          str(example_shape[1]),
          str(model_example_shape[1]),
      )

    model = None
    saved_model_variables_prefix = os.path.join(
        checkpoint_path, 'variables', 'variables'
    )
    if (
        _ENABLE_ACTIVE_ROW_SKIPPING.value
        and not (include_debug_info or _INCLUDE_DEBUG_INFO.value)
        and not (debugging_true_label_mode or _DEBUGGING_TRUE_LABEL_MODE.value)
        and not model_info.get('model_performs_preprocessing', False)
        and model_example_shape
        and example_shape is not None
        and tuple(model_example_shape) == tuple(example_shape)
        and model_example_shape[0] == 100
        and tf.io.gfile.exists(saved_model_variables_prefix + '.index')
    ):
      try:
        var_map = tf.train.load_checkpoint(
            saved_model_variables_prefix
        ).get_variable_to_shape_map()
        if (
            'layer_with_weights-0/kernel/.ATTRIBUTES/VARIABLE_VALUE' in var_map
            and 'model_performs_preprocessing/.ATTRIBUTES/VARIABLE_VALUE'
            not in var_map
        ):
          candidate_model = modeling.inceptionv3(
              model_example_shape,
              init_backbone_with_imagenet=False,
          )
          candidate_model.load_weights(
              saved_model_variables_prefix
          ).assert_existing_objects_matched().expect_partial()
          if modeling.can_use_active_row_skipping(
              candidate_model, model_example_shape
          ):
            saved_model = tf.saved_model.load(checkpoint_path)
            model = saved_model
            x = tf.random.uniform([2, *model_example_shape], -1.0, 1.0)
            strategy = tf.distribute.get_strategy()
            expected_per_replica, actual_per_replica = strategy.run(
                lambda images: (
                    saved_model.signatures['serving_default'](images)[
                        'classification'
                    ],
                    candidate_model(images, training=False),
                ),
                args=(x,),
            )
            expected = strategy.experimental_local_results(
                expected_per_replica
            )[0]
            actual = strategy.experimental_local_results(actual_per_replica)[0]
            if np.allclose(actual, expected, atol=1e-5):
              model = candidate_model
            else:
              logging.warning(
                  'SavedModel parity check failed for %s; falling back to'
                  ' tf.saved_model.load.',
                  checkpoint_path,
              )
      except Exception as e:  # pylint: disable=broad-exception-caught
        logging.warning(
            'Falling back to tf.saved_model.load for %s: %s',
            checkpoint_path,
            e,
        )
        model = None

    if model is None:
      model = tf.saved_model.load(checkpoint_path)
  else:
    model_example_info_json = None
    # If example_shape could not be inferred from the examples, then we try to
    # infer it from the model directory.
    model_dir = (
        checkpoint_path
        if tf.io.gfile.isdir(checkpoint_path)
        else os.path.dirname(checkpoint_path)
    )
    try:
      model_example_info_json = get_model_example_info_json(model_dir)
    except ValueError:
      for dirname, _, fnames in gfile.Walk(model_dir):
        for fname in fnames:
          if fname.endswith('example_info.json'):
            model_example_info_json = f'{dirname}/{fname}'
            break
        if model_example_info_json:
          break

    if not model_example_info_json:
      raise ValueError(
          'Could not infer example shape from examples or model directory. '
          'model.example_info.json was not found in the model directory.'
      )

    with tf.io.gfile.GFile(model_example_info_json) as f:
      model_info = json.load(f)

    example_shape, _, channel_indices = (
        dv_utils.get_shape_and_channels_from_json(f'{model_example_info_json}')
    )

    # If we are using channel ablation, the example shape of incoming
    # data remains the same, but the model example shape needs to be
    # adjusted to reflect the channels that are being ablated.
    # Update shape to reflect ablation.
    if channel_indices:
      model_example_shape = copy.copy(example_shape)
      model_example_shape[2] = len(channel_indices)
      logging.info(
          'Channel Ablation updates model input shape %s.',
          str(model_example_shape),
      )
    else:
      model_example_shape = example_shape

    logging.info('model_example_shape: %s', model_example_shape)

    model = modeling.inceptionv3(
        model_example_shape,
        init_backbone_with_imagenet=False,
    )
    model.load_weights(
        checkpoint_path
    ).assert_existing_objects_matched().expect_partial()
  return example_shape, model


def call_variants(
    examples_filename: str,
    checkpoint_path: str,
    output_file: str,
    writer_threads: int,
    kmp_blocktime: str,
    batch_size: int,
    include_debug_info: bool,
    debugging_true_label_mode: bool,
    activation_layers: Sequence[str],
    allow_empty_examples: bool,
):
  """Main driver of call_variants."""
  is_gpu_available = bool(tf.config.list_physical_devices('GPU'))
  if is_gpu_available:
    strategy = tf.distribute.MirroredStrategy()
  else:
    strategy = tf.distribute.get_strategy()
  logging.info('Number of devices: %d', strategy.num_replicas_in_sync)

  if _NUM_TASKS.value > 1:
    if not sharded_file_utils.is_sharded_file_spec(output_file):
      raise ValueError(
          'When num_tasks > 1, output_file must be a sharded file spec'
          f' (@N), got: {output_file}'
      )
    _, output_file = sharded_file_utils.resolve_filespecs(
        _TASK_ID.value, output_file
    )

  first_example = dv_utils.get_one_example_from_examples_path(examples_filename)
  if first_example is None:
    write_empty_output_file(examples_filename, output_file)
    if allow_empty_examples:
      logging.info('Allowing empty examples. Exiting.')
      return
    else:
      raise ValueError(
          'Examples file is empty. If you want to allow empty examples,'
          ' please set --allow_empty_examples to True.'
      )

  # This means we are in autodetect mode.
  if writer_threads == 0:
    # If GPU is available then use all CPUs for writing.
    total_writer_process = (
        multiprocessing.cpu_count() if is_gpu_available else 1
    )
  else:
    total_writer_process = writer_threads

  if sharded_file_utils.is_sharded_filename(output_file):
    logging.info('Output is already sharded, so dynamic sharding is disabled.')
    total_writer_process = 1
    paths = [output_file]
  else:
    # Use maximum _MAX_WRITER_THREADS threads, this is to lower the overhead of
    # spinning up and shutting down many processes.
    total_writer_process = min(total_writer_process, _MAX_WRITER_THREADS)
    # Convert output filename to sharded output filename.
    output_file = output_file.replace(
        '.tfrecord.gz', '@' + str(total_writer_process) + '.tfrecord.gz'
    )
    paths = sharded_file_utils.maybe_generate_sharded_filenames(output_file)

  if kmp_blocktime:
    os.environ['KMP_BLOCKTIME'] = kmp_blocktime
    logging.vlog(
        3, 'Set KMP_BLOCKTIME to {}'.format(os.environ['KMP_BLOCKTIME'])
    )

  global_batch_size = batch_size * strategy.num_replicas_in_sync
  logging.info(
      'Per-replica batch size is %d. Global batch size is %d.',
      batch_size,
      global_batch_size,
  )

  with strategy.scope():
    use_saved_model = tf.io.gfile.exists(
        checkpoint_path
    ) and tf.io.gfile.exists(f'{checkpoint_path}/saved_model.pb')
    logging.info('Use saved model: %s', str(use_saved_model))

    if checkpoint_path is None:
      raise ValueError('Checkpoint filename must be specified.')

    channel_indices = []
    if not use_saved_model:
      if not os.path.isdir(checkpoint_path):
        example_info_json_path_dir = os.path.dirname(checkpoint_path)
      else:
        example_info_json_path_dir = checkpoint_path
      example_info_json_path = get_model_example_info_json(
          example_info_json_path_dir
      )
      example_info = json.loads(
          tf.io.gfile.GFile(example_info_json_path).read()
      )

      for idx, channel_enum in enumerate(example_info['channels']):
        if channel_enum not in example_info.get('ablation_channels', []):
          channel_indices.append(idx)

    example_shape, model = load_model_and_check_shape(
        checkpoint_path,
        examples_filename,
        first_example,
        use_saved_model,
        include_debug_info=include_debug_info,
        debugging_true_label_mode=debugging_true_label_mode,
    )

    skip_preprocessing = False
    if use_saved_model:
      # Jax/Flax based saved-models may integrate preprocessing into the
      # model itself.
      if (
          hasattr(model, 'model_performs_preprocessing')
          and model.model_performs_preprocessing.numpy()
      ):
        skip_preprocessing = True
        logging.info(
            'Model handles preprocessing itself. Skipping preprocessing in'
            ' call_variants.'
        )

    if not example_shape:
      raise ValueError(
          'Could not infer example shape from examples or model directory.'
      )

    activation_model = model
    if include_debug_info and activation_layers:
      if not use_saved_model:
        activation_model = modeling.get_activations_model(
            model, activation_layers
        )

    model_num_channels = (
        len(channel_indices) if channel_indices else example_shape[2]
    )
    model_input_shape = [
        example_shape[0],
        example_shape[1],
        model_num_channels,
    ]
    use_active_row_skipping = (
        _ENABLE_ACTIVE_ROW_SKIPPING.value
        and not include_debug_info
        and not debugging_true_label_mode
        and not skip_preprocessing
    )
    skip_forward_fns = {}
    if use_active_row_skipping:
      try:
        use_active_row_skipping = modeling.can_use_active_row_skipping(
            model, model_input_shape
        )
        if use_active_row_skipping:
          skip_forward_fns = modeling.build_active_row_skip_fns(
              model, model_input_shape
          )
          logging.info(
              'Enabling 3-stage active-row skipping for InceptionV3 inference.'
          )
        else:
          logging.warning(
              'Disabling active-row skipping: model or input shape %s is not'
              ' compatible.',
              model_input_shape,
          )
      except Exception as e:  # pylint: disable=broad-exception-caught
        logging.warning('Disabling active-row skipping: %s', e)
        use_active_row_skipping = False

  logging.info('example_shape: %s', example_shape)
  enc_image_variant_alt_allele_ds = get_dataset(
      examples_filename,
      example_shape,
      channel_indices,
      global_batch_size,
      include_debug_info,
      debugging_true_label_mode,
      skip_preprocessing=skip_preprocessing,
      enable_active_row_skipping=use_active_row_skipping,
  )

  if (
      use_active_row_skipping and strategy.num_replicas_in_sync == 1
  ):  # NOMUTANTS
    dist_dataset = enc_image_variant_alt_allele_ds
  else:
    dist_dataset = strategy.experimental_distribute_dataset(
        enc_image_variant_alt_allele_ds
    )

  @tf.function
  def predict_step(inputs):
    (
        image_encodes,
        images_in_batch,
        variants,
        alt_allele_indices_list,
        optional_label_list,
    ) = inputs
    if use_saved_model and not isinstance(model, tf.keras.Model):
      predictions = model.signatures['serving_default'](images_in_batch)[
          'classification'
      ]
    else:
      predictions = model(images_in_batch, training=False)

    layer_outputs = {}
    if include_debug_info and activation_layers:
      if not use_saved_model:
        layer_outputs = activation_model(images_in_batch, training=False)
    return (
        predictions,
        image_encodes,
        images_in_batch,
        variants,
        alt_allele_indices_list,
        optional_label_list,
        layer_outputs,
    )

  traced_heights = set()

  def _eager_tail_fn(inputs):
    x_img = inputs['image'] if isinstance(inputs, dict) else inputs
    if x_img.shape[0] == 0:
      return tf.zeros([0, model.output_shape[-1]], dtype=tf.float32)
    return model(inputs, training=False)

  writer_queues = []
  for _ in range(total_writer_process):
    writer_queues.append(multiprocessing.Queue())
  writer_queues_iterator = itertools.cycle(writer_queues)

  all_processes = []
  for process_id in range(0, total_writer_process):
    post_processing_process = multiprocessing.get_context().Process(
        target=post_processing,
        args=(
            paths[process_id],
            writer_queues[process_id],
            include_debug_info,
            debugging_true_label_mode,
        ),
    )
    all_processes.append(post_processing_process)
    post_processing_process.start()

  logging.info('Total %d writing processes started.', len(all_processes))

  batch_no = 0
  n_examples = 0
  n_batches = 0
  start_time = time.time()

  for distributed_inputs in dist_dataset:
    if use_active_row_skipping:
      (
          image_encodes_per_replica,
          images_in_batch_per_replica,
          variants_per_replica,
          alt_allele_indices_list_per_replica,
          optional_label_list_per_replica,
      ) = distributed_inputs
      layer_outputs_per_replica = {}
      if strategy.num_replicas_in_sync == 1:
        first_replica_img = images_in_batch_per_replica
        last_replica_img = images_in_batch_per_replica
      else:
        local_results = strategy.experimental_local_results(
            images_in_batch_per_replica
        )
        first_replica_img = local_results[0]
        last_replica_img = local_results[-1]
      raw_first_img = (
          first_replica_img['image']
          if isinstance(first_replica_img, dict)
          else first_replica_img
      )
      raw_last_img = (
          last_replica_img['image']
          if isinstance(last_replica_img, dict)
          else last_replica_img
      )
      batch_b = int(raw_last_img.shape[0])
      batch_h1 = int(raw_first_img.shape[1])

      run_eager_tail = False
      if (
          traced_heights
          and batch_h1 not in traced_heights
          and batch_b < batch_size
      ):
        candidates = [h for h in traced_heights if h >= batch_h1]
        if candidates:
          target_h = min(candidates)
        else:
          target_h = model_input_shape[0]
          run_eager_tail = True
        if target_h > batch_h1:
          pad_rows = target_h - batch_h1
          paddings = ((0, 0), (0, pad_rows), (0, 0), (0, 0))

          def _pad_height(x, paddings=paddings):
            if isinstance(x, dict):
              padded = dict(x)
              padded['image'] = tf.pad(
                  x['image'], paddings, constant_values=-1.0
              )
              return padded
            return tf.pad(x, paddings, constant_values=-1.0)

          if strategy.num_replicas_in_sync == 1:
            images_in_batch_per_replica = _pad_height(
                images_in_batch_per_replica
            )
          else:
            images_in_batch_per_replica = strategy.run(
                _pad_height, args=(images_in_batch_per_replica,)
            )
          batch_h1 = target_h

      if run_eager_tail:
        if strategy.num_replicas_in_sync == 1:
          predictions_per_replica = _eager_tail_fn(images_in_batch_per_replica)
        else:
          predictions_per_replica = strategy.run(
              _eager_tail_fn, args=(images_in_batch_per_replica,)
          )
      else:
        traced_heights.add(batch_h1)
        forward_fn = skip_forward_fns[batch_h1]
        if strategy.num_replicas_in_sync == 1:
          predictions_per_replica = forward_fn(images_in_batch_per_replica)
        else:
          predictions_per_replica = strategy.run(
              forward_fn, args=(images_in_batch_per_replica,)
          )
    else:
      (
          predictions_per_replica,
          image_encodes_per_replica,
          images_in_batch_per_replica,
          variants_per_replica,
          alt_allele_indices_list_per_replica,
          optional_label_list_per_replica,
          layer_outputs_per_replica,
      ) = strategy.run(predict_step, args=(distributed_inputs,))

    for i in range(strategy.num_replicas_in_sync):
      local_predictions = strategy.experimental_local_results(
          predictions_per_replica
      )[i]
      if tf.equal(tf.size(local_predictions), 0):
        continue

      predictions = local_predictions.numpy()
      image_encodes = strategy.experimental_local_results(
          image_encodes_per_replica
      )[i].numpy()
      images_in_batch = strategy.experimental_local_results(
          images_in_batch_per_replica
      )[i]
      variants = strategy.experimental_local_results(variants_per_replica)[
          i
      ].numpy()
      alt_allele_indices_list = strategy.experimental_local_results(
          alt_allele_indices_list_per_replica
      )[i].numpy()
      optional_label_list_local = strategy.experimental_local_results(
          optional_label_list_per_replica
      )[i]
      optional_label_list = (
          optional_label_list_local.numpy()
          if optional_label_list_local is not None
          else None
      )

      layer_outputs = {}
      if include_debug_info and activation_layers:
        if not use_saved_model:
          layer_outputs_local = strategy.experimental_local_results(
              layer_outputs_per_replica
          )[i]
          layer_outputs = {
              layer_name: output.numpy()
              for layer_name, output in layer_outputs_local.items()
          }
        else:
          logging.warning(
              'Activation layers: %s are not saved in CVO. Change to ckpt'
              'model file to get activation layers outputs.',
              ','.join(activation_layers),
          )

      pileup_curation_in_batch = None
      if include_debug_info:
        raw_images = (
            images_in_batch['image']
            if isinstance(images_in_batch, dict)
            else images_in_batch
        )
        pileup_curation_in_batch = [
            vis.curate_pileup(
                vis.split_3d_array_into_channels(
                    dv_utils.unpreprocess_images(image.numpy())
                )
            )
            for image in raw_images
        ]
      batch_no += 1
      duration = time.time() - start_time
      n_examples += len(predictions)
      n_batches += 1
      logging.log_every_n(
          logging.INFO,
          'Predicted %s examples in %s batches [%.3f sec per 100].',
          _LOG_EVERY_N_BATCHES,
          n_examples,
          n_batches,
          (100 * duration) / n_examples if n_examples > 0 else 0.0,
      )
      next(writer_queues_iterator).put((
          predictions,
          image_encodes,
          variants,
          alt_allele_indices_list,
          optional_label_list,
          layer_outputs,
          pileup_curation_in_batch,
      ))

  # Put none values in each queue so the running processes can terminate.
  for queue in writer_queues:
    queue.put(None)
  for post_processing_process in all_processes:
    post_processing_process.join()


def main(argv=()):
  env = os.environ.copy()
  logging.info('call_variants: env = %s', env)
  with errors.clean_commandline_error_exit():
    if len(argv) > 1:
      errors.log_and_raise(
          'Command line parsing failure: call_variants does not accept '
          'positional arguments but some are present on the command line: '
          '"{}".'.format(str(argv)),
          errors.CommandLineError,
      )
    del argv  # Unused.
    proto_utils.uses_fast_cpp_protos_or_die()

    if not _CHECKPOINT.value:
      raise ValueError('Checkpoint filename must be specified.')

    logging_level.set_from_flag()
    # Make sure output filename is consistent and can be used for multi-writing.
    outfile = _OUTFILE.value
    if not outfile:
      raise ValueError('Output filename must be specified.')

    if not sharded_file_utils.is_sharded_filename(
        outfile
    ) and not outfile.endswith('.tfrecord.gz'):
      raise ValueError('Output filename must end with .tfrecord.gz')

    if _ACTIVATION_LAYERS.value:
      if not _INCLUDE_DEBUG_INFO.value:
        logging.warning(
            '"--include_debug_info" need to be set True to have the input'
            ' activation_layers: %s included in CVO.',
            ','.join(_ACTIVATION_LAYERS.value),
        )

    if hasattr(os, 'sched_getaffinity'):
      num_allocated_cores = len(os.sched_getaffinity(0))
    else:
      num_allocated_cores = os.cpu_count() or 1

    num_available_cores = max(
        1, num_allocated_cores // max(1, _NUM_TASKS.value)
    )
    logging.info(
        'call_variants: allocated cores = %d, num_tasks = %d,'
        ' threads_per_task = %d',
        num_allocated_cores,
        _NUM_TASKS.value,
        num_available_cores,
    )
    try:
      tf.config.threading.set_intra_op_parallelism_threads(num_available_cores)
      tf.config.threading.set_inter_op_parallelism_threads(1)
    except RuntimeError:
      logging.warning(
          'Could not set intra/inter op parallelism threads (already'
          ' initialized).'
      )

    call_variants(
        examples_filename=_EXAMPLES.value,  # pyrefly: ignore[bad-argument-type]
        checkpoint_path=_CHECKPOINT.value,
        output_file=_OUTFILE.value,  # pyrefly: ignore[bad-argument-type]
        writer_threads=_WRITER_THREADS.value,
        kmp_blocktime=_KMP_BLOCKTIME.value,
        batch_size=_BATCH_SIZE.value,
        include_debug_info=_INCLUDE_DEBUG_INFO.value,
        debugging_true_label_mode=_DEBUGGING_TRUE_LABEL_MODE.value,
        activation_layers=_ACTIVATION_LAYERS.value,
        allow_empty_examples=_ALLOW_EMPTY_EXAMPLES.value,
    )
    logging.info('Complete: call_variants.')


if __name__ == '__main__':
  flags.mark_flags_as_required([
      'outfile',
      'checkpoint',
  ])
  logging.use_python_logging()
  app.run(main)
