# Copyright 2022 Google LLC.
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
"""Provides an abstraction around deep learning Keras models in DeepVariant."""

import math
import os
from typing import Any, Callable, Dict, Optional, Sequence, Tuple, Type, Union

from absl import logging
import ml_collections
import numpy as np
import tensorflow as tf

from deepvariant import dv_constants

_DEFAULT_WEIGHT_DECAY = 0.00004
_DEFAULT_BACKBONE_DROPOUT_RATE = 0.2


def build_classification_head(inputs: tf.Tensor, l2: float = 0.0) -> tf.Tensor:
  """Returns an output head tensor configured for classification.

  In the future, this can be extended for regression, or with different params
  for different heads.

  Args:
    inputs: The backbone output tensor; used as the input to the head.
    l2: The l2 regularization factor used in `tf.keras.layers.Dense` layers.

  Returns:
    A tensor representing the output of the given head.
  """
  l2_regularizer = tf.keras.regularizers.L2(l2) if l2 else None
  head = tf.keras.layers.Dense(
      dv_constants.NUM_CLASSES,
      activation='softmax',
      dtype=tf.float32,
      name='classification',
      kernel_regularizer=l2_regularizer,
  )
  return head(inputs)


def add_l2_regularizers(
    model: tf.keras.Model,
    layer_class: Type[tf.keras.layers.Layer],
    l2: float = _DEFAULT_WEIGHT_DECAY,
) -> tf.keras.Model:
  """Adds L2 regularizers to all `layer_class` layers in `model`.

  Models from `tf.keras.applications` do not support specifying kernel or bias
  regularizers. However, adding regularization is important when fine tuning
  'imagenet' pretrained weights. In order to do this, this function updates the
  current model's configuration to include regularizers and reloads the model so
  that the newly created losses are registered.
  Note: this will not overwrite existing `kernel_regularizer` regularizers on
  the given layer.
  Args:
    model: The base model.
    layer_class: We add regularizers to all layers of type `layer_class`.
    l2: The l2 regularization factor.

  Returns:
    A model with l2 regularization added to each `layer_class` layer.
  """

  if not l2:
    return model
  num_regularizers_added = 0

  def add_l2_regularization(layer):
    def _add_l2():
      l2_reg = tf.keras.regularizers.l2(l2=l2)
      return l2_reg(layer.kernel)

    return _add_l2

  for layer in model.layers:
    if isinstance(layer, layer_class):
      model.add_loss(add_l2_regularization(layer))
      num_regularizers_added += 1

  logging.info('Added %d regularizers.', num_regularizers_added)
  return model


def load_weights_to_model_with_different_channels(
    model: tf.keras.Model, input_model: tf.keras.Model
) -> tf.keras.Model:
  """Initialize `model` with weights from `input_model` (different #channels).

  Args:
    model: The model we want to output.
    input_model: The input model that contains the weights to initialize from.

  Returns:
    `model` with updated weights from `input_model`
  """
  for layer_i, (input_model_layer, new_layer) in enumerate(
      zip(input_model.layers, model.layers)
  ):
    if not new_layer.weights:
      continue
    if len(new_layer.weights) != len(input_model_layer.weights):
      raise ValueError(
          'We expect input weights and the model we train to both '
          'be InceptionV3. The top level dict should be the same.'
      )

    # Create a list of ndarray, which will be used input for `set_weights`
    # at the end.
    new_weights_to_assign = new_layer.get_weights()

    for i, (input_model_layer_weights, new_layer_weights) in enumerate(
        zip(input_model_layer.get_weights(), new_layer.get_weights())
    ):
      if input_model_layer_weights.shape == new_layer_weights.shape:
        new_weights_to_assign[i] = input_model_layer_weights
      else:
        logging.info(
            (
                'input weights file layer %s:%s has shape %s, '
                'target model layer %s:%s has shape %s'
            ),
            input_model_layer.name,
            i,
            input_model_layer_weights.shape,
            new_layer.name,
            i,
            new_layer_weights.shape,
        )
        min_num_channels = min(
            input_model_layer_weights.shape[2], new_layer_weights.shape[2]
        )
        new_weights_to_assign[i][:, :, :min_num_channels, :] = (
            input_model_layer_weights[:, :, :min_num_channels, :]
        )
    # Now that the new_layer_weights list has the value we want to load with,
    # and has the right shape.
    model.layers[layer_i].set_weights(new_weights_to_assign)

  return model


def num_channels_from_checkpoint(filepath: str) -> int:
  """Determine the number of channels from a checkpoint path."""
  reader = tf.train.load_checkpoint(filepath)

  # Loop over variables in the checkpoint.
  for name in reader.get_variable_to_shape_map().keys():
    # 'layer_with_weights-0/kernel/.ATTRIBUTES/VARIABLE_VALUE' seems to the main
    # variable to look at. I'm not sure if this heuristics will always work.
    # TODO
    if name.startswith(
        'layer_with_weights-0/kernel/.ATTRIBUTES/VARIABLE_VALUE'
    ):
      weight_tensor = reader.get_tensor(name)
      return weight_tensor.shape[2]
    # We used to wire the model a bit differently.
    # If we see 'layer_with_weights-0/layer_with_weights-0/kernel', stop and
    # alert the user.
    if name.startswith('layer_with_weights-0/layer_with_weights-0/kernel'):
      raise ValueError(
          'You are using an older DeepVariant Keras model '
          'architecture. Please use a new model.'
      )
  raise ValueError('Unexpected model format.')


def inceptionv3_with_imagenet(
    input_shape: Tuple[int, int, int],
) -> tf.keras.Model:
  """Returns `inceptionv3` model with 3 channels; init with `weights=imagenet`.

  Our `inceptionv3` model (defined in this file as well) allows #channels other
  than 3. When the #channels is not 3, we couldn't set `weights=imagenet` to
  our backbone tf.keras.applications.InceptionV3 because it will complain the
  number of channels is not 3. We created this "inceptionv3_with_imagenet"
  model which has the same architecture, which we can then use our own
  "load_weights_to_model_with_different_channels" function to initiate an
  inceptionv3 model with any numbers of channels.

  The reason why this function is separate (instead of parameterized in the same
  implementation of inceptionv3) is to make it easier to read.

  Args:
    input_shape: a 3-tuple describing the input shape. The 3rd dimension is not
      used in this function. We always set that to 3 in this function.

  Returns:
    An InceptionV3-based model with 3 channels and init with `weights=imagenet`.
  """
  input_shape = list(input_shape)  # pyrefly: ignore[bad-assignment]
  input_shape = [input_shape[0], input_shape[1], 3]  # pyrefly: ignore[bad-assignment]

  backbone = tf.keras.applications.InceptionV3(
      include_top=False,
      weights='imagenet',
      input_shape=input_shape,
      classes=dv_constants.NUM_CLASSES,
      pooling='avg',
  )

  weight_decay = _DEFAULT_WEIGHT_DECAY
  backbone_drop_rate = _DEFAULT_BACKBONE_DROPOUT_RATE

  hid = tf.keras.layers.Dropout(backbone_drop_rate)(backbone.output)

  outputs = []
  outputs.append(build_classification_head(hid, l2=weight_decay))

  model = tf.keras.Model(
      inputs=backbone.input, outputs=outputs, name='inceptionv3'
  )
  model = add_l2_regularizers(model, tf.keras.layers.Conv2D, l2=weight_decay)

  return model


def inceptionv3(
    input_shape: Tuple[int, int, int],
    weights: Optional[str] = None,
    init_backbone_with_imagenet: bool = True,
    config: Optional[ml_collections.ConfigDict] = None,
) -> tf.keras.Model:
  """Returns an InceptionV3 architecture.

  See https://tensorflow.org/api_docs/python/tf/keras/applications/InceptionV3.

  Args:
    input_shape: a 3-tuple describing the input shape.
    weights: str. To initial weights from.
    init_backbone_with_imagenet: If True, get a model with InceptionV3 that has
      `weights='imagenet'` to start with. This will download a model. It should
      be set to False in unit tests, or when specific model weights will be
      loaded afterwards.
    config: a model configuration.

  Returns:
    An InceptionV3-based model.
  """
  backbone = tf.keras.applications.InceptionV3(
      include_top=False,
      weights=None,
      input_shape=input_shape,
      classes=dv_constants.NUM_CLASSES,
      pooling='avg',
  )

  if not weights and init_backbone_with_imagenet:
    logging.info('inceptionv3: Initiate backbone with imagenet (3 channels).')
    backbone = load_weights_to_model_with_different_channels(
        backbone, inceptionv3_with_imagenet(input_shape)
    )

  if config:
    weight_decay = getattr(config, 'weight_decay', _DEFAULT_WEIGHT_DECAY)
    backbone_dropout_rate = getattr(
        config, 'backbone_dropout_rate', _DEFAULT_BACKBONE_DROPOUT_RATE
    )
  else:
    weight_decay = _DEFAULT_WEIGHT_DECAY
    backbone_dropout_rate = _DEFAULT_BACKBONE_DROPOUT_RATE

  hid = tf.keras.layers.Dropout(backbone_dropout_rate)(backbone.output)

  inputs = backbone.input

  outputs = [build_classification_head(hid, l2=weight_decay)]

  model = tf.keras.Model(inputs=inputs, outputs=outputs, name='inceptionv3')

  # Reinitializing the model removes model.losses added using model.add_loss,
  # so it is important that they be added *after* calling tf.keras.Model
  model = add_l2_regularizers(model, tf.keras.layers.Conv2D, l2=weight_decay)

  model.summary()
  logging.info('Number of l2 regularizers: %s.', len(model.losses))

  if not weights:
    if not init_backbone_with_imagenet:
      logging.info('inceptionv3: No initial checkpoint specified.')
    return model

  weights_num_channels = num_channels_from_checkpoint(weights)
  # If the input weights have different number of channels, need some special
  # care:
  model_num_channels = input_shape[2]
  if weights_num_channels != model_num_channels:
    # This step is harder to do directly from `weights`, or even the Checkpoint
    # file format. So, create a `input_model` with expected #chanenls, load
    # the weights, and then post-process.
    # Improve later if possible: find a more readable alternative for this.
    weights_input_shape = list(input_shape)
    weights_input_shape[2] = weights_num_channels
    input_model = inceptionv3(
        tuple(weights_input_shape),  # pyrefly: ignore[bad-argument-type]
        weights,
        init_backbone_with_imagenet=False,
        config=config,
    )
    logging.info(
        'inceptionv3: Assigning weights from %s channels to %s channels',
        weights_num_channels,
        model_num_channels,
    )
    model = load_weights_to_model_with_different_channels(model, input_model)
    return model
  else:
    logging.info('inceptionv3: load_weights from checkpoint: %s', weights)
    model.load_weights(weights)
    return model


def print_model_summary(
    model: tf.keras.Model, input_shape: Tuple[int, int, int, int]
) -> None:
  """Runs a forward pass with dummy data then prints the model summary."""
  # Without calling this forward pass, we won't be able to print the summary.
  dummy_data = np.zeros(input_shape)
  _ = model(dummy_data)
  model.summary()


def create_state(
    config: ml_collections.ConfigDict,
    model_dir: str,
    model: tf.keras.Model,
    optimizer: tf.optimizers.Optimizer,
    strategy: tf.distribute.Strategy,
) -> tf.train.CheckpointManager:
  """Initializes a checkpoint manager, and restores a checkpoint if one exists.

  Args:
    config: Training configuration.
    model_dir: Where model is stored.
    model: a tf Model.
    optimizer: A tf Optimizer.
    strategy: Distribution strategy.

  Returns:
    The state as `tf.train.Checkpoint`. This includes the `model` (network),
    the `optimizer`, the `global_step`, and early stopping / best checkpoint
    tracking variables. Train and tune metrics are deliberately not included,
    so their accumulated counts never carry over a resume.
  """
  with strategy.scope():
    global_step = tf.Variable(
        0,
        trainable=False,
        name='global_step',
        dtype=tf.int64,
        aggregation=tf.VariableAggregation.ONLY_FIRST_REPLICA,
    )
    early_stopping = tf.Variable(
        0,
        trainable=False,
        name='early_stopping',
        dtype=tf.int64,
        aggregation=tf.VariableAggregation.ONLY_FIRST_REPLICA,
    )
    best_checkpoint_value = tf.Variable(
        0.0,
        trainable=False,
        name='best_checkpoint_value',
        dtype=tf.float32,
        aggregation=tf.VariableAggregation.ONLY_FIRST_REPLICA,
    )

    state = tf.train.Checkpoint(
        model,
        optimizer=optimizer,
        global_step=global_step,
        early_stopping=early_stopping,
        best_checkpoint_value=best_checkpoint_value,
    )

    ckpt_manager = tf.train.CheckpointManager(
        checkpoint=state,
        directory=model_dir,
        max_to_keep=None,
    )

    if ckpt_manager.latest_checkpoint:
      ckpt_manager.restore_or_initialize()
      logging.info(
          'Restored checkpoint %s at step=%s. Best %s=%s',
          os.path.basename(ckpt_manager.latest_checkpoint),
          state.global_step.numpy(),
          config.best_checkpoint_metric,
          state.best_checkpoint_value.numpy(),
      )
    else:
      logging.info('Initialized Checkpoint')

    return ckpt_manager


def get_model(
    config: ml_collections.ConfigDict,
) -> Union[tf.keras.Model, Callable[..., tf.keras.Model]]:
  if config.model_type == 'inception_v3':
    return inceptionv3
  else:
    raise ValueError('Unsupported model type.')


def get_activations_model(
    model: tf.keras.Model, layer_names: Sequence[str]
) -> tf.keras.Model:
  """Creates a Model that gets activations from a layer in an InceptionV3 model.

  Args:
    model: A DeepVariant InceptionV3 model, which is a
      keras.applications.InceptionV3 model (i.e., the backbone model from which
      activations will be extracted).
    layer_names: The name of the InceptionV3 layer from which to extract
      activations. Defaults to the 'mixed5' layer

  Returns:
    A model that takes the same inputs as the model and outputs the model's
    activations from the specified layer in the wrapped
    keras.applications.InceptionV3 model.
  """
  layer_outputs = {
      layer_name: model.get_layer(layer_name).output
      for layer_name in layer_names
  }
  return tf.keras.Model(inputs=model.input, outputs=layer_outputs)


def copy_checkpoint(
    src_checkpoint_name: str,
    dest_checkpoint_name: str,
):
  """Copies a checkpoint and example_info.json.

  Args:
    src_checkpoint_name: Path to checkpoint not including extensions.
    dest_checkpoint_name: Path to checkpoint not including extensions.

  Returns
    Nothing.
  """
  assert os.path.dirname(src_checkpoint_name) != dest_checkpoint_name
  example_info_json = os.path.join(
      os.path.dirname(src_checkpoint_name), 'example_info.json'
  )
  checkpoint_files = tf.io.gfile.glob(src_checkpoint_name + '*') + [
      example_info_json,
  ]

  dest_dir = os.path.dirname(dest_checkpoint_name)
  tf.io.gfile.makedirs(dest_dir)
  ckpt_basename = os.path.basename(src_checkpoint_name)
  checkpoint_pointer_content = (
      f'model_checkpoint_path: "{ckpt_basename}"\n'
      f'all_model_checkpoint_paths: "{ckpt_basename}"\n'
  )

  for path in checkpoint_files:
    output_fname = os.path.join(dest_dir, os.path.basename(path))
    tf.io.gfile.copy(
        path,
        output_fname,
        overwrite=True,
    )
  with tf.io.gfile.GFile(os.path.join(dest_dir, 'checkpoint'), 'w') as f:
    f.write(checkpoint_pointer_content)


_ACTIVE_ROW_SKIP_STANDARD_HEIGHT = 100
_ACTIVE_ROW_BUCKET_MAX_R = (38, 46, 58, 70, 100)
_ACTIVE_ROW_BUCKET_H1 = (49, 57, 69, 81, 100)
_REQUIRED_SKIP_LAYERS = (
    'mixed0',
    'classification',
)


def _get_stem_max_pooling_layers(
    model: tf.keras.Model,
) -> Optional[Tuple[tf.keras.layers.Layer, tf.keras.layers.Layer]]:
  """Returns the two stem MaxPooling2D layers preceding mixed0, or None."""
  stem_pools = []
  for layer in model.layers:
    if layer.name == 'mixed0':
      break
    if isinstance(layer, tf.keras.layers.MaxPooling2D):
      stem_pools.append(layer)
  if len(stem_pools) != 2:
    return None
  return stem_pools[0], stem_pools[1]


def can_use_active_row_skipping(
    model: Any, example_shape: Sequence[int]
) -> bool:
  """Returns True if model and input shape support 3-stage active-row skipping."""
  if not isinstance(model, tf.keras.Model):
    return False
  if (
      len(example_shape) != 3
      or example_shape[0] != _ACTIVE_ROW_SKIP_STANDARD_HEIGHT
  ):
    return False
  if hasattr(model.input, 'shape') and not isinstance(
      model.input, (list, tuple, dict)
  ):
    image_input = model.input
  else:
    return False
  if tuple(image_input.shape[1:]) != tuple(example_shape):
    return False
  for layer_name in _REQUIRED_SKIP_LAYERS:
    try:
      model.get_layer(layer_name)
    except ValueError:
      return False
  stem_pools = _get_stem_max_pooling_layers(model)
  if stem_pools is None:
    return False
  mp1_shape = stem_pools[0].output_shape
  mp2_shape = stem_pools[1].output_shape
  m0_shape = model.get_layer('mixed0').output_shape
  return mp1_shape[1] == 23 and mp2_shape[1] == 10 and m0_shape[1] == 10


def get_active_row_bucket_and_height(
    image: tf.Tensor,
) -> Tuple[tf.Tensor, tf.Tensor]:
  """Computes the active-row bucket index and required Stage-1 input height H1.

  Args:
    image: A 3D image tensor of shape [100, W, C], either raw uint8 (empty=0) or
      preprocessed float32 (empty=-1.0).

  Returns:
    A tuple (bucket_id, h1) where bucket_id is an int64 scalar in
    [0, len(_ACTIVE_ROW_BUCKET_H1) - 1] and h1 is an int32 scalar in
    _ACTIVE_ROW_BUCKET_H1.
  """
  if image.dtype == tf.uint8:
    empty_val = tf.constant(0, dtype=tf.uint8)
  else:
    empty_val = tf.constant(-1.0, dtype=image.dtype)
  row_active = tf.reduce_any(tf.not_equal(image, empty_val), axis=[1, 2])
  row_indices = tf.range(
      1, _ACTIVE_ROW_SKIP_STANDARD_HEIGHT + 1, dtype=tf.int32
  )
  active_r = tf.reduce_max(tf.where(row_active, row_indices, 0))
  thresholds = tf.constant(_ACTIVE_ROW_BUCKET_MAX_R[:-1], dtype=tf.int32)
  bucket_id = tf.reduce_sum(tf.cast(active_r > thresholds, tf.int64))
  h1_table = tf.constant(_ACTIVE_ROW_BUCKET_H1, dtype=tf.int32)
  h1 = h1_table[tf.cast(bucket_id, tf.int32)]
  return bucket_id, h1


def _apply_layers_between(
    model: tf.keras.Model,
    start_layer_name: str,
    end_layer_name: str,
    x_in: tf.Tensor,
    extra_tensors: Optional[Dict[str, tf.Tensor]] = None,
) -> tf.Tensor:
  """Applies model layers topologically from start_layer_name to end_layer_name."""
  tensors = {start_layer_name: x_in}
  if extra_tensors:
    tensors.update(extra_tensors)
  started = False
  for layer in model.layers:
    if layer.name == start_layer_name:
      started = True
      continue
    if not started:
      continue
    if layer.name in tensors:
      continue
    # pylint: disable=protected-access
    in_node = layer._inbound_nodes[0]
    if isinstance(in_node.input_tensors, list):
      layer_inputs = [
          tensors[t._keras_history.layer.name] for t in in_node.input_tensors
      ]
      out = layer(layer_inputs, training=False)
    else:
      t = in_node.input_tensors
      out = layer(tensors[t._keras_history.layer.name], training=False)
    # pylint: enable=protected-access
    tensors[layer.name] = out
    if layer.name == end_layer_name:
      return out
  raise ValueError(f'End layer {end_layer_name} not found in model.')


def build_active_row_skip_fns(
    model: tf.keras.Model,
    input_shape: Sequence[int],
) -> Dict[int, Callable[[Union[tf.Tensor, Dict[str, tf.Tensor]]], tf.Tensor]]:
  """Builds 3-stage active-row skipping forward callables keyed by input height H1.

  Given an example with at most R occupied rows (so rows R..99 are all -1.0):
  1. Stage 1 (`input -> max_pooling2d`, H=23): Only the top M1 = ceil((R+2)/4)
     rows depend on active rows. Feeding H1 = min(100, 4*M1 + 9) input rows
     produces M1 exact output rows (because 2*M1 + 2 at conv2d_2 is even, so
     3x3 stride-2 'valid' max_pooling2d ignores the single bottom row of
     conv2d_2 affected by 'same' padding).
  2. Stage 2 (`max_pooling2d -> max_pooling2d_1`, H=10): Only the top
     K = ceil((R+2)/8) rows depend on active rows, requiring min(23, 2*K + 3)
     rows from max_pooling2d (M1 computed rows + empty-image template rows).
  3. Stage 3 (`max_pooling2d_1 -> mixed0`, H=10): Only the top Km0 = min(10,
  K+2)
     rows depend on active rows, requiring min(10, Km0 + 2) rows from
     max_pooling2d_1 (K computed rows + empty-image template rows), after which
     empty-image template rows Km0..9 are concatenated at mixed0.

  Args:
    model: A DeepVariant InceptionV3 Keras model.
    input_shape: 3-tuple/list [H, W, C] with H == 100.

  Returns:
    A dict mapping each bucket height H1 in _ACTIVE_ROW_BUCKET_H1 to a callable
    that takes a batch of inputs (with image height H1) and returns the
    classification probabilities tensor [B, NUM_CLASSES].
  """
  h, w, c = input_shape[0], input_shape[1], input_shape[2]
  image_input = model.input
  image_input_layer_name = image_input._keras_history.layer.name  # pylint: disable=protected-access
  stem_pools = _get_stem_max_pooling_layers(model)
  if stem_pools is None:
    raise ValueError('Model does not have two stem MaxPooling2D layers.')
  mp1_layer_name = stem_pools[0].name
  mp2_layer_name = stem_pools[1].name

  empty_image = tf.fill([1, h, w, c], -1.0)
  raw_mp1 = _apply_layers_between(
      model, image_input_layer_name, mp1_layer_name, empty_image
  )
  raw_mp2 = _apply_layers_between(
      model, mp1_layer_name, mp2_layer_name, raw_mp1
  )
  raw_m0 = _apply_layers_between(model, mp2_layer_name, 'mixed0', raw_mp2)
  t_mp1 = tf.constant(raw_mp1.numpy(), dtype=tf.float32)
  t_mp2 = tf.constant(raw_mp2.numpy(), dtype=tf.float32)
  t_m0 = tf.constant(raw_m0.numpy(), dtype=tf.float32)

  m0_shape = model.get_layer('mixed0').output_shape
  m0_spec = tf.TensorSpec(
      shape=[None, m0_shape[1], m0_shape[2], m0_shape[3]], dtype=tf.float32
  )

  @tf.function(input_signature=[m0_spec], autograph=False)
  def _compiled_tail_tensor(m0):
    return _apply_layers_between(model, 'mixed0', 'classification', m0)

  def _run_tail(m0, unused_inputs):
    return _compiled_tail_tensor(m0)

  fns_by_h1 = {}
  for max_r, h1 in zip(_ACTIVE_ROW_BUCKET_MAX_R, _ACTIVE_ROW_BUCKET_H1):
    if max_r >= 100:

      @tf.function(
          input_signature=[
              tf.TensorSpec(shape=[None, h1, w, c], dtype=tf.float32)
          ],
          autograph=False,
      )
      def _compiled_full_stem(x_img):
        return _apply_layers_between(
            model, image_input_layer_name, 'mixed0', x_img
        )

      @tf.function(autograph=False)
      def _full_fn(inputs, stem_fn=_compiled_full_stem):
        x_img = inputs['image'] if isinstance(inputs, dict) else inputs
        return tf.cond(
            tf.equal(tf.shape(x_img)[0], 0),
            lambda: tf.zeros([0, dv_constants.NUM_CLASSES], dtype=tf.float32),
            lambda: _run_tail(stem_fn(x_img), inputs),
        )

      fns_by_h1[h1] = _full_fn
      continue

    m1 = min(23, math.ceil((max_r + 2) / 4))
    k = min(10, math.ceil((max_r + 2) / 8))
    km0 = min(10, k + 2)
    h_mp1_needed = min(23, 2 * k + 3)
    h_mp2_needed = min(10, km0 + 2)

    t_mp1_pad = t_mp1[:, m1:h_mp1_needed, :, :]
    t_mp2_pad = t_mp2[:, k:h_mp2_needed, :, :]
    t_m0_pad = t_m0[:, km0:10, :, :]

    def _make_bucket_fn(
        h1=h1,
        m1=m1,
        k=k,
        km0=km0,
        h_mp1_needed=h_mp1_needed,
        h_mp2_needed=h_mp2_needed,
        t_mp1_pad=t_mp1_pad,
        t_mp2_pad=t_mp2_pad,
        t_m0_pad=t_m0_pad,
    ):
      @tf.function(
          input_signature=[
              tf.TensorSpec(shape=[None, h1, w, c], dtype=tf.float32)
          ],
          autograph=False,
      )
      def _compiled_stem_fn(x_slice):
        b = tf.shape(x_slice)[0]
        mp1 = _apply_layers_between(
            model, image_input_layer_name, mp1_layer_name, x_slice
        )[:, :m1, :, :]
        if m1 < h_mp1_needed:
          mp1 = tf.concat([mp1, tf.repeat(t_mp1_pad, b, axis=0)], axis=1)

        mp2 = _apply_layers_between(model, mp1_layer_name, mp2_layer_name, mp1)[
            :, :k, :, :
        ]
        if k < h_mp2_needed:
          mp2 = tf.concat([mp2, tf.repeat(t_mp2_pad, b, axis=0)], axis=1)

        m0 = _apply_layers_between(model, mp2_layer_name, 'mixed0', mp2)
        if km0 < 10:
          m0 = tf.concat(
              [m0[:, :km0, :, :], tf.repeat(t_m0_pad, b, axis=0)], axis=1
          )
        return m0

      @tf.function(autograph=False)
      def _bucket_fn(inputs):
        x_img = inputs['image'] if isinstance(inputs, dict) else inputs
        return tf.cond(
            tf.equal(tf.shape(x_img)[0], 0),
            lambda: tf.zeros([0, dv_constants.NUM_CLASSES], dtype=tf.float32),
            lambda: _run_tail(_compiled_stem_fn(x_img), inputs),
        )

      return _bucket_fn

    fns_by_h1[h1] = _make_bucket_fn()

  return fns_by_h1
