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
r"""Train a DeepVariant Keras Model.
"""

import copy
import json
import math
import os
import re
import sys
from typing import Sequence

from absl import app
from absl import flags
from absl import logging
from clu import metric_writers
from clu import periodic_actions
import ml_collections
from ml_collections.config_flags import config_flags
import tensorflow as tf
from tensorflow.keras import mixed_precision

from deepvariant import data_providers
from deepvariant import dv_constants
from deepvariant import dv_utils
from deepvariant import keras_modeling
from deepvariant import metrics as metrics_lib
from deepvariant.protos import deepvariant_pb2
from official.modeling import optimization


_LEADER = flags.DEFINE_string(
    'leader',
    'local',
    (
        'The leader flag specifies the host-controller for TPU training. For '
        'training locally, use leader=local. If GPUs are available they will '
        'be detected automatically.'
    ),
)

_STRATEGY = flags.DEFINE_enum(
    'strategy',
    'mirrored',
    ['tpu', 'mirrored'],
    'The strategy to use.',
)

_EXPERIMENT_DIR = flags.DEFINE_string(
    'experiment_dir',
    None,
    (
        'The directory where the model weights, training/tuning summaries, '
        'and backup information are stored.'
    ),
)

_DEBUG = flags.DEFINE_bool(
    'debug', False, 'Run tensorflow eagerly in debug mode.'
)

config_flags.DEFINE_config_file('config', None)

FLAGS = flags.FLAGS


def roundup(n: int, nearest: int) -> int:
  """Rounds up an integer to the nearest value."""
  return int(math.ceil(n / float(nearest)) * nearest)


def _reset_metrics(metrics_list: Sequence[tf.keras.metrics.Metric]) -> None:
  """Resets the accumulated state of each metric in `metrics_list`."""
  for metric in metrics_list:
    metric.reset_states()


def _early_stopping_reached(counter: int, patience: int) -> bool:
  """Returns whether `counter` has reached a positive early stopping patience.

  Args:
    counter: Number of consecutive evaluations without improvement.
    patience: Number of consecutive evaluations without improvement after which
      training stops. Values <= 0 disable early stopping.
  """
  return patience > 0 and counter >= patience


def _update_early_stopping(
    counter: int, is_new_best: bool, patience: int
) -> tuple[int, bool]:
  """Updates the early stopping counter after an evaluation.

  Args:
    counter: Number of consecutive evaluations without improvement so far.
    is_new_best: Whether the current evaluation improved the best metric.
    patience: Number of consecutive evaluations without improvement after which
      training stops. Values <= 0 disable early stopping.

  Returns:
    The updated counter, and whether training should stop.
  """
  if is_new_best:
    return 0, False
  counter += 1
  return counter, _early_stopping_reached(counter, patience)


def compute_loss(
    loss_function: tf.keras.losses.Loss,
    probabilities: tf.Tensor,
    labels: tf.Tensor,
    sample_weight: tf.Tensor,
    model_losses: list[tf.Tensor] | None = None,
) -> tf.Tensor:
  """Computes average per-example loss scaled once by sample_weight."""
  per_example_loss = loss_function(y_pred=probabilities, y_true=labels)
  # We divide per-replica losses by global batch size and sum this value
  # across all replicas to compute average loss scaled by global batch size.
  loss = tf.nn.compute_average_loss(
      per_example_loss, sample_weight=sample_weight
  )
  if model_losses:
    loss += tf.nn.scale_regularization_loss(tf.add_n(model_losses))
  return loss


def train(config: ml_collections.ConfigDict):
  """Train a model."""
  logging.info('Running with debug=%s', _DEBUG.value)
  tf.config.run_functions_eagerly(_DEBUG.value)
  if _DEBUG.value:
    tf.data.experimental.enable_debug_mode()

  experiment_dir = _EXPERIMENT_DIR.value

  # Enable mixed precision if requested
  if config.use_mixed_precision and _STRATEGY.value == 'tpu':
    policy = 'mixed_bfloat16'
    mixed_precision.set_global_policy(policy)

  model_dir = f'{experiment_dir}/checkpoints'
  logging.info(
      'Use TPU at %s', _LEADER.value if _LEADER.value is not None else 'local'
  )
  logging.info('experiment_dir: %s', experiment_dir)
  logging.info('model_dir: %s', model_dir)
  if _STRATEGY.value == 'tpu':
    resolver = tf.distribute.cluster_resolver.TPUClusterResolver(
        tpu=_LEADER.value
    )
    tf.config.experimental_connect_to_cluster(resolver)
    tf.tpu.experimental.initialize_tpu_system(resolver)
    strategy = tf.distribute.TPUStrategy(resolver)
  elif _STRATEGY.value in ['mirrored']:
    strategy = tf.distribute.MirroredStrategy()
  else:
    raise ValueError(f'Unknown strategy: {_STRATEGY.value}')

  # Load config
  if config.dataset_dir:
    # make_examples_nf method for loading dataset example counts.
    train_dataset_config, tune_dataset_config = (
        data_providers.read_nf_dataset_config(
            config.dataset_dir,
        )
    )
  else:
    train_dataset_config = data_providers.read_dataset_config(
        config.train_dataset_pbtxt
    )

    tune_dataset_config = data_providers.read_dataset_config(
        config.tune_dataset_pbtxt
    )

  # Copy example_info.json to checkpoint path.
  model_example_info_path = os.path.join(
      experiment_dir, 'checkpoints', 'example_info.json'
  )
  first_tfrecord_path = train_dataset_config.tfrecord_path.split(',')[0]
  has_glob_or_shard = any(
      c in first_tfrecord_path for c in ('*', '?', '[', '@')
  )
  data_example_info_path = os.path.join(
      os.path.dirname(first_tfrecord_path),
      'example_info.json',
  )
  if not tf.io.gfile.exists(data_example_info_path):
    if not has_glob_or_shard and tf.io.gfile.exists(
        first_tfrecord_path + '.example_info.json'
    ):
      data_example_info_path = first_tfrecord_path + '.example_info.json'
    else:
      candidate_dir = (
          first_tfrecord_path
          if not has_glob_or_shard and tf.io.gfile.isdir(first_tfrecord_path)
          else os.path.dirname(first_tfrecord_path)
      )
      matches = tf.io.gfile.glob(
          os.path.join(candidate_dir, '*.example_info.json')
      )
      if matches:
        data_example_info_path = matches[0]
  if not tf.io.gfile.exists(data_example_info_path):
    raise FileNotFoundError(
        'example_info.json not found in directory'
        f' {os.path.dirname(first_tfrecord_path)}'
    )
  tf.io.gfile.makedirs(os.path.join(experiment_dir, 'checkpoints'))

  # Load in example_info.json, add ablation channels,
  # and copy to checkpoint path..
  example_info_json = json.load(tf.io.gfile.GFile(data_example_info_path, 'r'))
  raw_input_shape = tuple(example_info_json['shape'])
  input_shape = copy.copy(example_info_json['shape'])
  channel_indices = []
  if config.ablation_channels:
    ablation_channel_set = set()
    for channel in config.ablation_channels.split(','):
      if channel in dv_constants.STRING_TO_CHANNEL_ENUM:
        ablation_channel_set.add(dv_constants.STRING_TO_CHANNEL_ENUM[channel])
      else:
        raise ValueError(f'Unknown channel: {channel}')
      example_info_json['ablation_channels'] = list(ablation_channel_set)
    ablation_indices = [
        example_info_json['channels'].index(ablation_ch)
        for ablation_ch in ablation_channel_set
    ]
    for idx, _ in enumerate(example_info_json['channels']):
      if idx not in ablation_indices:
        channel_indices.append(idx)

    # Input shape is updated to initialize the model,
    # but the original shape is stored in example_info.json.
    # ablation happens during preprocessing.
    input_shape[2] = input_shape[2] - len(ablation_indices)
    logging.info('Input shape after channel ablation: %s', str(input_shape))
    logging.info('example_info_json: %s', str(example_info_json))

  with tf.io.gfile.GFile(model_example_info_path, 'w') as fout:
    fout.write(json.dumps(example_info_json))

  steps_per_epoch = train_dataset_config.num_examples // config.batch_size
  num_validation_examples = min(
      config.num_validation_examples, tune_dataset_config.num_examples
  )
  steps_per_tune = (
      num_validation_examples // config.batch_size
      or tune_dataset_config.num_examples // config.batch_size
  )
  if steps_per_tune == 0:
    steps_per_tune = 1

  if config.limit:
    steps_per_epoch = config.limit
    steps_per_tune = min(config.limit, steps_per_tune)

  # =========== #
  # Setup Model #
  # =========== #

  with strategy.scope():

    def _unpack_model_input(model_input: tf.Tensor) -> tf.Tensor:
      if model_input.dtype == tf.int32 and model_input.shape.rank == 1:
        flat_image_size = math.prod(raw_input_shape)
        batch_dim = (
            (model_input.shape[0] * 4) // flat_image_size
            if model_input.shape[0] is not None
            else -1
        )
        shifts = tf.constant([0, 8, 16, 24], dtype=tf.int32)
        model_input = tf.bitwise.bitwise_and(
            tf.bitwise.right_shift(tf.expand_dims(model_input, -1), shifts),
            0xFF,
        )
        return tf.reshape(model_input, (batch_dim, *raw_input_shape))
      if model_input.shape.rank == 2:
        batch_dim = model_input.shape[0] or -1
        return tf.reshape(model_input, (batch_dim, *raw_input_shape))
      return model_input

    model = keras_modeling.inceptionv3(
        input_shape=input_shape,
        weights=config.init_checkpoint,
        init_backbone_with_imagenet=config.init_backbone_with_imagenet,
        config=config,
    )

    ema_model = tf.keras.models.clone_model(
        model
    )  # Used to save ema checkpoints

    decay_steps = int(
        steps_per_epoch * config.learning_rate_num_epochs_per_decay
    )
    learning_rate = tf.keras.optimizers.schedules.ExponentialDecay(
        initial_learning_rate=config.learning_rate,
        decay_steps=decay_steps,
        decay_rate=config.learning_rate_decay_rate,
        staircase=True,
    )

    logging.info(
        'Exponential Decay:'
        ' initial_learning_rate=%s\n'
        ' decay_steps=%s\n'
        ' learning_rate_decay_rate=%s',
        config.learning_rate,
        decay_steps,
        config.learning_rate_decay_rate,
    )

    if config.warmup_steps > 0:
      warmup_learning_rate = config.learning_rate / 10
      logging.info(
          'Use LinearWarmup: \n warmup_steps=%s\n warmup_learning_rate=%s',
          config.warmup_steps,
          warmup_learning_rate,
      )
      learning_rate = optimization.LinearWarmup(
          # This is initial learning rate.
          warmup_learning_rate=warmup_learning_rate,
          after_warmup_lr_sched=learning_rate,
          warmup_steps=config.warmup_steps,
      )

    # Define Optimizer.
    if config.optimizer == 'adam':
      optimizer = tf.keras.optimizers.Adam(
          learning_rate=learning_rate,
          weight_decay=config.optimizer_weight_decay,
          adaptive_epsilon=config.adaptive_epsilon,
          beta_1=config.beta_1,
          beta_2=config.beta_2,
          use_ema=config.use_ema,
          ema_momentum=config.ema_momentum,
          ema_overwrite_frequency=None,
      )
    elif config.optimizer == 'rmsprop':
      optimizer = tf.keras.optimizers.RMSprop(
          learning_rate=learning_rate,
          rho=config.rho,
          momentum=config.momentum,
          epsilon=config.epsilon,
          use_ema=config.use_ema,
          ema_momentum=config.ema_momentum,
          weight_decay=config.optimizer_weight_decay,
      )
    elif config.optimizer == 'sgd':
      optimizer = tf.keras.optimizers.SGD(
          learning_rate=learning_rate,
          nesterov=True,
          momentum=config.momentum,
          use_ema=config.use_ema,
          ema_momentum=config.ema_momentum,
          weight_decay=config.optimizer_weight_decay,
      )
    else:
      raise ValueError(f'Unknown optimizer: {config.optimizer}')

    if config.use_ema:
      optimizer.build(model.trainable_variables)

    @tf.function
    def init_ema_weights():
      def _init_replica():
        for target, source in zip(ema_model.variables, model.variables):
          target.assign(source)

      strategy.run(_init_replica)

    @tf.function
    def sync_ema_weights():
      def _sync_replica():
        for target, source in zip(
            ema_model.non_trainable_variables, model.non_trainable_variables
        ):
          target.assign(source)
        for target, source in zip(
            ema_model.trainable_variables,
            optimizer._model_variables_moving_average,  # pylint: disable=protected-access
        ):
          target.assign(source)

      strategy.run(_sync_replica)

    if config.use_ema:
      init_ema_weights()

    # Define Loss Function.
    loss_function = tf.keras.losses.CategoricalCrossentropy(
        label_smoothing=config.label_smoothing,
        reduction=tf.keras.losses.Reduction.NONE,
    )

    def _prep_images(x, cast):
      def f(img):
        img = _unpack_model_input(img)
        if cast:
          img = dv_utils.maybe_cast_images_to_bfloat16(img, config)
        return dv_utils.preprocess_images(img, channel_indices)

      if isinstance(x, dict):
        return {**x, 'image': f(x['image'])}
      return f(x)

  @tf.function
  def distributed_train_step(iterator, num_steps):
    def run_train_step(inputs):
      model_input, labels, sample_weight, variant_type = inputs
      sample_weight = tf.cast(sample_weight, tf.float32)
      variant_type = tf.cast(variant_type, tf.float32)
      model_input = _prep_images(model_input, cast=True)
      labels = tf.squeeze(tf.one_hot(labels, dv_constants.NUM_CLASSES))
      with tf.GradientTape() as tape:
        probabilities = model(model_input, training=True)
        loss = compute_loss(
            loss_function=loss_function,
            probabilities=probabilities,
            labels=labels,
            sample_weight=sample_weight,
            model_losses=model.losses,
        )

      gradients = tape.gradient(loss, model.trainable_variables)
      optimizer.apply_gradients(zip(gradients, model.trainable_variables))
      train_loss = loss * strategy.num_replicas_in_sync

      for metric in train_metrics[:-1]:
        if metric.name.endswith('snp'):
          metric_sample_weights = tf.cast(
              tf.equal(
                  variant_type,
                  deepvariant_pb2.SampleOptions.VARIANT_TYPE_SNP,
              ),
              tf.float32,
          )
        elif metric.name.endswith('indel'):
          metric_sample_weights = tf.cast(
              tf.equal(
                  variant_type,
                  deepvariant_pb2.SampleOptions.VARIANT_TYPE_INDEL,
              ),
              tf.float32,
          )
        else:
          metric_sample_weights = None
        metric.update_state(
            y_pred=probabilities,
            y_true=labels,
            sample_weight=metric_sample_weights,
        )

      # Update state for overall loss metric
      train_metrics[-1].update_state(train_loss)

    for _ in tf.range(num_steps):
      strategy.run(run_train_step, args=(next(iterator),))
    state.global_step.assign_add(num_steps)

  @tf.function
  def distributed_tune_step(iterator, num_steps):
    def run_tune_step(tune_inputs):
      """Single non-distributed tune step."""
      model_input, labels, sample_weight, variant_type = tune_inputs
      sample_weight = tf.cast(sample_weight, tf.float32)
      variant_type = tf.cast(variant_type, tf.float32)
      model_input = _prep_images(model_input, cast=False)
      labels = tf.squeeze(tf.one_hot(labels, dv_constants.NUM_CLASSES))
      # The build_classification_head performs a softmax.
      if config.use_ema:
        probabilities = ema_model(model_input, training=False)
        model_losses = ema_model.losses
      else:
        probabilities = model(model_input, training=False)
        model_losses = model.losses
      loss = compute_loss(
          loss_function=loss_function,
          probabilities=probabilities,
          labels=labels,
          sample_weight=sample_weight,
          model_losses=model_losses,
      )
      tune_loss = loss * strategy.num_replicas_in_sync

      for metric in tune_metrics[:-1]:
        if metric.name.endswith('snp'):
          metric_sample_weights = tf.cast(
              tf.equal(
                  variant_type,
                  deepvariant_pb2.SampleOptions.VARIANT_TYPE_SNP,
              ),
              tf.float32,
          )
        elif metric.name.endswith('indel'):
          metric_sample_weights = tf.cast(
              tf.equal(
                  variant_type,
                  deepvariant_pb2.SampleOptions.VARIANT_TYPE_INDEL,
              ),
              tf.float32,
          )
        else:
          metric_sample_weights = None
        metric.update_state(
            y_pred=probabilities,
            y_true=labels,
            sample_weight=metric_sample_weights,
        )

      # Update state for overall loss metric
      tune_metrics[-1].update_state(tune_loss)

    for _ in tf.range(num_steps):
      strategy.run(run_tune_step, args=(next(iterator),))

  # ================= #
  # Setup Checkpoint  #
  # ================= #

  # The state object allows checkpointing of the model and associated variables
  # for the optimizer, step, and early stopping / best checkpoint tracking.
  pre_ema_checkpoint_path = os.path.join(model_dir, 'pre_ema')
  ema_checkpoint_path = os.path.join(model_dir, 'ema')
  # Define the set of checkpoints to be copied depending on ema status.
  if config.use_ema:
    use_checkpoint_path = ema_checkpoint_path
  else:
    use_checkpoint_path = pre_ema_checkpoint_path

  tf.io.gfile.makedirs(ema_checkpoint_path)
  tf.io.gfile.makedirs(pre_ema_checkpoint_path)

  tf.io.gfile.copy(
      model_example_info_path,
      os.path.join(use_checkpoint_path, 'example_info.json'),
      overwrite=True,
  )

  ckpt_manager = keras_modeling.create_state(
      config,
      pre_ema_checkpoint_path,
      model,
      optimizer,
      strategy,
  )
  state = ckpt_manager.checkpoint

  # Metrics are kept out of the checkpoint so their counts never survive a
  # resume.
  with strategy.scope():
    if getattr(config, 'use_lite_train_metrics', True):
      train_metrics = metrics_lib.create_lite_metrics(config)
    else:
      train_metrics = metrics_lib.create_metrics(config)
    tune_metrics = metrics_lib.create_metrics(config)

  # Persistent EMA checkpoint object: created once to avoid re-tracing model
  # variables on every save.
  ema_ckpt = tf.train.Checkpoint(ema_model) if config.use_ema else None
  checkpoint_options = tf.train.CheckpointOptions(
      enable_async=config.get('enable_async_checkpoint', False)
  )

  def save_checkpoints(train_step, checkpoint_metric_val, is_epoch_or_last):
    """Saves EMA and full resumption checkpoints directly to shared storage (CNS)."""
    # 1. Full state resumption checkpoint (model, optimizer, step, tracking).
    # Cut down to epoch boundaries and final step to eliminate heavy (261MB)
    # pauses during mid-epoch evaluation steps.
    if is_epoch_or_last:
      logging.info('Saving full state checkpoint to CNS at step %d', train_step)
      ckpt_manager.save(train_step, options=checkpoint_options)

    # 2. Fast EMA checkpoint: saved at every tune evaluation.
    if config.use_ema:
      ema_prefix = f'checkpoint-{train_step}-{checkpoint_metric_val:.5f}'
      ema_save_path = os.path.join(ema_checkpoint_path, ema_prefix)
      logging.info('Saving EMA checkpoint to CNS at %s', ema_save_path)
      assert ema_ckpt is not None
      ema_ckpt.save(ema_save_path, options=checkpoint_options)

  # ============== #
  # Setup Datasets #
  # ============== #
  train_ds = data_providers.input_fn(
      train_dataset_config.tfrecord_path,
      mode='train',
      strategy=strategy,
      config=config,
  )
  tune_ds = data_providers.input_fn(
      tune_dataset_config.tfrecord_path,
      mode='tune',
      strategy=strategy,
      config=config,
  )
  train_ds = iter(train_ds)
  num_train_steps = steps_per_epoch * config.num_epochs

  logging.info(
      (
          '\n\n'
          'Training Examples: %s\n'
          'Tune Examples: %s\n'
          'Batch Size: %s\n'
          'Epochs: %s\n'
          'Steps per epoch: %s\n'
          'Steps per tune: %s\n'
          'Num train steps: %s\n'
          'Steps per iter: %s\n'
          '\n'
      ),
      train_dataset_config.num_examples,
      tune_dataset_config.num_examples,
      config.batch_size,
      config.num_epochs,
      steps_per_epoch,
      steps_per_tune,
      num_train_steps,
      config.steps_per_iter,
  )

  if config.log_every_steps % config.steps_per_iter != 0:
    logging.warning(
        'log_every_steps should be a multiple of steps_per_iter. '
        'log_every_steps=%s, steps_per_iter=%s',
        config.log_every_steps,
        config.steps_per_iter,
    )
  if (
      config.tune_every_steps
      and config.tune_every_steps % config.steps_per_iter != 0
  ):
    logging.warning(
        'tune_every_steps should be a multiple of steps_per_iter. '
        'tune_every_steps=%s, steps_per_iter=%s',
        config.tune_every_steps,
        config.steps_per_iter,
    )

  # ============= #
  # Training Loop #
  # ============= #

  metric_writer = metric_writers.create_default_writer(
  )
  metric_writer.write_hparams(config.to_dict())
  report_progress = periodic_actions.ReportProgress(
      num_train_steps=num_train_steps,
      writer=metric_writer,
      every_secs=300,
      on_steps=[0, num_train_steps - 1],
  )

  with strategy.scope():

    def _get_tune_metrics_dict() -> dict[str, float]:
      metrics_dict = {
          f'tune/{x.name}': float(x.result().numpy()) for x in tune_metrics
      }
      return metrics_lib.add_somatic_metrics(
          metrics_dict,
          prefix='tune',
          is_somatic=config.get('is_somatic', False),
      )

    def get_checkpoint_metric(
        metrics_dict: dict[str, float] | None = None,
    ) -> float:
      """Returns the metric we are optimizing for."""
      if metrics_dict is None:
        metrics_dict = _get_tune_metrics_dict()
      if config.best_checkpoint_metric not in metrics_dict:
        raise ValueError(
            f'Unknown best_checkpoint_metric: {config.best_checkpoint_metric}.'
            f' Available metrics: {sorted(metrics_dict.keys())}'
        )
      return metrics_dict[config.best_checkpoint_metric]

    with metric_writers.ensure_flushes(metric_writer):

      def run_tune(
          train_step: int, epoch: int, steps_per_tune_run: int
      ) -> dict[str, float]:
        """Runs evaluation on held out eval set."""
        logging.info(
            'Running tune at step=%d epoch=%d',
            train_step,
            epoch,
        )
        # Clear counts left by the previous tune.
        _reset_metrics(tune_metrics)
        tune_iter = iter(tune_ds)
        for tune_step in range(0, steps_per_tune_run, config.steps_per_iter):
          with tf.profiler.experimental.Trace('tune', step_num=tune_step, _r=1):
            steps_this_iter = min(
                steps_per_tune_run - tune_step, config.steps_per_iter
            )
            if (
                tune_step
                % roundup(config.log_every_steps, config.steps_per_iter)
                == 0
            ):
              logging.info(
                  'Tune step %s / %s (%s%%)',
                  tune_step,
                  steps_per_tune_run,
                  round(float(tune_step) / float(steps_per_tune_run), 1)
                  * 100.0,
              )
            distributed_tune_step(
                tune_iter, tf.constant(steps_this_iter, dtype=tf.int64)
            )

        tune_metrics_dict = _get_tune_metrics_dict()
        metric_writer.write_scalars(
            train_step,
            tune_metrics_dict,
        )
        return tune_metrics_dict

      warmstart_checkpoint_metric = None
      for train_step in range(
          state.global_step.numpy(), num_train_steps, config.steps_per_iter
      ):
        # A run restored from the checkpoint written when early stopping
        # triggered should not train further.
        if _early_stopping_reached(
            int(state.early_stopping.numpy()), config.early_stopping_patience
        ):
          logging.info(
              'Early stop already reached in restored state (counter=%d,'
              ' patience=%d). Finalizing model weights.',
              int(state.early_stopping.numpy()),
              config.early_stopping_patience,
          )
          break

        # Calculate current epoch
        epoch = train_step // steps_per_epoch
        if train_step % roundup(steps_per_epoch, config.steps_per_iter) == 0:
          logging.info('Starting epoch %s', epoch)

        # If we are warmstarting, evaluate the model before beginning training.
        if train_step == 0 and (
            config.init_checkpoint or config.init_backbone_with_imagenet
        ):
          logging.info('Performing initial evaluation of warmstart model.')
          if config.use_ema:
            sync_ema_weights()
          warmstart_tune_metrics = run_tune(train_step, epoch, steps_per_tune)
          warmstart_checkpoint_metric = get_checkpoint_metric(
              warmstart_tune_metrics
          )
          logging.info(
              'Warmstart checkpoint initial metric: %s=%s',
              config.best_checkpoint_metric,
              warmstart_checkpoint_metric,
          )

        # ===== #
        # train #
        # ===== #
        # Calculate full train step.
        is_last_step = (
            roundup(train_step + 1, config.steps_per_iter) >= num_train_steps
        )
        if is_last_step:
          n_steps_iter = min(
              num_train_steps - train_step, config.steps_per_iter
          )
          logging.info(
              'Running last training step. n_steps remaining=%d', n_steps_iter
          )
        else:
          n_steps_iter = config.steps_per_iter

        with tf.profiler.experimental.Trace('train', step_num=train_step, _r=1):
          distributed_train_step(
              train_ds, tf.constant(n_steps_iter, dtype=tf.int64)
          )

          # Quick indication that training is happening.
          logging.log_first_n(
              logging.INFO, 'Finished training step %d.', 5, train_step
          )

        # Log metrics
        report_progress(train_step)

        if (
            train_step % roundup(config.log_every_steps, config.steps_per_iter)
            == 0
        ) or is_last_step:
          metrics_to_write = {
              f'train/{x.name}': float(x.result()) for x in train_metrics
          }
          metrics_lib.add_somatic_metrics(
              metrics_to_write,
              prefix='train',
              is_somatic=config.get('is_somatic', False),
          )
          if isinstance(
              optimizer.learning_rate, tf.distribute.DistributedValues
          ):
            current_learning_rate = optimizer.learning_rate.numpy()
          else:
            current_learning_rate = optimizer.learning_rate(train_step)
          metrics_to_write['train/learning_rate'] = current_learning_rate
          metrics_to_write['epoch'] = epoch
          metric_writer.write_scalars(
              train_step,
              metrics_to_write,
          )
          # Reset train metrics.
          for metric in train_metrics:
            metric.reset_states()

        # ==== #
        # tune #
        # ==== #
        # Run tune at every epoch, periodically, and at final step.
        if (
            (
                train_step > 0
                and train_step % roundup(steps_per_epoch, config.steps_per_iter)
                == 0
            )
            or (
                train_step > 0
                and config.tune_every_steps > 0
                and train_step
                % roundup(config.tune_every_steps, config.steps_per_iter)
                == 0
            )
            or is_last_step
        ):

          if config.use_ema:
            sync_ema_weights()

          tune_metrics_dict = run_tune(train_step, epoch, steps_per_tune)
          current_checkpoint_metric = get_checkpoint_metric(tune_metrics_dict)

          is_new_best = current_checkpoint_metric > state.best_checkpoint_value
          if is_new_best:
            logging.info(
                'Setting best_checkpoint_value to %s',
                current_checkpoint_metric,
            )
            state.best_checkpoint_value.assign(current_checkpoint_metric)
          else:
            logging.info(
                'No improvement: %s=%s <= previous best %s=%s',
                config.best_checkpoint_metric,
                current_checkpoint_metric,
                config.best_checkpoint_metric,
                state.best_checkpoint_value.numpy(),
            )

          # Update the early stopping counter before saving so the persisted
          # full-state checkpoint includes this evaluation.
          early_stopping_count, should_stop_early = _update_early_stopping(
              counter=int(state.early_stopping.numpy()),
              is_new_best=bool(is_new_best),
              patience=config.early_stopping_patience,
          )
          state.early_stopping.assign(early_stopping_count)
          logging.info(
              'Early stopping counter=%d (patience=%s) at step=%d epoch=%d',
              early_stopping_count,
              config.early_stopping_patience,
              train_step,
              epoch,
          )

          # Save checkpoint after best_checkpoint_value established.
          is_epoch_boundary = (
              train_step > 0
              and train_step % roundup(steps_per_epoch, config.steps_per_iter)
              == 0
          )
          save_checkpoints(
              train_step,
              current_checkpoint_metric,
              is_epoch_or_last=(
                  is_epoch_boundary or is_last_step or should_stop_early
              ),
          )

          if config.early_stopping_patience > 0:
            metric_writer.write_scalars(
                train_step,
                {'tune/early_stopping': early_stopping_count},
            )

          if should_stop_early:
            logging.info('Early Stop Reached. Finalizing model weights.')
            break

          if is_last_step:
            logging.info('Finalizing model weights.')
            break

    ckpt_manager.sync()
    if ema_ckpt is not None:
      ema_ckpt.sync()

    if not tf.train.latest_checkpoint(use_checkpoint_path):
      logging.info('No checkpoint found.')
      return

    logging.info('Saving model using saved_model format.')
    model.save(use_checkpoint_path, save_format='tf')


def main(unused_argv):
  keep_running = True
  while keep_running:
    try:
      train(FLAGS.config)
      keep_running = False  # Training completed successfully.
    except tf.errors.UnavailableError as error:
      logging.warning(
          'UnavailableError encountered during training: %s.', error
      )
      sys.exit(42)


if __name__ == '__main__':
  logging.set_verbosity(logging.INFO)
  app.run(main)
