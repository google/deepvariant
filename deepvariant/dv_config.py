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
"""Config for use with the custom training DeepVariant Loop."""

import ml_collections

# =============#
# Test Config #
# =============#

# pylint: disable=line-too-long


def get_test_config(config: ml_collections.ConfigDict):
  """Config parameters for test training."""

  # Config values to reduce the size and time for training
  config.batch_size = 4
  config.num_epochs = 2
  config.num_validation_examples = 1
  config.warmup_steps = 0
  config.limit = 50
  config.steps_per_iter = 4
  config.shuffle_buffer_elements = 50
  config.init_checkpoint = ''
  config.parse_batch_size = 4
  config.use_lite_train_metrics = True
  config.tune_prefetch_buffer_size = 4
  config.prefetch_buffer_size = 4
  config.block_length = 4
  config.shuffle_buffer_size = 50


# =====================#
# DeepVariant Configs #
# =====================#


def _get_wgs_common_config(config: ml_collections.ConfigDict):
  """Configures shared training and optimizer hyperparameters based on WGS.

  Sets common hyperparameters (batch size, epochs, learning rate schedule,
  SGD optimizer, EMA, regularization) shared between WGS and derived model
  architectures. Explicitly resets dataset_dir to empty so derived configs using
  dataset pbtxt files do not inadvertently inherit WGS datasets.

  Args:
    config: ml_collections.ConfigDict to populate with shared training
      parameters.
  """
  config.dataset_dir = ''
  # If set to 0, use full validation dataset.
  config.num_validation_examples = 150_000

  config.best_checkpoint_metric = 'tune/f1_weighted'
  config.batch_size = 16384
  config.num_epochs = 10

  # Optimizer hparams
  config.optimizer = 'sgd'
  config.momentum = 0.9
  config.use_ema = True
  config.ema_momentum = 0.99
  config.optimizer_weight_decay = 0.0

  config.weight_decay = 0.0001

  config.early_stopping_patience = 100
  config.learning_rate = 0.01
  config.learning_rate_num_epochs_per_decay = 2.25
  config.learning_rate_decay_rate = 0.9999
  config.warmup_steps = 0

  config.label_smoothing = 0.01
  config.backbone_dropout_rate = 0.2

  config.use_mixed_precision = False


def get_wgs_config(config: ml_collections.ConfigDict):
  """Config parameters for wgs training.

  Args:
    config: ml_collections.ConfigDict to populate with WGS training parameters.
  """
  _get_wgs_common_config(config)

  config.dataset_dir = '/path/to/your/examples'
  config.init_checkpoint = ''


def get_exome_config(config: ml_collections.ConfigDict):
  """Config parameters for exome training."""

  config.train_dataset_pbtxt = '/path/to/your/train.dataset_config.pbtxt'
  config.tune_dataset_pbtxt = '/path/to/your/tune.dataset_config.pbtxt'
  config.init_checkpoint = '/path/to/warmstart/checkpoint'
  # If set to 0, use full validation dataset.
  config.num_validation_examples = 0

  config.best_checkpoint_metric = 'tune/f1_weighted'
  config.batch_size = 16384
  config.num_epochs = 20

  # Optimizer hparams
  config.optimizer = 'sgd'
  config.momentum = 0.9
  config.use_ema = True
  config.ema_momentum = 0.99
  config.optimizer_weight_decay = 0.0

  config.weight_decay = 0.00001

  config.early_stopping_patience = 250
  config.learning_rate = 0.01
  config.learning_rate_num_epochs_per_decay = 2.25
  config.learning_rate_decay_rate = 0.5
  config.warmup_steps = 5000

  config.label_smoothing = 0.01
  config.backbone_dropout_rate = 0.2

  config.use_mixed_precision = False


def get_pacbio_config(config: ml_collections.ConfigDict):
  """Training parameters."""
  config.num_epochs = 20
  config.early_stopping_patience = 15
  config.num_validation_examples = 150_000
  config.include_snp_indel_metrics = True
  config.train_dataset_pbtxt = '/path/to/your/train.dataset_config.pbtxt'
  config.tune_dataset_pbtxt = '/path/to/your/tune.dataset_config.pbtxt'
  config.init_checkpoint = '/path/to/warmstart/checkpoint'

  config.best_checkpoint_metric = 'tune/categorical_accuracy'
  config.batch_size = 16384
  config.optimizer = 'adam'
  config.beta_1 = 0.9651804083266324
  config.beta_2 = 0.9665259112630292
  config.adaptive_epsilon = True
  config.weight_decay = 0.00004
  config.optimizer_weight_decay = 0.0

  config.learning_rate = 0.00008663001151624387
  config.learning_rate_num_epochs_per_decay = 2.66
  config.learning_rate_decay_rate = 0.8514735277962562
  config.warmup_steps = 0

  config.backbone_dropout_rate = 0.0

  # Exponential Moving Average
  config.use_ema = True
  config.ema_momentum = 0.991463134331829

  config.use_mixed_precision = True


def get_ont_config(config: ml_collections.ConfigDict):
  get_pacbio_config(config)
  config.train_dataset_pbtxt = '/path/to/your/train.dataset_config.pbtxt'
  config.tune_dataset_pbtxt = '/path/to/your/tune.dataset_config.pbtxt'
  config.init_checkpoint = ''


def get_hybrid_config(config: ml_collections.ConfigDict):
  """Training parameters."""
  config.num_epochs = 10
  config.num_validation_examples = 0
  config.train_dataset_pbtxt = '/path/to/your/train.dataset_config.pbtxt'
  config.tune_dataset_pbtxt = '/path/to/your/tune.dataset_config.pbtxt'
  config.init_checkpoint = '/path/to/warmstart/checkpoint'

  config.best_checkpoint_metric = 'tune/categorical_accuracy'
  config.batch_size = 16384
  config.optimizer = 'adam'
  config.beta_1 = 0.9651804083266324
  config.beta_2 = 0.9665259112630292
  config.adaptive_epsilon = True
  config.weight_decay = 0.00004
  config.optimizer_weight_decay = 0.0

  config.early_stopping_patience = 100
  config.learning_rate = 0.0001301058824747517
  config.learning_rate_num_epochs_per_decay = 2.66
  config.learning_rate_decay_rate = 0.9999
  config.warmup_steps = 0

  config.backbone_dropout_rate = 0.0

  # Exponential Moving Average
  config.use_ema = True
  config.ema_momentum = 0.991463134331829

  config.use_mixed_precision = False


def get_rnaseq_config(config: ml_collections.ConfigDict):
  """Config parameters for rnaseq training."""
  _get_wgs_common_config(config)
  config.train_dataset_pbtxt = '/path/to/your/train.dataset_config.pbtxt'
  config.tune_dataset_pbtxt = '/path/to/your/tune.dataset_config.pbtxt'
  config.init_checkpoint = '/path/to/warmstart/checkpoint'
  config.num_validation_examples = 150_000
  config.batch_size = (
      8192  # Use a smaller batch size because we are fine-tuning.
  )
  config.learning_rate = 0.0001
  config.learning_rate_num_epochs_per_decay = 3
  config.num_epochs = 5
  config.log_every_steps = 512
  config.tune_every_steps = 2048
  config.best_checkpoint_metric = 'tune/f1_weighted'
  # Optimizer hparams
  config.optimizer = 'sgd'
  config.momentum = 0.9
  config.use_ema = True
  config.ema_momentum = 0.99
  config.optimizer_weight_decay = 0.0001

  config.learning_rate = 0.00001
  config.learning_rate_decay_rate = 0.9999
  config.warmup_steps = 0
  config.weight_decay = 0.0001

  config.label_smoothing = 0.01
  config.backbone_dropout_rate = 0.2


# ====================================#
# Pangenome-aware DeepVariant Configs #
# ====================================#


def get_pangenome_wgs_config(config: ml_collections.ConfigDict):
  """Config parameters for pangenome-aware wgs training."""
  _get_wgs_common_config(config)
  config.train_dataset_pbtxt = '/path/to/your/train.dataset_config.pbtxt'
  config.tune_dataset_pbtxt = '/path/to/your/tune.dataset_config.pbtxt'
  # If set to 0, use full validation dataset.


# =====================#
# DeepSomatic Configs #
# =====================#


def get_deepsomatic_wgs_config(config: ml_collections.ConfigDict):
  """Config parameters for deepsomatic_wgs."""
  config.train_dataset_pbtxt = ''
  config.tune_dataset_pbtxt = ''
  config.dataset_dir = '/path/to/your/examples'
  config.init_checkpoint = ''
  config.adaptive_epsilon = True
  config.best_checkpoint_metric = 'tune/f1_homalt'
  config.class_weights = '1,1,1'
  config.beta_1 = 0.9651804083266324
  config.beta_2 = 0.9665259112630292
  config.ema_momentum = 0.991463134331829
  config.label_smoothing = 0.000001
  config.early_stopping_patience = 10
  config.optimizer = 'adam'
  config.weight_decay = 0.00004
  config.use_mixed_precision = True
  config.learning_rate = 0.00009483389877395854
  config.learning_rate_decay_rate = 0.5
  config.warmup_steps = 10000
  config.num_epochs = 20
  config.num_validation_examples = 3_000_000
  config.tune_every_steps = 0
  config.shuffle_buffer_elements = 0
  config.shuffle_buffer_size = 8192


def get_deepsomatic_wes_tumor_only_config(
    config: ml_collections.ConfigDict,
):
  """Config parameters for WES_TUMOR_ONLY training."""
  _get_wgs_common_config(config)
  config.best_checkpoint_metric = 'tune/f1_homalt'
  # Exome Dataset
  config.train_dataset_pbtxt = '/path/to/your/train.dataset_config.pbtxt'
  config.tune_dataset_pbtxt = '/path/to/your/tune.dataset_config.pbtxt'
  config.init_checkpoint = ''
  config.num_epochs = 100
  config.early_stopping_patience = 50
  config.class_weights = '1,1,100'
  config.learning_rate = 0.000009120108596883167
  config.learning_rate_decay_rate = 0.8799173585418989
  config.warmup_steps = 7590


def get_deepsomatic_wes_config(
    config: ml_collections.ConfigDict,
):
  """Config parameters for DeepSomatic WES training."""
  # Exome Dataset
  config.train_dataset_pbtxt = '/path/to/your/train.dataset_config.pbtxt'
  config.tune_dataset_pbtxt = '/path/to/your/tune.dataset_config.pbtxt'
  config.init_checkpoint = ''
  config.adaptive_epsilon = True  # necessary when using adam optimizer
  config.best_checkpoint_metric = 'tune/f1_homalt'
  config.beta_1 = 0.9651804083266324  # necessary when using adam optimizer
  config.beta_2 = 0.9665259112630292  # necessary when using adam optimizer
  config.early_stopping_patience = 10
  config.ema_momentum = 0.991463134331829
  config.learning_rate = 0.0013699439419246591
  config.learning_rate_decay_rate = 0.8311741723269322
  config.learning_rate_num_epochs_per_decay = 2.25
  config.num_epochs = 100
  config.num_validation_examples = 150000
  config.optimizer = 'adam'
  config.warmup_steps = 3159


def get_deepsomatic_pacbio_tumor_normal_config(
    config: ml_collections.ConfigDict,
):
  """Training parameters for PacBio tumor-normal."""
  config.train_dataset_pbtxt = ''
  config.tune_dataset_pbtxt = ''
  config.dataset_dir = '/path/to/your/examples'
  config.init_checkpoint = ''

  # Increase batch size to 32768 to increase compute
  # duration relative to infeed overhead.
  config.batch_size = 32768
  # Shuffle buffer set to 0 to completely eliminate host RAM cache overhead
  # (records are already globally shuffled during dataset staging).
  config.shuffle_buffer_elements = 0
  config.shuffle_buffer_size = 8192
  config.best_checkpoint_metric = 'tune/f1_homalt'
  config.class_weights = '1,1,1'
  # Increase num_epochs to 20 and use early_stopping_patience to stop earlier
  # when validation metric (tune/f1_homalt) plateaus.
  config.num_epochs = 20
  config.num_validation_examples = 0
  config.optimizer = 'adam'
  config.beta_1 = 0.9651804083266324
  config.beta_2 = 0.9665259112630292
  config.adaptive_epsilon = True
  config.weight_decay = 0.00004
  config.optimizer_weight_decay = 0.0

  config.early_stopping_patience = 10
  config.learning_rate = 0.00004850252247279374
  config.learning_rate_num_epochs_per_decay = 2.66
  config.learning_rate_decay_rate = 0.8011670994484517
  config.warmup_steps = 2000

  config.backbone_dropout_rate = 0.0

  # Exponential Moving Average
  config.use_ema = True
  config.ema_momentum = 0.991463134331829

  # Enable bfloat16 mixed precision.
  config.use_mixed_precision = True

  # Increase input_read_threads from 8 to 16 to increase file interleaving
  # and prefetching for large (9-10 channel) PacBio records across multi-host
  # workers.
  config.input_read_threads = 16

  # Increase steps_per_iter from 128 to 256 to amortize host-worker
  # synchronization overhead without altering log_every_steps (1280).
  config.steps_per_iter = 256

  # Set tune_every_steps = 0 to evaluate once per epoch at epoch boundaries
  # (avoids duplicate evaluations within the same epoch).
  config.tune_every_steps = 0

  # Increase prefetch_buffer_bytes from 16MB to 128MB to allow deeper read-ahead
  # per TFRecord shard.
  config.prefetch_buffer_bytes = 128 * 1000 * 1000
  config.prefetch_buffer_size = 16


def get_deepsomatic_ont_tumor_normal_config(config: ml_collections.ConfigDict):
  """Training parameters for ONT tumor-normal.

  Intentionally inherits training efficiency improvements (bfloat16, 32k batch
  size, tune_every_steps=0, prefetch buffer) from the PacBio tumor-normal
  config, sharing the same multi-channel long-read training strategy.

  Args:
    config: ml_collections.ConfigDict to populate.
  """
  get_deepsomatic_pacbio_tumor_normal_config(config)
  config.train_dataset_pbtxt = ''
  config.tune_dataset_pbtxt = ''
  config.dataset_dir = '/path/to/your/examples'
  config.init_checkpoint = ''
  config.best_checkpoint_metric = 'tune/f1_homalt_snp_indel_macro'
  config.class_weights = '1,1,0.20'
  config.indel_class_weights = '1,1,0.40'
  config.learning_rate = 0.000142470074125792
  config.learning_rate_decay_rate = 0.5
  config.warmup_steps = 2000
  config.backbone_dropout_rate = 0.1
  config.num_epochs = 20
  config.early_stopping_patience = 8
  config.num_validation_examples = 0
  config.tune_every_steps = 0
  config.shuffle_buffer_size = 16384


def get_deepsomatic_pacbio_tumor_only_config(config: ml_collections.ConfigDict):
  """Config parameters for PacBio (tumor-only) training."""
  get_pacbio_config(config)
  config.train_dataset_pbtxt = ''
  config.tune_dataset_pbtxt = ''
  config.dataset_dir = '/path/to/your/examples'
  config.init_checkpoint = ''
  config.best_checkpoint_metric = 'tune/f1_homalt_snp_indel_macro'
  config.class_weights = '1,1,4'
  config.indel_class_weights = '1,1,4'
  config.num_epochs = 25
  config.early_stopping_patience = 8
  config.tune_every_steps = 0
  config.num_validation_examples = 10_000_000
  config.learning_rate = 0.0006471224532617727
  config.learning_rate_decay_rate = 0.85
  config.warmup_steps = 3086
  config.backbone_dropout_rate = 0.15
  config.optimizer_weight_decay = 0.0001
  config.label_smoothing = 1e-6
  config.shuffle_buffer_size = 16384


def get_deepsomatic_ont_tumor_only_config(config: ml_collections.ConfigDict):
  """Config parameters for ONT (tumor-only) training."""
  get_deepsomatic_pacbio_tumor_only_config(config)
  config.train_dataset_pbtxt = ''
  config.tune_dataset_pbtxt = ''
  config.dataset_dir = '/path/to/your/examples'
  config.init_checkpoint = '/path/to/warmstart/checkpoint'
  config.best_checkpoint_metric = 'tune/f1_homalt_snp_indel_macro'
  config.class_weights = '1,1,4'
  config.indel_class_weights = '1,1,3'
  config.num_epochs = 25
  config.early_stopping_patience = 8
  config.tune_every_steps = 0
  config.num_validation_examples = 5_000_000
  config.learning_rate = 0.00018
  config.learning_rate_decay_rate = 0.85
  config.warmup_steps = 1000
  config.ema_momentum = 0.999
  config.backbone_dropout_rate = 0.2
  config.optimizer_weight_decay = 0.0
  config.label_smoothing = 0.01
  config.shuffle_buffer_size = 16384


def get_deepsomatic_wgs_tumor_only_config(config: ml_collections.ConfigDict):
  """Config parameters for WGS (tumor-only) training."""
  _get_wgs_common_config(config)
  config.train_dataset_pbtxt = ''
  config.tune_dataset_pbtxt = ''
  config.dataset_dir = '/path/to/your/examples'
  config.init_checkpoint = '/path/to/warmstart/checkpoint'
  config.best_checkpoint_metric = 'tune/f1_homalt_snp_indel_macro'
  config.class_weights = '1,1,3'
  config.indel_class_weights = '1,1,4'
  config.num_epochs = 12
  config.early_stopping_patience = 8
  config.tune_every_steps = 0
  config.num_validation_examples = 10_000_000
  config.learning_rate = 0.002
  config.learning_rate_decay_rate = 0.85
  config.warmup_steps = 1000
  config.ema_momentum = 0.999
  config.backbone_dropout_rate = 0.15
  config.label_smoothing = 0.01
  config.use_mixed_precision = True
  config.shuffle_buffer_size = 16384


def get_deepsomatic_wgs_ffpe_config(
    config: ml_collections.ConfigDict,
):
  """Config parameters for FFPE_WGS (tumor-normal) training."""
  _get_wgs_common_config(config)
  config.train_dataset_pbtxt = '/path/to/your/train.dataset_config.pbtxt'
  config.tune_dataset_pbtxt = '/path/to/your/tune.dataset_config.pbtxt'
  config.init_checkpoint = ''
  config.best_checkpoint_metric = 'tune/f1_homalt'
  config.early_stopping_patience = 8
  config.num_epochs = 22


def get_deepsomatic_wes_ffpe_config(
    config: ml_collections.ConfigDict,
):
  """Config parameters for wgs training."""
  _get_wgs_common_config(config)
  config.best_checkpoint_metric = 'tune/f1_homalt'
  # Exome Dataset
  config.train_dataset_pbtxt = '/path/to/your/train.dataset_config.pbtxt'
  config.tune_dataset_pbtxt = '/path/to/your/tune.dataset_config.pbtxt'
  config.init_checkpoint = ''
  config.num_epochs = 80
  config.early_stopping_patience = 10


def get_deepsomatic_ffpe_wgs_tumor_only_config(
    config: ml_collections.ConfigDict,
):
  """Config parameters for FFPE_WGS_TUMOR_ONLY training."""
  _get_wgs_common_config(config)
  config.best_checkpoint_metric = 'tune/f1_homalt'
  config.class_weights = '1,1,100'
  config.train_dataset_pbtxt = '/path/to/your/train.dataset_config.pbtxt'
  config.tune_dataset_pbtxt = '/path/to/your/tune.dataset_config.pbtxt'
  config.num_epochs = 50
  config.early_stopping_patience = 10
  config.use_mixed_precision = True


def get_deepsomatic_ffpe_wes_tumor_only_config(
    config: ml_collections.ConfigDict,
):
  """Config parameters for FFPE_WES_TUMOR_ONLY training."""
  _get_wgs_common_config(config)
  config.best_checkpoint_metric = 'tune/f1_homalt'
  config.class_weights = '1,1,100'
  config.num_epochs = 80
  config.early_stopping_patience = 10
  config.use_mixed_precision = True
  config.train_dataset_pbtxt = '/path/to/your/train.dataset_config.pbtxt'
  config.tune_dataset_pbtxt = '/path/to/your/tune.dataset_config.pbtxt'
  config.init_checkpoint = '/path/to/warmstart/checkpoint'


# =============#
# Base Config #
# =============#


def get_config(config_name: str) -> ml_collections.ConfigDict:
  """Training parameters."""
  config = ml_collections.ConfigDict()

  if config_name and '+' in config_name:
    config_name, alt_mode = config_name.split('+')
  else:
    alt_mode = None

  config.alt_mode = alt_mode
  config.is_somatic = bool(config_name and 'deepsomatic' in config_name)

  config.model_type = 'inception_v3'
  config.trial = 0  # Used to allow for replicates during training.

  # Default Dataset
  config.dataset_dir = ''  # make_examples_nf method for specifying dataset.
  if config.is_somatic:
    # DeepSomatic splits: train: chr2-20,chrX, tune: chr21,22, test: chr1
    config.train_regions = ','.join(
        [f'chr{i}' for i in range(2, 21)] + ['chrX']
    )
    config.tune_regions = 'chr21,chr22'
  else:
    # Germline splits: train: chr1-19,chrX,chrY, tune: chr21,22, test: chr20
    config.train_regions = ','.join(
        [f'chr{i}' for i in range(1, 20)] + ['chrX', 'chrY']
    )
    config.tune_regions = 'chr21,chr22'

  config.train_dataset_pbtxt = ''
  config.tune_dataset_pbtxt = ''

  config.best_checkpoint_metric = 'tune/f1_weighted'
  config.batch_size = 16384
  config.num_epochs = 10
  config.num_validation_examples = 1500000
  config.optimizer = 'rmsprop'

  config.use_ema = True
  config.use_mixed_precision = False
  config.tpu_casts_images_to_bfloat16 = False

  config.denovo_enabled = False
  # class_weights can be specified as a comma-delimited string of weights
  # for each class: e.g. 1,1,10 or 1,1,1
  config.class_weights = ''
  # indel_class_weights can be specified as a comma-delimited string of weights
  # for indel examples (variant_type == 2): e.g. 1,1,6. If empty, falls back to
  # class_weights.
  config.indel_class_weights = ''
  config.include_snp_indel_metrics = True

  config.ablation_channels = ''

  # Training hyperparameters
  config.learning_rate = 0.001
  config.learning_rate_num_epochs_per_decay = 2.0
  config.learning_rate_decay_rate = 0.947
  config.average_decay = 0.999
  config.label_smoothing = 1e-6
  config.rho = 0.9
  config.momentum = 0.9
  config.epsilon = 1.0
  config.warmup_steps = 10_000
  config.init_checkpoint = ''
  config.init_backbone_with_imagenet = False
  config.best_checkpoint_metric = 'tune/f1_weighted'
  config.weight_decay = 0.00004
  config.backbone_dropout_rate = 0.2
  # Stop training when this many consecutive evaluations yield no improvement.
  config.early_stopping_patience = 250

  # Optimizer params
  config.optimizer_weight_decay = 0.0
  config.ema_momentum = 0.99

  # An 'iter' refers to a group of train/tune steps run in succession.
  config.steps_per_iter = 256

  # TensorBoard Options
  config.log_every_steps = 1_280
  # Tuning happens at every epoch. The frequency can be increased here.
  # Use 0 to disable.
  config.tune_every_steps = 8192

  # Data Pipeline Options
  config.prefetch_buffer_bytes = 16 * 1000 * 1000
  config.prefetch_buffer_size = 16
  config.shuffle_buffer_elements = 50_000
  config.input_read_threads = 8
  config.block_length = 64
  config.parse_batch_size = 64
  config.use_lite_train_metrics = True
  config.tune_prefetch_buffer_size = 16
  config.enable_async_checkpoint = True
  config.shuffle_buffer_size = 8192

  # Placeholder value for limiting training examples. 0=No limit.
  config.limit = 0

  # If True, exclude examples whose variant has FALLBACK_LABELED set,
  # i.e. examples where joint labeling fell back to individual labeling.
  config.exclude_fallback_labeled = False
  config.flatten_images = True
  config.adaptive_epsilon = True

  if config_name == 'wgs':
    get_wgs_config(config)
  elif config_name == 'exome':
    get_exome_config(config)
  elif config_name == 'pacbio':
    get_pacbio_config(config)
  elif config_name == 'ont':
    get_ont_config(config)
  elif config_name == 'hybrid':
    get_hybrid_config(config)
  elif config_name == 'rnaseq':
    get_rnaseq_config(config)
  elif config_name == 'pangenome_wgs':
    get_pangenome_wgs_config(config)
  elif config_name == 'deepsomatic_wgs':
    get_deepsomatic_wgs_config(config)
  elif config_name == 'deepsomatic_hybrid':
    get_deepsomatic_hybrid_config(config)
  elif config_name == 'deepsomatic_wgs_tumor_only':
    get_deepsomatic_wgs_tumor_only_config(config)
  elif config_name == 'deepsomatic_wes':
    get_deepsomatic_wes_config(config)
  elif config_name == 'deepsomatic_wes_tumor_only':
    get_deepsomatic_wes_tumor_only_config(config)
  elif config_name == 'deepsomatic_wgs_ffpe':
    get_deepsomatic_wgs_ffpe_config(config)
  elif config_name == 'deepsomatic_wes_ffpe':
    get_deepsomatic_wes_ffpe_config(config)
  elif config_name == 'deepsomatic_pacbio_tumor_normal':
    get_deepsomatic_pacbio_tumor_normal_config(config)
  elif config_name == 'deepsomatic_ont_tumor_normal':
    get_deepsomatic_ont_tumor_normal_config(config)
  elif config_name == 'deepsomatic_pacbio_tumor_only':
    get_deepsomatic_pacbio_tumor_only_config(config)
  elif config_name == 'deepsomatic_ont_tumor_only':
    get_deepsomatic_ont_tumor_only_config(config)
  elif config_name == 'deepsomatic_ffpe_wgs_tumor_only':
    get_deepsomatic_ffpe_wgs_tumor_only_config(config)
  elif config_name == 'deepsomatic_ffpe_wes_tumor_only':
    get_deepsomatic_ffpe_wes_tumor_only_config(config)
  elif config_name == 'base':
    # Use the base config.
    pass
  else:
    raise ValueError(f'Unknown config_name: {config_name}')

  if config.alt_mode == 'test':
    config.alt_mode = 'test'
    get_test_config(config)

  return config
