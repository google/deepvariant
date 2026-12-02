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
"""Runs all 3 steps to go from input DNA reads to output VCF/gVCF files.

This script is used to run pangenome-aware DeepVariant, which is a variation of
DeepVariant.
If you want to access more flags that are available in
`make_examples_pangenome_aware_dv`, `call_variants`, and `postprocess_variants`,
you can also call them separately using the binaries in the Docker image.
"""

from collections.abc import Mapping
import enum
import os
import subprocess
import sys
import tempfile
from typing import Any, Optional

from absl import app
from absl import flags
from absl import logging
import tensorflow as tf

try:
  import runner_utils
except ModuleNotFoundError:
  from scripts import runner_utils

FLAGS = flags.FLAGS


class ModelType(enum.Enum):
  WGS = 'WGS'
  WES = 'WES'
  PACBIO = 'PACBIO'


# Required flags.
_MODEL_TYPE = flags.DEFINE_enum(
    'model_type',
    None,
    [m.value for m in ModelType],
    (
        'Required. Type of model to use for variant calling. Set this flag to'
        ' use the default model associated with each type, and it will set'
        ' necessary flags corresponding to each model. If you want to use a'
        ' customized model, add --customized_model flag in addition to this'
        ' flag.'
    ),
)
_REF = flags.DEFINE_string(
    'ref',
    None,
    (
        'Required. Genome reference to use. Must have an associated FAI index'
        ' as well. Supports text or gzipped references. Should match the'
        ' reference used to align the BAM file provided to --reads.'
    ),
)
_READS = flags.DEFINE_string(
    'reads',
    None,
    (
        'Required. Aligned, sorted, indexed BAM file containing the reads we'
        ' want to call. Should be aligned to a reference genome compatible with'
        ' --ref.'
    ),
)
_PANGENOME = flags.DEFINE_string(
    'pangenome',
    None,
    (
        'Required. Pangenome haplotypes to aid the variant calling process.'
        ' Must be a pangenome GBZ file (.gbz) or a GBZ-base SQLite database'
        ' file (.gbz.db or .db).'
    ),
)
_OUTPUT_VCF = flags.DEFINE_string(
    'output_vcf', None, 'Required. Path where we should write VCF file.'
)
# Optional flags.
_HAPLOID_CONTIGS = flags.DEFINE_string(
    'haploid_contigs',
    None,
    (
        'Optional list of non autosomal chromosomes. For all listed'
        ' chromosomes, HET probabilities are not considered. For samples with'
        ' XY karyotype it is expected to set --haploid_contigs="chrX,chrY" for'
        ' GRCh38 and --haploid_contigs="X,Y" for GRCh37. For samples with'
        ' XX karyotype --haploid_contigs flag should not be used.'
    ),
)

_PAR_REGIONS = flags.DEFINE_string(
    'par_regions_bed',
    None,
    (
        'Optional BED file containing Human Pseudoautosomal Region (PAR)'
        ' regions. This should be specific to the reference used. For example'
        ' GRCh38 PAR bed file would be different from GRCh37 bed file. Regions'
        ' in this bed file are treated as diploid, effectively subtracting them'
        ' from the --haploid_contigs.'
    ),
)
_DRY_RUN = flags.DEFINE_boolean(
    'dry_run',
    False,
    'Optional. If True, only prints out commands without executing them.',
)
_INTERMEDIATE_RESULTS_DIR = flags.DEFINE_string(
    'intermediate_results_dir',
    None,
    (
        'Optional. If specified, this should be an existing '
        'directory that is visible insider docker, and will be '
        'used to to store intermediate outputs.'
    ),
)
_LOGGING_DIR = flags.DEFINE_string(
    'logging_dir',
    None,
    (
        'Optional. Directory where we should write log files '
        'for each stage and optionally runtime reports.'
    ),
)
_RUNTIME_REPORT = flags.DEFINE_boolean(
    'runtime_report',
    False,
    (
        'Output make_examples_pangenome_aware_dv runtime metrics '
        'and create a visual runtime report using runtime_by_region_vis. '
        'Only works with --logging_dir.'
    ),
)
_VERSION = flags.DEFINE_boolean(
    'version',
    None,
    'Optional. If true, print out version number and exit.',
    allow_hide_cpp=True,
)

# Optional flags for call_variants.
_CUSTOMIZED_MODEL = flags.DEFINE_string(
    'customized_model',
    None,
    (
        'Optional. A path to a model checkpoint to load for the `call_variants`'
        ' step. If not set, the default for each --model_type will be used'
    ),
)
_DISABLE_SMALL_MODEL = flags.DEFINE_boolean(
    'disable_small_model',
    False,
    'Optional. Disable the use of the small model to call variants during '
    'the `make_examples` step.',
)
_CUSTOMIZED_SMALL_MODEL = flags.DEFINE_string(
    'customized_small_model',
    None,
    (
        'Optional. A path to a small model checkpoint to call variants during '
        'the `make_examples` step.'
    ),
)
# Optional flags for make_examples_pangenome_aware_dv.
_NUM_SHARDS = flags.DEFINE_integer(
    'num_shards',
    1,
    'Optional. Number of shards for make_examples_pangenome_aware_dv step.',
)
_NUM_CALL_VARIANTS_SHARDS = flags.DEFINE_integer(
    'num_call_variants_shards',
    1,
    'Optional. Number of parallel tasks to use for call_variants. Defaults to 1'
    ' (single-process call_variants). If > 1, call_variants runs with'
    ' GNU parallel across multiple processes on CPU.',
)
_REGIONS = flags.DEFINE_string(
    'regions',
    None,
    (
        'Optional. Space-separated list of regions we want to process. Elements'
        ' can be region literals (e.g., chr20:10-20) or paths to BED/BEDPE'
        ' files.'
    ),
)
_SAMPLE_NAME_READS = flags.DEFINE_string(
    'sample_name_reads',
    None,
    (
        'Sample name for reads to use for our sample_name in the output'
        ' Variant/DeepVariantCall protos. If not specified, will be inferred'
        ' from the header information from --reads.'
    ),
)
_SAMPLE_NAME_PANGENOME = flags.DEFINE_string(
    'sample_name_pangenome',
    'hprc_v1.1',
    (
        'Sample name for pangenome panel to use for our sample_name in the'
        ' output Variant/DeepVariantCall protos.'
    ),
)
_REF_NAME_PANGENOME = flags.DEFINE_string(
    'ref_name_pangenome',
    'GRCh38',
    (
        'The name of the reference genome in the pangenome GBZ or .gbz.db file.'
        ' This reference should match the reference used for the reads. This'
        ' flag is added since the exact name assigned to the pangenome'
        ' reference can be different from the name of the reference fasta used'
        ' for the reads.'
    ),
)
_MAKE_EXAMPLES_EXTRA_ARGS = flags.DEFINE_string(
    'make_examples_extra_args',
    None,
    (
        'A comma-separated list of flag_name=flag_value. "flag_name" has to be'
        ' valid flags for make_examples_pangenome_aware_dv.py. If the '
        'flag_value is boolean, it has to be flag_name=true or flag_name=false.'
    ),
)
_CALL_VARIANTS_EXTRA_ARGS = flags.DEFINE_string(
    'call_variants_extra_args',
    None,
    (
        'A comma-separated list of flag_name=flag_value. "flag_name" has to be'
        ' valid flags for call_variants.py. If the flag_value is boolean, it'
        ' has to be flag_name=true or flag_name=false.'
    ),
)
# Optional flag for postprocess variants
_POSTPROCESS_CPUS = flags.DEFINE_integer(
    'postprocess_cpus',
    None,
    'Optional. Number of cpus to use during'
    ' postprocess_variants. Set to 0 to disable multiprocessing. Default is'
    ' None which sets to num_shards.',
)
_POSTPROCESS_VARIANTS_EXTRA_ARGS = flags.DEFINE_string(
    'postprocess_variants_extra_args',
    None,
    (
        'A comma-separated list of flag_name=flag_value. "flag_name" has to be'
        ' valid flags for postprocess_variants.py. If the flag_value is'
        ' boolean, it has to be flag_name=true or flag_name=false.'
    ),
)

# Optional flags for postprocess_variants.
_OUTPUT_GVCF = flags.DEFINE_string(
    'output_gvcf', None, 'Optional. Path where we should write gVCF file.'
)
_PHASE_VCF = flags.DEFINE_boolean(
    'phase_vcf',
    False,
    'Optional. If true, emit phasing information in the VCF output.',
)

# Optional flags for vcf_stats_report.
_VCF_STATS_REPORT = flags.DEFINE_boolean(
    'vcf_stats_report',
    False,
    (
        'Optional. Output a visual report (HTML) of '
        'statistics about the output VCF.'
    ),
)
_REPORT_TITLE = flags.DEFINE_string(
    'report_title',
    None,
    (
        'Optional. Title for the VCF stats report (HTML).'
        'If not provided, the title will be the sample name.'
    ),
)

# Optional flags for pangenome GBZ-base (.gbz.db) and deprecated shared-memory
# flags.
_GBZ_SHARED_MEMORY_NAME = flags.DEFINE_string(
    'gbz_shared_memory_name',
    None,
    (
        'Deprecated and ignored (GBZ-base SQLite database is now always used'
        ' instead of shared memory).'
    ),
)

_GBZ_SHARED_MEMORY_SIZE_GB = flags.DEFINE_integer(
    'gbz_shared_memory_size_gb',
    12,
    (
        'Deprecated and ignored (GBZ-base SQLite database is now always used'
        ' instead of shared memory).'
    ),
)

_USE_GBZ_BASE = flags.DEFINE_boolean(
    'use_gbz_base',
    True,
    (
        'Deprecated (GBZ-base is now always used). If True, use GbzBaseReader'
        ' with an on-disk SQLite database (.gbz.db).'
    ),
)

_GBZ_BASE_DB = flags.DEFINE_string(
    'gbz_base_db',
    None,
    (
        'Optional. Path to the GBZ-base SQLite database file (.gbz.db or .db)'
        ' to use or construct for a .gbz --pangenome. Defaults to'
        ' <pangenome>.db if unset.'
    ),
)

MODEL_TYPE_MAP = {
    'WGS': '/opt/models/pangenome_aware_deepvariant/wgs',
    'WES': '/opt/models/pangenome_aware_deepvariant/wes',
}


# Current release version of DeepVariant.
# Should be the same in dv_vcf_constants.py.
DEEP_VARIANT_VERSION = '1.11.0'


def _is_quoted(value):
  if value.startswith('"') and value.endswith('"'):
    return True
  if value.startswith("'") and value.endswith("'"):
    return True
  return False


def _add_quotes(value):
  if isinstance(value, str) and _is_quoted(value):
    return value
  return '"{}"'.format(value)


def trim_suffix(string: str, suffix: str) -> str:
  if string.endswith(suffix):
    return string[: -len(suffix)]
  else:
    return string


def _extra_args_to_dict(extra_args: str) -> dict[str, Any]:
  """Parses comma-separated list of flag_name=flag_value to dict."""
  args_dict = {}
  if extra_args is None:
    return args_dict
  for extra_arg in extra_args.split(','):
    flag_name, flag_value = extra_arg.split('=')
    flag_name = flag_name.strip('-')
    # Check for boolean values.
    if flag_value.lower() == 'true':
      flag_value = True
    elif flag_value.lower() == 'false':
      flag_value = False
    args_dict[flag_name] = flag_value
  return args_dict


def _extend_command_by_args_dict(command, extra_args):
  """Adds `extra_args` to the command string."""
  for key in sorted(extra_args):
    value = extra_args[key]
    if value is None:
      continue
    if isinstance(value, bool):
      added_arg = '' if value else 'no'
      added_arg += key
      command.extend(['--' + added_arg])
    else:
      command.extend(['--' + key, _add_quotes(value)])
  return command


def _update_kwargs_with_warning(kwargs, extra_args):
  """Updates `kwargs` with `extra_args`; gives a warning if values changed."""
  for k, v in extra_args.items():
    if k in kwargs:
      if kwargs[k] != v:
        print(
            '\nWarning: --{} is previously set to {}, now to {}.'.format(
                k, kwargs[k], v
            )
        )
    kwargs[k] = v
  return kwargs


def _validate_pangenome_flag(
    pangenome: str | None,
    gbz_base_db: str | None = None,
) -> None:
  """Validates that --pangenome is a single .gbz or .db (.gbz.db) file.

  Args:
    pangenome: Value of the --pangenome flag to validate, or None.
    gbz_base_db: Value of the --gbz_base_db flag, or None.

  Raises:
    ValueError: If `pangenome` is not None and is empty, contains multiple
      comma-separated paths, does not end with `.gbz` or `.db`, or ends with
      `.db` while `gbz_base_db` is also set.
  """
  if pangenome is not None and (
      ',' in pangenome or not pangenome.endswith(('.gbz', '.db'))
  ):
    raise ValueError(
        f'Unsupported --pangenome file {pangenome!r}. Expected a .gbz or'
        ' .gbz.db (or .db) file.'
    )
  if pangenome is not None and pangenome.endswith('.db') and gbz_base_db:
    raise ValueError(
        '--gbz_base_db cannot be set when --pangenome already ends with .db'
        ' (e.g. .gbz.db).'
    )


def construct_gbz_base_db_command(
    gbz: str,
    db_path: str,
) -> tuple[str, str | None]:
  """Returns a construct_gbz_base_db (command, logfile) for subprocess.

  Args:
    gbz: Input pangenome GBZ file path.
    db_path: Output GBZ-base SQLite database file path.

  Returns:
    (string, Optional[string]) A command to run, and a log file to output to.
  """
  command = [
      'time',
      runner_utils.bin_path(
          'construct_gbz_base_db', 'gbz_base/construct_gbz_base_db'
      ),
  ]
  command.extend(['--gbz_path', '"{}"'.format(gbz)])
  command.extend(['--db_path', '"{}"'.format(db_path)])

  logfile = None
  if _LOGGING_DIR.value:
    logfile = '{}/construct_gbz_base_db.log'.format(_LOGGING_DIR.value)
  return (' '.join(command), logfile)


def make_examples_pangenome_aware_dv_command(
    ref: str,
    reads: str,
    pangenome: str,
    examples: str,
    model_ckpt: str,
    extra_args: Optional[str],
    haploid_contigs: Optional[str] = None,
    par_regions_bed: Optional[str] = None,
    runtime_by_region_path: Optional[str] = None,
    output_local_read_phasing: Optional[str] = None,
    model_ckpt_json: Optional[str] = None,
    calling_flags: Mapping[str, Any] | None = None,
    **kwargs,
) -> tuple[str, Optional[str]]:
  """Returns a make_examples_pangenome_aware_dv (command, logfile) for subprocess.

  Args:
    ref: Input FASTA file.
    reads: Input BAM file.
    pangenome: Input pangenome file (GBZ .gbz or GBZ-base .gbz.db / .db).
    examples: Output tfrecord file containing tensorflow.Example files.
    model_ckpt: Path to the TensorFlow model checkpoint.
    extra_args: Comma-separated list of flag_name=flag_value.
    haploid_contigs: Optional list of non autosomal chromosomes.
    par_regions_bed: Optional BED file containing Human Pseudoautosomal Region
      (PAR) regions.
    runtime_by_region_path: Output path for runtime by region metrics.
    output_local_read_phasing: Output path for local read phasing TSV files.
    model_ckpt_json: Optional path to `model.example_info.json`.
    calling_flags: Optional pre-parsed `flags_for_calling` mapping from
      `model_ckpt_json`.
    **kwargs: Additional arguments to pass in for
      make_examples_pangenome_aware_dv.

  Returns:
    (string, string) A command to run, and a log file to output to.
  """
  command = [
      'time',
      'seq 0 {} |'.format(_NUM_SHARDS.value - 1),
      'parallel -q --halt 2 --line-buffer',
      runner_utils.bin_path('make_examples_pangenome_aware_dv'),
  ]
  command.extend(['--mode', 'calling'])
  command.extend(['--ref', '"{}"'.format(ref)])
  command.extend(['--reads', '"{}"'.format(reads)])
  command.extend(['--pangenome', '"{}"'.format(pangenome)])
  command.extend(['--examples', '"{}"'.format(examples)])
  command.extend(['--checkpoint', '"{}"'.format(model_ckpt)])

  if runtime_by_region_path is not None:
    command.extend(
        ['--runtime_by_region', '"{}"'.format(runtime_by_region_path)]
    )

  if output_local_read_phasing is not None:
    command.extend([
        '--output_local_read_phasing',
        '"{}"'.format(output_local_read_phasing),
    ])
    command.extend(['--output_phase_info'])

  if haploid_contigs is not None:
    command.extend(['--haploid_contigs', '"{}"'.format(haploid_contigs)])
  if par_regions_bed is not None:
    command.extend(['--par_regions_bed', '"{}"'.format(par_regions_bed)])

  special_args = {}
  # Starting from v1.10.0, the args for make_examples in calling mode are
  # defined in the model.example_info.json file corresponding to each model
  # type.
  # Small model args (model path, GQ thresholds) are in model.example_info.json
  # as well. Here we only enable/disable the small model, and handle a
  # customized small model if one is specified.
  if calling_flags is None:
    calling_flags = runner_utils.get_calling_flags_from_json(
        model_ckpt_json, tf.io.gfile
    )
  runner_utils.set_small_model_config(
      special_args,
      _DISABLE_SMALL_MODEL.value,
      _CUSTOMIZED_SMALL_MODEL.value,
      calling_flags,
      track_ref_reads_for_customized=True,
  )
  # Read the pangenome from the on-disk GBZ-base SQLite database.
  if pangenome is not None:
    special_args['use_gbz_base'] = True
    if _GBZ_BASE_DB.value:
      special_args['gbz_base_db'] = _GBZ_BASE_DB.value
  kwargs = _update_kwargs_with_warning(kwargs, special_args)

  # Extend the command with all items in kwargs and extra_args.
  kwargs = _update_kwargs_with_warning(kwargs, _extra_args_to_dict(extra_args))  # pyrefly: ignore[bad-argument-type]
  command = _extend_command_by_args_dict(command, kwargs)

  command.extend(['--task {}'])
  logfile = None
  if _LOGGING_DIR.value:
    logfile = '{}/make_examples_pangenome_aware_dv.log'.format(
        _LOGGING_DIR.value
    )
  return (' '.join(command), logfile)


def call_variants_command(
    outfile: str,
    examples: str,
    model_ckpt: str,
    extra_args: str,
    num_shards: int = 1,
) -> tuple[str, Optional[str]]:
  """Returns a call_variants (command, logfile) for subprocess.

  Args:
    outfile: Output tfrecord file where CallVariantsOutput records will be
      written.
    examples: Input tfrecord file containing candidate example tfrecords.
    model_ckpt: Path to the model checkpoint.
    extra_args: Comma-separated list of flag_name=flag_value passed to
      call_variants.
    num_shards: Number of parallel shards for call_variants.

  Returns:
    (string, string) A command to run, and a log file to output to.

  Raises:
    RuntimeError: If extra_args requests use_openvino, which is not installed
      in the Docker image.
  """
  binary_name = 'call_variants'
  if num_shards > 1:
    command = [
        'time',
        f'seq 0 {num_shards - 1} |',
        'parallel -q --halt 2 --line-buffer',
        runner_utils.bin_path(binary_name),
    ]
    command.extend(['--outfile', '"{}"'.format(outfile)])
    command.extend(['--examples', '"{}"'.format(examples)])
    command.extend(['--checkpoint', '"{}"'.format(model_ckpt)])
    command.extend(['--num_tasks', f'"{num_shards}"'])
    command.extend(['--task_id {}'])
  else:
    command = ['time', runner_utils.bin_path(binary_name)]
    command.extend(['--outfile', '"{}"'.format(outfile)])
    command.extend(['--examples', '"{}"'.format(examples)])
    command.extend(['--checkpoint', '"{}"'.format(model_ckpt)])
  if extra_args and 'use_openvino' in extra_args:
    raise RuntimeError(
        'OpenVINO is not installed by default in DeepVariant '
        'Docker images. Please rerun without use_openvino flag.'
    )
  # Extend the command with all items in extra_args.
  command = _extend_command_by_args_dict(
      command, _extra_args_to_dict(extra_args)
  )
  logfile = None
  if _LOGGING_DIR.value:
    logfile = '{}/{}.log'.format(_LOGGING_DIR.value, binary_name)
  return (' '.join(command), logfile)


def postprocess_variants_command(
    ref: str,
    infile: str,
    outfile: str,
    small_model_cvo_records: str,
    extra_args: str,
    haploid_contigs: Optional[str] = None,
    par_regions_bed: Optional[str] = None,
    model_ckpt_json: str | None = None,
    use_small_model: bool = False,
    **kwargs,
) -> tuple[str, Optional[str]]:
  """Returns a postprocess_variants (command, logfile) for subprocess.

  Args:
    ref: Input FASTA file.
    infile: Input call_variants output tfrecord file.
    outfile: Output VCF file.
    small_model_cvo_records: Small model call_variants outputs written by
      make_examples. Only passed on if the small model is enabled.
    extra_args: Comma-separated list of flag_name=flag_value.
    haploid_contigs: Optional list of non autosomal chromosomes.
    par_regions_bed: Optional BED file containing Human Pseudoautosomal Region
      (PAR) regions.
    model_ckpt_json: Path to the model.example_info.json paired with the model
      used for calling, or None. If set, it is passed as --checkpoint_json so
      that postprocess_variants applies the model's flags_for_postprocessing
      (e.g. multiallelic_mode).
    use_small_model: True if the small model is enabled.
    **kwargs: Additional arguments to pass in for postprocess_variants.

  Returns:
    (string, string) A command to run, and a log file to output to.
  """
  cpus = _POSTPROCESS_CPUS.value
  if cpus is None:
    cpus = _NUM_SHARDS.value
    # WES does not benefit from multiprocessing.
    if ModelType(_MODEL_TYPE.value) == ModelType.WES:
      cpus = 0
  command = ['time', runner_utils.bin_path('postprocess_variants')]
  command.extend(['--ref', '"{}"'.format(ref)])
  command.extend(['--infile', '"{}"'.format(infile)])
  command.extend(['--outfile', '"{}"'.format(outfile)])
  command.extend(['--cpus', '"{}"'.format(cpus)])
  if model_ckpt_json:
    command.extend(['--checkpoint_json', '"{}"'.format(model_ckpt_json)])
  if use_small_model:
    command.extend(
        ['--small_model_cvo_records', '"{}"'.format(small_model_cvo_records)]
    )

  if haploid_contigs is not None:
    command.extend(['--haploid_contigs', '"{}"'.format(haploid_contigs)])
  if par_regions_bed is not None:
    command.extend(['--par_regions_bed', '"{}"'.format(par_regions_bed)])

  # Extend the command with all items in kwargs and extra_args.
  kwargs = _update_kwargs_with_warning(kwargs, _extra_args_to_dict(extra_args))
  command = _extend_command_by_args_dict(command, kwargs)
  logfile = None
  if _LOGGING_DIR.value:
    logfile = '{}/postprocess_variants.log'.format(_LOGGING_DIR.value)
  return (' '.join(command), logfile)


def vcf_stats_report_command(
    vcf_path: str, title: Optional[str] = None
) -> tuple[str, Optional[str]]:
  """Returns a vcf_stats_report (command, logfile) for subprocess.

  Args:
    vcf_path: Path to VCF, which will be passed to --input_vcf and
      suffix-trimmed for --outfile_base.
    title: Passed straight to command unless it's None.

  Returns:
    [command string for subprocess, optional log directory path]
  """
  command = ['time', runner_utils.bin_path('vcf_stats_report')]
  command.extend(['--input_vcf', '"{}"'.format(vcf_path)])
  outfile_base = trim_suffix(trim_suffix(vcf_path, '.gz'), '.vcf')
  command.extend(['--outfile_base', '"{}"'.format(outfile_base)])
  if title is not None:
    command.extend(['--title', '"{}"'.format(title)])

  logfile = None
  if _LOGGING_DIR.value:
    logfile = '{}/vcf_stats_report.log'.format(_LOGGING_DIR.value)
  return (' '.join(command), logfile)


def runtime_by_region_vis_command(
    runtime_by_region_path: str, title: str = 'DeepVariant'
) -> tuple[str, None]:
  """Returns a runtime_by_region_vis (command, logfile=None) for subprocess."""
  runtime_report = os.path.join(  # pyrefly: ignore[no-matching-overload]
      _LOGGING_DIR.value, 'make_examples_runtime_by_region_report.html'
  )

  command = ['time', runner_utils.bin_path('runtime_by_region_vis')]
  command.extend(['--input', '"{}"'.format(runtime_by_region_path)])
  command.extend(['--title', '"{}"'.format(title)])
  command.extend(['--output', '"{}"'.format(runtime_report)])

  return (' '.join(command), None)


def check_or_create_intermediate_results_dir(
    intermediate_results_dir: Optional[str],
) -> str:
  """Checks or creates the path to the directory for intermediate results."""
  if intermediate_results_dir is None:
    intermediate_results_dir = tempfile.mkdtemp()
  if not os.path.isdir(intermediate_results_dir):
    logging.info(
        'Creating a directory for intermediate results in %s',
        intermediate_results_dir,
    )
    os.makedirs(intermediate_results_dir)
  else:
    logging.info(
        'Re-using the directory for intermediate results in %s',
        intermediate_results_dir,
    )
  return intermediate_results_dir


def check_flags():
  """Additional logic to make sure flags are set appropriately."""
  _validate_pangenome_flag(_PANGENOME.value, _GBZ_BASE_DB.value)
  if _CUSTOMIZED_MODEL.value is not None:
    logging.info(
        'Loading from customized model %s and model type is %s',
        _CUSTOMIZED_MODEL.value,
        _MODEL_TYPE.value,
    )
    if get_model_ckpt_json(_CUSTOMIZED_MODEL.value) is None:
      raise RuntimeError(
          'Unable to find model.example_info.json in the model directory:'
          ' Starting from v1.10.0, the model file needs to have a'
          ' corresponding model.example_info.json file. You can see'
          f' gs://deepvariant/models/DeepVariant/{DEEP_VARIANT_VERSION}/savedmodels/deepvariant.*.savedmodel/model.example_info.json'
          ' as examples. The best way is to consult the people who trained the'
          ' model to understand what flags should be used for make_examples.'
      )
  if _CUSTOMIZED_SMALL_MODEL.value is not None:
    logging.info(
        (
            'You set --customized_small_model. Instead of using the default'
            ' small model for %s, `make_examples` will load %s* instead.'
            ' Other small model flags (e.g. GQ thresholds and'
            ' small_model_vaf_context_window_size) still come from'
            ' model.example_info.json, or make_examples defaults if unset'
            ' there. Override them via make_examples_extra_args if your'
            ' small model needs different values.'
        ),
        _MODEL_TYPE.value,
        _CUSTOMIZED_SMALL_MODEL.value,
    )


def get_model_ckpt(model_type: str, customized_model: Optional[str]) -> str:
  """Return the path to the model checkpoint based on the input args."""
  if customized_model is not None:
    return customized_model
  else:
    return runner_utils.rebase_path(
        MODEL_TYPE_MAP[model_type],
        runner_utils.DEFAULT_MODELS_PATH,
        'DV_MODELS_PATH',
    )


def get_model_ckpt_json(model_ckpt: str) -> str | None:
  """Returns the model.example_info.json paired with `model_ckpt`, if it exists.

  Mirrors the lookup in run_deepvariant.py: if `model_ckpt` is a directory
  (e.g. a SavedModel), the file is expected inside it. Otherwise `model_ckpt`
  is treated as a checkpoint prefix and the file is expected in its parent
  directory.

  Args:
    model_ckpt: Path to a SavedModel directory or a checkpoint prefix.

  Returns:
    Path to the model.example_info.json, or None if the file does not exist.
  """
  if tf.io.gfile.isdir(model_ckpt):
    model_dir = model_ckpt
  else:
    model_dir = os.path.dirname(model_ckpt)
  model_ckpt_json = os.path.join(model_dir, 'model.example_info.json')
  if tf.io.gfile.exists(model_ckpt_json):
    return model_ckpt_json
  return None


def create_all_commands_and_logfiles(
    intermediate_results_dir: str, used_in_test: bool = False
) -> list[tuple[str, Optional[str]]]:
  """Creates 3 (command, logfile) to be executed later."""
  if not used_in_test:
    check_flags()
  commands = []
  # make_examples_pangenome_aware_dv
  nonvariant_site_tfrecord_path = None
  local_read_phasing_tsv_files = None
  if _PHASE_VCF.value:
    local_read_phasing_tsv_files = os.path.join(
        intermediate_results_dir, f'read-phasing_debug@{_NUM_SHARDS.value}.tsv'
    )
  if _OUTPUT_GVCF.value is not None:
    nonvariant_site_tfrecord_path = os.path.join(
        intermediate_results_dir,
        'gvcf.tfrecord@{}.gz'.format(_NUM_SHARDS.value),
    )

  examples = os.path.join(
      intermediate_results_dir,
      'make_examples_pangenome_aware_dv.tfrecord@{}.gz'.format(
          _NUM_SHARDS.value
      ),
  )
  small_model_cvo_records = os.path.join(
      intermediate_results_dir,
      'make_examples_pangenome_aware_dv_call_variant_outputs.tfrecord@{}.gz'
      .format(_NUM_SHARDS.value),
  )

  if _LOGGING_DIR.value and _RUNTIME_REPORT.value:
    runtime_directory = os.path.join(
        _LOGGING_DIR.value, 'make_examples_runtime_by_region'
    )
    if not os.path.isdir(runtime_directory):
      logging.info(
          'Creating a make_examples_pangenome_aware_dv runtime by region'
          ' directory in %s',
          runtime_directory,
      )
      os.makedirs(runtime_directory)
    # The path to runtime metrics output is sharded just like the examples.
    runtime_by_region_path = os.path.join(
        runtime_directory,
        'make_examples_runtime@{}.tsv'.format(_NUM_SHARDS.value),
    )
  else:
    runtime_by_region_path = None

  # Construct the GBZ-base SQLite database from a .gbz pangenome if the target
  # database file does not already exist on disk.
  if _PANGENOME.value is not None and _PANGENOME.value.endswith('.gbz'):
    db_path = _GBZ_BASE_DB.value or _PANGENOME.value
    if not db_path.endswith('.db'):
      db_path = f'{db_path}.db'
    # If the directory is read-only, make_examples builds the .db in a temp dir.
    db_dir = os.path.dirname(os.path.abspath(db_path))
    if not os.path.exists(db_path) and os.access(db_dir, os.W_OK):
      commands.append(
          construct_gbz_base_db_command(gbz=_PANGENOME.value, db_path=db_path)
      )
  if _MODEL_TYPE.value is None:
    raise ValueError('model_type is required.')
  model_ckpt = get_model_ckpt(_MODEL_TYPE.value, _CUSTOMIZED_MODEL.value)
  model_ckpt_json = get_model_ckpt_json(model_ckpt)
  calling_flags = runner_utils.get_calling_flags_from_json(
      model_ckpt_json, tf.io.gfile
  )
  use_small_model = runner_utils.use_small_model(
      _DISABLE_SMALL_MODEL.value, _CUSTOMIZED_SMALL_MODEL.value, calling_flags
  )
  commands.append(
      make_examples_pangenome_aware_dv_command(
          ref=_REF.value,  # pyrefly: ignore[bad-argument-type]
          reads=_READS.value,  # pyrefly: ignore[bad-argument-type]
          pangenome=_PANGENOME.value,  # pyrefly: ignore[bad-argument-type]
          examples=examples,
          model_ckpt=model_ckpt,
          extra_args=_MAKE_EXAMPLES_EXTRA_ARGS.value,
          haploid_contigs=_HAPLOID_CONTIGS.value,
          par_regions_bed=_PAR_REGIONS.value,
          runtime_by_region_path=runtime_by_region_path,
          output_local_read_phasing=local_read_phasing_tsv_files,
          model_ckpt_json=model_ckpt_json,
          calling_flags=calling_flags,
          # kwargs:
          gvcf=nonvariant_site_tfrecord_path,
          regions=_REGIONS.value,
          sample_name_reads=_SAMPLE_NAME_READS.value,
          sample_name_pangenome=_SAMPLE_NAME_PANGENOME.value,
          ref_name_pangenome=_REF_NAME_PANGENOME.value,
      )
  )

  # call_variants
  num_call_variants_shards = _NUM_CALL_VARIANTS_SHARDS.value
  is_gpu_available = bool(tf.config.list_physical_devices('GPU'))
  if is_gpu_available and num_call_variants_shards > 1:
    logging.warning(
        'GPU is available. Disabling call_variants sharding (setting to 1'
        ' shard) to prevent GPU memory contention.'
    )
    num_call_variants_shards = 1

  if num_call_variants_shards > 1:
    call_variants_output = os.path.join(
        intermediate_results_dir,
        f'call_variants_output@{num_call_variants_shards}.tfrecord.gz',
    )
  else:
    call_variants_output = os.path.join(
        intermediate_results_dir, 'call_variants_output.tfrecord.gz'
    )
  commands.append(
      call_variants_command(
          outfile=call_variants_output,
          examples=examples,
          model_ckpt=model_ckpt,
          extra_args=_CALL_VARIANTS_EXTRA_ARGS.value,  # pyrefly: ignore[bad-argument-type]
          num_shards=num_call_variants_shards,
      )
  )

  # postprocess_variants
  commands.append(
      postprocess_variants_command(
          ref=_REF.value,  # pyrefly: ignore[bad-argument-type]
          infile=call_variants_output,
          outfile=_OUTPUT_VCF.value,  # pyrefly: ignore[bad-argument-type]
          small_model_cvo_records=small_model_cvo_records,
          extra_args=_POSTPROCESS_VARIANTS_EXTRA_ARGS.value,  # pyrefly: ignore[bad-argument-type]
          haploid_contigs=_HAPLOID_CONTIGS.value,
          par_regions_bed=_PAR_REGIONS.value,
          model_ckpt_json=model_ckpt_json,
          use_small_model=use_small_model,
          nonvariant_site_tfrecord_path=nonvariant_site_tfrecord_path,
          gvcf_outfile=_OUTPUT_GVCF.value,
          phased_reads_input_path=local_read_phasing_tsv_files,
      )
  )

  # vcf_stats_report
  if _VCF_STATS_REPORT.value:
    commands.append(
        vcf_stats_report_command(
            vcf_path=_OUTPUT_VCF.value, title=_REPORT_TITLE.value  # pyrefly: ignore[bad-argument-type]
        )
    )

  # runtime-by-region
  if _LOGGING_DIR.value and _RUNTIME_REPORT.value:
    commands.append(
        runtime_by_region_vis_command(
            runtime_by_region_path, title=_REPORT_TITLE.value  # pyrefly: ignore[bad-argument-type]
        )
    )

  return commands


def main(_):
  if _VERSION.value:
    print(
        'Pangenome-aware DeepVariant: DeepVariant version {}'.format(
            DEEP_VARIANT_VERSION
        )
    )
    return

  for flag_key in [
      'model_type',
      'ref',
      'reads',
      'output_vcf',
      'pangenome',
  ]:
    if FLAGS.get_flag_value(flag_key, None) is None:
      sys.stderr.write('--{} is required.\n'.format(flag_key))
      sys.stderr.write('Pass --helpshort or --helpfull to see help on flags.\n')
      sys.exit(1)

  intermediate_results_dir = check_or_create_intermediate_results_dir(
      _INTERMEDIATE_RESULTS_DIR.value
  )

  if _LOGGING_DIR.value and not os.path.isdir(_LOGGING_DIR.value):
    logging.info('Creating a directory for logs in %s', _LOGGING_DIR.value)
    os.makedirs(_LOGGING_DIR.value)

  commands_logfiles = create_all_commands_and_logfiles(intermediate_results_dir)
  print(
      '\n***** Intermediate results will be written to {} '
      'in docker. ****\n'.format(intermediate_results_dir)
  )
  for command, logfile in commands_logfiles:
    print('\n***** Running the command:*****\n{}\n'.format(command))
    if not _DRY_RUN.value:
      fp = open(logfile, 'w') if logfile is not None else None
      with subprocess.Popen(
          command,
          stdout=subprocess.PIPE,
          stderr=subprocess.STDOUT,
          bufsize=1,
          shell=True,
          executable='/bin/bash',
          universal_newlines=True,
      ) as proc:
        for line in proc.stdout:  # pyrefly: ignore[not-iterable]
          print(line, end='')
          if fp is not None:
            print(line, end='', file=fp)
      if fp is not None:
        fp.close()
      if proc.returncode != 0:
        sys.exit(proc.returncode)


if __name__ == '__main__':
  app.run(main)
