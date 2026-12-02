# Copyright 2025 Google LLC.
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
"""Runs make_examples in training mode and labeled_examples_to_vcf.

This script runs make_examples in training mode to generate tf.Examples and
then runs labeled_examples_to_vcf to generate a VCF file from the labels in
tf.Examples.
"""

import enum
import os
import re
import subprocess
import sys
import tempfile
from typing import Any, Optional

from absl import app
from absl import flags
from absl import logging

try:
  import runner_utils
except ModuleNotFoundError:
  from scripts import runner_utils

FLAGS = flags.FLAGS


class ModelType(enum.Enum):
  WGS = 'WGS'
  WES = 'WES'
  PACBIO = 'PACBIO'
  ONT_R104 = 'ONT_R104'
  HYBRID_PACBIO_ILLUMINA = 'HYBRID_PACBIO_ILLUMINA'
  MASSEQ = 'MASSEQ'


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
        'Required (unless --somatic). Aligned, sorted, indexed BAM file'
        ' containing the reads we want to call. Should be aligned to a'
        ' reference genome compatible with --ref.'
    ),
)
_READS_TUMOR = flags.DEFINE_string(
    'reads_tumor',
    None,
    (
        'Required (if --somatic). Aligned, sorted, indexed BAM file containing'
        ' the reads from the tumor sample. Should be aligned to a reference'
        ' genome compatible with --ref.'
    ),
)
_READS_NORMAL = flags.DEFINE_string(
    'reads_normal',
    None,
    (
        'Optional (if --somatic). Aligned, sorted, indexed BAM file containing'
        ' the reads from the normal sample. Should be aligned to a reference'
        ' genome compatible with --ref.'
    ),
)
_OUTPUT_VCF = flags.DEFINE_string(
    'output_vcf', None, 'Required. Path where we should write VCF file.'
)
_TRUTH_VARIANTS = flags.DEFINE_string(
    'truth_variants',
    None,
    'Required. VCF file containing truth variants.',
)
_CONFIDENT_REGIONS = flags.DEFINE_string(
    'confident_regions',
    None,
    'Required. BED file containing confident regions.',
)
_LABELER_ALGORITHM = flags.DEFINE_string(
    'labeler_algorithm',
    None,
    'Required. Labeler algorithm to use for calling variants.',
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
_VERSION = flags.DEFINE_boolean(
    'version',
    None,
    'Optional. If true, print out version number and exit.',
    allow_hide_cpp=True,
)
_NUM_SHARDS = flags.DEFINE_integer(
    'num_shards', 1, 'Optional. Number of shards for make_examples step.'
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
_SAMPLE_NAME = flags.DEFINE_string(
    'sample_name',
    None,
    (
        'Sample name to use instead of the sample name from the input reads BAM'
        ' (SM tag in the header). This flag is used for both make_examples and'
        ' postprocess_variants.'
    ),
)
_SAMPLE_NAME_TUMOR = flags.DEFINE_string(
    'sample_name_tumor',
    None,
    'Sample name to use for the tumor sample in somatic mode.',
)
_SAMPLE_NAME_NORMAL = flags.DEFINE_string(
    'sample_name_normal',
    None,
    'Sample name to use for the normal sample in somatic mode.',
)
_MAKE_EXAMPLES_EXTRA_ARGS = flags.DEFINE_string(
    'make_examples_extra_args',
    None,
    (
        'A comma-separated list of flag_name=flag_value. "flag_name" has to be'
        ' valid flags for make_examples.py. If the flag_value is boolean, it'
        ' has to be flag_name=true or flag_name=false.'
    ),
)

# Pangenome-aware DeepVariant flags.
_PANGENOME = flags.DEFINE_string(
    'pangenome',
    None,
    (
        'Optional. Pangenome file (.gbz or .gbz.db / .db) to use for'
        ' pangenome-aware oracle inference. When set, uses'
        ' make_examples_pangenome_aware_dv binary instead of make_examples.'
    ),
)
_REF_NAME_PANGENOME = flags.DEFINE_string(
    'ref_name_pangenome',
    'GRCh38',
    (
        'The name of the reference genome in the pangenome GBZ or .gbz.db file.'
        ' This reference should match the reference used for the reads.'
    ),
)
_SAMPLE_NAME_PANGENOME = flags.DEFINE_string(
    'sample_name_pangenome',
    'hprc_v1.1',
    (
        'Sample name for the pangenome panel. The default here is'
        ' corresponding to the default pangenome graph.'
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
_GBZ_SHARED_MEMORY_NAME = flags.DEFINE_string(
    'gbz_shared_memory_name',
    None,
    (
        'Deprecated and ignored (GBZ-base SQLite database is now always used'
        ' instead of shared memory).'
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
_CHANNEL_LIST = flags.DEFINE_string(
    'channel_list',
    'BASE_CHANNELS',
    (
        'Comma-separated list of channels to use for make_examples.'
        ' Default is BASE_CHANNELS which includes the 6 standard channels.'
    ),
)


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


def split_extra_args(input_string: str) -> list[str]:
  """Splits into strs that do not contain commas or are enclosed in quotes."""
  pattern = r"[^,]+=[\"'][^\"']*[\"']|[^,]+"
  return re.findall(pattern, input_string)


def _extra_args_to_dict(extra_args: str) -> dict[str, Any]:
  """Parses comma-separated list of flag_name=flag_value to dict.

  Note: Values containing commas (e.g. channel_list) cannot be passed through
  extra_args. Use dedicated flags for such values instead.

  Args:
    extra_args: Comma-separated list of flag_name=flag_value pairs.

  Returns:
    A dict mapping flag names to their values.
  """
  args_dict = {}
  if extra_args is None:
    return args_dict
  for extra_arg in split_extra_args(extra_args):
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
    ValueError: If `pangenome` is non-empty and contains multiple
      comma-separated paths, does not end with `.gbz` or `.db`, or ends with
      `.db` while `gbz_base_db` is also set.
  """
  if pangenome and (
      ',' in pangenome or not pangenome.endswith(('.gbz', '.db'))
  ):
    raise ValueError(
        f'Unsupported --pangenome file {pangenome!r}. Expected a .gbz or'
        ' .gbz.db (or .db) file.'
    )
  if pangenome and pangenome.endswith('.db') and gbz_base_db:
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


def make_examples_command(
    ref: str,
    examples: str,
    labeler_algorithm: str,
    extra_args: str | None,
    *,
    reads: str | None = None,
    reads_tumor: str | None = None,
    reads_normal: str | None = None,
    pangenome: str | None = None,
    **kwargs,
) -> tuple[str, str | None]:
  """Returns a make_examples (command, logfile) for subprocess.

  When pangenome is set, uses make_examples_pangenome_aware_dv binary and
  adds pangenome-specific flags (GBZ-base and ref/sample names).

  Args:
    ref: Input FASTA file.
    examples: Output tfrecord file containing tensorflow.Example files.
    labeler_algorithm: Labeler algorithm to use for calling variants.
    extra_args: Comma-separated list of flag_name=flag_value.
    reads: Input BAM file (for germline).
    reads_tumor: Input tumor BAM file (for somatic).
    reads_normal: Input normal BAM file (for somatic).
    pangenome: Optional. Input pangenome file (.gbz or .gbz.db / .db). When set,
      uses make_examples_pangenome_aware_dv instead of make_examples.
    **kwargs: Additional arguments to pass in for make_examples.

  Returns:
    (string, string) A command to run, and a log file to output to.
  """
  if reads_tumor:
    binary = runner_utils.bin_path('make_examples_somatic')
  elif pangenome:
    binary = runner_utils.bin_path('make_examples_pangenome_aware_dv')
  else:
    binary = runner_utils.bin_path('make_examples')

  command = [
      'time',
      'seq 0 {} |'.format(_NUM_SHARDS.value - 1),
      'parallel -q --halt 2 --line-buffer',
      binary,
  ]
  command.extend(['--mode', 'training'])
  command.extend(['--ref', '"{}"'.format(ref)])
  if reads_tumor:
    command.extend(['--reads_tumor', '"{}"'.format(reads_tumor)])
    if reads_normal:
      command.extend(['--reads_normal', '"{}"'.format(reads_normal)])
  else:
    command.extend(['--reads', '"{}"'.format(reads)])
  if pangenome:
    command.extend(['--pangenome', '"{}"'.format(pangenome)])
  command.extend(['--labeler_algorithm', '"{}"'.format(labeler_algorithm)])
  command.extend(['--examples', '"{}"'.format(examples)])
  command.extend(['--channel_list', '"{}"'.format(_CHANNEL_LIST.value)])

  if pangenome:
    # Add pangenome-specific flags for GBZ-base.
    special_args: dict[str, Any] = {'use_gbz_base': True}
    if _GBZ_BASE_DB.value:
      special_args['gbz_base_db'] = _GBZ_BASE_DB.value
    if _REF_NAME_PANGENOME.value is not None:
      special_args['ref_name_pangenome'] = _REF_NAME_PANGENOME.value
    if _SAMPLE_NAME_PANGENOME.value is not None:
      special_args['sample_name_pangenome'] = _SAMPLE_NAME_PANGENOME.value
    kwargs = _update_kwargs_with_warning(kwargs, special_args)
  else:
    # Standard make_examples flags.
    command.extend(['--max_reads_per_partition', '1500'])
    partition_size = 1000
    if _MODEL_TYPE.value in (ModelType.PACBIO.value, ModelType.ONT_R104.value):
      partition_size = 25000
    command.extend(['--partition_size', '"{}"'.format(partition_size)])

  # Extend the command with all items in kwargs and extra_args.
  kwargs = _update_kwargs_with_warning(kwargs, _extra_args_to_dict(extra_args))  # pyrefly: ignore[bad-argument-type]
  command = _extend_command_by_args_dict(command, kwargs)

  command.extend(['--task {}'])
  logfile = None
  if _LOGGING_DIR.value:
    logfile = '{}/make_examples.log'.format(_LOGGING_DIR.value)
  return (' '.join(command), logfile)


def labeled_examples_to_vcf_command(
    ref: str,
    examples: str,
    outfile: str,
    sample_name: str,
) -> tuple[str, Optional[str]]:
  """Returns a labeled_examples_to_vcf (command, logfile) for subprocess.

  Args:
    ref: Input FASTA file.
    examples: Input tfrecord file containing tensorflow.Example files.
    outfile: Output VCF file.
    sample_name: Sample name to use for the VCF.

  Returns:
    (string, string) A command to run, and a log file to output to.
  """
  binary_name = 'labeled_examples_to_vcf'
  command = [
      'time',
      runner_utils.bin_path(binary_name, 'labeler/labeled_examples_to_vcf'),
  ]
  command.extend(['--ref', '"{}"'.format(ref)])
  command.extend(['--examples', '"{}"'.format(examples)])
  command.extend(['--output_vcf', '"{}"'.format(outfile)])
  if sample_name:
    command.extend(['--sample_name', '"{}"'.format(sample_name)])

  logfile = None
  if _LOGGING_DIR.value:
    logfile = '{}/{}.log'.format(_LOGGING_DIR.value, binary_name)
  return (' '.join(command), logfile)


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
  is_somatic = _READS_TUMOR.value is not None
  if is_somatic:
    if _READS.value is not None:
      raise ValueError('Cannot set both --reads and --reads_tumor.')
    if _PANGENOME.value is not None:
      raise ValueError('Somatic mode does not support pangenome.')
    if _SAMPLE_NAME.value is not None:
      raise ValueError(
          'Cannot set --sample_name in somatic mode. Use'
          ' --sample_name_tumor and --sample_name_normal.'
      )
  else:
    if _READS.value is None:
      raise ValueError('--reads is required.')
    if _READS_NORMAL.value is not None:
      raise ValueError('Cannot set --reads_normal without --reads_tumor.')
    if (
        _SAMPLE_NAME_TUMOR.value is not None
        or _SAMPLE_NAME_NORMAL.value is not None
    ):
      raise ValueError(
          'Cannot set --sample_name_tumor or --sample_name_normal in germline'
          ' mode. Use --sample_name.'
      )
    _validate_pangenome_flag(_PANGENOME.value, _GBZ_BASE_DB.value)


def create_all_commands_and_logfiles(
    intermediate_results_dir: str,
) -> list[tuple[str, str | None]]:
  """Creates (command, logfile) tuples to be executed later.

  When --pangenome is set, uses make_examples_pangenome_aware_dv binary
  and constructs the GBZ-base SQLite database first if the pangenome file
  is a .gbz and the target .db file does not already exist on disk.

  Args:
    intermediate_results_dir: Directory to store intermediate results.

  Returns:
    A list of (command, logfile) tuples.
  """
  check_flags()
  commands = []

  is_somatic = _READS_TUMOR.value is not None
  if is_somatic:
    examples_prefix = 'make_examples_somatic'
    pangenome_kwargs = {}
    if _SAMPLE_NAME_TUMOR.value:
      pangenome_kwargs['sample_name_tumor'] = _SAMPLE_NAME_TUMOR.value
    if _SAMPLE_NAME_NORMAL.value:
      pangenome_kwargs['sample_name_normal'] = _SAMPLE_NAME_NORMAL.value
  elif _PANGENOME.value:
    # Pangenome-aware oracle inference path.
    examples_prefix = 'make_examples_pangenome'
    pangenome_kwargs = dict(
        pangenome=_PANGENOME.value,
        sample_name_reads=_SAMPLE_NAME.value,
    )
    # Construct the GBZ-base SQLite database from a .gbz pangenome if the
    # target database file does not already exist on disk.
    if _PANGENOME.value.endswith('.gbz'):
      db_path = _GBZ_BASE_DB.value or _PANGENOME.value
      if not db_path.endswith('.db'):
        db_path = f'{db_path}.db'
      # If the directory is read-only, make_examples builds the .db in a temp
      # dir.
      db_dir = os.path.dirname(os.path.abspath(db_path))
      if not os.path.exists(db_path) and os.access(db_dir, os.W_OK):
        commands.append(
            construct_gbz_base_db_command(gbz=_PANGENOME.value, db_path=db_path)
        )
  else:
    # Standard oracle inference path.
    examples_prefix = 'make_examples'
    pangenome_kwargs = dict(
        sample_name=_SAMPLE_NAME.value,
    )

  examples = os.path.join(
      intermediate_results_dir,
      '{}.tfrecord@{}.gz'.format(examples_prefix, _NUM_SHARDS.value),
  )
  commands.append(
      make_examples_command(
          ref=_REF.value,  # pyrefly: ignore[bad-argument-type]
          reads=_READS.value,
          reads_tumor=_READS_TUMOR.value,
          reads_normal=_READS_NORMAL.value,
          examples=examples,
          labeler_algorithm=_LABELER_ALGORITHM.value,  # pyrefly: ignore[bad-argument-type]
          extra_args=_MAKE_EXAMPLES_EXTRA_ARGS.value,
          truth_variants=_TRUTH_VARIANTS.value,
          confident_regions=_CONFIDENT_REGIONS.value,
          regions=_REGIONS.value,
          haploid_contigs=_HAPLOID_CONTIGS.value,
          par_regions_bed=_PAR_REGIONS.value,
          **pangenome_kwargs,
      )
  )

  # labeled_examples_to_vcf
  commands.append(
      labeled_examples_to_vcf_command(
          ref=_REF.value,  # pyrefly: ignore[bad-argument-type]
          examples=examples,
          outfile=_OUTPUT_VCF.value,  # pyrefly: ignore[bad-argument-type]
          sample_name=_SAMPLE_NAME_TUMOR.value  # pyrefly: ignore[bad-argument-type]
          if is_somatic
          else _SAMPLE_NAME.value,  # pyrefly: ignore[bad-argument-type]
      )
  )

  return commands


def main(_):
  if _VERSION.value:
    print('DeepVariant version {}'.format(DEEP_VARIANT_VERSION))
    return

  required_flags = [
      'model_type',
      'ref',
      'output_vcf',
      'truth_variants',
      'confident_regions',
  ]
  is_somatic = _READS_TUMOR.value is not None
  if is_somatic:
    required_flags.append('reads_tumor')
  else:
    required_flags.append('reads')

  for flag_key in required_flags:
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
  env = os.environ.copy()
  logging.info('env = %s', env)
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
          env=env,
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
