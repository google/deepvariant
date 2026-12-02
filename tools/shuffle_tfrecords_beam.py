# Copyright 2018 Google LLC.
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

# pylint: disable=line-too-long
r"""Shuffle tf.Example files using beam.

`--shuffle_mode=block` (default) splits the input files into random groups.
Each group is handled by one worker, which interleaves blocks of
`--records_per_block` consecutive records from its input files into
`--outputs_per_group` output files. Records never go through a Beam shuffle, so
memory use does not grow with the dataset size, and runs are deterministic.
An output file only holds records from its own group's input files. Training
still shuffles on read (it interleaves several files and uses a shuffle buffer).

`--shuffle_mode=global` shuffles every record individually. On DirectRunner,
this keeps the whole dataset in memory.

To run locally:
1) Install beam on your machine following the instructions at
   https://beam.apache.org/get-started/quickstart-py/

2) Copy any inputs to be on local disk.

3) Run
  python path/to/shuffle_tfrecords_beam.py \
    --input_pattern_list="/tmp/some.examples-?????-of-00200.tfrecord.gz" \
    --output_pattern_prefix="/tmp/training.examples" \
    --output_dataset_name="HG001" \
    --runner=DirectRunner

To run on Google Cloud Dataflow Service:
1) Follow the Google Cloud Dataflow setup instructions at
https://beam.apache.org/documentation/runners/dataflow/

2) Upload this file to your GCE instance.

3) Run
  python shuffle_tfrecords_beam.py \
  --job_name=shuffle-tfrecords \
  --input_pattern_list="gs://YOUR_INPUT_BUCKET/A.tfrecord.gz" \
  --output_pattern_prefix="gs://YOUR_OUTPUT_BUCKET/training.examples" \
  --output_dataset_name="HG001" \
  --runner=DataflowRunner \
  --project=SET_YOUR_PROJECT_ID_HERE \
  --staging_location=gs://YOUR_BUCKET_NAME/AND_STAGING_DIRECTORY \
  --temp_location=gs://YOUR_BUCKET_NAME/AND_TEMP_DIRECTORY

4) (Optional) To monitor or cancel the job while it is running, you can
use either the Dataflow Monitoring Interface
https://cloud.google.com/dataflow/pipelines/dataflow-monitoring-intf
or the Dataflow Command-line Interface
https://cloud.google.com/dataflow/pipelines/dataflow-command-line-intf
"""

# pylint: enable=line-too-long

import argparse
import collections
from concurrent import futures
import gzip
import hashlib
import itertools
import json
import logging
import os
import random
import struct
import textwrap
import time
import uuid
import zlib

import apache_beam as beam
from apache_beam import coders
from apache_beam.io import tfrecordio

# from apache_beam.coders.coder_impl import CoderImpl, is_compiled
from apache_beam.options.pipeline_options import PipelineOptions
import numpy as np
import tensorflow.compat.v1 as tf

COMMENT_HEADER = """#
# --input_pattern_list={}
# --output_pattern_prefix={}
#
"""

# Block-mode constants.
_TMP_DIR_SUFFIX = '-tmp_block_shuffle'
_MAX_FILES_PER_GROUP = 512
# Used to pick the group size when --group_size_mb=0.
_TARGET_GROUPS = 64
_MIN_FILES_PER_GROUP = 4
_MAX_AUTO_GROUP_BYTES = 1 << 30
_COMPRESSION_LEVEL = 6
_SEED = 0
# Key for the total number of records in the counts returned by
# `shuffle_group`. The other keys are labels.
_NUM_EXAMPLES_KEY = 'num_examples'

# TFRecord framing: uint64 length + uint32 masked CRC32C header, 4B CRC footer.
# A format string, not `struct.Struct`, because Beam pickles `__main__` globals
# by value and `struct.Struct` can't be pickled.
_RECORD_HEADER_FORMAT = '<QI'
_RECORD_HEADER_BYTES = struct.calcsize(_RECORD_HEADER_FORMAT)
_RECORD_FOOTER_BYTES = 4
_MAX_RECORD_BYTES = 1 << 30

# Cap raw reads passed to `gzip.GzipFile` (which otherwise buffers 128 KiB and
# decompresses lazily) so `bytes_read` tracks consumed compressed bytes closely.
_READ_CHUNK_BYTES = 16 << 10
_EMPTY_GZIP_BYTES = 20
_OPEN_THREADS = 32


class CompressedTFRecordCoder(coders.coder_impl.CoderImpl):
  """A coder that keeps the tf records compressed when shuffling.

  This reduces the cost of tf record shuffling by a factor of 100. The records
  are compressed as soon as it is read from .tfrecord file and decompressed when
  being written to shuffled .tfrecord file.
  """

  def encode_to_stream(self, value, out, nested):
    # type: (bytes, coders.coder_impl.create_OutputStream, bool) -> None
    # value might be of type np.bytes if passed from encode_batch, and cython
    # does not recognize it as bytes.
    if coders.coder_impl.is_compiled and isinstance(value, np.bytes_):
      value = bytes(value)
    out.write(zlib.decompress(value), nested)

  def decode_from_stream(self, in_stream, nested):
    # type: (coders.coder_impl.create_InputStream, bool) -> bytes
    return zlib.compress(in_stream.read_all(nested))

  def encode(self, value):
    assert isinstance(value, bytes), (value, type(value))
    return zlib.decompress(value)

  def decode(self, encoded):
    return zlib.compress(encoded)


def parse_cmdline(argv):
  """Parse the commandline into known and pipeline arguments.

  The known arguments are required for this specific program to function,
  and the other pipeline arguments can be used to configure beam and the
  specific beam backend being used.  See
  https://github.com/apache/beam/blob/master/sdks/python/apache_beam/options/pipeline_options.py
  for a list and description of the pipeline arguments accepted.

  Args:
    argv: List containing command-line arguments.

  Returns:
    A pair, the first of which are the known (non-pipeline) arguments
    and the second of which are the pipeline arguments.

  Raises:
    ValueError: If a block-mode integer flag is out of range.
  """
  parser = argparse.ArgumentParser()

  parser.add_argument(
      '--input_pattern_list',
      help='Comma-separated list of TFRecord filename patterns.')
  parser.add_argument(
      '--output_pattern_prefix',
      help='Filename pattern for the output TFRecords.')
  parser.add_argument(
      '--output_dataset_config_pbtxt',
      help='Optional.  If set, print out a human-readable version of '
      'DeepVariantDatasetConfig.')
  parser.add_argument(
      '--output_dataset_name',
      help='Optional unless --output_dataset_config_pbtxt is set.')
  parser.add_argument(
      '--shuffle_mode',
      default='block',
      choices=['block', 'global'],
      help=(
          'block: interleave blocks of records from random groups of input '
          'files, without a Beam shuffle. global: shuffle every record '
          'individually.'
      ),
  )
  parser.add_argument(
      '--group_size_mb',
      type=int,
      default=0,
      help=(
          'Block mode only. Maximum compressed input MB per group. Each group '
          'runs as one task. 0 (default) picks a size from the input: enough '
          'groups to run in parallel, at least 4 input files per group, and '
          'at most 1024 MB per group.'
      ),
  )
  parser.add_argument(
      '--outputs_per_group',
      type=int,
      default=8,
      help='Block mode only. Number of output files written by each group.',
  )
  parser.add_argument(
      '--records_per_block',
      type=int,
      default=64,
      help=(
          'Block mode only. Number of consecutive records copied from an '
          'input file at a time.'
      ),
  )

  known_args, pipeline_args = parser.parse_known_args(argv)
  if known_args.group_size_mb < 0:
    raise ValueError(
        '--group_size_mb must be >= 0, got {}.'.format(known_args.group_size_mb)
    )
  if known_args.outputs_per_group < 1:
    raise ValueError(
        '--outputs_per_group must be >= 1, got {}.'.format(
            known_args.outputs_per_group
        )
    )
  if known_args.records_per_block < 1:
    raise ValueError(
        '--records_per_block must be >= 1, got {}.'.format(
            known_args.records_per_block
        )
    )

  return known_args, pipeline_args


def read_from_tfrecords_files(pipeline, input_filename_pattern_list):
  """Reads records from TFRecord files.

  Args:
    pipeline: Beam pipeline object.
    input_filename_pattern_list: List of filename patterns.

  Returns:
    A PCollection of read tf.Examples.
  """
  readers = []
  for i, filepattern in enumerate(input_filename_pattern_list):
    readers.append(
        pipeline
        | 'ReadTFRecordFiles_{}[{}]'.format(i, filepattern)
        >> beam.io.ReadFromTFRecord(
            filepattern, coder=CompressedTFRecordCoder()
        )
    )
  return readers | 'Flatten' >> beam.Flatten()


def shuffle_records(input_examples):
  """Shuffles the input_examples in a effectively random order."""

  def sha1(input_bytes):
    """Returns the sha1 hash of input_bytes."""
    m = hashlib.sha1()
    m.update(input_bytes)
    return m.digest()

  return (
      input_examples
      | 'Randomize' >> beam.Map(lambda x: (sha1(x), x))
      | 'Groupby' >> beam.GroupByKey()
      | 'DropKey' >> beam.FlatMap(lambda x: x[1])
  )


def example_label(serialized):
  """Returns the label of a serialized tf.train.Example."""
  example = tf.train.Example.FromString(serialized)
  return example.features.feature['label'].int64_list.value[0]


def count_records_per_label(input_examples):
  """Shuffles the input_examples in a effectively random order."""

  def label_example(input_bytes):
    """Returns the label of input_example. Decompress the data first."""
    return example_label(zlib.decompress(input_bytes))

  return (
      input_examples
      | 'LabelExample' >> beam.Map(lambda x: (label_example(x), x))
      | 'CountPerLabel' >> beam.combiners.Count.PerKey()
      |
      'ToString' >> beam.Map(lambda kv: u'# class{}: {}\n'.format(kv[0], kv[1]))
      | 'Concat1' >> beam.CombineGlobally(''.join))


def list_input_files(input_pattern_list):
  """Returns `(path, compressed_size)` of every file matching the patterns."""
  paths = sorted(
      set(
          itertools.chain.from_iterable(
              tf.io.gfile.glob(p) for p in input_pattern_list
          )
      )
  )
  with futures.ThreadPoolExecutor(_OPEN_THREADS) as pool:
    sizes = list(pool.map(lambda p: tf.io.gfile.stat(p).length, paths))
  return list(zip(paths, sizes))


def auto_group_bytes(files):
  """Picks the max compressed bytes per group for `--group_size_mb=0`.

  Aims for `_TARGET_GROUPS` groups so small datasets still run in parallel,
  but keeps at least `_MIN_FILES_PER_GROUP` average-sized files per group (so
  groups still mix files) and at most `_MAX_AUTO_GROUP_BYTES` per group (so
  each task stays short and retries are cheap).

  Args:
    files: `(path, size)` of every input file, with `size` in compressed bytes.

  Returns:
    Maximum compressed bytes per group.
  """
  total_bytes = sum(size for _, size in files)
  by_count = -(-total_bytes // _TARGET_GROUPS)
  by_files = -(-total_bytes * _MIN_FILES_PER_GROUP // max(len(files), 1))
  return max(1, min(_MAX_AUTO_GROUP_BYTES, max(by_count, by_files)))


def plan_groups(files, group_bytes, max_files_per_group=_MAX_FILES_PER_GROUP):
  """Drops empty files (unless all are empty) and packs files into random groups.

  Args:
    files: `(path, size)` of every input file, with `size` in compressed bytes.
    group_bytes: Maximum compressed bytes per group (a larger file gets its own
      group).
    max_files_per_group: Maximum number of input files per group.

  Returns:
    A list of groups. Each group is a list of `(path, size)` pairs.
  """
  order = sorted(f for f in files if f[1] > _EMPTY_GZIP_BYTES) or sorted(files)
  random.Random(_SEED).shuffle(order)
  groups = []
  batch_bytes = 0
  for path, size in order:
    if (
        not groups
        or len(groups[-1]) >= max_files_per_group
        or batch_bytes + size > group_bytes
    ):
      groups.append([])
      batch_bytes = 0
    groups[-1].append((path, size))
    batch_bytes += size
  return groups


def _masked_crc32c(data):
  """Returns the masked CRC32C that TFRecord stores for `data`.

  Uses the same helper as Beam's ReadFromTFRecord, which picks google-crc32c
  (installed with `apache_beam[gcp]`) when available.

  Args:
    data: Bytes to checksum.

  Returns:
    The masked CRC32C as an unsigned 32-bit int.
  """
  return tfrecordio._TFRecordUtil._masked_crc32c(data)  # pylint: disable=protected-access


class GzipTFRecordReader:
  """Streams serialized records from one gzip-compressed TFRecord file.

  `tf.io.tf_record_iterator` is not used because it allocates a 16 MiB buffer
  per open file, and a group can keep hundreds of files open.
  """

  def __init__(self, path, size):
    """Opens `path` (of compressed `size` bytes) and warms its read buffer."""
    self.path = path
    self.size = size
    self.bytes_read = 0
    self._file = tf.io.gfile.GFile(path, 'rb')
    self._file.read(1)
    self._file.seek(0)
    self._gzip = gzip.GzipFile(fileobj=self, mode='rb')

  def read(self, size=-1):
    """Reads up to `_READ_CHUNK_BYTES` compressed bytes for `GzipFile`."""
    data = self._file.read(
        _READ_CHUNK_BYTES if size < 0 else min(size, _READ_CHUNK_BYTES)
    )
    self.bytes_read += len(data)
    return data

  def seek(self, offset, whence=0):
    """Seeks in the underlying file (needed by `GzipFile`)."""
    self._file.seek(offset, whence)
    self.bytes_read = self._file.tell()
    return self.bytes_read

  def read_record(self):
    """Returns the next serialized record, or `None` at EOF."""
    header = self._gzip.read(_RECORD_HEADER_BYTES)
    if not header:
      return None
    if len(header) < _RECORD_HEADER_BYTES:
      raise ValueError('Truncated record header in {}.'.format(self.path))
    length, length_crc = struct.unpack(_RECORD_HEADER_FORMAT, header)
    if _masked_crc32c(header[:8]) != length_crc:
      raise ValueError('Record length CRC mismatch in {}.'.format(self.path))
    if length > _MAX_RECORD_BYTES:
      raise ValueError(
          'Record length {} exceeds cap in {}.'.format(length, self.path)
      )
    body = self._gzip.read(length + _RECORD_FOOTER_BYTES)
    if len(body) < length + _RECORD_FOOTER_BYTES:
      raise ValueError('Truncated record in {}.'.format(self.path))
    data = body[:length]
    (data_crc,) = struct.unpack('<I', body[length:])
    if _masked_crc32c(data) != data_crc:
      raise ValueError('Record data CRC mismatch in {}.'.format(self.path))
    return data

  def close(self):
    self._gzip.close()
    self._file.close()


def shuffle_group(
    files,
    output_paths,
    *,
    tmp_dir,
    group_index,
    records_per_block,
    count_labels,
):
  """Interleaves blocks of records from `files` into `output_paths`.

  Each step picks a random input file among those that are behind on reading
  (by fraction of compressed bytes read), then copies its next
  `records_per_block` records to the current output. Output `i` gets roughly
  the `i`-th slice of every input. Outputs are staged in `tmp_dir` and renamed
  only after the whole group succeeds.

  Args:
    files: `(path, size)` of the input files in this group.
    output_paths: Final output TFRecord paths written by this group.
    tmp_dir: Directory to stage in-progress outputs in.
    group_index: Index of this group, used to seed the random picks.
    records_per_block: Number of consecutive records copied per pick.
    count_labels: If True, parse every record and count its label.

  Returns:
    A dict with the number of records (key `_NUM_EXAMPLES_KEY`) and, if
    `count_labels`, the number of records per label.
  """
  start_time = time.monotonic()
  rng = random.Random('{}:{}'.format(_SEED, group_index))
  counts = collections.Counter()
  total_bytes = sum(size for _, size in files)
  tmp_paths = [
      os.path.join(
          tmp_dir, '{}.{}'.format(os.path.basename(p), uuid.uuid4().hex)
      )
      for p in output_paths
  ]
  writer_options = tf.io.TFRecordOptions(
      compression_type='GZIP', compression_level=_COMPRESSION_LEVEL
  )

  with futures.ThreadPoolExecutor(_OPEN_THREADS) as pool:
    live = list(pool.map(lambda f: GzipTFRecordReader(*f), files))
  bytes_read = 0
  try:
    for out_idx, tmp_path in enumerate(tmp_paths):
      is_last = out_idx == len(tmp_paths) - 1
      with tf.io.TFRecordWriter(tmp_path, writer_options) as writer:
        while live and (
            is_last or bytes_read * len(tmp_paths) < total_bytes * (out_idx + 1)
        ):
          behind = [
              r
              for r in live
              if r.bytes_read * total_bytes <= bytes_read * r.size
          ]
          reader = rng.choice(behind or live)
          bytes_before = reader.bytes_read
          block = list(
              itertools.islice(
                  iter(reader.read_record, None), records_per_block
              )
          )
          counts[_NUM_EXAMPLES_KEY] += len(block)
          for record in block:
            writer.write(record)
            if count_labels:
              counts[example_label(record)] += 1
          bytes_read += reader.bytes_read - bytes_before
          if len(block) < records_per_block:
            live.remove(reader)
            reader.close()
    for tmp_path, final_path in zip(tmp_paths, output_paths):
      tf.io.gfile.rename(tmp_path, final_path, overwrite=True)
  except Exception:
    for tmp_path in tmp_paths:
      if tf.io.gfile.exists(tmp_path):
        tf.io.gfile.remove(tmp_path)
    raise
  finally:
    for reader in live:
      reader.close()

  logging.info(
      'Shuffled group %d: %d files, %.2f GB, %d records in %.0f s.',
      group_index,
      len(files),
      total_bytes / 1e9,
      counts[_NUM_EXAMPLES_KEY],
      time.monotonic() - start_time,
  )
  return dict(counts)


def make_summary_string(
    counts, input_pattern_list, dataset_name, output_pattern_prefix
):
  """Returns the dataset config text for block mode, from merged counts."""
  class_lines = ''.join(
      '# class{}: {}\n'.format(label, n)
      for label, n in sorted(
          (k, v) for k, v in counts.items() if k != _NUM_EXAMPLES_KEY
      )
  )
  return (
      COMMENT_HEADER.format(input_pattern_list, output_pattern_prefix)
      + class_lines
      + make_config_string(
          dataset_name, output_pattern_prefix, counts.get(_NUM_EXAMPLES_KEY, 0)
      )
  )


def build_block_pipeline(pipeline, known_args, groups, tmp_dir, count_labels):
  """Adds the block-shuffle steps for the planned `groups` to `pipeline`.

  The plan is written to `<tmp_dir>/groups.jsonl` and read back by the
  pipeline, so the job graph does not hold every input path.

  Args:
    pipeline: Beam pipeline object.
    known_args: Parsed known arguments from `parse_cmdline`.
    groups: Groups of `(path, size)` input files from `plan_groups`.
    tmp_dir: Directory to stage the plan and in-progress outputs in.
    count_labels: If True, write --output_dataset_config_pbtxt.
  """
  outputs_per_group = known_args.outputs_per_group
  total_outputs = len(groups) * outputs_per_group
  width = max(5, len(str(total_outputs)))
  plan_path = os.path.join(tmp_dir, 'groups.jsonl')
  with tf.io.gfile.GFile(plan_path, 'w') as f:
    for index, group in enumerate(groups):
      output_paths = [
          '{}-{:0{w}d}-of-{:0{w}d}.tfrecord.gz'.format(
              known_args.output_pattern_prefix,
              index * outputs_per_group + i,
              total_outputs,
              w=width,
          )
          for i in range(outputs_per_group)
      ]
      f.write(json.dumps([index, group, output_paths]) + '\n')

  def run_group(line):
    index, files, output_paths = json.loads(line)
    return shuffle_group(
        files,
        output_paths,
        tmp_dir=tmp_dir,
        group_index=index,
        records_per_block=known_args.records_per_block,
        count_labels=count_labels,
    )

  def merge_counts(counts_list):
    merged = collections.Counter()
    for counts in counts_list:
      merged.update(counts)
    return dict(merged)

  counts = (
      pipeline
      | 'ReadGroups' >> beam.io.ReadFromText(plan_path)
      | 'SpreadGroups' >> beam.Reshuffle()
      | 'ShuffleBlocks' >> beam.Map(run_group)
  )
  if count_labels:
    _ = (
        counts
        | 'MergeCounts' >> beam.CombineGlobally(merge_counts)
        | 'MakeSummary'
        >> beam.Map(
            make_summary_string,
            known_args.input_pattern_list,
            known_args.output_dataset_name,
            known_args.output_pattern_prefix,
        )
        | 'WriteToFile'
        >> beam.io.WriteToText(
            known_args.output_dataset_config_pbtxt,
            shard_name_template='',
            header='# Generated by shuffle_tfrecords_beam.py',
        )
    )


def make_config_string(name, tfrecord_path, num_examples):
  return textwrap.dedent("""
  name: "{}"
  tfrecord_path: "{}-?????-of-?????.tfrecord.gz"
  num_examples: {}
  """.format(name, tfrecord_path, num_examples))


def write_summary_string_to_file(pipeline, output_examples, input_pattern_list,
                                 dataset_name, output_pattern_prefix,
                                 output_filename):
  """Writes a file summarizing the PCollection of Examples.

  Args:
    pipeline: Beam pipeline object.
    output_examples: PCollection of examples.
    input_pattern_list: str. A comma-separated string of input files.
    dataset_name: str. The name of the dataset to be written in the output.
    output_pattern_prefix: str. The prefix of the sharded output files.
    output_filename: the output text file that contains the summary that can be
      parsed into DeepVariantDatasetConfig.
  """

  # Beam currently has no way to materialize pipeline values, so we have
  # to construct the file entirely in Beam pipeline operations.
  comment_str = pipeline | 'CreateFileHeader' >> beam.Create(
      [COMMENT_HEADER.format(input_pattern_list, output_pattern_prefix)])
  num_examples = (
      output_examples
      | 'CountOutputExamples' >> beam.combiners.Count.Globally())
  config_str = num_examples | 'MakeConfigStr' >> beam.Map(
      lambda n: make_config_string(dataset_name, output_pattern_prefix, n))

  num_examples_by_labels = count_records_per_label(output_examples)
  merged_strings = (comment_str, num_examples_by_labels,
                    config_str) | 'FlattenStrs' >> beam.Flatten()
  _ = (
      merged_strings
      | 'Concat2' >> beam.CombineGlobally(''.join)
      | 'WriteToFile' >> beam.io.WriteToText(
          output_filename,
          shard_name_template='',
          header='# Generated by shuffle_tfrecords_beam.py'))


def run_block_shuffle(known_args, pipeline_options):
  """Plans the groups, runs the block-shuffle pipeline, and cleans up.

  Args:
    known_args: Parsed known arguments from `parse_cmdline`.
    pipeline_options: Beam `PipelineOptions` for the run.
  """
  files = list_input_files(known_args.input_pattern_list.split(','))
  if not files:
    raise ValueError(
        'No input files match {}.'.format(known_args.input_pattern_list)
    )
  not_gzip = [p for p, _ in files if not p.lower().endswith('.gz')]
  if not_gzip:
    raise ValueError(
        '--shuffle_mode=block only reads gzip-compressed TFRecords (*.gz), '
        'got {}. Use --shuffle_mode=global for other inputs.'.format(
            not_gzip[0]
        )
    )
  group_bytes = known_args.group_size_mb << 20 or auto_group_bytes(files)
  groups = plan_groups(files, group_bytes)
  logging.info(
      'Block shuffle: %d input files, %.2f GB, %d groups of up to %d MB ->'
      ' %d outputs.',
      len(files),
      sum(size for _, size in files) / 1e9,
      len(groups),
      group_bytes >> 20,
      len(groups) * known_args.outputs_per_group,
  )
  tmp_dir = known_args.output_pattern_prefix + _TMP_DIR_SUFFIX
  tf.io.gfile.makedirs(tmp_dir)
  try:
    with beam.Pipeline(options=pipeline_options) as p:
      build_block_pipeline(
          p,
          known_args,
          groups,
          tmp_dir,
          bool(known_args.output_dataset_config_pbtxt),
      )
  finally:
    if tf.io.gfile.exists(tmp_dir):
      tf.io.gfile.rmtree(tmp_dir)


def main(argv=None):
  """Main entry point; defines and runs the pipeline."""
  known_args, pipeline_args = parse_cmdline(argv)
  # Copy over the example_info.json file before the pipeline starts.
  example_info_json = '{}*example_info.json'.format(
      known_args.input_pattern_list.split(',')[0])
  example_info_json_list = tf.io.gfile.glob(example_info_json)
  if example_info_json_list and tf.io.gfile.exists(example_info_json_list[0]):
    training_dir = os.path.dirname(known_args.output_pattern_prefix)
    if not tf.io.gfile.exists(training_dir):
      tf.io.gfile.makedirs(training_dir)
    output_example_info_json = os.path.join(training_dir, 'example_info.json')
    if not tf.io.gfile.exists(output_example_info_json):
      tf.io.gfile.copy(example_info_json_list[0], output_example_info_json)

  pipeline_options = PipelineOptions(pipeline_args)
  if (
      known_args.output_dataset_config_pbtxt
      and not known_args.output_dataset_name
  ):
    raise ValueError('Need to set output_dataset_name.')

  if known_args.shuffle_mode == 'block':
    run_block_shuffle(known_args, pipeline_options)
    return

  with beam.Pipeline(options=pipeline_options) as p:
    input_examples = read_from_tfrecords_files(
        p, known_args.input_pattern_list.split(','))
    output_examples = shuffle_records(input_examples)

    _ = output_examples | beam.io.WriteToTFRecord(
        file_path_prefix=known_args.output_pattern_prefix,
        file_name_suffix='.tfrecord.gz',
        coder=CompressedTFRecordCoder(),
    )
    if known_args.output_dataset_config_pbtxt:
      write_summary_string_to_file(p, output_examples,
                                   known_args.input_pattern_list,
                                   known_args.output_dataset_name,
                                   known_args.output_pattern_prefix,
                                   known_args.output_dataset_config_pbtxt)


if __name__ == '__main__':
  logging.getLogger().setLevel(logging.INFO)
  main()
