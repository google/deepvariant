# Copyright 2026 Google LLC.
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
from absl.testing import absltest
from deepvariant import testdata
from deepvariant.gbz_base import gbz_base_reader
from third_party.nucleus.io.python import range_struct
from third_party.nucleus.protos import range_pb2
from third_party.nucleus.testing import test_utils


class GbzBaseReaderPyTest(absltest.TestCase):

  @classmethod
  def setUpClass(cls):
    super().setUpClass()
    gbz_path = testdata.deepvariant_testdata("micb-kir3dl1.gbz")
    assert os.path.exists(gbz_path), f"File not found: {gbz_path}"
    cls.db_path = test_utils.test_tmpfile("micb_py.gbz.db")
    if os.path.exists(cls.db_path):
      os.remove(cls.db_path)
    gbz_base_reader.construct_db(gbz_path, cls.db_path)

  def test_query(self):
    reader = gbz_base_reader.GbzBaseReader(
        db_path=self.db_path,
        sample_name="GRCh38",
        context=50,
    )
    self.assertEqual(reader.num_haplotypes(), 88)
    self.assertEqual(reader.num_samples(), 44)

    range_proto = range_pb2.Range(
        reference_name="chr6",
        start=31498200,
        end=31498400,
    )

    reads = reader.query(range_proto)
    self.assertLen(reads, 90)

    # Walks start at a node boundary, so the padded interval reaches 60 bp
    # before the query start rather than start - context.
    for read in reads:
      self.assertEqual(read.alignment.position.reference_name, "chr6")
      self.assertEqual(read.alignment.position.position, 31498140)
      self.assertEqual(read.alignment.mapping_quality, 90)
      self.assertGreater(len(read.aligned_sequence), 150)
      self.assertTrue(read.proper_placement)
      self.assertNotEmpty(read.alignment.cigar)

  def test_query_with_range_struct(self):
    reader = gbz_base_reader.GbzBaseReader(
        db_path=self.db_path, sample_name="GRCh38", context=50
    )
    r = range_struct.RangeStruct(
        reference_name="chr6", start=31498200, end=31498400
    )
    reads = reader.query(r)
    self.assertLen(reads, 90)
    for read in reads:
      self.assertEqual(read.alignment.position.reference_name, "chr6")
      self.assertEqual(read.alignment.position.position, 31498140)
      self.assertEqual(read.alignment.mapping_quality, 90)
      self.assertTrue(read.proper_placement)
      self.assertGreater(len(read.aligned_sequence), 150)
      self.assertNotEmpty(read.alignment.cigar)

  def test_unknown_contig_returns_empty(self):
    with gbz_base_reader.GbzBaseReader(
        db_path=self.db_path, sample_name="GRCh38", context=50
    ) as reader:
      bad_range = range_pb2.Range(
          reference_name="chrUnknown", start=100, end=200
      )
      reads = reader.query(bad_range)
      self.assertEmpty(reads)

  def test_unknown_sample_raises(self):
    with gbz_base_reader.GbzBaseReader(
        db_path=self.db_path, sample_name="NoSuchSample", context=50
    ) as reader:
      self.assertEqual(reader.num_haplotypes(), 88)
      self.assertEqual(reader.num_samples(), 44)
      range_proto = range_pb2.Range(
          reference_name="chr6", start=31498200, end=31498400
      )
      with self.assertRaises(Exception):
        reader.query(range_proto)

    with gbz_base_reader.GbzBaseReader(
        db_path=self.db_path, sample_name="", context=50
    ) as empty_sample_reader:
      self.assertEqual(empty_sample_reader.num_haplotypes(), 88)
      self.assertEqual(empty_sample_reader.num_samples(), 44)

  def test_context_manager_and_close(self):
    with gbz_base_reader.GbzBaseReader(
        db_path=self.db_path, sample_name="GRCh38", context=50
    ) as reader:
      self.assertTrue(reader.is_open())
    self.assertFalse(reader.is_open())

    reader = gbz_base_reader.GbzBaseReader(
        db_path=self.db_path, sample_name="GRCh38", context=50
    )
    self.assertTrue(reader.is_open())
    reader.close()
    self.assertFalse(reader.is_open())
    with self.assertRaises(RuntimeError):
      reader.num_haplotypes()
    with self.assertRaises(RuntimeError):
      reader.num_samples()

    range_proto = range_pb2.Range(
        reference_name="chr6", start=31498200, end=31498400
    )
    with self.assertRaises(Exception):
      reader.query(range_proto)

  def test_repeated_queries_ignore_in_place_mutation(self):
    with gbz_base_reader.GbzBaseReader(
        db_path=self.db_path, sample_name="GRCh38", context=1000
    ) as reader:
      region = range_pb2.Range(
          reference_name="chr6", start=31498500, end=31498550
      )
      first_reads = list(reader.query(region))
      self.assertNotEmpty(first_reads)
      original_pos = first_reads[0].alignment.position.position
      original_seq = first_reads[0].aligned_sequence

      # Mutate returned ReadStruct in place to mimic normalize_reads and HP tag
      # assignment in make_examples_core.py.
      first_reads[0].alignment.position.position = 123456789
      first_reads[0].aligned_sequence = "MUTATED"

      second_reads = list(reader.query(region))
      self.assertLen(second_reads, len(first_reads))
      self.assertEqual(
          second_reads[0].alignment.position.position, original_pos
      )
      self.assertEqual(second_reads[0].aligned_sequence, original_seq)


if __name__ == "__main__":
  absltest.main()
