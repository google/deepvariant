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
"""Tests for range_struct pybind module."""

from absl.testing import absltest

from third_party.nucleus.io.python import range_struct
from third_party.nucleus.protos import range_pb2


class RangeStructTest(absltest.TestCase):

  def test_basic_construction_and_accessors(self):
    r = range_struct.RangeStruct('chr1', 100, 200)
    self.assertEqual(r.reference_name, 'chr1')
    self.assertEqual(r.start, 100)
    self.assertEqual(r.end, 200)
    self.assertEqual(r.size(), 100)
    self.assertFalse(r.is_empty())

  def test_to_tuple(self):
    r = range_struct.RangeStruct('chrX', 500, 1000)
    self.assertEqual(r.to_tuple(), ('chrX', 500, 1000))
    ref, start, end = r.to_tuple()
    self.assertEqual(ref, 'chrX')
    self.assertEqual(start, 500)
    self.assertEqual(end, 1000)

  def test_equality_and_hashing(self):
    r1 = range_struct.RangeStruct('chr1', 10, 20)
    r2 = range_struct.RangeStruct('chr1', 10, 20)
    r3 = range_struct.RangeStruct('chr1', 10, 30)

    self.assertEqual(r1, r2)
    self.assertNotEqual(r1, r3)
    self.assertEqual(hash(r1), hash(r2))

    s = {r1, r3}
    self.assertIn(r2, s)

  def test_comparisons(self):
    r1 = range_struct.RangeStruct('chr1', 10, 20)
    r2 = range_struct.RangeStruct('chr1', 10, 20)
    r3 = range_struct.RangeStruct('chr1', 10, 30)
    r4 = range_struct.RangeStruct('chr2', 5, 15)

    self.assertTrue(r1 <= r2)
    self.assertTrue(r1 >= r2)
    self.assertTrue(r1 < r3)
    self.assertTrue(r1 <= r3)
    self.assertTrue(r3 > r1)
    self.assertTrue(r3 >= r1)
    self.assertTrue(r1 < r4)
    self.assertTrue(r1 <= r4)
    self.assertTrue(r4 > r1)
    self.assertTrue(r4 >= r1)

  def test_string_representation(self):
    r = range_struct.RangeStruct('chr1', 100, 200)
    self.assertEqual(str(r), 'chr1:100-200')
    self.assertEqual(
        repr(r), "RangeStruct(reference_name='chr1', start=100, end=200)"
    )

  def test_pickle(self):
    import pickle

    r = range_struct.RangeStruct('chr1', 100, 200)
    pickled = pickle.dumps(r)
    unpickled = pickle.loads(pickled)
    self.assertEqual(r, unpickled)
    self.assertEqual(unpickled.reference_name, 'chr1')
    self.assertEqual(unpickled.start, 100)
    self.assertEqual(unpickled.end, 200)

  def test_contains_and_overlaps(self):
    r = range_struct.RangeStruct('chr1', 100, 200)
    self.assertTrue(r.contains(100))
    self.assertTrue(r.contains(150))
    self.assertFalse(r.contains(200))
    self.assertFalse(r.contains(99))

    self.assertTrue(r.overlaps(range_struct.RangeStruct('chr1', 150, 250)))
    self.assertFalse(r.overlaps(range_struct.RangeStruct('chr1', 200, 300)))
    self.assertFalse(r.overlaps(range_struct.RangeStruct('chr2', 150, 250)))

    # Empty intervals should not overlap
    self.assertFalse(r.overlaps(range_struct.RangeStruct('chr1', 150, 150)))
    self.assertFalse(range_struct.RangeStruct('chr1', 150, 150).overlaps(r))

  def test_proto_conversion_roundtrip(self):
    proto = range_pb2.Range(reference_name='chr20', start=1000, end=2000)
    rs = range_struct.RangeStructFromProto(proto)
    self.assertEqual(rs.reference_name, 'chr20')
    self.assertEqual(rs.start, 1000)
    self.assertEqual(rs.end, 2000)

    out_proto = range_pb2.Range()
    range_struct.RangeStructToProto(out_proto, rs)
    self.assertEqual(out_proto.reference_name, 'chr20')
    self.assertEqual(out_proto.start, 1000)
    self.assertEqual(out_proto.end, 2000)


if __name__ == '__main__':
  absltest.main()
