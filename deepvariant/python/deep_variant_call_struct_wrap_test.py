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
"""Tests for deep_variant_call_struct pybind wrapper."""

import pickle
from absl.testing import absltest
from deepvariant.protos import deepvariant_pb2
from deepvariant.python import deep_variant_call_struct
from third_party.nucleus.io.python import variant_struct


class DeepVariantCallStructWrapTest(absltest.TestCase):

  def test_read_support_struct_basic(self):
    rs = deep_variant_call_struct.ReadSupportStruct(
        read_name="read_1",
        is_low_quality=True,
        mapping_quality=60,
        average_base_quality=35,
        is_reverse_strand=True,
        is_methylated=False,
        sample_name="sample_A",
        methylation_level=80,
    )
    self.assertEqual(rs.read_name, "read_1")
    self.assertTrue(rs.is_low_quality)
    self.assertEqual(rs.mapping_quality, 60)
    self.assertEqual(rs.average_base_quality, 35)
    self.assertTrue(rs.is_reverse_strand)
    self.assertFalse(rs.is_methylated)
    self.assertEqual(rs.sample_name, "sample_A")
    self.assertEqual(rs.methylation_level, 80)

    # Test pickle
    pickled = pickle.dumps(rs)
    unpickled = pickle.loads(pickled)  # pylint: disable=g-unsafe-pickle-load
    self.assertEqual(rs, unpickled)

    # Test proto roundtrip
    proto = rs.to_proto()
    self.assertIsInstance(proto, deepvariant_pb2.DeepVariantCall.ReadSupport)
    self.assertEqual(proto.read_name, "read_1")
    self.assertTrue(proto.is_low_quality)
    from_proto = deep_variant_call_struct.ReadSupportStruct.from_proto(proto)
    self.assertEqual(rs, from_proto)

  def test_alt_allele_indices_struct_basic(self):
    a = deep_variant_call_struct.AltAlleleIndicesStruct([0, 1, 2])
    self.assertEqual(a.indices, [0, 1, 2])

    pickled = pickle.dumps(a)
    unpickled = pickle.loads(pickled)  # pylint: disable=g-unsafe-pickle-load
    self.assertEqual(a, unpickled)

    proto = a.to_proto()
    self.assertIsInstance(
        proto, deepvariant_pb2.CallVariantsOutput.AltAlleleIndices
    )
    self.assertEqual(list(proto.indices), [0, 1, 2])
    from_proto = deep_variant_call_struct.AltAlleleIndicesStruct.from_proto(
        proto
    )
    self.assertEqual(a, from_proto)

  def test_deep_variant_call_struct_roundtrip(self):
    v = variant_struct.VariantStruct(
        reference_name="chr20",
        start=1000,
        end=1001,
        reference_bases="A",
        alternate_bases=["C", "G"],
    )
    rs_c = deep_variant_call_struct.ReadSupportStruct(
        read_name="read_1/1",
        mapping_quality=60,
    )
    rs_ref = deep_variant_call_struct.ReadSupportStruct(
        read_name="read_ref_1",
        mapping_quality=50,
    )
    alt_indices = deep_variant_call_struct.AltAlleleIndicesStruct([0, 1])

    dv_call = deep_variant_call_struct.DeepVariantCallStruct(
        variant=v,
        allele_support={"C": ["read_1/1"], "G": ["read_2/1"]},
        rejected_allele_support={"T": ["read_3/1"]},
        allele_frequency={"C": 0.45, "G": 0.55},
        ref_support=["read_ref_1"],
        allele_support_ext={"C": [rs_c]},
        ref_support_ext=[rs_ref],
        allele_frequency_at_position={-1: 5, 0: 45, 1: 10},
        make_examples_alt_allele_indices=[alt_indices],
        methylation_p_value=0.05,
    )

    self.assertEqual(dv_call.variant.reference_name, "chr20")
    self.assertEqual(dv_call.allele_support["C"], ["read_1/1"])
    self.assertAlmostEqual(dv_call.allele_frequency["C"], 0.45, places=5)
    self.assertEqual(dv_call.ref_support, ["read_ref_1"])
    self.assertEqual(dv_call.allele_support_ext["C"][0].read_name, "read_1/1")
    self.assertEqual(dv_call.ref_support_ext[0].read_name, "read_ref_1")
    self.assertEqual(dv_call.allele_frequency_at_position[0], 45)
    self.assertEqual(
        dv_call.make_examples_alt_allele_indices[0].indices, [0, 1]
    )
    self.assertAlmostEqual(dv_call.methylation_p_value, 0.05, places=5)

    # Test pickle
    pickled = pickle.dumps(dv_call)
    unpickled = pickle.loads(pickled)  # pylint: disable=g-unsafe-pickle-load
    self.assertEqual(dv_call, unpickled)

    # Test proto roundtrip
    proto = dv_call.to_proto()
    self.assertIsInstance(proto, deepvariant_pb2.DeepVariantCall)
    self.assertEqual(proto.variant.reference_name, "chr20")
    self.assertEqual(proto.variant.start, 1000)
    self.assertEqual(list(proto.allele_support["C"].read_names), ["read_1/1"])
    self.assertEqual(
        proto.ref_support_ext.read_infos[0].read_name, "read_ref_1"
    )

    from_proto = deep_variant_call_struct.DeepVariantCallStruct.from_proto(
        proto
    )
    self.assertEqual(dv_call, from_proto)

  def test_empty_structs_to_proto_and_keyword_init(self):
    # Empty/default-constructed structs serialize to 0 bytes in proto3;
    # ensure to_proto() handles 0-byte ParseFromString return value cleanly.
    rs_empty = deep_variant_call_struct.ReadSupportStruct()
    rs_proto = rs_empty.to_proto()
    self.assertEqual(rs_proto.read_name, "")
    self.assertEqual(
        deep_variant_call_struct.ReadSupportStruct.from_proto(rs_proto),
        rs_empty,
    )

    alt_empty = deep_variant_call_struct.AltAlleleIndicesStruct()
    alt_proto = alt_empty.to_proto()
    self.assertEmpty(alt_proto.indices)
    self.assertEqual(
        deep_variant_call_struct.AltAlleleIndicesStruct.from_proto(alt_proto),
        alt_empty,
    )

    dv_empty = deep_variant_call_struct.DeepVariantCallStruct()
    dv_proto = dv_empty.to_proto()
    self.assertEqual(dv_proto.variant.reference_name, "")
    self.assertEqual(
        deep_variant_call_struct.DeepVariantCallStruct.from_proto(dv_proto),
        dv_empty,
    )

    # Keyword-only construction without passing `variant`.
    dv_kw = deep_variant_call_struct.DeepVariantCallStruct(
        ref_support=["read_a", "read_b"],
        methylation_p_value=0.25,
    )
    self.assertEqual(dv_kw.variant.reference_name, "")
    self.assertEqual(dv_kw.ref_support, ["read_a", "read_b"])
    self.assertAlmostEqual(dv_kw.methylation_p_value, 0.25, places=5)


if __name__ == "__main__":
  absltest.main()
