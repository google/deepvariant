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
"""Tests for variant_struct pybind module."""

import copy
import pickle

from absl.testing import absltest

from third_party.nucleus.io.python import range_struct
from third_party.nucleus.io.python import variant_struct
from third_party.nucleus.protos import variants_pb2


class VariantStructTest(absltest.TestCase):

  def test_call_struct_basic_and_accessors(self):
    call = variant_struct.VariantCallStruct(
        call_set_name='sample1',
        genotype=[0, 1],
        is_phased=True,
        genotype_likelihood=[-10.0, 0.0, -20.0],
        info={'DP': ['30'], 'AD': ['15', '15']},
    )
    self.assertEqual(call.call_set_name, 'sample1')
    self.assertEqual(call.genotype, [0, 1])
    self.assertTrue(call.is_phased)
    self.assertEqual(call.genotype_likelihood, [-10.0, 0.0, -20.0])
    self.assertEqual(call.info, {'DP': ['30'], 'AD': ['15', '15']})

  def test_call_struct_equality(self):
    c1 = variant_struct.VariantCallStruct(
        call_set_name='sample1', genotype=[0, 1]
    )
    c2 = variant_struct.VariantCallStruct(
        call_set_name='sample1', genotype=[0, 1]
    )
    c3 = variant_struct.VariantCallStruct(
        call_set_name='sample1', genotype=[1, 1]
    )
    self.assertEqual(c1, c2)
    self.assertNotEqual(c1, c3)

  def test_set_and_get_info(self):
    v = variant_struct.VariantStruct()
    v.set_info('IS_TANDEM_DUP', True)
    v.set_info('IS_FALSE_FLAG', False)
    v.set_info('DP', 42)
    v.set_info('MQ', 0.25)
    v.set_info('AF', 0.25)
    v.set_info('AD', [30])
    self.assertIs(v.get_info('IS_TANDEM_DUP'), True)
    self.assertIs(v.get_info('IS_FALSE_FLAG'), False)
    self.assertEqual(v.get_info('DP'), 42)
    self.assertAlmostEqual(v.get_info('MQ'), 0.25)
    self.assertEqual(v.get_info('AF'), [0.25])
    self.assertEqual(v.get_info('AD'), [30])
    v.set_info('AD', [30, 12])
    self.assertEqual(v.get_info('AD'), [30, 12])
    self.assertIsNone(v.get_info('MISSING'))
    self.assertEqual(v.get_info('MISSING', 'fallback'), 'fallback')

  def test_call_struct_proto_conversions(self):
    proto = variants_pb2.VariantCall(
        call_set_name='sample1',
        genotype=[0, 1],
        is_phased=True,
        genotype_likelihood=[-0.04, -1.5, -20.0],
    )
    proto.info['DP'].values.add(int_value=30)
    proto.info['GQ'].values.add(string_value='60')

    call = variant_struct.VariantCallStruct.from_proto(proto)
    self.assertEqual(call.call_set_name, 'sample1')
    self.assertEqual(call.genotype, [0, 1])
    self.assertTrue(call.is_phased)
    self.assertEqual(call.info['DP'], ['30'])
    self.assertEqual(call.info['GQ'], ['60'])

    out_proto = call.to_proto()
    self.assertEqual(out_proto.call_set_name, 'sample1')
    self.assertEqual(list(out_proto.genotype), [0, 1])
    self.assertTrue(out_proto.is_phased)
    self.assertEqual(out_proto.info['DP'].values[0].int_value, 30)
    self.assertEqual(out_proto.info['GQ'].values[0].int_value, 60)

  def test_variant_struct_basic_and_properties(self):
    v = variant_struct.VariantStruct(
        reference_name='chr1',
        start=100,
        end=101,
        reference_bases='A',
        alternate_bases=['T'],
        alternate_bases_rejected=['C'],
        names=['rs123'],
        filters=['PASS'],
        quality=50.0,
        info={'AF': ['0.5']},
    )
    self.assertEqual(v.reference_name, 'chr1')
    self.assertEqual(v.start, 100)
    self.assertEqual(v.end, 101)
    self.assertEqual(v.reference_bases, 'A')
    self.assertEqual(v.alternate_bases, ['T'])
    self.assertEqual(v.alternate_bases_rejected, ['C'])
    self.assertEqual(v.names, ['rs123'])
    self.assertEqual(v.filters, ['PASS'])
    self.assertEqual(v.filter, ['PASS'])  # Test alias
    self.assertEqual(v.quality, 50.0)
    self.assertEqual(v.info, {'AF': ['0.5']})

    # Test setting filter property
    v.filter = ['LowQual', 'PASS']
    self.assertEqual(v.filters, ['LowQual', 'PASS'])
    self.assertEqual(v.filter, ['LowQual', 'PASS'])

    # Test range method
    r = v.range()
    self.assertIsInstance(r, range_struct.RangeStruct)
    self.assertEqual(r.reference_name, 'chr1')
    self.assertEqual(r.start, 100)
    self.assertEqual(r.end, 101)

  def test_variant_struct_equality(self):
    v1 = variant_struct.VariantStruct(
        reference_name='chr20',
        start=1000,
        end=1001,
        reference_bases='G',
        alternate_bases=['A'],
    )
    v2 = variant_struct.VariantStruct(
        reference_name='chr20',
        start=1000,
        end=1001,
        reference_bases='G',
        alternate_bases=['A'],
    )
    v3 = variant_struct.VariantStruct(
        reference_name='chr20',
        start=1000,
        end=1001,
        reference_bases='G',
        alternate_bases=['T'],
    )
    self.assertEqual(v1, v2)
    self.assertNotEqual(v1, v3)

  def test_variant_struct_proto_conversions(self):
    proto = variants_pb2.Variant(
        reference_name='chr22',
        start=5000,
        end=5001,
        reference_bases='C',
        alternate_bases=['T'],
        alternate_bases_rejected=['G'],
        names=['rs999'],
        filter=['PASS'],
        quality=99.0,
    )
    proto.info['DP'].values.add(int_value=50)
    c = proto.calls.add()
    c.call_set_name = 'sample1'
    c.genotype.extend([0, 1])

    v = variant_struct.VariantStruct.from_proto(proto)
    self.assertEqual(v.reference_name, 'chr22')
    self.assertEqual(v.start, 5000)
    self.assertEqual(v.end, 5001)
    self.assertEqual(v.reference_bases, 'C')
    self.assertEqual(v.alternate_bases, ['T'])
    self.assertEqual(v.alternate_bases_rejected, ['G'])
    self.assertEqual(v.names, ['rs999'])
    self.assertEqual(v.filters, ['PASS'])
    self.assertEqual(v.filter, ['PASS'])
    self.assertEqual(v.quality, 99.0)
    self.assertEqual(v.info['DP'], ['50'])
    self.assertLen(v.calls, 1)
    self.assertEqual(v.calls[0].call_set_name, 'sample1')
    self.assertEqual(v.calls[0].genotype, [0, 1])

    out_proto = v.to_proto()
    self.assertEqual(out_proto.reference_name, 'chr22')
    self.assertEqual(out_proto.start, 5000)
    self.assertEqual(out_proto.end, 5001)
    self.assertEqual(out_proto.reference_bases, 'C')
    self.assertEqual(list(out_proto.alternate_bases), ['T'])
    self.assertEqual(list(out_proto.alternate_bases_rejected), ['G'])
    self.assertEqual(list(out_proto.names), ['rs999'])
    self.assertEqual(list(out_proto.filter), ['PASS'])
    self.assertEqual(out_proto.quality, 99.0)
    self.assertLen(out_proto.calls, 1)
    self.assertEqual(out_proto.calls[0].call_set_name, 'sample1')
    self.assertEqual(list(out_proto.calls[0].genotype), [0, 1])

  def test_module_level_helpers(self):
    proto = variants_pb2.Variant(
        reference_name='chr1',
        start=10,
        end=11,
        reference_bases='A',
        alternate_bases=['C'],
    )
    v = variant_struct.VariantStructFromProto(proto)
    self.assertEqual(v.reference_name, 'chr1')
    self.assertEqual(v.alternate_bases, ['C'])

    out_proto = variants_pb2.Variant()
    variant_struct.VariantStructToProto(out_proto, v)
    self.assertEqual(out_proto.reference_name, 'chr1')
    self.assertEqual(list(out_proto.alternate_bases), ['C'])

  def test_helpers_and_copy_and_pickle(self):

    v = variant_struct.VariantStruct(
        reference_name='chr1',
        start=100,
        end=101,
        reference_bases='A',
        alternate_bases=['T'],
    )
    v.add_alternate_base('C')
    v.add_filter('PASS')
    v.add_name('rs100')
    v.set_info('DP', 50)
    v.add_info_value('DP', '60')
    v.set_info('IS_TANDEM_DUP', True)
    v.set_info('IS_NEAR_TANDEM_DUP', False)
    v.set_info('BAM_FNAME', 'sample.bam')

    call = variant_struct.VariantCallStruct(call_set_name='s1', genotype=[0])
    call.add_genotype(1)
    call.set_info('AD', [20, 30])
    call.set_info('NDP', 25)
    call.set_info('NAF', 0.025)
    v.add_call(call)

    self.assertEqual(v.alternate_bases, ['T', 'C'])
    self.assertEqual(v.filters, ['PASS'])
    self.assertEqual(v.names, ['rs100'])
    self.assertEqual(v.info['DP'], ['50', '60'])
    self.assertEqual(v.info['IS_TANDEM_DUP'], ['true'])
    self.assertEqual(v.info['IS_NEAR_TANDEM_DUP'], ['false'])
    self.assertEqual(v.info['BAM_FNAME'], ['sample.bam'])
    self.assertEqual(v.calls[0].info['AD'], ['20', '30'])
    self.assertEqual(v.calls[0].info['NDP'], ['25'])
    self.assertEqual(v.calls[0].info['NAF'], ['0.025'])

    # Test pickle
    pickled_v = pickle.loads(pickle.dumps(v))  # pylint: disable=g-unsafe-pickle-load
    self.assertEqual(pickled_v, v)

    pickled_c = pickle.loads(pickle.dumps(call))  # pylint: disable=g-unsafe-pickle-load
    self.assertEqual(pickled_c, call)

    # Test deepcopy
    copied_v = copy.deepcopy(v)
    self.assertEqual(copied_v, v)

    # Test CopyFrom
    v2 = variant_struct.VariantStruct()
    v2.CopyFrom(v)
    self.assertEqual(v2, v)

    c2 = variant_struct.VariantCallStruct()
    c2.CopyFrom(call)
    self.assertEqual(c2, call)

    # Test Clear
    v2.Clear()
    self.assertEqual(v2.reference_name, '')
    self.assertEqual(v2.start, 0)
    self.assertEmpty(v2.alternate_bases)

    c2.Clear()
    self.assertEqual(c2.call_set_name, '')
    self.assertEmpty(c2.genotype)


if __name__ == '__main__':
  absltest.main()
