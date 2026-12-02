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
"""Unit tests for `haplotype_labeler_v2` search engine and labeler."""

from collections.abc import Sequence
from unittest import mock

from absl.testing import absltest
from absl.testing import parameterized

from deepvariant.labeler import haplotype_labeler_v2
from third_party.nucleus.protos import reference_pb2
from third_party.nucleus.protos import variants_pb2
from third_party.nucleus.util import ranges


def _make_variant(
    reference_name: str,
    start: int,
    reference_bases: str,
    alternate_bases: Sequence[str],
    genotype: Sequence[int],
) -> variants_pb2.Variant:
  variant = variants_pb2.Variant(
      reference_name=reference_name,
      start=start,
      end=start + len(reference_bases),
      reference_bases=reference_bases,
      alternate_bases=alternate_bases,
  )
  variant.calls.add(genotype=genotype)
  return variant


class HaplotypeLabelerV2UnitTest(parameterized.TestCase):
  """Unit tests for `haplotype_labeler_v2` search engine and labeler."""

  @parameterized.named_parameters(
      dict(
          testcase_name='empty_variants',
          template_seq='ATCGATCG',
          contig_position=100,
          variants=[],
          alleles=[],
          expected='ATCGATCG',
      ),
      dict(
          testcase_name='reference_alleles_only',
          template_seq='ATCGATCG',
          contig_position=0,
          variants=[
              _make_variant('chr1', 1, 'T', ['G'], genotype=[1, 1]),
              _make_variant('chr1', 4, 'AT', ['A'], genotype=[1, 1]),
          ],
          alleles=[0, 0],
          expected='ATCGATCG',
      ),
      dict(
          testcase_name='snv_and_deletion',
          template_seq='ATCGATCG',
          contig_position=0,
          variants=[
              _make_variant('chr1', 1, 'T', ['G'], genotype=[1, 1]),
              _make_variant('chr1', 4, 'AT', ['A'], genotype=[1, 1]),
          ],
          alleles=[1, 1],
          expected='AGCGACG',
      ),
      dict(
          testcase_name='overlapping_active_variants_returns_none',
          template_seq='ATCGATCG',
          contig_position=0,
          variants=[
              _make_variant('chr1', 1, 'TCG', ['T'], genotype=[1, 1]),
              _make_variant('chr1', 2, 'C', ['A'], genotype=[1, 1]),
          ],
          alleles=[1, 1],
          expected=None,
      ),
      dict(
          testcase_name='variant_extending_past_template_end_returns_none',
          template_seq='ATCGATCG',
          contig_position=0,
          variants=[_make_variant('chr1', 6, 'CGAA', ['C'], genotype=[1, 1])],
          alleles=[1],
          expected=None,
      ),
      dict(
          testcase_name='common_suffix_trimmed_avoids_downstream_overlap',
          template_seq='ATCGATCG',
          contig_position=0,
          variants=[
              _make_variant('chr1', 1, 'TCG', ['ACG'], genotype=[1, 1]),
              _make_variant('chr1', 2, 'C', ['A'], genotype=[1, 1]),
          ],
          alleles=[1, 1],
          expected='AAAGATCG',
      ),
      dict(
          testcase_name='variant_without_calls_splices_alt',
          template_seq='ATCG',
          contig_position=0,
          variants=[
              variants_pb2.Variant(
                  reference_name='chr1',
                  start=1,
                  end=2,
                  reference_bases='T',
                  alternate_bases=['G'],
              )
          ],
          alleles=[1],
          expected='AGCG',
      ),
      dict(
          testcase_name='variant_with_hom_ref_gt_splices_requested_alt',
          template_seq='ATCG',
          contig_position=0,
          variants=[_make_variant('chr1', 1, 'T', ['G'], genotype=[0, 0])],
          alleles=[1],
          expected='AGCG',
      ),
      dict(
          testcase_name='unsorted_active_variants_spliced_in_start_order',
          template_seq='ATCG',
          contig_position=0,
          variants=[
              _make_variant('chr1', 3, 'G', ['A'], genotype=[-1, -1]),
              _make_variant('chr1', 1, 'T', ['G'], genotype=[0, 1]),
          ],
          alleles=[1, 1],
          expected='AGCA',
      ),
      dict(
          testcase_name='nonzero_contig_position_first_alt',
          template_seq='ATCGATCG',
          contig_position=100,
          variants=[
              _make_variant('chr1', 102, 'C', ['CAG', 'T'], genotype=[0, 1])
          ],
          alleles=[1],
          expected='ATCAGGATCG',
      ),
      dict(
          testcase_name='nonzero_contig_position_second_alt',
          template_seq='ATCGATCG',
          contig_position=100,
          variants=[
              _make_variant('chr1', 102, 'C', ['CAG', 'T'], genotype=[0, 2])
          ],
          alleles=[2],
          expected='ATTGATCG',
      ),
      dict(
          testcase_name='active_variant_before_contig_position_returns_none',
          template_seq='ATCGATCG',
          contig_position=100,
          variants=[_make_variant('chr1', 99, 'A', ['G'], genotype=[0, 1])],
          alleles=[1],
          expected=None,
      ),
      dict(
          testcase_name='inactive_variant_before_contig_position_ignored',
          template_seq='ATCGATCG',
          contig_position=100,
          variants=[_make_variant('chr1', 99, 'A', ['G'], genotype=[0, 1])],
          alleles=[0],
          expected='ATCGATCG',
      ),
      dict(
          testcase_name='star_allele_skipped_as_noop',
          template_seq='ATCGATCG',
          contig_position=100,
          variants=[_make_variant('chr1', 101, 'T', ['*'], genotype=[0, 1])],
          alleles=[1],
          expected='ATCGATCG',
      ),
      dict(
          testcase_name='gvcf_symbolic_allele_skipped_as_noop',
          template_seq='ATCGATCG',
          contig_position=100,
          variants=[_make_variant('chr1', 101, 'T', ['<*>'], genotype=[0, 1])],
          alleles=[1],
          expected='ATCGATCG',
      ),
      dict(
          testcase_name='alt_equal_to_ref_skipped_as_noop',
          template_seq='ATCGATCG',
          contig_position=100,
          variants=[_make_variant('chr1', 101, 'T', ['T'], genotype=[0, 1])],
          alleles=[1],
          expected='ATCGATCG',
      ),
      dict(
          testcase_name='adjacent_abutting_variants_splice_without_overlap',
          template_seq='ATCGATCG',
          contig_position=100,
          variants=[
              _make_variant('chr1', 101, 'TC', ['T'], genotype=[0, 1]),
              _make_variant('chr1', 103, 'G', ['GAA'], genotype=[0, 1]),
          ],
          alleles=[1, 1],
          expected='ATGAAATCG',
      ),
  )
  def test_build_haplotype_nt(
      self,
      template_seq: str,
      contig_position: int,
      variants: Sequence[variants_pb2.Variant],
      alleles: Sequence[int],
      expected: str | None,
  ):
    self.assertEqual(
        haplotype_labeler_v2.build_haplotype_nt(
            template_seq, contig_position, variants, alleles
        ),
        expected,
    )

  def test_build_haplotype_nt_mismatched_lengths_raises_value_error(self):
    variant = _make_variant('chr1', 101, 'T', ['G'], genotype=[0, 1])
    with self.assertRaises(ValueError):
      haplotype_labeler_v2.build_haplotype_nt(
          template_seq='ATCGATCG',
          contig_position=100,
          variants=[variant],
          alleles=[1, 0],
      )

  def setUp(self):
    super().setUp()
    self.mock_ref = mock.MagicMock()
    self.mock_ref.contig.return_value = reference_pb2.ContigInfo(
        name='chr1', n_bases=1000
    )
    self.mock_reader = mock.MagicMock()
    self.confident = ranges.RangeSet([ranges.make_range('chr1', 10, 100)])

  def test_constructor_validation(self):
    with self.assertRaisesRegex(
        ValueError, 'confident_regions cannot be None for HaplotypeLabeler.'
    ):
      haplotype_labeler_v2.HaplotypeLabeler(
          truth_vcf_reader=self.mock_reader,
          ref_reader=self.mock_ref,
          confident_regions=None,
      )
    labeler = haplotype_labeler_v2.HaplotypeLabeler(
        truth_vcf_reader=self.mock_reader,
        ref_reader=self.mock_ref,
        confident_regions=self.confident,
    )
    self.assertIsNotNone(labeler)

  def test_label_variants_raises_not_implemented(self):
    labeler = haplotype_labeler_v2.HaplotypeLabeler(
        truth_vcf_reader=self.mock_reader,
        ref_reader=self.mock_ref,
        confident_regions=self.confident,
    )
    variant1 = _make_variant('chr1', 20, 'A', ['G'], genotype=[-1, -1])
    region = ranges.make_range('chr1', 1, 100)
    with self.assertRaisesRegex(
        NotImplementedError, 'HAPLOTYPE_LABELER_V2 is not implemented yet.'
    ):
      list(labeler.label_variants([variant1], region))


if __name__ == '__main__':
  absltest.main()
