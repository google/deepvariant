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
"""Unit tests for prepare_somatic_aardvark."""

import gzip
import os
import tempfile
import unittest

import pysam

from deepvariant.opensource_only.scripts import prepare_somatic_aardvark as psa


class PrepareSomaticAardvarkTest(unittest.TestCase):
  """Tests BED intersection and somatic VCF normalization for Aardvark."""

  def setUp(self):
    super().setUp()
    self._tmpdir_obj = tempfile.TemporaryDirectory()
    self.tmpdir = self._tmpdir_obj.name
    self.fai_path = os.path.join(self.tmpdir, 'ref.fa.fai')
    with open(self.fai_path, 'w', encoding='utf-8') as fai_file:
      fai_file.write('chr1\t248956422\t112\t70\t71\n')
      fai_file.write('chr2\t242193529\t252513167\t70\t71\n')
    self.contigs = psa.parse_fai(self.fai_path)

  def tearDown(self):
    self._tmpdir_obj.cleanup()
    super().tearDown()

  def _write_text_vcf(self, name: str, lines: list[str]) -> str:
    path = os.path.join(self.tmpdir, name)
    with open(path, 'w', encoding='utf-8') as out_file:
      out_file.writelines(lines)
    return path

  def test_build_eval_regions_intersects_capture_and_comma_region(self):
    truth_bed = os.path.join(self.tmpdir, 'truth.bed.gz')
    with gzip.open(truth_bed, 'wt', encoding='utf-8') as bed_file:
      bed_file.write('# header comment\r\n')
      bed_file.write('track name="confident"\r\n')
      bed_file.write('chr1\t9999900\t10050000\r\n')
      bed_file.write('chr1\t10040000\t10090000\r\n')
      bed_file.write('chr2\t100\t500\r\n')
      bed_file.write('chrUn_decoy\t0\t1000\r\n')

    capture_bed = os.path.join(self.tmpdir, 'capture.bed')
    with open(capture_bed, 'w', encoding='utf-8') as bed_file:
      bed_file.write('browser position chr1:1-1000\n')
      bed_file.write('chr1\t10010000\t10080000\n')
      bed_file.write('chr2\t200\t400\n')

    eval_ivs = psa.build_eval_regions(
        truth_bed=truth_bed,
        valid_contigs=self.contigs,
        capture_bed=capture_bed,
        regions='chr1:10,000,000-10,060,000',
    )
    self.assertEqual(eval_ivs, [('chr1', 10010000, 10060000)])

  def test_build_eval_regions_whole_contig_and_bed_region(self):
    truth_bed = os.path.join(self.tmpdir, 'truth.bed')
    with open(truth_bed, 'w', encoding='utf-8') as bed_file:
      bed_file.write('chr2\t1000\t2000\n')
      bed_file.write('chr1\t100\t300\n')

    reg_bed = os.path.join(self.tmpdir, 'reg.bed')
    with open(reg_bed, 'w', encoding='utf-8') as bed_file:
      bed_file.write('chr1\t200\t400\n')

    eval_whole = psa.build_eval_regions(
        truth_bed=truth_bed,
        valid_contigs=self.contigs,
        regions='chr1,chr2',
    )
    self.assertEqual(eval_whole, [('chr1', 100, 300), ('chr2', 1000, 2000)])

    eval_from_bed = psa.build_eval_regions(
        truth_bed=truth_bed,
        valid_contigs=self.contigs,
        regions=reg_bed,
    )
    self.assertEqual(eval_from_bed, [('chr1', 200, 300)])

  def test_parse_regions_arg_comma_separated_literals_and_numeric_contigs(self):
    numeric_contigs = {'1': 50000, '2': 40000}
    self.assertEqual(
        psa.parse_regions_arg('1:10000-20000,2', numeric_contigs),
        {'1': [(9999, 20000)], '2': [(0, 40000)]},
    )
    self.assertEqual(
        psa.parse_regions_arg(
            'chr1:10,000-20,000,chr2:30,000-40,000', self.contigs
        ),
        {'chr1': [(9999, 20000)], 'chr2': [(29999, 40000)]},
    )
    self.assertEqual(
        psa.parse_regions_arg('chr1:10,000-20,000,chr2', self.contigs),
        {'chr1': [(9999, 20000)], 'chr2': [(0, 242193529)]},
    )

  def test_build_eval_regions_raises_when_empty(self):
    truth_bed = os.path.join(self.tmpdir, 'truth.bed')
    with open(truth_bed, 'w', encoding='utf-8') as bed_file:
      bed_file.write('chr1\t100\t200\n')

    with self.assertRaisesRegex(ValueError, 'empty'):
      psa.build_eval_regions(
          truth_bed=truth_bed,
          valid_contigs=self.contigs,
          regions='chr2:500-600',
      )

  def test_normalize_query_vcf_filters_to_pass_sets_het_gt_and_indexes(self):
    in_vcf = self._write_text_vcf(
        'query.vcf',
        [
            '##fileformat=VCFv4.2\n',
            '##FILTER=<ID=GERMLINE,Description="Germline">\n',
            '##FILTER=<ID=RefCall,Description="Reference call">\n',
            '##contig=<ID=chr1,length=248956422>\n',
            '##contig=<ID=chrUn_extra,length=999>\n',
            '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n',
            '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\tNORMAL\n',
            'chr1\t100\t.\tA\tG\t40.0\tPASS\t.\tGT:DP\t1/1:50\t0/0:45\n',
            'chr1\t200\t.\tC\tT\t12.0\tGERMLINE\t.\tGT:DP\t0/1:30\t0/1:32\n',
            'chr1\t300\t.\tG\tA\t0.0\tRefCall\t.\tDP\t60\t55\n',
            'chr1\t400\t.\tT\tC\t35.0\tPASS\t.\tDP\t42\t40\n',
            'chrUn_extra\t50\t.\tA\tC\t50.0\tPASS\t.\tGT:DP\t0/1:20\t0/0:20\n',
        ],
    )
    out_vcf = os.path.join(self.tmpdir, 'query.prepared.vcf.gz')
    psa.normalize_vcf(
        in_vcf=in_vcf,
        out_vcf=out_vcf,
        valid_contigs=self.contigs,
        pass_only=True,
        threads=1,
    )
    self.assertTrue(os.path.exists(f'{out_vcf}.tbi'))

    with pysam.VariantFile(out_vcf) as vcf:
      self.assertEqual(list(vcf.header.samples), ['TUMOR'])
      self.assertIn('chr1', vcf.header.contigs)
      self.assertNotIn('chrUn_extra', vcf.header.contigs)
      recs = list(vcf.fetch('chr1', 0, 500))
      self.assertEqual([r.pos for r in recs], [100, 400])
      for rec, expected_dp in zip(recs, (50, 42)):
        self.assertEqual(list(rec.format.keys()), ['GT', 'DP'])
        self.assertEqual(rec.samples['TUMOR']['GT'], (0, 1))
        self.assertFalse(rec.samples['TUMOR'].phased)
        self.assertEqual(rec.samples['TUMOR']['DP'], expected_dp)

  def test_normalize_truth_vcf_handles_seqc2_sites_only_and_indel_limits(self):
    in_vcf = self._write_text_vcf(
        'seqc2.vcf',
        [
            '##fileformat=VCFv4.2\n',
            '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n',
            'chr1\t10014815\t.\tC\tT\t.\tPASS;HighConf\tTYPE=SNV\n',
            'chr1\t10020000\t.\tA\tATCG\t.\tPASS;HighConf\tTYPE=INDEL\n',
        ],
    )
    out_vcf = os.path.join(self.tmpdir, 'seqc2.prepared.vcf.gz')
    psa.normalize_vcf(
        in_vcf=in_vcf,
        out_vcf=out_vcf,
        valid_contigs=self.contigs,
        pass_only=False,
        threads=1,
        max_insertion_size=2,
    )
    self.assertTrue(os.path.exists(f'{out_vcf}.tbi'))

    with pysam.VariantFile(out_vcf) as vcf:
      self.assertEqual(list(vcf.header.samples), ['SAMPLE'])
      recs = list(vcf)
      self.assertEqual(len(recs), 1)
      self.assertEqual(recs[0].pos, 10014815)
      # HTSlib normalizes non-standard 'PASS;HighConf' to ('HighConf',) per
      # VCF v4.2 (where PASS is mutually exclusive with named filter tags).
      self.assertEqual(tuple(recs[0].filter.keys()), ('HighConf',))
      self.assertEqual(recs[0].info['TYPE'], 'SNV')
      self.assertEqual(recs[0].samples['SAMPLE']['GT'], (0, 1))

  def test_normalize_vcf_handles_zero_passing_records(self):
    in_vcf = self._write_text_vcf(
        'empty_pass.vcf',
        [
            '##fileformat=VCFv4.2\n',
            '##FILTER=<ID=RefCall,Description="RefCall">\n',
            '##contig=<ID=chr1,length=248956422>\n',
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n',
            '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\n',
            'chr1\t100\t.\tA\tG\t5.0\tRefCall\t.\tGT\t0/1\n',
        ],
    )
    out_vcf = os.path.join(self.tmpdir, 'empty.prepared.vcf.gz')
    psa.normalize_vcf(
        in_vcf=in_vcf,
        out_vcf=out_vcf,
        valid_contigs=self.contigs,
        pass_only=True,
        threads=1,
    )
    self.assertTrue(os.path.exists(f'{out_vcf}.tbi'))
    with pysam.VariantFile(out_vcf) as vcf:
      self.assertEqual(list(vcf), [])

  def test_main_end_to_end_with_indexed_phased_hg008_and_region_filter(self):
    truth_plain = self._write_text_vcf(
        'hg008.vcf',
        [
            '##fileformat=VCFv4.2\n',
            '##contig=<ID=chr1,length=248956422>\n',
            '##contig=<ID=chr2,length=242193529>\n',
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n',
            '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n',
            '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG008-T\n',
            'chr1\t500\t.\tG\tT\t50\tPASS\t.\tGT:PS\t1|.:100\n',
            'chr1\t1500\t.\tA\tC\t50\tPASS\t.\tGT:PS\t.|1:200\n',
            'chr2\t600\t.\tT\tG\t50\tPASS\t.\tGT:PS\t1|.:300\n',
        ],
    )
    truth_gz = os.path.join(self.tmpdir, 'hg008.vcf.gz')
    pysam.tabix_compress(truth_plain, truth_gz)
    pysam.tabix_index(truth_gz, preset='vcf')

    query_plain = self._write_text_vcf(
        'query_e2e.vcf',
        [
            '##fileformat=VCFv4.2\n',
            '##contig=<ID=chr1,length=248956422>\n',
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n',
            '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\n',
            'chr1\t500\t.\tG\tT\t45\tPASS\t.\tGT\t1/1\n',
            'chr1\t1500\t.\tA\tC\t45\tPASS\t.\tGT\t0/1\n',
        ],
    )
    truth_bed = os.path.join(self.tmpdir, 'hg008.bed')
    with open(truth_bed, 'w', encoding='utf-8') as bed_file:
      bed_file.write('chr1\t100\t1000\n')
      bed_file.write('chr1\t1200\t2000\n')
      bed_file.write('chr2\t100\t1000\n')

    out_dir = os.path.join(self.tmpdir, 'prepared')
    rc = psa.main([
        '--query_vcf',
        query_plain,
        '--truth_vcf',
        truth_gz,
        '--truth_bed',
        truth_bed,
        '--ref_fai',
        self.fai_path,
        '--regions',
        'chr1:1-1,000',
        '--threads',
        '1',
        '--output_dir',
        out_dir,
    ])
    self.assertEqual(rc, 0)

    with open(
        os.path.join(out_dir, 'eval_regions.bed'), 'r', encoding='utf-8'
    ) as bed_file:
      self.assertEqual(bed_file.read(), 'chr1\t100\t1000\n')

    with pysam.VariantFile(
        os.path.join(out_dir, 'truth.prepared.vcf.gz')
    ) as vcf:
      recs = list(vcf)
      self.assertEqual([(r.contig, r.pos) for r in recs], [('chr1', 500)])
      self.assertEqual(recs[0].samples['HG008-T']['GT'], (0, 1))
      self.assertFalse(recs[0].samples['HG008-T'].phased)
      self.assertEqual(recs[0].samples['HG008-T']['PS'], 100)


if __name__ == '__main__':
  unittest.main()
