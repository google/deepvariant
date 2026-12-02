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
"""Prepares somatic query/truth VCFs and confident regions BED for Aardvark.

Performs three normalization steps before running `aardvark compare`:
1. Computes `eval_regions.bed` by restricting `--truth_bed` to `--ref_fai`
   contigs and intersecting with optional `--capture_bed` and `--regions`.
2. Filters `--query_vcf` to `PASS` somatic calls and normalizes to a single
   sample column with `GT = 0/1`.
3. Normalizes `--truth_vcf` to a single sample column with `GT = 0/1`
   (supporting 8-column sites-only SEQC2 VCFs, phased GIAB VCFs, and
   multi-sample VCFs) while retaining truth filter tags such as `PASS;HighConf`.
"""

import argparse
import bisect
from collections.abc import Iterable, Iterator, Mapping, Sequence
import gzip
import os
import re
import sys
from typing import TextIO

import pysam

Interval = tuple[int, int]
IntervalMap = dict[str, list[Interval]]

_COORD_PAT = r'(?:\d{1,3}(?:,\d{3})+|\d+)'
_REGION_LITERAL_RE = re.compile(rf'^([^,]+):({_COORD_PAT})-({_COORD_PAT})$')
_REGION_TOKEN_RE = re.compile(rf'[^,]+:{_COORD_PAT}-{_COORD_PAT}|[^,]+')


def parse_fai(fai_path: str) -> dict[str, int]:
  """Reads contig names and lengths (preserving order) from a FASTA `.fai`."""
  contigs: dict[str, int] = {}
  with open(fai_path, 'r', encoding='utf-8') as fai_file:
    for raw_line in fai_file:
      fields = raw_line.strip().split('\t')
      if not fields or not fields[0]:
        continue
      if len(fields) < 2:
        raise ValueError(f'Malformed .fai line in {fai_path}: {raw_line!r}')
      contigs[fields[0]] = int(fields[1])
  if not contigs:
    raise ValueError(f'No contigs found in reference .fai: {fai_path}')
  return contigs


def _open_text(path: str) -> TextIO:
  """Opens plain-text or `.gz` files in UTF-8 text mode."""
  if path.endswith('.gz'):
    return gzip.open(path, 'rt', encoding='utf-8')
  return open(path, 'r', encoding='utf-8')


def merge_intervals(intervals: Iterable[Interval]) -> list[Interval]:
  """Sorts and merges overlapping or adjacent 0-based half-open intervals."""
  sorted_ivs = sorted(iv for iv in intervals if iv[1] > iv[0])
  if not sorted_ivs:
    return []
  merged: list[Interval] = [sorted_ivs[0]]
  for start, end in sorted_ivs[1:]:
    prev_start, prev_end = merged[-1]
    if start <= prev_end:
      merged[-1] = (prev_start, max(prev_end, end))
    else:
      merged.append((start, end))
  return merged


def _intersect_lists(
    ivs_a: Sequence[Interval], ivs_b: Sequence[Interval]
) -> list[Interval]:
  """Intersects two sorted, non-overlapping interval lists."""
  out: list[Interval] = []
  i, j = 0, 0
  while i < len(ivs_a) and j < len(ivs_b):
    start = max(ivs_a[i][0], ivs_b[j][0])
    end = min(ivs_a[i][1], ivs_b[j][1])
    if end > start:
      out.append((start, end))
    if ivs_a[i][1] < ivs_b[j][1]:
      i += 1
    else:
      j += 1
  return out


def _intersect_maps(map_a: IntervalMap, map_b: IntervalMap) -> IntervalMap:
  """Intersects two contig-keyed interval maps."""
  out: IntervalMap = {}
  for chrom, ivs_a in map_a.items():
    inter = _intersect_lists(ivs_a, map_b.get(chrom, ()))
    if inter:
      out[chrom] = inter
  return out


def load_bed_intervals(
    bed_path: str, valid_contigs: Mapping[str, int]
) -> IntervalMap:
  """Loads, clamps to `valid_contigs`, and merges intervals from a BED file."""
  raw: IntervalMap = {}
  with _open_text(bed_path) as bed_file:
    for raw_line in bed_file:
      line = raw_line.rstrip('\r\n')
      if not line or line.startswith(('#', 'track', 'browser')):
        continue
      fields = line.split('\t') if '\t' in line else line.split()
      if len(fields) < 3 or fields[0] not in valid_contigs:
        continue
      chrom = fields[0]
      start = max(0, int(fields[1]))
      end = min(valid_contigs[chrom], int(fields[2]))
      if end > start:
        raw.setdefault(chrom, []).append((start, end))
  return {chrom: merge_intervals(ivs) for chrom, ivs in raw.items()}


def parse_regions_arg(
    regions_arg: str, valid_contigs: Mapping[str, int]
) -> IntervalMap:
  """Parses `--regions` (region literals or BED file paths) into intervals."""
  raw: IntervalMap = {}
  tokens: list[str] = []
  for ws_tok in regions_arg.split():
    if os.path.exists(ws_tok) or _REGION_LITERAL_RE.match(ws_tok):
      tokens.append(ws_tok)
    else:
      for sub in _REGION_TOKEN_RE.findall(ws_tok):
        stripped = sub.strip()
        if stripped:
          tokens.append(stripped)

  for token in tokens:
    if os.path.exists(token):
      for chrom, ivs in load_bed_intervals(token, valid_contigs).items():
        raw.setdefault(chrom, []).extend(ivs)
      continue
    match = _REGION_LITERAL_RE.match(token)
    if match:
      chrom = match.group(1)
      if chrom not in valid_contigs:
        continue
      start = max(0, int(match.group(2).replace(',', '')) - 1)
      end = min(valid_contigs[chrom], int(match.group(3).replace(',', '')))
      if end > start:
        raw.setdefault(chrom, []).append((start, end))
    elif token in valid_contigs:
      raw.setdefault(token, []).append((0, valid_contigs[token]))
    else:
      raise ValueError(
          f'Unrecognized region token or missing BED path: {token!r}'
      )
  return {chrom: merge_intervals(ivs) for chrom, ivs in raw.items()}


def build_eval_regions(
    truth_bed: str,
    valid_contigs: Mapping[str, int],
    capture_bed: str | None = None,
    regions: str | None = None,
) -> list[tuple[str, int, int]]:
  """Computes `.fai`-ordered `(chrom, start, end)` evaluation intervals."""
  current = load_bed_intervals(truth_bed, valid_contigs)
  if capture_bed:
    current = _intersect_maps(
        current, load_bed_intervals(capture_bed, valid_contigs)
    )
  if regions:
    current = _intersect_maps(
        current, parse_regions_arg(regions, valid_contigs)
    )
  ordered: list[tuple[str, int, int]] = []
  for chrom in valid_contigs:
    for start, end in current.get(chrom, ()):
      ordered.append((chrom, start, end))
  if not ordered:
    raise ValueError(
        'Resulting evaluation BED is empty after intersecting truth_bed '
        f'({truth_bed!r}), capture_bed ({capture_bed!r}), and regions '
        f'({regions!r}).'
    )
  return ordered


def write_bed(
    intervals: Iterable[tuple[str, int, int]], output_bed_path: str
) -> None:
  """Writes 3-column tab-delimited BED intervals to `output_bed_path`."""
  os.makedirs(os.path.dirname(os.path.abspath(output_bed_path)), exist_ok=True)
  with open(output_bed_path, 'w', encoding='utf-8') as out_file:
    for chrom, start, end in intervals:
      out_file.write(f'{chrom}\t{start}\t{end}\n')


def _overlaps_intervals(start: int, stop: int, ivs: Sequence[Interval]) -> bool:
  """Checks if `[start, stop)` overlaps sorted, disjoint `ivs`."""
  if not ivs:
    return False
  end = max(stop, start + 1)
  idx = bisect.bisect_left(ivs, (end, -1)) - 1
  return idx >= 0 and ivs[idx][1] > start


def _exceeds_indel_limits(
    ref: str,
    alts: Sequence[str] | None,
    max_insertion_size: int | None,
    max_deletion_size: int | None,
) -> bool:
  """Checks whether any ALT allele exceeds optional indel size thresholds."""
  if max_insertion_size is None and max_deletion_size is None:
    return False
  for alt in alts or ():
    if alt == '*' or alt.startswith('<'):
      continue
    if max_insertion_size is not None and len(alt) - len(ref) > (
        max_insertion_size
    ):
      return True
    if max_deletion_size is not None and len(ref) - len(alt) > (
        max_deletion_size
    ):
      return True
  return False


def _build_output_header(
    in_header: pysam.VariantHeader,
    valid_contigs: Mapping[str, int],
    sample_name: str,
) -> pysam.VariantHeader:
  """Builds a single-sample VCF header restricted to `valid_contigs`."""
  out_header = pysam.VariantHeader()
  for hrec in in_header.records:
    if hrec.key == 'fileformat':
      continue
    if hrec.key == 'contig':
      if hrec.get('ID') in valid_contigs:
        out_header.add_record(hrec)
      continue
    if hrec.key == 'FILTER' and hrec.get('ID') in out_header.filters:
      continue
    if hrec.key == 'SAMPLE' and hrec.get('ID') not in (None, sample_name):
      continue
    out_header.add_record(hrec)
  for chrom, length in valid_contigs.items():
    if chrom not in out_header.contigs:
      out_header.contigs.add(chrom, length=length)
  if 'GT' not in out_header.formats:
    out_header.formats.add(
        'GT', number=1, type='String', description='Genotype'
    )
  out_header.add_sample(sample_name)
  return out_header


def _iter_candidates(
    vcf_in: pysam.VariantFile,
    eval_map: IntervalMap | None,
) -> Iterator[pysam.VariantRecord]:
  """Yields candidate VCF records, using indexed fetches when available."""
  if (
      eval_map is not None
      and vcf_in.index is not None
      and set(eval_map).issubset(vcf_in.header.contigs)
  ):
    for chrom in vcf_in.header.contigs:
      ivs = eval_map.get(chrom)
      if not ivs:
        continue
      for rec in vcf_in.fetch(chrom, ivs[0][0], ivs[-1][1]):
        if _overlaps_intervals(rec.start, rec.stop, ivs):
          yield rec
    return

  for rec in vcf_in:
    if eval_map is None or _overlaps_intervals(
        rec.start, rec.stop, eval_map.get(rec.contig, ())
    ):
      yield rec


def normalize_vcf(
    in_vcf: str,
    out_vcf: str,
    valid_contigs: Mapping[str, int],
    pass_only: bool,
    eval_map: IntervalMap | None = None,
    threads: int = 4,
    max_insertion_size: int | None = None,
    max_deletion_size: int | None = None,
) -> None:
  """Normalizes `in_vcf` to a BGZF single-sample `GT=0/1` VCF and indexes it."""
  os.makedirs(os.path.dirname(os.path.abspath(out_vcf)), exist_ok=True)
  with pysam.VariantFile(in_vcf, threads=threads) as vcf_in:
    in_samples = list(vcf_in.header.samples)
    has_samples = bool(in_samples)
    if len(in_samples) > 1:
      vcf_in.subset_samples([in_samples[0]])
    sample_name = in_samples[0] if has_samples else 'SAMPLE'
    out_header = _build_output_header(vcf_in.header, valid_contigs, sample_name)
    known_hrecs = len(vcf_in.header.records)

    with pysam.VariantFile(
        out_vcf, 'wz', header=out_header, threads=threads
    ) as vcf_out:
      for rec in _iter_candidates(vcf_in, eval_map):
        if rec.contig not in valid_contigs:
          continue
        if pass_only and tuple(rec.filter.keys()) != ('PASS',):
          continue
        if _exceeds_indel_limits(
            rec.ref, rec.alts, max_insertion_size, max_deletion_size
        ):
          continue

        cur_hrecs = len(vcf_in.header.records)
        if cur_hrecs > known_hrecs:
          for hrec in list(vcf_in.header.records)[known_hrecs:]:
            rec_id = hrec.get('ID')
            if (
                (hrec.key == 'contig' and rec_id not in valid_contigs)
                or (hrec.key == 'FORMAT' and rec_id in vcf_out.header.formats)
                or (hrec.key == 'FILTER' and rec_id in vcf_out.header.filters)
                or (hrec.key == 'INFO' and rec_id in vcf_out.header.info)
            ):
              continue
            vcf_out.header.add_record(hrec)
          known_hrecs = cur_hrecs

        if has_samples:
          out_rec = rec.copy()
          out_rec.translate(vcf_out.header)
          sample = out_rec.samples[0]
          if 'GT' in out_rec.format or not out_rec.format:
            sample['GT'] = (0, 1)
            sample.phased = False
          else:
            saved = dict(sample.items())
            sample.clear()
            sample['GT'] = (0, 1)
            sample.update(saved)
        else:
          out_rec = vcf_out.new_record(
              contig=rec.contig,
              start=rec.start,
              stop=rec.stop,
              alleles=rec.alleles,
              id=rec.id,
              qual=rec.qual,
              filter=tuple(rec.filter.keys()),
              info=dict(rec.info),
          )
          out_rec.samples[0]['GT'] = (0, 1)
        vcf_out.write(out_rec)

  pysam.tabix_index(out_vcf, preset='vcf', force=True)


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
  """Parses command-line arguments."""
  parser = argparse.ArgumentParser(
      description=(
          'Prepare DeepSomatic query VCF, somatic truth VCF, and intersected '
          'confident regions BED for Aardvark benchmarking.'
      )
  )
  parser.add_argument('--query_vcf', required=True, help='Query VCF path.')
  parser.add_argument('--truth_vcf', required=True, help='Truth VCF path.')
  parser.add_argument('--truth_bed', required=True, help='Confident BED path.')
  parser.add_argument('--ref_fai', required=True, help='Reference .fai path.')
  parser.add_argument('--output_dir', required=True, help='Output directory.')
  parser.add_argument('--capture_bed', default=None, help='Capture BED path.')
  parser.add_argument(
      '--regions',
      default=None,
      help='Optional space/comma-separated regions or BED/BED.gz path(s).',
  )
  parser.add_argument(
      '--threads', type=int, default=4, help='BGZF compression threads.'
  )
  parser.add_argument('--max_insertion_size', type=int, default=None)
  parser.add_argument('--max_deletion_size', type=int, default=None)
  return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
  """Runs BED intersection and query/truth VCF preparation for Aardvark."""
  args = parse_args(argv)
  os.makedirs(args.output_dir, exist_ok=True)

  valid_contigs = parse_fai(args.ref_fai)
  eval_intervals = build_eval_regions(
      truth_bed=args.truth_bed,
      valid_contigs=valid_contigs,
      capture_bed=args.capture_bed,
      regions=args.regions,
  )
  write_bed(eval_intervals, os.path.join(args.output_dir, 'eval_regions.bed'))

  eval_map: IntervalMap | None = None
  if args.capture_bed or args.regions:
    eval_map = {}
    for chrom, start, end in eval_intervals:
      eval_map.setdefault(chrom, []).append((start, end))

  normalize_vcf(
      in_vcf=args.query_vcf,
      out_vcf=os.path.join(args.output_dir, 'query.prepared.vcf.gz'),
      valid_contigs=valid_contigs,
      pass_only=True,
      eval_map=eval_map,
      threads=args.threads,
      max_insertion_size=args.max_insertion_size,
      max_deletion_size=args.max_deletion_size,
  )
  normalize_vcf(
      in_vcf=args.truth_vcf,
      out_vcf=os.path.join(args.output_dir, 'truth.prepared.vcf.gz'),
      valid_contigs=valid_contigs,
      pass_only=False,
      eval_map=eval_map,
      threads=args.threads,
      max_insertion_size=args.max_insertion_size,
      max_deletion_size=args.max_deletion_size,
  )
  return 0


if __name__ == '__main__':
  sys.exit(main())
