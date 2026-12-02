/*
 * Copyright 2017 Google LLC.
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions
 * are met:
 *
 * 1. Redistributions of source code must retain the above copyright notice,
 *    this list of conditions and the following disclaimer.
 *
 * 2. Redistributions in binary form must reproduce the above copyright
 *    notice, this list of conditions and the following disclaimer in the
 *    documentation and/or other materials provided with the distribution.
 *
 * 3. Neither the name of the copyright holder nor the names of its
 *    contributors may be used to endorse or promote products derived from this
 *    software without specific prior written permission.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
 * AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 * IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
 * ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
 * LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
 * CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
 * SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
 * INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
 * CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
 * ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
 * POSSIBILITY OF SUCH DAMAGE.
 */

#include "deepvariant/realigner/ssw.h"

#include <stdio.h>

#include <string>

#include "absl/strings/str_format.h"

namespace learning {
namespace genomics {
namespace deepvariant {

using std::string;

// This exercises a bug in gcc 5.4.  internal
// Building libssw with -fno-inline should work around it.
// Updated Oct 2022: Even though we no longer need the workaround, I'm keeping
// this test.
int Gcc54Bug() {
  Aligner a(4, 2, 4, 2);
  Filter f;
  Alignment x;
  a.SetReferenceSequence("tttt");
  int accuracy = a.Align("ttAtt", f, 16, &x);
  if (accuracy != 0) return 1;
  absl::PrintF("accuracy=%d cigar=%s\n", accuracy, x.cigar_string);
  if (x.cigar_string != "2=1I2=") return 1;
  return 0;
}

// Regression test for internal: a read whose best alignment needs 79 bp of
// insertions and 4 bp of deletions against a 73 bp haplotype span, so the
// alignment path does not fit in the initial band of |refLen - readLen| + 1 =
// 76 cells used by ssw.c banded_sw() to produce the CIGAR. Before the libssw
// fix the trace back walked out of the band and read uninitialized memory, so
// the result depended on heap contents: "Trace back error" (no CIGAR, flag 1)
// or one of several bogus CIGARs. Scoring and sequences are taken from a real
// pangenome-aware make_examples run (HG002 complete-t1plus, chr21:10,712,133).
int BandedTraceBackLeavesBand() {
  const string haplotype =
      "TTCACTCCAATCAACTCCTGTCCAATCCACTCCATTCCATTCCATTGCATTTCACTACACTCTATT"
      "CCATTCCACTCCATTCCACTCCACTCCACTCCACTCCATTCAATTCCATTCCACCGCATTCCATTC"
      "CACTCCATTCCACTCCACTCCACTCCCCTTCACCTCAATCCATTCCATGCCATTCGATTCCATTCC"
      "ATTCGACACCATTGCATTCGATTTCATTGCTTTCTAATCCTTTCCATTCGATACCATGTATTCGAT"
      "TTCTTTGCTCTTGAATCCATTCCTTTTGATTCCATTCCACTCGTTTCCATTCCATTCAAGTTCATT"
      "CCTTTCAACTCCATTCCATTGGAGTCCATTCCATTCCAATCCTTT";
  const string read =
      "ACTCCATTCCACTCCAATTGACTCCACCTCACCACATTTCATTCCATTCCATTAAATTCCATTCGA"
      "ATCCATTGGATTCCAGTCAATTCGATTCGTTTCCTTGCAATTCCATACGATTCCATGCAATTCCAT"
      "TCCATTCCATTCCACTTC";
  // match=8, mismatch=32, gap_open=48, gap_extend=1 as used by the
  // pangenome-aware realigner.
  Aligner a(8, 32, 48, 1);
  a.SetReferenceSequence(haplotype);
  // Repeat the alignment: before the fix the outcome varied from call to call
  // with the contents of the freed and reused heap memory.
  for (int rep = 0; rep < 3; ++rep) {
    Filter f;
    Alignment x;
    int flag = a.Align(read, f, static_cast<int>(read.size()), &x);
    absl::PrintF("rep=%d flag=%d score=%d ref=%d-%d query=%d-%d cigar=%s\n",
                 rep, flag, x.sw_score, x.ref_begin, x.ref_end, x.query_begin,
                 x.query_end, x.cigar_string);
    if (flag != 0) return 1;
    if (x.sw_score != 161) return 1;
    if (x.ref_begin != 73 || x.ref_end != 145) return 1;
    if (x.query_begin != 0 || x.query_end != 147) return 1;
    if (x.cigar_string != "15=5I7=15I4=1X6=1X10=59I2=4D11=1X11=2S") return 1;
  }
  return 0;
}

// Returns true if the CIGAR of `x` consumes all `query_len` query bases and
// exactly the reference interval [ref_begin, ref_end] reported for `x`.
bool CigarSpansAlignment(const Alignment& x, int query_len) {
  int query = 0, ref = 0, len = 0;
  for (const char c : x.cigar_string) {
    if (c >= '0' && c <= '9') {
      len = len * 10 + (c - '0');
      continue;
    }
    if (c != 'D') query += len;
    if (c != 'I' && c != 'S') ref += len;
    len = 0;
  }
  return query == query_len && ref == x.ref_end - x.ref_begin + 1;
}

// The banded_sw() trace back stops at the first reference base, so it cannot
// follow an optimal path with an insertion right after that base (possible when
// match > gap_open). Here: 1 match, a 4 bp insertion, then 8 matches. Before
// the libssw fix this returned the CIGAR "1=4X4=", which covers 9 of the 13
// query bases. Now it returns no CIGAR (flag 1); a returned CIGAR must span the
// alignment.
int InsertionAfterFirstRefBase() {
  Aligner a(10, 10, 3, 1);
  a.SetReferenceSequence("AGGGGGGGG");
  const string read = "ACCCCGGGGGGGG";
  Filter f;
  Alignment x;
  int flag = a.Align(read, f, 16, &x);
  absl::PrintF("flag=%d score=%d cigar=%s\n", flag, x.sw_score, x.cigar_string);
  if (flag == 0 && !CigarSpansAlignment(x, static_cast<int>(read.size()))) {
    return 1;
  }
  return 0;
}

// A 4,200 bp exact match at match=8 overflows the 16-bit alignment score, which
// saturates at 32767 and truncates the alignment. Its CIGAR must still be
// returned and match the reported positions.
int SaturatedScoreKeepsCigar() {
  string seq;
  for (int i = 0; i < 1050; ++i) seq += "ACGT";
  Aligner a(8, 32, 48, 1);
  a.SetReferenceSequence(seq);
  Filter f;
  Alignment x;
  int flag = a.Align(seq, f, static_cast<int>(seq.size()), &x);
  absl::PrintF("flag=%d score=%d cigar=%s\n", flag, x.sw_score, x.cigar_string);
  if (flag != 0) return 1;
  if (!CigarSpansAlignment(x, static_cast<int>(seq.size()))) return 1;
  return 0;
}

}  // namespace deepvariant
}  // namespace genomics
}  // namespace learning

int main() {
  if (learning::genomics::deepvariant::Gcc54Bug() != 0) return 1;
  if (learning::genomics::deepvariant::BandedTraceBackLeavesBand() != 0) {
    return 1;
  }
  if (learning::genomics::deepvariant::InsertionAfterFirstRefBase() != 0) {
    return 1;
  }
  if (learning::genomics::deepvariant::SaturatedScoreKeepsCigar() != 0) {
    return 1;
  }
  return 0;
}
