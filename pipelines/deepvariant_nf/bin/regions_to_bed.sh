#!/bin/bash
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
#
# Converts region strings to a 3-column BED on stdout.
#
# Usage:
#   regions_to_bed.sh <ref.fai> <region> [<region> ...]
#
# Arguments:
#   ref.fai  Reference FASTA index, used for whole-contig lengths and to
#            validate contig names.
#   region   One of:
#              chr20        whole contig (0 to contig length)
#              chr20:S-E    1-based inclusive range (BED: S-1 to E)
#              chr20:N      single 1-based position (BED: N-1 to N)
#            Commas in coordinates are ignored (chr20:1,000-2,000). Contig
#            names that contain ':' (e.g. HLA-A*01:01) are supported: an exact
#            contig match wins, otherwise the string is split at the last ':'.
#            Ends past the contig length are clipped; starts past it fail.
#
# Output is in input order (not sorted or merged).
# Exits non-zero on an unknown contig or a malformed region.

set -euo pipefail

if [[ $# -lt 2 ]]; then
  echo "Usage: $0 <ref.fai> <region> [<region> ...]" >&2
  exit 1
fi

fai="$1"
shift

printf '%s\n' "$@" | awk -v fai="${fai}" '
  BEGIN {
    OFS = "\t"
    while ((getline line < fai) > 0) {
      split(line, f, "\t")
      len[f[1]] = f[2] + 0
    }
  }
  function fail(msg) {
    print "ERROR: " msg ": " $0 > "/dev/stderr"
    exit 1
  }
  NF == 0 { next }
  {
    r = $0
    gsub(/,/, "", r)
    if (r in len) { print r, 0, len[r]; next }
    p = 0
    for (i = length(r); i > 0; i--) if (substr(r, i, 1) == ":") { p = i; break }
    if (p == 0) fail("unknown contig")
    chrom = substr(r, 1, p - 1)
    range = substr(r, p + 1)
    if (!(chrom in len)) fail("unknown contig")
    if (range ~ /^[0-9]+-[0-9]+$/) {
      split(range, se, "-")
      s = se[1] + 0
      e = se[2] + 0
    } else if (range ~ /^[0-9]+$/) {
      s = range + 0
      e = s
    } else {
      fail("malformed region")
    }
    if (s < 1 || e < s) fail("malformed region")
    if (s > len[chrom]) fail("start past contig end")
    if (e > len[chrom]) e = len[chrom]
    print chrom, s - 1, e
  }'
