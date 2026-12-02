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
# Prepares a local stratification TSV and sanitized 3-column BED files for
# Aardvark or hap.py benchmarking.
#
# 1. Rewrites the stratification TSV to reference locally staged BED files.
# 2. Decompresses .bed.gz inputs and strips '#', 'track', 'browser', and
#    non-interval header lines into 3-column tab-delimited BED files under
#    strat_beds_clean/ (since Aardvark's BED parser fails with 'unexpected EOL'
#    on '#' comment headers or space-delimited lines).
#
# Usage:
#   prepare_stratification.sh <stratification_tsv> [output_tsv] [clean_dir]

set -euo pipefail

readonly STRAT_TSV="${1:-}"
readonly OUTPUT_TSV="${2:-strat_local.tsv}"
readonly CLEAN_DIR="${3:-strat_beds_clean}"

if [[ -z "${STRAT_TSV}" || "${STRAT_TSV}" == NO_FILE* || ! -f "${STRAT_TSV}" ]]; then
  exit 0
fi

mkdir -p "${CLEAN_DIR}"
: > "${OUTPUT_TSV}"

sanitize_bed() {
  awk -v OFS='\t' '{
    sub(/\r$/, "")
    if (NF >= 3 && $1 !~ /^(#|track|browser)/ && $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ && ($2 + 0) < ($3 + 0)) {
      print $1, $2, $3
    }
  }'
}

while IFS=$'\t' read -r label bed_uri _rest || [[ -n "${label:-}" ]]; do
  label="${label%$'\r'}"
  bed_uri="${bed_uri:-}"
  bed_uri="${bed_uri%$'\r'}"
  if [[ -z "${label}" || "${label}" =~ ^[[:space:]]*# ]]; then
    continue
  fi
  if [[ -z "${bed_uri}" ]]; then
    echo "Error: Missing BED path for stratification label '${label}' in ${STRAT_TSV}" >&2
    exit 1
  fi

  bed_base=$(basename "${bed_uri}")
  if [[ ! -f "${bed_base}" ]]; then
    echo "Error: Staged stratification BED file '${bed_base}' not found for label '${label}'" >&2
    exit 1
  fi

  clean_name="${bed_base%.gz}"
  if [[ "${clean_name}" != *.bed ]]; then
    clean_name="${clean_name}.bed"
  fi
  clean_path="${CLEAN_DIR}/${clean_name}"

  if [[ ! -f "${clean_path}" ]]; then
    if [[ "${bed_base}" == *.gz ]]; then
      gzip -dc "${bed_base}" | sanitize_bed > "${clean_path}"
    else
      sanitize_bed < "${bed_base}" > "${clean_path}"
    fi
  fi

  printf '%s\t%s\n' "${label}" "${clean_path}" >> "${OUTPUT_TSV}"
done < "${STRAT_TSV}"
