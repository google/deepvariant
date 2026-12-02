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
# Manual pre-release GPU smoke test for the DeepVariant-family GPU images.
# Run it on a VM with NVIDIA GPUs (2x T4 recommended) after
# scripts/install_nvidia_docker.sh.
#
# Runs the Quick Start on GPU with Docker for each model in --models
# (Pangenome-aware DeepVariant runs on 200-row examples made from the
# DeepVariant Quick Start data). Every run must use every GPU on the host, so
# a silent CPU fallback fails the test.
#
# Usage:
#   bash scripts/gpu_smoke_test.sh --tag 1.10.0
#   bash scripts/gpu_smoke_test.sh --tag 1.10.0 --models deepvariant,deeptrio

set -euo pipefail

readonly QUICKSTART_BASE_URL="https://storage.googleapis.com/deepvariant/quickstart-testdata"
readonly CASE_STUDY_BASE_URL="https://storage.googleapis.com/deepvariant/case-study-testdata"
readonly DEEPSOMATIC_QS_BASE_URL="https://storage.googleapis.com/deepvariant/deepsomatic-case-studies/quick-start"
readonly WORK_DIR="${HOME}/gpu_smoke_test"
readonly ALL_MODELS="deepvariant,deeptrio,pangenome,deepsomatic"

TAG="1.10.0"
DOCKER_SOURCE="google/deepvariant"
MODELS="${ALL_MODELS}"

usage() {
  cat <<EOF
Usage: gpu_smoke_test.sh [options]

Options:
  --tag TAG              Release or build tag (default: ${TAG})
  --docker_source REPO   Docker repo of the images (default: ${DOCKER_SOURCE})
  --models LIST          Comma-separated models to test
                         (default: ${ALL_MODELS})
  -h, --help             Show this help message
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --*=*) set -- "${1%%=*}" "${1#*=}" "${@:2}"; continue ;;
    --tag) TAG="$2"; shift 2 ;;
    --docker_source) DOCKER_SOURCE="$2"; shift 2 ;;
    --models) MODELS="$2"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) echo "Unknown argument: $1" >&2; usage >&2; exit 2 ;;
  esac
done

# Exits with an error unless every item of the comma-separated LIST is in
# ALLOWED.
validate_list() {
  local name="$1"
  local list="$2"
  local allowed="$3"
  local item
  for item in ${list//,/ }; do
    if [[ ",${allowed}," != *",${item},"* ]]; then
      echo "ERROR: Unknown ${name} '${item}'. Valid: ${allowed}" >&2
      exit 2
    fi
  done
}

validate_list model "${MODELS}" "${ALL_MODELS}"

readonly DEEPVARIANT_IMAGE="${DOCKER_SOURCE}:${TAG}-gpu"
readonly DEEPTRIO_IMAGE="${DOCKER_SOURCE}:deeptrio-${TAG}-gpu"
readonly PANGENOME_IMAGE="${DOCKER_SOURCE}:pangenome_aware_deepvariant-${TAG}-gpu"
# On Docker Hub, DeepSomatic lives in its own google/deepsomatic repo;
# custom registries store all models in one repo with a deepsomatic- prefix.
if [[ "${DOCKER_SOURCE}" == "google/deepvariant" ]]; then
  DEEPSOMATIC_IMAGE="google/deepsomatic:${TAG}-gpu"
else
  DEEPSOMATIC_IMAGE="${DOCKER_SOURCE}:deepsomatic-${TAG}-gpu"
fi
readonly DEEPSOMATIC_IMAGE

if ! command -v nvidia-smi >/dev/null 2>&1; then
  echo "ERROR: nvidia-smi not found. Install the NVIDIA driver first." >&2
  exit 1
fi
NUM_GPUS="$(nvidia-smi -L | wc -l)"
readonly NUM_GPUS
if (( NUM_GPUS == 0 )); then
  echo "ERROR: nvidia-smi lists no GPUs." >&2
  exit 1
fi
NUM_SHARDS="$(nproc)"
readonly NUM_SHARDS

mkdir -p "${WORK_DIR}"

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

reset_output_dir() {
  local output_dir="$1"
  sudo rm -rf "${output_dir}" || return 1
  mkdir -p "${output_dir}"
}

download_if_missing() {
  local url="$1"
  local dest="$2"
  if [[ -s "${dest}" ]]; then
    return 0
  fi
  mkdir -p "$(dirname "${dest}")" || return 1
  echo "Downloading ${url} -> ${dest}"
  curl -fsSL "${url}" -o "${dest}.tmp" || { rm -f "${dest}.tmp"; return 1; }
  mv "${dest}.tmp" "${dest}"
}

# GPU check: a GPU with no process on it during a run fails the check (for
# example, missing CUDA libraries or a silent CPU fallback). The printed GPU
# utilization is for information only and can be 0% on small inputs.
GPU_UUIDS=()

enable_gpu_accounting() {
  if ! sudo nvidia-smi --accounting-mode=1 >/dev/null; then
    echo "ERROR: could not enable NVIDIA accounting mode (nvidia-smi --accounting-mode=1)." >&2
    return 1
  fi
  mapfile -t GPU_UUIDS < <(nvidia-smi --query-gpu=uuid --format=csv,noheader)
}

reset_gpu_accounting() {
  sudo nvidia-smi --clear-accounted-apps >/dev/null
}

# Usage: verify_gpu_accounting LABEL NUM_GPUS
# Requires an accounted process on each of GPUs 0..NUM_GPUS-1 since the last
# reset_gpu_accounting.
verify_gpu_accounting() {
  local label="$1"
  local num_gpus="$2"

  local accounted
  if ! accounted="$(nvidia-smi --query-accounted-apps=gpu_uuid,pid,gpu_util \
      --format=csv,noheader,nounits)"; then
    echo "FAIL [${label}]: nvidia-smi --query-accounted-apps failed" >&2
    return 1
  fi
  local failed="0"
  local gpu_index uuid processes max_util
  for (( gpu_index = 0; gpu_index < ${#GPU_UUIDS[@]}; gpu_index++ )); do
    uuid="${GPU_UUIDS[gpu_index]}"
    processes="$(awk -F', ' -v uuid="${uuid}" '$1 == uuid' <<< "${accounted}" | wc -l)"
    max_util="$(awk -F', ' -v uuid="${uuid}" \
      '$1 == uuid && $3 > max { max = $3 } END { print max + 0 }' <<< "${accounted}")"
    echo "  [${label}] GPU ${gpu_index}: ${processes} accounted process(es), max gpu_util ${max_util}%"
    if (( gpu_index < num_gpus )) && (( processes == 0 )); then
      echo "FAIL [${label}]: no process used GPU ${gpu_index} (${uuid})" >&2
      failed="1"
    fi
  done
  if (( failed == 0 )); then
    echo "PASS [${label}]: ${num_gpus} GPU(s) used"
  fi
  return "${failed}"
}

# ---------------------------------------------------------------------------
# Quick Start on GPU for each model
# ---------------------------------------------------------------------------

download_deepvariant_inputs() {
  local filename
  for filename in \
    NA12878_S1.chr20.10_10p1mb.bam \
    NA12878_S1.chr20.10_10p1mb.bam.bai \
    ucsc.hg19.chr20.unittest.fasta \
    ucsc.hg19.chr20.unittest.fasta.fai; do
    download_if_missing "${QUICKSTART_BASE_URL}/${filename}" \
      "${WORK_DIR}/qs_deepvariant/input/${filename}" || return 1
  done
}

run_deepvariant_quickstart() {
  local base_dir="${WORK_DIR}/qs_deepvariant"
  download_deepvariant_inputs || return 1
  reset_output_dir "${base_dir}/output" || return 1
  echo "--- DeepVariant Quick Start (${DEEPVARIANT_IMAGE})"
  reset_gpu_accounting || return 1
  sudo docker run --rm --gpus all \
    -v "${base_dir}/input:/input:ro" \
    -v "${base_dir}/output:/output" \
    "${DEEPVARIANT_IMAGE}" \
    /opt/deepvariant/bin/run_deepvariant \
      --model_type=WGS \
      --ref=/input/ucsc.hg19.chr20.unittest.fasta \
      --reads=/input/NA12878_S1.chr20.10_10p1mb.bam \
      --regions="chr20:10,000,000-10,100,000" \
      --output_vcf=/output/output.vcf.gz \
      --intermediate_results_dir=/output/intermediate \
      --logging_dir=/output/logs \
      --disable_small_model \
      --num_shards="${NUM_SHARDS}" || return 1
  verify_gpu_accounting "deepvariant" "${NUM_GPUS}"
}

run_deeptrio_quickstart() {
  local base_dir="${WORK_DIR}/qs_deeptrio"
  local filename
  for filename in \
    HG002.chr20.10_10p1mb.bam HG002.chr20.10_10p1mb.bam.bai \
    HG003.chr20.10_10p1mb.bam HG003.chr20.10_10p1mb.bam.bai \
    HG004.chr20.10_10p1mb.bam HG004.chr20.10_10p1mb.bam.bai; do
    download_if_missing "${QUICKSTART_BASE_URL}/${filename}" "${base_dir}/input/${filename}" || return 1
  done
  for filename in \
    GCA_000001405.15_GRCh38_no_alt_analysis_set.fna \
    GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.fai; do
    download_if_missing "${CASE_STUDY_BASE_URL}/${filename}" "${base_dir}/input/${filename}" || return 1
  done
  reset_output_dir "${base_dir}/output" || return 1
  # run_deeptrio writes to --logging_dir but does not create it.
  mkdir -p "${base_dir}/output/logs" || return 1
  echo "--- DeepTrio Quick Start (${DEEPTRIO_IMAGE})"
  reset_gpu_accounting || return 1
  sudo docker run --rm --gpus all \
    -v "${base_dir}/input:/input:ro" \
    -v "${base_dir}/output:/output" \
    "${DEEPTRIO_IMAGE}" \
    /opt/deepvariant/bin/deeptrio/run_deeptrio \
      --model_type=WGS \
      --ref=/input/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna \
      --reads_child=/input/HG002.chr20.10_10p1mb.bam \
      --reads_parent1=/input/HG003.chr20.10_10p1mb.bam \
      --reads_parent2=/input/HG004.chr20.10_10p1mb.bam \
      --output_vcf_child=/output/HG002.output.vcf.gz \
      --output_vcf_parent1=/output/HG003.output.vcf.gz \
      --output_vcf_parent2=/output/HG004.output.vcf.gz \
      --sample_name_child=HG002 \
      --sample_name_parent1=HG003 \
      --sample_name_parent2=HG004 \
      --regions="chr20:10,000,000-10,100,000" \
      --intermediate_results_dir=/output/intermediate \
      --logging_dir=/output/logs \
      --disable_small_model \
      --num_shards="${NUM_SHARDS}" || return 1
  verify_gpu_accounting "deeptrio" "${NUM_GPUS}"
}

run_pangenome_quickstart() {
  # Pangenome-aware WGS examples have 200 rows (100 pangenome + 100 reads) and
  # the same 7 channels as DeepVariant WGS examples. Making 200-row examples
  # with DeepVariant make_examples on the DeepVariant Quick Start data tests GPU
  # call_variants without downloading a multi-GB .gbz pangenome. The calls are
  # not meaningful; only GPU execution is checked.
  local base_dir="${WORK_DIR}/qs_pangenome"
  download_deepvariant_inputs || return 1
  reset_output_dir "${base_dir}/examples" || return 1
  reset_output_dir "${base_dir}/output" || return 1
  echo "--- make_examples with 200-row pileups (${DEEPVARIANT_IMAGE})"
  sudo docker run --rm \
    -v "${WORK_DIR}/qs_deepvariant/input:/input:ro" \
    -v "${base_dir}/examples:/examples" \
    "${DEEPVARIANT_IMAGE}" \
    bash -c "seq 0 $(( NUM_SHARDS - 1 )) | parallel -q --halt 2 \
      /opt/deepvariant/bin/make_examples --mode calling \
        --ref /input/ucsc.hg19.chr20.unittest.fasta \
        --reads /input/NA12878_S1.chr20.10_10p1mb.bam \
        --regions chr20:10,000,000-10,100,000 \
        --examples /examples/examples.tfrecord@${NUM_SHARDS}.gz \
        --checkpoint /opt/models/wgs \
        --pileup_image_height 200 \
        --task {}" || return 1
  echo "--- Pangenome-aware DeepVariant call_variants (${PANGENOME_IMAGE})"
  reset_gpu_accounting || return 1
  sudo docker run --rm --gpus all \
    -v "${base_dir}/examples:/examples:ro" \
    -v "${base_dir}/output:/output" \
    "${PANGENOME_IMAGE}" \
    /opt/deepvariant/bin/call_variants \
      --outfile=/output/pangenome_cvo.tfrecord.gz \
      --examples="/examples/examples.tfrecord@${NUM_SHARDS}.gz" \
      --checkpoint=/opt/models/pangenome_aware_deepvariant/wgs || return 1
  verify_gpu_accounting "pangenome" "${NUM_GPUS}"
}

run_deepsomatic_quickstart() {
  local base_dir="${WORK_DIR}/qs_deepsomatic"
  local filename
  for filename in \
    S1395_WGS_ilm_normal.bwa.dedup.chr1.quickstart.bam \
    S1395_WGS_ilm_normal.bwa.dedup.chr1.quickstart.bam.bai \
    S1395_WGS_ilm_tumor.bwa.dedup.chr1.quickstart.bam \
    S1395_WGS_ilm_tumor.bwa.dedup.chr1.quickstart.bam.bai \
    GRCh38_no_alts_chr1.fasta \
    GRCh38_no_alts_chr1.fasta.fai; do
    download_if_missing "${DEEPSOMATIC_QS_BASE_URL}/${filename}" "${base_dir}/input/${filename}" || return 1
  done
  reset_output_dir "${base_dir}/output" || return 1
  echo "--- DeepSomatic Quick Start (${DEEPSOMATIC_IMAGE})"
  reset_gpu_accounting || return 1
  sudo docker run --rm --gpus all \
    -v "${base_dir}/input:/input:ro" \
    -v "${base_dir}/output:/output" \
    "${DEEPSOMATIC_IMAGE}" \
    /opt/deepvariant/bin/deepsomatic/run_deepsomatic \
      --model_type=WGS \
      --ref=/input/GRCh38_no_alts_chr1.fasta \
      --reads_normal=/input/S1395_WGS_ilm_normal.bwa.dedup.chr1.quickstart.bam \
      --reads_tumor=/input/S1395_WGS_ilm_tumor.bwa.dedup.chr1.quickstart.bam \
      --output_vcf=/output/output.vcf.gz \
      --sample_name_tumor=tumor \
      --sample_name_normal=normal \
      --regions="chr1:10,000,000-10,100,000" \
      --intermediate_results_dir=/output/intermediate \
      --logging_dir=/output/logs \
      --disable_small_model \
      --num_shards="${NUM_SHARDS}" || return 1
  verify_gpu_accounting "deepsomatic" "${NUM_GPUS}"
}

# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

enable_gpu_accounting || exit 1

PASSED=()
FAILED=()
for model in ${MODELS//,/ }; do
  if "run_${model}_quickstart"; then
    PASSED+=("${model}")
  else
    FAILED+=("${model}")
  fi
done

echo "====================================================================="
echo "GPU Smoke Test Summary (${NUM_GPUS} GPU(s), tag ${TAG})"
echo "  Passed (${#PASSED[@]}): ${PASSED[*]:-none}"
echo "  Failed (${#FAILED[@]}): ${FAILED[*]:-none}"
echo "====================================================================="
exit "$(( ${#FAILED[@]} > 0 ))"
