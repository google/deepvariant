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
# Stages sharded TFRecord files for call_variants across parallel Nextflow
# instances: fills in the example shards that live on other instances, and
# stages and renumbers call_variants_output shards.
#
# Usage:
#   stage_call_variants_shards.sh add_placeholder_shards \
#     <intermediate_dir> <shard_prefix> <num_shards> <manifest>
#   stage_call_variants_shards.sh remove_placeholder_shards <manifest>
#   stage_call_variants_shards.sh stage_instance \
#     <intermediate_dir> <instance_index> <num_instances>
#   stage_call_variants_shards.sh merge_shards <intermediate_dir>

set -euo pipefail

err() {
  echo "ERROR: $*" >&2
}

usage() {
  cat >&2 <<'EOF'
Usage:
  stage_call_variants_shards.sh add_placeholder_shards <intermediate_dir> <shard_prefix> <num_shards> <manifest>
  stage_call_variants_shards.sh remove_placeholder_shards <manifest>
  stage_call_variants_shards.sh stage_instance <intermediate_dir> <instance_index> <num_instances>
  stage_call_variants_shards.sh merge_shards <intermediate_dir>
EOF
}

#######################################
# Creates an empty shard for every example shard missing from this instance.
#
# Each parallel instance only holds the example shards it made. Since 1.11,
# call_variants opens every shard of an @N spec and fails if one is missing
# (1.10.0 read whichever shards were present). An empty gzip file is a valid
# TFRecord shard with no records, so call_variants reads the real shards and
# skips the placeholders.
#
# Arguments:
#   Directory holding the shards.
#   Shard prefix, e.g. make_examples_somatic.tfrecord for files named
#     make_examples_somatic.tfrecord-00003-of-00008.gz.
#   Total number of shards across all instances.
#   Manifest file to write the created placeholder paths to, one per line.
#######################################
add_placeholder_shards() {
  if (( $# != 4 )); then
    usage
    exit 1
  fi
  local intermediate_dir="$1"
  local shard_prefix="$2"
  local raw_num_shards="$3"
  local manifest="$4"

  if [[ ! -d "${intermediate_dir}" ]]; then
    err "Intermediate directory does not exist: ${intermediate_dir}"
    exit 1
  fi
  if [[ -z "${shard_prefix}" ]]; then
    err "shard_prefix must not be empty."
    exit 1
  fi
  if [[ ! "${raw_num_shards}" =~ ^[0-9]+$ ]]; then
    err "num_shards (${raw_num_shards}) must be a positive integer."
    exit 1
  fi
  local num_shards=$((10#${raw_num_shards}))
  if (( num_shards < 1 )); then
    err "num_shards (${raw_num_shards}) must be a positive integer."
    exit 1
  fi

  local shard
  local present=0
  local missing=()
  local idx=0
  while (( idx < num_shards )); do
    shard="$(printf '%s/%s-%05d-of-%05d.gz' \
      "${intermediate_dir}" "${shard_prefix}" "${idx}" "${num_shards}")"
    if [[ -e "${shard}" ]]; then
      present=$((present + 1))
    else
      missing+=("${shard}")
    fi
    idx=$((idx + 1))
  done

  # With no real shard, call_variants would read nothing and report success.
  if (( present == 0 )); then
    err "Expected at least one ${shard_prefix} shard of ${num_shards} in" \
      "${intermediate_dir}, found 0."
    exit 1
  fi

  : > "${manifest}"
  if (( ${#missing[@]} > 0 )); then
    for shard in "${missing[@]}"; do
      gzip -c < /dev/null > "${shard}"
      echo "${shard}" >> "${manifest}"
    done
  fi
  echo "Created ${#missing[@]} placeholder shards; ${present} of" \
    "${num_shards} ${shard_prefix} shards are on this instance."
}

#######################################
# Removes the placeholder shards listed in a manifest, then the manifest.
#
# Arguments:
#   Manifest file written by add_placeholder_shards.
#######################################
remove_placeholder_shards() {
  if (( $# != 1 )); then
    usage
    exit 1
  fi
  local manifest="$1"
  if [[ ! -f "${manifest}" ]]; then
    err "Placeholder manifest does not exist: ${manifest}"
    exit 1
  fi
  local shard
  while IFS= read -r shard; do
    if [[ -n "${shard}" ]]; then
      rm -f "${shard}"
    fi
  done < "${manifest}"
  rm -f "${manifest}"
}

stage_instance() {
  if (( $# != 3 )); then
    usage
    exit 1
  fi
  local intermediate_dir="$1"
  local raw_instance_index="$2"
  local raw_num_instances="$3"

  if [[ ! -d "${intermediate_dir}" ]]; then
    err "Intermediate directory does not exist: ${intermediate_dir}"
    exit 1
  fi
  if [[ ! "${raw_instance_index}" =~ ^[0-9]+$ ]] || \
     [[ ! "${raw_num_instances}" =~ ^[0-9]+$ ]]; then
    err "instance_index (${raw_instance_index}) and" \
      "num_instances (${raw_num_instances}) must be non-negative integers."
    exit 1
  fi

  local instance_index=$((10#${raw_instance_index}))
  local num_instances=$((10#${raw_num_instances}))
  if (( num_instances < 1 || instance_index >= num_instances )); then
    err "Invalid shard bounds:" \
      "instance_index=${instance_index}, num_instances=${num_instances}."
    exit 1
  fi

  local cvo_shards=()
  shopt -s nullglob
  cvo_shards=("${intermediate_dir}"/call_variants_output-*-of-*.tfrecord.gz)
  shopt -u nullglob

  if (( ${#cvo_shards[@]} == 0 )); then
    err "Expected at least one call_variants_output shard in" \
      "${intermediate_dir}, found 0."
    exit 1
  fi

  if (( num_instances > 1 )); then
    local instance_prefix
    instance_prefix="$(printf '%05d' "${instance_index}")"
    if (( ${#cvo_shards[@]} == 1 )); then
      local target
      target="$(printf '%s/call_variants_output-%s-of-%05d.tfrecord.gz' \
        "${intermediate_dir}" "${instance_prefix}" "${num_instances}")"
      if [[ "${cvo_shards[0]}" != "${target}" ]]; then
        mv "${cvo_shards[0]}" "${target}"
      fi
    else
      local shard_idx=0
      local shard
      local target
      for shard in "${cvo_shards[@]}"; do
        target="$(printf '%s/call_variants_output-%s-shard-%05d.tfrecord.gz' \
          "${intermediate_dir}" "${instance_prefix}" "${shard_idx}")"
        mv "${shard}" "${target}"
        shard_idx=$((shard_idx + 1))
      done
    fi
  fi
}

merge_shards() {
  if (( $# != 1 )); then
    usage
    exit 1
  fi
  local intermediate_dir="$1"
  if [[ ! -d "${intermediate_dir}" ]]; then
    err "Intermediate directory does not exist: ${intermediate_dir}"
    exit 1
  fi

  local multi_cvo_shards=()
  shopt -s nullglob
  multi_cvo_shards=(
    "${intermediate_dir}"/call_variants_output-*-shard-*.tfrecord.gz
  )
  if (( ${#multi_cvo_shards[@]} > 0 )); then
    local all_cvo=()
    all_cvo=("${intermediate_dir}"/call_variants_output-*.tfrecord.gz)
    shopt -u nullglob

    local total_cvo="${#all_cvo[@]}"
    local idx=0
    local cvo_file
    for cvo_file in "${all_cvo[@]}"; do
      mv "${cvo_file}" "${intermediate_dir}/.cvo_tmp_${idx}.tfrecord.gz"
      idx=$((idx + 1))
    done

    idx=0
    local target
    while (( idx < total_cvo )); do
      target="$(printf '%s/call_variants_output-%05d-of-%05d.tfrecord.gz' \
        "${intermediate_dir}" "${idx}" "${total_cvo}")"
      mv "${intermediate_dir}/.cvo_tmp_${idx}.tfrecord.gz" "${target}"
      idx=$((idx + 1))
    done
  else
    shopt -u nullglob
  fi
}

main() {
  export LC_ALL=C
  if (( $# < 1 )); then
    usage
    exit 1
  fi
  local subcommand="$1"
  shift
  case "${subcommand}" in
    add_placeholder_shards)
      add_placeholder_shards "$@"
      ;;
    remove_placeholder_shards)
      remove_placeholder_shards "$@"
      ;;
    stage_instance)
      stage_instance "$@"
      ;;
    merge_shards)
      merge_shards "$@"
      ;;
    *)
      err "Unknown subcommand: ${subcommand}"
      usage
      exit 1
      ;;
  esac
}

main "$@"
