#!/bin/bash
# Copyright 2017 Google LLC.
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
# Build release binaries using our standard compiler flags.
# Note we use the lowest common denominator compiler optimization options (For
# Google Cloud Engine chipsets lowest possible is Sandy Bridge).

# NOLINT
source settings.sh

set -e

SCRIPT_DIR=$(cd -- "$(dirname "${BASH_SOURCE[0]}")" >/dev/null && pwd)
readonly SCRIPT_DIR

# Bazel's --build_python_zip replaces our carefully engineered symbolic links
# with copies.  This function puts the symbolic links back.
# Unpacks `${orig_zip_file}.zip` (`$1`, basename `bn`) in temporary directory
# `work_dir`, runs `${SCRIPT_DIR}/scripts/fix_zip_file.py` to restore relative
# `_message.so` symlinks and patch `__main__.py` to extract via `unzip`, and
# writes both self-executable `self_zip` (`${orig_zip_file}`) and `zip_out`
# (`${orig_zip_file}.zip`) staged in `out_dir`.
function fix_zip_file {
  (
    set -euo pipefail
    local orig_zip_file="$1"

    # Step 1: Copy the zip file to a temporary place.
    local work_dir
    work_dir=$(mktemp -d -t tmp_fix_zip_XXXXXX)
    local out_dir
    out_dir=$(mktemp -d -t tmp_fix_zip_out_XXXXXX)
    trap 'rm -rf "${work_dir}" "${out_dir}"' EXIT
    local bn
    bn=$(basename "${orig_zip_file}")
    local zip_out="${out_dir}/${bn}.zip"
    local self_zip="${out_dir}/${bn}"
    # The .zip version of the binary doesn't have the header that makes it
    # self-executable. We use that version because otherwise unzip would
    # complain and raise an error code.
    cp "${orig_zip_file}.zip" "${work_dir}"

    # Step 2-5: Unzip, restore relative symlinks, patch __main__.py to extract
    # symlinks via unzip, and re-pack with zip --symlinks.
    (
      cd "${work_dir}"
      unzip -qq "${bn}.zip"
      rm -f "${bn}.zip"
      "${PYTHON_BIN_PATH:-python3}" "${SCRIPT_DIR}/scripts/fix_zip_file.py" \
        --work_dir="${PWD}"
      zip -q --symlinks -r "${zip_out}" ./*
    )

    # Step 6: Make the zip file self-executable.
    # If the Python interpreter discovers it is being run from part of a zip
    # file, it will uncompress and run the __main__.py. This is the trick that
    # bazel uses to make a self-executable zip, see for example
    # https://github.com/bazelbuild/bazel/blob/558b717e906156477b1c6bd29d049a0fb8e18b27/src/main/java/com/google/devtools/build/lib/bazel/rules/python/BazelPythonSemantics.java#L193
    echo '#!/usr/bin/env python3' | cat - "${zip_out}" > "${self_zip}"

    # Step 7: Copy it back and make it executable.
    rm -f "${orig_zip_file}"
    mv "${self_zip}" "${orig_zip_file}"
    chmod +x "${orig_zip_file}"

    # Step 8: DeepVariant also uses "${orig_zip_file}.zip" in many of its
    # instructions, so make sure that we also copy that.
    rm -f "${orig_zip_file}.zip"
    mv "${zip_out}" "${orig_zip_file}.zip"
  )
}


# Building gbz_base_session Rust static library.
build_gbz_base_session

# Pre-warm the bazel server while g++ runs in the background.
# This starts the JVM and loads the workspace, so the actual build command
# doesn't pay the cold-start cost (~5-10s savings).
bazel info > /dev/null 2>&1 &


# shellcheck disable=SC2086
bazel build -c opt \
  --output_filter=DONT_MATCH_ANYTHING \
  --noshow_loading_progress \
  --show_result=0 \
  ${DV_COPT_FLAGS} \
  --build_python_zip \
  :binaries \
  :binaries-deeptrio \
  //deepvariant/labeler:labeled_examples_to_vcf \
  //deepvariant:convert_to_saved_model \
  :licenses_zip

# Bazel understandably doesn't like it when its output files are edited, so
# make sure all the builds are done before we fix things.
#
# Run fix_zip_file calls in parallel; they are independent operations that
# each unzip/rezip a single file. With 12 calls this saves ~20s vs sequential.
zip_targets=(
  "bazel-bin/deepvariant/train"
  "bazel-bin/deepvariant/call_variants"
  "bazel-bin/deepvariant/make_examples"
  "bazel-bin/deepvariant/make_examples_pangenome_aware_dv"
  "bazel-bin/deepvariant/make_examples_somatic"
  "bazel-bin/deeptrio/make_examples"
  "bazel-bin/deepvariant/postprocess_variants"
  "bazel-bin/deepvariant/vcf_stats_report"
  "bazel-bin/deepvariant/show_examples"
  "bazel-bin/deepvariant/runtime_by_region_vis"
  "bazel-bin/deepvariant/convert_to_saved_model"
  "bazel-bin/deepvariant/labeler/labeled_examples_to_vcf"
)
pids=()
for target in "${zip_targets[@]}"; do
  fix_zip_file "${target}" &
  pids+=("$!")
done
for pid in "${pids[@]}"; do
  wait "${pid}"
done

