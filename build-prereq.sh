#!/bin/bash
set -euo pipefail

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

echo ========== This script is only maintained for Ubuntu 22.04.
echo ========== Load config settings.

source settings.sh

################################################################################
# Misc. setup
################################################################################

note_build_stage "Install the runtime packages"

./run-prereq.sh

note_build_stage "build-prereq.sh: Install development packages"

# run-prereq.sh already ran apt-get update, so skip the redundant call.
# Need to wait for dpkg lock (see internal)
wait_for_dpkg_lock
sudo -H NEEDRESTART_MODE=a apt-get -qq -y install pkg-config zip g++ zlib1g-dev unzip curl git wget > /dev/null

note_build_stage "build-prereq.sh: Install Rust toolchain"
if ! command -v cargo &> /dev/null; then
  curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y --default-toolchain stable --profile minimal
fi



################################################################################
# bazel
################################################################################

note_build_stage "Install bazel"

function ensure_wanted_bazel_version {
  local wanted_bazel_version=$1
  rm -rf ~/bazel
  mkdir ~/bazel

  if
    v=$(bazel --bazelrc=/dev/null --ignore_all_rc_files version) &&
    echo "$v" | awk -v b="$wanted_bazel_version" '/Build label/ { exit ($3 != b)}'
  then
    echo "Bazel ${wanted_bazel_version} already installed on the machine, not reinstalling"
  else
    pushd ~/bazel
    curl -L -O https://github.com/bazelbuild/bazel/releases/download/"${wanted_bazel_version}"/bazel-"${wanted_bazel_version}"-installer-linux-x86_64.sh
    chmod +x bazel-*.sh
    ./bazel-"${wanted_bazel_version}"-installer-linux-x86_64.sh --user > /dev/null
    rm bazel-"${wanted_bazel_version}"-installer-linux-x86_64.sh
    popd
  fi
}

ensure_wanted_bazel_version "${DV_BAZEL_VERSION}"

################################################################################
# TensorFlow
################################################################################

note_build_stage "Download and configure TensorFlow sources"

# Getting the directory before switching out.
DV_DIR=$(pwd)

if [[ ! -d ../tensorflow ]]; then
  note_build_stage "Fetching TensorFlow source tree (${DV_CPP_TENSORFLOW_TAG})"
  gcs_tf_archive="gs://bazel_build_cache/tensorflow/tensorflow-source-${DV_CPP_TENSORFLOW_TAG}.tar.gz"
  if gcloud storage objects describe "${gcs_tf_archive}" &>/dev/null; then
    echo "Restoring TensorFlow source archive from GCS..."
    gcloud storage cp "${gcs_tf_archive}" /tmp/tensorflow-source.tar.gz
    mkdir -p ../tensorflow
    tar -xzf /tmp/tensorflow-source.tar.gz -C ../tensorflow
    rm -f /tmp/tensorflow-source.tar.gz
  else
    echo "Cloning TensorFlow from github..."
    (cd .. && git clone --depth 1 --single-branch --branch "${DV_CPP_TENSORFLOW_TAG}" https://github.com/tensorflow/tensorflow)
    echo "Archiving TensorFlow source to GCS for future builds..."
    (cd ../tensorflow && tar -czf /tmp/tensorflow-source.tar.gz .)
    gcloud storage cp /tmp/tensorflow-source.tar.gz "${gcs_tf_archive}" || true
    rm -f /tmp/tensorflow-source.tar.gz
  fi
fi

# PYTHON_BIN_PATH and PYTHON_LIB_PATH are set in settings.sh.
# I had to remove this line in tensorflow v2.5.0 because I got an ERROR:
# rule() got unexpected keyword argument 'incompatible_use_toolchain_transition'.
# I changed the llvm path to zip to avoid flakiness.
(cd ../tensorflow &&
 echo | ./configure)

# TF 2.18 uses pybind11 v2.13.4, but DeepVariant requires pybind11 smart_holder
# (py::classh support). Replace with the smart_holder branch commit.
sed -i -e 's|v2.13.4.tar.gz|a7b91e33269ab6f3f90167291af2c4179fc878f5.zip|g' ../tensorflow/tensorflow/workspace2.bzl
sed -i -e 's|efc901aa0aab439a3fea6efeaf930b5a349fb06394bf845c64ce15a9cf8f0240|09d2ab67e91457c966eb335b361bdc4d27ece2d4dea681d22e5d8307e0e0c023|g' ../tensorflow/tensorflow/workspace2.bzl
sed -i -e 's|pybind11-2.13.4|pybind11-a7b91e33269ab6f3f90167291af2c4179fc878f5|g' ../tensorflow/tensorflow/workspace2.bzl

# Update tensorflow.bzl. This updates the `pybind_extension` rule to use the
# _message.so file to prevent protobuf ODR violations.
patch ../tensorflow/tensorflow/tensorflow.bzl "${DV_DIR}"/third_party/tensorflow.bzl.patch


# TODO: Test removing this version pinning.
# Use uv for remaining pip installs in build-prereq too.
export PATH="$HOME/.local/bin:$PATH"

UV_ARGS=("--system" "--python" "$(realpath "/opt/python/bin/python${PYTHON_VERSION}")")

# internal - Pin httplib2, pyopenssl, and cryptography to mitigate build failures.
# Separate from pyparsing because httplib2 requires pyparsing>=3.0.4.
uv pip install "${UV_ARGS[@]}" 'httplib2==0.31.0' 'pyopenssl==23.2.0' 'cryptography==41.0.3'

note_build_stage "build-prereq.sh complete"
