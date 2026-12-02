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

# This installs all the libraries (python, dso, etc) that are needed
# by DeepVariant at runtime (except for tensorflow, which is special).
# Some extra stuff may also be included.

set -euo pipefail

echo ========== This script is only maintained for Ubuntu 22.04.
echo ========== Load config settings.

source settings.sh

################################################################################
# misc setup
################################################################################

note_build_stage "Misc setup"

APT_ARGS=(
"-qq"
"-y"
)

if [[ "$EUID" = "0" ]]; then
  # Just in case:
  # https://github.com/NVIDIA/nvidia-docker/issues/1632#issuecomment-1112667716
  rm -f /etc/apt/sources.list.d/cuda.list
  rm -f /etc/apt/sources.list.d/nvidia-ml.list
  # Ensure sudo exists, even if we don't need it.
  apt-get update "${APT_ARGS[@]}" > /dev/null
  apt-get install "${APT_ARGS[@]}" sudo > /dev/null
fi

note_build_stage "Update package list"

sudo -H apt-get update "${APT_ARGS[@]}" > /dev/null

note_build_stage "run-prereq.sh: Install development packages"

# Need to wait for dpkg lock (see internal)
wait_for_dpkg_lock

# See https://askubuntu.com/questions/909277.
sudo -H DEBIAN_FRONTEND=noninteractive apt-get install "${APT_ARGS[@]}" \
  ca-certificates \
  gcc \
  git \
  curl \
  pkg-config \
  unzip \
  wget \
  zip \
  zlib1g-dev > /dev/null

# Standalone Python (python-build-standalone) defaults to /etc/ssl/cert.pem.
if [[ -f /etc/ssl/certs/ca-certificates.crt && ! -e /etc/ssl/cert.pem ]]; then
  sudo ln -sfn /etc/ssl/certs/ca-certificates.crt /etc/ssl/cert.pem
fi

# Install uv from a pinned release tarball and verify its SHA-256 checksum.
note_build_stage "Install uv package manager"

(
  case "${DV_ARCH}" in
    x86_64)
      uv_target="x86_64-unknown-linux-gnu"
      uv_sha256="${UV_SHA256_X86_64}"
      ;;
    aarch64 | arm64)
      uv_target="aarch64-unknown-linux-gnu"
      uv_sha256="${UV_SHA256_AARCH64}"
      ;;
    *)
      echo "Unsupported architecture for uv install: ${DV_ARCH}" >&2
      exit 1
      ;;
  esac
  uv_tarball="uv-${uv_target}.tar.gz"
  uv_tmp_dir=$(mktemp -d)
  trap 'rm -rf "${uv_tmp_dir}"' EXIT
  curl -fsSL \
    "https://github.com/astral-sh/uv/releases/download/${UV_VERSION}/${uv_tarball}" \
    -o "${uv_tmp_dir}/${uv_tarball}"
  echo "${uv_sha256}  ${uv_tmp_dir}/${uv_tarball}" | sha256sum -c -
  mkdir -p "${HOME}/.local/bin"
  tar -xzf "${uv_tmp_dir}/${uv_tarball}" -C "${uv_tmp_dir}"
  install -m 0755 "${uv_tmp_dir}/uv-${uv_target}/uv" \
    "${uv_tmp_dir}/uv-${uv_target}/uvx" "${HOME}/.local/bin/"
)
export PATH="$HOME/.local/bin:$PATH"

# Verify uv is installed
uv --version

# Install standalone Python ${UV_PYTHON_VERSION} via uv into /opt/uv-python.
# Only replace /usr/bin/python3 inside container builds (or when /usr/bin/python3
# is absent, as in minimal base images under BuildKit) so Ubuntu host tools
# (apt_pkg) continue working on non-Docker machines.
note_build_stage "Install Python ${UV_PYTHON_VERSION} via uv"
sudo mkdir -p /opt/uv-python
sudo chown -R "$(id -u):$(id -g)" /opt/uv-python
export UV_PYTHON_INSTALL_DIR="/opt/uv-python"
uv python install "${UV_PYTHON_VERSION}"
UV_PY_DIR=$(dirname "$(dirname "$(realpath "$(uv python find "${UV_PYTHON_VERSION}")")")")
sudo ln -sfn "${UV_PY_DIR}" /opt/python
sudo rm -f "/opt/python/lib/python${PYTHON_VERSION}/EXTERNALLY-MANAGED"
sudo ln -sfn "/opt/python/bin/python${PYTHON_VERSION}" "/usr/bin/python${PYTHON_VERSION}"
if [[ "${DV_CONTAINER_BUILD:-0}" = "1" || -f /.dockerenv || ! -e /usr/bin/python3 ]]; then
  sudo ln -sfn "/opt/python/bin/python${PYTHON_VERSION}" /usr/bin/python3
  sudo ln -sfn "/opt/python/bin/python${PYTHON_VERSION}" /usr/bin/python
fi
UV_ARGS=("--system" "--python" "$(realpath "/opt/python/bin/python${PYTHON_VERSION}")")

echo "$("${PYTHON_BIN_PATH}" --version)"

################################################################################
# python packages
################################################################################

note_build_stage "Install python3 packages (batch with uv)"

# NOTE: Some packages are excluded from this batch because they have
# transitive dependency conflicts that uv's strict resolver catches.
# They are installed separately after TensorFlow.
cat > /tmp/requirements-dv.txt << 'EOF'
contextlib2
etils
importlib_resources
enum34==1.1.8
sortedcontainers==2.1.0
intervaltree==3.1.0
mock>=2.0.0
ml_collections
PyYAML
clu==0.0.9
protobuf==5.28.3
numpy==2.5.4
argparse==1.4.0
pyasn1<0.5.0,>=0.4.6
requests>=2.18
oauth2client>=4.0.0
crcmod>=1.7
six>=1.11.0
joblib
psutil
google-api-python-client==2.187.0
google-auth==2.47.0
google-auth-httplib2==0.3.0
httplib2==0.31.0
pandas==2.2.3
altair==5.5.0
jsonschema==4.17.3
Pillow==10.4.0
ipython==8.22.2
pysam==0.22.1
scikit-learn==1.5.2
setuptools==70.3.0
packaging==25.0
pyparsing>=3.0.0,<4.0.0
gin-config==0.5.0
immutabledict==4.2.1
EOF

uv pip install "${UV_ARGS[@]}" -r /tmp/requirements-dv.txt
rm -f /tmp/requirements-dv.txt

# tf-models-official has transitive deps that conflict with TF's
# typing-extensions requirements. Install it separately without deps;
# gin-config and immutabledict above satisfy official.modeling.optimization.
uv pip install "${UV_ARGS[@]}" --no-deps "tf-models-official==2.18.0"

################################################################################
# TensorFlow
################################################################################

note_build_stage "Install TensorFlow pip package"

if [[ "${DV_USE_PREINSTALLED_TF}" = "1" ]]; then
  echo "Skipping TensorFlow installation at user request; will use pre-installed TensorFlow."
else
  # Also pip install the latest TensorFlow with cpu support. We don't build the
  # full TF from source, but instead using prebuilt version. However, we still
  # need the full source version to build DeepVariant.

  # Gets the nightly TF build: https://pypi.python.org/pypi/tf-nightly which is
  # necessary right now if we aren't pinning the TF source. We have observed
  # runtime failures if there's too much skew between the released TF package and
  # the source.
  if [[ "${DV_TF_NIGHTLY_BUILD}" = "1" ]]; then
    if [[ "${DV_GPU_BUILD}" = "1" ]]; then
      echo "Installing GPU-enabled TensorFlow nightly wheel"
      uv pip install "${UV_ARGS[@]}" --upgrade tf_nightly_gpu
    else
      echo "Installing CPU-only TensorFlow nightly wheel"
      uv pip install "${UV_ARGS[@]}" --upgrade tf_nightly
    fi
  else
    # Use the official TF release pip package.
    if [[ "${DV_GPU_BUILD}" = "1" ]]; then
      echo "Installing GPU-enabled TensorFlow ${DV_TENSORFLOW_STANDARD_GPU_WHL_VERSION} wheel"
      uv pip install "${UV_ARGS[@]}" --upgrade "tensorflow[and-cuda]==${DV_TENSORFLOW_STANDARD_GPU_WHL_VERSION}"
    else
      echo "Installing CPU TensorFlow ${DV_TENSORFLOW_STANDARD_CPU_WHL_VERSION} wheel"
      uv pip install "${UV_ARGS[@]}" --upgrade "tensorflow==${DV_TENSORFLOW_STANDARD_CPU_WHL_VERSION}"
    fi
  fi
fi

# Post-TF install fixups.
# markupsafe must be pinned for Jinja2 compatibility.
# tf_keras provides Keras 2 (selected via TF_USE_LEGACY_KERAS=1) for train.py,
# keras_modeling.py, and convert_to_saved_model.py, while standalone keras 3
# remains available via `import keras` for small_model TFLite export.
# protobuf and numpy are reinstalled to ensure our desired versions take
# precedence over whatever TF's transitive deps installed.
uv pip install "${UV_ARGS[@]}" --no-deps 'tf_keras==2.18.0'
uv pip install "${UV_ARGS[@]}" 'markupsafe==2.0.1' 'protobuf==5.28.3' 'numpy==2.5.4'
# Install jax without deps first, then jaxlib and ml-dtypes>=0.4.0.
uv pip install "${UV_ARGS[@]}" --no-deps 'jax==0.4.35'
uv pip install "${UV_ARGS[@]}" 'jaxlib==0.4.35' 'ml-dtypes>=0.4.0'

################################################################################
# CUDA
################################################################################

note_build_stage "Install CUDA"

# TF 2.18.0 uses CUDA 12.5 and cuDNN 9.3.
# See https://www.tensorflow.org/install/source#gpu for versions required.
if [[ "${DV_GPU_BUILD}" = "1" ]]; then
  if [[ "${DV_INSTALL_GPU_DRIVERS}" = "1" ]]; then
    # This script is only maintained for Ubuntu 22.04 x86_64.
    if ! nvidia-smi >/dev/null 2>&1; then
      echo "Installing Ubuntu NVIDIA kernel driver..."
      sudo -H DEBIAN_FRONTEND=noninteractive NEEDRESTART_MODE=a apt-get install "${APT_ARGS[@]}" \
        ubuntu-drivers-common "linux-headers-$(uname -r)"
      sudo -H DEBIAN_FRONTEND=noninteractive ubuntu-drivers autoinstall
      sudo -H DEBIAN_FRONTEND=noninteractive NEEDRESTART_MODE=a apt-get install "${APT_ARGS[@]}" \
        nvidia-modprobe
      sudo modprobe nvidia nvidia_uvm nvidia_drm || true
      sudo nvidia-modprobe -u -c=0 || true
    fi
    echo "Checking for CUDA 12.5 toolkit and cuDNN 9..."
    if ! dpkg-query -W cuda-toolkit-12-5 >/dev/null 2>&1 || ! dpkg-query -W libcudnn9-dev-cuda-12 >/dev/null 2>&1; then
      echo "Installing CUDA 12.5 toolkit and cuDNN 9..."
      UBUNTU_VERSION="2204"
      curl -fsSL -o "/tmp/cuda-ubuntu${UBUNTU_VERSION}.pin" "https://developer.download.nvidia.com/compute/cuda/repos/ubuntu${UBUNTU_VERSION}/x86_64/cuda-ubuntu${UBUNTU_VERSION}.pin"
      sudo mv "/tmp/cuda-ubuntu${UBUNTU_VERSION}.pin" /etc/apt/preferences.d/cuda-repository-pin-600

      curl -fsSL "https://developer.download.nvidia.com/compute/cuda/repos/ubuntu${UBUNTU_VERSION}/x86_64/3bf863cc.pub" | gpg --dearmor | sudo tee /usr/share/keyrings/nvidia-cuda-archive-keyring.gpg > /dev/null
      echo \
        "deb [signed-by=/usr/share/keyrings/nvidia-cuda-archive-keyring.gpg] https://developer.download.nvidia.com/compute/cuda/repos/ubuntu${UBUNTU_VERSION}/x86_64/ /" | \
        sudo tee /etc/apt/sources.list.d/cuda.list > /dev/null
      sudo -H NEEDRESTART_MODE=a apt-get update "${APT_ARGS[@]}"
      # Install cuda-toolkit-12-5 rather than the cuda-12-5 meta-package, which
      # pulls unpinned cuda-drivers (nvidia-open) that can fail DKMS builds or
      # conflict with the Ubuntu kernel driver on GCP VMs.
      sudo -H DEBIAN_FRONTEND=noninteractive NEEDRESTART_MODE=a apt-get install "${APT_ARGS[@]}" \
        cuda-toolkit-12-5 libcudnn9-cuda-12 libcudnn9-dev-cuda-12
      sudo ldconfig
    fi
    sudo -H NEEDRESTART_MODE=a apt-get install "${APT_ARGS[@]}" libcupti-dev > /dev/null
  fi

  nvidia-smi || :
fi

################################################################################
# Misc dependencies
################################################################################

note_build_stage "Install other packages"

sudo -H NEEDRESTART_MODE=a apt-get install "${APT_ARGS[@]}" \
  libboost-graph-dev \
  libbz2-dev \
  libcurl4-openssl-dev \
  liblz-dev \
  liblzma-dev \
  libssl-dev > /dev/null

note_build_stage "Linking Cuda and TF shared libraries"
if [[ "${DV_GPU_BUILD}" = "1" ]]; then
  echo "####### For debugging linking of shared libraries in GPU build:"
  # Adding symbolic links to NVIDIA shared libraries. https://www.tensorflow.org/install/pip
  TENSORFLOW_DIR=$(dirname "$("${PYTHON_BIN_PATH}" -c 'print(__import__("tensorflow").__file__)')")
  if compgen -G "${TENSORFLOW_DIR}/../nvidia/*/lib/*.so*" >/dev/null; then
    (cd "${TENSORFLOW_DIR}" && sudo ln -svf ../nvidia/*/lib/*.so* .)
  fi
fi

note_build_stage "run-prereq.sh complete"
