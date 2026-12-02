# Building DeepVariant from sources

DeepVariant includes scripts to build and test from source on Ubuntu 22.04
(`x86_64` and `aarch64`/`arm64`). macOS on Apple Silicon is experimental: the
same scripts work after a manual setup (see below), but we do not test macOS
continuously or ship macOS binaries.

## Building on Ubuntu 22.04 (`x86_64`)

Install prerequisites with `build-prereq.sh` (which calls `run-prereq.sh` to
install system packages and Python dependencies, Bazel `6.5.0`, Rust, and
TensorFlow sources into `../tensorflow`), then run the unit tests and package
the binaries:

```shell
sudo -H ./build-prereq.sh
sudo -H ./build_and_test.sh
```

At the end of the run, Bazel reports the passing test count along with all
packaged binaries under `bazel-bin/deepvariant/` and `bazel-bin/deeptrio/`.
Because `sudo -H ./build_and_test.sh` writes Bazel outputs under
`/root/.cache/bazel`, non-root users will hit `Permission denied` accessing
`bazel-bin/`. To build and run `scripts/run_deepvariant.py` as a non-root user
on `x86_64`, pre-install standalone Bazel `6.5.0` and Rust before
`build-prereq.sh`:

```shell
sudo curl --retry 5 --retry-all-errors -fsSL -o /usr/local/bin/bazel \
    https://releases.bazel.build/6.5.0/release/bazel-6.5.0-linux-x86_64
sudo chmod +x /usr/local/bin/bazel

curl --retry 5 --retry-all-errors --proto '=https' --tlsv1.2 -sSf \
    https://sh.rustup.rs | sh -s -- -y --default-toolchain stable --profile minimal
source "${HOME}/.cargo/env"
sudo ln -sf "${HOME}/.cargo/bin/cargo" /usr/local/bin/cargo
sudo ln -sf "${HOME}/.cargo/bin/rustc" /usr/local/bin/rustc

sudo -H ./build-prereq.sh
sudo chown -R "${USER}:${USER}" . ../tensorflow
./build_and_test.sh
```

For rebuilding binaries iteratively on the same machine, see
https://github.com/google/deepvariant/issues/756#issuecomment-1865388872.

## Building on Ubuntu 22.04 ARM64 (`aarch64`)

Because `build-prereq.sh` only auto-downloads the `linux-x86_64` Bazel installer
if Bazel `6.5.0` is missing, pre-install the `linux-arm64` Bazel binary and Rust
(linked into `/usr/local/bin` so both `sudo` and non-root builds find them)
before running `./build-prereq.sh`:

```shell
sudo apt-get update -y
sudo DEBIAN_FRONTEND=noninteractive apt-get install -y \
    build-essential g++ gcc gfortran git curl wget pkg-config \
    python3 \
    libopenblas-dev liblapack-dev libboost-graph-dev libbz2-dev \
    libcurl4-openssl-dev liblz-dev liblzma-dev libssl-dev zlib1g-dev \
    libjemalloc2 parallel samtools bcftools tabix unzip zip

sudo curl --retry 5 --retry-all-errors -fsSL -o /usr/local/bin/bazel \
    https://releases.bazel.build/6.5.0/release/bazel-6.5.0-linux-arm64
sudo chmod +x /usr/local/bin/bazel

curl --retry 5 --retry-all-errors --proto '=https' --tlsv1.2 -sSf \
    https://sh.rustup.rs | sh -s -- -y --default-toolchain stable --profile minimal
source "${HOME}/.cargo/env"
sudo ln -sf "${HOME}/.cargo/bin/cargo" /usr/local/bin/cargo
sudo ln -sf "${HOME}/.cargo/bin/rustc" /usr/local/bin/rustc
```

If `rules_python` hits a download timeout fetching `python-build-standalone`,
you can pre-stage the `aarch64` archive in a local Bazel `--distdir`:

```shell
mkdir -p "${HOME}/bazel_distdir"
PBS_TAR="cpython-3.12.4+20240726-aarch64-unknown-linux-gnu-install_only.tar.gz"
curl --retry 5 --retry-all-errors -fsSL \
    -o "${HOME}/bazel_distdir/${PBS_TAR}" \
    "https://github.com/astral-sh/python-build-standalone/releases/download/20240726/${PBS_TAR}"
cat > "${HOME}/.bazelrc" <<EOF
common --distdir=${HOME}/bazel_distdir
common --experimental_repository_downloader_retries=5
EOF
```

Then run prerequisites, tests, and packaging:

```shell
sudo -H ./build-prereq.sh
sudo chown -R "${USER}:${USER}" . ../tensorflow
source "${HOME}/.cargo/env"
./build_and_test.sh --jobs="$(nproc)"
```

## Building on macOS Apple Silicon (experimental)

`build-prereq.sh` and `run-prereq.sh` only support Ubuntu, so set up the tools,
a Python 3.12 virtual environment, and the TensorFlow sources by hand. This was
tested on macOS 26 with Xcode 26 (CPU only).

Install full Xcode (the Command Line Tools alone are not enough), then
[Homebrew](https://brew.sh), Rust, [uv](https://docs.astral.sh/uv/), and Bazel
`6.6.0` (Bazel `6.5.0` fails on macOS 26):

```shell
xcode-select -p   # Must print an Xcode.app path.
brew install boost parallel rust uv xz
mkdir -p "${HOME}/bin"
curl -fsSL -o "${HOME}/bin/bazel" \
    https://releases.bazel.build/6.6.0/release/bazel-6.6.0-darwin-arm64
chmod +x "${HOME}/bin/bazel"
```

If Homebrew is installed outside `/opt/homebrew`, `brew install rust uv` builds
LLVM from source. Install Rust with [rustup](https://rustup.rs) and `uv` with
its standalone installer instead, and omit `rust uv` from `brew install`.

From the `deepvariant` directory, in `bash`, create the virtual environment
outside the source tree and install the same Python packages, in the same order,
as `run-prereq.sh` and `build-prereq.sh`:

```shell
uv venv --python 3.12 ../dv-venv
source ../dv-venv/bin/activate
sed -n "/cat > \/tmp\/requirements-dv.txt << 'EOF'/,/^EOF/p" run-prereq.sh \
    | sed '1d;$d' > /tmp/requirements-dv.txt
uv pip install -r /tmp/requirements-dv.txt
uv pip install --no-deps "tf-models-official==2.18.0"
uv pip install "tensorflow==2.18.0"
uv pip install --no-deps 'tf_keras==2.18.0'
uv pip install 'markupsafe==2.0.1' 'protobuf==5.28.3' 'numpy==2.5.4'
uv pip install --no-deps 'jax==0.4.35'
uv pip install 'jaxlib==0.4.35' 'ml-dtypes>=0.4.0'
```

Fetch and configure TensorFlow next to `deepvariant`, as `build-prereq.sh` does
(macOS `sed -i` needs a backup suffix):

```shell
source settings.sh
(cd .. && git clone --depth 1 --branch "${DV_CPP_TENSORFLOW_TAG}" \
    https://github.com/tensorflow/tensorflow)
(cd ../tensorflow && echo | ./configure)
sed -i.bak \
    -e 's|v2.13.4.tar.gz|a7b91e33269ab6f3f90167291af2c4179fc878f5.zip|g' \
    -e 's|efc901aa0aab439a3fea6efeaf930b5a349fb06394bf845c64ce15a9cf8f0240|09d2ab67e91457c966eb335b361bdc4d27ece2d4dea681d22e5d8307e0e0c023|g' \
    -e 's|pybind11-2.13.4|pybind11-a7b91e33269ab6f3f90167291af2c4179fc878f5|g' \
    ../tensorflow/tensorflow/workspace2.bzl
patch ../tensorflow/tensorflow/tensorflow.bzl third_party/tensorflow.bzl.patch
```

Then build, test, and package as on Linux:

```shell
./build_and_test.sh
```

Boost comes from Homebrew (`brew --prefix boost`). To use another Boost, set
`DV_BOOST_INCLUDE_DIR` to the folder that contains `boost/`. To run the
binaries, follow
[Running without Docker or `/opt`](#running-without-docker-or-opt), using
`python3` from the virtual environment instead of `/opt/python/bin/python3`.

## Running without Docker or `/opt`

By default, the runner scripts look for binaries under `/opt/deepvariant/bin`,
models under `/opt/models`, and small models under `/opt/smallmodels`. When
running non-Docker or non-root builds from your build tree or home directory,
override these directories with `DV_BIN_PATH`, `DV_MODELS_PATH`, and
`DV_SMALLMODELS_PATH`:

*   `DV_BIN_PATH`: Directory containing the built DeepVariant binaries (for
    example `"${PWD}/bazel-bin/deepvariant"`).
*   `DV_MODELS_PATH`: Root directory containing model subdirectories (for
    example `"${HOME}/dv/models"`, with `wgs/`, `wes/`, `pacbio/`, etc.).
*   `DV_SMALLMODELS_PATH`: Root directory containing small model subdirectories
    (for example `"${HOME}/dv/smallmodels"`, with `wgs/model.keras`, etc.).

Download the `wgs` models and quick-start test data from the
[DeepVariant quick start](deepvariant-quick-start.md) into `${HOME}/dv`:

```shell
BIN_VERSION="1.10.0"
mkdir -p "${HOME}/dv/models/wgs/variables" "${HOME}/dv/smallmodels/wgs" \
    "${HOME}/dv/quickstart-testdata" "${HOME}/dv/quickstart-output/logs"

MODEL_BASE="https://storage.googleapis.com/deepvariant/models/DeepVariant/${BIN_VERSION}"
for f in fingerprint.pb saved_model.pb model.example_info.json \
    variables/variables.data-00000-of-00001 variables/variables.index; do
  curl -fsSL -o "${HOME}/dv/models/wgs/${f}" \
      "${MODEL_BASE}/savedmodels/deepvariant.wgs.savedmodel/${f}"
done
curl -fsSL -o "${HOME}/dv/smallmodels/wgs/model.keras" \
    "${MODEL_BASE}/smallmodels/deepvariant.wgs.smallmodel/model.keras"

DATA_HTTP_DIR="https://storage.googleapis.com/deepvariant/quickstart-testdata"
for f in NA12878_S1.chr20.10_10p1mb.bam NA12878_S1.chr20.10_10p1mb.bam.bai \
    ucsc.hg19.chr20.unittest.fasta ucsc.hg19.chr20.unittest.fasta.fai; do
  curl -fsSL -o "${HOME}/dv/quickstart-testdata/${f}" "${DATA_HTTP_DIR}/${f}"
done
```

Run `scripts/run_deepvariant.py` as a non-root user using the standalone Python
3.12 installed at `/opt/python/bin/python3` (`parallel` is required if you built
via the minimal `x86_64` steps or `run-prereq.sh` without `parallel`):

```shell
command -v parallel >/dev/null || sudo apt-get install -y parallel

PATH="/opt/python/bin:${PATH}" \
TF_USE_LEGACY_KERAS=1 \
DV_BIN_PATH="${PWD}/bazel-bin/deepvariant" \
DV_MODELS_PATH="${HOME}/dv/models" \
DV_SMALLMODELS_PATH="${HOME}/dv/smallmodels" \
/opt/python/bin/python3 scripts/run_deepvariant.py \
    --model_type=WGS \
    --vcf_stats_report=true \
    --ref="${HOME}/dv/quickstart-testdata/ucsc.hg19.chr20.unittest.fasta" \
    --reads="${HOME}/dv/quickstart-testdata/NA12878_S1.chr20.10_10p1mb.bam" \
    --regions="chr20:10,000,000-10,010,000" \
    --output_vcf="${HOME}/dv/quickstart-output/output.vcf.gz" \
    --output_gvcf="${HOME}/dv/quickstart-output/output.g.vcf.gz" \
    --intermediate_results_dir="${HOME}/dv/quickstart-output/intermediate_results_dir" \
    --logging_dir="${HOME}/dv/quickstart-output/logs" \
    --num_shards=4
```

`DV_BIN_PATH`, `DV_MODELS_PATH`, and `DV_SMALLMODELS_PATH` are also supported by
`scripts/run_deeptrio.py`, `scripts/run_deepsomatic.py`,
`scripts/run_pangenome_aware_deepvariant.py`, and
`scripts/run_oracle_inference.py` (`DV_BIN_PATH`).

## Preparing a machine to run DeepVariant

To install runtime dependencies on an Ubuntu 22.04 machine (without building
from source), run `run-prereq.sh` and install GNU `parallel` (used by
`scripts/run_*.py`):

```shell
sudo -H ./run-prereq.sh
sudo apt-get install -y parallel
```

## Configuring the build

You can customize TensorFlow, CUDA/GPU (`DV_GPU_BUILD`), Python path
(`PYTHON_BIN_PATH`, `PYTHON_LIB_PATH`, `PYTHON_VERSION`), or compiler flags
(`DV_COPT_FLAGS`) in `settings.sh` or via environment variables before running
`./build_and_test.sh` or `./build_release_binaries.sh`.

## Running the GPU smoke test

To verify that the GPU Docker images work end-to-end on a GPU host, run
`scripts/gpu_smoke_test.sh`. By default, it tests all 4 GPU images (DeepVariant,
DeepTrio, Pangenome-aware DeepVariant, and DeepSomatic), or you can select
specific images with `--models`. For each selected image, it runs the Quick
Start on GPU with Docker (Pangenome-aware DeepVariant reuses Quick Start data
from DeepVariant) and checks that every GPU was used, so a silent CPU fallback
fails the test.

### Prerequisites

*   An Ubuntu 22.04 machine with one or more NVIDIA GPUs.
*   NVIDIA driver, Docker, and the NVIDIA Container Toolkit installed (see
    `scripts/install_nvidia_docker.sh`).
*   `sudo` access, used to run Docker and `nvidia-smi`. Don't run other GPU jobs
    on the machine during the test, because the GPU check counts every process
    on each GPU.

### Example commands

```shell
# Test all 4 GPU images: deepvariant, deeptrio, pangenome, deepsomatic.
bash scripts/gpu_smoke_test.sh --tag="1.10.0"

# Test only some of them.
bash scripts/gpu_smoke_test.sh --tag="1.10.0" --models="deepvariant,deeptrio"
```

Pass `--help` to see all options.
