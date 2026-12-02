# The workspace name appears at the top of the runfiles tree,
# and in paths to tests, so to keep python happy it is best
# if it is unique.
workspace(name = "com_google_deepvariant")

load("@bazel_tools//tools/build_defs/repo:http.bzl", "http_archive")

# Note: absl_py and com_google_absl (the Python and C++ abseil libraries) are
# provided by TensorFlow.

# CCTZ (Time-zone framework).
# TODO: transitive WORKSPACE dependency resolution doesn't
# work in bazel, so we need to include this to enable nucleus's use of
# //absl/{time,synchronization}
http_archive(
    name = "com_googlesource_code_cctz",
    strip_prefix = "cctz-master",
    urls = ["https://github.com/google/cctz/archive/master.zip"],
)

# This is the 1.18 release of htslib.
http_archive(
    name = "htslib",
    build_file = "//:third_party/htslib.BUILD",
    sha256 = "f1ab53a593a2320a1bfadf4ef915dae784006c5b5c922c8a8174d7530a9af18f",
    strip_prefix = "htslib-1.18",
    urls = [
        "https://github.com/samtools/htslib/releases/download/1.18/htslib-1.18.tar.bz2",
    ],
)

# libdeflate is a faster DEFLATE/gzip codec than zlib. htslib uses it for bgzf
# (BAM) (de)compression when built with HAVE_LIBDEFLATE; BAM bgzf decoding is the
# dominant codec cost when reading reads in make_examples.
http_archive(
    name = "libdeflate",
    build_file = "//:third_party/libdeflate.BUILD",
    sha256 = "ed1454166ced78913ff3809870a4005b7170a6fd30767dc478a09b96847b9c2a",
    strip_prefix = "libdeflate-1.20",
    urls = [
        "https://github.com/ebiggers/libdeflate/archive/refs/tags/v1.20.tar.gz",
    ],
)

http_archive(
    name = "libssw",
    build_file = "//:third_party/libssw.BUILD",
    sha256 = "b294c0cb6f0f3d578db11b4112a88b20583b9d4190b0a9cf04d83bb6a8704d9a",
    # Note: HHBlits requires a patch (internal) in ssw_align to work.
    strip_prefix = "Complete-Striped-Smith-Waterman-Library-1.2.5",
    urls = [
        "https://github.com/mengyao/Complete-Striped-Smith-Waterman-Library/archive/v1.2.5.tar.gz",
    ],
    patches = [
        # Fix int32_t overflow in banded_sw() causing segfault with large
        # indels. See https://github.com/google/deepvariant/issues/1060
        "//:third_party/libssw_banded_sw_int64_fix.patch",
        # Widen the banded_sw() band up to the full matrix, and fail the trace
        # back if it leaves the band. Without this the CIGAR depends on
        # uninitialized memory, which made realignment non-deterministic.
        "//:third_party/libssw_banded_sw_trace_back.patch",
    ],
    patch_args = ["-p1"],
)

http_archive(
    name = "simple_sds",
    build_file = "//:third_party/simple_sds.BUILD",
    sha256 = "6e76bfaf1d2218305e77870587d4dc11e4f11e7c28932c51cd202902e85820bc",
    strip_prefix = "simple-sds-0.4.2",
    urls = [
        "https://github.com/jltsiren/simple-sds/archive/refs/tags/v0.4.2.tar.gz",
    ],
)

# Fetched from crates.io rather than the GitHub tag: htscodecs is a git
# submodule of htscodecs-wrapper, so the GitHub tag tarball does not contain
# the vendored htscodecs C sources or their license, while the published crate
# (which is what Cargo actually builds) does.
http_archive(
    name = "htscodecs_wrapper",
    build_file = "//:third_party/htscodecs_wrapper.BUILD",
    sha256 = "7b390da60ef6db0f282035a6d6fc7c0513799db0d7b995c86f2eccbff7c7703a",
    strip_prefix = "htscodecs-wrapper-0.1.0",
    # Bazel cannot infer the archive format from the ".crate" extension.
    type = "tar.gz",
    urls = [
        "https://static.crates.io/crates/htscodecs-wrapper/htscodecs-wrapper-0.1.0.crate",
    ],
)

http_archive(
    name = "gbz",
    build_file = "//:third_party/gbz.BUILD",
    sha256 = "bbc4bc8e987f25a901634f1f7675989aef2fafd72495a16989b7cccf5612eeda",
    strip_prefix = "gbwt-rs-0.7",
    urls = [
        "https://github.com/jltsiren/gbwt-rs/archive/refs/tags/v0.7.tar.gz",
    ],
)

http_archive(
    name = "pggname",
    build_file = "//:third_party/pggname.BUILD",
    sha256 = "82fc1921dec4ade33f81b75d4ab670077c2bd9521b447bc7150228c37754c348",
    strip_prefix = "pggname-0.3",
    urls = [
        "https://github.com/jltsiren/pggname/archive/refs/tags/v0.3.tar.gz",
    ],
)

http_archive(
    name = "gbz_base",
    build_file = "//:third_party/gbz_base.BUILD",
    sha256 = "59b5358556954e5a301c86968b8d28c41b4a30ba52b68693207fc81b25d9ab2b",
    strip_prefix = "gbz-base-0.6.1",
    urls = [
        "https://github.com/jltsiren/gbz-base/archive/refs/tags/v0.6.1.tar.gz",
    ],
)

# Import tensorflow.  Note path.
local_repository(
    name = "org_tensorflow",
    path = "../tensorflow",
)

# Boost headers: empty on Linux (system Boost); Homebrew Boost on macOS.
load("//third_party:boost_local.bzl", "boost_local")

boost_local(name = "boost_local")

# Required boilerplate for tf_workspace().
# This is copied from https://github.com/tensorflow/tensorflow/blob/v2.3.0/WORKSPACE.
http_archive(
    name = "io_bazel_rules_closure",
    sha256 = "5b00383d08dd71f28503736db0500b6fb4dda47489ff5fc6bed42557c07c6ba9",
    strip_prefix = "rules_closure-308b05b2419edb5c8ee0471b67a40403df940149",
    urls = [
        "https://storage.googleapis.com/mirror.tensorflow.org/github.com/bazelbuild/rules_closure/archive/308b05b2419edb5c8ee0471b67a40403df940149.tar.gz",
        "https://github.com/bazelbuild/rules_closure/archive/308b05b2419edb5c8ee0471b67a40403df940149.tar.gz",  # 2019-06-13
    ],
)

# This needs to be in sync with the version of protobuf used by TensorFlow,
# which is currently defined in @tensorflow/tensorflow/workspace.bzl.
# We supply our own BUILD file, though, so we can prevent ODR violations by
# putting all of Nucleus's C++ binary dependencies into a single library.
# That BUILD file must be kept in sync with the version of protobuf used.
http_archive(
    name = "com_google_protobuf",
    build_file = "//:third_party/protobuf.BUILD",
    patch_args = ["-p1"],
    patches = ["//:third_party/protobuf_py311_frame.patch"],
    sha256 = "5babb8571f1cceafe0c18e13ddb3be556e87e12ceea3463d6b0d0064e6cc1ac3",
    strip_prefix = "protobuf-21.9",
    url = "https://github.com/protocolbuffers/protobuf/archive/refs/tags/v21.9.zip",
)

http_archive(
    name = "upb",
    sha256 = "c77158955326f9e9a0cf8481c118b8ad5c34df99e5db3af27f3d1662d8bedef7",
    strip_prefix = "upb-20b542a767139732548f7b8cf28c4c928cdcb07b",
    url = "https://github.com/protocolbuffers/upb/archive/20b542a767139732548f7b8cf28c4c928cdcb07b.zip",
)

http_archive(
    name = "rules_python",
    sha256 = "ca77768989a7f311186a29747e3e95c936a41dffac779aff6b443db22290d913",
    strip_prefix = "rules_python-0.36.0",
    url = "https://github.com/bazel-contrib/rules_python/releases/download/0.36.0/rules_python-0.36.0.tar.gz",
)

load("@rules_python//python:repositories.bzl", "py_repositories", "python_register_toolchains")

py_repositories()

python_register_toolchains(
    "python",
    ignore_root_user_error = True,
    python_version = "3.12",
)

http_archive(
    name = "com_google_glog",
    sha256 = "1ee310e5d0a19b9d584a855000434bb724aa744745d5b8ab1855c85bff8a8e21",
    strip_prefix = "glog-028d37889a1e80e8a07da1b8945ac706259e5fd8",
    urls = [
        "https://mirror.bazel.build/github.com/google/glog/archive/028d37889a1e80e8a07da1b8945ac706259e5fd8.tar.gz",
        "https://github.com/google/glog/archive/028d37889a1e80e8a07da1b8945ac706259e5fd8.tar.gz",
    ],
)

# bazel_skylib is now a required dependency of protobuf_archive.
http_archive(
    name = "bazel_skylib",
    sha256 = "74d544d96f4a5bb630d465ca8bbcfe231e3594e5aae57e1edbf17a6eb3ca2506",
    urls = [
        "https://mirror.bazel.build/github.com/bazelbuild/bazel-skylib/releases/download/1.3.0/bazel-skylib-1.3.0.tar.gz",
        "https://github.com/bazelbuild/bazel-skylib/releases/download/1.3.0/bazel-skylib-1.3.0.tar.gz",
    ],
)

http_archive(
    name = "pybind11_protobuf",
    sha256 = "fe2b8bf12a65997b853709a5e719f7561b2e86a4cdbb9d8b051e654dd0fd8d11",
    strip_prefix = "pybind11_protobuf-a50899c2eb604fc5f25deeb8901eff6231b8b3c0",
    url = "https://github.com/pybind/pybind11_protobuf/archive/a50899c2eb604fc5f25deeb8901eff6231b8b3c0.tar.gz",
)

# Import all of the tensorflow dependencies.
# Copied from tensorflow/WORKSPACE. Updated in v2.18.0:
http_archive(
    name = "rules_java",
    sha256 = "c73336802d0b4882e40770666ad055212df4ea62cfa6edf9cb0f9d29828a0934",
    url = "https://github.com/bazelbuild/rules_java/releases/download/5.3.5/rules_java-5.3.5.tar.gz",
)

load("@org_tensorflow//tensorflow:workspace3.bzl", "tf_workspace3")

tf_workspace3()

load("@org_tensorflow//tensorflow:workspace2.bzl", "tf_workspace2")

tf_workspace2()

load("@org_tensorflow//tensorflow:workspace1.bzl", "tf_workspace1")

tf_workspace1()

load("@org_tensorflow//tensorflow:workspace0.bzl", "tf_workspace0")

tf_workspace0()

load(
    "@local_tsl//third_party/gpus/cuda/hermetic:cuda_json_init_repository.bzl",
    "cuda_json_init_repository",
)

cuda_json_init_repository()

load(
    "@cuda_redist_json//:distributions.bzl",
    "CUDA_REDISTRIBUTIONS",
    "CUDNN_REDISTRIBUTIONS",
)
load(
    "@local_tsl//third_party/gpus/cuda/hermetic:cuda_redist_init_repositories.bzl",
    "cuda_redist_init_repositories",
    "cudnn_redist_init_repository",
)

cuda_redist_init_repositories(
    cuda_redistributions = CUDA_REDISTRIBUTIONS,
)

cudnn_redist_init_repository(
    cudnn_redistributions = CUDNN_REDISTRIBUTIONS,
)

load(
    "@local_tsl//third_party/gpus/cuda/hermetic:cuda_configure.bzl",
    "cuda_configure",
)

cuda_configure(name = "local_config_cuda")

load(
    "@local_tsl//third_party/nccl/hermetic:nccl_redist_init_repository.bzl",
    "nccl_redist_init_repository",
)

nccl_redist_init_repository()

load(
    "@local_tsl//third_party/nccl/hermetic:nccl_configure.bzl",
    "nccl_configure",
)

nccl_configure(name = "local_config_nccl")
