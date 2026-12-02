# load("@rules_cc//cc:cc_library.bzl", "cc_library")
# load("@rules_cc//cc:cc_test.bzl", "cc_test")
# Placeholder: load py_library
# Placeholder: load py_test

package(
    default_visibility = [
        "//visibility:public",
    ],
)

py_library(
    name = "realigner",
    srcs = ["realigner.py"],
    deps = [
        ":window_selector",
        "//deepvariant/protos:realigner_py_pb2",
        "//deepvariant/realigner/python:debruijn_graph",
        "//deepvariant/realigner/python:debruijn_graph_exp",
        "//deepvariant/realigner/python:fast_pass_aligner",
        "//deepvariant/vendor:timer",
        "//third_party/nucleus/io:sam",
        "//third_party/nucleus/io/python:range_struct",
        "//third_party/nucleus/io/python:read_struct",
        "//third_party/nucleus/protos:cigar_py_pb2",
        "//third_party/nucleus/protos:reads_py_pb2",
        "//third_party/nucleus/util:cigar",
        "//third_party/nucleus/util:py_utils",
        "//third_party/nucleus/util:ranges",
        "@absl_py//absl/flags",
        "@com_google_protobuf//:protobuf_python",
    ],
)

py_test(
    name = "realigner_test",
    size = "small",
    srcs = ["realigner_test.py"],
    data = ["//deepvariant:testdata"],
    deps = [
        ":realigner",
        ":utils",
        "//deepvariant:py_testdata",
        "//third_party/nucleus/io:fasta",
        "//third_party/nucleus/io:sam",
        "//third_party/nucleus/protos:reads_py_pb2",
        "//third_party/nucleus/testing:py_test_utils",
        "//third_party/nucleus/util:cigar",
        "//third_party/nucleus/util:ranges",
        "@absl_py//absl/flags",
        "@absl_py//absl/testing:absltest",
        "@absl_py//absl/testing:flagsaver",
        "@absl_py//absl/testing:parameterized",
    ],
)

cc_library(
    name = "cpp_window_selector",
    srcs = ["window_selector.cc"],
    hdrs = ["window_selector.h"],
    deps = [
        "//deepvariant:allelecounter",
        "//deepvariant/protos:deepvariant_cc_pb2",
        "//deepvariant/protos:realigner_cc_pb2",
        "@com_google_absl//absl/log",
        "@com_google_absl//absl/log:check",
    ],
)

py_library(
    name = "window_selector",
    srcs = ["window_selector.py"],
    deps = [
        "//deepvariant/protos:deepvariant_py_pb2",
        "//deepvariant/protos:realigner_py_pb2",
        "//deepvariant/python:allelecounter",
        "//deepvariant/realigner/python:window_selector",
        "//third_party/nucleus/protos:reads_py_pb2",
        "//third_party/nucleus/util:ranges",
    ],
)

py_test(
    name = "window_selector_test",
    size = "small",
    srcs = ["window_selector_test.py"],
    deps = [
        ":window_selector",
        "//deepvariant/protos:realigner_py_pb2",
        "//third_party/nucleus/io:fasta",
        "//third_party/nucleus/io/python:read_struct",
        "//third_party/nucleus/testing:py_test_utils",
        "//third_party/nucleus/util:ranges",
        "@absl_py//absl/testing:absltest",
        "@absl_py//absl/testing:parameterized",
    ],
)

cc_library(
    name = "debruijn_graph",
    srcs = ["debruijn_graph.cc"],
    hdrs = ["debruijn_graph.h"],
    deps = [
        "//deepvariant/protos:realigner_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/platform:types",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/util:cpp_utils",
        "//third_party/nucleus/util:proto_ptr",
        "@boost_local//:boost",
        "@com_google_absl//absl/container:btree",
        "@com_google_absl//absl/container:flat_hash_map",
        "@com_google_absl//absl/container:flat_hash_set",
        "@com_google_absl//absl/container:node_hash_set",
        "@com_google_absl//absl/log:check",
        "@com_google_absl//absl/strings",
        "@com_google_absl//absl/types:span",
    ],
)

cc_library(
    name = "debruijn_graph_exp",
    srcs = ["debruijn_graph_exp.cc"],
    hdrs = ["debruijn_graph_exp.h"],
    deps = [
        "//deepvariant/protos:realigner_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/platform:types",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/util:cpp_utils",
        "//third_party/nucleus/util:proto_ptr",
        "@boost_local//:boost",
        "@com_google_absl//absl/container:btree",
        "@com_google_absl//absl/container:flat_hash_map",
        "@com_google_absl//absl/container:flat_hash_set",
        "@com_google_absl//absl/container:node_hash_set",
        "@com_google_absl//absl/log",
        "@com_google_absl//absl/log:check",
        "@com_google_absl//absl/strings",
        "@com_google_absl//absl/types:span",
    ],
)

cc_test(
    name = "debruijn_graph_test",
    size = "small",
    srcs = ["debruijn_graph_test.cc"],
    deps = [
        ":debruijn_graph",
        "//deepvariant/protos:realigner_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/util:proto_ptr",
        "@com_google_googletest//:gtest_main",
        "@org_tensorflow//tensorflow/core:test",
    ],
)

cc_test(
    name = "debruijn_graph_exp_test",
    size = "small",
    srcs = ["debruijn_graph_exp_test.cc"],
    deps = [
        ":debruijn_graph_exp",
        "//deepvariant/protos:realigner_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/util:proto_ptr",
        "@com_google_absl//absl/strings",
        "@com_google_googletest//:gtest_main",
        "@org_tensorflow//tensorflow/core:test",
    ],
)

py_library(
    name = "utils",
    srcs = ["utils.py"],
    deps = [
        "//third_party/nucleus/protos:cigar_py_pb2",
    ],
)

cc_library(
    name = "ssw",
    srcs = ["ssw.cc"],
    hdrs = ["ssw.h"],
    deps = ["@libssw//:ssw_cpp"],
)

cc_test(
    name = "ssw_test",
    size = "small",
    srcs = ["ssw_test.cc"],
    deps = [
        ":ssw",
        "@com_google_absl//absl/strings:str_format",
    ],
)

cc_library(
    name = "global_align_simd",
    srcs = ["global_align_simd.cc"],
    hdrs = [
        "global_align_simd.h",
        "global_align_simd-inl.h",
    ],
    deps = [
        "@com_google_absl//absl/strings",
        "@com_google_highway//:hwy",
    ],
)

cc_library(
    name = "fast_pass_aligner",
    srcs = [
        "fast_pass_aligner.cc",
    ],
    hdrs = [
        "fast_pass_aligner.h",
    ],
    deps = [
        ":global_align_simd",
        ":ssw",
        "//deepvariant/protos:realigner_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/io:sam_writer",
        "//third_party/nucleus/protos:cigar_cc_pb2",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/protos:reference_cc_pb2",
        "@com_google_absl//absl/container:flat_hash_map",
        "@com_google_absl//absl/log",
        "@com_google_absl//absl/log:check",
        "@com_google_absl//absl/numeric:bits",
        "@com_google_absl//absl/strings",
        "@com_google_absl//absl/types:span",
    ],
)

cc_test(
    name = "fast_pass_aligner_test",
    size = "small",
    srcs = ["fast_pass_aligner_test.cc"],
    data = ["//deepvariant:testdata"],
    deps = [
        "fast_pass_aligner",
        ":ssw",
        "//deepvariant/protos:realigner_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/testing:cpp_test_utils",
        "@com_google_absl//absl/log:check",
        "@com_google_absl//absl/strings",
        "@com_google_protobuf//:protobuf",
        "@org_tensorflow//tensorflow/core:test",
    ],
)

cc_test(
    name = "fast_pass_aligner_global_align_test",
    size = "small",
    srcs = ["fast_pass_aligner_global_align_test.cc"],
    deps = [
        ":fast_pass_aligner",
        "//deepvariant/protos:realigner_cc_pb2",
        "@com_google_absl//absl/strings",
        "@com_google_googletest//:gtest_main",
        "@org_tensorflow//tensorflow/core:test",
    ],
)
