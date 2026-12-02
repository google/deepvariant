load("@org_tensorflow//tensorflow:tensorflow.default.bzl", "pybind_extension", "pybind_library")

package(
    default_visibility = [
        "//visibility:public",
    ],
)

# buildifier: disable=native-cc-import
cc_import(
    name = "gbz_base_session",
    static_library = "libgbz_base_session.a",
)

# buildifier: disable=native-cc-library
cc_library(
    name = "gbz_base_c_api",
    hdrs = ["gbz_base_c_api.h"],
    linkopts = [
        "-lpthread",
        "-lm",
    ] + select({
        "@org_tensorflow//tensorflow:macos": [],
        "//conditions:default": [
            "-Wl,-z,muldefs",
            "-ldl",
        ],
    }),
    deps = [":gbz_base_session"],
)

# buildifier: disable=native-cc-binary
cc_binary(
    name = "construct_gbz_base_db",
    srcs = ["construct_gbz_base_db.cc"],
    visibility = ["//deepvariant:__subpackages__"],
    deps = [
        ":gbz_base_c_api",
        "@com_google_absl//absl/cleanup",
        "@com_google_absl//absl/flags:flag",
        "@com_google_absl//absl/flags:parse",
        "@com_google_absl//absl/flags:usage",
        "@com_google_absl//absl/strings",
        "@com_google_absl//absl/strings:string_view",
    ],
)

# buildifier: disable=native-cc-library
cc_library(
    name = "gbz_base_reader_cpp",
    srcs = ["gbz_base_reader.cc"],
    hdrs = ["gbz_base_reader.h"],
    visibility = [
        "//deepvariant:__subpackages__",
        "//third_party/nucleus/io:__subpackages__",
    ],
    deps = [
        ":gbz_base_c_api",
        "//third_party/nucleus/core:statusor",
        "//third_party/nucleus/io:range_struct",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/io:reader_base",
        "//third_party/nucleus/protos:cigar_cc_pb2",
        "//third_party/nucleus/protos:position_cc_pb2",
        "//third_party/nucleus/protos:range_cc_pb2",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/util:cpp_utils",
        "@com_google_absl//absl/log",
        "@com_google_absl//absl/status",
        "@com_google_absl//absl/status:statusor",
        "@com_google_absl//absl/strings",
    ],
)

pybind_extension(
    name = "gbz_base_reader",
    srcs = ["gbz_base_reader_pybind.cc"],
    deps = [
        ":gbz_base_c_api",
        ":gbz_base_reader_cpp",
        "//third_party/nucleus/io:range_struct",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:range_cc_pb2",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/util/python:type_caster_nucleus_proto_ptr",
        "@pybind11_protobuf//pybind11_protobuf:native_proto_caster",
    ],
)

pybind_library(
    name = "gbz_base_reader_cclib",
    srcs = ["gbz_base_reader_pybind.cc"],
    deps = [
        ":gbz_base_c_api",
        ":gbz_base_reader_cpp",
        "//third_party/nucleus/io:range_struct",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:range_cc_pb2",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/util/python:type_caster_nucleus_proto_ptr",
        "@pybind11_protobuf//pybind11_protobuf:native_proto_caster",
    ],
)

# buildifier: disable=native-cc-test
cc_test(
    name = "gbz_base_reader_test",
    size = "small",
    srcs = ["gbz_base_reader_test.cc"],
    data = [
        "//deepvariant:testdata",
    ],
    deps = [
        ":gbz_base_c_api",
        ":gbz_base_reader_cpp",
        "//third_party/nucleus/io:range_struct",
        "//third_party/nucleus/protos:range_cc_pb2",
        "//third_party/nucleus/testing:cpp_test_utils",
        "//third_party/nucleus/util:cpp_utils",
        "@com_google_absl//absl/status",
        "@com_google_absl//absl/strings",
        "@com_google_googletest//:gtest_main",
    ],
)

# buildifier: disable=native-cc-test
cc_test(
    name = "gbz_base_reader_parity_test",
    size = "medium",
    srcs = ["gbz_base_reader_parity_test.cc"],
    data = [
        "//deepvariant:testdata",
    ],
    deps = [
        ":gbz_base_c_api",
        ":gbz_base_reader_cpp",
        "//third_party/nucleus/core:status",
        "//third_party/nucleus/core:statusor",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/io:text_reader",
        "//third_party/nucleus/protos:cigar_cc_pb2",
        "//third_party/nucleus/protos:range_cc_pb2",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/testing:cpp_test_utils",
        "//third_party/nucleus/util:cpp_utils",
        "@com_google_absl//absl/container:flat_hash_map",
        "@com_google_absl//absl/status:statusor",
        "@com_google_absl//absl/strings",
        "@com_google_googletest//:gtest_main",
    ],
)

py_test(
    name = "gbz_base_reader_py_test",
    size = "small",
    srcs = ["gbz_base_reader_py_test.py"],
    data = [
        "//deepvariant:testdata",
    ],
    deps = [
        ":gbz_base_reader",
        "//deepvariant:py_testdata",
        "//third_party/nucleus/io/python:range_struct",
        "//third_party/nucleus/io/python:read_struct",
        "//third_party/nucleus/protos:range_py_pb2",
        "//third_party/nucleus/testing:py_test_utils",
        "@absl_py//absl/testing:absltest",
    ],
)
