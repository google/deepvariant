# load("@rules_cc//cc:cc_library.bzl", "cc_library")
# load("@rules_cc//cc:cc_test.bzl", "cc_test")

package(
    default_visibility = [
        "//visibility:public",
    ],
)

cc_library(
    name = "channel",
    srcs = ["channel.cc"],
    hdrs = ["channel.h"],
    deps = [
        "//deepvariant:deep_variant_call_struct",
        "//deepvariant/protos:deepvariant_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:cigar_cc_pb2",
        "//third_party/nucleus/protos:position_cc_pb2",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/protos:struct_cc_pb2",
        "//third_party/nucleus/protos:variants_cc_pb2",
    ],
)

cc_library(
    name = "mapping_quality_channel",
    srcs = ["mapping_quality_channel.cc"],
    hdrs = ["mapping_quality_channel.h"],
    deps = [
        ":channel",
        "//deepvariant:deep_variant_call_struct",
        "//deepvariant/protos:deepvariant_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:cigar_cc_pb2",
        "//third_party/nucleus/protos:position_cc_pb2",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/protos:struct_cc_pb2",
        "//third_party/nucleus/protos:variants_cc_pb2",
    ],
)

cc_library(
    name = "allele_sample_probability_channel",
    srcs = ["allele_sample_probability_channel.cc"],
    hdrs = ["allele_sample_probability_channel.h"],
    deps = [
        ":channel",
        "//deepvariant:deep_variant_call_struct",
        "//deepvariant/protos:deepvariant_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:cigar_cc_pb2",
        "//third_party/nucleus/protos:position_cc_pb2",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/protos:struct_cc_pb2",
        "//third_party/nucleus/protos:variants_cc_pb2",
        "@com_google_absl//absl/algorithm:container",
        "@com_google_absl//absl/strings",
    ],
)

cc_library(
    name = "avg_base_quality_channel",
    srcs = ["avg_base_quality_channel.cc"],
    hdrs = ["avg_base_quality_channel.h"],
    deps = [
        ":channel",
        "//deepvariant:deep_variant_call_struct",
        "//deepvariant/protos:deepvariant_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:cigar_cc_pb2",
        "//third_party/nucleus/protos:position_cc_pb2",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/protos:struct_cc_pb2",
        "//third_party/nucleus/protos:variants_cc_pb2",
        "@com_google_absl//absl/log",
    ],
)

cc_library(
    name = "channel_utils",
    srcs = ["channel_utils.cc"],
    hdrs = ["channel_utils.h"],
)

cc_library(
    name = "gap_compressed_identity_channel",
    srcs = ["gap_compressed_identity_channel.cc"],
    hdrs = ["gap_compressed_identity_channel.h"],
    deps = [
        ":channel",
        "//deepvariant:deep_variant_call_struct",
        "//deepvariant/protos:deepvariant_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:cigar_cc_pb2",
        "//third_party/nucleus/protos:position_cc_pb2",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/protos:struct_cc_pb2",
        "//third_party/nucleus/protos:variants_cc_pb2",
    ],
)

cc_library(
    name = "gc_content_channel",
    srcs = ["gc_content_channel.cc"],
    hdrs = ["gc_content_channel.h"],
    deps = [
        ":channel",
        "//deepvariant:deep_variant_call_struct",
        "//deepvariant/protos:deepvariant_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:cigar_cc_pb2",
        "//third_party/nucleus/protos:position_cc_pb2",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/protos:struct_cc_pb2",
        "//third_party/nucleus/protos:variants_cc_pb2",
    ],
)

cc_library(
    name = "homopolymer_weighted_channel",
    srcs = ["homopolymer_weighted_channel.cc"],
    hdrs = ["homopolymer_weighted_channel.h"],
    deps = [
        ":channel",
        "//deepvariant:deep_variant_call_struct",
        "//deepvariant/protos:deepvariant_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:cigar_cc_pb2",
        "//third_party/nucleus/protos:position_cc_pb2",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/protos:struct_cc_pb2",
        "//third_party/nucleus/protos:variants_cc_pb2",
        "@com_google_absl//absl/strings:string_view",
    ],
)

cc_library(
    name = "read_supports_variant_channel",
    srcs = ["read_supports_variant_channel.cc"],
    hdrs = ["read_supports_variant_channel.h"],
    deps = [
        ":channel",
        "//deepvariant:deep_variant_call_struct",
        "//deepvariant/protos:deepvariant_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:cigar_cc_pb2",
        "//third_party/nucleus/protos:position_cc_pb2",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/protos:struct_cc_pb2",
        "//third_party/nucleus/protos:variants_cc_pb2",
        "@com_google_absl//absl/algorithm:container",
        "@com_google_absl//absl/log:check",
        "@com_google_absl//absl/strings",
        "@com_google_absl//absl/types:span",
    ],
)

cc_library(
    name = "read_supports_variant_fuzzy_channel",
    srcs = ["read_supports_variant_fuzzy_channel.cc"],
    hdrs = ["read_supports_variant_fuzzy_channel.h"],
    deps = [
        ":channel",
        "//deepvariant:deep_variant_call_struct",
        "//deepvariant/protos:deepvariant_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:cigar_cc_pb2",
        "//third_party/nucleus/protos:position_cc_pb2",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/protos:struct_cc_pb2",
        "//third_party/nucleus/protos:variants_cc_pb2",
        "@com_google_absl//absl/log:check",
        "@com_google_absl//absl/strings",
        "@com_google_absl//absl/types:span",
    ],
)

cc_test(
    name = "read_supports_variant_fuzzy_channel_test",
    srcs = ["read_supports_variant_fuzzy_channel_test.cc"],
    deps = [
        ":read_supports_variant_fuzzy_channel",
        "//deepvariant/protos:deepvariant_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/protos:variants_cc_pb2",
        "//third_party/nucleus/util:cpp_utils",
        "@com_google_absl//absl/strings:string_view",
        "@com_google_googletest//:gtest_main",
        "@org_tensorflow//tensorflow/core:test",
    ],
)

cc_library(
    name = "identity_channel",
    srcs = ["identity_channel.cc"],
    hdrs = ["identity_channel.h"],
    deps = [
        ":channel",
        "//deepvariant:deep_variant_call_struct",
        "//deepvariant/protos:deepvariant_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:cigar_cc_pb2",
        "//third_party/nucleus/protos:position_cc_pb2",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/protos:struct_cc_pb2",
        "//third_party/nucleus/protos:variants_cc_pb2",
    ],
)

cc_library(
    name = "read_base_channel",
    srcs = ["read_base_channel.cc"],
    hdrs = ["read_base_channel.h"],
    deps = [
        ":channel",
        "//deepvariant:deep_variant_call_struct",
        "//deepvariant/protos:deepvariant_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:cigar_cc_pb2",
        "//third_party/nucleus/protos:position_cc_pb2",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/protos:struct_cc_pb2",
        "//third_party/nucleus/protos:variants_cc_pb2",
    ],
)

cc_library(
    name = "read_mapping_percent_channel",
    srcs = ["read_mapping_percent_channel.cc"],
    hdrs = ["read_mapping_percent_channel.h"],
    deps = [
        ":channel",
        "//deepvariant:deep_variant_call_struct",
        "//deepvariant/protos:deepvariant_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:cigar_cc_pb2",
        "//third_party/nucleus/protos:position_cc_pb2",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/protos:struct_cc_pb2",
        "//third_party/nucleus/protos:variants_cc_pb2",
    ],
)

cc_library(
    name = "allele_frequency_channel",
    srcs = ["allele_frequency_channel.cc"],
    hdrs = ["allele_frequency_channel.h"],
    deps = [
        ":channel",
        "//deepvariant:deep_variant_call_struct",
        "//deepvariant/protos:deepvariant_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:cigar_cc_pb2",
        "//third_party/nucleus/protos:position_cc_pb2",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/protos:struct_cc_pb2",
        "//third_party/nucleus/protos:variants_cc_pb2",
        "@com_google_absl//absl/strings",
        "@com_google_absl//absl/types:span",
    ],
)

cc_library(
    name = "is_homopolymer_channel",
    srcs = ["is_homopolymer_channel.cc"],
    hdrs = ["is_homopolymer_channel.h"],
    deps = [
        ":channel",
        "//deepvariant:deep_variant_call_struct",
        "//deepvariant/protos:deepvariant_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:cigar_cc_pb2",
        "//third_party/nucleus/protos:position_cc_pb2",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/protos:struct_cc_pb2",
        "//third_party/nucleus/protos:variants_cc_pb2",
        "@com_google_absl//absl/strings:string_view",
    ],
)

cc_library(
    name = "strand_channel",
    srcs = ["strand_channel.cc"],
    hdrs = ["strand_channel.h"],
    deps = [
        ":channel",
        "//deepvariant:deep_variant_call_struct",
        "//deepvariant/protos:deepvariant_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:cigar_cc_pb2",
        "//third_party/nucleus/protos:position_cc_pb2",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/protos:struct_cc_pb2",
        "//third_party/nucleus/protos:variants_cc_pb2",
    ],
)

cc_library(
    name = "insert_size_channel",
    srcs = ["insert_size_channel.cc"],
    hdrs = ["insert_size_channel.h"],
    deps = [
        ":channel",
        "//deepvariant:deep_variant_call_struct",
        "//deepvariant/protos:deepvariant_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:cigar_cc_pb2",
        "//third_party/nucleus/protos:position_cc_pb2",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/protos:struct_cc_pb2",
        "//third_party/nucleus/protos:variants_cc_pb2",
    ],
)

cc_library(
    name = "haplotype_tag_channel",
    srcs = ["haplotype_tag_channel.cc"],
    hdrs = ["haplotype_tag_channel.h"],
    deps = [
        ":channel",
        "//deepvariant:deep_variant_call_struct",
        "//deepvariant/protos:deepvariant_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:cigar_cc_pb2",
        "//third_party/nucleus/protos:position_cc_pb2",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/protos:struct_cc_pb2",
        "//third_party/nucleus/protos:variants_cc_pb2",
        "@com_google_absl//absl/log",
    ],
)

cc_library(
    name = "base_methylation_channel",
    srcs = ["base_methylation_channel.cc"],
    hdrs = ["base_methylation_channel.h"],
    deps = [
        ":channel",
        "//deepvariant:deep_variant_call_struct",
        "//deepvariant/protos:deepvariant_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/io:sam_reader",
        "//third_party/nucleus/protos:cigar_cc_pb2",
        "//third_party/nucleus/protos:position_cc_pb2",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/protos:struct_cc_pb2",
        "//third_party/nucleus/protos:variants_cc_pb2",
        "@com_google_absl//absl/strings:string_view",
    ],
)

cc_library(
    name = "base_6ma_channel",
    srcs = ["base_6ma_channel.cc"],
    hdrs = ["base_6ma_channel.h"],
    deps = [
        ":channel",
        "//deepvariant:deep_variant_call_struct",
        "//deepvariant/protos:deepvariant_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/io:sam_reader",
        "//third_party/nucleus/protos:cigar_cc_pb2",
        "//third_party/nucleus/protos:position_cc_pb2",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/protos:struct_cc_pb2",
        "//third_party/nucleus/protos:variants_cc_pb2",
        "@com_google_absl//absl/strings:string_view",
    ],
)

cc_library(
    name = "base_quality_channel",
    srcs = ["base_quality_channel.cc"],
    hdrs = ["base_quality_channel.h"],
    deps = [
        ":channel",
        "//deepvariant:deep_variant_call_struct",
        "//deepvariant/protos:deepvariant_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:cigar_cc_pb2",
        "//third_party/nucleus/protos:position_cc_pb2",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/protos:struct_cc_pb2",
        "//third_party/nucleus/protos:variants_cc_pb2",
    ],
)

cc_library(
    name = "base_differs_from_ref_channel",
    srcs = ["base_differs_from_ref_channel.cc"],
    hdrs = ["base_differs_from_ref_channel.h"],
    deps = [
        ":channel",
        "//deepvariant:deep_variant_call_struct",
        "//deepvariant/protos:deepvariant_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:cigar_cc_pb2",
        "//third_party/nucleus/protos:position_cc_pb2",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/protos:struct_cc_pb2",
        "//third_party/nucleus/protos:variants_cc_pb2",
    ],
)

cc_library(
    name = "insertion_length_base_differs_from_ref_channel",
    srcs = ["insertion_length_base_differs_from_ref_channel.cc"],
    hdrs = ["insertion_length_base_differs_from_ref_channel.h"],
    deps = [
        ":channel",
        "//deepvariant:deep_variant_call_struct",
        "//deepvariant/protos:deepvariant_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:cigar_cc_pb2",
        "//third_party/nucleus/protos:position_cc_pb2",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/protos:struct_cc_pb2",
        "//third_party/nucleus/protos:variants_cc_pb2",
    ],
)

cc_library(
    name = "blank_channel",
    srcs = ["blank_channel.cc"],
    hdrs = ["blank_channel.h"],
    deps = [
        ":channel",
        "//deepvariant:deep_variant_call_struct",
        "//deepvariant/protos:deepvariant_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:cigar_cc_pb2",
        "//third_party/nucleus/protos:position_cc_pb2",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/protos:struct_cc_pb2",
        "//third_party/nucleus/protos:variants_cc_pb2",
    ],
)

cc_library(
    name = "supplementary_alignment_channel",
    srcs = ["supplementary_alignment_channel.cc"],
    hdrs = ["supplementary_alignment_channel.h"],
    deps = [
        ":channel",
        "//deepvariant:deep_variant_call_struct",
        "//deepvariant/protos:deepvariant_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:reads_cc_pb2",
    ],
)

cc_library(
    name = "homopolymer_indel_quality_channel",
    srcs = ["homopolymer_indel_quality_channel.cc"],
    hdrs = ["homopolymer_indel_quality_channel.h"],
    deps = [
        ":channel",
        ":channel_utils",
        "//deepvariant/protos:deepvariant_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:reads_cc_pb2",
    ],
)

cc_library(
    name = "homopolymer_deletion_quality_channel",
    srcs = ["homopolymer_deletion_quality_channel.cc"],
    hdrs = ["homopolymer_deletion_quality_channel.h"],
    deps = [
        ":channel",
        ":homopolymer_indel_quality_channel",
        "//deepvariant:deep_variant_call_struct",
        "//deepvariant/protos:deepvariant_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:reads_cc_pb2",
    ],
)

cc_library(
    name = "homopolymer_insertion_quality_channel",
    srcs = ["homopolymer_insertion_quality_channel.cc"],
    hdrs = ["homopolymer_insertion_quality_channel.h"],
    deps = [
        ":channel",
        ":homopolymer_indel_quality_channel",
        "//deepvariant:deep_variant_call_struct",
        "//deepvariant/protos:deepvariant_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:reads_cc_pb2",
    ],
)

cc_library(
    name = "inter_homopolymer_insertion_quality_channel",
    srcs = ["inter_homopolymer_insertion_quality_channel.cc"],
    hdrs = ["inter_homopolymer_insertion_quality_channel.h"],
    deps = [
        ":channel",
        ":channel_utils",
        "//deepvariant:deep_variant_call_struct",
        "//deepvariant/protos:deepvariant_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "@com_google_absl//absl/log",
        "@com_google_absl//absl/strings",
    ],
)

cc_test(
    name = "homopolymer_quality_channels_test",
    srcs = ["homopolymer_quality_channels_test.cc"],
    deps = [
        ":channel_utils",
        ":homopolymer_deletion_quality_channel",
        ":homopolymer_insertion_quality_channel",
        ":inter_homopolymer_insertion_quality_channel",
        "//deepvariant:deep_variant_call_struct",
        "//deepvariant:testing_utils",
        "//deepvariant/protos:deepvariant_cc_pb2",
        "//third_party/nucleus/io:read_struct",
        "//third_party/nucleus/protos:reads_cc_pb2",
        "//third_party/nucleus/testing:cpp_test_utils",
        "@com_google_absl//absl/types:span",
        "@com_google_googletest//:gtest_main",
        "@org_tensorflow//tensorflow/core:test",
    ],
)
