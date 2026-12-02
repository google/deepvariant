/*
 * Copyright 2026 Google LLC.
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions
 * are met:
 *
 * 1. Redistributions of source code must retain the above copyright notice,
 *    this list of conditions and the following disclaimer.
 *
 * 2. Redistributions in binary form must reproduce the above copyright
 *    notice, this list of conditions and the following disclaimer in the
 *    documentation and/or other materials provided with the distribution.
 *
 * 3. Neither the name of the copyright holder nor the names of its
 *    contributors may be used to endorse or promote products derived from this
 *    software without specific prior written permission.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
 * AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 * IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
 * ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
 * LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
 * CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
 * SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
 * INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
 * CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
 * ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
 * POSSIBILITY OF SUCH DAMAGE.
 *
 */

#include "deepvariant/deep_variant_call_struct.h"

#include <string>
#include <vector>

#include "deepvariant/protos/deepvariant.pb.h"
#include <gmock/gmock.h>
#include <gmock/gmock-matchers.h>
#include <gmock/gmock-more-matchers.h>

#include "tensorflow/core/platform/test.h"
#include "third_party/nucleus/io/variant_struct.h"
#include "third_party/nucleus/protos/variants.pb.h"

namespace learning {
namespace genomics {
namespace deepvariant {
namespace {

TEST(DeepVariantCallStructTest, ReadSupportStructProtoRoundTrip) {
  DeepVariantCall::ReadSupport proto;
  proto.set_read_name("read_1");
  proto.set_is_low_quality(true);
  proto.set_mapping_quality(42);
  proto.set_average_base_quality(35);
  proto.set_is_reverse_strand(true);
  proto.set_is_methylated(false);
  proto.set_sample_name("sample_A");
  proto.set_methylation_level(85);

  ReadSupportStruct struct_val = ReadSupportStruct::FromProto(proto);
  EXPECT_EQ(struct_val.read_name, "read_1");
  EXPECT_TRUE(struct_val.is_low_quality);
  EXPECT_EQ(struct_val.mapping_quality, 42);
  EXPECT_EQ(struct_val.average_base_quality, 35);
  EXPECT_TRUE(struct_val.is_reverse_strand);
  EXPECT_FALSE(struct_val.is_methylated);
  EXPECT_EQ(struct_val.sample_name, "sample_A");
  EXPECT_EQ(struct_val.methylation_level, 85);

  DeepVariantCall::ReadSupport proto_round_trip = struct_val.ToProto();
  EXPECT_EQ(proto_round_trip.read_name(), proto.read_name());
  EXPECT_EQ(proto_round_trip.is_low_quality(), proto.is_low_quality());
  EXPECT_EQ(proto_round_trip.mapping_quality(), proto.mapping_quality());
  EXPECT_EQ(proto_round_trip.average_base_quality(),
            proto.average_base_quality());
  EXPECT_EQ(proto_round_trip.is_reverse_strand(), proto.is_reverse_strand());
  EXPECT_EQ(proto_round_trip.is_methylated(), proto.is_methylated());
  EXPECT_EQ(proto_round_trip.sample_name(), proto.sample_name());
  EXPECT_EQ(proto_round_trip.methylation_level(), proto.methylation_level());
}

TEST(DeepVariantCallStructTest, AltAlleleIndicesStructProtoRoundTrip) {
  CallVariantsOutput::AltAlleleIndices proto;
  proto.add_indices(0);
  proto.add_indices(1);
  proto.add_indices(3);

  AltAlleleIndicesStruct struct_val = AltAlleleIndicesStruct::FromProto(proto);
  EXPECT_THAT(struct_val.indices, testing::ElementsAre(0, 1, 3));

  CallVariantsOutput::AltAlleleIndices proto_round_trip = struct_val.ToProto();
  EXPECT_EQ(proto_round_trip.indices_size(), 3);
  EXPECT_EQ(proto_round_trip.indices(0), 0);
  EXPECT_EQ(proto_round_trip.indices(1), 1);
  EXPECT_EQ(proto_round_trip.indices(2), 3);
}

TEST(DeepVariantCallStructTest, DeepVariantCallStructProtoRoundTrip) {
  DeepVariantCall proto;
  auto* variant = proto.mutable_variant();
  variant->set_reference_name("chr20");
  variant->set_start(1000);
  variant->set_end(1001);
  variant->set_reference_bases("A");
  variant->add_alternate_bases("C");
  variant->add_alternate_bases("G");

  // allele_support
  auto& support_c = (*proto.mutable_allele_support())["C"];
  support_c.add_read_names("read_1/1");
  support_c.add_read_names("read_2/1");
  auto& support_g = (*proto.mutable_allele_support())["G"];
  support_g.add_read_names("read_3/1");

  // rejected_allele_support
  auto& rej_t = (*proto.mutable_rejected_allele_support())["T"];
  rej_t.add_read_names("read_4/1");

  // allele_frequency
  (*proto.mutable_allele_frequency())["C"] = 0.45f;
  (*proto.mutable_allele_frequency())["G"] = 0.50f;

  // ref_support
  proto.add_ref_support("read_ref_1");
  proto.add_ref_support("read_ref_2");

  // allele_support_ext
  auto* ext_c = proto.mutable_allele_support_ext();
  auto* c_reads = &(*ext_c)["C"];
  auto* r1 = c_reads->add_read_infos();
  r1->set_read_name("read_1");
  r1->set_mapping_quality(60);
  r1->set_average_base_quality(40);
  r1->set_is_reverse_strand(false);
  r1->set_sample_name("sample1");

  // ref_support_ext
  auto* ref_ext = proto.mutable_ref_support_ext();
  auto* r_ref = ref_ext->add_read_infos();
  r_ref->set_read_name("read_ref_1");
  r_ref->set_mapping_quality(50);
  r_ref->set_sample_name("sample1");

  // allele_frequency_at_position
  (*proto.mutable_allele_frequency_at_position())[-1] = 5;
  (*proto.mutable_allele_frequency_at_position())[0] = 45;
  (*proto.mutable_allele_frequency_at_position())[1] = 8;

  // make_examples_alt_allele_indices
  auto* alt_indices_1 = proto.add_make_examples_alt_allele_indices();
  alt_indices_1->add_indices(0);
  alt_indices_1->add_indices(1);

  // methylation_p_value
  proto.set_methylation_p_value(0.042f);

  // Convert to struct
  DeepVariantCallStruct struct_val = ProtoToDeepVariantCallStruct(proto);
  EXPECT_EQ(struct_val.variant.reference_name, "chr20");
  EXPECT_EQ(struct_val.variant.start, 1000);
  EXPECT_EQ(struct_val.variant.end, 1001);
  EXPECT_EQ(struct_val.variant.reference_bases, "A");
  EXPECT_THAT(struct_val.variant.alternate_bases,
              testing::ElementsAre("C", "G"));

  EXPECT_THAT(struct_val.allele_support.at("C"),
              testing::ElementsAre("read_1/1", "read_2/1"));
  EXPECT_THAT(struct_val.allele_support.at("G"),
              testing::ElementsAre("read_3/1"));
  EXPECT_THAT(struct_val.rejected_allele_support.at("T"),
              testing::ElementsAre("read_4/1"));
  EXPECT_FLOAT_EQ(struct_val.allele_frequency.at("C"), 0.45f);
  EXPECT_FLOAT_EQ(struct_val.allele_frequency.at("G"), 0.50f);
  EXPECT_THAT(struct_val.ref_support,
              testing::ElementsAre("read_ref_1", "read_ref_2"));

  ASSERT_EQ(struct_val.allele_support_ext.at("C").size(), 1);
  EXPECT_EQ(struct_val.allele_support_ext.at("C")[0].read_name, "read_1");
  EXPECT_EQ(struct_val.allele_support_ext.at("C")[0].mapping_quality, 60);

  ASSERT_EQ(struct_val.ref_support_ext.size(), 1);
  EXPECT_EQ(struct_val.ref_support_ext[0].read_name, "read_ref_1");
  EXPECT_EQ(struct_val.ref_support_ext[0].mapping_quality, 50);

  EXPECT_EQ(struct_val.allele_frequency_at_position.at(-1), 5);
  EXPECT_EQ(struct_val.allele_frequency_at_position.at(0), 45);
  EXPECT_EQ(struct_val.allele_frequency_at_position.at(1), 8);

  ASSERT_EQ(struct_val.make_examples_alt_allele_indices.size(), 1);
  EXPECT_THAT(struct_val.make_examples_alt_allele_indices[0].indices,
              testing::ElementsAre(0, 1));
  EXPECT_FLOAT_EQ(struct_val.methylation_p_value, 0.042f);

  // Convert back to proto
  DeepVariantCall round_trip_proto = struct_val.ToProto();
  EXPECT_EQ(round_trip_proto.variant().reference_name(), "chr20");
  EXPECT_EQ(round_trip_proto.variant().start(), 1000);
  EXPECT_EQ(round_trip_proto.variant().end(), 1001);
  EXPECT_EQ(round_trip_proto.variant().reference_bases(), "A");
  EXPECT_EQ(round_trip_proto.variant().alternate_bases_size(), 2);
  EXPECT_EQ(round_trip_proto.variant().alternate_bases(0), "C");
  EXPECT_EQ(round_trip_proto.variant().alternate_bases(1), "G");

  EXPECT_EQ(round_trip_proto.allele_support().at("C").read_names_size(), 2);
  EXPECT_EQ(round_trip_proto.allele_support().at("G").read_names_size(), 1);
  EXPECT_EQ(
      round_trip_proto.rejected_allele_support().at("T").read_names_size(), 1);
  EXPECT_FLOAT_EQ(round_trip_proto.allele_frequency().at("C"), 0.45f);
  EXPECT_FLOAT_EQ(round_trip_proto.allele_frequency().at("G"), 0.50f);
  EXPECT_EQ(round_trip_proto.ref_support_size(), 2);
  EXPECT_EQ(round_trip_proto.allele_support_ext().at("C").read_infos_size(), 1);
  EXPECT_EQ(
      round_trip_proto.allele_support_ext().at("C").read_infos(0).read_name(),
      "read_1");
  EXPECT_EQ(round_trip_proto.ref_support_ext().read_infos_size(), 1);
  EXPECT_EQ(round_trip_proto.allele_frequency_at_position().at(0), 45);
  EXPECT_EQ(round_trip_proto.make_examples_alt_allele_indices_size(), 1);
  EXPECT_FLOAT_EQ(round_trip_proto.methylation_p_value(), 0.042f);

  // Equality comparison between structs
  DeepVariantCallStruct struct_val_2 =
      ProtoToDeepVariantCallStruct(round_trip_proto);
  EXPECT_EQ(struct_val, struct_val_2);
}

}  // namespace
}  // namespace deepvariant
}  // namespace genomics
}  // namespace learning
