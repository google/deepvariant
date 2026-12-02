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

#include "third_party/nucleus/io/variant_struct.h"

#include <vector>

#include "tensorflow/core/platform/test.h"
#include "third_party/nucleus/protos/struct.pb.h"
#include "third_party/nucleus/protos/variants.pb.h"

namespace nucleus {
namespace {

TEST(VariantCallStructTest, BasicConstructionAndDefaults) {
  VariantCallStruct call;
  EXPECT_TRUE(call.call_set_name.empty());
  EXPECT_TRUE(call.genotype.empty());
  EXPECT_FALSE(call.is_phased);
  EXPECT_TRUE(call.genotype_likelihood.empty());
  EXPECT_TRUE(call.info.empty());
}

TEST(VariantCallStructTest, Equality) {
  VariantCallStruct call1;
  call1.call_set_name = "sample1";
  call1.genotype = {0, 1};
  call1.is_phased = true;
  call1.genotype_likelihood = {-10.0, 0.0, -20.0};
  call1.info["DP"] = {"30"};

  VariantCallStruct call2 = call1;
  EXPECT_EQ(call1, call2);

  call2.is_phased = false;
  EXPECT_NE(call1, call2);
}

TEST(VariantCallStructTest, ProtoConversionRoundTrip) {
  nucleus::genomics::v1::VariantCall proto;
  proto.set_call_set_name("NA12878");
  proto.add_genotype(0);
  proto.add_genotype(1);
  proto.set_is_phased(true);
  proto.add_genotype_likelihood(-0.04);
  proto.add_genotype_likelihood(-1.5);
  proto.add_genotype_likelihood(-20.0);

  auto& info_map = *proto.mutable_info();
  auto* dp_val = info_map["DP"].add_values();
  dp_val->set_int_value(42);
  auto* ad_val1 = info_map["AD"].add_values();
  ad_val1->set_int_value(20);
  auto* ad_val2 = info_map["AD"].add_values();
  ad_val2->set_int_value(22);

  VariantCallStruct call = ProtoToVariantCallStruct(proto);
  EXPECT_EQ(call.call_set_name, "NA12878");
  EXPECT_EQ(call.genotype, (std::vector<int>{0, 1}));
  EXPECT_TRUE(call.is_phased);
  ASSERT_EQ(call.genotype_likelihood.size(), 3);
  EXPECT_DOUBLE_EQ(call.genotype_likelihood[0], -0.04);
  EXPECT_EQ(call.info["DP"], (std::vector<std::string>{"42"}));
  EXPECT_EQ(call.info["AD"], (std::vector<std::string>{"20", "22"}));

  nucleus::genomics::v1::VariantCall proto_out = call.ToProto();
  EXPECT_EQ(proto_out.call_set_name(), "NA12878");
  EXPECT_EQ(proto_out.genotype_size(), 2);
  EXPECT_EQ(proto_out.genotype(0), 0);
  EXPECT_EQ(proto_out.genotype(1), 1);
  EXPECT_TRUE(proto_out.is_phased());
  EXPECT_EQ(proto_out.info().at("DP").values(0).int_value(), 42);
  EXPECT_EQ(proto_out.info().at("AD").values(0).int_value(), 20);
  EXPECT_EQ(proto_out.info().at("AD").values(1).int_value(), 22);
}

TEST(VariantStructTest, BasicConstructionAndRange) {
  VariantStruct v;
  v.reference_name = "chr20";
  v.start = 1000;
  v.end = 1001;
  v.reference_bases = "A";
  v.alternate_bases = {"G"};
  v.quality = 40.0;
  v.filters = {"PASS"};

  EXPECT_EQ(v.Range().reference_name, "chr20");
  EXPECT_EQ(v.Range().start, 1000);
  EXPECT_EQ(v.Range().end, 1001);
}

TEST(VariantStructTest, Equality) {
  VariantStruct v1;
  v1.reference_name = "chr1";
  v1.start = 500;
  v1.end = 501;
  v1.reference_bases = "C";
  v1.alternate_bases = {"T"};
  v1.filters = {"PASS"};
  v1.quality = 50.0;

  VariantStruct v2 = v1;
  EXPECT_EQ(v1, v2);

  v2.alternate_bases = {"G"};
  EXPECT_NE(v1, v2);
}

TEST(VariantStructTest, ProtoConversionRoundTrip) {
  nucleus::genomics::v1::Variant proto;
  proto.set_reference_name("chrM");
  proto.set_start(150);
  proto.set_end(151);
  proto.set_reference_bases("T");
  proto.add_alternate_bases("C");
  proto.add_alternate_bases_rejected("G");
  proto.add_names("rs12345");
  proto.add_filter("PASS");
  proto.set_quality(60.0);

  auto& info_map = *proto.mutable_info();
  info_map["AF"].add_values()->set_number_value(0.5);

  auto* call = proto.add_calls();
  call->set_call_set_name("sample1");
  call->add_genotype(0);
  call->add_genotype(1);

  VariantStruct v = ProtoToVariantStruct(proto);
  EXPECT_EQ(v.reference_name, "chrM");
  EXPECT_EQ(v.start, 150);
  EXPECT_EQ(v.end, 151);
  EXPECT_EQ(v.reference_bases, "T");
  EXPECT_EQ(v.alternate_bases, (std::vector<std::string>{"C"}));
  EXPECT_EQ(v.alternate_bases_rejected, (std::vector<std::string>{"G"}));
  EXPECT_EQ(v.names, (std::vector<std::string>{"rs12345"}));
  EXPECT_EQ(v.filters, (std::vector<std::string>{"PASS"}));
  EXPECT_DOUBLE_EQ(v.quality, 60.0);
  EXPECT_EQ(v.calls.size(), 1);
  EXPECT_EQ(v.calls[0].call_set_name, "sample1");

  nucleus::genomics::v1::Variant proto_out = v.ToProto();
  EXPECT_EQ(proto_out.reference_name(), "chrM");
  EXPECT_EQ(proto_out.start(), 150);
  EXPECT_EQ(proto_out.end(), 151);
  EXPECT_EQ(proto_out.reference_bases(), "T");
  ASSERT_EQ(proto_out.alternate_bases_size(), 1);
  EXPECT_EQ(proto_out.alternate_bases(0), "C");
  ASSERT_EQ(proto_out.alternate_bases_rejected_size(), 1);
  EXPECT_EQ(proto_out.alternate_bases_rejected(0), "G");
  ASSERT_EQ(proto_out.names_size(), 1);
  EXPECT_EQ(proto_out.names(0), "rs12345");
  ASSERT_EQ(proto_out.filter_size(), 1);
  EXPECT_EQ(proto_out.filter(0), "PASS");
  EXPECT_DOUBLE_EQ(proto_out.quality(), 60.0);
  ASSERT_EQ(proto_out.calls_size(), 1);
  EXPECT_EQ(proto_out.calls(0).call_set_name(), "sample1");
  // Check that AF number_value was preserved as double in protobuf Value oneof.
  ASSERT_TRUE(proto_out.info().contains("AF"));
  ASSERT_EQ(proto_out.info().at("AF").values_size(), 1);
  EXPECT_EQ(proto_out.info().at("AF").values(0).kind_case(),
            nucleus::genomics::v1::Value::kNumberValue);
  EXPECT_DOUBLE_EQ(proto_out.info().at("AF").values(0).number_value(), 0.5);
}

TEST(VariantStructTest, ConvenienceConstructor) {
  VariantStruct v("chr1", 100, 101, "A", {"T", "C"});
  EXPECT_EQ(v.reference_name, "chr1");
  EXPECT_EQ(v.start, 100);
  EXPECT_EQ(v.end, 101);
  EXPECT_EQ(v.reference_bases, "A");
  EXPECT_EQ(v.alternate_bases, (std::vector<std::string>{"T", "C"}));
}

TEST(VariantCallStructTest, ConvenienceConstructor) {
  VariantCallStruct call("sample1", {0, 1});
  EXPECT_EQ(call.call_set_name, "sample1");
  EXPECT_EQ(call.genotype, (std::vector<int>{0, 1}));
}

TEST(VariantStructTest, InfoTypeInferenceRoundTrip) {
  VariantStruct v;
  v.info["INT_FIELD"] = {"42", "-5"};
  v.info["FLOAT_FIELD"] = {"3.14", "-0.001"};
  v.info["BOOL_FIELD"] = {"true", "false"};
  v.info["STR_FIELD"] = {"hello", "world"};

  nucleus::genomics::v1::Variant proto = v.ToProto();
  const auto& info = proto.info();

  ASSERT_TRUE(info.contains("INT_FIELD"));
  EXPECT_EQ(info.at("INT_FIELD").values(0).kind_case(),
            nucleus::genomics::v1::Value::kIntValue);
  EXPECT_EQ(info.at("INT_FIELD").values(0).int_value(), 42);
  EXPECT_EQ(info.at("INT_FIELD").values(1).kind_case(),
            nucleus::genomics::v1::Value::kIntValue);
  EXPECT_EQ(info.at("INT_FIELD").values(1).int_value(), -5);

  ASSERT_TRUE(info.contains("FLOAT_FIELD"));
  EXPECT_EQ(info.at("FLOAT_FIELD").values(0).kind_case(),
            nucleus::genomics::v1::Value::kNumberValue);
  EXPECT_DOUBLE_EQ(info.at("FLOAT_FIELD").values(0).number_value(), 3.14);
  EXPECT_EQ(info.at("FLOAT_FIELD").values(1).kind_case(),
            nucleus::genomics::v1::Value::kNumberValue);
  EXPECT_DOUBLE_EQ(info.at("FLOAT_FIELD").values(1).number_value(), -0.001);

  ASSERT_TRUE(info.contains("BOOL_FIELD"));
  EXPECT_EQ(info.at("BOOL_FIELD").values(0).kind_case(),
            nucleus::genomics::v1::Value::kBoolValue);
  EXPECT_TRUE(info.at("BOOL_FIELD").values(0).bool_value());
  EXPECT_EQ(info.at("BOOL_FIELD").values(1).kind_case(),
            nucleus::genomics::v1::Value::kBoolValue);
  EXPECT_FALSE(info.at("BOOL_FIELD").values(1).bool_value());

  ASSERT_TRUE(info.contains("STR_FIELD"));
  EXPECT_EQ(info.at("STR_FIELD").values(0).kind_case(),
            nucleus::genomics::v1::Value::kStringValue);
  EXPECT_EQ(info.at("STR_FIELD").values(0).string_value(), "hello");
  EXPECT_EQ(info.at("STR_FIELD").values(1).kind_case(),
            nucleus::genomics::v1::Value::kStringValue);
  EXPECT_EQ(info.at("STR_FIELD").values(1).string_value(), "world");
}

}  // namespace
}  // namespace nucleus
