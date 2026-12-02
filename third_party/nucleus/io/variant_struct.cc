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

#include <cmath>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "absl/container/flat_hash_map.h"
#include "absl/strings/match.h"
#include "absl/strings/numbers.h"
#include "absl/strings/str_cat.h"
#include "absl/strings/str_format.h"
#include "third_party/nucleus/protos/struct.pb.h"
#include "third_party/nucleus/protos/variants.pb.h"

namespace nucleus {

namespace {

void ConvertProtoInfoToMap(
    const google::protobuf::Map<std::string, nucleus::genomics::v1::ListValue>&
        proto_info,
    absl::flat_hash_map<std::string, std::vector<std::string>>* out_map) {
  out_map->clear();
  out_map->reserve(proto_info.size());
  for (const auto& [k, lv] : proto_info) {
    std::vector<std::string> str_values;
    str_values.reserve(lv.values_size());
    for (const auto& val : lv.values()) {
      switch (val.kind_case()) {
        case nucleus::genomics::v1::Value::kStringValue:
          str_values.push_back(val.string_value());
          break;
        case nucleus::genomics::v1::Value::kIntValue:
          str_values.push_back(absl::StrCat(val.int_value()));
          break;
        case nucleus::genomics::v1::Value::kNumberValue: {
          std::string s = absl::StrFormat("%.17g", val.number_value());
          if (std::isfinite(val.number_value()) && !absl::StrContains(s, '.') &&
              !absl::StrContains(s, 'e') && !absl::StrContains(s, 'E')) {
            absl::StrAppend(&s, ".0");
          }
          str_values.push_back(std::move(s));
          break;
        }
        case nucleus::genomics::v1::Value::kBoolValue:
          str_values.push_back(val.bool_value() ? "true" : "false");
          break;
        default:
          if (!val.string_value().empty()) {
            str_values.push_back(val.string_value());
          }
          break;
      }
    }
    (*out_map)[k] = std::move(str_values);
  }
}

void ConvertMapToProtoInfo(
    const absl::flat_hash_map<std::string, std::vector<std::string>>& map_info,
    google::protobuf::Map<std::string, nucleus::genomics::v1::ListValue>*
        out_proto_info) {
  out_proto_info->clear();
  for (const auto& [k, str_values] : map_info) {
    auto& lv = (*out_proto_info)[k];
    for (const auto& s : str_values) {
      auto* val = lv.add_values();
      int32_t int_val = 0;
      double double_val = 0.0;
      if (s == "true" || s == "True") {
        val->set_bool_value(true);
      } else if (s == "false" || s == "False") {
        val->set_bool_value(false);
      } else if (absl::SimpleAtoi(s, &int_val)) {
        val->set_int_value(int_val);
      } else if (absl::SimpleAtod(s, &double_val)) {
        val->set_number_value(double_val);
      } else {
        val->set_string_value(s);
      }
    }
  }
}

}  // namespace

VariantCallStruct ProtoToVariantCallStruct(
    const nucleus::genomics::v1::VariantCall& proto) {
  VariantCallStruct s;
  s.call_set_name = proto.call_set_name();
  s.genotype.assign(proto.genotype().begin(), proto.genotype().end());
  s.is_phased = proto.is_phased();
  s.genotype_likelihood.assign(proto.genotype_likelihood().begin(),
                               proto.genotype_likelihood().end());
  ConvertProtoInfoToMap(proto.info(), &s.info);
  return s;
}

void VariantCallStructToProto(const VariantCallStruct& struct_val,
                              nucleus::genomics::v1::VariantCall* proto) {
  proto->Clear();
  proto->set_call_set_name(struct_val.call_set_name);
  for (int gt : struct_val.genotype) {
    proto->add_genotype(gt);
  }
  proto->set_is_phased(struct_val.is_phased);
  for (double gl : struct_val.genotype_likelihood) {
    proto->add_genotype_likelihood(gl);
  }
  ConvertMapToProtoInfo(struct_val.info, proto->mutable_info());
}

nucleus::genomics::v1::VariantCall VariantCallStruct::ToProto() const {
  nucleus::genomics::v1::VariantCall proto;
  VariantCallStructToProto(*this, &proto);
  return proto;
}

VariantCallStruct VariantCallStruct::FromProto(
    const nucleus::genomics::v1::VariantCall& proto) {
  return ProtoToVariantCallStruct(proto);
}

VariantStruct ProtoToVariantStruct(
    const nucleus::genomics::v1::Variant& proto) {
  VariantStruct s;
  s.reference_name = proto.reference_name();
  s.start = proto.start();
  s.end = proto.end();
  s.reference_bases = proto.reference_bases();
  s.alternate_bases.assign(proto.alternate_bases().begin(),
                           proto.alternate_bases().end());
  s.alternate_bases_rejected.assign(proto.alternate_bases_rejected().begin(),
                                    proto.alternate_bases_rejected().end());
  s.names.assign(proto.names().begin(), proto.names().end());
  s.filters.assign(proto.filter().begin(), proto.filter().end());
  s.quality = proto.quality();
  ConvertProtoInfoToMap(proto.info(), &s.info);

  s.calls.reserve(proto.calls_size());
  for (const auto& call_proto : proto.calls()) {
    s.calls.push_back(ProtoToVariantCallStruct(call_proto));
  }
  return s;
}

void VariantStructToProto(const VariantStruct& struct_val,
                          nucleus::genomics::v1::Variant* proto) {
  proto->Clear();
  proto->set_reference_name(struct_val.reference_name);
  proto->set_start(struct_val.start);
  proto->set_end(struct_val.end);
  proto->set_reference_bases(struct_val.reference_bases);
  for (const auto& alt : struct_val.alternate_bases) {
    proto->add_alternate_bases(alt);
  }
  for (const auto& alt_rej : struct_val.alternate_bases_rejected) {
    proto->add_alternate_bases_rejected(alt_rej);
  }
  for (const auto& name : struct_val.names) {
    proto->add_names(name);
  }
  for (const auto& f : struct_val.filters) {
    proto->add_filter(f);
  }
  proto->set_quality(struct_val.quality);
  ConvertMapToProtoInfo(struct_val.info, proto->mutable_info());

  for (const auto& call : struct_val.calls) {
    auto* call_proto = proto->add_calls();
    VariantCallStructToProto(call, call_proto);
  }
}

nucleus::genomics::v1::Variant VariantStruct::ToProto() const {
  nucleus::genomics::v1::Variant proto;
  VariantStructToProto(*this, &proto);
  return proto;
}

VariantStruct VariantStruct::FromProto(
    const nucleus::genomics::v1::Variant& proto) {
  return ProtoToVariantStruct(proto);
}

}  // namespace nucleus
