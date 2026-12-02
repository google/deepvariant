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

// VariantStruct & VariantCallStruct: Native C++ structs replacing
// nucleus.genomics.v1.Variant and nucleus.genomics.v1.VariantCall protos.
//
// Designed for zero-copy transfer between C++ and Python via pybind11,
// eliminating protobuf serialization/deserialization overhead.

#ifndef THIRD_PARTY_NUCLEUS_IO_VARIANT_STRUCT_H_
#define THIRD_PARTY_NUCLEUS_IO_VARIANT_STRUCT_H_

#include <cstdint>
#include <string>
#include <vector>

#include "absl/container/flat_hash_map.h"
#include "third_party/nucleus/io/range_struct.h"
#include "third_party/nucleus/protos/variants.pb.h"

namespace nucleus {

// Replaces nucleus.genomics.v1.VariantCall.
struct __attribute__((visibility("default"))) VariantCallStruct {
  std::string call_set_name;
  std::vector<int> genotype;
  bool is_phased = false;
  std::vector<double> genotype_likelihood;
  absl::flat_hash_map<std::string, std::vector<std::string>> info;

  VariantCallStruct() = default;
  VariantCallStruct(std::string call_set_name, std::vector<int> genotype)
      : call_set_name(std::move(call_set_name)),
        genotype(std::move(genotype)) {}

  bool operator==(const VariantCallStruct& other) const {
    return call_set_name == other.call_set_name &&
           genotype == other.genotype && is_phased == other.is_phased &&
           genotype_likelihood == other.genotype_likelihood &&
           info == other.info;
  }

  bool operator!=(const VariantCallStruct& other) const {
    return !(*this == other);
  }

  nucleus::genomics::v1::VariantCall ToProto() const;
  static VariantCallStruct FromProto(
      const nucleus::genomics::v1::VariantCall& proto);
};

// Replaces nucleus.genomics.v1.Variant.
struct __attribute__((visibility("default"))) VariantStruct {
  std::string reference_name;
  int64_t start = 0;  // 0-based inclusive
  int64_t end = 0;    // 0-based exclusive
  std::string reference_bases;
  std::vector<std::string> alternate_bases;
  std::vector<std::string> alternate_bases_rejected;
  std::vector<std::string> names;
  std::vector<std::string> filters;
  double quality = -1.0;
  absl::flat_hash_map<std::string, std::vector<std::string>> info;
  std::vector<VariantCallStruct> calls;

  VariantStruct() = default;
  VariantStruct(std::string reference_name, int64_t start, int64_t end,
                std::string reference_bases,
                std::vector<std::string> alternate_bases = {})
      : reference_name(std::move(reference_name)),
        start(start),
        end(end),
        reference_bases(std::move(reference_bases)),
        alternate_bases(std::move(alternate_bases)) {}

  bool operator==(const VariantStruct& other) const {
    return reference_name == other.reference_name && start == other.start &&
           end == other.end && reference_bases == other.reference_bases &&
           alternate_bases == other.alternate_bases &&
           alternate_bases_rejected == other.alternate_bases_rejected &&
           names == other.names && filters == other.filters &&
           quality == other.quality && info == other.info &&
           calls == other.calls;
  }

  bool operator!=(const VariantStruct& other) const {
    return !(*this == other);
  }

  RangeStruct Range() const { return RangeStruct(reference_name, start, end); }

  nucleus::genomics::v1::Variant ToProto() const;
  static VariantStruct FromProto(const nucleus::genomics::v1::Variant& proto);
};

// Conversions between VariantCall proto and VariantCallStruct.
VariantCallStruct ProtoToVariantCallStruct(
    const nucleus::genomics::v1::VariantCall& proto);
void VariantCallStructToProto(const VariantCallStruct& struct_val,
                              nucleus::genomics::v1::VariantCall* proto);

// Conversions between Variant proto and VariantStruct.
VariantStruct ProtoToVariantStruct(const nucleus::genomics::v1::Variant& proto);
void VariantStructToProto(const VariantStruct& struct_val,
                          nucleus::genomics::v1::Variant* proto);

}  // namespace nucleus

#endif  // THIRD_PARTY_NUCLEUS_IO_VARIANT_STRUCT_H_
