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

// DeepVariantCallStruct: Native C++ structs replacing
// learning.genomics.deepvariant.DeepVariantCall proto.
//
// Designed for zero-copy transfer between C++ and Python via pybind11,
// eliminating protobuf serialization/deserialization overhead in candidate
// generation and make_examples.

#ifndef LEARNING_GENOMICS_DEEPVARIANT_DEEP_VARIANT_CALL_STRUCT_H_
#define LEARNING_GENOMICS_DEEPVARIANT_DEEP_VARIANT_CALL_STRUCT_H_

#include <cstdint>
#include <string>
#include <vector>

#include "deepvariant/protos/deepvariant.pb.h"
#include "absl/container/flat_hash_map.h"
#include "third_party/nucleus/io/variant_struct.h"

namespace learning {
namespace genomics {
namespace deepvariant {

// Native C++ representation of DeepVariantCall.ReadSupport.
struct __attribute__((visibility("default"))) ReadSupportStruct {
  std::string read_name;
  bool is_low_quality = false;
  int32_t mapping_quality = 0;
  int32_t average_base_quality = 0;
  bool is_reverse_strand = false;
  bool is_methylated = false;
  std::string sample_name;
  int32_t methylation_level = 0;

  bool operator==(const ReadSupportStruct& other) const {
    return read_name == other.read_name &&
           is_low_quality == other.is_low_quality &&
           mapping_quality == other.mapping_quality &&
           average_base_quality == other.average_base_quality &&
           is_reverse_strand == other.is_reverse_strand &&
           is_methylated == other.is_methylated &&
           sample_name == other.sample_name &&
           methylation_level == other.methylation_level;
  }

  bool operator!=(const ReadSupportStruct& other) const {
    return !(*this == other);
  }

  DeepVariantCall::ReadSupport ToProto() const;
  static ReadSupportStruct FromProto(const DeepVariantCall::ReadSupport& proto);
};

// Native C++ representation of CallVariantsOutput.AltAlleleIndices.
struct __attribute__((visibility("default"))) AltAlleleIndicesStruct {
  std::vector<int32_t> indices;

  bool operator==(const AltAlleleIndicesStruct& other) const {
    return indices == other.indices;
  }

  bool operator!=(const AltAlleleIndicesStruct& other) const {
    return !(*this == other);
  }

  CallVariantsOutput::AltAlleleIndices ToProto() const;
  static AltAlleleIndicesStruct FromProto(
      const CallVariantsOutput::AltAlleleIndices& proto);
};

// Native C++ representation of DeepVariantCall.
struct __attribute__((visibility("default"))) DeepVariantCallStruct {
  nucleus::VariantStruct variant;

  // Map from alt allele string to list of supporting read names.
  absl::flat_hash_map<std::string, std::vector<std::string>> allele_support;

  // Map from rejected alt allele string to list of supporting read names.
  absl::flat_hash_map<std::string, std::vector<std::string>>
      rejected_allele_support;

  // Map from alt allele to allele frequency.
  absl::flat_hash_map<std::string, float> allele_frequency;

  // List of read names supporting the reference allele.
  std::vector<std::string> ref_support;

  // Extended supporting read info per alt allele. Has one entry per
  // (sample_name, read_name), so a read_name can appear once per sample.
  // Callers that don't filter by sample_name must deduplicate by read_name.
  absl::flat_hash_map<std::string, std::vector<ReadSupportStruct>>
      allele_support_ext;

  // Extended reference supporting read info. Has one entry per
  // (sample_name, read_name), so a read_name can appear once per sample.
  // Callers that don't filter by sample_name must deduplicate by read_name.
  std::vector<ReadSupportStruct> ref_support_ext;

  // Map of VAF at a given +/- position relative to the variant.
  absl::flat_hash_map<int32_t, int32_t> allele_frequency_at_position;

  // Alt allele indices to be processed by make_examples.
  std::vector<AltAlleleIndicesStruct> make_examples_alt_allele_indices;

  // P-value calculated from Wilcoxon Rank-Sum Test between two haplotypes’
  // methylation values.
  float methylation_p_value = 0.0f;

  bool operator==(const DeepVariantCallStruct& other) const {
    return variant == other.variant && allele_support == other.allele_support &&
           rejected_allele_support == other.rejected_allele_support &&
           allele_frequency == other.allele_frequency &&
           ref_support == other.ref_support &&
           allele_support_ext == other.allele_support_ext &&
           ref_support_ext == other.ref_support_ext &&
           allele_frequency_at_position == other.allele_frequency_at_position &&
           make_examples_alt_allele_indices ==
               other.make_examples_alt_allele_indices &&
           methylation_p_value == other.methylation_p_value;
  }

  bool operator!=(const DeepVariantCallStruct& other) const {
    return !(*this == other);
  }

  DeepVariantCall ToProto() const;
  static DeepVariantCallStruct FromProto(const DeepVariantCall& proto);
};

// Top-level proto conversion helpers.
DeepVariantCallStruct ProtoToDeepVariantCallStruct(
    const DeepVariantCall& proto);
void DeepVariantCallStructToProto(const DeepVariantCallStruct& struct_val,
                                  DeepVariantCall* proto);

}  // namespace deepvariant
}  // namespace genomics
}  // namespace learning

#endif  // LEARNING_GENOMICS_DEEPVARIANT_DEEP_VARIANT_CALL_STRUCT_H_
