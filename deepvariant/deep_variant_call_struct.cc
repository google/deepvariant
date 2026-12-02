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

#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "deepvariant/protos/deepvariant.pb.h"
#include "absl/container/flat_hash_map.h"
#include "third_party/nucleus/io/variant_struct.h"

namespace learning {
namespace genomics {
namespace deepvariant {

// ============================================================================
// ReadSupportStruct
// ============================================================================

DeepVariantCall::ReadSupport ReadSupportStruct::ToProto() const {
  DeepVariantCall::ReadSupport proto;
  proto.set_read_name(read_name);
  proto.set_is_low_quality(is_low_quality);
  proto.set_mapping_quality(mapping_quality);
  proto.set_average_base_quality(average_base_quality);
  proto.set_is_reverse_strand(is_reverse_strand);
  proto.set_is_methylated(is_methylated);
  proto.set_sample_name(sample_name);
  proto.set_methylation_level(methylation_level);
  return proto;
}

ReadSupportStruct ReadSupportStruct::FromProto(
    const DeepVariantCall::ReadSupport& proto) {
  ReadSupportStruct struct_val;
  struct_val.read_name = proto.read_name();
  struct_val.is_low_quality = proto.is_low_quality();
  struct_val.mapping_quality = proto.mapping_quality();
  struct_val.average_base_quality = proto.average_base_quality();
  struct_val.is_reverse_strand = proto.is_reverse_strand();
  struct_val.is_methylated = proto.is_methylated();
  struct_val.sample_name = proto.sample_name();
  struct_val.methylation_level = proto.methylation_level();
  return struct_val;
}

// ============================================================================
// AltAlleleIndicesStruct
// ============================================================================

CallVariantsOutput::AltAlleleIndices AltAlleleIndicesStruct::ToProto() const {
  CallVariantsOutput::AltAlleleIndices proto;
  for (int32_t index : indices) {
    proto.add_indices(index);
  }
  return proto;
}

AltAlleleIndicesStruct AltAlleleIndicesStruct::FromProto(
    const CallVariantsOutput::AltAlleleIndices& proto) {
  AltAlleleIndicesStruct struct_val;
  struct_val.indices.assign(proto.indices().begin(), proto.indices().end());
  return struct_val;
}

// ============================================================================
// DeepVariantCallStruct
// ============================================================================

DeepVariantCall DeepVariantCallStruct::ToProto() const {
  DeepVariantCall proto;
  DeepVariantCallStructToProto(*this, &proto);
  return proto;
}

DeepVariantCallStruct DeepVariantCallStruct::FromProto(
    const DeepVariantCall& proto) {
  return ProtoToDeepVariantCallStruct(proto);
}

DeepVariantCallStruct ProtoToDeepVariantCallStruct(
    const DeepVariantCall& proto) {
  DeepVariantCallStruct result;
  if (proto.has_variant()) {
    result.variant = nucleus::ProtoToVariantStruct(proto.variant());
  }

  // allele_support: map<string, SupportingReads>
  result.allele_support.reserve(proto.allele_support().size());
  for (const auto& [allele, supporting_reads] : proto.allele_support()) {
    std::vector<std::string> names(supporting_reads.read_names().begin(),
                                   supporting_reads.read_names().end());
    result.allele_support.emplace(allele, std::move(names));
  }

  // rejected_allele_support: map<string, SupportingReads>
  result.rejected_allele_support.reserve(
      proto.rejected_allele_support().size());
  for (const auto& [allele, supporting_reads] :
       proto.rejected_allele_support()) {
    std::vector<std::string> names(supporting_reads.read_names().begin(),
                                   supporting_reads.read_names().end());
    result.rejected_allele_support.emplace(allele, std::move(names));
  }

  // allele_frequency: map<string, float>
  result.allele_frequency.reserve(proto.allele_frequency().size());
  for (const auto& [allele, freq] : proto.allele_frequency()) {
    result.allele_frequency.emplace(allele, freq);
  }

  // ref_support: repeated string
  result.ref_support.assign(proto.ref_support().begin(),
                            proto.ref_support().end());

  // allele_support_ext: map<string, SupportingReadsExt>
  result.allele_support_ext.reserve(proto.allele_support_ext().size());
  for (const auto& [allele, supporting_reads_ext] :
       proto.allele_support_ext()) {
    std::vector<ReadSupportStruct> read_infos;
    read_infos.reserve(supporting_reads_ext.read_infos().size());
    for (const auto& read_info : supporting_reads_ext.read_infos()) {
      read_infos.push_back(ReadSupportStruct::FromProto(read_info));
    }
    result.allele_support_ext.emplace(allele, std::move(read_infos));
  }

  // ref_support_ext: SupportingReadsExt
  result.ref_support_ext.reserve(proto.ref_support_ext().read_infos().size());
  for (const auto& read_info : proto.ref_support_ext().read_infos()) {
    result.ref_support_ext.push_back(ReadSupportStruct::FromProto(read_info));
  }

  // allele_frequency_at_position: map<int32, int32>
  result.allele_frequency_at_position.reserve(
      proto.allele_frequency_at_position().size());
  for (const auto& [pos, freq] : proto.allele_frequency_at_position()) {
    result.allele_frequency_at_position.emplace(pos, freq);
  }

  // make_examples_alt_allele_indices:
  // repeated CallVariantsOutput.AltAlleleIndices
  result.make_examples_alt_allele_indices.reserve(
      proto.make_examples_alt_allele_indices().size());
  for (const auto& alt_indices : proto.make_examples_alt_allele_indices()) {
    result.make_examples_alt_allele_indices.push_back(
        AltAlleleIndicesStruct::FromProto(alt_indices));
  }

  // methylation_p_value: float
  result.methylation_p_value = proto.methylation_p_value();

  return result;
}

void DeepVariantCallStructToProto(const DeepVariantCallStruct& struct_val,
                                  DeepVariantCall* proto) {
  proto->Clear();

  // variant
  nucleus::VariantStructToProto(struct_val.variant, proto->mutable_variant());

  // allele_support: map<string, SupportingReads>
  for (const auto& [allele, names] : struct_val.allele_support) {
    auto& supporting_reads = (*proto->mutable_allele_support())[allele];
    for (const auto& name : names) {
      supporting_reads.add_read_names(name);
    }
  }

  // rejected_allele_support: map<string, SupportingReads>
  for (const auto& [allele, names] : struct_val.rejected_allele_support) {
    auto& supporting_reads =
        (*proto->mutable_rejected_allele_support())[allele];
    for (const auto& name : names) {
      supporting_reads.add_read_names(name);
    }
  }

  // allele_frequency: map<string, float>
  for (const auto& [allele, freq] : struct_val.allele_frequency) {
    (*proto->mutable_allele_frequency())[allele] = freq;
  }

  // ref_support: repeated string
  for (const auto& name : struct_val.ref_support) {
    proto->add_ref_support(name);
  }

  // allele_support_ext: map<string, SupportingReadsExt>
  for (const auto& [allele, read_infos] : struct_val.allele_support_ext) {
    auto& supporting_reads_ext = (*proto->mutable_allele_support_ext())[allele];
    for (const auto& read_info : read_infos) {
      *supporting_reads_ext.add_read_infos() = read_info.ToProto();
    }
  }

  // ref_support_ext: SupportingReadsExt
  for (const auto& read_info : struct_val.ref_support_ext) {
    *proto->mutable_ref_support_ext()->add_read_infos() = read_info.ToProto();
  }

  // allele_frequency_at_position: map<int32, int32>
  for (const auto& [pos, freq] : struct_val.allele_frequency_at_position) {
    (*proto->mutable_allele_frequency_at_position())[pos] = freq;
  }

  // make_examples_alt_allele_indices:
  // repeated CallVariantsOutput.AltAlleleIndices
  for (const auto& alt_indices : struct_val.make_examples_alt_allele_indices) {
    *proto->add_make_examples_alt_allele_indices() = alt_indices.ToProto();
  }

  // methylation_p_value: float
  proto->set_methylation_p_value(struct_val.methylation_p_value);
}

}  // namespace deepvariant
}  // namespace genomics
}  // namespace learning
