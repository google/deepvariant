/*
 * Copyright 2024 Google LLC.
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

#include "third_party/nucleus/io/read_struct.h"

#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "third_party/nucleus/protos/cigar.pb.h"
#include "third_party/nucleus/protos/position.pb.h"
#include "third_party/nucleus/protos/reads.pb.h"
#include "third_party/nucleus/protos/struct.pb.h"

namespace nucleus {

using nucleus::genomics::v1::CigarUnit;
using nucleus::genomics::v1::LinearAlignment;
using nucleus::genomics::v1::Position;
using nucleus::genomics::v1::Read;
using nucleus::genomics::v1::Value;

// ---------------------------------------------------------------------------
// Conversion: Read proto → ReadStruct
// ---------------------------------------------------------------------------

namespace {

ReadPosition PositionProtoToStruct(const Position& pos) {
  ReadPosition rp;
  rp.reference_name = pos.reference_name();
  rp.position = pos.position();
  rp.reverse_strand = pos.reverse_strand();
  return rp;
}

CigarOpType CigarOperationProtoToStruct(CigarUnit::Operation op) {
  // Proto enum values map 1:1 to CigarOpType values.
  return static_cast<CigarOpType>(static_cast<int>(op));
}

CigarUnit::Operation CigarOpTypeToProto(CigarOpType op) {
  return static_cast<CigarUnit::Operation>(static_cast<int>(op));
}

ReadAlignment AlignmentProtoToStruct(const LinearAlignment& la) {
  ReadAlignment ra;
  ra.position = PositionProtoToStruct(la.position());
  ra.mapping_quality = la.mapping_quality();
  ra.cigar.reserve(la.cigar_size());
  for (const auto& cu : la.cigar()) {
    CigarOp co;
    co.operation = CigarOperationProtoToStruct(cu.operation());
    co.operation_length = cu.operation_length();
    ra.cigar.push_back(co);
  }
  return ra;
}

InfoValue ValueProtoToInfoValue(const Value& v) {
  InfoValue iv;
  switch (v.kind_case()) {
    case Value::kIntValue:
      iv.type = InfoValue::kInt;
      iv.int_value = v.int_value();
      break;
    case Value::kNumberValue:
      iv.type = InfoValue::kNumber;
      iv.number_value = v.number_value();
      break;
    case Value::kStringValue:
      iv.type = InfoValue::kString;
      iv.string_value = v.string_value();
      break;
    default:
      iv.type = InfoValue::kNull;
      break;
  }
  return iv;
}

}  // namespace

ReadStruct ProtoToReadStruct(const Read& read) {
  ReadStruct rs;
  rs.id = read.id();
  rs.read_group_id = read.read_group_id();
  rs.read_group_set_id = read.read_group_set_id();
  rs.fragment_name = read.fragment_name();
  rs.has_alignment = read.has_alignment();
  if (rs.has_alignment) {
    rs.alignment = AlignmentProtoToStruct(read.alignment());
  }
  rs.aligned_sequence = read.aligned_sequence();
  rs.aligned_quality = read.aligned_quality();
  rs.read_number = read.read_number();
  rs.number_reads = read.number_reads();
  rs.fragment_length = read.fragment_length();
  rs.proper_placement = read.proper_placement();
  rs.duplicate_fragment = read.duplicate_fragment();
  rs.failed_vendor_quality_checks = read.failed_vendor_quality_checks();
  rs.secondary_alignment = read.secondary_alignment();
  rs.supplementary_alignment = read.supplementary_alignment();

  if (read.has_next_mate_position()) {
    rs.has_next_mate_position = true;
    rs.next_mate_position = PositionProtoToStruct(read.next_mate_position());
  }

  // Convert info map.
  for (const auto& [key, list_value] : read.info()) {
    std::vector<InfoValue> values;
    values.reserve(list_value.values_size());
    for (const auto& v : list_value.values()) {
      values.push_back(ValueProtoToInfoValue(v));
    }
    rs.info[key] = std::move(values);
  }

  // Copy base_modifications map.
  for (const auto& [key, value] : read.base_modifications()) {
    rs.base_modifications[key] = value;
  }

  // Copy info_field_type map.
  for (const auto& [key, value] : read.info_field_type()) {
    rs.info_field_type[key] = value;
  }

  return rs;
}

// ---------------------------------------------------------------------------
// Conversion: ReadStruct → Read proto
// ---------------------------------------------------------------------------

namespace {

void PositionStructToProto(const ReadPosition& rp, Position* pos) {
  pos->set_reference_name(rp.reference_name);
  pos->set_position(rp.position);
  pos->set_reverse_strand(rp.reverse_strand);
}

void AlignmentStructToProto(const ReadAlignment& ra, LinearAlignment* la) {
  PositionStructToProto(ra.position, la->mutable_position());
  la->set_mapping_quality(ra.mapping_quality);
  for (const auto& co : ra.cigar) {
    auto* cu = la->add_cigar();
    cu->set_operation(CigarOpTypeToProto(co.operation));
    cu->set_operation_length(co.operation_length);
  }
}

void InfoValueToProto(const InfoValue& iv, Value* v) {
  switch (iv.type) {
    case InfoValue::kInt:
      v->set_int_value(iv.int_value);
      break;
    case InfoValue::kNumber:
      v->set_number_value(iv.number_value);
      break;
    case InfoValue::kString:
      v->set_string_value(iv.string_value);
      break;
    default:
      break;
  }
}

}  // namespace

Read ReadStructToProto(const ReadStruct& rs) {
  Read read;
  read.set_id(rs.id);
  read.set_read_group_id(rs.read_group_id);
  read.set_read_group_set_id(rs.read_group_set_id);
  read.set_fragment_name(rs.fragment_name);
  if (rs.has_alignment) {
    AlignmentStructToProto(rs.alignment, read.mutable_alignment());
  }
  read.set_aligned_sequence(rs.aligned_sequence);
  read.set_aligned_quality(rs.aligned_quality);
  read.set_read_number(rs.read_number);
  read.set_number_reads(rs.number_reads);
  read.set_fragment_length(rs.fragment_length);
  read.set_proper_placement(rs.proper_placement);
  read.set_duplicate_fragment(rs.duplicate_fragment);
  read.set_failed_vendor_quality_checks(rs.failed_vendor_quality_checks);
  read.set_secondary_alignment(rs.secondary_alignment);
  read.set_supplementary_alignment(rs.supplementary_alignment);

  if (rs.has_next_mate_position) {
    PositionStructToProto(rs.next_mate_position,
                          read.mutable_next_mate_position());
  }

  for (const auto& [key, values] : rs.info) {
    auto& list_value = (*read.mutable_info())[key];
    for (const auto& iv : values) {
      InfoValueToProto(iv, list_value.add_values());
    }
  }

  for (const auto& [key, value] : rs.base_modifications) {
    (*read.mutable_base_modifications())[key] = value;
  }

  for (const auto& [key, value] : rs.info_field_type) {
    (*read.mutable_info_field_type())[key] = value;
  }

  return read;
}

// ---------------------------------------------------------------------------
// SetInfoField overloads for ReadStruct
// ---------------------------------------------------------------------------

void SetReadStructInfoField(const std::string& key,
                            const std::vector<int32_t>& values,
                            ReadStruct* rs) {
  auto& info_values = rs->info[key];
  info_values.clear();
  info_values.reserve(values.size());
  for (int32_t v : values) {
    info_values.emplace_back(v);
  }
}

void SetReadStructInfoField(const std::string& key, int32_t value,
                            ReadStruct* rs) {
  SetReadStructInfoField(key, std::vector<int32_t>{value}, rs);
}

void SetReadStructInfoField(const std::string& key,
                            const std::vector<uint8_t>& values,
                            ReadStruct* rs) {
  auto& info_values = rs->info[key];
  info_values.clear();
  info_values.reserve(values.size());
  for (uint8_t v : values) {
    info_values.emplace_back(static_cast<int32_t>(v));
  }
}

void SetReadStructInfoField(const std::string& key,
                            const std::vector<int8_t>& values, ReadStruct* rs) {
  auto& info_values = rs->info[key];
  info_values.clear();
  info_values.reserve(values.size());
  for (int8_t v : values) {
    info_values.emplace_back(static_cast<int32_t>(v));
  }
}

void SetReadStructInfoField(const std::string& key,
                            const std::vector<int16_t>& values,
                            ReadStruct* rs) {
  auto& info_values = rs->info[key];
  info_values.clear();
  info_values.reserve(values.size());
  for (int16_t v : values) {
    info_values.emplace_back(static_cast<int32_t>(v));
  }
}

void SetReadStructInfoField(const std::string& key,
                            const std::vector<uint16_t>& values,
                            ReadStruct* rs) {
  auto& info_values = rs->info[key];
  info_values.clear();
  info_values.reserve(values.size());
  for (uint16_t v : values) {
    info_values.emplace_back(static_cast<int32_t>(v));
  }
}

void SetReadStructInfoField(const std::string& key,
                            const std::vector<uint32_t>& values,
                            ReadStruct* rs) {
  auto& info_values = rs->info[key];
  info_values.clear();
  info_values.reserve(values.size());
  for (uint32_t v : values) {
    info_values.emplace_back(static_cast<int32_t>(v));
  }
}

void SetReadStructInfoField(const std::string& key,
                            const std::vector<float>& values, ReadStruct* rs) {
  auto& info_values = rs->info[key];
  info_values.clear();
  info_values.reserve(values.size());
  for (float v : values) {
    info_values.emplace_back(static_cast<double>(v));
  }
}

void SetReadStructInfoField(const std::string& key, const std::string& value,
                            ReadStruct* rs) {
  auto& info_values = rs->info[key];
  info_values.clear();
  info_values.emplace_back(value);
}

void SetReadStructInfoField(const std::string& key, const char* value,
                            ReadStruct* rs) {
  auto& info_values = rs->info[key];
  info_values.clear();
  info_values.emplace_back(std::string(value));
}

void SetReadStructInfoField(const std::string& key, float value,
                            ReadStruct* rs) {
  auto& info_values = rs->info[key];
  info_values.clear();
  info_values.emplace_back(static_cast<double>(value));
}

void SetReadStructInfoFieldType(const std::string& key, uint8_t sub_type,
                                ReadStruct* rs) {
  rs->info_field_type[key] = std::string(1, static_cast<char>(sub_type));
}

}  // namespace nucleus
