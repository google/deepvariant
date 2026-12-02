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

// ReadStruct: A native C++ struct replacing the nucleus.genomics.v1.Read proto.
//
// This struct is designed for zero-copy transfer between C++ and Python via
// pybind11, eliminating the need for protobuf serialization/deserialization
// at the language boundary. The field names intentionally mirror the proto
// field names to minimize code churn.

#ifndef THIRD_PARTY_NUCLEUS_IO_READ_STRUCT_H_
#define THIRD_PARTY_NUCLEUS_IO_READ_STRUCT_H_

#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

namespace nucleus {

// Replaces nucleus.genomics.v1.CigarUnit.Operation enum.
enum class CigarOpType : int {
  OPERATION_UNSPECIFIED = 0,
  ALIGNMENT_MATCH = 1,
  INSERT = 2,
  DELETE = 3,
  SKIP = 4,
  CLIP_SOFT = 5,
  CLIP_HARD = 6,
  PAD = 7,
  SEQUENCE_MATCH = 8,
  SEQUENCE_MISMATCH = 9,
};

// Replaces nucleus.genomics.v1.CigarUnit.
struct CigarOp {
  CigarOpType operation = CigarOpType::OPERATION_UNSPECIFIED;
  int64_t operation_length = 0;
};

// Replaces nucleus.genomics.v1.Position (for read position fields).
struct ReadPosition {
  std::string reference_name;
  int64_t position = 0;  // 0-based
  bool reverse_strand = false;
};

// Replaces nucleus.genomics.v1.LinearAlignment.
struct ReadAlignment {
  ReadPosition position;
  int32_t mapping_quality = 0;
  std::vector<CigarOp> cigar;
};

// Holds a dynamically-typed value from a BAM aux field.
// Replaces the oneof in nucleus.genomics.v1.Value.
struct InfoValue {
  enum Type { kNull = 0, kNumber = 1, kInt = 2, kString = 3 };
  Type type = kNull;
  double number_value = 0.0;
  int32_t int_value = 0;
  std::string string_value;

  // Convenience constructors.
  InfoValue() = default;
  explicit InfoValue(int32_t v) : type(kInt), int_value(v) {}
  explicit InfoValue(double v) : type(kNumber), number_value(v) {}
  explicit InfoValue(const std::string& v) : type(kString), string_value(v) {}
};

// Replaces nucleus.genomics.v1.Read.
//
// Field names intentionally match the proto names so that C++ call sites
// need only drop the accessor-function parentheses (e.g.,
// `read.fragment_name()` → `read.fragment_name`).

struct __attribute__((visibility("default"))) ReadStruct {
  // The server-generated read ID
  std::string id;

  // The ID of the read group
  std::string read_group_id;

  // The ID of the read group set
  std::string read_group_set_id;

  // QNAME from SAM.
  std::string fragment_name;

  // Whether this read has an alignment set. Replaces `has_alignment()`.
  bool has_alignment = false;

  // Linear alignment (position + MAPQ + CIGAR).
  ReadAlignment alignment;

  // SEQ from SAM.
  std::string aligned_sequence;

  // QUAL from SAM, stored as raw phred scores (one byte per base).
  std::string aligned_quality;

  // 0 for first read in template, 1 for second.
  int32_t read_number = 0;

  // Number of reads in the fragment (1 for single-end, 2 for paired-end).
  int32_t number_reads = 0;

  // TLEN from SAM.
  int32_t fragment_length = 0;

  // SAM flags mapped to individual booleans.
  bool proper_placement = false;
  bool duplicate_fragment = false;
  bool failed_vendor_quality_checks = false;
  bool secondary_alignment = false;
  bool supplementary_alignment = false;

  // Mate position (RNEXT/PNEXT from SAM).
  bool has_next_mate_position = false;
  ReadPosition next_mate_position;

  // Aux fields from BAM, replaces map<string, ListValue> info.
  // Key = aux tag name (e.g. "HP", "MM", "ML"), Value = list of values.
  std::unordered_map<std::string, std::vector<InfoValue>> info;

  // Base modification data, replaces map<string, bytes> base_modifications.
  // Key = modification spec (e.g. "5mC"), Value = per-base probabilities.
  std::unordered_map<std::string, std::string> base_modifications;

  // Type information for byte-array aux fields.
  // Key = aux tag name, Value = subtype character (e.g., 'C', 'S', 'I', etc.)
  std::unordered_map<std::string, std::string> info_field_type;
};

void SetReadStructInfoField(const std::string& key,
                            const std::vector<int32_t>& values, ReadStruct* rs);
void SetReadStructInfoField(const std::string& key, int32_t value,
                            ReadStruct* rs);
void SetReadStructInfoField(const std::string& key, float value,
                            ReadStruct* rs);
void SetReadStructInfoField(const std::string& key,
                            const std::vector<uint8_t>& values, ReadStruct* rs);
void SetReadStructInfoField(const std::string& key,
                            const std::vector<int8_t>& values, ReadStruct* rs);
void SetReadStructInfoField(const std::string& key,
                            const std::vector<int16_t>& values, ReadStruct* rs);
void SetReadStructInfoField(const std::string& key,
                            const std::vector<uint16_t>& values,
                            ReadStruct* rs);
void SetReadStructInfoField(const std::string& key,
                            const std::vector<uint32_t>& values,
                            ReadStruct* rs);
void SetReadStructInfoField(const std::string& key,
                            const std::vector<float>& values, ReadStruct* rs);
void SetReadStructInfoField(const std::string& key, const std::string& value,
                            ReadStruct* rs);
void SetReadStructInfoField(const std::string& key, const char* value,
                            ReadStruct* rs);
void SetReadStructInfoFieldType(const std::string& key, uint8_t sub_type,
                                ReadStruct* rs);

}  // namespace nucleus

#include "third_party/nucleus/protos/reads.pb.h"

namespace nucleus {
nucleus::genomics::v1::Read ReadStructToProto(const ReadStruct& rs);
ReadStruct ProtoToReadStruct(const nucleus::genomics::v1::Read& read);
}  // namespace nucleus

#endif  // THIRD_PARTY_NUCLEUS_IO_READ_STRUCT_H_
