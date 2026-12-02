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

// RangeStruct: A native C++ struct replacing nucleus.genomics.v1.Range proto.
//
// This struct is designed for zero-copy transfer between C++ and Python via
// pybind11, eliminating protobuf serialization/deserialization at the language
// boundary.

#ifndef THIRD_PARTY_NUCLEUS_IO_RANGE_STRUCT_H_
#define THIRD_PARTY_NUCLEUS_IO_RANGE_STRUCT_H_

#include <cstdint>
#include <string>
#include <utility>

#include "absl/hash/hash.h"
#include "absl/strings/str_cat.h"
#include "third_party/nucleus/protos/range.pb.h"

namespace nucleus {

// Replaces nucleus.genomics.v1.Range.
struct __attribute__((visibility("default"))) RangeStruct {
  std::string reference_name;
  int64_t start = 0;  // 0-based inclusive
  int64_t end = 0;    // 0-based exclusive

  RangeStruct() = default;
  RangeStruct(std::string ref_name, int64_t s, int64_t e)
      : reference_name(std::move(ref_name)), start(s), end(e) {}

  bool operator==(const RangeStruct& other) const {
    return reference_name == other.reference_name && start == other.start &&
           end == other.end;
  }

  bool operator!=(const RangeStruct& other) const { return !(*this == other); }

  bool operator<(const RangeStruct& other) const {
    if (reference_name != other.reference_name) {
      return reference_name < other.reference_name;
    }
    if (start != other.start) {
      return start < other.start;
    }
    return end < other.end;
  }

  bool operator<=(const RangeStruct& other) const { return !(other < *this); }
  bool operator>(const RangeStruct& other) const { return other < *this; }
  bool operator>=(const RangeStruct& other) const { return !(*this < other); }

  int64_t size() const { return end - start; }
  bool is_empty() const { return start >= end; }
  bool contains(int64_t pos) const { return pos >= start && pos < end; }
  bool contains(const RangeStruct& other) const {
    return reference_name == other.reference_name && start <= other.start &&
           end >= other.end;
  }
  bool overlaps(const RangeStruct& other) const {
    if (is_empty() || other.is_empty()) return false;
    return reference_name == other.reference_name && start < other.end &&
           other.start < end;
  }

  std::string ToString() const {
    return absl::StrCat(reference_name, ":", start, "-", end);
  }
  std::string ShortDebugString() const { return ToString(); }

  template <typename H>
  friend H AbslHashValue(H h, const RangeStruct& r) {
    return H::combine(std::move(h), r.reference_name, r.start, r.end);
  }

  template <typename Sink>
  friend void AbslStringify(Sink& sink, const RangeStruct& r) {
    sink.Append(r.ToString());
  }
};

// Conversions
RangeStruct ProtoToRangeStruct(const nucleus::genomics::v1::Range& range);
nucleus::genomics::v1::Range RangeStructToProto(const RangeStruct& rs);

}  // namespace nucleus

#endif  // THIRD_PARTY_NUCLEUS_IO_RANGE_STRUCT_H_
