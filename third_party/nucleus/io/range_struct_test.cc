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

#include "third_party/nucleus/io/range_struct.h"

#include "tensorflow/core/platform/test.h"
#include "absl/container/flat_hash_map.h"
#include "absl/container/flat_hash_set.h"
#include "absl/strings/str_cat.h"
#include "third_party/nucleus/protos/range.pb.h"

namespace nucleus {
namespace {

TEST(RangeStructTest, BasicConstructionAndAccessors) {
  RangeStruct rs("chr1", 100, 200);
  EXPECT_EQ(rs.reference_name, "chr1");
  EXPECT_EQ(rs.start, 100);
  EXPECT_EQ(rs.end, 200);
  EXPECT_EQ(rs.size(), 100);
  EXPECT_FALSE(rs.is_empty());
}

TEST(RangeStructTest, EmptyRange) {
  RangeStruct rs("chr1", 100, 100);
  EXPECT_TRUE(rs.is_empty());
  EXPECT_EQ(rs.size(), 0);

  RangeStruct inverted("chr1", 200, 100);
  EXPECT_TRUE(inverted.is_empty());
}

TEST(RangeStructTest, ContainsPosition) {
  RangeStruct rs("chr1", 100, 200);
  EXPECT_FALSE(rs.contains(99));
  EXPECT_TRUE(rs.contains(100));
  EXPECT_TRUE(rs.contains(150));
  EXPECT_TRUE(rs.contains(199));
  EXPECT_FALSE(rs.contains(200));
}

TEST(RangeStructTest, ContainsRange) {
  RangeStruct rs("chr1", 100, 200);
  EXPECT_TRUE(rs.contains(RangeStruct("chr1", 100, 200)));
  EXPECT_TRUE(rs.contains(RangeStruct("chr1", 110, 190)));
  EXPECT_FALSE(rs.contains(RangeStruct("chr1", 90, 150)));
  EXPECT_FALSE(rs.contains(RangeStruct("chr1", 150, 210)));
  EXPECT_FALSE(rs.contains(RangeStruct("chr2", 110, 190)));
}

TEST(RangeStructTest, OverlapsRange) {
  RangeStruct rs("chr1", 100, 200);
  EXPECT_TRUE(rs.overlaps(RangeStruct("chr1", 150, 250)));
  EXPECT_TRUE(rs.overlaps(RangeStruct("chr1", 50, 150)));
  EXPECT_TRUE(rs.overlaps(RangeStruct("chr1", 100, 200)));
  EXPECT_TRUE(rs.overlaps(RangeStruct("chr1", 120, 180)));
  EXPECT_FALSE(rs.overlaps(RangeStruct("chr1", 50, 100)));   // Adjacent
  EXPECT_FALSE(rs.overlaps(RangeStruct("chr1", 200, 250)));  // Adjacent
  EXPECT_FALSE(rs.overlaps(RangeStruct("chr2", 100, 200)));  // Different contig

  // Empty intervals should not overlap with any range.
  EXPECT_FALSE(rs.overlaps(RangeStruct("chr1", 150, 150)));
  EXPECT_FALSE(RangeStruct("chr1", 150, 150).overlaps(rs));
  EXPECT_FALSE(RangeStruct("chr1", 100, 100).overlaps(RangeStruct("chr1", 100, 100)));
}

TEST(RangeStructTest, ComparisonOperators) {
  RangeStruct a("chr1", 100, 200);
  RangeStruct b("chr1", 100, 200);
  RangeStruct c("chr1", 100, 250);
  RangeStruct d("chr2", 50, 100);

  EXPECT_EQ(a, b);
  EXPECT_LE(a, b);
  EXPECT_GE(a, b);
  EXPECT_NE(a, c);
  EXPECT_LT(a, c);
  EXPECT_LE(a, c);
  EXPECT_GT(c, a);
  EXPECT_GE(c, a);
  EXPECT_LT(a, d);
  EXPECT_LE(a, d);
  EXPECT_GT(d, a);
  EXPECT_GE(d, a);
}

TEST(RangeStructTest, AbslHashAndContainerSupport) {
  absl::flat_hash_set<RangeStruct> range_set;
  RangeStruct r1("chr1", 100, 200);
  RangeStruct r2("chr1", 100, 200);
  RangeStruct r3("chr2", 100, 200);

  range_set.insert(r1);
  EXPECT_TRUE(range_set.contains(r2));
  EXPECT_FALSE(range_set.contains(r3));

  absl::flat_hash_map<RangeStruct, std::string> range_map;
  range_map[r1] = "value1";
  EXPECT_EQ(range_map[r2], "value1");
}

TEST(RangeStructTest, AbslStringifySupport) {
  RangeStruct r("chr20", 1000, 2000);
  EXPECT_EQ(absl::StrCat("Interval: ", r), "Interval: chr20:1000-2000");
}

TEST(RangeStructTest, ProtoConversionRoundTrip) {
  nucleus::genomics::v1::Range proto;
  proto.set_reference_name("chr20");
  proto.set_start(10000);
  proto.set_end(20000);

  RangeStruct rs = ProtoToRangeStruct(proto);
  EXPECT_EQ(rs.reference_name, "chr20");
  EXPECT_EQ(rs.start, 10000);
  EXPECT_EQ(rs.end, 20000);

  nucleus::genomics::v1::Range proto_out = RangeStructToProto(rs);
  EXPECT_EQ(proto_out.reference_name(), "chr20");
  EXPECT_EQ(proto_out.start(), 10000);
  EXPECT_EQ(proto_out.end(), 20000);
}

}  // namespace
}  // namespace nucleus
